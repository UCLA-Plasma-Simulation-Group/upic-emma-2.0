!> @file upic-es-gpu.f90
!> @brief GPU version of upic-es (one GPU per MPI rank): the 2D electrostatic
!> PIC code of UPIC-EMMA with an external driver field for plasma waves.

!-----------------------------------------------------------------------
      !> @brief upic-es-gpu: GPU version of upic-es (see upic-es.f90 for the
      !> units, the deck keywords and the time step).  Particles, fields and the
      !> FFTs (cuFFT) stay on the GPU; fields and particles are copied to the
      !> host only for output.  ny must be divisible by the number of ranks.
      !>
      !> @details Shares the libraries of UPIC-EMMA (deposit, FFT, Poisson
      !> solver, particle sorting, density profiles, openPMD output); the time
      !> step has no Maxwell solver, no current deposit and no magnetic field.
      !>
      !> Units: length in cells along x (dx = 1; \#Delta_y sets dy, which may
      !> differ from 1), time in 1/omega_pe of the box-averaged electron
      !> density, velocity in dx*omega_pe (so \#ptx = lambda_De/dx), field in
      !> m*omega_pe**2*dx/e.  The time step \#dt is given in the deck.
      !> Boundaries are periodic in x and y.
      !>
      !> Ions: with \#moving_ions .false. the ions are an immobile background
      !> equal to the initial electron charge density (ions frozen where the
      !> electrons were loaded, which is neutral for any density profile);
      !> with .true. one ion species (\#atomic_weight, \#ionization_state) is
      !> loaded at the electron positions.
      !>
      !> Driver: E_x(x,y,t) = e0*exp(-((y - Ly/2)/w0)**2)*sin(k x - omega0 t),
      !> k = 2 pi modes/(nx dx), added to the self-consistent field before
      !> each push (\#e0, \#modes, \#omega0, \#w0; w0 <= 0 gives a uniform
      !> profile in y), for t < \#t_drive (the whole run if t_drive <= 0).
      !>
      !> Time step (n = 1 .. nloop, t = (n-1)*dt):
      !>  1. deposit the charge (mppost2), add guard cells
      !>  2. forward FFT of the total charge, Poisson solve (mppois2), inverse
      !>     FFT of the field, guard cells
      !>  3. output (when due): E1, E2 (self-consistent field, EMF/), electron
      !>     charge density (e-CURRENT/), phase space x-vx (results/)
      !>  4. add the driver at time t; push (mpespushf2) and sort (ompmove2)
      !>  5. energies (results/es_energy.dat) and the Fourier mode
      !>     kx = 2 pi modes/nx, ky = 0 of E_x and of the charge density
      !>     (results/es_mode.dat), every step.
      program upic_es_gpu
      use upic_m_parameters
      use modmpinit2
      use modmpbpush2
      use modmpfield2
      use mppmod2
      use omplib
      use ompplib2
      use diag, only: DIAG_PHASE_BIN, DIAG_PHASE_WRITE
      use input
      use modmpespush2
      use iso_c_binding
      use gpulib2_c
      use gpplib2
      use gpufield2_c
      use gpucoll2_c
      use gpuheat2_c
      use gpuadiabatic2
      use parallel_class
      use hdf5io_class
      use mpi
      implicit none
! ndim = field components (E_z is kept, and zero, so that the
! library layouts of the EM code are used unchanged)
      integer, parameter :: ndim = 3, idimp = 5, idps = 2
      integer :: mx = 16, my = 16
      real :: xtras = 0.5
      real, dimension(2) :: delta
      integer :: nx, ny, nxh, nyh, nxe, nye, nxeh, nxyh, nxhy, mx1
      integer :: npx, npy, nloop, ntime, n, isign, ierr, irc, ierr_grid
      integer :: nvp, idproc, kstrt, npmax, kxp, kyp, nypmx, nypmn
      integer :: nyp, noff, npp, nppi, myp1, mxyp1, nterf, moff, nvpp
      integer :: nppmx, nppmx0, ntmaxp, npbmx, nbmaxp
      integer :: nppmxi, nppmx0i = 0, ntmaxpi, npbmxi, nbmaxpi
      integer :: ndstep, ix, iy, imode
      double precision :: np
      real :: dt, tend, affp, volume, phtime, ak, yc
      real :: qme, qbme, qmi, qbmi, mi_real, mi
      real :: vtx, vty, vtz, vtxi, vtyi, vtzi
      real :: we = 0., wke = 0., wki = 0., wfree = 0., edr
      integer, dimension(2) :: ae_iter = 0, ae_itmax = 0
      real :: pmax_ps
      double precision :: wt8, drv
      double precision, dimension(8) :: wtot, work
      complex :: ek, rk
      logical :: movion, store_cond
      character(len=8) :: cps
! arrays
      real, dimension(:,:), allocatable :: part, parti
      real, dimension(:,:,:), allocatable :: ppart, pparti
      integer, dimension(:), allocatable :: kpic, kpici
      integer, dimension(:,:), allocatable :: ncl, ncli
      integer, dimension(:,:,:), allocatable :: ihole, iholei
      real, dimension(:,:), allocatable :: qe, qi, qtot, qbg
      real, dimension(:,:,:), allocatable :: fxyze
      complex, dimension(:,:), allocatable :: qt, ffc
      complex, dimension(:,:,:), allocatable :: fxyt
      integer, dimension(:), allocatable :: mixup
      complex, dimension(:), allocatable :: sct
      real, dimension(:), allocatable :: x, y, kx, ky, yp, kpx, edges
      double precision, dimension(:,:), allocatable :: hps, wps
! timing
      integer, dimension(4) :: itime, ltime
      double precision :: dtime
      real :: tinit = 0., tloop = 0., tdpost = 0., tguard = 0.
      real :: tfield = 0., tpush = 0., tsort = 0., tmov = 0., tfmov = 0.
      real :: tdiag = 0.
      real, dimension(2) :: tfft = 0.
! output
      real*4, allocatable :: sfield(:,:)
      type(parallel), target :: p
      class(parallel), pointer :: pp => null()
      type(hdf5file) :: file
      integer :: uen = 21, umo = 22
! GPU data
      integer :: ndev, idev, nxh_
      integer :: nblock_gpu = 128
      type(c_ptr) :: g_ppart, g_kpic, g_ek, g_pparti, g_kpici, g_eki
      type(c_ptr) :: g_qe, g_qi, g_qbg, g_qtot, g_fxyze, g_qt, g_fxyt
      type(c_ptr) :: g_ffc, g_kx, g_ky
      complex, dimension(1) :: cbuf
      integer(c_long) :: off
! heat flux and temperature on the grid
      type(gpu_hf) :: hfe, hfi
! collisions and f(v) diagnostic
      integer :: nfv = 0, nmo = 0
      real :: tcoll = 0.
!
      call dtimer(dtime,itime,-1)
      call read_input_deck()
      call grid_cells(nx,ny,ierr_grid)
      call PPINIT2(idproc,nvp)
      kstrt = idproc + 1
      call gpu_init(idproc,ndev,idev,irc)
      if (irc /= 0) then
         write (*,*) kstrt, 'GPU initialization failed'
         call PPEXIT(); stop
      endif
      if (gpu_is_emulated()==1) then
         call gpu_setgbsize(32)
      else
         call gpu_setgbsize(nblock_gpu)
      endif
      if (ierr_grid /= 0) then
         if (kstrt==1) write (*,*) 'nx and ny must be even numbers of ', &
     &'at least 2: nx, ny = ', nx, ny
         call PPEXIT(); stop
      endif
      if (nvp > ny) then
         if (kstrt==1) write (*,*) 'Too many processors: ny, nvp = ',ny,nvp
         call PPEXIT(); stop
      endif
      dt = dt_in
      if (dt <= 0.) then
         if (kstrt==1) write (*,*) 'upic-es needs #dt > 0 in the deck'
         call PPEXIT(); stop
      endif
      delta(1) = 1.0
      delta(2) = delta_y
      tend = t_end
      movion = moving_ions
      npx = int(NpicX*nx); npy = int(NpicY*ny)
      np = dble(npx)*dble(npy)
      nxh = nx/2; nyh = max(1,ny/2)
      nxe = nx + 2; nye = ny + 2; nxeh = nxe/2
      nxyh = max(nx,ny)/2; nxhy = max(nxh,ny)
      mx1 = (nx - 1)/mx + 1
      volume = delta(1)*delta(2)
! omega_pe = 1 for the box-averaged density: affp = cell area per particle
      affp = real(dble(nx)*dble(ny)/np)*volume
      qme = -1.0; qbme = -1.0
      vtx = ptx; vty = pty; vtz = ptz
      mi_real = atomic_weight*1836.2
      mi = mi_real/ionization_state
      qmi = 1.0; qbmi = qmi/mi
      vtxi = vtx*sqrt(Ti_Te/mi_real); vtyi = vty*sqrt(Ti_Te/mi_real)
      vtzi = vtz*sqrt(Ti_Te/mi_real)
! adiabatic electrons: Boltzmann fluid with Te = vtx**2 (m dx^2 omega_pe^2)
      if (adiabatic_electrons .and. ((.not. movion) .or. (vtx <= 0.))) then
         if (kstrt==1) write (*,*) '#adiabatic_electrons needs ',         &
     &'#moving_ions .true. and #ptx > 0'
         call PPEXIT(); stop
      endif
      nloop = int(tend/dt + .0001)
      ndstep = max(1,nint(min(Delta_t_diag/dt,1.0e9)))
      ak = 6.2831853071795864*real(modes)/(real(nx)*delta(1))
      yc = 0.5*real(ny)*delta(2)
      imode = modes
      if (imode <= 0) imode = 1
      if (imode >= nxh) imode = nxh - 1
!
      nvpp = N_threads
      call INIT_OMP(kstrt,nvp,nvpp)
      allocate(edges(idps))
      call mpdcomp2(edges,nyp,noff,nypmx,nypmn,ny,kstrt,nvp,delta)
      if ((mod(ny,nvp) /= 0) .or. (nyp /= ny/nvp)) then
         if (kstrt==1) write (*,*) 'GPU version: ny must be divisible ', &
     &'by the number of MPI ranks: ny, nvp = ', ny, nvp
         call PPEXIT(); stop
      endif
      kxp = (nxh - 1)/nvp + 1
      kyp = (ny - 1)/nvp + 1
      npmax = int((np/nvp)*part_factor) + 100
      myp1 = (nyp - 1)/my + 1; mxyp1 = mx1*myp1
      nterf = 0
      if (kstrt==1) then
         write (*,*) 'upic-es-gpu: 2D electrostatic PIC on GPUs'
         write (*,'(a,2i7,a,f8.4)') '  nx, ny = ', nx, ny, ',  dy = ',   &
     &delta(2)
         write (*,'(a,es12.4,a,i9,a,f10.3)') '  dt = ', dt, ',  steps = ',&
     &nloop, ',  t_end = ', nloop*dt
         write (*,'(a,f10.2,a,f8.4)') '  electrons per cell = ',         &
     &np/(dble(nx)*dble(ny)), ',  lambda_De/dx = vtx = ', vtx
         if (e0 /= 0.) write (*,'(a,es11.3,a,i5,a,f9.5,a,f9.5,a,f9.3)')  &
     &'  driver: e0 = ', e0, ', modes = ', modes, ', k = ', ak,           &
     &', omega0 = ', omega0, ', w0 = ', w0
         if ((e0 /= 0.) .and. (t_drive > 0.)) write (*,'(a,f10.3)')      &
     &'  driver on for t < ', t_drive
         write (*,'(a,i5,a,f9.5,a,f9.5)') '  diagnostic mode ', imode,   &
     &': k = ', 6.2831853*imode/nx, ', k lambda_De = ',                   &
     &6.2831853*imode/nx*vtx
         write (*,'(a,i4,a,i4)') '  MPI ranks ', nvp, ', OpenMP threads ',&
     &GETNTHSIZE()
         if (adiabatic_electrons) then
            write (*,'(a,l2,a,f8.4,a,es10.3)') '  adiabatic electrons: '&
     &//'quasineutral =', quasineutral, ',  Ti/Te = ', Ti_Te,             &
     &',  ion sound speed = ', vtx*sqrt(qbmi)
            if (quasineutral .and. (ax*ax + ay*ay < 0.5)) write (*,*)     &
     &'  warning: quasineutral without smoothing: ion noise can heat ',   &
     &'the plasma; use #ax and #ay of about 1'
            if (dt*sqrt(qbmi) > 0.5) write (*,*)                          &
     &'  warning: omega_pi*dt > 0.5, the leap-frog push is inaccurate'
         else if (dt > 0.5) then
            write (*,*)                                                   &
     &'  warning: omega_pe*dt > 0.5, the leap-frog push is inaccurate'
         endif
      endif
!
      allocate(part(idimp,npmax))
      allocate(qe(nxe,nypmx),qtot(nxe,nypmx),fxyze(ndim,nxe,nypmx))
      allocate(qt(nye,kxp),fxyt(ndim,nye,kxp))
      allocate(ffc(nyh,kxp),mixup(nxhy),sct(nxyh))
      allocate(kpic(mxyp1),sfield(nx,nyp))
      allocate(x(nxe),y(nye),kx(nxe),ky(nye),yp(nypmx),kpx(kxp))
      moff = kxp*(kstrt - 1)
      call GRID(x,y,kx,ky,yp,kpx,nxe,nye,nypmx,kxp,noff,moff,nx,ny,delta)
      call p%new()
      pp => p
      call SETNTHSIZE(GETNTHSIZE())
      call mpfft2_init(mixup,sct,nx,ny)
      call mppois2_init(ffc,ax,ay,affp,nx,ny,kstrt,kx,ky)
!
! load particles
      npp = 0
      ierr = 0
      if (.not. adiabatic_electrons)                                     &
     &call es_distr(part,edges,npp,vtx,vty,vtz,px0,py0,pz0,npx,npy,nx, &
     &ny,delta(1),delta(2),density_x,density_y,counter_stream,ierr,&
     &temperature_x,fast_load)
      if (ierr /= 0) then
         write (*,*) kstrt, 'electron load: bad temperature or part array too small, ierr = ',&
     &ierr
         call PPABORT(); stop
      endif
      irc = 0
      call mpdblkp2(part,kpic,npp,noff,nppmx,mx,my,mx1,delta,irc)
      nppmx0 = int(max(1.0 + xtras, tile_density)*nppmx) + 10
      ntmaxp = max(1,int(xtras*nppmx)); npbmx = max(1,int(xtras*nppmx))
      nbmaxp = max(1,int(0.25*mx1*npbmx))
      allocate(ppart(idimp,nppmx0,mxyp1))
      allocate(ncl(8,mxyp1),ihole(2,ntmaxp+1,mxyp1))
      call mpmovin2(part,ppart,kpic,npp,noff,mx,my,mx1,delta,irc)
      call mpcheck2(ppart,kpic,noff,nyp,nx,mx,my,mx1,nypmx,x,yp,irc)
      if (irc /= 0) then
         write (*,*) kstrt, 'electron tiles: irc = ', irc
         call PPABORT(); stop
      endif
      deallocate(part)
      if (movion) then
         allocate(parti(idimp,npmax),qi(nxe,nypmx),kpici(mxyp1))
         nppi = 0
! with adiabatic electrons the drift and #counter_stream are the ions'
         if (adiabatic_electrons) then
            call es_distr(parti,edges,nppi,vtxi,vtyi,vtzi,px0,py0,pz0,   &
     &npx,npy,nx,ny,delta(1),delta(2),density_x,density_y,counter_stream,&
     &ierr)
         else
            call es_distr(parti,edges,nppi,vtxi,vtyi,vtzi,0.,0.,0.,npx,  &
     &npy,nx,ny,delta(1),delta(2),density_x,density_y,.false.,ierr,         &
     &fast=fast_load,iseed=1)
         endif
         call mpdblkp2(parti,kpici,nppi,noff,nppmxi,mx,my,mx1,delta,irc)
         nppmx0i = int(max(1.0 + xtras, tile_density)*nppmxi) + 10
         ntmaxpi = int(xtras*nppmxi); npbmxi = int(xtras*nppmxi)
         nbmaxpi = int(0.25*mx1*npbmxi)
         allocate(pparti(idimp,nppmx0i,mxyp1))
         allocate(ncli(8,mxyp1),iholei(2,ntmaxpi+1,mxyp1))
         call mpmovin2(parti,pparti,kpici,nppi,noff,mx,my,mx1,delta,irc)
         call mpcheck2(pparti,kpici,noff,nyp,nx,mx,my,mx1,nypmx,x,yp,irc)
         if (irc /= 0) then
            write (*,*) kstrt, 'ion tiles: irc = ', irc
            call PPABORT(); stop
         endif
         deallocate(parti)
      else
         allocate(qbg(nxe,nypmx))
      endif
      if (kstrt==1) then
         open(uen,file='results/es_energy.dat',status='replace')
         if (adiabatic_electrons) then
            write (uen,'(a)') '# t  field_energy  electron_free_energy'//&
     &'  ion_kinetic  total'
         else
            write (uen,'(a)') '# t  field_energy  electron_kinetic  '//    &
     &'ion_kinetic  total'
         endif
         open(umo,file='results/es_mode.dat',status='replace')
         write (umo,'(a,i6,a,es14.6)') '# mode ', imode, ', k = ',        &
     &6.2831853071795864*imode/(nx*delta(1))
         write (umo,'(a)') '# t  Re(Ex_k)  Im(Ex_k)  Re(rho_k)  '//        &
     &'Im(rho_k)  e0*sin(-omega0 t)   [Ex = 2 Re(Ex_k exp(i k x))]'
      endif
!
! move the simulation to the GPU
      nxh_ = nx/2
      call dalloc(g_ppart,nbr(idimp*nppmx0*mxyp1))
      call dalloc(g_kpic,nbi(mxyp1))
      call dalloc(g_ek,nbr(mxyp1))
      call gpu_ppart_copyin(ppart,g_ppart,idimp,nppmx0,mxyp1)
      call gpu_copyin(g_kpic,kpic,nbi(mxyp1))
      if (.not. adiabatic_electrons)                                     &
     &call GPU_PORDER2L_INIT(idimp,nppmx0,mx1,mxyp1,npbmx,ntmaxp,nbmaxp)
      if (movion) then
         call dalloc(g_pparti,nbr(idimp*nppmx0i*mxyp1))
         call dalloc(g_kpici,nbi(mxyp1))
         call dalloc(g_eki,nbr(mxyp1))
         call gpu_ppart_copyin(pparti,g_pparti,idimp,nppmx0i,mxyp1)
         call gpu_copyin(g_kpici,kpici,nbi(mxyp1))
         call dalloc(g_qi,nbr(nxe*nypmx))
         call GPU_PORDER2L_INIT(idimp,nppmx0i,mx1,mxyp1,npbmxi,ntmaxpi,  &
     &nbmaxpi)
      else
         call dalloc(g_qbg,nbr(nxe*nypmx))
      endif
      if (collisions) then
         if (adiabatic_electrons .or. (Te_ae <= 0.) .or. (vtx <= 0.)) then
            if (kstrt==1) write (*,*) '#collisions needs electrons as ', &
     &'particles, #Te_keV > 0 and #ptx > 0'
            call PPABORT(); stop
         endif
         ncoll = max(1,ncoll)
         call GPU_COLL_INIT(omega_pe_MKS,sqrt(Te_ae)/vtx,coulomb_log,     &
     &ionization_state,mi_real,movion,0,np/(dble(nx)*dble(ny)),vtx,       &
     &dt*ncoll,nppmx0,nppmx0i,mx,my,mxyp1,kpic,.true.,nx,nyp,mx1,kstrt)
      endif
      if (Delta_t_fv > 0.) then
         nfv = max(1,nint(Delta_t_fv/dt))
         call GPU_FV_INIT(vtx,mxyp1,kstrt)
      endif
      if (Delta_t_mom > 0.) then
         nmo = max(1,nint(Delta_t_mom/dt))
         call GPU_MOM_INIT(mom_nx,nx,mx,mxyp1,real(nx)*delta(1),kstrt)
         call GPU_MOM_WRITE(g_ppart,g_kpic,0.d0,mom_nx,idimp,nppmx0,nx,mx,&
     &mx1,mxyp1,delta(1),kstrt)
      endif
      if (heat_flux) then
         if (.not. adiabatic_electrons) call GPU_HF_INIT(hfe,nxe,nypmx,  &
     &kstrt)
         if (movion) call GPU_HF_INIT(hfi,nxe,nypmx,kstrt)
      endif
      call dalloc(g_qe,nbr(nxe*nypmx))
      call dalloc(g_qtot,nbr(nxe*nypmx))
      call dalloc(g_fxyze,nbr(ndim*nxe*nypmx))
      call dalloc(g_qt,nbc(nye*kxp))
      call dalloc(g_fxyt,nbc(ndim*nye*kxp))
      call dalloc(g_ffc,nbc(nyh*kxp))
      call dalloc(g_kx,nbr(nxe))
      call dalloc(g_ky,nbr(nye))
      call gpu_copyin(g_kx,kx,nbr(nxe))
      call gpu_copyin(g_ky,ky,nbr(nye))
      call gpu_copyin(g_ffc,ffc,nbc(nyh*kxp))
      call gpufft2_init(nx,ny,kstrt,nvp,kxp,kyp,nxeh,nye,ndim,irc)
      if (irc /= 0) then
         write (*,*) kstrt, 'cuFFT initialization failed: irc = ', irc
         call PPABORT(); stop
      endif
      if (adiabatic_electrons) call GPU_AE_INIT(vtx**2,0.,0.,             &
     &quasineutral,ae_tol,affp,ax,ay,g_kx,g_ky,nx,ny,nxe,nye,kxp,kyp,     &
     &kstrt,nvp,nyp,nypmx,es=.true.)
      call gpu_sync()
      call dtimer(dtime,itime,1)
      tinit = real(dtime)
!
! main loop
      call dtimer(dtime,ltime,-1)
      phtime = 0.
      do n = 1, nloop
      ntime = n - 1
      store_cond = (mod(ntime,ndstep) == 0) .or. (ntime == nloop - 1)
!
! charge density
      call dtimer(dtime,itime,-1)
      call gpu_zero(g_qe,nbr(nxe*nypmx))
      if (.not. adiabatic_electrons)                                     &
     &call cgpu2ppdeposit2l(g_ppart,g_qe,g_kpic,noff,qme,0.0,1.0,nppmx0,&
     &idimp,nx,ny,mx,my,nxe,nypmx,mx1,mxyp1,delta(1),delta(2),1,0)
      if (movion) then
         call gpu_zero(g_qi,nbr(nxe*nypmx))
         call cgpu2ppdeposit2l(g_pparti,g_qi,g_kpici,noff,qmi,0.0,1.0,   &
     &nppmx0i,idimp,nx,ny,mx,my,nxe,nypmx,mx1,mxyp1,delta(1),delta(2),1,0)
      endif
      call gpu_sync()
      call dtimer(dtime,itime,1)
      tdpost = tdpost + real(dtime)
      if (movion) call GPU_WNACGUARD2(g_qi,nyp,nx,1,nxe,kstrt,nvp,tguard)
      call GPU_WNACGUARD2(g_qe,nyp,nx,1,nxe,kstrt,nvp,tguard)
! adiabatic electrons: density from the ions and the driver potential
      if (adiabatic_electrons) then
         edr = 0.
         if ((t_drive <= 0.) .or. (real(ntime)*dt < t_drive)) edr = e0
         call GPU_AE_ES_STEP(g_qi,g_qe,edr,ak,                           &
     &real(cos(dble(omega0)*dble(ntime)*dble(dt))),                       &
     &real(sin(dble(omega0)*dble(ntime)*dble(dt))),yc,w0,delta,noff,tfft,  &
     &tfield,ae_iter,wfree)
         wfree = wfree*volume
         ae_itmax = max(ae_itmax,ae_iter)
         if (store_cond .and. (kstrt==1)) then
            write (*,'(a,2i6)') ' adiabatic electrons: max Newton and '//&
     &'CG iterations since the last output: ', ae_itmax
            ae_itmax = 0
         endif
      endif
      call gpu_copy_d2d(g_qtot,g_qe,nbr(nxe*nypmx))
      if (movion) then
         call gpu_daxpy(g_qtot,g_qi,1.0,int(nxe*nypmx,c_long))
      else
         if (ntime==0) then
            call gpu_zero(g_qbg,nbr(nxe*nypmx))
            call gpu_daxpy(g_qbg,g_qe,-1.0,int(nxe*nypmx,c_long))
         endif
         call gpu_daxpy(g_qtot,g_qbg,1.0,int(nxe*nypmx,c_long))
      endif
!
! field: forward FFT, Poisson equation, inverse FFT
      isign = -1
      call GPU_WFFT2RN(g_qtot,g_qt,isign,1,nxe,nxh_,ny,nye,kxp,kyp,kstrt,&
     &nvp,tfft)
      call dtimer(dtime,itime,-1)
      call cgpu_mppois23(g_qt,g_fxyt,-1,g_ffc,ax,ay,affp,we,nx,ny,kstrt, &
     &nye,kxp,nyh,g_kx,g_ky)
      call gpu_sync()
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime)
      we = we*volume
      if (adiabatic_electrons) call GPU_AE_EFIELD(g_fxyt,tfft)
! mode kx = imode, ky = 0 of the charge and of E_x, on the rank that has it
      rk = (0.0,0.0); ek = (0.0,0.0)
      ix = imode - kxp*(kstrt - 1)
      if ((ix >= 0) .and. (ix < kxp)) then
         off = nbc(nye*ix)
         call gpu_copyout_off(cbuf,g_qt,off,nbc(1))
         rk = cbuf(1)
         off = nbc(ndim*nye*ix)
         call gpu_copyout_off(cbuf,g_fxyt,off,nbc(1))
         ek = cbuf(1)
      endif
      isign = 1
      call GPU_WFFT2RN(g_fxyze,g_fxyt,isign,ndim,nxe,nxh_,ny,nye,kxp,kyp,&
     &kstrt,nvp,tfft)
      call GPU_WNCGUARD2(g_fxyze,nyp,nx,ndim,nxe,kstrt,nvp,tguard)
!
! heat flux: a sample every nmom steps and at the output
      if (heat_flux .and. ((mod(ntime,max(1,nmom)) == 0) .or.            &
     &    store_cond)) then
         call GPU_HF_SAMPLE(hfe,g_ppart,g_kpic,noff,idimp,nppmx0,mx,my,  &
     &mx1,mxyp1,delta,0.,tdiag)
         call GPU_HF_SAMPLE(hfi,g_pparti,g_kpici,noff,idimp,nppmx0i,mx,  &
     &my,mx1,mxyp1,delta,0.,tdiag)
      endif
!
! output
      if (store_cond) then
         call dtimer(dtime,itime,-1)
         if (kstrt==1) write (*,'(a,f12.4,a,i9)') ' t = ', phtime,        &
     &',  step ', ntime
         call gpu_copyout(fxyze,g_fxyze,nbr(ndim*nxe*nypmx))
         call gpu_copyout(qe,g_qe,nbr(nxe*nypmx))
         call wfield(fxyze,ndim,1,'E1','EandB','EMF/')
         call wfield(fxyze,ndim,2,'E2','EandB','EMF/')
         call wfield1(qe,'rho','currents','e-CURRENT/')
         if (adiabatic_electrons) then
            call gpu_copyout(qtot,g_ae_phi,nbr(nxe*nypmx))
            call wfield1(qtot,'phi','currents','e-CURRENT/')
         endif
         if (movion) then
            call gpu_copyout(qi,g_qi,nbr(nxe*nypmx))
            call wfield1(qi,'rho','currents','i-CURRENT/')
         endif
         if (heat_flux) then
            call GPU_HF_WRITE(hfe,affp/volume,1.,0.,pp,ntime,            &
     &'e-CURRENT/',noff,nyp,nx,ny,delta,kstrt,nvp,tdiag)
            call GPU_HF_WRITE(hfi,affp/(volume*ionization_state),        &
     &mi_real,0.,pp,ntime,'i-CURRENT/',noff,nyp,nx,ny,delta,kstrt,nvp,   &
     &tdiag)
         endif
         if (phase_space .and. adiabatic_electrons) then
            call ion_phase()
         else if (phase_space) then
            call gpu_ppart_copyout(ppart,g_ppart,idimp,nppmx0,mxyp1)
            call gpu_copyout(kpic,g_kpic,nbi(mxyp1))
            pmax_ps = phase_pmax
            if (pmax_ps <= 0.) pmax_ps = 1.5*max(abs(px0)+4.*vtx,1.)
            allocate(hps(nx,phase_np),wps(nx,phase_np))
            write (cps,'(i8.8)') ntime
            hps = 0.d0
            call DIAG_PHASE_BIN(hps,ppart,kpic,idimp,nppmx0,mxyp1,nx,     &
     &phase_np,delta(1),pmax_ps,tdiag)
            call PPDSUM(hps,wps,nx*phase_np)
            if (kstrt==1) call DIAG_PHASE_WRITE('results/phase_x_px_ele_'&
     &//cps//'.bin',hps,nx,phase_np,phtime,nx*delta(1),pmax_ps)
            deallocate(hps,wps)
         endif
         call dtimer(dtime,itime,1)
         tdiag = tdiag + real(dtime)
      endif
!
! driver, then push and sort
      if ((.not. adiabatic_electrons) .and. (e0 /= 0.) .and.             &
     &    ((t_drive <= 0.) .or.                         &
     &    (real(ntime)*dt < t_drive))) then
         call cgpu_es_driver(g_fxyze,nx,nyp,noff,nxe,delta(1),delta(2),  &
     &e0,ak,real(cos(dble(omega0)*dble(ntime)*dble(dt))),                 &
     &real(sin(dble(omega0)*dble(ntime)*dble(dt))),yc,w0)
      endif
      call dtimer(dtime,itime,-1)
      if (.not. adiabatic_electrons)                                     &
     &call cgpuppgppush2l(g_ppart,g_fxyze,g_kpic,noff,nyp,qbme,dt,g_ek,  &
     &idimp,nppmx0,nx,ny,mx,my,nxe,nypmx,mx1,mxyp1,delta(1),delta(2))
      wke = real(gpu_dsum(g_ek,int(mxyp1,c_long)))
      if (adiabatic_electrons) wke = wfree
      wki = 0.
      if (movion) then
         call cgpuppgppush2l(g_pparti,g_fxyze,g_kpici,noff,nyp,qbmi,dt,  &
     &g_eki,idimp,nppmx0i,nx,ny,mx,my,nxe,nypmx,mx1,mxyp1,delta(1),      &
     &delta(2))
         wki = mi*real(gpu_dsum(g_eki,int(mxyp1,c_long)))
      endif
      call gpu_sync()
      call dtimer(dtime,itime,1)
      tpush = tpush + real(dtime)
      if (.not. adiabatic_electrons)                                     &
     &call GPU_PORDER2L(g_ppart,g_kpic,noff,nyp,kstrt,nvp,idimp,nppmx0,  &
     &nx,ny,mx,my,mx1,myp1,npbmx,ntmaxp,nbmaxp,delta,tsort,tmov)
      if (movion) call GPU_PORDER2L(g_pparti,g_kpici,noff,nyp,kstrt,nvp, &
     &idimp,nppmx0i,nx,ny,mx,my,mx1,myp1,npbmxi,ntmaxpi,nbmaxpi,delta,    &
     &tsort,tmov)
! collisions in the cells of each tile, right after the sort
      if (collisions .and. (mod(n,ncoll) == 0)) call GPU_COLL_STEP(       &
     &g_ppart,g_kpic,g_pparti,g_kpici,dt*ncoll,n,noff,idimp,nppmx0,       &
     &nppmx0i,mx,my,mx1,mxyp1,delta,tcoll)
      if (nfv > 0) then
         if (mod(n,nfv) == 0) call GPU_FV_WRITE(g_ppart,g_kpic,           &
     &dble(n)*dble(dt),idimp,nppmx0,mxyp1,kstrt)
      endif
      if (nmo > 0) then
         if (mod(n,nmo) == 0) call GPU_MOM_WRITE(g_ppart,g_kpic,          &
     &dble(n)*dble(dt),mom_nx,idimp,nppmx0,nx,mx,mx1,mxyp1,delta(1),kstrt)
      endif
!
! energies and mode history, every step
      wtot = 0.d0
      wtot(1) = we; wtot(2) = wke; wtot(3) = wki
      wtot(4) = real(ek); wtot(5) = aimag(ek)
      wtot(6) = real(rk); wtot(7) = aimag(rk)
      call PPDSUM(wtot,work,8)
      if (kstrt==1) then
         drv = 0.d0
         if ((t_drive <= 0.) .or. (real(ntime)*dt < t_drive))             &
     &      drv = e0*sin(-dble(omega0)*dble(ntime)*dble(dt))
         wt8 = wtot(1) + wtot(2) + wtot(3)
         write (uen,'(5es16.8)') phtime, wtot(1), wtot(2), wtot(3), wt8
         write (umo,'(6es16.8)') phtime, wtot(4), wtot(5), wtot(6),       &
     &wtot(7), drv
      endif
      phtime = phtime + dt
      enddo
      ntime = ntime + 1
      call dtimer(dtime,ltime,1)
      tloop = real(dtime)
!
      if (kstrt==1) then
         close(uen); close(umo)
         write (*,*)
         write (*,'(a,3es14.6)') ' final field, kinetic, total energy: ',&
     &wtot(1), wtot(2)+wtot(3), wt8
         write (*,*) 'initialization time = ', tinit
         write (*,*) 'deposit time = ', tdpost
         write (*,*) 'guard time = ', tguard
         write (*,*) 'solver time = ', tfield
         write (*,*) 'fft and transpose time = ', tfft(1), tfft(2)
         write (*,*) 'push time = ', tpush
         write (*,*) 'particle move time = ', tmov
         write (*,*) 'sort time = ', tsort
         write (*,*) 'collision time = ', tcoll
         write (*,*) 'diagnostic time = ', tdiag
         write (*,*) 'total loop time = ', tloop
         wt8 = 1.0d9/(dble(nloop)*np)
         write (*,*) 'Push Time (nsec/particle/step) = ', tpush*wt8
         write (*,*) 'Deposit Time (nsec/particle/step) = ', tdpost*wt8
         write (*,*) 'Sort Time (nsec/particle/step) = ',                 &
     &(tsort+tmov)*wt8
         write (*,*) 'Collision Time (nsec/particle/step) = ', tcoll*wt8
      endif
      call PPEXIT()
!
      contains
!
      subroutine ion_phase()
! x-vx phase space of the ions, velocity range +-phase_pmax or automatic
      pmax_ps = phase_pmax
      if (pmax_ps <= 0.) pmax_ps = abs(px0) + 5.*vtxi + 2.*vtx*sqrt(qbmi)
      call gpu_ppart_copyout(pparti,g_pparti,idimp,nppmx0i,mxyp1)
      call gpu_copyout(kpici,g_kpici,nbi(mxyp1))
      allocate(hps(nx,phase_np),wps(nx,phase_np))
      write (cps,'(i8.8)') ntime
      hps = 0.d0
      call DIAG_PHASE_BIN(hps,pparti,kpici,idimp,nppmx0i,mxyp1,nx,       &
     &phase_np,delta(1),pmax_ps,tdiag)
      call PPDSUM(hps,wps,nx*phase_np)
      if (kstrt==1) call DIAG_PHASE_WRITE('results/phase_x_px_ion_'//    &
     &cps//'.bin',hps,nx,phase_np,phtime,nx*delta(1),pmax_ps)
      deallocate(hps,wps)
      end subroutine
!
      subroutine dalloc(g,nbytes)
! allocates zeroed GPU memory, stops on failure
      type(c_ptr), intent(inout) :: g
      integer(c_long), intent(in) :: nbytes
      integer :: ierr1
      ierr1 = 0
      call gpu_malloc(g,nbytes,ierr1)
      if (ierr1 /= 0) then
         write (*,*) kstrt, 'GPU memory allocation failed: ', nbytes,    &
     &'bytes'
         call PPABORT()
         stop
      endif
      end subroutine
!
      subroutine wfield(f,nc,ic,rec,fbase,fpath)
! writes component ic of f(nc,nxe,nypmx) as an openPMD record
      integer, intent(in) :: nc, ic
      real, dimension(nc,nxe,nypmx), intent(in) :: f
      character(len=*), intent(in) :: rec, fbase, fpath
      if (.not. field_dumps) return
      do ix = 1, nx
         do iy = 1, nyp
            sfield(ix,iy) = f(ic,ix,iy)
         end do
      end do
      call file%new(iter=ntime, basePath='MS', axisLabels=(/'x','y'/), &
     &   gridSpacing = real(delta,4), position=(/ 0.0_4, 0.0_4 /),     &
     &   gridGlobalOffset=(/ 0.0d0, 0.0d0 /) , records=rec,            &
     &   filenamebase = fbase, filepath=fpath )
      call pwfield(pp,file,sfield,(/nx,ny/),(/nx,nyp/),(/0,noff/),ierr)
      end subroutine
!
      subroutine wfield1(f,rec,fbase,fpath)
! writes the scalar f(nxe,nypmx) as an openPMD record
      real, dimension(nxe,nypmx), intent(in) :: f
      character(len=*), intent(in) :: rec, fbase, fpath
      call wfield(f,1,1,rec,fbase,fpath)
      end subroutine
!
      end program upic_es_gpu
