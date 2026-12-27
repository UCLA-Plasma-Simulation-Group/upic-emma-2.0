!> @file upic-es.f90
!> @brief Main program of upic-es, the 2D electrostatic MPI/OpenMP PIC code of
!> UPIC-EMMA, with an external driver field for plasma waves.

!-----------------------------------------------------------------------
      !> @brief upic-es: 2D (2-1/2 velocity) electrostatic, non-relativistic
      !> MPI/OpenMP particle-in-cell code.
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
      !>     binary collisions (modmpcoll2) if \#collisions
      !>  5. energies (results/es_energy.dat) and the Fourier mode
      !>     kx = 2 pi modes/nx, ky = 0 of E_x and of the charge density
      !>     (results/es_mode.dat), every step.
      program upic_es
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
      use modadiabatic2
      use modmpcoll2
      use modmpheat2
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
      integer :: nppmxi, nppmx0i, ntmaxpi, npbmxi, nbmaxpi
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
! heat flux and temperature on the grid
      type(hf_accum) :: hfe, hfi
! electron moments along x: sums, work array, samples, sum of the times
      double precision, dimension(:,:), allocatable :: hmo, wmo
      integer :: nsamp = 0
      double precision :: tsamp = 0.d0
! binary collisions
      type(coll_species), dimension(2) :: csp
      real, dimension(2,2) :: clnl
      real :: tcoll = 0., dtc
      integer :: z_ion
      real, dimension(:,:), allocatable :: qbn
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
!
      call dtimer(dtime,itime,-1)
      call read_input_deck()
      call grid_cells(nx,ny,ierr_grid)
      call PPINIT2(idproc,nvp)
      kstrt = idproc + 1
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
! charge number of the ions, an integer; unused by an immobile background
! without collisions
      z_ion = 1; ierr = 0
      if (movion .or. collisions) call ion_charge(z_ion,ierr)
      if (ierr /= 0) then
         if (kstrt==1) write (*,*) '#ionization_state (Z) must be an ',   &
     &'integer of at least 1: ', ionization_state
         call PPEXIT(); stop
      endif
      mi = mi_real/z_ion
      qmi = 1.0; qbmi = qmi/mi
      vtxi = vtx*sqrt(Ti_Te/mi_real); vtyi = vty*sqrt(Ti_Te/mi_real)
      vtzi = vtz*sqrt(Ti_Te/mi_real)
! adiabatic electrons: Boltzmann fluid with Te = vtx**2 (m dx^2 omega_pe^2)
      if (adiabatic_electrons .and. ((.not. movion) .or. (vtx <= 0.))) then
         if (kstrt==1) write (*,*) '#adiabatic_electrons needs ',         &
     &'#moving_ions .true. and #ptx > 0'
         call PPEXIT(); stop
      endif
! collisions need omega_pe in s^-1, and the electron temperature to turn dx
! (the unit of length) into metres: ptx = vTe/(dx omega_pe), so that
! dx = sqrt(Te/mc^2)/ptx * c/omega_pe
      if (collisions) then
         if ((omega_pe_MKS <= 0.) .or. (Te_ae <= 0.) .or. (vtx <= 0.)     &
     &       .or. (ncoll < 1)) then
            if (kstrt==1) write (*,*) '#collisions needs #omega_pe_MKS',  &
     &' > 0, #Te_keV (or #Te) > 0, #ptx > 0 and #ncoll >= 1'
            call PPEXIT(); stop
         endif
         csp(1) = coll_species(z=-1,m=1.,w=affp/volume,vt=vtx)
         csp(2) = coll_species(z=z_ion,m=mi_real,w=affp/(volume*z_ion),   &
     &vt=vtxi)
         if (.not. movion) then
            csp(2)%vt = 0.; csp(2)%w = 0.
         endif
         if (adiabatic_electrons) csp(1)%w = 0.
         dtc = ncoll*dt
         call coll_setup(omega_pe_MKS,sqrt(Te_ae)/vtx,.false.,csp,        &
     &(/ 1., 1./z_ion /),coulomb_log,dtc,kstrt,clnl)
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
      kxp = (nxh - 1)/nvp + 1
      kyp = (ny - 1)/nvp + 1
      npmax = int((np/nvp)*part_factor) + 100
      myp1 = (nyp - 1)/my + 1; mxyp1 = mx1*myp1
      nterf = 0
      if (kstrt==1) then
         write (*,*) 'upic-es: 2D electrostatic PIC'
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
      if (adiabatic_electrons) call ae_init(vtx**2,0.,0.,quasineutral,    &
     &ae_tol,affp,ax,ay,mixup,sct,kx,ky,nx,ny,nxe,nye,kxp,kyp,kstrt,nvp,  &
     &noff,nyp,nypmx,es=.true.)
!
! load particles
      npp = 0
      ierr = 0
      if (.not. adiabatic_electrons)                                     &
     &call es_distr(part,edges,npp,vtx,vty,vtz,px0,py0,pz0,npx,npy,nx, &
     &ny,delta(1),delta(2),density_x,density_y,counter_stream,ierr,        &
     &temperature_x)
      if (ierr /= 0) then
         write (*,*) kstrt, 'electron load: part array too small, ierr = ',&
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
     &npy,nx,ny,delta(1),delta(2),density_x,density_y,.false.,ierr)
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
      qe = 0.
      if (.not. adiabatic_electrons)                                     &
     &call mppost2(ppart,qe,kpic,noff,qme,tdpost,mx,my,mx1,x,yp,delta)
      call wmpaguard2(qe,nyp,tguard,nx,kstrt,nvp)
      if (movion) then
         qi = 0.
         call mppost2(pparti,qi,kpici,noff,qmi,tdpost,mx,my,mx1,x,yp,    &
     &delta)
         call wmpaguard2(qi,nyp,tguard,nx,kstrt,nvp)
! adiabatic electrons: density from the ions and the driver potential
         if (adiabatic_electrons) then
            edr = 0.
            if ((t_drive <= 0.) .or. (real(ntime)*dt < t_drive)) edr = e0
            call ae_es_step(qi,qe,edr,ak,                                 &
     &real(cos(dble(omega0)*dble(ntime)*dble(dt))),                       &
     &real(sin(dble(omega0)*dble(ntime)*dble(dt))),yc,w0,delta,tfft,tfmov, &
     &ae_iter,wfree)
            wfree = wfree*volume
            ae_itmax = max(ae_itmax,ae_iter)
            if (store_cond .and. (kstrt==1)) then
               write (*,'(a,2i6)') ' adiabatic electrons: max Newton and '//&
     &'CG iterations since the last output: ', ae_itmax
               ae_itmax = 0
            endif
         endif
         qtot = qe + qi
      else
         if (ntime==0) then
            qbg = -qe
! electron density, in n0, that the immobile ions neutralize
            if (collisions) then
               allocate(qbn(nxe,nypmx))
! the deposit is per unit area: density = charge density*affp
               qbn = qbg*affp
               call wmpcguard2(qbn,nyp,tguard,nx,kstrt,nvp)
            endif
         endif
         qtot = qe + qbg
      endif
!
! field: forward FFT, Poisson equation, inverse FFT
      isign = -1
      call wmpfft2r(qtot,qt,noff,nyp,isign,mixup,sct,tfft,tfmov,nx,ny,  &
     &kstrt,nvp,kyp,nterf,ierr)
      call mppois2(qt,fxyt,ffc,we,tfield,nx,ny,kstrt,kx,ky)
      we = we*volume
      if (adiabatic_electrons) call ae_efield(fxyt,tfft,tfmov)
      rk = es_mode(qt,imode,kxp,kstrt)
      ek = es_mode(fxyt(1,:,:),imode,kxp,kstrt)
      isign = 1
      call wmpfft2rn(fxyze,fxyt,noff,nyp,isign,mixup,sct,tfft,tfmov,nx, &
     &ny,kstrt,nvp,kyp,nterf,ierr)
      call wmpncguard2(fxyze,nyp,tguard,nx,kstrt,nvp)
!
! moments along x, averaged over the samples since the last output
      if (moments .and. (.not. adiabatic_electrons)) then
         if (.not. allocated(hmo)) then
            allocate(hmo(nx,es_nmoments),wmo(nx,es_nmoments))
            hmo = 0.d0
         endif
         if ((mod(ntime,max(1,nmom)) == 0) .or. store_cond) then
            call dtimer(dtime,itime,-1)
            call es_moments(hmo,ppart,kpic,nx,mx,mx1,delta(1))
            nsamp = nsamp + 1; tsamp = tsamp + phtime
            call dtimer(dtime,itime,1)
            tdiag = tdiag + real(dtime)
         endif
         if (store_cond) then
            hmo = hmo/nsamp
            call PPDSUM(hmo,wmo,nx*es_nmoments)
            write (cps,'(i8.8)') ntime
            if (kstrt==1) call DIAG_PHASE_WRITE('results/moments_x_ele_'//&
     &cps//'.bin',hmo,nx,es_nmoments,real(tsamp/nsamp),nx*delta(1),0.)
            hmo = 0.d0; nsamp = 0; tsamp = 0.d0
         endif
      endif
!
! heat flux: a sample every nmom steps and at the output
      if (heat_flux .and. ((mod(ntime,max(1,nmom)) == 0) .or.            &
     &    store_cond)) then
         if (.not. adiabatic_electrons) call hf_sample(hfe,ppart,kpic,   &
     &noff,nyp,nx,mx,my,mx1,nxe,nypmx,delta,0.,tdiag)
         if (movion) call hf_sample(hfi,pparti,kpici,noff,nyp,nx,mx,my,  &
     &mx1,nxe,nypmx,delta,0.,tdiag)
      endif
!
! output
      if (store_cond) then
         call dtimer(dtime,itime,-1)
         if (kstrt==1) write (*,'(a,f12.4,a,i9)') ' t = ', phtime,        &
     &',  step ', ntime
         call wfield(fxyze,ndim,1,'E1','EandB','EMF/')
         call wfield(fxyze,ndim,2,'E2','EandB','EMF/')
         call wfield1(qe,'rho','currents','e-CURRENT/')
         if (adiabatic_electrons) call wfield1(ae_phi,'phi','currents',   &
     &'e-CURRENT/')
         if (movion) call wfield1(qi,'rho','currents','i-CURRENT/')
         if (heat_flux) then
            call hf_write(hfe,affp/volume,1.,0.,pp,ntime,'e-CURRENT/',   &
     &noff,nyp,nx,ny,delta,kstrt,nvp,tdiag)
            call hf_write(hfi,affp/(volume*z_ion),mi_real,0.,pp,ntime,   &
     &'i-CURRENT/',noff,nyp,nx,ny,delta,kstrt,nvp,tdiag)
         endif
         if (phase_space .and. adiabatic_electrons) then
            call ion_phase()
         else if (phase_space) then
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
         call es_driver_add(fxyze,nx,nyp,noff,delta,e0,ak,               &
     &real(cos(dble(omega0)*dble(ntime)*dble(dt))),                       &
     &real(sin(dble(omega0)*dble(ntime)*dble(dt))),yc,w0)
      endif
      wke = 0.
      if (.not. adiabatic_electrons)                                     &
     &call mpespushf2(ppart,fxyze,kpic,ncl,ihole,noff,nyp,qbme,dt,wke,   &
     &tpush,nx,ny,mx,my,mx1,x,y,delta,irc)
      if (.not. adiabatic_electrons)                                     &
     &call ompmove2(ppart,kpic,ncl,ihole,noff,nyp,tsort,tmov,kstrt,nvp,  &
     &nx,ny,mx,my,npbmx,nbmaxp,mx1,.true.,x,y,irc)
      if (adiabatic_electrons) wke = wfree
      wki = 0.
      if (movion) then
         call mpespushf2(pparti,fxyze,kpici,ncli,iholei,noff,nyp,qbmi,dt,&
     &wki,tpush,nx,ny,mx,my,mx1,x,y,delta,irc)
         call ompmove2(pparti,kpici,ncli,iholei,noff,nyp,tsort,tmov,     &
     &kstrt,nvp,nx,ny,mx,my,npbmxi,nbmaxpi,mx1,.true.,x,y,irc)
         wki = mi*wki
      endif
      if (irc /= 0) then
         write (*,*) kstrt, 'particle buffer overflow at step ', ntime,   &
     &': irc = ', irc, ' (increase tile_density)'
         call PPABORT(); stop
      endif
!
! binary collisions, particles sorted by tile
      if (collisions .and. (mod(n,ncoll) == 0)) then
         if (.not. adiabatic_electrons) then
            call mpcoll2_like(ppart,kpic,csp(1),clnl(1,1),dtc,            &
     &(/n,1/),noff,nyp,nx,mx,my,mx1,delta,tcoll)
            if (movion) then
               call mpcoll2_unlike(ppart,kpic,csp(1),pparti,kpici,csp(2), &
     &clnl(1,2),dtc,(/n,2/),noff,nyp,nx,mx,my,mx1,delta,tcoll)
            else
               call mpcoll2_fixed(ppart,kpic,csp(1),z_ion,qbn,clnl(1,2),  &
     &dtc,(/n,2/),noff,nyp,nx,mx,my,mx1,delta,tcoll)
            endif
         endif
         if (movion) call mpcoll2_like(pparti,kpici,csp(2),clnl(2,2),dtc, &
     &(/n,3/),noff,nyp,nx,mx,my,mx1,delta,tcoll)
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
         if (collisions) write (*,*) 'collision time = ', tcoll
         write (*,*) 'diagnostic time = ', tdiag
         write (*,*) 'total loop time = ', tloop
         wt8 = 1.0d9/(dble(nloop)*np)
         write (*,*) 'Push Time (nsec/particle/step) = ', tpush*wt8
         write (*,*) 'Deposit Time (nsec/particle/step) = ', tdpost*wt8
         write (*,*) 'Sort Time (nsec/particle/step) = ',                 &
     &(tsort+tmov)*wt8
      endif
      call PPEXIT()
!
      contains
!
      subroutine ion_phase()
! x-vx phase space of the ions, velocity range +-phase_pmax or automatic
      pmax_ps = phase_pmax
      if (pmax_ps <= 0.) pmax_ps = abs(px0) + 5.*vtxi + 2.*vtx*sqrt(qbmi)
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
      subroutine wfield(f,nc,ic,rec,fbase,fpath)
! writes component ic of f(nc,nxe,nypmx) as an openPMD record
      integer, intent(in) :: nc, ic
      real, dimension(nc,nxe,nypmx), intent(in) :: f
      character(len=*), intent(in) :: rec, fbase, fpath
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
      end program upic_es
