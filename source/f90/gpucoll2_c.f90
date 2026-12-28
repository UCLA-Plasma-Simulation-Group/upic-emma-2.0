!> @file gpucoll2_c.f90
!> @brief Binary Coulomb collisions on the GPU (kernels in
!> source/cuda/gpucoll2.cu): set-up, one collision step, and the f(|v-<v>|)
!> diagnostic, for upic-es-gpu and upic-emma-gpu.
!>
!> @details Pairs are made inside each cell of a tile.  Call GPU_COLL_STEP
!> right after the tile sort of all species.  Species: electrons (charge -1,
!> mass 1, weight 1) and one ion species of charge Z, mass mi, with as many
!> macro particles as electrons and therefore a weight 1/Z; or immobile
!> ions (no pairs: scattering centres of infinite mass).
!>
!> Deck: \#collisions, \#omega_pe_MKS (rad/s, box-averaged electron density),
!> \#coulomb_log (> 0, the same for all pairs), \#ncoll, \#Delta_t_fv, and
!> \#Te_keV in upic-es (gives the cell size in metres).
      module gpucoll2_c
      use iso_c_binding
      use gpulib2_c
      implicit none
      private
      public :: GPU_COLL_INIT, GPU_COLL_STEP, GPU_FV_INIT, GPU_FV_WRITE
      public :: GPU_MOM_INIT, GPU_MOM_WRITE
!
      interface
         function cgpucoll_available() bind(C,name='cgpucoll_available')
         import :: c_int
         integer(c_int) :: cgpucoll_available
         end function
         subroutine cgpucellsort2l(ppart,kpic,idx,cst,noff,idimp,nppmx,mx&
     &,my,mx1,mxyp1,dlx,dly) bind(C,name='cgpucellsort2l')
         import :: c_ptr, c_int, gp
         type(c_ptr), value :: ppart, kpic, idx, cst
         integer(c_int), value :: noff, idimp, nppmx, mx, my, mx1, mxyp1
         real(gp), value :: dlx, dly
         end subroutine
         subroutine cgpucollsame2l(ppart,idx,cst,cs,am,idimp,nppmx,nc,    &
     &mxyp1,relativity,k0,k1) bind(C,name='cgpucollsame2l')
         import :: c_ptr, c_int, c_double, gp
         type(c_ptr), value :: ppart, idx, cst
         real(c_double), value :: cs
         real(gp), value :: am
         integer(c_int), value :: idimp, nppmx, nc, mxyp1, relativity
         integer(c_int), value :: k0, k1
         end subroutine
         subroutine cgpucollinter2l(part1,part2,idx1,idx2,cst1,cst2,cs,   &
     &am1,am2,w1,w2,idimp,nppmx1,nppmx2,nc,mxyp1,relativity,k0,k1)         &
     &bind(C,name='cgpucollinter2l')
         import :: c_ptr, c_int, c_double, gp
         type(c_ptr), value :: part1, part2, idx1, idx2, cst1, cst2
         real(c_double), value :: cs
         real(gp), value :: am1, am2, w1, w2
         integer(c_int), value :: idimp, nppmx1, nppmx2, nc, mxyp1
         integer(c_int), value :: relativity, k0, k1
         end subroutine
         subroutine cgpucollfix2l(ppart,kpic,dni,cs,idimp,nppmx,mxyp1,    &
     &relativity,k0,k1) bind(C,name='cgpucollfix2l')
         import :: c_ptr, c_int, c_double
         type(c_ptr), value :: ppart, kpic, dni
         real(c_double), value :: cs
         integer(c_int), value :: idimp, nppmx, mxyp1, relativity, k0, k1
         end subroutine
         subroutine cgpufvmom(ppart,kpic,tmom,v0,mom,idimp,nppmx,mxyp1)   &
     &bind(C,name='cgpufvmom')
         import :: c_ptr, c_int, c_double
         type(c_ptr), value :: ppart, kpic, tmom
         real(c_double) :: v0(3), mom(7)
         integer(c_int), value :: idimp, nppmx, mxyp1
         end subroutine
         subroutine cgpufvhist(ppart,kpic,hist,v0,vmax,nb,idimp,nppmx,    &
     &mxyp1) bind(C,name='cgpufvhist')
         import :: c_ptr, c_int, c_double
         type(c_ptr), value :: ppart, kpic, hist
         real(c_double) :: v0(3)
         real(c_double), value :: vmax
         integer(c_int), value :: nb, idimp, nppmx, mxyp1
         end subroutine
         subroutine cgpumomx(ppart,kpic,cm,xm,nxm,idimp,nppmx,nx,mx,mx1, &
     &mxyp1,dlx,ci) bind(C,name='cgpumomx')
         import :: c_ptr, c_int, c_double, gp
         type(c_ptr), value :: ppart, kpic, cm
         real(c_double) :: xm(*)
         integer(c_int), value :: nxm, idimp, nppmx, nx, mx, mx1, mxyp1
         real(gp), value :: dlx, ci
         end subroutine
      end interface
!
      integer, parameter :: nbfv = 240, ufv = 23
! unit of results/moments_x.bin (newunit: 24 is results/lineouts.bin)
      integer, save :: umo2 = -1
      double precision, parameter :: pi = 3.141592653589793d0
! c0/ppc0 : lnL/(4 pi n0 L**3) / (macro electrons per cell)
      double precision, save :: c0p = 0.d0, dz = 1.d0, dmi = 0.d0
      double precision, save :: vmfv = 0.d0, ppc = 1.d0
      logical, save :: lion = .false.
      integer, save :: irel = 0, irank = 0
      type(c_ptr), save :: g_idx, g_cst, g_idxi, g_csti, g_dni
      type(c_ptr), save :: g_tmom, g_hist, g_mom
!
      contains
!
      subroutine cstop(kstrt,msg)
      integer, intent(in) :: kstrt
      character(len=*), intent(in) :: msg
      if (kstrt==1) write (*,*) '#collisions: ', msg
      call PPABORT(); stop
      end subroutine
!
      subroutine cmalloc(g,nbytes,kstrt)
      type(c_ptr), intent(inout) :: g
      integer(c_long), intent(in) :: nbytes
      integer, intent(in) :: kstrt
      integer :: irc
      irc = 0
      call gpu_malloc(g,nbytes,irc)
      if (irc /= 0) then
         write (*,*) kstrt, 'collisions: GPU memory allocation failed'
         call PPABORT(); stop
      endif
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Checks the input, computes the constants, allocates memory.
      !> @param[in] omegap omega_pe in rad/s
      !> @param[in] ulen unit of length in units of c/omega_pe (EM: 1;
      !>        upic-es: sqrt(Te/mc**2)/ptx)
      !> @param[in] clog Coulomb logarithm
      !> @param[in] z ion charge, @param[in] ami ion mass / m_e
      !> @param[in] ppc0 macro electrons per cell (box average)
      !> @param[in] vth electron thermal velocity, @param[in] dtc time
      !>        between collisions (for the messages only)
      !> @param[in] kpic0 host electrons per tile at t = 0: density of
      !>        immobile ions, when kfrozen
      subroutine GPU_COLL_INIT(omegap,ulen,clog,z,ami,movion,relativity, &
     &ppc0,vth,dtc,nppmx,nppmxi,mx,my,mxyp1,kpic0,kfrozen,nx,nyp,mx1,    &
     &kstrt)
      real, intent(in) :: omegap, ulen, clog, z, ami, vth, dtc
      logical, intent(in) :: movion, kfrozen
      integer, intent(in) :: relativity, nppmx, nppmxi, mx, my, mxyp1
      integer, intent(in) :: nx, nyp, mx1, kstrt
      double precision, intent(in) :: ppc0
      integer, dimension(:), intent(in) :: kpic0
      double precision :: dn, al, an, sei
      real, dimension(mxyp1) :: dni
      integer(c_long) :: nl
      integer :: k, ncx, ncy
      if (cgpucoll_available() == 0) call cstop(kstrt,                    &
     &'not in this (Kokkos) build; use the CUDA version')
      if (omegap <= 0.) call cstop(kstrt,'#omega_pe_MKS must be > 0')
      if (clog <= 0.) call cstop(kstrt,'#coulomb_log must be > 0')
      if ((z < 1.) .or. (abs(z-nint(z)) > 1.e-5)) call cstop(kstrt,       &
     &'#ionization_state must be an integer >= 1')
      if (mx*my < gpu_getgbsize()/32) call cstop(kstrt,'tile too small')
      al = dble(ulen)*2.99792458d8/dble(omegap)
      dn = dble(omegap)**2*8.8541878d-12*9.1093837d-31/                   &
     &(1.60217663d-19)**2
      an = dn*al**3
      ppc = ppc0
      c0p = dble(clog)/(4.d0*pi*an)/ppc0
      dz = z; dmi = ami; lion = movion; irel = relativity
      irank = kstrt - 1
      nl = int(mxyp1,c_long)*4_c_long
      call cmalloc(g_idx,int(nppmx,c_long)*nl,kstrt)
      call cmalloc(g_cst,int(mx*my+1,c_long)*nl,kstrt)
      if (movion) then
         call cmalloc(g_idxi,int(nppmxi,c_long)*nl,kstrt)
         call cmalloc(g_csti,int(mx*my+1,c_long)*nl,kstrt)
      else
! immobile ions: 1 (uniform background), or the initial electrons
         dni = 1.
         if (kfrozen) then
            do k = 1, mxyp1
               ncx = min(mx,nx - mx*mod(k-1,mx1))
               ncy = min(my,nyp - my*((k-1)/mx1))
               dni(k) = real(dble(kpic0(k))/(dble(ncx*ncy)*ppc0))
            end do
         endif
         call cmalloc(g_dni,nbr(mxyp1),kstrt)
         call gpu_copyin(g_dni,dni,nbr(mxyp1))
      endif
      if (kstrt==1) then
         write (*,'(a,es10.3,a,es10.3,a)') ' collisions: n_e = ',dn*1.d-6&
     &, ' cm^-3, unit of length = ', al, ' m'
         write (*,'(a,f7.3,a,f5.1,a,l2,a,f8.1)') '   lnL = ', clog,       &
     &',  Z = ', z, ',  mobile ions = ', movion, ',  electrons per cell =',&
     &ppc0
         if (vth > 0.) then
            write (*,'(a,es10.3)') '   nu_ei/omega_pe (Braginskii) = ',   &
     &c0p*ppc0*dz/dble(vth)**3*sqrt(2.d0/pi)/3.d0
! mean (1 - cos chi) per collision step at the thermal velocity
            sei = c0p*ppc0*dz*dble(dtc)/dble(vth)**3
            if (movion) sei = sei*dz
            write (*,'(a,es10.3)') '   s_ei per collision step at v_te = '&
     &, sei
! slow electrons turn by more than s in one step: fit to test_coll
            write (*,'(a,f5.1,a)') '   e-i exchange lost by the finite '&
     &//'step: about ', 50.d0*min(sei,1.d0)**0.6d0, ' %'
            if (sei > 0.02d0) write (*,*) '  warning: use a smaller ',    &
     &'#ncoll (or #dt) if this is too much'
         endif
      endif
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief One collision step over the time dtc: e-e, then e-i, i-i
      !> (or electrons on immobile ions).  nstep must differ at each call.
      subroutine GPU_COLL_STEP(g_ppart,g_kpic,g_pparti,g_kpici,dtc,nstep,&
     &noff,idimp,nppmx,nppmxi,mx,my,mx1,mxyp1,delta,tcoll)
      type(c_ptr), intent(in) :: g_ppart, g_kpic, g_pparti, g_kpici
      real, intent(in) :: dtc
      integer, intent(in) :: nstep, noff, idimp, nppmx, nppmxi, mx, my
      integer, intent(in) :: mx1, mxyp1
      real, dimension(2), intent(in) :: delta
      real, intent(inout) :: tcoll
      double precision :: c, dtime
      integer, dimension(4) :: itime
      integer :: nc, k1
      call dtimer(dtime,itime,-1)
      c = c0p*dble(dtc)
      nc = mx*my
      k1 = 8*irank
      call cgpucellsort2l(g_ppart,g_kpic,g_idx,g_cst,noff,idimp,nppmx,mx,&
     &my,mx1,mxyp1,delta(1),delta(2))
      call cgpucollsame2l(g_ppart,g_idx,g_cst,c,1.0,idimp,nppmx,nc,mxyp1,&
     &irel,nstep,k1+1)
      if (lion) then
         call cgpucellsort2l(g_pparti,g_kpici,g_idxi,g_csti,noff,idimp,  &
     &nppmxi,mx,my,mx1,mxyp1,delta(1),delta(2))
         call cgpucollinter2l(g_ppart,g_pparti,g_idx,g_idxi,g_cst,g_csti,&
     &c*dz**2,1.0,real(dmi),1.0,real(1.d0/dz),idimp,nppmx,nppmxi,nc,     &
     &mxyp1,irel,nstep,k1+2)
         call cgpucollsame2l(g_pparti,g_idxi,g_csti,c*dz**3,real(dmi),   &
     &idimp,nppmxi,nc,mxyp1,irel,nstep,k1+3)
      else
         call cgpucollfix2l(g_ppart,g_kpic,g_dni,c*ppc*dz,idimp,nppmx,   &
     &mxyp1,irel,nstep,k1+4)
      endif
      call gpu_sync()
      call dtimer(dtime,itime,1)
      tcoll = tcoll + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Opens results/fv_ele.dat; histogram range 12 vth (or 1).
      subroutine GPU_FV_INIT(vth,mxyp1,kstrt)
      real, intent(in) :: vth
      integer, intent(in) :: mxyp1, kstrt
      if (cgpucoll_available() == 0) call cstop(kstrt,                    &
     &'#Delta_t_fv is not in this (Kokkos) build')
      vmfv = 12.d0*dble(vth)
      if (vmfv <= 0.d0) vmfv = 1.d0
      call cmalloc(g_tmom,56_c_long*mxyp1,kstrt)
      call cmalloc(g_hist,nbi(nbfv),kstrt)
      if (kstrt==1) then
         open(ufv,file='results/fv_ele.dat',status='replace')
         write (ufv,'(a)') '# per line: t, <vx>,<vy>,<vz>, <wx^2>,<wy^2>,'&
     &//'<wz^2>, <w^4>, vmax, then counts of w=|v-<v>| in equal bins '//  &
     &'(v = momentum/mass in the EM code)'
      endif
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Adds one line (time t) to results/fv_ele.dat; all ranks.
      subroutine GPU_FV_WRITE(g_ppart,g_kpic,t,idimp,nppmx,mxyp1,kstrt)
      type(c_ptr), intent(in) :: g_ppart, g_kpic
      double precision, intent(in) :: t
      integer, intent(in) :: idimp, nppmx, mxyp1, kstrt
      double precision, dimension(8) :: s, w
      double precision, dimension(3) :: v0
      double precision, dimension(nbfv) :: h, wh
      integer, dimension(nbfv) :: ih
      integer, dimension(mxyp1) :: kp
      call gpu_copyout(kp,g_kpic,nbi(mxyp1))
      v0 = 0.d0
      call cgpufvmom(g_ppart,g_kpic,g_tmom,v0,s,idimp,nppmx,mxyp1)
      s(8) = sum(dble(kp))
      call PPDSUM(s,w,8)
      v0 = s(1:3)/s(8)
      call cgpufvmom(g_ppart,g_kpic,g_tmom,v0,s,idimp,nppmx,mxyp1)
      s(8) = sum(dble(kp))
      call PPDSUM(s,w,8)
      call gpu_zero(g_hist,nbi(nbfv))
      call cgpufvhist(g_ppart,g_kpic,g_hist,v0,vmfv,nbfv,idimp,nppmx,    &
     &mxyp1)
      call gpu_copyout(ih,g_hist,nbi(nbfv))
      h = dble(ih)
      call PPDSUM(h,wh,nbfv)
      if (kstrt==1) then
         write (ufv,'(9es15.7,240f12.0)') t, v0, s(4:7)/s(8), vmfv, h
         flush(ufv)
      endif
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Opens results/moments_x.bin: little-endian stream; header of 4
      !> doubles (1.0, nxm, box length, 8), then records of 1 + 8*nxm doubles:
      !> t, and for each bin the sums of 1, vx, vy, vz, vx^2, vy^2, vz^2, vx v^2.
      !> Relativistic (ci > 0 in GPU_MOM_WRITE): v = u/gamma, u v in place of the
      !> squares, and v^2 = 2(gamma-1)c^2 in the last sum.
      subroutine GPU_MOM_INIT(nxm,nx,mx,mxyp1,xlen,kstrt)
      integer, intent(inout) :: nxm
      integer, intent(in) :: nx, mx, mxyp1, kstrt
      real, intent(in) :: xlen
      if (cgpucoll_available() == 0) call cstop(kstrt,                    &
     &'#Delta_t_mom is not in this (Kokkos) build')
      nxm = max(1,min(nxm,nx))
      call cmalloc(g_mom,64_c_long*mx*mxyp1,kstrt)
      if (kstrt==1) then
         open(newunit=umo2,file='results/moments_x.bin',status='replace',         &
     &access='stream',form='unformatted')
         write (umo2) 1.d0, dble(nxm), dble(xlen), 8.d0
      endif
      end subroutine
!
      subroutine GPU_MOM_WRITE(g_ppart,g_kpic,t,nxm,idimp,nppmx,nx,mx,mx1,&
     &mxyp1,dlx,kstrt,ci)
      type(c_ptr), intent(in) :: g_ppart, g_kpic
      double precision, intent(in) :: t
      integer, intent(in) :: nxm, idimp, nppmx, nx, mx, mx1, mxyp1, kstrt
      real, intent(in) :: dlx
      real, intent(in), optional :: ci
      real(gp) :: aci
      double precision, dimension(8*nxm) :: xm, w
      aci = 0.
      if (present(ci)) aci = ci
      call cgpumomx(g_ppart,g_kpic,g_mom,xm,nxm,idimp,nppmx,nx,mx,mx1,   &
     &mxyp1,dlx,aci)
      call PPDSUM(xm,w,8*nxm)
      if (kstrt==1) then
         write (umo2) t, xm
         flush(umo2)
      endif
      end subroutine
      end module gpucoll2_c
