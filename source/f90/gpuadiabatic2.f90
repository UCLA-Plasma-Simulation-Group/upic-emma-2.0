!> @file gpuadiabatic2.f90
!> @brief GPU versions (CUDA and Kokkos) of the adiabatic electron fluid
!> (modadiabatic2.f90) and of the one-way absorbing boundary in x
!> (oneway_apply of modmpfieldpml2.f90).

!-----------------------------------------------------------------------
!> @brief Boltzmann electrons with a ponderomotive potential and a fluid
!> current on the GPU, and the \#BCx 2 boundary.
!>
!> @details See modadiabatic2 for the model.  GPU_AE_STEP follows ae_step
!> and density operation for operation; the arrays stay on the GPU and the
!> Newton and conjugate-gradient iterations are controlled from here with the
!> global sums and maxima.  In single precision the tolerance is at least
!> 1.2e-5 (100 times the rounding unit), and the Newton iterations also stop
!> when the residual no longer falls: it has then reached the rounding error
!> of k^2 phi.  Kernels: source/cuda/gpuae2.cu, source/kokkos/kkae2.cpp.
      module gpuadiabatic2
      use iso_c_binding
      use gpulib2_c
      use gpufield2_c
      use gpplib2
      use mpplib2, only: PPDSUM, PPDMAX
      implicit none
      private
      public :: GPU_AE_INIT, GPU_AE_STEP, g_ae_phi
      public :: GPU_AE_ES_STEP, GPU_AE_EFIELD
      public :: GPU_ONEWAY_SETUP, GPU_ONEWAY_APPLY
!
      interface
         subroutine cgpu_ae_vecpot(akt,bxyz,kx,ky,nx,ny,nye,kxp,joff)    &
     &bind(C,name='cgpu_ae_vecpot')
         import :: c_ptr, c_int
         type(c_ptr), value :: akt, bxyz, kx, ky
         integer(c_int), value :: nx, ny, nye, kxp, joff
         end subroutine
!
         subroutine cgpu_ae_aint(akt,aprev,eprev,exyz,dth,first,nye,kxp) &
     &bind(C,name='cgpu_ae_aint')
         import :: c_ptr, c_int, gp
         type(c_ptr), value :: akt, aprev, eprev, exyz
         real(gp), value :: dth
         integer(c_int), value :: first, nye, kxp
         end subroutine
!
         subroutine cgpu_ae_up(ub1,ub2,gam,avec,evec,umode,first,r,w0,dt,&
     &nx,nyp,nxe) bind(C,name='cgpu_ae_up')
         import :: c_ptr, c_int, gp
         type(c_ptr), value :: ub1, ub2, gam, avec, evec
         integer(c_int), value :: umode, first, nx, nyp, nxe
         real(gp), value :: r, w0, dt
         end subroutine
!
         subroutine cgpu_ae_add(qe,cue,wd,gam,avec,nx,nyp,nxe)           &
     &bind(C,name='cgpu_ae_add')
         import :: c_ptr, c_int
         type(c_ptr), value :: qe, cue, wd, gam, avec
         integer(c_int), value :: nx, nyp, nxe
         end subroutine
!
         subroutine cgpu_ae_kmul(f,mode,c,ax,ay,kx,ky,nx,ny,nye,kxp,joff)&
     &bind(C,name='cgpu_ae_kmul')
         import :: c_ptr, c_int, gp
         type(c_ptr), value :: f, kx, ky
         real(gp), value :: c, ax, ay
         integer(c_int), value :: mode, nx, ny, nye, kxp, joff
         end subroutine
!
         subroutine cgpu_ae_phi0(phi,wd,ub2,qis,qneut,te,qmean,nx,nyp,  &
     &nxe) bind(C,name='cgpu_ae_phi0')
         import :: c_ptr, c_int, gp
         type(c_ptr), value :: phi, wd, ub2, qis
         real(gp), value :: te, qmean
         integer(c_int), value :: qneut, nx, nyp, nxe
         end subroutine
!
         subroutine cgpu_ae_bexp(wd,phi,ub2,te,nx,nyp,nxe)               &
     &bind(C,name='cgpu_ae_bexp')
         import :: c_ptr, c_int, gp
         type(c_ptr), value :: wd, phi, ub2
         real(gp), value :: te
         integer(c_int), value :: nx, nyp, nxe
         end subroutine
!
         subroutine cgpu_ae_exp(wd,wmax,nx,nyp,nxe)                      &
     &bind(C,name='cgpu_ae_exp')
         import :: c_ptr, c_int, gp
         type(c_ptr), value :: wd
         real(gp), value :: wmax
         integer(c_int), value :: nx, nyp, nxe
         end subroutine
!
         subroutine cgpu_ae_resid(wr,wc,qis,wd,wq,affp,te,nx,nyp,nxe)    &
     &bind(C,name='cgpu_ae_resid')
         import :: c_ptr, c_int, gp
         type(c_ptr), value :: wr, wc, qis, wd, wq
         real(gp), value :: affp, te
         integer(c_int), value :: nx, nyp, nxe
         end subroutine
!
         subroutine cgpu_ae_w12(w1,w2,wc,cbar,nx,nyp,nxe)                &
     &bind(C,name='cgpu_ae_w12')
         import :: c_ptr, c_int, gp
         type(c_ptr), value :: w1, w2, wc
         real(gp), value :: cbar
         integer(c_int), value :: nx, nyp, nxe
         end subroutine
!
         subroutine cgpu_ae_axpby(z,x,y,a,b,usey,nx,nyp,nxe)             &
     &bind(C,name='cgpu_ae_axpby')
         import :: c_ptr, c_int, gp
         type(c_ptr), value :: z, x, y
         real(gp), value :: a, b
         integer(c_int), value :: usey, nx, nyp, nxe
         end subroutine
!
         function cgpu_ae_reduce(a,b,mode,nx,nyp,nxe)                    &
     &bind(C,name='cgpu_ae_reduce')
         import :: c_ptr, c_int, c_double
         type(c_ptr), value :: a, b
         integer(c_int), value :: mode, nx, nyp, nxe
         real(c_double) :: cgpu_ae_reduce
         end function
!
         subroutine cgpu_ae_esdrive(ub2,e0,ak,cwt,swt,yc,w0,dlx,dly,noff,&
     &nx,nyp,nxe) bind(C,name='cgpu_ae_esdrive')
         import :: c_ptr, c_int, gp
         type(c_ptr), value :: ub2
         real(gp), value :: e0, ak, cwt, swt, yc, w0, dlx, dly
         integer(c_int), value :: noff, nx, nyp, nxe
         end subroutine
!
         subroutine cgpu_ae_gradk(fxyt,ft,kx,ky,nx,ny,nye,kxp,joff)      &
     &bind(C,name='cgpu_ae_gradk')
         import :: c_ptr, c_int
         type(c_ptr), value :: fxyt, ft, kx, ky
         integer(c_int), value :: nx, ny, nye, kxp, joff
         end subroutine
!
         subroutine cgpu_oneway(er,br,owx,ci,nx,nyp,nxe)                 &
     &bind(C,name='cgpu_oneway')
         import :: c_ptr, c_int, gp
         type(c_ptr), value :: er, br, owx
         real(gp), value :: ci
         integer(c_int), value :: nx, nyp, nxe
         end subroutine
      end interface
!
! model parameters and grid, as in modadiabatic2
      real, save :: te = 1.0, tau = 0.0, tol = 1.0e-6, affp0 = 1.0
      real, save :: ax0 = 0.0, ay0 = 0.0, w0l = 0.0
      integer, save :: umode = 1
      logical, save :: qneut = .false., first = .true.
      integer, save :: nx0, ny0, nxe0, nye0, kxp0, kyp0, kstrt0, nvp0
      integer, save :: nyp0, joff0
! as in modadiabatic2: n_e/<n_e> = exp((phi-U)/Te - wlog)
      real, save :: wlog = 0.0
!> potential phi on the GPU, kept between steps as the starting guess
      type(c_ptr), save :: g_ae_phi
      type(c_ptr), save :: g_kx0, g_ky0, g_ub1, g_ub2, g_gam, g_qis
      type(c_ptr), save :: g_wr, g_wz, g_wp, g_wq, g_wd, g_wc
      type(c_ptr), save :: g_w1, g_w2, g_wu, g_wv, g_avec, g_evec
      type(c_ptr), save :: g_ft, g_akt, g_aprev, g_eprev
! one-way boundary
      type(c_ptr), save :: g_owx, g_er, g_br, g_ct
!
      contains
!
!-----------------------------------------------------------------------
      !> @brief Allocates zeroed GPU memory, stops on failure.
      subroutine aalloc(g,nbytes)
      type(c_ptr), intent(inout) :: g
      integer(c_long), intent(in) :: nbytes
      integer :: irc
      irc = 0
      call gpu_malloc(g,nbytes,irc)
      if (irc /= 0) then
         write (*,*) 'gpuadiabatic2: GPU memory allocation failed: ',     &
     &nbytes, ' bytes'
         call PPABORT()
         stop
      endif
      end subroutine aalloc
!
!-----------------------------------------------------------------------
      !> @brief Stores the grid and the model parameters, allocates the GPU
      !> arrays.  Arguments as ae_init; g_kx, g_ky = wavenumbers on the GPU.
      subroutine GPU_AE_INIT(te_in,tau_in,w0_in,qn_in,tol_in,affp,ax,ay, &
     &g_kx,g_ky,nx,ny,nxe,nye,kxp,kyp,kstrt,nvp,nyp,nypmx,es)
      real, intent(in) :: te_in, tau_in, w0_in, tol_in, affp, ax, ay
      logical, intent(in) :: qn_in
      type(c_ptr), intent(in) :: g_kx, g_ky
      integer, intent(in) :: nx, ny, nxe, nye, kxp, kyp, kstrt, nvp
      integer, intent(in) :: nyp, nypmx
!> .true. for upic-es: no vector potential, no current
      logical, intent(in), optional :: es
      integer(c_long) :: nr
      logical :: les
      les = .false.
      if (present(es)) les = es
      te = te_in; tau = tau_in; qneut = qn_in; tol = tol_in; w0l = w0_in
      if (kind(1.0) == kind(1.0_4)) tol = max(tol,100.0*epsilon(1.0))
      if (tau < 0.0) then
         umode = 1
         if (w0l <= 0.0) umode = 3
      else if (tau > 0.0) then
         umode = 2
      else
         umode = 3
      endif
      affp0 = affp; ax0 = ax; ay0 = ay
      nx0 = nx; ny0 = ny; nxe0 = nxe; nye0 = nye; kxp0 = kxp; kyp0 = kyp
      kstrt0 = kstrt; nvp0 = nvp; nyp0 = nyp
      joff0 = kxp*(kstrt - 1)
      g_kx0 = g_kx; g_ky0 = g_ky
      nr = nbr(nxe*nypmx)
      call aalloc(g_ae_phi,nr); call aalloc(g_ub1,nr)
      call aalloc(g_ub2,nr); call aalloc(g_gam,nr)
      call aalloc(g_qis,nr); call aalloc(g_wr,nr)
      call aalloc(g_wz,nr); call aalloc(g_wp,nr)
      call aalloc(g_wq,nr); call aalloc(g_wd,nr)
      call aalloc(g_wc,nr); call aalloc(g_w1,nr)
      call aalloc(g_w2,nr); call aalloc(g_wu,nr)
      call aalloc(g_wv,nr)
      call aalloc(g_ft,nbc(nye*kxp))
      if (.not. les) then
         call aalloc(g_avec,nbr(3*nxe*nypmx))
         call aalloc(g_evec,nbr(3*nxe*nypmx))
         call aalloc(g_akt,nbc(3*nye*kxp))
         call aalloc(g_aprev,nbc(3*nye*kxp))
         call aalloc(g_eprev,nbc(3*nye*kxp))
      endif
      first = .true.
      end subroutine GPU_AE_INIT
!
!-----------------------------------------------------------------------
      !> @brief One step of the electron fluid (ae_step): adds rho_e to g_qe
      !> and rho_e*a/gamma to g_cue.
      !> @param[in] g_exyz,g_bxyz transverse E and B in Fourier space
      !> @param[in] g_qi ion charge density, guard cells added
      !> @param[in,out] g_qe,g_cue electron charge and current density
      !> @param[in] dt time step
      !> @param[in,out] tfft FFT timers
      !> @param[in,out] tfield time in the other operations
      !> @param[out] niter Newton and conjugate-gradient iterations used
      subroutine GPU_AE_STEP(g_exyz,g_bxyz,g_qi,g_qe,g_cue,dt,tfft,      &
     &tfield,niter)
      type(c_ptr), intent(in) :: g_exyz, g_bxyz, g_qi, g_qe, g_cue
      real, intent(in) :: dt
      real, dimension(2), intent(inout) :: tfft
      real, intent(inout) :: tfield
      integer, dimension(2), intent(out) :: niter
      integer, dimension(4) :: itime
      double precision :: dtime
      integer :: ifirst
      real :: r, t0
      call dtimer(dtime,itime,-1)
      t0 = tfft(1)
      ifirst = merge(1,0,first)
! A(t): from B on the first step, then integrated in time
      if (first) call cgpu_ae_vecpot(g_akt,g_bxyz,g_kx0,g_ky0,nx0,ny0,  &
     &nye0,kxp0,joff0)
      call cgpu_ae_aint(g_akt,g_aprev,g_eprev,g_exyz,0.5*dt,ifirst,nye0,&
     &kxp0)
      call GPU_WFFT2RN(g_avec,g_akt,1,3,nxe0,nx0/2,ny0,nye0,kxp0,kyp0,   &
     &kstrt0,nvp0,tfft)
      call GPU_WFFT2RN(g_evec,g_exyz,1,3,nxe0,nx0/2,ny0,nye0,kxp0,kyp0,  &
     &kstrt0,nvp0,tfft)
! ponderomotive potential at t, then A at t + dt/2 for the current
      r = 0.0
      if (tau > 0.0) r = min(1.0,dt/tau)
      call cgpu_ae_up(g_ub1,g_ub2,g_gam,g_avec,g_evec,umode,ifirst,r,w0l,&
     &dt,nx0,nyp0,nxe0)
! electron density in g_wd, then charge and current
      call density(g_qi,tfft,niter)
      first = .false.
      call cgpu_ae_add(g_qe,g_cue,g_wd,g_gam,g_avec,nx0,nyp0,nxe0)
      call gpu_sync()
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime) - (tfft(1) - t0)
      end subroutine GPU_AE_STEP
!
!-----------------------------------------------------------------------
      !> @brief Electrostatic version for upic-es, see ae_es_step: electron
      !> density in g_qe from the ion density and the driver potential.
      subroutine GPU_AE_ES_STEP(g_qi,g_qe,e0,ak,cwt,swt,yc,w0,delta,noff,&
     &tfft,tfield,niter,wfree)
      type(c_ptr), intent(in) :: g_qi, g_qe
      real, intent(in) :: e0, ak, cwt, swt, yc, w0
      real, dimension(2), intent(in) :: delta
      integer, intent(in) :: noff
      real, dimension(2), intent(inout) :: tfft
      real, intent(inout) :: tfield
      integer, dimension(2), intent(out) :: niter
      real, intent(out) :: wfree
      integer, dimension(4) :: itime
      double precision :: dtime, s1, s2
      real :: t0
      call dtimer(dtime,itime,-1)
      t0 = tfft(1)
      call cgpu_ae_esdrive(g_ub2,e0,ak,cwt,swt,yc,w0,delta(1),delta(2),  &
     &noff,nx0,nyp0,nxe0)
      call density(g_qi,tfft,niter)
      first = .false.
      call axpby(g_qe,0.0,g_wd,1.0)
! free energy Te*sum(n ln(n/<n>)) = -sum(rho_e*(phi - U - Te*wlog))
      call axpby(g_wu,0.0,g_ae_phi,1.0)
      call axpby(g_wu,1.0,g_ub2,-1.0)
      s1 = cgpu_ae_reduce(g_wd,g_wu,1,nx0,nyp0,nxe0)
      s2 = cgpu_ae_reduce(g_wd,g_wd,0,nx0,nyp0,nxe0)
      wfree = real(dble(te)*dble(wlog)*s2 - s1)
      call gpu_sync()
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime) - (tfft(1) - t0)
      end subroutine GPU_AE_ES_STEP
!
!-----------------------------------------------------------------------
      !> @brief Longitudinal field from the Boltzmann potential for
      !> \#quasineutral, see ae_efield; does nothing otherwise.
      subroutine GPU_AE_EFIELD(g_fxyt,tfft)
      type(c_ptr), intent(in) :: g_fxyt
      real, dimension(2), intent(inout) :: tfft
      if (.not. qneut) return
      call GPU_WFFT2RN(g_ae_phi,g_ft,-1,1,nxe0,nx0/2,ny0,nye0,kxp0,kyp0, &
     &kstrt0,nvp0,tfft)
      call cgpu_ae_kmul(g_ft,3,0.0,ax0,ay0,g_kx0,g_ky0,nx0,ny0,nye0,kxp0,&
     &joff0)
      call cgpu_ae_gradk(g_fxyt,g_ft,g_kx0,g_ky0,nx0,ny0,nye0,kxp0,joff0)
      end subroutine GPU_AE_EFIELD
!
!-----------------------------------------------------------------------
      !> @brief g_out = f(k^2) applied to g_v (interior): kapply, modes of
      !> gpu_ae_kmul
      subroutine kapply(g_v,g_out,mode,c,tfft)
      type(c_ptr), intent(in) :: g_v, g_out
      integer, intent(in) :: mode
      real, intent(in) :: c
      real, dimension(2), intent(inout) :: tfft
      call GPU_WFFT2RN(g_v,g_ft,-1,1,nxe0,nx0/2,ny0,nye0,kxp0,kyp0,      &
     &kstrt0,nvp0,tfft)
      call cgpu_ae_kmul(g_ft,mode,c,ax0,ay0,g_kx0,g_ky0,nx0,ny0,nye0,    &
     &kxp0,joff0)
      call GPU_WFFT2RN(g_out,g_ft,1,1,nxe0,nx0/2,ny0,nye0,kxp0,kyp0,     &
     &kstrt0,nvp0,tfft)
      end subroutine kapply
!
!-----------------------------------------------------------------------
      !> @brief z = a*z + b*x
      subroutine axpby(g_z,a,g_x,b)
      type(c_ptr), intent(in) :: g_z, g_x
      real, intent(in) :: a, b
      call cgpu_ae_axpby(g_z,g_x,g_x,a,b,0,nx0,nyp0,nxe0)
      end subroutine axpby
!
!-----------------------------------------------------------------------
      !> @brief z = a*z + x*y
      subroutine axymul(g_z,a,g_x,g_y)
      type(c_ptr), intent(in) :: g_z, g_x, g_y
      real, intent(in) :: a
      call cgpu_ae_axpby(g_z,g_x,g_y,a,1.0,1,nx0,nyp0,nxe0)
      end subroutine axymul
!
!-----------------------------------------------------------------------
      !> @brief global reductions over the interior: 0 sum(a), 1 sum(a*b),
      !> 2 max(abs(a)), 3 max(a)
      real function reduce(g_a,g_b,mode)
      type(c_ptr), intent(in) :: g_a, g_b
      integer, intent(in) :: mode
      double precision, dimension(1) :: s, w
      s(1) = cgpu_ae_reduce(g_a,g_b,mode,nx0,nyp0,nxe0)
      if (mode < 2) then
         call PPDSUM(s,w,1)
      else
         call PPDMAX(s,w,1)
      endif
      reduce = real(s(1))
      end function reduce
!
!-----------------------------------------------------------------------
      !> @brief preconditioner, see precond in modadiabatic2
      subroutine precond(g_r,g_z,cbar,eps,tfft)
      type(c_ptr), intent(in) :: g_r, g_z
      real, intent(in) :: cbar, eps
      real, dimension(2), intent(inout) :: tfft
      call axymul(g_wu,0.0,g_w1,g_r)
      call kapply(g_wu,g_z,2,cbar,tfft)
      call axymul(g_z,0.0,g_w1,g_z)
      call axymul(g_wu,0.0,g_w2,g_r)
      call kapply(g_wu,g_wv,2,eps,tfft)
      call axymul(g_z,1.0,g_w2,g_wv)
      end subroutine precond
!
!-----------------------------------------------------------------------
      !> @brief rho_e(phi) = -S w/W into g_wd, see boltz in modadiabatic2
      subroutine boltz(si)
      real, intent(in) :: si
      real :: wmax, wsum
      call cgpu_ae_bexp(g_wd,g_ae_phi,g_ub2,te,nx0,nyp0,nxe0)
      wmax = reduce(g_wd,g_wd,3)
      call cgpu_ae_exp(g_wd,wmax,nx0,nyp0,nxe0)
      wsum = reduce(g_wd,g_wd,0)
      wlog = wmax + log(wsum/(real(nx0)*real(ny0)))
      call axpby(g_wd,0.0,g_wd,-si/wsum)
      end subroutine boltz
!
!-----------------------------------------------------------------------
      !> @brief electron charge density into g_wd, see density in
      !> modadiabatic2
      subroutine density(g_qi,tfft,niter)
      type(c_ptr), intent(in) :: g_qi
      real, dimension(2), intent(inout) :: tfft
      integer, dimension(2), intent(out) :: niter
      integer :: it, ic, maxnewt
      logical :: lsingle
      real :: si, cbar, rz, rzn, pq, alpha, r0, r0p, dmax, qmean, rtol
      real :: eps
      lsingle = kind(1.0) == kind(1.0_4)
      call kapply(g_qi,g_qis,3,0.0,tfft)
      si = reduce(g_qis,g_qis,0)
      niter = 0
      qmean = si/(real(nx0)*real(ny0))
      if (qneut) then
         call cgpu_ae_phi0(g_ae_phi,g_wd,g_ub2,g_qis,1,te,qmean,nx0,nyp0,&
     &nxe0)
         wlog = 0.0
         return
      endif
      maxnewt = 8
      if (first) then
         maxnewt = 100
         call cgpu_ae_phi0(g_ae_phi,g_wd,g_ub2,g_qis,0,te,qmean,nx0,nyp0,&
     &nxe0)
      endif
      rtol = tol*affp0*abs(qmean)*sqrt(real(nx0)*real(ny0))
      r0p = huge(1.0)
      do it = 1, maxnewt
         call boltz(si)
! residual R = affp*(qis + rho_e) - k^2 phi
         call kapply(g_ae_phi,g_wq,1,0.0,tfft)
         call cgpu_ae_resid(g_wr,g_wc,g_qis,g_wd,g_wq,affp0,te,nx0,nyp0, &
     &nxe0)
         cbar = reduce(g_wc,g_wc,2)
         eps = 1.0e-3*cbar
         call cgpu_ae_w12(g_w1,g_w2,g_wc,cbar,nx0,nyp0,nxe0)
         r0 = sqrt(reduce(g_wr,g_wr,1))
         if (r0 <= rtol) exit
! single precision: stop at the rounding error of k^2 phi
         if (lsingle .and. (it > 2) .and. (r0 < 100.0*rtol) .and.         &
     &       (r0 > 0.5*r0p)) exit
         r0p = r0
! solve (k^2 + c(x)) delta = R by preconditioned conjugate gradients; the
! Newton step delta accumulates in g_wq
         call precond(g_wr,g_wz,cbar,eps,tfft)
         call axpby(g_wp,0.0,g_wz,1.0)
         rz = reduce(g_wr,g_wz,1)
         call axpby(g_wq,0.0,g_wz,0.0)
         do ic = 1, merge(300,60,first)
            call kapply(g_wp,g_wz,1,0.0,tfft)
            call axymul(g_wz,1.0,g_wc,g_wp)
            pq = reduce(g_wp,g_wz,1)
            if (pq <= 0.0) exit
            alpha = rz/pq
            call axpby(g_wq,1.0,g_wp,alpha)
            call axpby(g_wr,1.0,g_wz,-alpha)
            niter(2) = niter(2) + 1
            if (sqrt(reduce(g_wr,g_wr,1)) < max(1.0e-3*r0,rtol)) exit
            call precond(g_wr,g_wz,cbar,eps,tfft)
            rzn = reduce(g_wr,g_wz,1)
            call axpby(g_wp,rzn/rz,g_wz,1.0)
            rz = rzn
         enddo
! limit the Newton step to 2 Te (robust start in steep profiles)
         dmax = reduce(g_wq,g_wq,2)
         alpha = 1.0
         if (dmax > 2.0*te) alpha = 2.0*te/dmax
         call axpby(g_ae_phi,1.0,g_wq,alpha)
         niter(1) = it
         if (first .and. (kstrt0==1)) write (*,'(a,i4,a,es10.3,a,es10.3,a,i5)') &
     &      ' ae Newton ', it, ': |R| = ', r0, ', max|dphi|/Te = ', dmax/te,  &
     &      ', CG total ', niter(2)
         if (dmax < tol*te) exit
      enddo
      call boltz(si)
      end subroutine density
!
!-----------------------------------------------------------------------
      !> @brief Copies the damping factors owx(2,nx) of oneway_setup to the
      !> GPU and allocates the work arrays of GPU_ONEWAY_APPLY.
      subroutine GPU_ONEWAY_SETUP(owx,nx,nxe,nye,nypmx,kxp)
      real, dimension(:,:), intent(in) :: owx
      integer, intent(in) :: nx, nxe, nye, nypmx, kxp
      call aalloc(g_owx,nbr(2*nx))
      call gpu_copyin(g_owx,owx,nbr(2*nx))
      call aalloc(g_er,nbr(3*nxe*nypmx))
      call aalloc(g_br,nbr(3*nxe*nypmx))
      call aalloc(g_ct,nbc(3*nye*kxp))
      end subroutine GPU_ONEWAY_SETUP
!
!-----------------------------------------------------------------------
      !> @brief One-way absorbing layers in x after the periodic Maxwell
      !> solve, see oneway_apply.
      subroutine GPU_ONEWAY_APPLY(g_exyz,g_bxyz,ci,FDTD,g_kx,g_ky,nx,ny, &
     &nxe,nye,nyp,kxp,kyp,kstrt,nvp,tfield,tfft)
      type(c_ptr), intent(in) :: g_exyz, g_bxyz, g_kx, g_ky
      integer, intent(in) :: FDTD, nx, ny, nxe, nye, nyp, kxp, kyp
      integer, intent(in) :: kstrt, nvp
      real, intent(in) :: ci
      real, intent(inout) :: tfield
      real, dimension(2), intent(inout) :: tfft
      integer, dimension(4) :: itime
      double precision :: dtime
      real :: t0
      call dtimer(dtime,itime,-1)
      t0 = tfft(1)
      call GPU_WFFT2RN(g_er,g_exyz,1,3,nxe,nx/2,ny,nye,kxp,kyp,kstrt,nvp,&
     &tfft)
      call GPU_WFFT2RN(g_br,g_bxyz,1,3,nxe,nx/2,ny,nye,kxp,kyp,kstrt,nvp,&
     &tfft)
      call cgpu_oneway(g_er,g_br,g_owx,ci,nx,nyp,nxe)
      call addback(g_er,g_exyz)
      call addback(g_br,g_bxyz)
      call gpu_sync()
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime) - (tfft(1) - t0)
      contains
! change in real space -> transverse part in Fourier space, added to g_f;
! the uniform (k = 0) field stays at zero
         subroutine addback(g_d,g_f)
         type(c_ptr), intent(in) :: g_d, g_f
         call GPU_WFFT2RN(g_d,g_ct,-1,3,nxe,nx/2,ny,nye,kxp,kyp,kstrt,nvp,&
     &tfft)
         if (FDTD == 0) then
            call cgpu_mppcuperp2(g_ct,nx,ny,kstrt,nye,kxp,g_kx,g_ky)
         else
            call cgpu_mppcuperp2yee(g_ct,nx,ny,kstrt,nye,kxp,g_kx,g_ky)
         endif
         if (kstrt == 1) call gpu_zero(g_ct,nbc(3))
         call gpu_daxpy(g_f,g_ct,1.0,2*3*int(nye,c_long)*kxp)
         end subroutine addback
      end subroutine GPU_ONEWAY_APPLY
!
      end module gpuadiabatic2
