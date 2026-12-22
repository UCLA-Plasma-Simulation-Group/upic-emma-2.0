!> @file modadiabatic2.f90
!> @brief Adiabatic (Boltzmann) electron fluid for the EM code: kinetic ions,
!> fluid electrons, for SBS and filamentation.

!-----------------------------------------------------------------------
!> @brief Boltzmann electrons with a ponderomotive potential and a fluid
!> transverse current, used by upic-emma when \#adiabatic_electrons .true.
!>
!> @details Electrons are not particles.  On the grid:
!>  - density (Boltzmann, isothermal, with the ponderomotive potential):
!>      n_e = N exp((phi - U)/Te),  U = <gamma - 1>,  gamma = sqrt(1 + a^2),
!>    N chosen so that the electron and ion charges cancel over the box;
!>    phi from the nonlinear Poisson equation
!>      -lap(phi) = affp*(rho_i + rho_e(phi))
!>    (Newton iterations, each solved by preconditioned conjugate gradients
!>    with the FFT preconditioner 1/(k^2 + <k_D^2>)), or, with
!>    \#quasineutral, rho_e = -rho_i (smoothed);
!>  - transverse current from conservation of canonical momentum (cold
!>    fluid, zero generalized vorticity): p = a, v = a/gamma,
!>      J_e = rho_e * a/gamma,
!>    for any polarization (E_z out of the plane, in-plane E_x/E_y, or
!>    both); the field solver keeps its transverse part.
!> The vector potential (Coulomb gauge) comes from the fields in Fourier
!> space, A = i k x B/k^2, advanced to the time of the current,
!> A(t+dt/2) = A(t) - (dt/2) E_T(t).  The cycle average needs no history
!> and has no lag; the filter (two exponential stages of time constant
!> \#Up_tau) removes the 2 omega0 part of gamma - 1 with a lag of 2 tau.
!>
!> Units: EM units of the code (c = 1, ci = 1); Te in m_e c^2; a = eA/(m c^2);
!> charge and current densities in the units of the particle deposit.
      module modadiabatic2
      use ompplib2
      implicit none
      private
      public :: ae_init, ae_step, ae_phi, ae_es_step, ae_efield
!
      real, save :: te = 1.0, tau = 0.0, tol = 1.0e-6, affp0 = 1.0
      real, save :: ax0 = 0.0, ay0 = 0.0, w0l = 0.0
      integer, save :: umode = 1
      logical, save :: qneut = .false., first = .true.
      integer, save :: nx0, ny0, nxe0, nye0, kxp0, kyp0, kstrt0, nvp0
      integer, save :: noff0, nyp0, nypmx0, nterf0 = 0
      integer, save :: nnewt = 0, ncg = 0
! ln(W) + shift of the last call of boltz: n_e/<n_e> = exp((phi-U)/Te - wlog)
      real, save :: wlog = 0.0
      integer, dimension(:), allocatable, save :: mixup0
      complex, dimension(:), allocatable, save :: sct0
      real, dimension(:), allocatable, save :: kx0, ky0
!> potential phi (m c^2/e), kept between steps as the starting guess
      real, dimension(:,:), allocatable, save :: ae_phi
      real, dimension(:,:), allocatable, save :: ub1, ub2, gam, qis
      real, dimension(:,:), allocatable, save :: wr, wz, wp, wq, wd, wc, wt
      real, dimension(:,:), allocatable, save :: w1, w2, wu, wv
      real, dimension(:,:,:), allocatable, save :: avec, evec
      complex, dimension(:,:), allocatable, save :: ft
      complex, dimension(:,:,:), allocatable, save :: akt
! A(t) and E_T(t) of the previous step, in Fourier space: A is integrated
! in time, dA/dt = -E_T, rather than rebuilt from B every step
      complex, dimension(:,:,:), allocatable, save :: aprev, eprev
!
      contains
!
!-----------------------------------------------------------------------
      !> @brief Stores the grid, FFT tables and model parameters.
      !> @param[in] te_in electron temperature in m_e c^2
      !> @param[in] tau_in < 0: cycle-averaged ponderomotive potential from A
      !>        and E (needs w0_in > 0); > 0: time constant of the filter of
      !>        gamma - 1; 0: instantaneous gamma - 1
      !> @param[in] w0_in laser frequency omega0
      !> @param[in] qn_in .true.: quasi-neutral (no Poisson solve)
      !> @param[in] tol_in convergence of phi, relative to Te
      subroutine ae_init(te_in,tau_in,w0_in,qn_in,tol_in,affp,ax,ay,     &
     &mixup,sct,kx,ky,nx,ny,nxe,nye,kxp,kyp,kstrt,nvp,noff,nyp,nypmx,es)
      real, intent(in) :: te_in, tau_in, w0_in, tol_in, affp, ax, ay
      logical, intent(in) :: qn_in
      integer, dimension(:), intent(in) :: mixup
      complex, dimension(:), intent(in) :: sct
      real, dimension(:), intent(in) :: kx, ky
      integer, intent(in) :: nx, ny, nxe, nye, kxp, kyp, kstrt, nvp
      integer, intent(in) :: noff, nyp, nypmx
!> .true. for upic-es: no vector potential, no current
      logical, intent(in), optional :: es
      logical :: les
      les = .false.
      if (present(es)) les = es
      te = te_in; tau = tau_in; qneut = qn_in; tol = tol_in; w0l = w0_in
! ponderomotive potential: 1 = cycle average from A and E (tau < 0 and
! omega0 > 0), 2 = filtered gamma - 1 (tau > 0), 3 = instantaneous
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
      kstrt0 = kstrt; nvp0 = nvp; noff0 = noff; nyp0 = nyp
      nypmx0 = nypmx
      allocate(mixup0(size(mixup)),sct0(size(sct)))
      allocate(kx0(size(kx)),ky0(size(ky)))
      mixup0 = mixup; sct0 = sct; kx0 = kx; ky0 = ky
      allocate(ae_phi(nxe,nypmx),ub1(nxe,nypmx),ub2(nxe,nypmx))
      allocate(gam(nxe,nypmx),qis(nxe,nypmx))
      allocate(wr(nxe,nypmx),wz(nxe,nypmx),wp(nxe,nypmx),wq(nxe,nypmx))
      allocate(wd(nxe,nypmx),wc(nxe,nypmx),wt(nxe,nypmx))
      allocate(w1(nxe,nypmx),w2(nxe,nypmx),wu(nxe,nypmx),wv(nxe,nypmx))
      allocate(ft(nye,kxp))
      if (.not. les) then
         allocate(avec(3,nxe,nypmx),evec(3,nxe,nypmx),akt(3,nye,kxp))
         allocate(aprev(3,nye,kxp),eprev(3,nye,kxp))
      endif
      ae_phi = 0.0; ub1 = 0.0; ub2 = 0.0; gam = 1.0
      first = .true.
      end subroutine ae_init
!
!-----------------------------------------------------------------------
      !> @brief One step of the electron fluid: vector potential at t+dt/2,
      !> ponderomotive potential, electron density, electron current.
      !>
      !> @param[in] exyz,bxyz transverse E and B in Fourier space at time t
      !> @param[in] qi ion charge density (deposit units, guard cells added)
      !> @param[in,out] qe electron charge density: rho_e is added
      !> @param[in,out] cue electron current: rho_e*a/gamma is added
      !> @param[in] dt time step
      !> @param[in,out] tfft, tfmov FFT timers
      !> @param[out] niter Newton and conjugate-gradient iterations used
      subroutine ae_step(exyz,bxyz,qi,qe,cue,dt,tfft,tfmov,niter)
      complex, dimension(:,:,:), intent(in) :: exyz, bxyz
      real, dimension(:,:), intent(in) :: qi
      real, dimension(:,:), intent(inout) :: qe
      real, dimension(:,:,:), intent(inout) :: cue
      real, intent(in) :: dt
      real, dimension(2), intent(inout) :: tfft
      real, intent(inout) :: tfmov
      integer, dimension(2), intent(out) :: niter
      integer :: i, j, nx, nyp, ierr
      real :: g, r, a1
      nx = nx0; nyp = nyp0
! vector potential A(t) and transverse field E_T(t) in real space.  A is
! taken from B (Coulomb gauge, A = i k x B/k^2) on the first step only and
! then integrated, A(t) = A(t-dt) - dt*(E_T(t) + E_T(t-dt))/2.  Rebuilding
! A from B every step lets any change of B (an absorbing boundary in
! vacuum, say) reach the plasma current at once through the 1/k of that
! relation; with #BCx 2 that drove an unstable long-wavelength Ey.
      if (first) then
         call vecpot(exyz,bxyz,0.0)
      else
         akt = aprev - (0.5*dt)*(exyz + eprev)
      endif
      aprev = akt
      eprev = exyz
      ierr = 0
      call wmpfft2rn(avec,akt,noff0,nyp0,1,mixup0,sct0,tfft,tfmov,nx0,   &
     &ny0,kstrt0,nvp0,kyp0,nterf0,ierr)
      akt = exyz
      ierr = 0
      call wmpfft2rn(evec,akt,noff0,nyp0,1,mixup0,sct0,tfft,tfmov,nx0,   &
     &ny0,kstrt0,nvp0,kyp0,nterf0,ierr)
! ponderomotive potential at t, then A at t + dt/2 for the current
      r = 0.0
      if (tau > 0.0) r = min(1.0,dt/tau)
      do j = 1, nyp
         do i = 1, nx
            select case (umode)
            case (1)
! <a^2> = |A|^2 + |E_T|^2/omega0^2; <gamma> = sqrt(1 + <a^2>/2)
               ub2(i,j) = sqrt(1.0 + 0.5*(avec(1,i,j)**2 + avec(2,i,j)**2 &
     &                  + avec(3,i,j)**2 + (evec(1,i,j)**2               &
     &                  + evec(2,i,j)**2 + evec(3,i,j)**2)/w0l**2)) - 1.0
            case (2)
               g = sqrt(1.0 + avec(1,i,j)**2 + avec(2,i,j)**2            &
     &           + avec(3,i,j)**2)
               if (first) then
                  ub1(i,j) = g - 1.0
                  ub2(i,j) = g - 1.0
               else
                  ub1(i,j) = ub1(i,j) + r*((g - 1.0) - ub1(i,j))
                  ub2(i,j) = ub2(i,j) + r*(ub1(i,j) - ub2(i,j))
               endif
            case default
               ub2(i,j) = sqrt(1.0 + avec(1,i,j)**2 + avec(2,i,j)**2     &
     &                  + avec(3,i,j)**2) - 1.0
            end select
            avec(1,i,j) = avec(1,i,j) - 0.5*dt*evec(1,i,j)
            avec(2,i,j) = avec(2,i,j) - 0.5*dt*evec(2,i,j)
            avec(3,i,j) = avec(3,i,j) - 0.5*dt*evec(3,i,j)
            gam(i,j) = sqrt(1.0 + avec(1,i,j)**2 + avec(2,i,j)**2        &
     &               + avec(3,i,j)**2)
         enddo
      enddo
! electron density
      call density(qi,tfft,tfmov,niter)
      first = .false.
! wd = rho_e (interior); add charge and current
      do j = 1, nyp
         do i = 1, nx
            qe(i,j) = qe(i,j) + wd(i,j)
            a1 = wd(i,j)/gam(i,j)
            cue(1,i,j) = cue(1,i,j) + a1*avec(1,i,j)
            cue(2,i,j) = cue(2,i,j) + a1*avec(2,i,j)
            cue(3,i,j) = cue(3,i,j) + a1*avec(3,i,j)
         enddo
      enddo
      end subroutine ae_step
!
!-----------------------------------------------------------------------
      !> @brief Electrostatic version (upic-es): electron density from the ion
      !> density and a prescribed ponderomotive potential.
      !>
      !> @details The driver is U = -(e0/k) g(y) cos(k x - omega0 t),
      !> g = exp(-((y - yc)/w0)^2) (1 if w0 <= 0), whose force along x on the
      !> electrons, -dU/dx = -e0 g sin(k x - omega0 t), is that of the driver
      !> field of upic-es with particle electrons.  It acts on the electrons
      !> only; the ions feel the potential that it sets up.
      !> @param[in] qi ion charge density, guard cells added
      !> @param[out] qe electron charge density (interior points)
      !> @param[in] e0,ak driver amplitude (0 = off) and wavenumber
      !> @param[in] cwt,swt cos and sin of omega0*t
      !> @param[in] yc,w0 centre and 1/e half-width of the driver in y
      !> @param[in] delta cell sizes
      !> @param[out] niter Newton and conjugate-gradient iterations used
      !> @param[out] wfree free energy of the electrons on this rank,
      !>        Te*sum(n ln(n/<n>)), n = electrons per cell in the units of qe
      subroutine ae_es_step(qi,qe,e0,ak,cwt,swt,yc,w0,delta,tfft,tfmov,  &
     &niter,wfree)
      real, dimension(:,:), intent(in) :: qi
      real, dimension(:,:), intent(inout) :: qe
      real, intent(in) :: e0, ak, cwt, swt, yc, w0
      real, dimension(2), intent(in) :: delta
      real, dimension(2), intent(inout) :: tfft
      real, intent(inout) :: tfmov
      integer, dimension(2), intent(out) :: niter
      real, intent(out) :: wfree
      integer :: i, j
      real :: g, ph
      double precision :: s
      do j = 1, nyp0
         g = 0.0
         if ((e0 /= 0.0) .and. (ak > 0.0)) then
            g = -e0/ak
            if (w0 > 0.0) g = g*exp(-((real(noff0+j-1)*delta(2) - yc)/w0)**2)
         endif
         do i = 1, nx0
            ph = ak*real(i-1)*delta(1)
            ub2(i,j) = g*(cos(ph)*cwt + sin(ph)*swt)
         enddo
      enddo
      call density(qi,tfft,tfmov,niter)
      first = .false.
      s = 0.0d0
      do j = 1, nyp0
         do i = 1, nx0
            qe(i,j) = wd(i,j)
            s = s - dble(wd(i,j))*(dble(ae_phi(i,j) - ub2(i,j))          &
     &                             - dble(te)*dble(wlog))
         enddo
      enddo
      wfree = real(s)
      end subroutine ae_es_step
!
!-----------------------------------------------------------------------
      !> @brief Longitudinal field for \#quasineutral: fxyt = -i k s(k) phi.
      !>
      !> @details rho_e = -rho_i leaves no charge for the Poisson equation of
      !> the main loop, so the field that the ions feel has to come from the
      !> Boltzmann potential.  Replaces fxyt after mppois2; does nothing when
      !> the nonlinear Poisson equation is solved.
      subroutine ae_efield(fxyt,tfft,tfmov)
      complex, dimension(:,:,:), intent(inout) :: fxyt
      real, dimension(2), intent(inout) :: tfft
      real, intent(inout) :: tfmov
      integer :: nxh, nyh, joff, kxps, j, k, jj, ierr
      real :: dkx, dky
      complex :: z
      if (.not. qneut) return
      ierr = 0
      wt = 0.0
      wt(1:nx0,1:nyp0) = ae_phi(1:nx0,1:nyp0)
      call wmpfft2r(wt,ft,noff0,nyp0,-1,mixup0,sct0,tfft,tfmov,nx0,ny0, &
     &kstrt0,nvp0,kyp0,nterf0,ierr)
      call kmul(ft,3,0.0)
      fxyt = cmplx(0.0,0.0)
      nxh = nx0/2; nyh = max(1,ny0/2)
      joff = kxp0*(kstrt0 - 1)
      kxps = min(kxp0,max(0,nxh-joff))
! the Nyquist modes stay at zero, as in mppois2; rows above nyh of the
! kx = 0 column hold kx = nx/2
      do j = 1, kxps
         jj = j + joff - 1
         do k = 1, ny0
            if (k == nyh + 1) cycle
            if ((jj == 0) .and. ((k == 1) .or. (k > nyh))) cycle
            dkx = 0.0
            if (jj > 0) dkx = kx0(jj+1)
            if (k == 1) then
               dky = 0.0
            else if (k <= nyh) then
               dky = ky0(k)
            else
               dky = -ky0(ny0+2-k)
            endif
            z = cmplx(aimag(ft(k,j)),-real(ft(k,j)))
            fxyt(1,k,j) = dkx*z
            fxyt(2,k,j) = dky*z
         enddo
      enddo
      end subroutine ae_efield
!
!-----------------------------------------------------------------------
      !> @brief akt = A at t + dth from E, B at t in Fourier space (Coulomb
      !> gauge): A = i k x B/k^2 - dth*E_T (called with dth = 0).  k = 0 and the Nyquist modes are
      !> set to zero.
      subroutine vecpot(exyz,bxyz,dth)
      complex, dimension(:,:,:), intent(in) :: exyz, bxyz
      real, intent(in) :: dth
      integer :: nxh, nyh, ny2, ks, joff, kxps, j, k, k1
      real :: dkx, dky, at1
      complex :: zi
      zi = cmplx(0.0,1.0)
      nxh = nx0/2; nyh = max(1,ny0/2); ny2 = ny0 + 2
      ks = kstrt0 - 1
      joff = kxp0*ks
      kxps = min(kxp0,max(0,nxh-joff))
      joff = joff - 1
      akt = cmplx(0.0,0.0)
      if (kstrt0 > nxh) return
      do j = 1, kxps
         dkx = kx0(j+joff+1)
         if ((j+joff) > 0) then
            do k = 1, nyh
               dky = 0.0
               if (k > 1) dky = ky0(k)
               at1 = 1.0/(dkx*dkx + dky*dky)
! A = i k x B / k^2 - dth*E
               akt(1,k,j) = zi*at1*(dky*bxyz(3,k,j)) - dth*exyz(1,k,j)
               akt(2,k,j) = -zi*at1*(dkx*bxyz(3,k,j)) - dth*exyz(2,k,j)
               akt(3,k,j) = zi*at1*(dkx*bxyz(2,k,j) - dky*bxyz(1,k,j))  &
     &                    - dth*exyz(3,k,j)
               if (k > 1) then
                  k1 = ny2 - k
                  akt(1,k1,j) = zi*at1*(-dky*bxyz(3,k1,j))              &
     &                        - dth*exyz(1,k1,j)
                  akt(2,k1,j) = -zi*at1*(dkx*bxyz(3,k1,j))              &
     &                        - dth*exyz(2,k1,j)
                  akt(3,k1,j) = zi*at1*(dkx*bxyz(2,k1,j)                &
     &                        + dky*bxyz(1,k1,j)) - dth*exyz(3,k1,j)
               endif
            enddo
         endif
      enddo
! kx = 0: ky > 0 in rows 2..nyh (the other rows hold kx = nx/2)
      if (ks==0) then
         do k = 2, nyh
            dky = ky0(k)
            at1 = 1.0/(dky*dky)
            akt(1,k,1) = zi*at1*(dky*bxyz(3,k,1)) - dth*exyz(1,k,1)
            akt(2,k,1) = cmplx(0.0,0.0)
            akt(3,k,1) = -zi*at1*(dky*bxyz(1,k,1)) - dth*exyz(3,k,1)
         enddo
      endif
      end subroutine vecpot
!
!-----------------------------------------------------------------------
      !> @brief Multiplies a scalar in Fourier space by f(k^2):
      !> mode 1: k^2;  mode 2: 1/(k^2 + c) (k = 0: 1/c, or 0 if c = 0);
      !> mode 3: the particle shape s(k) = exp(-((kx ax)^2 + (ky ay)^2)/2).
      !> Packed entries of the kx = 0 column are treated mode by mode.
      subroutine kmul(f,mode,c)
      complex, dimension(:,:), intent(inout) :: f
      integer, intent(in) :: mode
      real, intent(in) :: c
      integer :: nxh, nyh, ny2, ks, joff, kxps, j, k
      real :: dkx, dky, kxn
      nxh = nx0/2; nyh = max(1,ny0/2); ny2 = ny0 + 2
      ks = kstrt0 - 1
      joff = kxp0*ks
      kxps = min(kxp0,max(0,nxh-joff))
      joff = joff - 1
      if (kstrt0 > nxh) return
      do j = 1, kxps
         if ((j+joff) > 0) then
            dkx = kx0(j+joff+1)
            do k = 1, ny0
               dky = kyrow(k)
               f(k,j) = f(k,j)*fk(dkx,dky)
            enddo
         endif
      enddo
      if (ks==0) then
         kxn = kx0(nxh+1)
         do k = 2, nyh
            f(k,1) = f(k,1)*fk(0.0,ky0(k))
            f(ny2-k,1) = f(ny2-k,1)*fk(kxn,ky0(k))
         enddo
         f(1,1) = cmplx(real(f(1,1))*fk(0.0,0.0),aimag(f(1,1))*fk(kxn,0.0))
         k = nyh + 1
         f(k,1) = cmplx(real(f(k,1))*fk(0.0,ky0(k)),                      &
     &            aimag(f(k,1))*fk(kxn,ky0(k)))
      endif
      contains
         real function kyrow(kk)
         integer, intent(in) :: kk
         if (kk==1) then
            kyrow = 0.0
         else if (kk <= nyh + 1) then
            kyrow = ky0(kk)
         else
            kyrow = ky0(ny2-kk)
         endif
         end function kyrow
         real function fk(a,b)
         real, intent(in) :: a, b
         real :: k2
         k2 = a*a + b*b
         select case (mode)
         case (1)
            fk = k2
         case (2)
            if (k2 + c > 0.0) then
               fk = 1.0/(k2 + c)
            else
               fk = 0.0
            endif
         case default
            fk = exp(-0.5*((a*ax0)**2 + (b*ay0)**2))
         end select
         end function fk
      end subroutine kmul
!
!-----------------------------------------------------------------------
      !> @brief out = f(k^2) applied to the real array v (interior points)
      subroutine kapply(v,out,mode,c,tfft,tfmov)
      real, dimension(:,:), intent(in) :: v
      real, dimension(:,:), intent(out) :: out
      integer, intent(in) :: mode
      real, intent(in) :: c
      real, dimension(2), intent(inout) :: tfft
      real, intent(inout) :: tfmov
      integer :: ierr
      ierr = 0
      wt = 0.0
      wt(1:nx0,1:nyp0) = v(1:nx0,1:nyp0)
      call wmpfft2r(wt,ft,noff0,nyp0,-1,mixup0,sct0,tfft,tfmov,nx0,ny0, &
     &kstrt0,nvp0,kyp0,nterf0,ierr)
      call kmul(ft,mode,c)
      ierr = 0
      call wmpfft2r(out,ft,noff0,nyp0,1,mixup0,sct0,tfft,tfmov,nx0,ny0, &
     &kstrt0,nvp0,kyp0,nterf0,ierr)
      end subroutine kapply
!
!-----------------------------------------------------------------------
      !> @brief Preconditioner for k^2 + c(x): z = W1 (k^2+cbar)^-1 W1 r
      !> + W2 (k^2+eps)^-1 W2 r, W1 = sqrt(w), W2 = sqrt(1-w), w = c/(c+cbar):
      !> the plasma part sees the Debye-shielded inverse, the vacuum part the
      !> Laplacian inverse.  Symmetric and positive definite.
      subroutine precond(r,z,cbar,eps,tfft,tfmov)
      real, dimension(:,:), intent(in) :: r
      real, dimension(:,:), intent(inout) :: z
      real, intent(in) :: cbar, eps
      real, dimension(2), intent(inout) :: tfft
      real, intent(inout) :: tfmov
      wu(1:nx0,1:nyp0) = w1(1:nx0,1:nyp0)*r(1:nx0,1:nyp0)
      call kapply(wu,z,2,cbar,tfft,tfmov)
      z(1:nx0,1:nyp0) = w1(1:nx0,1:nyp0)*z(1:nx0,1:nyp0)
      wu(1:nx0,1:nyp0) = w2(1:nx0,1:nyp0)*r(1:nx0,1:nyp0)
      call kapply(wu,wv,2,eps,tfft,tfmov)
      z(1:nx0,1:nyp0) = z(1:nx0,1:nyp0) + w2(1:nx0,1:nyp0)*wv(1:nx0,1:nyp0)
      end subroutine precond
!
!-----------------------------------------------------------------------
      !> @brief global sum over the interior of a*b
      real function gdot(a,b)
      real, dimension(:,:), intent(in) :: a, b
      double precision, dimension(1) :: s, w
      s(1) = sum(dble(a(1:nx0,1:nyp0))*dble(b(1:nx0,1:nyp0)))
      call PPDSUM(s,w,1)
      gdot = real(s(1))
      end function gdot
!
!-----------------------------------------------------------------------
      !> @brief global sum of a over the interior
      real function gsum(a)
      real, dimension(:,:), intent(in) :: a
      double precision, dimension(1) :: s, w
      s(1) = sum(dble(a(1:nx0,1:nyp0)))
      call PPDSUM(s,w,1)
      gsum = real(s(1))
      end function gsum
!
!-----------------------------------------------------------------------
      !> @brief global maximum of abs(a) over the interior
      real function gmax(a)
      real, dimension(:,:), intent(in) :: a
      double precision, dimension(1) :: s, w
      s(1) = maxval(abs(a(1:nx0,1:nyp0)))
      call PPDMAX(s,w,1)
      gmax = real(s(1))
      end function gmax
!
!-----------------------------------------------------------------------
      !> @brief rho_e(phi) = -S w/W, w = exp((phi - U)/Te), into wd; S = total
      !> ion charge, W = sum of w (neutral box)
      subroutine boltz(si)
      real, intent(in) :: si
      real :: wmax, wsum
      integer :: i, j
      wmax = -huge(1.0)
      do j = 1, nyp0
         do i = 1, nx0
            wd(i,j) = (ae_phi(i,j) - ub2(i,j))/te
         enddo
      enddo
! shift the exponent to avoid overflow (cancels in w/W)
      wmax = maxval(wd(1:nx0,1:nyp0))
      call maxall(wmax)
      do j = 1, nyp0
         do i = 1, nx0
            wd(i,j) = exp(wd(i,j) - wmax)
         enddo
      enddo
      wsum = gsum(wd)
      wlog = wmax + log(wsum/(real(nx0)*real(ny0)))
      wd(1:nx0,1:nyp0) = -si*wd(1:nx0,1:nyp0)/wsum
      end subroutine boltz
!
      subroutine maxall(v)
      real, intent(inout) :: v
      double precision, dimension(1) :: s, w
      s(1) = v
      call PPDMAX(s,w,1)
      v = real(s(1))
      end subroutine maxall
!
!-----------------------------------------------------------------------
      !> @brief Electron charge density rho_e into wd (interior), from the
      !> ion charge qi: quasi-neutral, or Newton iterations on
      !> k^2 phi = affp*(qis + rho_e(phi)), qis = qi smoothed by s(k).
      subroutine density(qi,tfft,tfmov,niter)
      real, dimension(:,:), intent(in) :: qi
      real, dimension(2), intent(inout) :: tfft
      real, intent(inout) :: tfmov
      integer, dimension(2), intent(out) :: niter
      integer :: it, ic, maxnewt, i, j
      real :: si, cbar, rz, rzn, pq, alpha, beta, r0, dmax, qmean, rtol
      real :: eps
      call kapply(qi,qis,3,0.0,tfft,tfmov)
      si = gsum(qis)
      niter = 0
      if (qneut) then
! rho_e = -rho_i (smoothed), with a floor of 1e-4 of the mean; phi from
! the Boltzmann relation; ae_efield takes the field from it
         qmean = si/(real(nx0)*real(ny0))
         do j = 1, nyp0
            do i = 1, nx0
               wd(i,j) = -max(qis(i,j),1.0e-4*qmean)
               ae_phi(i,j) = ub2(i,j) + te*log(-wd(i,j)/qmean)
            enddo
         enddo
         wlog = 0.0
         return
      endif
      maxnewt = 8
      qmean = si/(real(nx0)*real(ny0))
      if (first) then
! start from the quasi-neutral solution: phi = U + Te ln(n_i/<n_i>)
         maxnewt = 100
         do j = 1, nyp0
            do i = 1, nx0
               ae_phi(i,j) = ub2(i,j) + te*log(max(qis(i,j)/qmean,1.0e-8))
            enddo
         enddo
      endif
! absolute tolerance of the CG residual: tol*Te times the Debye wavenumber
! squared of the mean density (a potential error of about tol*Te)
      rtol = tol*affp0*abs(qmean)*sqrt(real(nx0)*real(ny0))
      do it = 1, maxnewt
         call boltz(si)
! residual R = affp*(qis + rho_e) - k^2 phi
         call kapply(ae_phi,wq,1,0.0,tfft,tfmov)
         do j = 1, nyp0
            do i = 1, nx0
               wr(i,j) = affp0*(qis(i,j) + wd(i,j)) - wq(i,j)
               wc(i,j) = affp0*abs(wd(i,j))/te
            enddo
         enddo
         cbar = gmax(wc)
         eps = 1.0e-3*cbar
         do j = 1, nyp0
            do i = 1, nx0
               w1(i,j) = sqrt(wc(i,j)/(wc(i,j) + 0.1*cbar))
               w2(i,j) = sqrt(1.0 - w1(i,j)**2)
            enddo
         enddo
! solve (k^2 + c(x)) delta = R by preconditioned conjugate gradients
         wp = 0.0
         wq = 0.0
         r0 = sqrt(gdot(wr,wr))
         if (r0 <= rtol) exit
         call precond(wr,wz,cbar,eps,tfft,tfmov)
         wp(1:nx0,1:nyp0) = wz(1:nx0,1:nyp0)
         rz = gdot(wr,wz)
! the Newton step delta accumulates in wq
         do ic = 1, merge(300,60,first)
            call kapply(wp,wz,1,0.0,tfft,tfmov)
            wz(1:nx0,1:nyp0) = wz(1:nx0,1:nyp0)                          &
     &                       + wc(1:nx0,1:nyp0)*wp(1:nx0,1:nyp0)
            pq = gdot(wp,wz)
            if (pq <= 0.0) exit
            alpha = rz/pq
            wq(1:nx0,1:nyp0) = wq(1:nx0,1:nyp0) + alpha*wp(1:nx0,1:nyp0)
            wr(1:nx0,1:nyp0) = wr(1:nx0,1:nyp0) - alpha*wz(1:nx0,1:nyp0)
            niter(2) = niter(2) + 1
            if (sqrt(gdot(wr,wr)) < max(1.0e-3*r0,rtol)) exit
            call precond(wr,wz,cbar,eps,tfft,tfmov)
            rzn = gdot(wr,wz)
            beta = rzn/rz
            rz = rzn
            wp(1:nx0,1:nyp0) = wz(1:nx0,1:nyp0) + beta*wp(1:nx0,1:nyp0)
         enddo
! limit the Newton step to 2 Te (robust start in steep profiles)
         dmax = gmax(wq)
         if (dmax > 2.0*te) wq(1:nx0,1:nyp0) = wq(1:nx0,1:nyp0)*(2.0*te/dmax)
         ae_phi(1:nx0,1:nyp0) = ae_phi(1:nx0,1:nyp0) + wq(1:nx0,1:nyp0)
         niter(1) = it
         if (first .and. (kstrt0==1)) write (*,'(a,i4,a,es10.3,a,es10.3,a,i5)') &
     &      ' ae Newton ', it, ': |R| = ', r0, ', max|dphi|/Te = ', dmax/te,  &
     &      ', CG total ', niter(2)
         if (dmax < tol*te) exit
      enddo
      call boltz(si)
      end subroutine density
!
      end module modadiabatic2
