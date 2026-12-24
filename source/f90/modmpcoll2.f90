!> @file modmpcoll2.f90
!> @brief Binary Coulomb collisions between macro particles (module modmpcoll2),
!> shared by upic-emma and upic-es.

!-----------------------------------------------------------------------
!> @brief Binary Coulomb collisions, relativistic or not.
!>
!> @details Particles are paired at random inside each grid cell (T. Takizuka
!> and H. Abe, J. Comput. Phys. 25, 205 (1977)); every pair is scattered once
!> through the cumulative small-angle deflection of K. Nanbu, Phys. Rev. E 55,
!> 4642 (1997), in the centre-of-momentum frame with the relativistic rate of
!> F. Perez et al., Phys. Plasmas 19, 083104 (2012).  With rel = .false. the
!> pair is scattered with the Galilean formulas.
!>
!> <b>Units.</b>  The PIC step only knows ratios to omega_pe; the collision
!> rate also needs the number of real electrons in a cubic unit of length,
!>     N0 = n0*L0**3,  n0 = eps0*me*omega_pe**2/e**2,  L0 = ci*c/omega_pe,
!> where omega_pe (rad/s, \#omega_pe_MKS) belongs to the density that is 1 in
!> the code (the box-averaged electron density) and ci = 1/(c in code units).
!> L0 is c/omega_pe for the EM units, lambda_De for the ES units of upic-emma
!> and dx in upic-es.  With masses in me, charges in e, densities in n0, the
!> mean deflection of a pair is <cos chi> = exp(-s),
!>     s = za**2*zb**2*lnL*n*dt/(4 pi N0 mu**2 g**3)      (g << c).
!>
!> Every particle of a species has the same weight w (density, in n0, that one
!> macro particle adds to its cell).  Pairs of different weight are scattered
!> with the rejection method: the particle of the larger weight is changed with
!> probability w_min/w, so that energy and momentum are then conserved on
!> average; for equal weights they are conserved to round-off in every pair.
      module modmpcoll2
      implicit none
      private
      public :: coll_species, coll_init, coll_setup, coll_log, coll_rate
      public :: mpcoll2_like, mpcoll2_unlike, mpcoll2_fixed
      public :: coll_cosine
!
!> One species, as the collision operator sees it.
      type coll_species
!> charge number of one real particle (-1 electrons, Z ions; integer)
         integer :: z = -1
!> mass of one real particle, in me
         real :: m = 1.
!> density of real particles, in n0, of one macro particle in one cell;
!> 0 for a species without particles (immobile ions, fluid electrons)
         real :: w = 0.
!> thermal velocity in code units (used for the Coulomb logarithm only)
         real :: vt = 0.
      end type
!
      double precision, parameter :: pi = 3.14159265358979324d0
      double precision, parameter :: eps0 = 8.8541878128d-12
      double precision, parameter :: echarge = 1.602176634d-19
      double precision, parameter :: emass = 9.1093837015d-31
      double precision, parameter :: clight = 2.99792458d8
      double precision, parameter :: hbar = 1.054571817d-34
!> \#omega_pe_MKS, n0 (m^-3), L0 (m) and N0 = n0*L0**3
      double precision, public, protected :: coll_n0 = 0.d0
      double precision, public, protected :: coll_l0 = 0.d0
      double precision, public, protected :: coll_nl3 = 0.d0
      real, save :: cci = 1.
      logical, save :: crel = .false.
!
      contains
!
!-----------------------------------------------------------------------
      !> @brief Sets the physical scales.
      !> @param[in] omega_pe plasma frequency in rad/s of code density 1
      !> @param[in] ci reciprocal of the velocity of light in code units
      !> @param[in] rel relativistic (ppart holds gamma*v) or not (v)
      subroutine coll_init(omega_pe,ci,rel)
      real, intent(in) :: omega_pe, ci
      logical, intent(in) :: rel
      cci = ci; crel = rel
      coll_n0 = eps0*emass*(dble(omega_pe)/echarge)**2
      coll_l0 = dble(ci)*clight/dble(omega_pe)
      coll_nl3 = coll_n0*coll_l0**3
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Sets the scales and the Coulomb logarithms of all pairs of
      !> species, and prints them on rank 1.
      !> @param[in] sp the species, fluid or immobile ones included (they
      !>        count in the Debye length)
      !> @param[in] dens their box-averaged densities, in n0
      !> @param[in] lnl0 Coulomb logarithm for all pairs, or <= 0 to compute
      !> @param[in] dtc time between two collision steps, in 1/omega_pe
      !> @param[out] lnl Coulomb logarithms
      subroutine coll_setup(omega_pe,ci,rel,sp,dens,lnl0,dtc,kstrt,lnl)
      real, intent(in) :: omega_pe, ci, lnl0, dtc
      logical, intent(in) :: rel
      type(coll_species), dimension(:), intent(in) :: sp
      real, dimension(:), intent(in) :: dens
      integer, intent(in) :: kstrt
      real, dimension(:,:), intent(out) :: lnl
      integer :: i, j
      real :: dlm2, g, rate
      call coll_init(omega_pe,ci,rel)
      dlm2 = 0.
      do i = 1, size(sp)
         if (sp(i)%vt > 0.) dlm2 = dlm2 + dens(i)*real(sp(i)%z)**2/      &
     &(sp(i)%m*sp(i)%vt**2)
      enddo
      if (kstrt==1) then
         write (*,'(a,es11.4,a)') ' binary collisions: omega_pe = ',      &
     &omega_pe, ' rad/s for code density 1'
         write (*,'(a,es11.4,a,es11.4,a,es11.4)') '  n0 = ',              &
     &coll_n0*1.d-6, ' cm^-3,  unit of length = ', coll_l0*1.d6,          &
     &' um,  electrons per (unit of length)^3 = ', coll_nl3
      endif
      do i = 1, size(sp)
         do j = 1, size(sp)
            lnl(i,j) = lnl0
            if (lnl0 <= 0.) lnl(i,j) = coll_log(sp(i),sp(j),dlm2)
            g = sqrt(3.*(sp(i)%vt**2 + sp(j)%vt**2))
            if ((kstrt/=1) .or. (j < i) .or. (g <= 0.)) cycle
! fluid electrons do not collide
            if ((sp(i)%z < 0) .and. (sp(i)%w <= 0.)) cycle
            rate = coll_rate(sp(i),sp(j),dens(j),g,lnl(i,j))
            write (*,'(a,i3,a,i3,a,f8.3,a,es10.3,a)') '  species', i,     &
     &' on', j, ': ln Lambda =', lnl(i,j), ',  rate at the thermal '//    &
     &'speed =', rate, ' omega_pe'
! rejection scatters the heavier-weighted particle more rarely but harder
            if (min(sp(i)%w,sp(j)%w) > 0.) rate = rate                    &
     &*max(sp(i)%w,sp(j)%w)/min(sp(i)%w,sp(j)%w)
            if (rate*dtc > 0.05) write (*,'(a,es9.2,a)')                  &
     &'   warning: large deflections per collision step (mean s = ',      &
     &rate*dtc, '): relaxation comes out too slow; reduce the step'
         enddo
      enddo
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Coulomb logarithm of species a on species b.
      !>
      !> @details lnL = max(2, 0.5*ln(1 + (lambda_D/bmin)**2)), bmin the larger
      !> of the classical |za zb| e^2/(4 pi eps0 mu <g^2>) and the quantum
      !> hbar/(2 mu g), <g^2> = 3*(vta**2 + vtb**2).
      !> @param[in] a,b the two species
      !> @param[in] dlm2 1/lambda_D**2 in code units, sum of n z**2/(m vt**2)
      function coll_log(a,b,dlm2)
      type(coll_species), intent(in) :: a, b
      real, intent(in) :: dlm2
      real :: coll_log
      double precision :: g2, mu, bcl, bqu, dl, v0
      coll_log = 2.
      g2 = 3.d0*(dble(a%vt)**2 + dble(b%vt)**2)
      if ((g2 <= 0.d0) .or. (dlm2 <= 0.)) return
      v0 = clight*cci
      g2 = g2*v0*v0
      mu = emass*dble(a%m)*dble(b%m)/(dble(a%m) + dble(b%m))
      bcl = abs(dble(a%z)*dble(b%z))*echarge**2/(4.d0*pi*eps0*mu*g2)
      bqu = 0.5d0*hbar/(mu*sqrt(g2))
      dl = coll_l0/sqrt(dble(dlm2))
      coll_log = max(2.d0,0.5d0*log(1.d0 + (dl/max(bcl,bqu))**2))
      end function
!
!-----------------------------------------------------------------------
      !> @brief Momentum-loss rate, in omega_pe, of a particle of species a
      !> with relative velocity g in species b of density n (in n0), at rest.
      function coll_rate(a,b,n,g,lnl)
      type(coll_species), intent(in) :: a, b
      real, intent(in) :: n, g, lnl
      real :: coll_rate, mu
      mu = a%m*b%m/(a%m + b%m)
      coll_rate = (real(a%z)*real(b%z))**2*lnl*n/                        &
     &(4.d0*pi*coll_nl3*mu*a%m*g**3)
      end function
!
!-----------------------------------------------------------------------
      !> @brief Collisions inside one species.
      !>
      !> @details A cell with an odd number of particles collides its first
      !> three as (1,2), (2,3), (3,1) with half the step each.  The density in
      !> the rate is w*(N-1): a particle does not collide with itself, and with
      !> N instead the mean rate would be too large by 1/(particles per cell).
      !>
      !> @param[in,out] ppart tiled particles, sorted by tile
      !> @param[in] kpic number of particles in each tile
      !> @param[in] a the species
      !> @param[in] lnl Coulomb logarithm
      !> @param[in] dtc time covered by this call, in 1/omega_pe
      !> @param[in] iseed integers that select the random numbers (step, pair)
      !> @param[in] noff,nyp first row and number of rows of this partition
      !> @param[in] nx,mx,my,mx1 cells in x, tile size, tiles in x
      !> @param[in] delta cell sizes
      !> @param[in,out] tcoll accumulated time
      subroutine mpcoll2_like(ppart,kpic,a,lnl,dtc,iseed,noff,nyp,nx,mx, &
     &my,mx1,delta,tcoll)
      real, dimension(:,:,:), intent(inout) :: ppart
      integer, dimension(:), intent(in) :: kpic
      type(coll_species), intent(in) :: a
      real, intent(in) :: lnl, dtc
      integer, dimension(2), intent(in) :: iseed
      integer, intent(in) :: noff, nyp, nx, mx, my, mx1
      real, dimension(:), intent(in) :: delta
      real, intent(inout) :: tcoll
! local data
      integer :: k, ic, i, n, i0, j1, j2, j3, ncell
      integer(8) :: st
      real :: s0, c0
      integer, dimension(:), allocatable :: ip, ks
      integer, dimension(4) :: itime
      double precision :: dtime
      call dtimer(dtime,itime,-1)
      c0 = real(a%z)**4*lnl*dtc/(4.d0*pi*coll_nl3)*a%w
!$OMP PARALLEL PRIVATE(k,ic,i,n,i0,j1,j2,j3,ncell,st,s0,ip,ks)
      allocate(ip(max(1,maxval(kpic))),ks(mx*my+1))
!$OMP DO SCHEDULE(DYNAMIC)
      do k = 1, size(kpic)
         if (kpic(k) < 2) cycle
         call coll_seed(st,iseed,noff,k)
         call cell_lists(ppart,kpic(k),k,noff,nyp,nx,mx,my,mx1,delta,st, &
     &ip,ks,ncell)
         do ic = 1, ncell
            i0 = ks(ic) - 1
            n = ks(ic+1) - ks(ic)
            if (n < 2) cycle
            s0 = c0*real(n - 1)
            i = 1
            if (mod(n,2) /= 0) then
               j1 = ip(i0+1); j2 = ip(i0+2); j3 = ip(i0+3)
               call scatter(ppart(3:5,j1,k),ppart(3:5,j2,k),a%m,a%m,     &
     &0.5*s0,.true.,.true.,st)
               call scatter(ppart(3:5,j2,k),ppart(3:5,j3,k),a%m,a%m,     &
     &0.5*s0,.true.,.true.,st)
               call scatter(ppart(3:5,j3,k),ppart(3:5,j1,k),a%m,a%m,     &
     &0.5*s0,.true.,.true.,st)
               i = 4
            endif
            do while (i < n)
               call scatter(ppart(3:5,ip(i0+i),k),                       &
     &ppart(3:5,ip(i0+i+1),k),a%m,a%m,s0,.true.,.true.,st)
               i = i + 2
            enddo
         enddo
      enddo
!$OMP END DO
      deallocate(ip,ks)
!$OMP END PARALLEL
      call dtimer(dtime,itime,1)
      tcoll = tcoll + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Collisions between two species a and b.
      !>
      !> @details max(Na,Nb) pairs per cell: the particles of the smaller set
      !> are used several times.  Arguments as in mpcoll2_like.
      subroutine mpcoll2_unlike(ppa,kpa,a,ppb,kpb,b,lnl,dtc,iseed,noff,  &
     &nyp,nx,mx,my,mx1,delta,tcoll)
      real, dimension(:,:,:), intent(inout) :: ppa, ppb
      integer, dimension(:), intent(in) :: kpa, kpb
      type(coll_species), intent(in) :: a, b
      real, intent(in) :: lnl, dtc
      integer, dimension(2), intent(in) :: iseed
      integer, intent(in) :: noff, nyp, nx, mx, my, mx1
      real, dimension(:), intent(in) :: delta
      real, intent(inout) :: tcoll
! local data
      integer :: k, ic, i, na, nb, np, ja, jb, ncell
      integer(8) :: st
      real :: s0, c0, wmin, pa, pb
      logical :: la, lb
      integer, dimension(:), allocatable :: ia, ib, ka, kb
      integer, dimension(4) :: itime
      double precision :: dtime
      call dtimer(dtime,itime,-1)
      wmin = min(a%w,b%w)
      pa = wmin/a%w; pb = wmin/b%w
      c0 = (real(a%z)*real(b%z))**2*lnl*dtc/(4.d0*pi*coll_nl3)           &
     &*a%w*b%w/wmin
!$OMP PARALLEL PRIVATE(k,ic,i,na,nb,np,ja,jb,ncell,st,s0,la,lb,ia,ib,ka,kb)
      allocate(ia(max(1,maxval(kpa))),ib(max(1,maxval(kpb))))
      allocate(ka(mx*my+1),kb(mx*my+1))
!$OMP DO SCHEDULE(DYNAMIC)
      do k = 1, size(kpa)
         if ((kpa(k) < 1) .or. (kpb(k) < 1)) cycle
         call coll_seed(st,iseed,noff,k)
         call cell_lists(ppa,kpa(k),k,noff,nyp,nx,mx,my,mx1,delta,st,    &
     &ia,ka,ncell)
         call cell_lists(ppb,kpb(k),k,noff,nyp,nx,mx,my,mx1,delta,st,    &
     &ib,kb,ncell)
         do ic = 1, ncell
            na = ka(ic+1) - ka(ic)
            nb = kb(ic+1) - kb(ic)
            np = max(na,nb)
            if (min(na,nb) < 1) cycle
! n_a n_b/n_ab, n_ab = np*wmin
            s0 = c0*real(na)*real(nb)/real(np)
            do i = 0, np - 1
               ja = ia(ka(ic) + mod(i,na))
               jb = ib(kb(ic) + mod(i,nb))
               la = .true.; lb = .true.
               if (pa < 1.) la = (rnd(st) < pa)
               if (pb < 1.) lb = (rnd(st) < pb)
               call scatter(ppa(3:5,ja,k),ppb(3:5,jb,k),a%m,b%m,s0,la,lb,&
     &st)
            enddo
         enddo
      enddo
!$OMP END DO
      deallocate(ia,ib,ka,kb)
!$OMP END PARALLEL
      call dtimer(dtime,itime,1)
      tcoll = tcoll + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Collisions with an immobile neutralizing ion background:
      !> elastic pitch-angle scattering on infinitely heavy ions of charge zi.
      !>
      !> @details The electron density that the background neutralizes is qb
      !> (in n0, at the grid points, guard cells filled); the density of a cell
      !> is the mean of its four corners.  s = zi*qb*lnL*dt*.../(p**2 v).
      subroutine mpcoll2_fixed(ppart,kpic,a,zi,qb,lnl,dtc,iseed,noff,nyp,&
     &nx,mx,my,mx1,delta,tcoll)
      real, dimension(:,:,:), intent(inout) :: ppart
      integer, dimension(:), intent(in) :: kpic
      type(coll_species), intent(in) :: a
      integer, intent(in) :: zi
      real, dimension(:,:), intent(in) :: qb
      real, intent(in) :: lnl, dtc
      integer, dimension(2), intent(in) :: iseed
      integer, intent(in) :: noff, nyp, nx, mx, my, mx1
      real, dimension(:), intent(in) :: delta
      real, intent(inout) :: tcoll
! local data
      integer :: k, j, i, l
      integer(8) :: st
      real :: c0, u2, u, s, gam, cosc, dens
      real, dimension(3) :: v
      integer, dimension(4) :: itime
      double precision :: dtime
      call dtimer(dtime,itime,-1)
      c0 = real(a%z)**2*real(zi)*lnl*dtc/(4.d0*pi*coll_nl3*a%m**2)
!$OMP PARALLEL DO PRIVATE(k,j,i,l,st,u2,u,s,gam,cosc,dens,v)              &
!$OMP& SCHEDULE(DYNAMIC)
      do k = 1, size(kpic)
         call coll_seed(st,iseed,noff,k)
         do j = 1, kpic(k)
            i = min(nx,1 + int(ppart(1,j,k)/delta(1)))
            l = min(nyp,max(1,1 + int(ppart(2,j,k)/delta(2)) - noff))
            dens = 0.25*(qb(i,l) + qb(i+1,l) + qb(i,l+1) + qb(i+1,l+1))
            v = ppart(3:5,j,k)
            u2 = v(1)**2 + v(2)**2 + v(3)**2
            if ((u2 <= 0.) .or. (dens <= 0.)) cycle
            u = sqrt(u2)
            gam = 1.
            if (crel) gam = sqrt(1. + u2*cci*cci)
            s = c0*dens*gam/(u*u2)
            cosc = coll_cosine(s,rnd(st))
            call rotate(v,u,cosc,rnd(st))
            ppart(3:5,j,k) = v
         enddo
      enddo
!$OMP END PARALLEL DO
      call dtimer(dtime,itime,1)
      tcoll = tcoll + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Lists the particles of tile k by cell, in random order.
      !> @param[out] ip particle numbers; those of cell ic are
      !>        ip(ks(ic):ks(ic+1)-1)
      !> @param[out] ks start of each cell in ip
      !> @param[out] ncell number of cells of the tile
      subroutine cell_lists(ppart,npp,k,noff,nyp,nx,mx,my,mx1,delta,st,  &
     &ip,ks,ncell)
      real, dimension(:,:,:), intent(in) :: ppart
      integer, intent(in) :: npp, k, noff, nyp, nx, mx, my, mx1
      real, dimension(:), intent(in) :: delta
      integer(8), intent(inout) :: st
      integer, dimension(:), intent(inout) :: ip, ks
      integer, intent(out) :: ncell
      integer :: j, ic, noffp, moffp, ncx, ncy, n, l, it
      integer, dimension(npp) :: kc
      moffp = (k - 1)/mx1
      noffp = mx*(k - mx1*moffp - 1)
      moffp = my*moffp
      ncx = min(mx,nx-noffp); ncy = min(my,nyp-moffp)
      ncell = ncx*ncy
      ks(1:ncell+1) = 0
      do j = 1, npp
         ic = max(0,min(ncx-1,int(ppart(1,j,k)/delta(1)) - noffp))       &
     &      + ncx*max(0,min(ncy-1,int(ppart(2,j,k)/delta(2)) - noff      &
     &      - moffp)) + 1
         kc(j) = ic
         ks(ic) = ks(ic) + 1
      enddo
! ks(ic) = one past the last entry of cell ic, then filled downwards
      n = 1
      do ic = 1, ncell
         n = n + ks(ic)
         ks(ic) = n
      enddo
      ks(ncell+1) = n
      do j = npp, 1, -1
         ic = kc(j)
         ks(ic) = ks(ic) - 1
         ip(ks(ic)) = j
      enddo
! random order inside each cell
      do ic = 1, ncell
         do j = ks(ic+1) - 1, ks(ic) + 1, -1
            l = ks(ic) + min(j-ks(ic),int(rnd(st)*real(j - ks(ic) + 1)))
            it = ip(j); ip(j) = ip(l); ip(l) = it
         enddo
      enddo
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Scatters one pair.
      !> @param[in,out] ua,ub velocities v, or gamma*v if relativistic
      !> @param[in] am,bm masses in me
      !> @param[in] s0 s*mu**2*g**3 of the pair, in code units
      !> @param[in] la,lb change a, change b
      subroutine scatter(ua,ub,am,bm,s0,la,lb,st)
      real, dimension(3), intent(inout) :: ua, ub
      real, intent(in) :: am, bm, s0
      logical, intent(in) :: la, lb
      integer(8), intent(inout) :: st
      real, dimension(3) :: g, g0, pa, pb, vc
      real :: gm, mu, s, cosc, ea, eb, et, eas, ebs, gc, gc1, r1, r2
      r1 = rnd(st); r2 = rnd(st)
      if (.not. crel) then
         g0 = ua - ub
         gm = sqrt(g0(1)**2 + g0(2)**2 + g0(3)**2)
         if (gm <= 0.) return
         mu = am*bm/(am + bm)
         s = s0/(mu*mu*gm**3)
         g = g0
         cosc = coll_cosine(s,r1)
         call rotate(g,gm,cosc,r2)
         g = g - g0
         if (la) ua = ua + (mu/am)*g
         if (lb) ub = ub - (mu/bm)*g
         return
      endif
! relativistic: momenta in me*c, energies in me*c**2
      pa = am*cci*ua; pb = bm*cci*ub
      ea = sqrt(am*am + pa(1)**2 + pa(2)**2 + pa(3)**2)
      eb = sqrt(bm*bm + pb(1)**2 + pb(2)**2 + pb(3)**2)
      et = ea + eb
      vc = (pa + pb)/et
      gc = 1./sqrt(1. - (vc(1)**2 + vc(2)**2 + vc(3)**2))
      gc1 = gc*gc/(gc + 1.)
! momentum of a and energies in the centre-of-momentum frame
      g = pa + (gc1*dot_product(vc,pa) - gc*ea)*vc
      eas = gc*(ea - dot_product(vc,pa))
      ebs = gc*(eb - dot_product(vc,pb))
      gm = sqrt(g(1)**2 + g(2)**2 + g(3)**2)
      if (gm <= 0.) return
      s = s0*cci**3/(ea*eb)*gc*gm/et*(eas*ebs/(gm*gm) + 1.)**2
      cosc = coll_cosine(s,r1)
      call rotate(g,gm,cosc,r2)
      if (la) ua = (g + (gc1*dot_product(vc,g) + gc*eas)*vc)/(am*cci)
      if (lb) ub = (-g + (-gc1*dot_product(vc,g) + gc*ebs)*vc)/(bm*cci)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Cosine of the cumulative deflection, from a uniform random
      !> number r in (0,1): density A exp(A cos chi)/(2 sinh A) with
      !> coth A - 1/A = exp(-s); the fit of A(s) is that of Perez et al.
      elemental function coll_cosine(s,r)
      real, intent(in) :: s, r
      real :: coll_cosine, ai
      if (s < 0.1) then
         coll_cosine = 1. + s*log(r)
      else if (s < 6.) then
         if (s < 3.) then
            ai = 0.0056958 + s*(0.9560202 + s*(-0.508139 + s*(0.47913906 &
     &         + s*(-0.12788975 + s*0.02389567))))
         else
            ai = exp(s)/3.
         endif
         coll_cosine = ai*log(exp(-1./ai) + 2.*r*sinh(1./ai))
      else
         coll_cosine = 2.*r - 1.
      endif
      coll_cosine = max(-1.,min(1.,coll_cosine))
      end function
!
!-----------------------------------------------------------------------
      !> @brief Turns the vector g, of length gm, by the angle acos(cosc) about
      !> an axis chosen by r (azimuth 2 pi r).
      subroutine rotate(g,gm,cosc,r)
      real, dimension(3), intent(inout) :: g
      real, intent(in) :: gm, cosc, r
      real, dimension(3) :: h
      real :: gp, sinc, cp, sp
      sinc = sqrt((1. - cosc)*(1. + cosc))
      cp = cos(2.*real(pi)*r); sp = sin(2.*real(pi)*r)
      gp = sqrt(g(2)**2 + g(3)**2)
      if (gp > 1.e-10*gm) then
         h(1) = gp*cp
         h(2) = -(g(2)*g(1)*cp + gm*g(3)*sp)/gp
         h(3) = -(g(3)*g(1)*cp - gm*g(2)*sp)/gp
      else
         h = (/ 0., gm*cp, gm*sp /)
      endif
      g = cosc*g + sinc*h
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Random state of one tile: a hash of the step, the pair of
      !> species, the partition and the tile, so that a run does not depend
      !> on the number of OpenMP threads.
      subroutine coll_seed(st,iseed,noff,k)
      integer(8), intent(out) :: st
      integer, dimension(2), intent(in) :: iseed
      integer, intent(in) :: noff, k
      integer(8), parameter :: m31 = 2147483647_8
      integer(8), dimension(2) :: h
      integer, dimension(4) :: v
      integer :: i, l
      v = (/ iseed(1), iseed(2), noff, k /)
      h = (/ 1234567_8, 7654321_8 /)
      do i = 1, 4
         do l = 1, 2
            h(l) = mod(h(l)*48271_8 + int(v(i),8)*69621_8 + 12345_8,m31)
            h(l) = ieor(h(l),ishft(h(l),-15))
            h(l) = mod(h(l)*39373_8 + int(l,8),m31)
            h(l) = ieor(h(l),ishft(h(l),-13))
         enddo
      enddo
      st = ior(ishft(h(1),32),h(2))
      if (st == 0_8) st = 88172645463325252_8
      do i = 1, 8
         st = ieor(st,ishft(st,13))
         st = ieor(st,ishft(st,-7))
         st = ieor(st,ishft(st,17))
      enddo
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Uniform random number in (0,1) (xorshift64).
      function rnd(st)
      integer(8), intent(inout) :: st
      real :: rnd
      st = ieor(st,ishft(st,13))
      st = ieor(st,ishft(st,-7))
      st = ieor(st,ishft(st,17))
      rnd = real((dble(ishft(st,-12)) + 0.5d0)*2.d0**(-52))
      end function
!
      end module modmpcoll2
