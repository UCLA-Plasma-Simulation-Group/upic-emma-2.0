!> @file modibcoll2.f90
!> @brief Binary Coulomb collisions and a speed-distribution diagnostic
!> for upic-es (electrons, with immobile ions as scattering centres).
!>
!> STAND-IN for modmpcoll2.f90 (patch 0015), which is not in the public
!> repository.  Independent code; it reads the same deck keywords.
!>
!> Method: Takizuka-Abe random pairs per cell, Nanbu cumulative angle with
!> the fit of Perez et al. (2012), non-relativistic, equal weights.
!> e-e : pairs of electrons in one cell, mu = m/2, local density.
!> e-i : every electron scatters on an ion at rest of infinite mass, with
!>       the box-averaged ion density n_e/Z.
!> Units of upic-es: length dx, time 1/omega_pe, velocity dx*omega_pe.
!> With N = n_e dx**3 (real electrons in a cube of side dx):
!>    s_ei = Z lnL/(4 pi N) dt/v**3 ,  s_ee = 4 lnL/(4 pi N) (n/n0) dt/g**3
!> and <cos chi> = exp(-s).
      module modibcoll2
      use omp_lib
      implicit none
      private
      public :: ibc_init, ibc_collide, ibc_fv, ibc_cosx, ibc_seed
      integer, parameter :: i8 = selected_int_kind(18)
      double precision, parameter :: pi = 3.141592653589793d0
      double precision, save :: cei = 0.d0, cee = 0.d0
      integer(i8), allocatable, save :: rs(:)
      contains
!
      subroutine ibc_init(omegap,TkeV,vth,Z,clog,ntile,kstrt)
! omegap in rad/s, TkeV and vth give the cell size in metres
      real, intent(in) :: omegap, TkeV, vth, Z, clog
      integer, intent(in) :: ntile, kstrt
      double precision :: dxm, dn, an
      dxm = sqrt(TkeV/510.99895d0)*2.99792458d8/(omegap*vth)
      dn = omegap**2*8.8541878d-12*9.1093837d-31/(1.60217663d-19)**2
      an = dn*dxm**3
      cei = Z*clog/(4.d0*pi*an)
      cee = 4.d0*clog/(4.d0*pi*an)
      if (kstrt==1) then
         write (*,'(a,es10.3,a,es10.3,a,f9.2)') '  collisions: n_e = ',  &
     &dn*1.d-6, ' cm^-3, dx = ', dxm, ' m, n_e dx^3 = ', an
         write (*,'(a,f7.3,a,f6.2,a,es10.3)') '  lnL = ', clog, ', Z = ',&
     &Z, ', nu_ei/omega_pe (Braginskii, initial T) = ',                   &
     &cei/vth**3*sqrt(2.d0/pi)/3.d0
      endif
      call ibc_seed(ntile,kstrt)
      end subroutine
!
      subroutine ibc_seed(ntile,kstrt)
      integer, intent(in) :: ntile, kstrt
      integer :: i, k
      double precision :: u
      if (allocated(rs)) deallocate(rs)
      allocate(rs(ntile))
      do i = 1, ntile
         rs(i) = 88172645463325252_i8 + 7919_i8*i + 104729_i8*kstrt
         do k = 1, 50
            u = ran(rs(i))
         end do
      end do
      end subroutine
!
      double precision function ran(s)
! xorshift64, uniform in (0,1)
      integer(i8), intent(inout) :: s
      s = ieor(s,ishft(s,13)); s = ieor(s,ishft(s,-7))
      s = ieor(s,ishft(s,17))
      ran = (dble(ishft(s,-11)) + 0.5d0)*1.1102230246251565d-16
      end function
!
      double precision function ibc_cosx(s,u)
! cosine of the cumulative scattering angle
      double precision, intent(in) :: s, u
      double precision :: a, ai
      if (s < 0.1d0) then
         ibc_cosx = 1.d0 + s*log(u)
      else if (s < 3.d0) then
         ai = 0.0056958d0 + 0.9560202d0*s - 0.508139d0*s**2 +            &
     &0.47913906d0*s**3 - 0.12788975d0*s**4 + 0.02389567d0*s**5
         a = 1.d0/ai
         ibc_cosx = ai*log(exp(-a) + 2.d0*u*sinh(a))
      else if (s < 6.d0) then
         a = 3.d0*exp(-s)
         ibc_cosx = log(exp(-a) + 2.d0*u*sinh(a))/a
      else
         ibc_cosx = 2.d0*u - 1.d0
      endif
      ibc_cosx = max(-1.d0,min(1.d0,ibc_cosx))
      end function
!
      subroutine rotate(g,s,st)
! turns the vector g by the angle chi(s), azimuth uniform
      double precision, intent(inout) :: g(3)
      double precision, intent(in) :: s
      integer(i8), intent(inout) :: st
      double precision :: c, sn, ph, gp, gm, hx, hy, hz, cp, sp
      c = ibc_cosx(s,ran(st)); sn = sqrt(max(0.d0,1.d0 - c*c))
      ph = 2.d0*pi*ran(st); cp = cos(ph)*sn; sp = sin(ph)*sn
      gp = sqrt(g(2)**2 + g(3)**2); gm = sqrt(gp*gp + g(1)**2)
      if (gp > 1.d-12*gm) then
         hx = gp*cp
         hy = -(g(1)*g(2)*cp + gm*g(3)*sp)/gp
         hz = -(g(1)*g(3)*cp - gm*g(2)*sp)/gp
      else
         hx = 0.d0; hy = gm*cp; hz = gm*sp
      endif
      g(1) = g(1)*c + hx; g(2) = g(2)*c + hy; g(3) = g(3)*c + hz
      end subroutine
!
      subroutine ibc_collide(ppart,kpic,dtc,ppc0,dy,mx,my,mx1,noff,lee,lei)
! ppart(1:5,n,tile) = x, y, vx, vy, vz ; ppc0 = mean electrons per cell
      real, intent(inout) :: ppart(:,:,:)
      integer, intent(in) :: kpic(:), mx, my, mx1, noff
      real, intent(in) :: dtc, dy
      double precision, intent(in) :: ppc0
      logical, intent(in) :: lee, lei
      integer :: l
!$OMP PARALLEL DO SCHEDULE(dynamic)
      do l = 1, size(kpic)
         if (kpic(l) > 0) call tile(ppart(:,1:kpic(l),l),kpic(l),l,dtc,   &
     &ppc0,dy,mx,my,mx1,noff,lee,lei)
      end do
!$OMP END PARALLEL DO
      end subroutine
!
      subroutine tile(p,n,l,dtc,ppc0,dy,mx,my,mx1,noff,lee,lei)
! collisions in one tile; all work variables are local to the thread
      integer, intent(in) :: n, l, mx, my, mx1, noff
      real, intent(inout) :: p(5,n)
      real, intent(in) :: dtc, dy
      double precision, intent(in) :: ppc0
      logical, intent(in) :: lee, lei
      integer :: j, k, nc, ic, x0, y0, i1, i2, m
      integer :: ist(mx*my+1), ifl(mx*my)
      integer, allocatable :: idx(:), icl(:)
      double precision :: g(3), g0(3), v2, s, w
      if (lei) then
         do j = 1, n
            g = p(3:5,j)
            v2 = max(g(1)**2 + g(2)**2 + g(3)**2,1.d-30)
            s = cei*dtc/(v2*sqrt(v2))
            call rotate(g,s,rs(l))
            p(3:5,j) = g
         end do
      endif
      if (lee) then
         allocate(idx(n),icl(n))
         x0 = mod(l-1,mx1)*mx; y0 = ((l-1)/mx1)*my + noff
         ist = 0
         do j = 1, n
            i1 = min(mx-1,max(0,int(p(1,j)) - x0))
            i2 = min(my-1,max(0,int(p(2,j)/dy) - y0))
            icl(j) = 1 + i1 + mx*i2
            ist(icl(j)+1) = ist(icl(j)+1) + 1
         end do
         do k = 1, mx*my
            ist(k+1) = ist(k+1) + ist(k)
         end do
         ifl = ist(1:mx*my)
         do j = 1, n
            ifl(icl(j)) = ifl(icl(j)) + 1
            idx(ifl(icl(j))) = j
         end do
         do ic = 1, mx*my
            nc = ist(ic+1) - ist(ic)
            if (nc < 2) cycle
            do k = nc, 2, -1
               m = 1 + int(ran(rs(l))*k)
               j = idx(ist(ic)+k); idx(ist(ic)+k) = idx(ist(ic)+m)
               idx(ist(ic)+m) = j
            end do
            w = cee*dtc*dble(nc)/ppc0
            k = 1
            if (mod(nc,2) == 1) then
! three electrons: pairs 12, 13, 23 with half the step each
               call pair(1,2,0.5d0*w); call pair(1,3,0.5d0*w)
               call pair(2,3,0.5d0*w)
               k = 4
            endif
            do m = k, nc-1, 2
               call pair(m,m+1,w)
            end do
         end do
      endif
      contains
      subroutine pair(ia,ib,ws)
      integer, intent(in) :: ia, ib
      double precision, intent(in) :: ws
      integer :: ja, jb
      ja = idx(ist(ic)+ia); jb = idx(ist(ic)+ib)
      g0 = p(3:5,ja) - p(3:5,jb); g = g0
      v2 = max(g(1)**2 + g(2)**2 + g(3)**2,1.d-30)
      s = ws/(v2*sqrt(v2))
      call rotate(g,s,rs(l))
      p(3:5,ja) = p(3:5,ja) + 0.5d0*(g - g0)
      p(3:5,jb) = p(3:5,jb) - 0.5d0*(g - g0)
      end subroutine
      end subroutine
!
      subroutine ibc_fv(ppart,kpic,h,nb,vmax,mom)
! h: counts of |v - <v>| in nb bins of [0,vmax]
! mom: number, <v>(3), <w_i**2>(3), <w**4>, with w = v - <v> (this rank's
! mean: use one MPI rank for the diagnostic)
      real, intent(in) :: ppart(:,:,:)
      integer, intent(in) :: kpic(:), nb
      double precision, intent(in) :: vmax
      double precision, intent(out) :: h(nb), mom(8)
      integer :: l, j, i
      double precision :: a(3), w(3), w2, q(4), c
      a = 0.d0; c = 0.d0
!$OMP PARALLEL DO PRIVATE(j) REDUCTION(+:a,c)
      do l = 1, size(kpic)
         do j = 1, kpic(l)
            a = a + ppart(3:5,j,l)
         end do
         c = c + kpic(l)
      end do
      a = a/c; h = 0.d0; q = 0.d0
!$OMP PARALLEL DO PRIVATE(j,i,w,w2) REDUCTION(+:h,q)
      do l = 1, size(kpic)
         do j = 1, kpic(l)
            w = ppart(3:5,j,l) - a
            w2 = sum(w*w)
            q(1:3) = q(1:3) + w*w; q(4) = q(4) + w2*w2
            i = 1 + int(sqrt(w2)/vmax*nb)
            if (i <= nb) h(i) = h(i) + 1.d0
         end do
      end do
      mom(1) = c; mom(2:4) = a; mom(5:7) = q(1:3)/c; mom(8) = q(4)/c
      end subroutine
      end module
