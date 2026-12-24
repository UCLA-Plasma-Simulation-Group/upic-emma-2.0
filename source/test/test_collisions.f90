!> @file test_collisions.f90
!> @brief Tests of module modmpcoll2 against analytic rates (no fields, no
!> motion): make -f makefile-tp12 test-coll.
!> Each line gives measured, expected, and the relative difference; the
!> program ends with the number of failures.
      program test_collisions
      use modmpcoll2
      implicit none
      integer, parameter :: nx = 32, ny = 32, mx = 8, my = 16
      integer, parameter :: mx1 = nx/mx, nt = mx1*(ny/my)
      real, dimension(2) :: delta = (/ 0.5, 2.0 /)
      real, parameter :: pi = 3.14159265358979, omega = 5.64e13
      real, parameter :: lnl = 10.
      real, dimension(:,:,:), allocatable :: pa, pb
      integer, dimension(nt) :: ka, kb
      type(coll_species) :: a, b
      real :: tcoll = 0., ci, c, rate, dtc, s, m0, e0, e1, tx, ty, t1, t2
      real :: hstep = 0.005, heq = 0.002, teq = 0.04, x1, x2, vt, m(8), n(8), m9(8), n9(8), dt1, dt2
      real, dimension(nx+2,ny+2) :: qb
      integer :: i, nfail = 0, nstep
      character(len=16) :: arg
      integer(8), parameter :: nr = 4000000
      call random_seed(put=(/ (i*7919, i=1,64) /))
! optional arguments: step of tests 5 and 6, duration of test 6
      if (command_argument_count() > 0) then
         call get_command_argument(1,arg); read (arg,*) hstep
         heq = 0.4*hstep
      endif
      if (command_argument_count() > 1) then
         call get_command_argument(2,arg); read (arg,*) teq
      endif
! 1. deflection law
      do i = 1, 5
         s = merge(0.05,merge(0.3,merge(1.0,merge(2.5,4.0,i==4),i==3),   &
     &i==2),i==1)
         call check('<cos chi>',meancos(s),exp(-s),0.01)
      enddo
! 2. beam slowing on an immobile background of charge 3, density 1
      ci = 0.05; vt = 1.0
      call coll_init(omega,ci,.false.); c = lnl/(4.*pi*coll_nl3)
      a = coll_species(z=-1,m=1.,w=1./100.,vt=vt)
      call load(pa,ka,100.,.false.); pa(3,:,:) = 1.
      qb = 1.; dtc = 0.005/(3.*c)
      do i = 1, 100
         call mpcoll2_fixed(pa,ka,a,3,qb,lnl,dtc,(/i,1/),0,ny,nx,mx,my,  &
     &mx1,delta,tcoll)
      enddo
      m = mom(pa,ka)
      call check('beam on fixed Z=3 background',m(1),exp(-0.5),0.01)
! 3. the same on mobile heavy ions, 1:1 macro particles (weights 3:1)
      b = coll_species(z=3,m=1.e6,w=1./300.,vt=0.)
      call load(pa,ka,100.,.false.); pa(3,:,:) = 1.
      call load(pb,kb,100.,.false.)
      do i = 1, 100
         call mpcoll2_unlike(pa,ka,a,pb,kb,b,lnl,dtc,(/i,1/),0,ny,nx,mx, &
     &my,mx1,delta,tcoll)
      enddo
      m = mom(pa,ka); n = mom(pb,kb)
      call check('beam on mobile Z=3 ions, weights 3:1',m(1),exp(-0.5),  &
     &0.02)
      call check('  momentum gained by the ions',                       &
     &n(1)*b%m*b%w/a%w,1.-exp(-0.5),0.02)
! 4. relativistic beam, u = 2, on fixed ions: rate c*gamma/u**3
      call coll_init(omega,1.,.true.); c = lnl/(4.*pi*coll_nl3)
      call load(pa,ka,100.,.false.); pa(3,:,:) = 2.
      dtc = 0.005/(c*sqrt(5.)/8.)
      do i = 1, 100
         call mpcoll2_fixed(pa,ka,a,1,qb,lnl,dtc,(/i,1/),0,ny,nx,mx,my,  &
     &mx1,delta,tcoll)
      enddo
      m = mom(pa,ka)
      call check('relativistic beam, fixed ions',m(1)/2.,exp(-0.5),0.01)
      b = coll_species(z=1,m=1.e6,w=1./100.,vt=0.)
      call load(pa,ka,100.,.false.); pa(3,:,:) = 2.
      call load(pb,kb,100.,.false.)
      do i = 1, 100
         call mpcoll2_unlike(pa,ka,a,pb,kb,b,lnl,dtc,(/i,1/),0,ny,nx,mx, &
     &my,mx1,delta,tcoll)
      enddo
      m = mom(pa,ka)
      call check('relativistic beam, mobile ions',m(1)/2.,exp(-0.5),0.02)
! 4b. relativistic electron beam on cold electrons: dE/dt = n c/beta
      call eloss(1.); call eloss(20.)
! 5. isotropization of electrons, dTx/dt of NRL, for 1000 and for 4
! randomly placed particles per cell, and with the relativistic kernel
      do i = 1, 4
         ci = 0.05; vt = 1.; if (i==4) vt = 1.
         if (i==4) ci = 0.005
         call coll_init(omega,ci,(i==4)); c = lnl/(4.*pi*coll_nl3)
         call aniso(i,c)
      enddo
! 6. temperature equilibration, mass ratio 4, Z = 1 and Z = 4
      call equil(1); call equil(4)
! 7. hot plasma: monoenergetic u = 2 relaxes to a Maxwell-Juttner
! distribution, <gamma> = 3 T + K1(1/T)/K2(1/T), T = <u v>/3
      call coll_init(omega,1.,.true.); c = lnl/(4.*pi*coll_nl3)
      a = coll_species(z=-1,m=1.,w=1./200.,vt=1.)
      call load(pa,ka,200.,.false.)
      call shell(pa,ka,2.); m = mom(pa,ka); m0 = m(7)
      dtc = 0.05/c
      do i = 1, 1500
         call mpcoll2_like(pa,ka,a,lnl,dtc,(/i,1/),0,ny,nx,mx,my,mx1,    &
     &delta,tcoll)
      enddo
      m = mom(pa,ka); n = mom(pa,ka)
      t1 = m(8)/3.
      call check('relativistic energy conserved',m(7),m0,1.e-10)
      call check('relaxes to Maxwell-Juttner, <gamma>',m(7),3.*t1        &
     &+ kratio(1./t1),0.003)
      write (*,'(i4,a)') nfail, ' failures'
      if (nfail > 0) stop 1
!
      contains
!
      subroutine check(txt,x,y,tol)
      character(len=*), intent(in) :: txt
      real, intent(in) :: x, y, tol
      character(len=4) :: ok
      ok = ' ok '
      if (.not. (abs(x-y) <= tol*abs(y))) then
         ok = 'FAIL'; nfail = nfail + 1
      endif
      write (*,'(a4,1x,a44,2f14.7,es11.2)') ok, txt, x, y, (x-y)/y
      end subroutine
!
      function meancos(s)
      real, intent(in) :: s
      real :: meancos, r
      double precision :: t
      integer(8) :: j
      t = 0.
      do j = 1, nr
         r = (real(j)-0.5)/real(nr)
         t = t + coll_cosine(s,r)
      enddo
      meancos = t/nr
      end function
!
! K1(x)/K2(x) by quadrature of exp(-x cosh t) cosh(n t)
      function kratio(x)
      real, intent(in) :: x
      real :: kratio, t, s1, s2
      integer :: j
      s1 = 0.; s2 = 0.
      do j = 0, 20000
         t = j*1.e-3
         if (x*cosh(t) > 600.) exit
         s1 = s1 + merge(0.5,1.,j==0)*exp(-x*cosh(t))*cosh(t)
         s2 = s2 + merge(0.5,1.,j==0)*exp(-x*cosh(t))*cosh(2.*t)
      enddo
      kratio = s1/s2
      end function
!
! positions: exactly ppc per cell, or at random in the box
      subroutine load(p,kp,ppc,rand)
      real, dimension(:,:,:), allocatable, intent(inout) :: p
      integer, dimension(:), intent(out) :: kp
      real, intent(in) :: ppc
      logical, intent(in) :: rand
      integer :: j, k, ic, il, ntot, nc
      real :: r(2)
      if (allocated(p)) deallocate(p)
      ntot = nint(ppc*nx*ny); nc = nint(ppc)
      allocate(p(5,ntot/nt+10*int(sqrt(real(ntot/nt)))+100,nt))
      p = 0.; kp = 0
      do j = 1, ntot
         call random_number(r)
         if (rand) then
            ic = int(r(1)*nx); il = int(r(2)*ny)
         else
            ic = mod((j-1)/nc,nx); il = (j-1)/(nc*nx)
         endif
         k = 1 + ic/mx + mx1*(il/my)
         kp(k) = kp(k) + 1
         p(1,kp(k),k) = (ic+0.5)*delta(1)
         p(2,kp(k),k) = (il+0.5)*delta(2)
      enddo
      end subroutine
!
      subroutine maxwell(p,kp,v)
      real, dimension(:,:,:), intent(inout) :: p
      integer, dimension(:), intent(in) :: kp
      real, dimension(3), intent(in) :: v
      integer :: j, k, l
      real :: r(2)
      do k = 1, nt
         do j = 1, kp(k)
            do l = 1, 3
               call random_number(r)
               p(2+l,j,k) = v(l)*sqrt(-2.*log(1.-r(1)))*cos(2.*pi*r(2))
            enddo
         enddo
      enddo
      end subroutine
!
! exchanges the velocities of all particles at random
      subroutine mix(p,kp)
      real, dimension(:,:,:), intent(inout) :: p
      integer, dimension(:), intent(in) :: kp
      integer, dimension(:,:), allocatable, save :: l
      integer :: j, k, i, n
      real :: r, v(3)
      if (allocated(l)) then
         if (size(l,2) /= sum(kp)) deallocate(l)
      endif
      if (.not. allocated(l)) allocate(l(2,sum(kp)))
      n = 0
      do k = 1, nt
         do j = 1, kp(k)
            n = n + 1; l(1,n) = j; l(2,n) = k
         enddo
      enddo
      do i = n, 2, -1
         call random_number(r)
         j = 1 + int(r*i)
         v = p(3:5,l(1,i),l(2,i))
         p(3:5,l(1,i),l(2,i)) = p(3:5,l(1,j),l(2,j))
         p(3:5,l(1,j),l(2,j)) = v
      enddo
      end subroutine
!
      subroutine shell(p,kp,v)
      real, dimension(:,:,:), intent(inout) :: p
      integer, dimension(:), intent(in) :: kp
      real, intent(in) :: v
      integer :: j, k
      real :: r(2), sn
      do k = 1, nt
         do j = 1, kp(k)
            call random_number(r)
            r(1) = 2.*r(1) - 1.; sn = sqrt(1.-r(1)**2)
            p(3,j,k) = v*r(1); p(4,j,k) = v*sn*cos(2.*pi*r(2))
            p(5,j,k) = v*sn*sin(2.*pi*r(2))
         enddo
      enddo
      end subroutine
!
! means: v(3), v**2(3), gamma, u.v (last two for ci = 1)
      function mom(p,kp)
      real, dimension(:,:,:), intent(in) :: p
      integer, dimension(:), intent(in) :: kp
      real, dimension(8) :: mom
      integer :: j, k
      real :: g
      mom = 0.
      do k = 1, nt
         do j = 1, kp(k)
            g = sqrt(1. + sum(p(3:5,j,k)**2))
            mom = mom + (/ p(3:5,j,k), p(3:5,j,k)**2, g, (g*g-1.)/g /)
         enddo
      enddo
      mom = mom/sum(kp)
      end function
!
      subroutine eloss(u)
      real, intent(in) :: u
      real :: beta, dt, de
      integer :: is
      call coll_init(omega,1.,.true.); c = lnl/(4.*pi*coll_nl3)
      a = coll_species(z=-1,m=1.,w=1./200.,vt=0.)
      beta = u/sqrt(1.+u*u); dt = 1.e-5/c; de = 0.
      call load(pa,ka,200.,.false.); call load(pb,kb,200.,.false.)
      do is = 1, 100
         pa(3:5,:,:) = 0.; pa(3,:,:) = u; pb(3:5,:,:) = 0.
         call mpcoll2_unlike(pa,ka,a,pb,kb,a,lnl,dt,(/is,1/),0,ny,nx,mx, &
     &my,mx1,delta,tcoll)
         n = mom(pb,kb)
         de = de + (n(7) - 1.)/100.
      enddo
      call check('relativistic beam on electrons, energy loss',          &
     &de/(dt*c/beta),1.,0.02)
      end subroutine
!
      subroutine aniso(ic,c)
      integer, intent(in) :: ic
      real, intent(in) :: c
      real :: ppc, aa, f, nut, d0, d1, dd
      character(len=44) :: txt
      integer :: is, ir, nrep
      real :: pp(3)
      ppc = 1000.; nrep = 6
      if (ic == 2) then; ppc = 4.; nrep = 1500; endif
      if (ic == 3) then; ppc = 5.; nrep = 400; endif
      txt = 'isotropization rate, 1000 per cell'
      if (ic==2) txt = 'isotropization rate, 4 per cell at random'
      if (ic==3) txt = 'isotropization rate, 5 in every cell'
      if (ic==4) txt = 'isotropization rate, relativistic kernel'
      a = coll_species(z=-1,m=1.,w=1./ppc,vt=1.)
      tx = 1.5; ty = 1.0
      dd = 0.; dtc = hstep/c; nstep = nint(0.5/hstep); e0 = 0.
      do ir = 1, nrep
         call load(pa,ka,ppc,(ic==2))
         call maxwell(pa,ka,sqrt((/ tx, ty, ty /)))
         m = mom(pa,ka); d0 = m(4) - 0.5*(m(5)+m(6))
         do is = 1, nstep
            call mpcoll2_like(pa,ka,a,lnl,dtc,(/is+nstep*ir,1/),0,ny,nx, &
     &mx,my,mx1,delta,tcoll)
! few particles per cell: new partners every step, as if they moved
            if ((ic==2) .or. (ic==3)) call mix(pa,ka)
         enddo
         n = mom(pa,ka); d1 = n(4) - 0.5*(n(5)+n(6))
         dd = dd + (d1 - d0)/nrep
         e0 = max(e0,abs(sum(n(4:6))/sum(m(4:6))-1.))
         if (ic /= 4) e0 = max(e0,maxval(abs(n(1:3)-m(1:3))))
      enddo
! d(Tx-Ty)/dt = -3 nu_T (Tx-Ty), integrated over the run with NRL's nu_T
      d0 = tx - ty; e1 = (tx + 2.*ty)/3.
      d1 = d0
      do is = 1, 1000
         x1 = e1 + 2.*d1/3.; x2 = e1 - d1/3.
         aa = x2/x1 - 1.; f = atanh(sqrt(-aa))/sqrt(-aa)
         nut = 2.*sqrt(pi)/(4.*pi)*c/x1**1.5*(-3.+(aa+3.)*f)/aa**2
         d1 = d1 - 3.*nut*d1*nstep*dtc/1000.
      enddo
! a cell of 5 particles misses 1/5 of the density: rate*(N-1)/N
      if (ic==3) d1 = d0 + 0.8*(d1-d0)
! 4 % with few particles (statistics), 3 % otherwise
      call check(txt,dd,d1-d0,merge(0.04,0.03,(ic==2).or.(ic==3)))
      call check('  energy (and momentum) conserved',1.+e0,1.,1.e-6)
      end subroutine
!
      subroutine equil(iz)
      integer, intent(in) :: iz
      character(len=1) :: cz
      real :: ma, mb, en0, en1, nue, da, db, tta, ttb
      integer :: is, ir
      integer :: nrep
      write (cz,'(i1)') iz
! short runs from fresh Maxwellians: Spitzer's rate is for Maxwellians, and
! the slow electrons, which equilibrate first, soon make them something else.
! Pairs with s > 1, g < g0 = (dt*rate)**(1/3), saturate: the rate is low by
! 1 - exp(-g0**2/(2*(Ta/ma + Tb/mb))), 0.5 % here
      nrep = nint(4./teq)
      call coll_init(omega,0.05,.false.); c = lnl/(4.*pi*coll_nl3)
      ma = 1.; mb = 4.
      a = coll_species(z=-1,m=ma,w=1./500.,vt=1.)
      b = coll_species(z=iz,m=mb,w=1./(500.*iz),vt=0.5)
      nstep = nint(teq/heq)
      dtc = heq/(c*iz**2); dt1 = 0.; dt2 = 0.; en0 = 0.; en1 = 0.
      do ir = 1, nrep
         call load(pa,ka,500.,.false.); call load(pb,kb,500.,.false.)
         call maxwell(pa,ka,sqrt((/2.,2.,2./)/ma))
         call maxwell(pb,kb,sqrt((/1.,1.,1./)/mb))
         m = mom(pa,ka); n = mom(pb,kb)
         do is = 1, nstep
            call mpcoll2_unlike(pa,ka,a,pb,kb,b,lnl,dtc,(/is+nstep*ir,2/),0,&
     &ny,nx,mx,my,mx1,delta,tcoll)
         enddo
         m9 = mom(pa,ka); n9 = mom(pb,kb)
         dt1 = dt1 + ma*sum(m9(4:6)-m(4:6))/3./nrep
         dt2 = dt2 + mb*sum(n9(4:6)-n(4:6))/3./nrep
      enddo
! Spitzer: dTa/dt = nu(nb)*(Tb - Ta), dTb/dt = nu(na)*(Ta - Tb)
      tta = 2.; ttb = 1.
      do is = 1, 1000
         nue = 8./3.*sqrt(2.*pi)/(4.*pi)*c*iz**2*sqrt(ma*mb)/            &
     &(ma*ttb + mb*tta)**1.5*nstep*dtc/1000.
         da = nue/iz*(ttb-tta); db = nue*(tta-ttb)
         tta = tta + da; ttb = ttb + db
      enddo
      call check('equilibration, electrons, Z = '//cz,dt1,tta-2.,0.03)
      call check('equilibration, ions, Z = '//cz,dt2,ttb-1.,0.03)
      if (iz==1) call check('  energy conserved',1.+dt1+dt2,1.,1.e-10)
      if (iz==4) call check('  energy, on average',1.+dt1+dt2/iz,1.,1.e-3)
      end subroutine
      end program
