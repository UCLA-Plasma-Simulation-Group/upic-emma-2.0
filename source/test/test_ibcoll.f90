! e-i: decay of a mono-energetic beam, <vx> = v0 exp(-nu t), |v| conserved
! e-e: relaxation of a weakly anisotropic Maxwellian, rate 3 nu_T (NRL)
      program t
      use modibcoll2
      implicit none
      integer, parameter :: mx=16,my=16,nt=16,ppc=64,np=ppc*mx*my
      real, allocatable :: p(:,:,:)
      integer :: k(nt), l, j, n, i
      real :: r(6), vt, dt, tx, tp, d0
      double precision :: lam, an, e0, e1, pm(3)
      allocate(p(5,np,nt)); k = np; vt = 1.; dt = 0.1
      an = 409.6d0
! same constants as ibc_init with omega_pe, T = 1 keV, vth = 1
      call ibc_init(1.783986e15,1.0,1.0,13.,6.6,nt,1)
      an = 0.d0
      an = (1.783986d15**2*8.8541878d-12*9.1093837d-31/1.60217663d-19**2) &
     &*(sqrt(1.d0/510.99895d0)*2.99792458d8/1.783986d15)**3
      call load(0.)
      p(3,:,:) = 1.; p(4:5,:,:) = 0.
      do n = 1, 600
         call ibc_collide(p,k,dt,dble(ppc),1.0,mx,my,4,0,.false.,.true.)
         if (mod(n,200)==0) print '(a,f6.1,3f10.5)',' ei t, <vx>, exact, |v|:', &
     &      n*dt, sum(p(3,:,:))/(np*nt), exp(-13*6.6/(4*3.14159265*an)*n*dt), &
     &      sqrt(sum(p(3:5,:,:)**2)/(np*nt))
      end do
      call load(0.05)
      e0 = sum(p(3:5,:,:)**2)
      d0 = sum(p(3,:,:)**2 - .5*(p(4,:,:)**2+p(5,:,:)**2))/(np*nt)
      lam = 8.d0*sqrt(3.14159265d0)/5.d0*6.6d0/(16.d0*3.14159265d0**2*an)
      do n = 1, 6000
         call ibc_collide(p,k,0.2,dble(ppc),1.0,mx,my,4,0,.true.,.false.)
         if (mod(n,1500)==0) print '(a,f7.1,3f10.5)',' ee t, dT/dT0, exp(-3nuT t), E/E0:', &
     &      n*.2, sum(p(3,:,:)**2-.5*(p(4,:,:)**2+p(5,:,:)**2))/(np*nt)/d0, &
     &      exp(-lam*n*.2), sum(p(3:5,:,:)**2)/e0
      end do
      contains
      subroutine load(a)
      real, intent(in) :: a
      do l=1,nt; do j=1,np
         call random_number(r)
         i = mod(j-1,mx*my)
         p(1,j,l) = mod(l-1,4)*mx + mod(i,mx) + .5
         p(2,j,l) = ((l-1)/4)*my + i/mx + .5
         p(3,j,l) = sqrt(1.+2*a*2)*sqrt(-2*log(r(1)+1e-30))*cos(6.2831853*r(2))
         p(4,j,l) = sqrt(1.-a*2)*sqrt(-2*log(r(3)+1e-30))*cos(6.2831853*r(4))
         p(5,j,l) = sqrt(1.-a*2)*sqrt(-2*log(r(5)+1e-30))*cos(6.2831853*r(6))
      end do; end do
      end subroutine
      end program
