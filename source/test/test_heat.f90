!> @file test_heat.f90
!> @brief Tests hf_eval of modmpheat2 against its definition: every particle
!> of a skewed, drifting distribution is boosted to the frame without particle
!> flux, q and P are summed there and q is transformed back to the laboratory.
!> make -f makefile-tp12 test-heat
      program test_heat
      use modmpheat2
      implicit none
      integer, parameter :: n = 20000
      real, dimension(3,n) :: u
      real, dimension(17) :: m
      real, dimension(3) :: q, qe, v, d, up, vp, r
      real :: t, te, ci, th, g, gg, gp, w, vv, sw, err
      integer :: ic, j, nfail = 0
      do ic = 1, 5
! thermal momentum, drift; c = 1 except in the first two cases
         ci = 1.; if (ic == 1) ci = 0.
         if (ic == 2) ci = 0.001
         th = merge(1.0,merge(0.03,2.0,ic==3),ic<3)
         d = (/ 0.7, -0.4, 0.3 /)*merge(1.,merge(0.01,5.,ic==3),ic<3)
         if (ic == 5) d = 0.
         m = 0.
         do j = 1, n
            call random_number(r)
! a skewed distribution: exponential in x, uniform in y and z
            u(:,j) = th*(/ -log(1.-r(1)), 2.*r(2)-1., 3.*r(3)**2 /) + d
            m = m + hf_moments(u(:,j),ci)
         enddo
         call hf_eval(m,ci,q,t)
         v = 0.
         do j = 1, n
            v = v + u(:,j)/sqrt(1.+ci**2*sum(u(:,j)**2))/n
         enddo
         vv = sum(v*v); gg = 1./sqrt(1.-ci**2*vv)
         qe = 0.; te = 0.; sw = 0.
         do j = 1, n
            g = sqrt(1.+ci**2*sum(u(:,j)**2))
! momentum and energy in the moving frame; density weights go as E'/E
            up = u(:,j) + v*((gg-1.)*dot_product(v,u(:,j))/vv - gg*g)
            gp = sqrt(1.+ci**2*sum(up**2)); w = gp/g
            vp = up/gp
            qe = qe + w*vp*sum(up**2)/(gp+1.)
            te = te + w*sum(up*vp)/3.
            sw = sw + w
         enddo
         te = te/sw
         qe = qe + v*(gg-1.)*dot_product(v,qe)/vv
         err = max(maxval(abs(q-qe))/maxval(abs(qe)),abs(t-te)/te)
         write (*,'(a,f6.3,a,f8.4,a,3es12.4,a,es11.4,a,es8.1)') ' ci =', &
     &ci, ' flow gamma =', gg, '  q =', q/n, '  T =', t, '  error', err
         if (.not. (err < 1.e-8)) nfail = nfail + 1
      enddo
      write (*,'(i3,a)') nfail, ' failures'
      if (nfail > 0) stop 1
      end program
