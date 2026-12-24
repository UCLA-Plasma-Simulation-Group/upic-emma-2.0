!> @file modmpheat2.f90
!> @brief Heat-flux and temperature diagnostic (module modmpheat2), shared by
!> upic-emma and upic-es.

!-----------------------------------------------------------------------
!> @brief Heat flux and temperature of one species on the grid.
!>
!> @details The particles are deposited with the linear weights of the charge
!> deposit as velocity moments (hf_sample, any number of times); hf_write
!> averages them, removes the local mean flow and writes the records q1, q2, q3
!> and T.
!>
!> <b>Definition.</b>  In the frame where the particle flux of the species
!> vanishes (Eckart),
!>     q = sum (E - m c**2) v,      T = P/n,   P = sum p.v/3 .
!> Non-relativistically q = n m <w w**2>/2 and T = m <w**2>/3, w = v - <v>.
!> For a moving plasma q1..q3 are the space components, in the laboratory, of
!> the heat-flux four-vector: gamma*q along the flow, q across it.  With
!> V = <v>, G**2 = 1/(1 - V**2), c = 1 and sums over the particles,
!>     W0 = G sum (K - p.V),   W = G sum (K - p.V) v,   K = E - m,
!>     q = W - G**2 V (W0 - V.W);
!> K in place of E is exact here and avoids the cancellation of the rest energy.
!>
!> <b>Units.</b>  q in n0 me u**3 and T in me u**2, u the unit of velocity
!> of the code: c in upic-emma with \#units EM, dx*omega_pe in upic-es; n0 is the
!> box-averaged electron density.
      module modmpheat2
      use ompplib2, only: wmpnacguard2
      use parallel_class
      use hdf5io_class
      implicit none
      private
      public :: hf_accum, hf_sample, hf_write, hf_eval, hf_moments
!> number of moments: 1, v (3), K, K v (3), p (3), p v (xx yy zz xy xz yz)
      integer, parameter :: nmo = 17
!> moments of one species summed since the last output, and number of samples
      type hf_accum
         real, dimension(:,:,:), allocatable :: h
         integer :: ns = 0
      end type
!
      contains
!
!-----------------------------------------------------------------------
      !> @brief The moments of one particle, per unit mass.
      !> @param[in] u velocity (ci = 0) or gamma*velocity
      !> @param[in] ci 1/c in code units, or 0 for non-relativistic particles
      pure function hf_moments(u,ci) result(m)
      real, dimension(3), intent(in) :: u
      real, intent(in) :: ci
      real, dimension(nmo) :: m
      real :: u2, gam, ek
      real, dimension(3) :: v
      u2 = u(1)*u(1) + u(2)*u(2) + u(3)*u(3)
      gam = sqrt(1. + u2*ci*ci)
      ek = u2/(gam + 1.)
      v = u/gam
      m = (/ 1., v(1), v(2), v(3), ek, ek*v(1), ek*v(2), ek*v(3),        &
     &u(1), u(2), u(3), u(1)*v(1), u(2)*v(2), u(3)*v(3), u(1)*v(2),      &
     &u(1)*v(3), u(2)*v(3) /)
      end function
!
!-----------------------------------------------------------------------
      !> @brief Heat flux and temperature from summed moments, per unit mass.
      !> @param[in] m sums of hf_moments
      !> @param[out] q heat flux, for the density m(1)
      !> @param[out] t temperature
      pure subroutine hf_eval(m,ci,q,t)
      real, dimension(nmo), intent(in) :: m
      real, intent(in) :: ci
      real, dimension(3), intent(out) :: q
      real, intent(out) :: t
      real, dimension(3) :: v, w, pv
      real :: c2, g2, g, v2, vp, w0, vvp
      q = 0.; t = 0.
      if (m(1) <= 0.) return
      c2 = ci*ci
      v = m(2:4)/m(1)
      v2 = dot_product(v,v)
      g2 = 1./(1. - v2*c2); g = sqrt(g2)
      vp = dot_product(v,m(9:11))
! pv(i) = sum over the particles of (p.V) v_i
      pv(1) = v(1)*m(12) + v(2)*m(15) + v(3)*m(16)
      pv(2) = v(1)*m(15) + v(2)*m(13) + v(3)*m(17)
      pv(3) = v(1)*m(16) + v(2)*m(17) + v(3)*m(14)
      vvp = dot_product(v,pv)
      w0 = g*(m(5) - vp)
      w = g*(m(6:8) - pv)
      q = w - g2*v*(w0 - c2*dot_product(v,w))
      t = (g2*v2*(m(1) + c2*m(5)) + m(12) + m(13) + m(14) - 2.*g2*vp     &
     &+ g2*c2*vvp)*g/(3.*m(1))
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Adds the moments of the particles to acc (guard cells
      !> included, not yet added up).
      !> @param[in] kpic number of particles in each tile
      !> @param[in] noff,nyp first row and number of rows of this partition
      !> @param[in] nx,mx,my,mx1 cells in x, tile size, tiles in x
      !> @param[in] nxe,nypmx dimensions of field arrays
      !> @param[in] delta cell sizes
      !> @param[in] ci as in hf_moments
      !> @param[in,out] tdiag accumulated time
      subroutine hf_sample(acc,ppart,kpic,noff,nyp,nx,mx,my,mx1,nxe,     &
     &nypmx,delta,ci,tdiag)
      type(hf_accum), intent(inout) :: acc
      real, dimension(:,:,:), intent(in) :: ppart
      integer, dimension(:), intent(in) :: kpic
      integer, intent(in) :: noff, nyp, nx, mx, my, mx1, nxe, nypmx
      real, dimension(:), intent(in) :: delta
      real, intent(in) :: ci
      real, intent(inout) :: tdiag
      integer :: k, j, i, l, i0, l0, ncx, ncy
      real :: xx, yy
      real, dimension(nmo) :: m
      real, dimension(:,:,:), allocatable :: s
      integer, dimension(4) :: itime
      double precision :: dtime
      call dtimer(dtime,itime,-1)
      if (.not. allocated(acc%h)) then
         allocate(acc%h(nmo,nxe,nypmx))
         acc%h = 0.; acc%ns = 0
      endif
!$OMP PARALLEL PRIVATE(k,j,i,l,i0,l0,ncx,ncy,xx,yy,m,s)
      allocate(s(nmo,mx+1,min(my,nyp)+1))
!$OMP DO SCHEDULE(DYNAMIC)
      do k = 1, size(kpic)
         i0 = mx*mod(k-1,mx1); l0 = my*((k-1)/mx1)
         ncx = min(mx,nx-i0); ncy = min(my,nyp-l0)
         s(:,1:ncx+1,1:ncy+1) = 0.
         do j = 1, kpic(k)
            xx = ppart(1,j,k)/delta(1) - real(i0)
            yy = ppart(2,j,k)/delta(2) - real(noff + l0)
            i = max(0,min(ncx-1,int(xx))); l = max(0,min(ncy-1,int(yy)))
            xx = xx - real(i); yy = yy - real(l)
            m = hf_moments(ppart(3:5,j,k),ci)
            s(:,i+1,l+1) = s(:,i+1,l+1) + (1.-xx)*(1.-yy)*m
            s(:,i+2,l+1) = s(:,i+2,l+1) + xx*(1.-yy)*m
            s(:,i+1,l+2) = s(:,i+1,l+2) + (1.-xx)*yy*m
            s(:,i+2,l+2) = s(:,i+2,l+2) + xx*yy*m
         enddo
!$OMP CRITICAL
         acc%h(:,i0+1:i0+ncx+1,l0+1:l0+ncy+1) =                          &
     &acc%h(:,i0+1:i0+ncx+1,l0+1:l0+ncy+1) + s(:,1:ncx+1,1:ncy+1)
!$OMP END CRITICAL
      enddo
!$OMP END DO
      deallocate(s)
!$OMP END PARALLEL
      acc%ns = acc%ns + 1
      call dtimer(dtime,itime,1)
      tdiag = tdiag + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Writes q1, q2, q3 and T, averaged over the samples in acc, to
      !> the file of the density and current of the species, and empties acc.
      !> @param[in] w density, in n0, of one macro particle in one cell
      !> @param[in] xm mass of a real particle, in me
      !> @param[in] ntime iteration
      !> @param[in] fpath folder, 'e-CURRENT/' or 'i-CURRENT/'
      subroutine hf_write(acc,w,xm,ci,pp,ntime,fpath,noff,nyp,nx,ny,     &
     &delta,kstrt,nvp,tdiag)
      type(hf_accum), intent(inout) :: acc
      real, intent(in) :: w, xm, ci
      class(parallel), pointer, intent(in) :: pp
      integer, intent(in) :: ntime, noff, nyp, nx, ny, kstrt, nvp
      character(len=*), intent(in) :: fpath
      real, dimension(2), intent(in) :: delta
      real, intent(inout) :: tdiag
      type(hdf5file) :: file
      real*4, dimension(:,:,:), allocatable :: f
      real, dimension(3) :: q
      real :: t
      integer :: i, l, n, ierr
      character(len=2), dimension(4) :: rec = (/ 'q1', 'q2', 'q3', 'T ' /)
      integer, dimension(4) :: itime
      double precision :: dtime
      if (acc%ns < 1) return
      call dtimer(dtime,itime,-1)
      t = 0.
      call wmpnacguard2(acc%h,nyp,t,nx,kstrt,nvp)
      allocate(f(nx,nyp,4))
      do l = 1, nyp
         do i = 1, nx
            call hf_eval(acc%h(:,i,l),ci,q,t)
            f(i,l,1:3) = real(q*xm*w/real(acc%ns),4)
            f(i,l,4) = real(t*xm,4)
         enddo
      enddo
      do n = 1, 4
         call file%new(iter=ntime, basePath='MS', axisLabels=(/'x','y'/),&
     &      gridSpacing=real(delta,4), position=(/ 0.0_4, 0.0_4 /),      &
     &      gridGlobalOffset=(/ 0.0d0, 0.0d0 /), records=trim(rec(n)),   &
     &      filenamebase='currents', filepath=fpath)
         call pwfield(pp,file,f(:,:,n),(/nx,ny/),(/nx,nyp/),(/0,noff/),  &
     &ierr)
      enddo
      deallocate(f)
      acc%h = 0.; acc%ns = 0
      call dtimer(dtime,itime,1)
      tdiag = tdiag + real(dtime)
      end subroutine
!
      end module modmpheat2
