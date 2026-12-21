!> @file test_util.f90
!> @brief Comparison helpers for test_gpu.f90.
      module test_util
      use mpi
      implicit none
! tolerance relative to the largest value: differences come from the
! order of floating point sums, so it scales with the precision
! (2.2e-13 in double, 1.2e-4 in single)
      real, parameter :: tol = 1000.0*epsilon(1.0)
! MPI datatype of the default real
      integer, save :: mpi_rk = MPI_DOUBLE_PRECISION
      integer, save :: nfail = 0, npass = 0, myrank = 1
!
      contains
!
      subroutine test_init(kstrt)
      integer, intent(in) :: kstrt
      myrank = kstrt
      if (kind(1.0)==4) mpi_rk = MPI_REAL
      end subroutine
!
      subroutine random_seed_rank(kstrt)
      integer, intent(in) :: kstrt
      integer :: n, i
      integer, dimension(:), allocatable :: seed
      call random_seed(size=n)
      allocate(seed(n))
      do i = 1, n
         seed(i) = 12345 + 7919*i + 104729*kstrt
      enddo
      call random_seed(put=seed)
      end subroutine
!
      subroutine report(name,err,ok)
! prints one line per check (rank 1 prints the global result)
      character(len=*), intent(in) :: name
      real, intent(in) :: err
      logical, intent(in) :: ok
      real :: gerr
      integer :: lok, gok, ierr
      lok = 1
      if (.not.ok) lok = 0
      call MPI_ALLREDUCE(err,gerr,1,mpi_rk,MPI_MAX,       &
     &MPI_COMM_WORLD,ierr)
      call MPI_ALLREDUCE(lok,gok,1,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,  &
     &ierr)
      if (gok==1) then
         npass = npass + 1
      else
         nfail = nfail + 1
      endif
      if (myrank==1) then
         if (gok==1) then
            write (*,'(a6,1x,a50,1x,es10.3)') ' PASS ', name, gerr
         else
            write (*,'(a6,1x,a50,1x,es10.3)') '*FAIL*', name, gerr
         endif
      endif
      end subroutine
!
      subroutine check_r3(name,a,b)
      character(len=*), intent(in) :: name
      real, dimension(:,:,:), intent(in) :: a, b
      real :: amax, err
      amax = global_max(maxval(abs(a)))
      err = maxval(abs(a - b))/max(amax,tiny(1.0))
      call report(name,err,(err < tol).and.(amax > 0.))
      end subroutine
!
      subroutine check_r2(name,a,b)
      character(len=*), intent(in) :: name
      real, dimension(:,:), intent(in) :: a, b
      real :: amax, err
      amax = global_max(maxval(abs(a)))
      err = maxval(abs(a - b))/max(amax,tiny(1.0))
      call report(name,err,(err < tol).and.(amax > 0.))
      end subroutine
!
      subroutine check_c3(name,a,b)
      character(len=*), intent(in) :: name
      complex, dimension(:,:,:), intent(in) :: a, b
      real :: amax, err
      amax = 0.
      if (size(a) > 0) amax = maxval(abs(a))
      amax = global_max(amax)
      err = 0.
      if (size(a) > 0) err = maxval(abs(a - b))/max(amax,tiny(1.0))
      call report(name,err,(err < tol).and.(amax > 0.))
      end subroutine
!
      subroutine check_c2(name,a,b)
      character(len=*), intent(in) :: name
      complex, dimension(:,:), intent(in) :: a, b
      real :: amax, err
      amax = 0.
      if (size(a) > 0) amax = maxval(abs(a))
      amax = global_max(amax)
      err = 0.
      if (size(a) > 0) err = maxval(abs(a - b))/max(amax,tiny(1.0))
      call report(name,err,(err < tol).and.(amax > 0.))
      end subroutine
!
      subroutine check_s(name,a,b)
      character(len=*), intent(in) :: name
      real, intent(in) :: a, b
      real :: err
      err = abs(a - b)/max(abs(a),tiny(1.0))
      call report(name,err,(err < tol).and.(abs(a) > 0.))
      end subroutine
!
      subroutine check_i(name,a,b)
      character(len=*), intent(in) :: name
      integer, intent(in) :: a, b
      call report(name,real(abs(a-b)),a==b)
      end subroutine
!
      subroutine check_tiles(name,ppart,kpic,ppart2,kpic2,idimp,mxyp1)
! the particles of each tile must agree as sets: the order inside a
! tile depends on the order of the parallel updates
      character(len=*), intent(in) :: name
      integer, intent(in) :: idimp, mxyp1
      real, dimension(:,:,:), intent(in) :: ppart, ppart2
      integer, dimension(:), intent(in) :: kpic, kpic2
      integer :: k, n, i
      real :: err, amax
      real, dimension(:,:), allocatable :: a, b
      logical :: ok
      ok = .true.
      err = 0.
      amax = maxval(abs(ppart(:,:,:)))
      do k = 1, mxyp1
         if (kpic(k) /= kpic2(k)) then
            ok = .false.
            cycle
         endif
         n = kpic(k)
         allocate(a(idimp,n),b(idimp,n))
         a = ppart(1:idimp,1:n,k)
         b = ppart2(1:idimp,1:n,k)
         call sort_cols(a)
         call sort_cols(b)
         do i = 1, n
            err = max(err,maxval(abs(a(:,i) - b(:,i))))
         enddo
         deallocate(a,b)
      enddo
      err = err/max(amax,tiny(1.0))
      call report(name,err,ok.and.(err < tol))
      end subroutine
!
      subroutine sort_cols(a)
! insertion sort of the columns of a by (a(1,:), a(2,:)), rounded so that
! ties within rounding error stay in a stable order
      real, dimension(:,:), intent(inout) :: a
      integer :: i, j, n
      real, dimension(size(a,1)) :: t
      n = size(a,2)
      do i = 2, n
         t = a(:,i)
         j = i - 1
         do while (j >= 1)
            if (.not.less(t,a(:,j))) exit
            a(:,j+1) = a(:,j)
            j = j - 1
         enddo
         a(:,j+1) = t
      enddo
      end subroutine
!
      logical function less(u,v)
      real, dimension(:), intent(in) :: u, v
      real, parameter :: eps = 1.0e-9
      if (abs(u(1) - v(1)) > eps) then
         less = u(1) < v(1)
      else
         less = u(2) < v(2)
      endif
      end function
!
      real function global_max(a)
      real, intent(in) :: a
      integer :: ierr
      call MPI_ALLREDUCE(a,global_max,1,mpi_rk,MPI_MAX,   &
     &MPI_COMM_WORLD,ierr)
      end function
!
      subroutine test_summary()
      if (myrank==1) then
         write (*,*)
         write (*,'(a,i4,a,i4,a)') ' test_gpu: ', npass, ' passed, ',   &
     &nfail, ' failed'
      endif
      end subroutine
!
      end module test_util
