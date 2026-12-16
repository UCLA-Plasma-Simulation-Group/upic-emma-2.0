!> @file test_fft.f90
!> @brief Checks of the parallel 2D real-to-complex FFT (libmpfft2.f).
!>
!> Transforms random data of 1 to 5 components forward and back with
!> WPPFFT2RM, WPPFFT2RM2, WPPFFT2RM3 and WPPFFT2RMN, checks that the
!> round trip returns the input, and writes the Fourier-space result of
!> each rank to fft_<label>_n<ndim>_<rank>.bin (input: fft_<label>_in_...).  Built twice by
!> `make -f makefile-tp12 test-fft`, once with the built-in stages
!> (libmpfft2x.f) and once with FFTW (source/c/fftw2.c); the make target
!> then compares the two sets of files (source/test/compare_fft.py).
!>
!> Usage: mpirun -np N test_fft_<label> <label> [nx ny]
!>        (N = 1, 2, 4, ...; grid nx by ny, default 128 by 64; any even
!>        sizes for FFTW, powers of two for the built-in FFT)
      program test_fft
      use mpplib2, only: PPINIT2, PPEXIT
      implicit none
      integer :: nx = 128, ny = 64
      integer :: nxh, nxvh, nyv, kxp, kyp, kypd, nxhyd, nxyhd
      integer :: idproc, nvp, kstrt, ndim, isign, nerr, i, j, k, kypp, ks
      integer :: ntpose, iu
      integer, dimension(:), allocatable :: mixup
      complex, dimension(:), allocatable :: sct
      real, dimension(:,:,:), allocatable :: f, f0
      complex, dimension(:,:,:), allocatable :: g, bs, br
      complex, dimension(:,:), allocatable :: ss
      real :: ttp, err, emax, r
      character(len=32) :: label, fname
      character(len=8) :: rk
      integer, dimension(:), allocatable :: seed
      integer :: nseed
!
      call get_command_argument(1,label)
      if (len_trim(label)==0) label = 'run'
      call get_command_argument(2,fname)
      if (len_trim(fname) > 0) read (fname,*) nx
      call get_command_argument(3,fname)
      if (len_trim(fname) > 0) read (fname,*) ny
      call PPINIT2(idproc,nvp)
      kstrt = idproc + 1
      nxh = nx/2
      nxvh = nxh + 1; nyv = ny + 1
      kxp = (nxh - 1)/nvp + 1
      kyp = (ny - 1)/nvp + 1
      kypd = kyp
      nxhyd = max(nxh,ny); nxyhd = max(nx,ny)/2
      ks = kstrt - 1
      kypp = min(kyp,max(0,ny-kyp*ks))
      allocate(mixup(nxhyd),sct(nxyhd))
      call WPFFT2RINIT(mixup,sct,nx,ny,nxhyd,nxyhd)
      call random_seed(size=nseed)
      allocate(seed(nseed)); seed = 12345 + 17*kstrt
      call random_seed(put=seed)
      ntpose = 1
      nerr = 0
      write (rk,'(i0)') idproc
      do ndim = 1, 5
         allocate(f(ndim,2*nxvh,kypd),f0(ndim,2*nxvh,kypd))
         allocate(g(ndim,nyv,kxp),bs(ndim,kxp,kyp),br(ndim,kxp,kyp))
         allocate(ss(ndim*nxvh,kypd))
         f = 0.0; g = (0.0,0.0)
         do k = 1, kypp
            do j = 1, nx
               do i = 1, ndim
                  call random_number(r)
                  f(i,j,k) = r - 0.5
               enddo
            enddo
         enddo
         f0 = f
         write (fname,'(a,i0,a)') 'fft_'//trim(label)//'_in_n', ndim,    &
     &      '_'//trim(rk)//'.bin'
         open(newunit=iu,file=trim(fname),access='stream',               &
     &        form='unformatted',status='replace')
         write (iu) f0(:,1:nx,1:kypp)
         close(iu)
! forward: real space to Fourier space
         isign = -1
         ttp = 0.0
         call fft(f,g,isign,ndim)
         write (fname,'(a,i0,a)') 'fft_'//trim(label)//'_n', ndim,       &
     &      '_'//trim(rk)//'.bin'
         open(newunit=iu,file=trim(fname),access='stream',               &
     &        form='unformatted',status='replace')
         write (iu) g(:,1:ny,:)
         close(iu)
! inverse: back to real space
         isign = 1
         call fft(f,g,isign,ndim)
         emax = 0.0
         do k = 1, kypp
            err = maxval(abs(f(:,1:nx,k) - f0(:,1:nx,k)))
            emax = max(emax,err)
         enddo
         if (emax > 1.0e4*epsilon(1.0)) then
            nerr = nerr + 1
            write (*,'(a,i0,a,i0,a,es10.3)') ' rank ', idproc, ' ndim ', &
     &         ndim, ': round trip error ', emax
         else if (idproc==0) then
            write (*,'(a,i0,a,es10.3)') ' ndim ', ndim,                  &
     &         ': round trip ok, max error ', emax
         endif
         deallocate(f,f0,g,bs,br,ss)
      enddo
      if (idproc==0) write (*,'(a,a,a,i0,a)') ' test_fft ', trim(label), &
     &   ' on ', nvp, ' ranks done'
      if (nerr > 0) then
         write (*,*) 'test_fft: FAILED on rank ', idproc
         call exit(1)
      endif
      call PPEXIT()
      contains
!
      subroutine fft(f,g,isign,ndim)
      integer, intent(in) :: isign, ndim
      real, dimension(:,:,:), intent(inout) :: f
      complex, dimension(:,:,:), intent(inout) :: g
      select case (ndim)
      case (1)
         call WPPFFT2RM(f,g,bs,br,isign,ntpose,mixup,sct,ttp,nx,ny,  &
     &      kstrt,nvp,nxvh,nyv,kxp,kyp,kypd,nxhyd,nxyhd)
      case (2)
         call WPPFFT2RM2(f,g,bs,br,isign,ntpose,mixup,sct,ttp,nx,ny, &
     &      kstrt,nvp,nxvh,nyv,kxp,kyp,kypd,nxhyd,nxyhd)
      case (3)
         call WPPFFT2RM3(f,g,bs,br,isign,ntpose,mixup,sct,ttp,nx,ny, &
     &      kstrt,nvp,nxvh,nyv,kxp,kyp,kypd,nxhyd,nxyhd)
      case default
         call WPPFFT2RMN(f,g,bs,br,ss,isign,ntpose,mixup,sct,ttp,nx,   &
     &      ny,kstrt,nvp,nxvh,nyv,kxp,kyp,kypd,ndim,nxhyd,nxyhd)
      end select
      end subroutine
      end program
