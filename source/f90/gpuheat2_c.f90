!> @file gpuheat2_c.f90
!> @brief Heat flux and temperature on the grid (\#heat_flux) in the GPU codes.
!>
!> @details The particles are deposited as velocity moments on the GPU
!> (source/cuda/gpuheat2.cu).  At an output the sums are copied to the host and
!> handed to hf_write of modmpheat2, the module of the CPU codes, so
!> definition, units and files are the same.
      module gpuheat2_c
      use iso_c_binding
      use gpulib2_c
      use mpplib2, only: PPABORT
      use parallel_class
      use modmpheat2, only: hf_accum, hf_write
      implicit none
      private
      public :: gpu_hf, GPU_HF_INIT, GPU_HF_SAMPLE, GPU_HF_WRITE, GPU_HF_GET
      integer, parameter :: nmo = 17
!> sums of one species on the GPU since the last output, number of samples
      type gpu_hf
         type(c_ptr) :: g_h = c_null_ptr
         logical :: on = .false.
         integer :: ns = 0, nxe = 0, nypmx = 0
      end type
!
      interface
         function cgpuheat_available() bind(C,name='cgpuheat_available')
         import :: c_int
         integer(c_int) :: cgpuheat_available
         end function
         subroutine cgpuhfdep2l(ppart,h,kpic,noff,ci,nppmx,idimp,mx,my,  &
     &nxe,nypmx,mx1,mxyp1,dlx,dly) bind(C,name='cgpuhfdep2l')
         import :: c_ptr, c_int, c_double, gp
         type(c_ptr), value :: ppart, h, kpic
         real(c_double), value :: ci
         integer(c_int), value :: noff, nppmx, idimp, mx, my, nxe, nypmx
         integer(c_int), value :: mx1, mxyp1
         real(gp), value :: dlx, dly
         end subroutine
         subroutine cgpuhfget(g_h,h,n) bind(C,name='cgpuhfget')
         import :: c_ptr, c_double, c_long
         type(c_ptr), value :: g_h
         real(c_double) :: h(*)
         integer(c_long), value :: n
         end subroutine
      end interface
!
      contains
!
!-----------------------------------------------------------------------
      !> @brief Allocates the sums of one species on the GPU.
      subroutine GPU_HF_INIT(a,nxe,nypmx,kstrt)
      type(gpu_hf), intent(inout) :: a
      integer, intent(in) :: nxe, nypmx, kstrt
      integer :: irc
      if (cgpuheat_available() == 0) then
         if (kstrt==1) write (*,*) '#heat_flux is not in the Kokkos version'
         call PPABORT(); stop
      endif
      irc = 0
      a%nxe = nxe; a%nypmx = nypmx; a%ns = 0
      call gpu_malloc(a%g_h,8_c_long*nmo*nxe*nypmx,irc)
      if (irc /= 0) then
         write (*,*) kstrt, 'heat_flux: GPU memory allocation failed'
         call PPABORT(); stop
      endif
      call gpu_zero(a%g_h,8_c_long*nmo*nxe*nypmx)
      a%on = .true.
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Adds the moments of the particles to the sums on the GPU.
      !> @param[in] ci 1/c in code units, or 0 for non-relativistic particles
      subroutine GPU_HF_SAMPLE(a,g_ppart,g_kpic,noff,idimp,nppmx,mx,my,  &
     &mx1,mxyp1,delta,ci,tdiag)
      type(gpu_hf), intent(inout) :: a
      type(c_ptr), intent(in) :: g_ppart, g_kpic
      integer, intent(in) :: noff, idimp, nppmx, mx, my, mx1, mxyp1
      real, dimension(2), intent(in) :: delta
      real, intent(in) :: ci
      real, intent(inout) :: tdiag
      integer, dimension(4) :: itime
      double precision :: dtime
      if (.not. a%on) return
      call dtimer(dtime,itime,-1)
      call cgpuhfdep2l(g_ppart,a%g_h,g_kpic,noff,real(ci,c_double),nppmx,&
     &idimp,mx,my,a%nxe,a%nypmx,mx1,mxyp1,delta(1),delta(2))
      call gpu_sync()
      a%ns = a%ns + 1
      call dtimer(dtime,itime,1)
      tdiag = tdiag + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Copies the sums to acc on the host and empties them on the GPU.
      subroutine GPU_HF_GET(a,acc)
      type(gpu_hf), intent(inout) :: a
      type(hf_accum), intent(inout) :: acc
      real(c_double), dimension(:,:,:), allocatable :: h
      integer(c_long) :: n
      n = int(nmo,c_long)*a%nxe*a%nypmx
      allocate(h(nmo,a%nxe,a%nypmx))
      call cgpuhfget(a%g_h,h,n)
      call gpu_zero(a%g_h,8_c_long*n)
      if (.not. allocated(acc%h)) allocate(acc%h(nmo,a%nxe,a%nypmx))
      acc%h = h; acc%ns = a%ns
      a%ns = 0
      deallocate(h)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Writes q1, q2, q3 and T, averaged over the samples; arguments
      !> as in hf_write (modmpheat2).
      subroutine GPU_HF_WRITE(a,w,xm,ci,pp,ntime,fpath,noff,nyp,nx,ny,   &
     &delta,kstrt,nvp,tdiag)
      type(gpu_hf), intent(inout) :: a
      real, intent(in) :: w, xm, ci
      class(parallel), pointer, intent(in) :: pp
      integer, intent(in) :: ntime, noff, nyp, nx, ny, kstrt, nvp
      character(len=*), intent(in) :: fpath
      real, dimension(2), intent(in) :: delta
      real, intent(inout) :: tdiag
      type(hf_accum) :: acc
      if ((.not. a%on) .or. (a%ns < 1)) return
      call GPU_HF_GET(a,acc)
      call hf_write(acc,w,xm,ci,pp,ntime,fpath,noff,nyp,nx,ny,delta,     &
     &kstrt,nvp,tdiag)
      end subroutine
!
      end module gpuheat2_c
