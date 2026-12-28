! Heat-flux moments on the GPU (gpuheat2.cu) against hf_sample of the CPU
! codes (modmpheat2.f90), for the same particles; dy /= dx, second partition
! of a larger box, box not a multiple of the tile, without and with
! relativity.  No MPI.  The relative differences must be round-off.
      program test_gpu_heat
      use iso_c_binding
      use gpulib2_c
      use modmpheat2
      use gpuheat2_c
      implicit none
      integer, parameter :: nx = 88, nyp = 40, noff = 24, mx = 16, my = 16
      integer, parameter :: mx1 = (nx-1)/mx+1, myp1 = (nyp-1)/my+1
      integer, parameter :: mxyp1 = mx1*myp1, idimp = 5, nppmx = 2000
      integer, parameter :: nxe = nx+2, nypmx = nyp+2
      real, dimension(:,:,:), allocatable :: pp
      integer, dimension(mxyp1) :: kpic
      real, dimension(2) :: delta
      type(hf_accum) :: c, g
      type(gpu_hf) :: a
      type(c_ptr) :: g_p, g_k
      integer :: irc, k, j, i0, l0, ic, nfail, m, is
      real :: r(5), cx, cy, ci, t, dmax, dif, tol, big
      nfail = 0
      tol = 1.e4*epsilon(1.0)
      call gpu_init(0,k,j,irc)
      if (gpu_is_emulated()==0) then
         call gpu_setgbsize(128)
      else
         call gpu_setgbsize(32)
      endif
      delta = (/ 0.8, 1.3 /)
      allocate(pp(idimp,nppmx,mxyp1))
      do ic = 1, 3
         ci = 0.; if (ic > 1) ci = 1.
         do k = 1, mxyp1
            i0 = mx*mod(k-1,mx1); l0 = my*((k-1)/mx1)
            cx = min(mx,nx-i0); cy = min(my,nyp-l0)
            kpic(k) = nppmx - 37*k
            if (k == 5) kpic(k) = 0
            do j = 1, nppmx
               call random_number(r)
               pp(1,j,k) = (i0 + cx*r(1))*delta(1)
               pp(2,j,k) = (noff + l0 + cy*r(2))*delta(2)
               pp(3:5,j,k) = 3.*(r(3:5) - 0.5)
               if (ic == 3) pp(3,j,k) = pp(3,j,k) + 20.
            enddo
         enddo
         irc = 0
         call gpu_malloc(g_p,int(idimp*nppmx*mxyp1,c_long)*                &
     &storage_size(1.0)/8,irc)
         call gpu_malloc(g_k,int(mxyp1,c_long)*4,irc)
         call gpu_ppart_copyin(pp,g_p,idimp,nppmx,mxyp1)
         call gpu_copyin(g_k,kpic,int(mxyp1,c_long)*4)
         if (.not. a%on) call GPU_HF_INIT(a,nxe,nypmx,1)
         t = 0.
! two samples, then a second round: the sums must have been emptied
         do is = 1, 2
            if (allocated(c%h)) then
               c%h = 0.; c%ns = 0
            endif
            do j = 1, 2
               call hf_sample(c,pp,kpic,noff,nyp,nx,mx,my,mx1,nxe,nypmx,  &
     &delta,ci,t)
               call GPU_HF_SAMPLE(a,g_p,g_k,noff,idimp,nppmx,mx,my,mx1,   &
     &mxyp1,delta,ci,t)
            enddo
            call GPU_HF_GET(a,g)
         enddo
         dmax = 0.
         do m = 1, size(c%h,1)
            big = maxval(abs(c%h(m,:,:)))
            dif = maxval(abs(c%h(m,:,:) - g%h(m,:,:)))/big
            dmax = max(dmax,dif)
         enddo
         write (*,'(a,f4.1,a,i2,a,2i3,a,es9.2)') ' ci =', ci, '  case', ic, &
     &'  samples', c%ns, g%ns, '  largest relative difference', dmax
         if (.not. (dmax < tol) .or. (c%ns /= g%ns)) nfail = nfail + 1
         call gpu_free(g_p); call gpu_free(g_k)
      enddo
      write (*,*) nfail, 'failures'
      if (nfail > 0) stop 1
      end program
