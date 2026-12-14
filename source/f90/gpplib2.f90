!> @file gpplib2.f90
!> @brief MPI/GPU glue of the UPIC-EMMA GPU branch: distributed FFT, guard
!> cells and particle reordering for fields and particles stored on the GPU.
!> @details Port of the GPU skeleton routines GPPCACGUARD2L, GPPCBGUARD2L,
!> GPPORDER2L and WAPPFFT2RCSN (PIC-skeleton-codes/gpu/gpupbpic2/gpplib2.f90,
!> V. K. Decyk).  Data that crosses processors is copied through small host
!> buffers and exchanged with the unchanged UPIC-EMMA MPI routines of
!> mpplib2.f90 (PPNACGUARD2L, PPNCGUARD2L, PPNTPOSE, PPPMOVE2), so the
!> communication pattern is that of the CPU code.  With one MPI process
!> everything stays on the GPU.
!>
!> Requirements: uniform field partition (nyp = kyp, noff = kyp*(kstrt-1)),
!> i.e. ny divisible by the number of MPI processes.
      module gpplib2
      use iso_c_binding
      use gpulib2_c
      use mpplib2, only: PPNACGUARD2L, PPNCGUARD2L, PPNTPOSE, PPPMOVE2, &
     &PPABORT
      implicit none
!
      private
      public :: GPU_WFFT2RN, GPU_WNACGUARD2, GPU_WNCGUARD2
      public :: GPU_PORDER2L, GPU_PORDER2L_INIT
!
! host buffers for the FFT transpose (nvp > 1)
      complex, dimension(:), allocatable, save :: hbuf, gbuf, bs, br
      integer, save :: szfft = 0
! host buffers for the guard cells (nvp > 1)
      real, dimension(:), allocatable, save :: hrow, hscr
      integer, save :: szgrd = 0
! particle reordering: device buffers and host buffers
      type(c_ptr), save :: g_ppbuff = c_null_ptr, g_sbufl = c_null_ptr
      type(c_ptr), save :: g_sbufr = c_null_ptr, g_ncl = c_null_ptr
      type(c_ptr), save :: g_ihole = c_null_ptr, g_ncll = c_null_ptr
      type(c_ptr), save :: g_nclr = c_null_ptr, g_nscr = c_null_ptr
      type(c_ptr), save :: g_irc = c_null_ptr
      real, dimension(:,:), allocatable, save :: sbufl, sbufr, rbufl
      real, dimension(:,:), allocatable, save :: rbufr
      integer, dimension(:,:), allocatable, save :: ncll, nclr, mcll, mclr
      integer, save :: sz_npbmx = 0, sz_nbmax = 0, sz_ntmax = 0
      integer, save :: sz_mxyp1 = 0, sz_mx1 = 0
!
      contains
!
!-----------------------------------------------------------------------
      !> @brief Distributed 2D real-to-complex FFT of ndim component data on
      !> the GPU, same layout and normalization as wmpfft2r / wmpfft2rn.
      !> @param[in] g_f real array f(ndim,nxe,nypmx) on the GPU
      !> @param[in,out] g_g complex array g(ndim,nyv,kxp) on the GPU
      !> @param[in] isign -1 = real to fourier, 1 = fourier to real
      !> @param[in,out] tfft accumulated fft and transpose times
      subroutine GPU_WFFT2RN(g_f,g_g,isign,ndim,nxe,nxh,ny,nyv,kxp,kyp, &
     &kstrt,nvp,tfft)
      implicit none
      type(c_ptr), intent(in) :: g_f, g_g
      integer, intent(in) :: isign, ndim, nxe, nxh, ny, nyv, kxp, kyp
      integer, intent(in) :: kstrt, nvp
      real, dimension(2), intent(inout) :: tfft
! local data
      integer :: nxvh, nh, ng, ns
      double precision :: dtime
      integer, dimension(4) :: itime
      nxvh = nxe/2
      call dtimer(dtime,itime,-1)
      if (nvp > 1) then
         nh = ndim*nxvh*kyp
         ng = ndim*nyv*kxp
         ns = ndim*kxp*kyp
         if (szfft < max(nh,ng,ns)) then
            if (szfft > 0) deallocate(hbuf,gbuf,bs,br)
            szfft = max(nh,ng,ns)
            allocate(hbuf(szfft),gbuf(szfft),bs(szfft),br(szfft))
         endif
      endif
      if (isign < 0) then
! x transform: f -> h
         call gpufft2_xfwd(g_f,ndim,nxe)
! transpose: h -> g
         if (nvp==1) then
            call gpufft2_tpose_hg(g_g,ndim)
         else
            call gpu_copyout(hbuf,gpufft2_hbuf(),nbc(nh))
            call PPNTPOSE(hbuf,gbuf,bs,br,nxh,ny,kxp,kyp,kstrt,nvp,ndim, &
     &nxvh,nyv,kxp,kyp)
            call gpu_copyin(g_g,gbuf,nbc(ng))
         endif
! y transform: g -> g
         call gpufft2_yfwd(g_g,ndim)
      else if (isign > 0) then
! y transform: g -> g2
         call gpufft2_yinv(g_g,ndim)
! transpose: g2 -> h
         if (nvp==1) then
            call gpufft2_tpose_gh(ndim)
         else
            call gpu_copyout(gbuf,gpufft2_g2buf(),nbc(ng))
            call PPNTPOSE(gbuf,hbuf,br,bs,ny,nxh,kyp,kxp,kstrt,nvp,ndim, &
     &nyv,nxvh,kyp,kxp)
            call gpu_copyin(gpufft2_hbuf(),hbuf,nbc(nh))
         endif
! x transform: h -> f
         call gpufft2_xinv(g_f,ndim,nxe)
      endif
      call gpu_sync()
      call dtimer(dtime,itime,1)
      tfft(1) = tfft(1) + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Adds guard cells of a GPU array f(ndim,nxe,nypmx) holding a
      !> deposited quantity, as wmpnacguard2 (ndim > 1) and wmpaguard2
      !> (ndim = 1): first in x, then in y across processors.
      subroutine GPU_WNACGUARD2(g_f,nyp,nx,ndim,nxe,kstrt,nvp,tguard)
      implicit none
      type(c_ptr), intent(in) :: g_f
      integer, intent(in) :: nyp, nx, ndim, nxe, kstrt, nvp
      real, intent(inout) :: tguard
! local data
      integer :: nrow
      integer(c_long) :: off
      double precision :: dtime
      integer, dimension(4) :: itime
      call dtimer(dtime,itime,-1)
      call cgpuacguard2x(g_f,nyp,nx,ndim,nxe)
      if (nvp==1) then
         call cgpuacguard2y(g_f,nyp,nx,ndim,nxe)
      else
         nrow = ndim*nxe
         call check_grd(2*nrow)
! rows 1 and nyp+1 to the host, as a two row array
         call gpu_copyout(hrow,g_f,nbr(nrow))
         off = nbr(nrow)*int(nyp,c_long)
         call gpu_copyout_off(hrow(nrow+1:),g_f,off,nbr(nrow))
         call PPNACGUARD2L(hrow,hscr,1,nx,ndim,kstrt,nvp,nxe,2)
         call gpu_copyin(g_f,hrow,nbr(nrow))
         call gpu_copyin_off(g_f,off,hrow(nrow+1:),nbr(nrow))
      endif
      call gpu_sync()
      call dtimer(dtime,itime,1)
      tguard = tguard + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Copies guard cells of a GPU field f(ndim,nxe,nypmx), as
      !> wmpncguard2: first in y across processors, then in x.
      subroutine GPU_WNCGUARD2(g_f,nyp,nx,ndim,nxe,kstrt,nvp,tguard)
      implicit none
      type(c_ptr), intent(in) :: g_f
      integer, intent(in) :: nyp, nx, ndim, nxe, kstrt, nvp
      real, intent(inout) :: tguard
! local data
      integer :: nrow
      integer(c_long) :: off
      double precision :: dtime
      integer, dimension(4) :: itime
      call dtimer(dtime,itime,-1)
      if (nvp==1) then
         call cgpucguard2y(g_f,nyp,ndim,nxe)
      else
         nrow = ndim*nxe
         call check_grd(2*nrow)
         call gpu_copyout(hrow,g_f,nbr(nrow))
         call PPNCGUARD2L(hrow,1,kstrt,nvp,nrow,2)
         off = nbr(nrow)*int(nyp,c_long)
         call gpu_copyin_off(g_f,off,hrow(nrow+1:),nbr(nrow))
      endif
      call cgpucguard2x(g_f,nyp,nx,ndim,nxe)
      call gpu_sync()
      call dtimer(dtime,itime,1)
      tguard = tguard + real(dtime)
      end subroutine
!
      subroutine check_grd(n)
      integer, intent(in) :: n
      if (szgrd < n) then
         if (szgrd > 0) deallocate(hrow,hscr)
         szgrd = n
         allocate(hrow(n),hscr(n))
      endif
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Allocates the buffers of GPU_PORDER2L.
      subroutine GPU_PORDER2L_INIT(idimp,nppmx,mx1,mxyp1,npbmx,ntmax,   &
     &nbmax)
      implicit none
      integer, intent(in) :: idimp, nppmx, mx1, mxyp1, npbmx, ntmax
      integer, intent(in) :: nbmax
      integer :: irc, nbl
      irc = 0
      if ((npbmx <= sz_npbmx).and.(nbmax <= sz_nbmax).and.              &
     &(ntmax <= sz_ntmax).and.(mxyp1 <= sz_mxyp1).and.(mx1 <= sz_mx1))  &
     &return
      if (sz_mxyp1 > 0) then
         call gpu_free(g_ppbuff); call gpu_free(g_sbufl)
         call gpu_free(g_sbufr); call gpu_free(g_ncl)
         call gpu_free(g_ihole); call gpu_free(g_ncll)
         call gpu_free(g_nclr); call gpu_free(g_nscr)
         deallocate(sbufl,sbufr,rbufl,rbufr,ncll,nclr,mcll,mclr)
      endif
      sz_npbmx = npbmx; sz_nbmax = nbmax; sz_ntmax = ntmax
      sz_mxyp1 = mxyp1; sz_mx1 = mx1
      nbl = 2*((mx1 - 1)/gpu_getgbsize() + 1)
      call gpu_malloc(g_ppbuff,nbr(idimp*npbmx*mxyp1),irc)
      call gpu_malloc(g_sbufl,nbr(idimp*nbmax),irc)
      call gpu_malloc(g_sbufr,nbr(idimp*nbmax),irc)
      call gpu_malloc(g_ncl,nbi(8*mxyp1),irc)
      call gpu_malloc(g_ihole,nbi(2*(ntmax+1)*mxyp1),irc)
      call gpu_malloc(g_ncll,nbi(3*mx1),irc)
      call gpu_malloc(g_nclr,nbi(3*mx1),irc)
      call gpu_malloc(g_nscr,nbi(nbl),irc)
      if (.not.c_associated(g_irc)) call gpu_malloc(g_irc,nbi(1),irc)
      if (irc /= 0) then
         write (*,*) 'GPU_PORDER2L_INIT: GPU allocation error'
         call PPABORT()
         stop
      endif
      allocate(sbufl(idimp,nbmax),sbufr(idimp,nbmax))
      allocate(rbufl(idimp,nbmax),rbufr(idimp,nbmax))
      allocate(ncll(3,mx1),nclr(3,mx1),mcll(3,mx1),mclr(3,mx1))
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Reorders the particles of a GPU tiled array by tile and across
      !> processors, as ompmove2 (port of GPPORDER2L).
      !> @details Particles leaving the processor are copied to the host,
      !> exchanged with PPPMOVE2 and copied back.  Stops on buffer overflow.
      subroutine GPU_PORDER2L(g_ppart,g_kpic,noff,nyp,kstrt,nvp,idimp,  &
     &nppmx,nx,ny,mx,my,mx1,myp1,npbmx,ntmax,nbmax,delta,tsort,tmov)
      implicit none
      type(c_ptr), intent(in) :: g_ppart, g_kpic
      integer, intent(in) :: noff, nyp, kstrt, nvp, idimp, nppmx, nx, ny
      integer, intent(in) :: mx, my, mx1, myp1, npbmx, ntmax, nbmax
      real, dimension(2), intent(in) :: delta
      real, intent(inout) :: tsort, tmov
! local data
      integer, dimension(1) :: irc
      double precision :: dtime
      integer, dimension(4) :: itime
      call GPU_PORDER2L_INIT(idimp,nppmx,mx1,mx1*myp1,npbmx,ntmax,nbmax)
      call dtimer(dtime,itime,-1)
      call gpu_zero(g_irc,nbi(1))
      call cgpupppord2la(g_ppart,g_ppbuff,g_sbufl,g_sbufr,g_kpic,g_ncl, &
     &g_ihole,g_ncll,g_nclr,g_nscr,noff,nyp,idimp,nppmx,nx,ny,mx,my,mx1,&
     &myp1,npbmx,ntmax,nbmax,delta(1),delta(2),g_irc)
      call gpu_copyout(irc,g_irc,nbi(1))
      if (irc(1) /= 0) then
         write (*,*) kstrt, 'GPU_PORDER2L: buffer overflow, irc=', irc(1)
         write (*,*) 'increase xtras (ntmax, npbmx, nbmax)'
         call PPABORT()
         stop
      endif
      call dtimer(dtime,itime,1)
      tsort = tsort + real(dtime)
! exchange particles leaving the processor
      call dtimer(dtime,itime,-1)
      call gpu_copyout(ncll,g_ncll,nbi(3*mx1))
      call gpu_copyout(nclr,g_nclr,nbi(3*mx1))
      call gpu_copyout(sbufl,g_sbufl,nbr(idimp*ncll(3,mx1)))
      call gpu_copyout(sbufr,g_sbufr,nbr(idimp*nclr(3,mx1)))
      call PPPMOVE2(sbufr,sbufl,rbufr,rbufl,ncll,nclr,mcll,mclr,kstrt,  &
     &nvp,idimp,nbmax,mx1)
      call gpu_copyin(g_ncll,mcll,nbi(3*mx1))
      call gpu_copyin(g_nclr,mclr,nbi(3*mx1))
      call gpu_copyin(g_sbufl,rbufl,nbr(idimp*mcll(3,mx1)))
      call gpu_copyin(g_sbufr,rbufr,nbr(idimp*mclr(3,mx1)))
      call dtimer(dtime,itime,1)
      tmov = tmov + real(dtime)
! place incoming particles
      call dtimer(dtime,itime,-1)
      call cgpupppord2lb(g_ppart,g_ppbuff,g_sbufl,g_sbufr,g_kpic,g_ncl, &
     &g_ihole,g_ncll,g_nclr,idimp,nppmx,mx1,myp1,npbmx,ntmax,nbmax,g_irc&
     &)
      call gpu_copyout(irc,g_irc,nbi(1))
      if (irc(1) /= 0) then
         write (*,*) kstrt, 'GPU_PORDER2L: tile overflow, irc=', irc(1)
         write (*,*) 'increase tile_density (nppmx0)'
         call PPABORT()
         stop
      endif
      call dtimer(dtime,itime,1)
      tsort = tsort + real(dtime)
      end subroutine
!
      end module gpplib2
