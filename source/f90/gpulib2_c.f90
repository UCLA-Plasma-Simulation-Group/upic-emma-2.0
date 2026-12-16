!> @file gpulib2_c.f90
!> @brief Fortran interfaces (iso_c_binding) to the UPIC-EMMA GPU library in
!> source/cuda.
!> @details Device arrays are held in Fortran as type(c_ptr).  Host arrays are
!> passed as assumed-size type(*) arguments.  Reals are of the default kind:
!> double precision when the code is built with -fdefault-real-8 (default),
!> single precision otherwise (PRECISION=single in makefile-gpu, which also
!> builds the CUDA library with -DGPU_SINGLE).
      module gpulib2_c
      use iso_c_binding
      implicit none
! gp: kind of the default real = working precision of the GPU library
      integer, parameter :: gp = kind(1.0)
!
      interface
!
! ------------------------------------------------------------------
! device management and memory (gpulib2.cu)
! ------------------------------------------------------------------
         subroutine gpu_init(idproc,ndev,idev,irc) bind(C,name='gpu_init')
         import :: c_int
         integer(c_int), value :: idproc
         integer(c_int) :: ndev, idev, irc
         end subroutine
!
         subroutine gpu_setgbsize(nblock) bind(C,name='gpu_setgbsize')
         import :: c_int
         integer(c_int), value :: nblock
         end subroutine
!
         function gpu_is_emulated() bind(C,name='gpu_is_emulated')
         import :: c_int
         integer(c_int) :: gpu_is_emulated
         end function
!
         function gpu_getgbsize() bind(C,name='gpu_getgbsize')
         import :: c_int
         integer(c_int) :: gpu_getgbsize
         end function
!
         subroutine gpu_sync() bind(C,name='gpu_sync')
         end subroutine
!
         subroutine gpu_malloc(g,nbytes,irc) bind(C,name='gpu_malloc')
         import :: c_ptr, c_long, c_int
         type(c_ptr) :: g
         integer(c_long), value :: nbytes
         integer(c_int) :: irc
         end subroutine
!
         subroutine gpu_free(g) bind(C,name='gpu_free')
         import :: c_ptr
         type(c_ptr), value :: g
         end subroutine
!
         subroutine gpu_copyin(g,h,nbytes) bind(C,name='gpu_copyin')
         import :: c_ptr, c_long
         type(c_ptr), value :: g
         type(*), dimension(*) :: h
         integer(c_long), value :: nbytes
         end subroutine
!
         subroutine gpu_copyout(h,g,nbytes) bind(C,name='gpu_copyout')
         import :: c_ptr, c_long
         type(*), dimension(*) :: h
         type(c_ptr), value :: g
         integer(c_long), value :: nbytes
         end subroutine
!
         subroutine gpu_copyin_off(g,offbytes,h,nbytes)                 &
     &bind(C,name='gpu_copyin_off')
         import :: c_ptr, c_long
         type(c_ptr), value :: g
         integer(c_long), value :: offbytes
         type(*), dimension(*) :: h
         integer(c_long), value :: nbytes
         end subroutine
!
         subroutine gpu_copyout_off(h,g,offbytes,nbytes)                &
     &bind(C,name='gpu_copyout_off')
         import :: c_ptr, c_long
         type(*), dimension(*) :: h
         type(c_ptr), value :: g
         integer(c_long), value :: offbytes
         integer(c_long), value :: nbytes
         end subroutine
!
         subroutine gpu_copy_d2d(d,s,nbytes) bind(C,name='gpu_copy_d2d')
         import :: c_ptr, c_long
         type(c_ptr), value :: d, s
         integer(c_long), value :: nbytes
         end subroutine
!
         subroutine gpu_zero(g,nbytes) bind(C,name='gpu_zero')
         import :: c_ptr, c_long
         type(c_ptr), value :: g
         integer(c_long), value :: nbytes
         end subroutine
!
         function gpu_dsum(g,n) bind(C,name='gpu_dsum')
! sum of n reals on the device, accumulated in double precision
         import :: c_ptr, c_long, c_double
         type(c_ptr), value :: g
         integer(c_long), value :: n
         real(c_double) :: gpu_dsum
         end function
!
         subroutine gpu_daxpy(y,x,a,n) bind(C,name='gpu_daxpy')
         import :: c_ptr, c_long, gp
         type(c_ptr), value :: y, x
         real(gp), value :: a
         integer(c_long), value :: n
         end subroutine
!
! guard cells
         subroutine cgpuacguard2x(f,nyp,nx,ndim,nxe)                    &
     &bind(C,name='cgpuacguard2x')
         import :: c_ptr, c_int
         type(c_ptr), value :: f
         integer(c_int), value :: nyp, nx, ndim, nxe
         end subroutine
!
         subroutine cgpucguard2x(f,nyp,nx,ndim,nxe)                     &
     &bind(C,name='cgpucguard2x')
         import :: c_ptr, c_int
         type(c_ptr), value :: f
         integer(c_int), value :: nyp, nx, ndim, nxe
         end subroutine
!
         subroutine cgpuacguard2y(f,nyp,nx,ndim,nxe)                    &
     &bind(C,name='cgpuacguard2y')
         import :: c_ptr, c_int
         type(c_ptr), value :: f
         integer(c_int), value :: nyp, nx, ndim, nxe
         end subroutine
!
         subroutine cgpucguard2y(f,nyp,ndim,nxe)                        &
     &bind(C,name='cgpucguard2y')
         import :: c_ptr, c_int
         type(c_ptr), value :: f
         integer(c_int), value :: nyp, ndim, nxe
         end subroutine
!
! ------------------------------------------------------------------
! particles (gpupush2.cu)
! ------------------------------------------------------------------
         subroutine cgpuppgbppush23l(ppart,fxy,bxy,kpic,noff,nyp,qbm,dt,&
     &dtc,ci,ek,idimp,nppmx,nx,ny,mx,my,nxv,nypmx,mx1,mxyp1,dlx,dly,ipbc&
     &,relativity) bind(C,name='cgpuppgbppush23l')
         import :: c_ptr, c_int, gp
         type(c_ptr), value :: ppart, fxy, bxy, kpic, ek
         integer(c_int), value :: noff, nyp, idimp, nppmx, nx, ny, mx
         integer(c_int), value :: my, nxv, nypmx, mx1, mxyp1, ipbc
         integer(c_int), value :: relativity
         real(gp), value :: qbm, dt, dtc, ci, dlx, dly
         end subroutine
!
         subroutine cgpuppgppush2l(ppart,fxy,kpic,noff,nyp,qbm,dt,ek,   &
     &idimp,nppmx,nx,ny,mx,my,nxv,nypmx,mx1,mxyp1,dlx,dly)               &
     &bind(C,name='cgpuppgppush2l')
! electrostatic push of upic-es
         import :: c_ptr, c_int, gp
         type(c_ptr), value :: ppart, fxy, kpic, ek
         integer(c_int), value :: noff, nyp, idimp, nppmx, nx, ny, mx
         integer(c_int), value :: my, nxv, nypmx, mx1, mxyp1
         real(gp), value :: qbm, dt, dlx, dly
         end subroutine
!
         subroutine cgpu_es_driver(fxy,nx,nyp,noff,nxv,dlx,dly,e0,ak,cwt,&
     &swt,yc,w0) bind(C,name='cgpu_es_driver')
! driver field of upic-es added to E_x
         import :: c_ptr, c_int, gp
         type(c_ptr), value :: fxy
         integer(c_int), value :: nx, nyp, noff, nxv
         real(gp), value :: dlx, dly, e0, ak, cwt, swt, yc, w0
         end subroutine
!
         subroutine cgpu2ppdeposit2l(ppart,cu,kpic,noff,qm,dt,ci,nppmx, &
     &idimp,nx,ny,mx,my,nxv,nypmx,mx1,mxyp1,dlx,dly,ipbc,mode)          &
     &bind(C,name='cgpu2ppdeposit2l')
         import :: c_ptr, c_int, gp
         type(c_ptr), value :: ppart, cu, kpic
         integer(c_int), value :: noff, nppmx, idimp, nx, ny, mx, my
         integer(c_int), value :: nxv, nypmx, mx1, mxyp1, ipbc, mode
         real(gp), value :: qm, dt, ci, dlx, dly
         end subroutine
!
         subroutine cgpupppord2la(ppart,ppbuff,sbufl,sbufr,kpic,ncl,    &
     &ihole,ncll,nclr,nscr,noff,nyp,idimp,nppmx,nx,ny,mx,my,mx1,myp1,   &
     &npbmx,ntmax,nbmax,dlx,dly,irc) bind(C,name='cgpupppord2la')
         import :: c_ptr, c_int, gp
         type(c_ptr), value :: ppart, ppbuff, sbufl, sbufr, kpic, ncl
         type(c_ptr), value :: ihole, ncll, nclr, nscr, irc
         integer(c_int), value :: noff, nyp, idimp, nppmx, nx, ny, mx
         integer(c_int), value :: my, mx1, myp1, npbmx, ntmax, nbmax
         real(gp), value :: dlx, dly
         end subroutine
!
         subroutine cgpupppord2lb(ppart,ppbuff,rbufl,rbufr,kpic,ncl,    &
     &ihole,mcll,mclr,idimp,nppmx,mx1,myp1,npbmx,ntmax,nbmax,irc)       &
     &bind(C,name='cgpupppord2lb')
         import :: c_ptr, c_int
         type(c_ptr), value :: ppart, ppbuff, rbufl, rbufr, kpic, ncl
         type(c_ptr), value :: ihole, mcll, mclr, irc
         integer(c_int), value :: idimp, nppmx, mx1, myp1, npbmx, ntmax
         integer(c_int), value :: nbmax
         end subroutine
!
         subroutine gpu_ppart_copyin(ppart,g_ppart,idimp,nppmx,mxyp1)   &
     &bind(C,name='gpu_ppart_copyin')
         import :: c_ptr, c_int
         type(*), dimension(*) :: ppart
         type(c_ptr), value :: g_ppart
         integer(c_int), value :: idimp, nppmx, mxyp1
         end subroutine
!
         subroutine gpu_ppart_copyout(ppart,g_ppart,idimp,nppmx,mxyp1)  &
     &bind(C,name='gpu_ppart_copyout')
         import :: c_ptr, c_int
         type(*), dimension(*) :: ppart
         type(c_ptr), value :: g_ppart
         integer(c_int), value :: idimp, nppmx, mxyp1
         end subroutine
!
! ------------------------------------------------------------------
! FFT (gpufft2.cu)
! ------------------------------------------------------------------
         subroutine gpufft2_init(nx,ny,kstrt,nvp,kxp,kyp,nxvh,nyv,  &
     &ndmax,irc) bind(C,name='gpufft2_init')
         import :: c_int
         integer(c_int), value :: nx, ny, kstrt, nvp, kxp, kyp
         integer(c_int), value :: nxvh, nyv, ndmax
         integer(c_int) :: irc
         end subroutine
!
         function gpufft2_hbuf() bind(C,name='gpufft2_hbuf')
         import :: c_ptr
         type(c_ptr) :: gpufft2_hbuf
         end function
!
         function gpufft2_g2buf() bind(C,name='gpufft2_g2buf')
         import :: c_ptr
         type(c_ptr) :: gpufft2_g2buf
         end function
!
         subroutine gpufft2_xfwd(f,ndim,nxe) bind(C,name='gpufft2_xfwd')
         import :: c_ptr, c_int
         type(c_ptr), value :: f
         integer(c_int), value :: ndim, nxe
         end subroutine
!
         subroutine gpufft2_xinv(f,ndim,nxe) bind(C,name='gpufft2_xinv')
         import :: c_ptr, c_int
         type(c_ptr), value :: f
         integer(c_int), value :: ndim, nxe
         end subroutine
!
         subroutine gpufft2_yfwd(g,ndim) bind(C,name='gpufft2_yfwd')
         import :: c_ptr, c_int
         type(c_ptr), value :: g
         integer(c_int), value :: ndim
         end subroutine
!
         subroutine gpufft2_yinv(g,ndim) bind(C,name='gpufft2_yinv')
         import :: c_ptr, c_int
         type(c_ptr), value :: g
         integer(c_int), value :: ndim
         end subroutine
!
         subroutine gpufft2_tpose_hg(g,ndim)                            &
     &bind(C,name='gpufft2_tpose_hg')
         import :: c_ptr, c_int
         type(c_ptr), value :: g
         integer(c_int), value :: ndim
         end subroutine
!
         subroutine gpufft2_tpose_gh(ndim) bind(C,name='gpufft2_tpose_gh')
         import :: c_int
         integer(c_int), value :: ndim
         end subroutine
!
      end interface
!
      contains
!
! byte counts for the copy routines
      function nbr(n)
! bytes in n default reals
      integer, intent(in) :: n
      integer(c_long) :: nbr
      nbr = int(storage_size(1.0)/8,c_long)*int(n,c_long)
      end function
!
      function nbc(n)
! bytes in n default complex numbers
      integer, intent(in) :: n
      integer(c_long) :: nbc
      nbc = int(storage_size((1.0,0.0))/8,c_long)*int(n,c_long)
      end function
!
      function nbi(n)
! bytes in n default integers
      integer, intent(in) :: n
      integer(c_long) :: nbi
      nbi = int(c_sizeof(n),c_long)*int(n,c_long)
      end function
!
      end module gpulib2_c
