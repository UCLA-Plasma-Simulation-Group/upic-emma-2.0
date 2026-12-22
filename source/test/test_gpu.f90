!> @file test_gpu.f90
!> @brief Compares every routine of the UPIC-EMMA GPU library with the CPU
!> routine it replaces, on random data, with MPI (run with 1 or more ranks).
!> @details Built by "make -f makefile-gpu test" against the CPU emulation of
!> the CUDA kernels, or "make -f makefile-gpu test-cuda" on a GPU machine.
!> Each check prints the largest difference relative to the largest value
!> and PASS or FAIL.  Differences come only from the order of floating
!> point sums (atomics, FFT algorithm), so the tolerance is 1e-10.
      program test_gpu
      use iso_c_binding
      use upic_m_parameters
      use modmpinit2
      use modmpbpush2
      use modmpcurd2
      use modmpfield2
      use mppmod2
      use omplib
      use ompplib2
      use gpulib2_c
      use gpplib2
      use test_util
      use gpufield2_c
      use gpupml2
      use modmpfieldpml2
      use diag, only: UPDATE_POYNTING
      use antenna, only: LaunchLaser
      use modmpespush2, only: mpespushf2, es_driver_add
      use modadiabatic2, only: ae_init, ae_step, ae_phi, ae_es_step
      use gpuadiabatic2
      implicit none
      integer, parameter :: ndim = 3, idimp = 5, idps = 2
      integer :: nx = 32, ny = 32
      character(len=16) :: arg
      integer :: nxh, nyh, nxe, nye, nxeh, nxhy, nxyh
      integer :: nvp, idproc, kstrt, kxp, kyp, nyp, noff, nypmx, nypmn
      integer :: mx = 8, my = 8, mx1, myp1, mxyp1, npp, nppmx, nppmx0
      integer :: ntmaxp, npbmx, nbmaxp, irc, ierr, nterf, i, j, k, n
      integer :: relativity, isign, ndev, idev, kxps
      real :: qbm, dt, dth, ci, qm, wke, wkeg, tt
      real, dimension(2) :: delta, tfft
      real :: tguard = 0., tdpost = 0., tpush = 0., tsort = 0., tmov = 0.
      real :: tfmov = 0.
      real, dimension(:), allocatable :: edges, x, y, kx, ky, yp, kpx
      real, dimension(:,:), allocatable :: part, q, q2
      real, dimension(:,:,:), allocatable :: ppart, ppart2, f, f2, fb
      real, dimension(:,:,:), allocatable :: cu, cu2, amu, amu2
      complex, dimension(:,:,:), allocatable :: g, g2
      complex, dimension(:,:), allocatable :: gs, gs2
      complex, dimension(:), allocatable :: sct
      integer, dimension(:), allocatable :: mixup, kpic, kpic2
      integer, dimension(:,:), allocatable :: ncl
      integer, dimension(:,:,:), allocatable :: ihole
      type(c_ptr) :: g_f, g_g, g_fb, g_ppart, g_kpic, g_ek, g_cu
      real :: rnd(4)
! field solver tests
      complex, dimension(:,:), allocatable :: ffc, ec, bc, ec2, bc2
      complex, dimension(:,:,:), allocatable :: ea, eb, ecu, ea2, eb2
      complex, dimension(:,:,:), allocatable :: ecu2, e4, b4, e42, b42
      complex, dimension(:,:,:), allocatable :: a4
      real :: affp, ax, ay, wf, wm, we, wf2, wm2, we2, filter_k
      integer :: nyhd, m, fdtd
      type(c_ptr) :: g_kx, g_ky, g_ffc, g_ea, g_eb, g_ecu, g_ec, g_bc
      type(c_ptr) :: g_e4, g_b4, g_a4
! PML tests
      real, dimension(:,:,:), allocatable :: sigma
      complex, dimension(:,:,:), allocatable :: vpe, vpb
      complex, dimension(:,:), allocatable :: vpec, vpbc
      integer :: bcx, bcy, scheme, nstep, it
      real :: lpml, ncond, dtp, wesx, wesy, wfp, wmp, wfd, wmd
      real :: wfp2, wmp2, wfd2, wmd2, wpe, wpex, wpey, wpe2, wpex2, wpey2
      real :: wl, phtime, xf, yf
      integer :: ishape
      logical :: lp, lp2
      integer, dimension(2) :: aeit, aeit2
      real :: aetol
      real, dimension(:,:), allocatable :: owx
      type(c_ptr) :: g_ex, g_bx, g_px
!
      call PPINIT2(idproc,nvp)
      kstrt = idproc + 1
      call INIT_OMP(kstrt,nvp,1)
      call gpu_init(idproc,ndev,idev,irc)
! the CPU emulation runs one thread per CUDA thread: keep blocks small
      if (gpu_is_emulated()==1) then
         call gpu_setgbsize(32)
      else
         call gpu_setgbsize(128)
      endif
      call test_init(kstrt)
!
! grid nx by ny: command-line arguments, default 32 by 32 (any even
! sizes with FFTW on the host; ny a multiple of the rank count)
      call get_command_argument(1,arg)
      if (len_trim(arg) > 0) read (arg,*) nx
      call get_command_argument(2,arg)
      if (len_trim(arg) > 0) read (arg,*) ny
      nxh = nx/2; nyh = max(1,ny/2)
      nxe = nx + 2; nye = ny + 2; nxeh = nxe/2
      nxyh = max(nx,ny)/2; nxhy = max(nxh,ny)
      delta = (/0.7, 1.3/)
      allocate(edges(idps))
      call mpdcomp2(edges,nyp,noff,nypmx,nypmn,ny,kstrt,nvp,delta)
      kxp = (nxh - 1)/nvp + 1
      kyp = (ny - 1)/nvp + 1
      kxps = min(kxp,max(0,nxh-kxp*(kstrt-1)))
      nterf = 0; ierr = 0
      allocate(x(nxe),y(nye),kx(nxe),ky(nye),yp(nypmx),kpx(kxp))
      call GRID(x,y,kx,ky,yp,kpx,nxe,nye,nypmx,kxp,noff,kxp*(kstrt-1),  &
     &nx,ny,delta)
      allocate(mixup(nxhy),sct(nxyh))
      call mpfft2_init(mixup,sct,nx,ny)
      call gpufft2_init(nx,ny,kstrt,nvp,kxp,kyp,nxeh,nye,4,irc)
      if (kstrt==1) write (*,*) 'nx, ny, nvp, nyp, kxp, kyp = ', nx, ny,&
     & nvp, nyp, kxp, kyp
!
! ------------------------------------------------------------------
! 1. FFT
! ------------------------------------------------------------------
      allocate(f(ndim,nxe,nypmx),f2(ndim,nxe,nypmx))
      allocate(g(ndim,nye,kxp),g2(ndim,nye,kxp))
      allocate(q(nxe,nypmx),q2(nxe,nypmx),gs(nye,kxp),gs2(nye,kxp))
      call random_seed_rank(kstrt)
      call random_number(f)
      f = f - 0.5
      call gpu_malloc(g_f,nbr(ndim*nxe*nypmx),irc)
      call gpu_malloc(g_g,nbc(ndim*nye*kxp),irc)
      call gpu_copyin(g_f,f,nbr(ndim*nxe*nypmx))
      f2 = f
      isign = -1
      call wmpfft2rn(f2,g,noff,nyp,isign,mixup,sct,tfft,tfmov,nx,ny,&
     &kstrt,nvp,kyp,nterf,ierr)
      tfft = 0.
      call GPU_WFFT2RN(g_f,g_g,isign,ndim,nxe,nxh,ny,nye,kxp,kyp,kstrt, &
     &nvp,tfft)
      call gpu_copyout(g2,g_g,nbc(ndim*nye*kxp))
      call check_c3('fft forward, 3 components',g(:,1:ny,1:kxps),       &
     &g2(:,1:ny,1:kxps))
! inverse of a valid spectrum: the CPU forward result
      g2 = g
      call gpu_copyin(g_g,g,nbc(ndim*nye*kxp))
      f2 = f
      isign = 1
      call wmpfft2rn(f2,g2,noff,nyp,isign,mixup,sct,tfft,tfmov,nx,    &
     &ny,kstrt,nvp,kyp,nterf,ierr)
      call GPU_WFFT2RN(g_f,g_g,isign,ndim,nxe,nxh,ny,nye,kxp,kyp,kstrt, &
     &nvp,tfft)
      call gpu_copyout(f,g_f,nbr(ndim*nxe*nypmx))
      call check_r3('fft inverse, 3 components',f2(:,1:nx,1:nyp),       &
     &f(:,1:nx,1:nyp))
! scalar transform (wmpfft2r)
      call random_number(q)
      q = q - 0.5
      call gpu_copyin(g_f,q,nbr(nxe*nypmx))
      q2 = q
      isign = -1
      call wmpfft2r(q2,gs,noff,nyp,isign,mixup,sct,tfft,tfmov,nx,ny,&
     &kstrt,nvp,kyp,nterf,ierr)
      call GPU_WFFT2RN(g_f,g_g,isign,1,nxe,nxh,ny,nye,kxp,kyp,kstrt,nvp,&
     &tfft)
      call gpu_copyout(gs2,g_g,nbc(nye*kxp))
      call check_c2('fft forward, scalar',gs(1:ny,1:kxps),              &
     &gs2(1:ny,1:kxps))
      isign = 1
      call gpu_copyin(g_g,gs,nbc(nye*kxp))
      q2 = q
      call wmpfft2r(q2,gs,noff,nyp,isign,mixup,sct,tfft,tfmov,nx,ny,&
     &kstrt,nvp,kyp,nterf,ierr)
      call GPU_WFFT2RN(g_f,g_g,isign,1,nxe,nxh,ny,nye,kxp,kyp,kstrt,nvp,&
     &tfft)
      call gpu_copyout(q,g_f,nbr(nxe*nypmx))
      call check_r2('fft inverse, scalar',q2(1:nx,1:nyp),q(1:nx,1:nyp))
!
! ------------------------------------------------------------------
! 2. guard cells
! ------------------------------------------------------------------
      call random_number(f)
      call gpu_copyin(g_f,f,nbr(ndim*nxe*nypmx))
      call wmpnacguard2(f,nyp,tguard,nx,kstrt,nvp)
      call GPU_WNACGUARD2(g_f,nyp,nx,ndim,nxe,kstrt,nvp,tguard)
      call gpu_copyout(f2,g_f,nbr(ndim*nxe*nypmx))
      call check_r3('add guard cells, vector',f(:,:,1:nyp+1),           &
     &f2(:,:,1:nyp+1))
      call random_number(q)
      call gpu_copyin(g_f,q,nbr(nxe*nypmx))
      call wmpaguard2(q,nyp,tguard,nx,kstrt,nvp)
      call GPU_WNACGUARD2(g_f,nyp,nx,1,nxe,kstrt,nvp,tguard)
      call gpu_copyout(q2,g_f,nbr(nxe*nypmx))
      call check_r2('add guard cells, scalar',q(:,1:nyp+1),             &
     &q2(:,1:nyp+1))
      call random_number(f)
      call gpu_copyin(g_f,f,nbr(ndim*nxe*nypmx))
      call wmpncguard2(f,nyp,tguard,nx,kstrt,nvp)
      call GPU_WNCGUARD2(g_f,nyp,nx,ndim,nxe,kstrt,nvp,tguard)
      call gpu_copyout(f2,g_f,nbr(ndim*nxe*nypmx))
      call check_r3('copy guard cells',f(:,:,1:nyp+1),f2(:,:,1:nyp+1))
!
! ------------------------------------------------------------------
! 3. particles: push, reorder, deposits
! ------------------------------------------------------------------
      mx1 = (nx - 1)/mx + 1
      myp1 = (nyp - 1)/my + 1; mxyp1 = mx1*myp1
      npp = 3000
      allocate(part(idimp,npp+100))
      do j = 1, npp
         call random_number(rnd)
         part(1,j) = rnd(1)*nx*delta(1)
         part(2,j) = edges(1) + rnd(2)*(edges(2) - edges(1))
         call random_number(rnd)
         part(3,j) = 0.9*(rnd(1) - 0.5)
         part(4,j) = 0.9*(rnd(2) - 0.5)
         part(5,j) = 0.9*(rnd(3) - 0.5)
      enddo
      allocate(kpic(mxyp1),kpic2(mxyp1))
      irc = 0
      call mpdblkp2(part,kpic,npp,noff,nppmx,mx,my,mx1,delta,irc)
      nppmx0 = 3*nppmx + 10
      ntmaxp = nppmx
      npbmx = nppmx
      nbmaxp = mx1*npbmx
      allocate(ppart(idimp,nppmx0,mxyp1),ppart2(idimp,nppmx0,mxyp1))
      allocate(ncl(8,mxyp1),ihole(2,ntmaxp+1,mxyp1))
      call mpmovin2(part,ppart,kpic,npp,noff,mx,my,mx1,delta,irc)
! one particle per tile just below the upper x edge, where x/dx can
! round up to the edge cell
      do k = 1, mxyp1
         i = min(mx*(mod(k-1,mx1)+1),nx)
         if (kpic(k) > 0) ppart(1,1,k) = nearest(x(i+1),-1.0)
      enddo
      call mpcheck2(ppart,kpic,noff,nyp,nx,mx,my,mx1,nypmx,x,yp,irc)
      if (irc /= 0) write (*,*) 'mpcheck2 error, irc = ', irc
!
      allocate(fb(ndim,nxe,nypmx))
      call gpu_malloc(g_fb,nbr(ndim*nxe*nypmx),irc)
      call gpu_malloc(g_cu,nbr(4*nxe*nypmx),irc)
      call gpu_malloc(g_ppart,nbr(idimp*nppmx0*mxyp1),irc)
      call gpu_malloc(g_kpic,nbi(mxyp1),irc)
      call gpu_malloc(g_ek,nbr(mxyp1),irc)
      allocate(cu(ndim,nxe,nypmx),cu2(ndim,nxe,nypmx))
      allocate(amu(4,nxe,nypmx),amu2(4,nxe,nypmx))
      ci = 0.8
      qbm = -1.0
      qm = -0.37
      dt = 0.2
      dth = 0.5*dt
!
      do relativity = 0, 1
! random fields, with guard cells
      call random_number(f)
      f = f - 0.5
      call random_number(fb)
      fb = 2.0*(fb - 0.5)
      call wmpncguard2(f,nyp,tguard,nx,kstrt,nvp)
      call wmpncguard2(fb,nyp,tguard,nx,kstrt,nvp)
      call gpu_copyin(g_f,f,nbr(ndim*nxe*nypmx))
      call gpu_copyin(g_fb,fb,nbr(ndim*nxe*nypmx))
      call gpu_ppart_copyin(ppart,g_ppart,idimp,nppmx0,mxyp1)
      call gpu_copyin(g_kpic,kpic,nbi(mxyp1))
! push
      wke = 0.0
      call wmpbpush2(ppart,f,fb,kpic,ncl,ihole,noff,nyp,qbm,dt,dth,ci,  &
     &wke,tpush,nx,ny,mx,my,mx1,1,relativity,.true.,x,y,delta,irc)
      call cgpuppgbppush23l(g_ppart,g_f,g_fb,g_kpic,noff,nyp,qbm,dt,dth,&
     &ci,g_ek,idimp,nppmx0,nx,ny,mx,my,nxe,nypmx,mx1,mxyp1,delta(1),    &
     &delta(2),1,relativity)
      wkeg = gpu_dsum(g_ek,int(mxyp1,c_long))
      call check_s(label('push energy',relativity),wke,wkeg)
! reorder
      call ompmove2(ppart,kpic,ncl,ihole,noff,nyp,tsort,tmov,kstrt,nvp, &
     &nx,ny,mx,my,npbmx,nbmaxp,mx1,.true.,x,y,irc)
      call GPU_PORDER2L(g_ppart,g_kpic,noff,nyp,kstrt,nvp,idimp,nppmx0, &
     &nx,ny,mx,my,mx1,myp1,npbmx,ntmaxp,nbmaxp,delta,tsort,tmov)
      call gpu_copyout(kpic2,g_kpic,nbi(mxyp1))
      call gpu_ppart_copyout(ppart2,g_ppart,idimp,nppmx0,mxyp1)
      call check_tiles(label('push + reorder',relativity),ppart,kpic,   &
     &ppart2,kpic2,idimp,mxyp1)
      call mpcheck2(ppart2,kpic2,noff,nyp,nx,mx,my,mx1,nypmx,x,yp,irc)
      call check_i(label('GPU particles in their tiles',relativity),irc,&
     &0)
! charge deposit
      q = 0.0
      call mppost2(ppart,q,kpic,noff,qm,tdpost,mx,my,mx1,x,yp,delta)
      call wmpaguard2(q,nyp,tguard,nx,kstrt,nvp)
      call gpu_zero(g_cu,nbr(nxe*nypmx))
      call cgpu2ppdeposit2l(g_ppart,g_cu,g_kpic,noff,qm,0.0,ci,nppmx0,&
     &idimp,nx,ny,mx,my,nxe,nypmx,mx1,mxyp1,delta(1),delta(2),1,0)
      call GPU_WNACGUARD2(g_cu,nyp,nx,1,nxe,kstrt,nvp,tguard)
      call gpu_copyout(q2,g_cu,nbr(nxe*nypmx))
      call check_r2(label('charge deposit',relativity),q(:,1:nyp+1),    &
     &q2(:,1:nyp+1))
! Darwin momentum flux deposit
      amu = 0.0
      call wmpgmjpost2(ppart,amu,kpic,noff,qm,ci,tt,mx,my,mx1,          &
     &relativity,x,yp,delta)
      call wmpnacguard2(amu,nyp,tguard,nx,kstrt,nvp)
      call gpu_zero(g_cu,nbr(4*nxe*nypmx))
      call cgpu2ppdeposit2l(g_ppart,g_cu,g_kpic,noff,qm,0.0,ci,nppmx0,&
     &idimp,nx,ny,mx,my,nxe,nypmx,mx1,mxyp1,delta(1),delta(2),1,        &
     &3+relativity)
      call GPU_WNACGUARD2(g_cu,nyp,nx,4,nxe,kstrt,nvp,tguard)
      call gpu_copyout(amu2,g_cu,nbr(4*nxe*nypmx))
      call check_r3(label('Darwin momentum flux deposit',relativity),   &
     &amu(:,:,1:nyp+1),amu2(:,:,1:nyp+1))
! current deposit, advancing positions by dth
      cu = 0.0
      call wmpdjpost2(ppart,cu,kpic,ncl,ihole,noff,nyp,qm,dth,ci,tt,nx, &
     &ny,mx,my,mx1,1,relativity,.true.,x,y,delta,irc)
      call wmpnacguard2(cu,nyp,tguard,nx,kstrt,nvp)
      call gpu_zero(g_cu,nbr(ndim*nxe*nypmx))
      call cgpu2ppdeposit2l(g_ppart,g_cu,g_kpic,noff,qm,dth,ci,nppmx0,  &
     &idimp,nx,ny,mx,my,nxe,nypmx,mx1,mxyp1,delta(1),delta(2),1,        &
     &1+relativity)
      call GPU_WNACGUARD2(g_cu,nyp,nx,ndim,nxe,kstrt,nvp,tguard)
      call gpu_copyout(cu2,g_cu,nbr(ndim*nxe*nypmx))
      call check_r3(label('current deposit',relativity),                &
     &cu(:,:,1:nyp+1),cu2(:,:,1:nyp+1))
      call ompmove2(ppart,kpic,ncl,ihole,noff,nyp,tsort,tmov,kstrt,nvp, &
     &nx,ny,mx,my,npbmx,nbmaxp,mx1,.true.,x,y,irc)
      call GPU_PORDER2L(g_ppart,g_kpic,noff,nyp,kstrt,nvp,idimp,nppmx0, &
     &nx,ny,mx,my,mx1,myp1,npbmx,ntmaxp,nbmaxp,delta,tsort,tmov)
      call gpu_copyout(kpic2,g_kpic,nbi(mxyp1))
      call gpu_ppart_copyout(ppart2,g_ppart,idimp,nppmx0,mxyp1)
      call check_tiles(label('deposit + reorder',relativity),ppart,kpic,&
     &ppart2,kpic2,idimp,mxyp1)
      enddo
! electrostatic code (upic-es): push + reorder, driver field
      call random_number(f)
      f = f - 0.5
      call wmpncguard2(f,nyp,tguard,nx,kstrt,nvp)
      call gpu_copyin(g_f,f,nbr(ndim*nxe*nypmx))
      irc = 0
      call mpmovin2(part,ppart,kpic,npp,noff,mx,my,mx1,delta,irc)
! one particle per tile just below the upper x edge, where x/dx can
! round up to the edge cell
      do k = 1, mxyp1
         i = min(mx*(mod(k-1,mx1)+1),nx)
         if (kpic(k) > 0) ppart(1,1,k) = nearest(x(i+1),-1.0)
      enddo
      call gpu_ppart_copyin(ppart,g_ppart,idimp,nppmx0,mxyp1)
      call gpu_copyin(g_kpic,kpic,nbi(mxyp1))
      wke = 0.0
      call mpespushf2(ppart,f,kpic,ncl,ihole,noff,nyp,qbm,dt,wke,tpush, &
     &nx,ny,mx,my,mx1,x,y,delta,irc)
      call cgpuppgppush2l(g_ppart,g_f,g_kpic,noff,nyp,qbm,dt,g_ek,idimp,&
     &nppmx0,nx,ny,mx,my,nxe,nypmx,mx1,mxyp1,delta(1),delta(2))
      wkeg = gpu_dsum(g_ek,int(mxyp1,c_long))
      call check_s('ES push energy',wke,wkeg)
      call ompmove2(ppart,kpic,ncl,ihole,noff,nyp,tsort,tmov,kstrt,nvp, &
     &nx,ny,mx,my,npbmx,nbmaxp,mx1,.true.,x,y,irc)
      call GPU_PORDER2L(g_ppart,g_kpic,noff,nyp,kstrt,nvp,idimp,nppmx0, &
     &nx,ny,mx,my,mx1,myp1,npbmx,ntmaxp,nbmaxp,delta,tsort,tmov)
      call gpu_copyout(kpic2,g_kpic,nbi(mxyp1))
      call gpu_ppart_copyout(ppart2,g_ppart,idimp,nppmx0,mxyp1)
      call check_tiles('ES push + reorder',ppart,kpic,ppart2,kpic2,     &
     &idimp,mxyp1)
      do i = 0, 1
! i = 0: uniform in y, i = 1: Gaussian profile in y
      call gpu_copyin(g_f,f,nbr(ndim*nxe*nypmx))
      f2 = f
      tt = i*0.2*ny*delta(2)
      call es_driver_add(f2,nx,nyp,noff,delta,0.7,                      &
     &6.2831853*3.0/(nx*delta(1)),cos(1.1),sin(1.1),0.5*ny*delta(2),tt)
      call cgpu_es_driver(g_f,nx,nyp,noff,nxe,delta(1),delta(2),0.7,    &
     &6.2831853*3.0/(nx*delta(1)),cos(1.1),sin(1.1),0.5*ny*delta(2),tt)
      call gpu_copyout(cu2,g_f,nbr(ndim*nxe*nypmx))
      call check_r3(merge('ES driver, Gaussian in y','ES driver, uniform in y ',&
     &i==1),f2(:,:,1:nyp+1),                                            &
     &cu2(:,:,1:nyp+1))
      enddo
!

! ------------------------------------------------------------------
! 4. Fourier space field solvers (generated kernels)
! ------------------------------------------------------------------
      nyhd = nyh
      affp = 0.37; ax = 0.912; ay = 0.712; ci = 0.9; dt = 0.3
      allocate(ffc(nyhd,kxp))
      call mppois2_init(ffc,ax,ay,affp,nx,ny,kstrt,kx,ky)
      allocate(ea(ndim,nye,kxp),eb(ndim,nye,kxp),ecu(ndim,nye,kxp))
      allocate(ea2(ndim,nye,kxp),eb2(ndim,nye,kxp),ecu2(ndim,nye,kxp))
      allocate(e4(4,nye,kxp),b4(4,nye,kxp),e42(4,nye,kxp))
      allocate(b42(4,nye,kxp),a4(4,nye,kxp))
      allocate(ec(4,4),bc(4,4),ec2(4,4),bc2(4,4))
      call gpu_malloc(g_kx,nbr(nxe),irc)
      call gpu_malloc(g_ky,nbr(nye),irc)
      call gpu_malloc(g_ffc,nbc(nyhd*kxp),irc)
      call gpu_malloc(g_ea,nbc(4*nye*kxp),irc)
      call gpu_malloc(g_eb,nbc(4*nye*kxp),irc)
      call gpu_malloc(g_ecu,nbc(4*nye*kxp),irc)
      call gpu_malloc(g_ec,nbc(16),irc)
      call gpu_malloc(g_e4,nbc(4*nye*kxp),irc)
      call gpu_malloc(g_b4,nbc(4*nye*kxp),irc)
      call gpu_malloc(g_bc,nbc(16),irc)
      call gpu_copyin(g_kx,kx,nbr(nxe))
      call gpu_copyin(g_ky,ky,nbr(nye))
      call gpu_copyin(g_ffc,ffc,nbc(nyhd*kxp))
!
! Poisson solver
      call rand_c2(gs)
      call gpu_copyin(g_g,gs,nbc(nye*kxp))
      we = 0.; we2 = 0.
      call MPPOIS23(gs,ea,-1,ffc,ax,ay,affp,we,nx,ny,kstrt,nye,kxp,nyhd,&
     &kx,ky)
      call cgpu_mppois23(g_g,g_ea,-1,g_ffc,ax,ay,affp,we2,nx,ny,kstrt,  &
     &nye,kxp,nyhd,g_kx,g_ky)
      call get3(ea2,g_ea)
      call cmp3('MPPOIS23',ea,ea2)
      call check_s('MPPOIS23 energy',we,we2)
!
! transverse current
      do fdtd = 0, 1
      call rand_c(ecu)
      call put3(g_ecu,ecu)
      if (fdtd==0) then
         call MPPCUPERP2(ecu,nx,ny,kstrt,nye,kxp,kx,ky)
         call cgpu_mppcuperp2(g_ecu,nx,ny,kstrt,nye,kxp,g_kx,g_ky)
      else
         call MPPCUPERP2YEE(ecu,nx,ny,kstrt,nye,kxp,kx,ky)
         call cgpu_mppcuperp2yee(g_ecu,nx,ny,kstrt,nye,kxp,g_kx,g_ky)
      endif
      call get3(ecu2,g_ecu)
      call cmp3(trim(merge('MPPCUPERP2YEE','MPPCUPERP2   ',fdtd==1)),   &
     &ecu,ecu2)
      enddo
!
! initial Darwin fields
      call rand_c(ecu)
      call put3(g_ecu,ecu)
      call MIPPBPOISP23(ecu,eb,ffc,ci,wm,nx,ny,kstrt,nye,kxp,nyhd,kx,ky)
      call cgpu_mippbpoisp23(g_ecu,g_eb,g_ffc,ci,wm2,nx,ny,kstrt,nye,kxp&
     &,nyhd,g_kx,g_ky)
      call get3(eb2,g_eb)
      call cmp3('MIPPBPOISP23',eb,eb2)
      call check_s('MIPPBPOISP23 energy',wm,wm2)
      call rand_c(a4)
      call put4(g_e4,a4)
      call MPPDCUPERP23(ecu,a4,nx,ny,kstrt,nye,kxp,kx,ky)
      call cgpu_mppdcuperp23(g_ecu,g_e4,nx,ny,kstrt,nye,kxp,g_kx,g_ky)
      call get3(ecu2,g_ecu)
      call cmp3('MPPDCUPERP23',ecu,ecu2)
      call MPPETFIELD23(ecu,ea,ffc,affp,ci,wf,nx,ny,kstrt,nye,kxp,nyhd)
      call cgpu_mppetfield23(g_ecu,g_ea,g_ffc,affp,ci,wf2,nx,ny,kstrt,  &
     &nye,kxp,nyhd)
      call get3(ea2,g_ea)
      call cmp3('MPPETFIELD23',ea,ea2)
      call check_s('MPPETFIELD23 energy',wf,wf2)
!
! Maxwell solvers: spectral, psatd, Yee (FDTD)
      do m = 1, 3
      call rand_c(ea); call rand_c(eb); call rand_c(ecu)
      call rand_c2(ec); call rand_c2(bc)
      call put3(g_ea,ea); call put3(g_eb,eb); call put3(g_ecu,ecu)
      call gpu_copyin(g_ec,ec,nbc(12)); call gpu_copyin(g_bc,bc,nbc(12))
      select case (m)
      case (1)
         call MPPMAXWEL2(ea,eb,ec(:,1:3),bc(:,1:3),ecu,ffc,affp,ci,dt,  &
     &wf,wm,nx,ny,kstrt,nye,kxp,nyhd,kx,ky,ax,ay)
         call cgpu_mppmaxwel2(g_ea,g_eb,g_ec,g_bc,g_ecu,g_ffc,affp,ci,dt&
     &,wf2,wm2,nx,ny,kstrt,nye,kxp,nyhd,g_kx,g_ky,ax,ay)
      case (2)
         call MPPMAXWEL2_PSATD(ea,eb,ec(:,1:3),bc(:,1:3),ecu,ffc,affp,ci&
     &,dt,wf,wm,nx,ny,kstrt,nye,kxp,nyhd,kx,ky,ax,ay)
         call cgpu_mppmaxwel2_psatd(g_ea,g_eb,g_ec,g_bc,g_ecu,g_ffc,affp&
     &,ci,dt,wf2,wm2,nx,ny,kstrt,nye,kxp,nyhd,g_kx,g_ky,ax,ay)
      case (3)
         call MPPMAXWEL2YEE(ea,eb,ec(:,1:3),bc(:,1:3),ecu,ffc,affp,ci,dt&
     &,wf,wm,nx,ny,kstrt,nye,kxp,nyhd,kx,ky,ax,ay)
         call cgpu_mppmaxwel2yee(g_ea,g_eb,g_ec,g_bc,g_ecu,g_ffc,affp,ci&
     &,dt,wf2,wm2,nx,ny,kstrt,nye,kxp,nyhd,g_kx,g_ky,ax,ay)
      end select
      call get3(ea2,g_ea); call get3(eb2,g_eb)
      call gpu_copyout(ec2,g_ec,nbc(12)); call gpu_copyout(bc2,g_bc,nbc(12))
      call cmp3(trim(mname(m))//' E',ea,ea2)
      call cmp3(trim(mname(m))//' B',eb,eb2)
      call check_c2(trim(mname(m))//' corr modes',                      &
     &reshape((/ec(:,1:3),bc(:,1:3)/),(/4,6/)),                         &
     &reshape((/ec2(:,1:3),bc2(:,1:3)/),(/4,6/)))
      call check_s(trim(mname(m))//' energy E',wf,wf2)
      call check_s(trim(mname(m))//' energy B',wm,wm2)
      enddo
!
! E + longitudinal field, B copy
      do fdtd = 0, 1
      do isign = -1, 1, 2
      call rand_c(ea); call rand_c(ecu)
      call put3(g_ea,ea); call put3(g_ecu,ecu)
      if (fdtd==0) then
         call MPPEMFIELD2(ecu,ea,ffc,isign,nx,ny,kstrt,nye,kxp,nyhd)
         call cgpu_mppemfield2(g_ecu,g_ea,g_ffc,isign,nx,ny,kstrt,nye,  &
     &kxp,nyhd)
      else
         call MPPEMFIELD2YEE(ecu,ea,ffc,isign,kx,ky,ax,ay,nx,ny,kstrt,  &
     &nye,kxp,nyhd)
         call cgpu_mppemfield2yee(g_ecu,g_ea,g_ffc,isign,g_kx,g_ky,ax,ay&
     &,nx,ny,kstrt,nye,kxp,nyhd)
      endif
      call get3(ecu2,g_ecu)
      call cmp3(trim(merge('MPPEMFIELD2YEE','MPPEMFIELD2   ',fdtd==1))//&
     &merge(' +1',' -1',isign==1),ecu,ecu2)
      enddo
      enddo
!
! PML split field solvers
      do m = 1, 4
      call rand_c(e4); call rand_c(b4); call rand_c(ecu)
      call rand_c2(ec); call rand_c2(bc)
      call put4(g_e4,e4); call put4(g_b4,b4); call put3(g_ecu,ecu)
      call gpu_copyin(g_ec,ec,nbc(16)); call gpu_copyin(g_bc,bc,nbc(16))
      wf = 0.; wm = 0.; wf2 = 0.; wm2 = 0.
      select case (m)
      case (1)
         call MPPMAXWELB2SPECTRALPML(e4,b4,ecu,ffc,affp,ci,dt,wm,nx,ny, &
     &kstrt,nye,kxp,nyhd,kx,ky,ax,ay)
         call cgpu_mppmaxwelb2spectralpml(g_e4,g_b4,g_ecu,g_ffc,affp,ci,&
     &dt,wm2,nx,ny,kstrt,nye,kxp,nyhd,g_kx,g_ky,ax,ay)
      case (2)
         call MPPMAXWELE2SPECTRALPML(e4,b4,ecu,ffc,affp,ci,dt,wf,nx,ny, &
     &kstrt,nye,kxp,nyhd,kx,ky,ax,ay)
         call cgpu_mppmaxwele2spectralpml(g_e4,g_b4,g_ecu,g_ffc,affp,ci,&
     &dt,wf2,nx,ny,kstrt,nye,kxp,nyhd,g_kx,g_ky,ax,ay)
      case (3)
         call MPPMAXWELB2YEEPML(e4,b4,ec,bc,ecu,ffc,affp,ci,dt,wm,nx,ny,&
     &kstrt,nye,kxp,nyhd,kx,ky,ax,ay)
         call cgpu_mppmaxwelb2yeepml(g_e4,g_b4,g_ec,g_bc,g_ecu,g_ffc,   &
     &affp,ci,dt,wm2,nx,ny,kstrt,nye,kxp,nyhd,g_kx,g_ky,ax,ay)
      case (4)
         call MPPMAXWELE2YEEPML(e4,b4,ec,bc,ecu,ffc,affp,ci,dt,wf,nx,ny,&
     &kstrt,nye,kxp,nyhd,kx,ky,ax,ay)
         call cgpu_mppmaxwele2yeepml(g_e4,g_b4,g_ec,g_bc,g_ecu,g_ffc,   &
     &affp,ci,dt,wf2,nx,ny,kstrt,nye,kxp,nyhd,g_kx,g_ky,ax,ay)
      end select
      call get4(e42,g_e4); call get4(b42,g_b4)
      call gpu_copyout(ec2,g_ec,nbc(16)); call gpu_copyout(bc2,g_bc,nbc(16))
      call cmp4(trim(pname(m))//' E',e4,e42)
      call cmp4(trim(pname(m))//' B',b4,b42)
      if (m >= 3) call check_c2(trim(pname(m))//' corr modes',          &
     &reshape((/ec,bc/),(/4,8/)),reshape((/ec2,bc2/),(/4,8/)))
      if (mod(m,2)==1) then
         call check_s(trim(pname(m))//' energy',wm,wm2)
      else
         call check_s(trim(pname(m))//' energy',wf,wf2)
      endif
      enddo
!
! current and charge filters
      filter_k = 0.5
      call rand_c(ecu)
      call put3(g_ecu,ecu)
      call mpfilter2(ecu,filter_k,kx,ky,nx,ny,kstrt,tt)
      call cgpu_mpfilter2(g_ecu,3,filter_k,g_kx,g_ky,nx,ny,kstrt,nye,kxp)
      call get3(ecu2,g_ecu)
      call cmp3('mpfilter2',ecu,ecu2)
      call rand_c2(gs)
      call gpu_copyin(g_g,gs,nbc(nye*kxp))
      call mpfilter2s(gs,filter_k,kx,ky,nx,ny,kstrt,tt)
      call cgpu_mpfilter2(g_g,1,filter_k,g_kx,g_ky,nx,ny,kstrt,nye,kxp)
      call gpu_copyout(gs2,g_g,nbc(nye*kxp))
      call check_c2('mpfilter2s',gs(1:ny,1:kxps),gs2(1:ny,1:kxps))
! external magnetic field
      call random_number(f)
      call gpu_copyin(g_f,f,nbr(ndim*nxe*nypmx))
      call mpbaddext2(f,nyp,tt,0.1,-0.2,0.3,nx)
      call cgpu_ppbaddext2(g_f,nyp,0.1,-0.2,0.3,nx,nxe,nypmx)
      call gpu_copyout(f2,g_f,nbr(ndim*nxe*nypmx))
      call check_r3('mpbaddext2',f,f2)

! ------------------------------------------------------------------
! 5. PML field solver (whole step), Poynting vector, laser antenna
! ------------------------------------------------------------------
      call gpu_malloc(g_ex,nbr(ndim*nxe*nypmx),irc)
      call gpu_malloc(g_bx,nbr(ndim*nxe*nypmx),irc)
      call gpu_malloc(g_px,nbr(ndim*nxe*nypmx),irc)
      bcx = 0; bcy = 0
      lpml = 4.0; ncond = 3.0
      do scheme = 0, 1
      do fdtd = 0, 2, 2
      dtp = 0.2
      call setup_pml(sigma,vpe,vpb,fdtd,vpec,vpbc,ax,ay,dtp,x,yp,delta, &
     &lpml,ncond,ci,nx,ny,nxe,nye,bcx,bcy,nyp,nypmx,kxp,nvp,kstrt)
      call GPU_PML_SETUP(sigma,vpe,vpb,vpec,vpbc,nx,ny,nxe,nye,nyp,nypmx&
     &,kxp,kyp,kstrt,nvp,noff,nyh,bcx,bcy,lpml,delta)
! initial fields
      call rand_c(ea); call rand_c(eb)
      call put3(g_ea,ea); call put3(g_eb,eb)
      call mpmaxwel2pml_init(vpe,vpb,vpec,vpbc,ea,eb,nye,kxp,nyh)
      call GPU_MPMAXWEL2PML_INIT(g_ea,g_eb,nye,kxp,nyh)
      wfd = 0.; wmd = 0.; wfd2 = 0.; wmd2 = 0.
! a few steps, with and without escaping energy
      do it = 1, 3
      call rand_c(ecu)
      call put3(g_ecu,ecu)
      wesx = real(it-2); wesy = real(3-it)
      call mpmaxwel2pml(scheme,ndim,nx,nxe,ny,nye,nyp,nypmx,  &
     &nxhy,nxyh,nyh,kxp,kyp,nvp,kstrt,noff,bcx,bcy,lpml,ax,ay,affp,ci,  &
     &dtp,kx,ky,x,yp,delta,sigma,ffc,ecu,nterf,ierr,mixup,wm,wf,tt,tfmov&
     &,tguard,tfft,vpe,vpb,fdtd,vpec,vpbc,sct,ea,eb,wesx,wesy,wfp,wmp,  &
     &wfd,wmd)
      call GPU_MPMAXWEL2PML(scheme,fdtd,g_ecu,g_ffc,g_kx,g_ky,g_ea,g_eb,&
     &ax,ay,affp,ci,dtp,wm2,wf2,wesx,wesy,wfp2,wmp2,wfd2,wmd2,tt,tguard,&
     &tfft)
      enddo
      call get3(ea2,g_ea); call get3(eb2,g_eb)
      call cmp3(pmlname('E'),ea,ea2)
      call cmp3(pmlname('B'),eb,eb2)
      call check_s(pmlname('energy E'),wf,wf2)
      call check_s(pmlname('energy B'),wm,wm2)
      call check_s(pmlname('E energy in layers'),wfp,wfp2)
      call check_s(pmlname('B energy in layers'),wmp,wmp2)
      call check_s(pmlname('E energy dumped'),wfd,wfd2)
      call check_s(pmlname('B energy dumped'),wmd,wmd2)
      deallocate(sigma,vpe,vpb,vpec,vpbc)
      enddo
      enddo
!
! Poynting vector
      do bcx = 0, 1
      bcy = 1 - bcx
      call random_number(f); call random_number(fb)
      call gpu_copyin(g_ex,f,nbr(ndim*nxe*nypmx))
      call gpu_copyin(g_bx,fb,nbr(ndim*nxe*nypmx))
      wpe = 0.; wpex = 0.1; wpey = 0.2
      wpe2 = 0.; wpex2 = 0.1; wpey2 = 0.2
      lpml = 4.0*delta(1)
      call UPDATE_POYNTING(ci,affp,dt,lpml,delta,x,yp,f,fb,bcx,bcy,nx,ny&
     &,nyp,nxe,nypmx,f2,wpe,wpex,wpey,tt)
      call GPU_UPDATE_POYNTING(ci,affp,dt,lpml,delta,g_ex,g_bx,bcx,bcy, &
     &nx,ny,nyp,nxe,noff,g_px,wpe2,wpex2,wpey2,tt)
      call gpu_copyout(cu2,g_px,nbr(ndim*nxe*nypmx))
      call check_r3('UPDATE_POYNTING vector',f2(:,1:nx,1:nyp),          &
     &cu2(:,1:nx,1:nyp))
      call check_s('UPDATE_POYNTING escaping energy x',wpex,wpex2)
      call check_s('UPDATE_POYNTING escaping energy y',wpey,wpey2)
      enddo
!
! laser antenna along x: plane wave (shape 0) and Gaussian beam (shape 1,
! focus 3 units beyond the antenna, off-axis to test the y profile)
      do ishape = 0, 1
      do bcx = 0, 1
      call random_number(f); call random_number(fb)
      call gpu_copyin(g_ex,f,nbr(ndim*nxe*nypmx))
      call gpu_copyin(g_bx,fb,nbr(ndim*nxe*nypmx))
      wl = 1.0; lp = .true.; lp2 = .true.; phtime = 3.3
      xf = 5.0; yf = 5.0
      if (ishape==1) then
         xf = real(int(4.0/delta(1))+4)*delta(1) + 3.0
         if (bcx==1) xf = delta(1) + 3.0
         yf = 0.4*real(ny)*delta(2)
      endif
      call LaunchLaser(f,fb,wl,x,yp,affp,delta,ci,dt,phtime,4.0,0.0,0.3,&
     &1.0,5.0,10.0,xf,yf,2.0,0.5,bcx,1,nx,nyp,nxe,nypmx,7,1,ishape,lp)
      call GPU_LAUNCHLASER(g_ex,g_bx,wl,affp,delta,ci,dt,phtime,4.0,0.3,&
     &1.0,5.0,2.0,0.5,bcx,1,nx,nyp,nxe,1,ishape,lp2,10.0,xf,yf,noff)
      call gpu_copyout(f2,g_ex,nbr(ndim*nxe*nypmx))
      if (ishape==0) then
         call check_r3('LaunchLaser current',f(:,:,1:nyp),f2(:,:,1:nyp))
      else
         call check_r3('LaunchLaser Gaussian current',f(:,:,1:nyp),     &
     &f2(:,:,1:nyp))
      endif
      call gpu_copyout(f2,g_bx,nbr(ndim*nxe*nypmx))
      call check_r3('LaunchLaser B guard cells',fb(:,:,1:nyp),          &
     &f2(:,:,1:nyp))
      enddo
      enddo
!
! ------------------------------------------------------------------
! 6. adiabatic electrons and the one-way boundary in x
! ------------------------------------------------------------------
! three steps with a density step to vacuum: Newton and CG iterations
      call gpu_copyin(g_kx,kx,nbr(nxe)); call gpu_copyin(g_ky,ky,nbr(nye))
      dt = 0.1
      call ae_init(0.02,-1.0,3.0,.false.,merge(3.0e-5,1.0e-6,            &
     &kind(1.0)==4),0.02,0.5,0.6,mixup,sct,kx,ky,nx,ny,nxe,nye,kxp,kyp,  &
     &kstrt,nvp,noff,nyp,nypmx)
      call GPU_AE_INIT(0.02,-1.0,3.0,.false.,merge(3.0e-5,1.0e-6,        &
     &kind(1.0)==4),0.02,0.5,0.6,g_kx,g_ky,nx,ny,nxe,nye,kxp,kyp,kstrt,  &
     &nvp,nyp,nypmx)
      q = 0.0
      do j = 1, nyp
         do i = 1, nx
            if ((i > nx/8) .and. (i <= 7*nx/8)) q(i,j) = 1.0 + 0.4*      &
     &      sin(6.2831853*real(i)/real(nx))*cos(6.2831853*               &
     &      real(j+noff)/real(ny))
         enddo
      enddo
      do it = 1, 3
      call smooth_c(ea); call smooth_c(eb)
      call put3(g_ea,ea); call put3(g_eb,eb)
      call gpu_copyin(g_f,q,nbr(nxe*nypmx))
      q2 = 0.0; cu = 0.0
      call gpu_zero(g_cu,nbr(ndim*nxe*nypmx))
      call gpu_zero(g_fb,nbr(nxe*nypmx))
      call ae_step(ea,eb,q,q2,cu,dt,tfft,tfmov,aeit)
      call GPU_AE_STEP(g_ea,g_eb,g_f,g_fb,g_cu,dt,tfft,tt,aeit2)
      call gpu_copyout(cu2,g_cu,nbr(ndim*nxe*nypmx))
! the solution is iterative: agreement to the solver tolerance; phi is
! defined up to a constant (neutral box)
      aetol = merge(3.0e-4,3.0e-6,kind(1.0)==4)
      call check_tol('adiabatic electron current',                       &
     &reshape(cu(:,1:nx,1:nyp),(/3*nx,nyp/)),                            &
     &reshape(cu2(:,1:nx,1:nyp),(/3*nx,nyp/)),aetol,.false.)
      call gpu_copyout(cu2(1,:,:),g_fb,nbr(nxe*nypmx))
      call check_tol('adiabatic electron density',q2(1:nx,1:nyp),        &
     &cu2(1,1:nx,1:nyp),aetol,.false.)
      call gpu_copyout(cu2(1,:,:),g_ae_phi,nbr(nxe*nypmx))
      call check_tol('adiabatic electron potential',ae_phi(1:nx,1:nyp),  &
     &cu2(1,1:nx,1:nyp),aetol,.true.)
      if (kstrt==1) write (*,*) '   Newton, CG iterations: CPU ', aeit,   &
     &', GPU ', aeit2
      enddo
! electrostatic version (upic-es) with its driver potential
      call gpu_copyin(g_f,q,nbr(nxe*nypmx))
      call ae_es_step(q,q2,0.01,6.2831853*2.0/(nx*delta(1)),cos(0.7),    &
     &sin(0.7),0.5*ny*delta(2),0.2*ny*delta(2),delta,tfft,tfmov,aeit,wf)
      call GPU_AE_ES_STEP(g_f,g_fb,0.01,6.2831853*2.0/(nx*delta(1)),     &
     &cos(0.7),sin(0.7),0.5*ny*delta(2),0.2*ny*delta(2),delta,noff,tfft, &
     &tt,aeit2,wf2)
      call gpu_copyout(cu2(1,:,:),g_fb,nbr(nxe*nypmx))
      call check_tol('ES adiabatic electron density',q2(1:nx,1:nyp),     &
     &cu2(1,1:nx,1:nyp),aetol,.false.)
      call report('ES electron free energy',abs(wf2-wf)/(1.0+abs(wf)),   &
     &abs(wf2-wf) <= 100.0*aetol*(1.0+abs(wf)))
! one-way boundary, spectral and FDTD transverse projection
      call oneway_setup(owx,x,dt,0.9,8.0*delta(1),nx,delta)
      call GPU_ONEWAY_SETUP(owx,nx,nxe,nye,nypmx,kxp)
      do fdtd = 0, 2, 2
      call smooth_c(ea); call smooth_c(eb)
      call put3(g_ea,ea); call put3(g_eb,eb)
      call oneway_apply(ea,eb,owx,0.9,fdtd,kx,ky,tt,ndim,nx,ny,nxe,nypmx,&
     &nyp,noff,kyp,kstrt,nvp,mixup,sct,tfft,tfmov,nterf,ierr)
      call GPU_ONEWAY_APPLY(g_ea,g_eb,0.9,fdtd,g_kx,g_ky,nx,ny,nxe,nye,  &
     &nyp,kxp,kyp,kstrt,nvp,tt,tfft)
      call get3(ea2,g_ea); call get3(eb2,g_eb)
      call cmp3('one-way boundary, E',ea,ea2)
      call cmp3('one-way boundary, B',eb,eb2)
      enddo
!
      call test_summary()
      call PPEXIT()
!
      contains
!
      function label(s,rel)
      character(len=*), intent(in) :: s
      integer, intent(in) :: rel
      character(len=80) :: label
      if (rel==1) then
         label = s//' (relativistic)'
      else
         label = s
      endif
      end function
!
      subroutine rand_c(a)
      complex, dimension(:,:,:), intent(out) :: a
      real, dimension(2,size(a,1),size(a,2),size(a,3)) :: r
      call random_number(r)
      a = cmplx(r(1,:,:,:)-0.5,r(2,:,:,:)-0.5)
      end subroutine
!
      subroutine rand_c2(a)
      complex, dimension(:,:), intent(out) :: a
      real, dimension(2,size(a,1),size(a,2)) :: r
      call random_number(r)
      a = cmplx(r(1,:,:)-0.5,r(2,:,:)-0.5)
      end subroutine
!
      subroutine put3(g,a)
      type(c_ptr), intent(in) :: g
      complex, dimension(:,:,:), intent(in) :: a
      call gpu_copyin(g,a,nbc(size(a)))
      end subroutine
!
      subroutine get3(a,g)
      complex, dimension(:,:,:), intent(out) :: a
      type(c_ptr), intent(in) :: g
      call gpu_copyout(a,g,nbc(size(a)))
      end subroutine
!
      subroutine put4(g,a)
      type(c_ptr), intent(in) :: g
      complex, dimension(:,:,:), intent(in) :: a
      call gpu_copyin(g,a,nbc(size(a)))
      end subroutine
!
      subroutine smooth_c(a)
! weak random fields without the k = 0 and Nyquist modes
      complex, dimension(:,:,:), intent(out) :: a
      call rand_c(a)
      a = 0.02*a
      a(:,1,:) = cmplx(0.,0.); a(:,nyh+1:nye,:) = cmplx(0.,0.)
      end subroutine
!
      subroutine check_tol(name,a,b,aetol,nomean)
! largest difference of a and b relative to the largest a, against aetol;
! nomean: without their global means
      character(len=*), intent(in) :: name
      real, dimension(:,:), intent(in) :: a, b
      real, intent(in) :: aetol
      logical, intent(in) :: nomean
      double precision, dimension(3) :: s, w
      real :: err
      s = 0.d0
      if (nomean) s = (/sum(dble(a)),sum(dble(b)),dble(size(a))/)
      call PPDSUM(s,w,3)
      if (nomean) s(1:2) = s(1:2)/s(3)
      err = real(maxval(abs((dble(a)-s(1))-(dble(b)-s(2)))))
      s(1) = maxval(abs(dble(a)-s(1)))
      call PPDMAX(s,w,1)
      err = err/real(s(1))
      call report(name,err,err <= aetol)
      end subroutine
!
      subroutine get4(a,g)
      complex, dimension(:,:,:), intent(out) :: a
      type(c_ptr), intent(in) :: g
      call gpu_copyout(a,g,nbc(size(a)))
      end subroutine
!
      subroutine cmp3(name,a,b)
      character(len=*), intent(in) :: name
      complex, dimension(:,:,:), intent(in) :: a, b
      call check_c3(name,a(:,1:ny,1:kxps),b(:,1:ny,1:kxps))
      end subroutine
!
      subroutine cmp4(name,a,b)
      character(len=*), intent(in) :: name
      complex, dimension(:,:,:), intent(in) :: a, b
      call check_c3(name,a(:,1:ny,1:kxps),b(:,1:ny,1:kxps))
      end subroutine
!
      function pmlname(what)
      character(len=*), intent(in) :: what
      character(len=48) :: pmlname
      character(len=8), dimension(2) :: sch = (/'Yee     ','implicit'/)
      character(len=8), dimension(2) :: op = (/'spectral','FDTD    '/)
      pmlname = 'PML '//trim(sch(scheme+1))//' '//trim(op(fdtd/2+1))//  &
     &' '//what
      end function
!
      function mname(m)
      integer, intent(in) :: m
      character(len=20) :: mname
      character(len=20), dimension(3) :: names = (/'MPPMAXWEL2      ',  &
     &'MPPMAXWEL2_PSATD','MPPMAXWEL2YEE   '/)
      mname = names(m)
      end function
!
      function pname(m)
      integer, intent(in) :: m
      character(len=24) :: pname
      character(len=24), dimension(4) :: names = (/                     &
     &'MPPMAXWELB2SPECTRALPML','MPPMAXWELE2SPECTRALPML',                &
     &'MPPMAXWELB2YEEPML     ','MPPMAXWELE2YEEPML     '/)
      pname = names(m)
      end function
!
      end program
