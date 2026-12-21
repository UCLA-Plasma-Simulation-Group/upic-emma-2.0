!> @file gpupml2.f90
!> @brief GPU versions of the field solver drivers of UPIC-EMMA: PML absorbing
!> layers (mpmaxwel2pml), the special-mode initialization of the FDTD/PSATD
!> solvers (mpmaxwel2_init), the Poynting vector (UPDATE_POYNTING) and the
!> laser antenna (LaunchLaser).
!> @details The drivers follow the CPU routines of modmpfieldpml2.f90,
!> diag.f90 and antenna.f90 call for call; the arithmetic is done by the
!> kernels of gpufield2.cu and gpupml2.cu.  Scalars (energies, flags) stay on
!> the host.
      module gpupml2
      use iso_c_binding
      use gpulib2_c
      use gpufield2_c
      use gpplib2
      implicit none
!
      private
      public :: GPU_PML_SETUP, GPU_MPMAXWEL2PML_INIT, GPU_MPMAXWEL2PML
      public :: GPU_MPMAXWEL2_INIT, GPU_UPDATE_POYNTING, GPU_LAUNCHLASER
      public :: cgpu_pml_init, cgpu_updatefields, cgpu_dumppml
      public :: cgpu_pml_energy, cgpu_poynting, cgpu_antenna_plane
      public :: cgpu_antenna_gauss
      public :: g_vpml_exyz, g_vpml_bxyz, g_vpml_ecorr, g_vpml_bcorr
!
      interface
         subroutine cgpu_pml_init(ve,vb,exyz,bxyz,nye,kxp)              &
     &bind(C,name='cgpu_pml_init')
         import :: c_ptr, c_int
         type(c_ptr), value :: ve, vb, exyz, bxyz
         integer(c_int), value :: nye, kxp
         end subroutine
!
         subroutine cgpu_updatefields(exyz,bxyz,ve,vb,nye,kxp)          &
     &bind(C,name='cgpu_updatefields')
         import :: c_ptr, c_int
         type(c_ptr), value :: exyz, bxyz, ve, vb
         integer(c_int), value :: nye, kxp
         end subroutine
!
         subroutine cgpu_dumppml(f,g,mode,dx,dy,sigma,dt,nx,nxe,nyp)    &
     &bind(C,name='cgpu_dumppml')
         import :: c_ptr, c_int, gp
         type(c_ptr), value :: f, g, sigma
         integer(c_int), value :: mode, dx, dy, nx, nxe, nyp
         real(gp), value :: dt
         end subroutine
!
         subroutine cgpu_pml_energy(sigma,vf,dx,dy,bcx,bcy,lpml,dt,dlx, &
     &dly,affp,noff,nx,ny,nyp,nxe,wpml,wdump)                           &
     &bind(C,name='cgpu_pml_energy')
         import :: c_ptr, c_int, gp
         type(c_ptr), value :: sigma, vf
         integer(c_int), value :: dx, dy, bcx, bcy, noff, nx, ny, nyp
         integer(c_int), value :: nxe
         real(gp), value :: lpml, dt, dlx, dly, affp
         real(gp) :: wpml, wdump
         end subroutine
!
         subroutine cgpu_poynting(fxyze,bxyze,pixyze,ci,affp,dt,lpml,dlx&
     &,dly,bcx,bcy,noff,nx,ny,nyp,nxe,wpescx,wpescy)                    &
     &bind(C,name='cgpu_poynting')
         import :: c_ptr, c_int, gp
         type(c_ptr), value :: fxyze, bxyze, pixyze
         real(gp), value :: ci, affp, dt, lpml, dlx, dly
         integer(c_int), value :: bcx, bcy, noff, nx, ny, nyp, nxe
         real(gp) :: wpescx, wpescy
         end subroutine
!
         subroutine cgpu_antenna_plane(cu,bxyze,propdir,ix,iy,dim1,dim2,&
     &v1,v2,nx,nxe,nyp) bind(C,name='cgpu_antenna_plane')
         import :: c_ptr, c_int, gp
         type(c_ptr), value :: cu, bxyze
         integer(c_int), value :: propdir, ix, iy, dim1, dim2, nx, nxe
         integer(c_int), value :: nyp
         real(gp), value :: v1, v2
         end subroutine
!
         subroutine cgpu_antenna_gauss(cu,bxyze,ix,dim1,dim2,v1,v2,phase,&
     &amp,w,kc,gouy,yfocal,dly,noff,nx,nxe,nyp)                          &
     &bind(C,name='cgpu_antenna_gauss')
         import :: c_ptr, c_int, gp
         type(c_ptr), value :: cu, bxyze
         integer(c_int), value :: ix, dim1, dim2, noff, nx, nxe, nyp
         real(gp), value :: v1, v2, phase, amp, w, kc, gouy, yfocal, dly
         end subroutine
      end interface
!
! geometry, set by GPU_PML_SETUP
      integer, save :: snx, sny, snxe, snye, snyp, snypmx, skxp, skyp
      integer, save :: skstrt, snvp, snoff, snyh, sbcx, sbcy
      real, save :: slpml
      real, dimension(2), save :: sdelta
! device arrays of the PML: conductivity sigma(2,nxe,nypmx), split fields
! in fourier space (4,nye,kxp) and real space (4,nxe,nypmx), special
! modes (4,4)
      type(c_ptr), save :: g_sigma = c_null_ptr
      type(c_ptr), save :: g_vpml_exyz = c_null_ptr
      type(c_ptr), save :: g_vpml_bxyz = c_null_ptr
      type(c_ptr), save :: g_vpml_bxyz_np1 = c_null_ptr
      type(c_ptr), save :: g_vpml_exyze = c_null_ptr
      type(c_ptr), save :: g_vpml_bxyze = c_null_ptr
      type(c_ptr), save :: g_vpml_bxyze_np1 = c_null_ptr
      type(c_ptr), save :: g_vpml_ecorr = c_null_ptr
      type(c_ptr), save :: g_vpml_bcorr = c_null_ptr
!
      contains
!
!-----------------------------------------------------------------------
      !> @brief Copies the PML set up on the host by setup_pml to the GPU.
      subroutine GPU_PML_SETUP(sigma,vpml_exyz,vpml_bxyz,vpml_exyz_corr, &
     &vpml_bxyz_corr,nx,ny,nxe,nye,nyp,nypmx,kxp,kyp,kstrt,nvp,noff,nyh,&
     &BCx,BCy,L_PML,delta)
      implicit none
      real, dimension(:,:,:), intent(in) :: sigma
      complex, dimension(:,:,:), intent(in) :: vpml_exyz, vpml_bxyz
      complex, dimension(:,:), intent(in) :: vpml_exyz_corr
      complex, dimension(:,:), intent(in) :: vpml_bxyz_corr
      integer, intent(in) :: nx, ny, nxe, nye, nyp, nypmx, kxp, kyp
      integer, intent(in) :: kstrt, nvp, noff, nyh, BCx, BCy
      real, intent(in) :: L_PML
      real, dimension(2), intent(in) :: delta
      integer :: irc
      snx = nx; sny = ny; snxe = nxe; snye = nye; snyp = nyp
      snypmx = nypmx; skxp = kxp; skyp = kyp; skstrt = kstrt; snvp = nvp
      snoff = noff; snyh = nyh; sbcx = BCx; sbcy = BCy; slpml = L_PML
      sdelta = delta
      irc = 0
      call gpu_malloc(g_sigma,nbr(2*nxe*nypmx),irc)
      call gpu_malloc(g_vpml_exyz,nbc(4*nye*kxp),irc)
      call gpu_malloc(g_vpml_bxyz,nbc(4*nye*kxp),irc)
      call gpu_malloc(g_vpml_bxyz_np1,nbc(4*nye*kxp),irc)
      call gpu_malloc(g_vpml_exyze,nbr(4*nxe*nypmx),irc)
      call gpu_malloc(g_vpml_bxyze,nbr(4*nxe*nypmx),irc)
      call gpu_malloc(g_vpml_bxyze_np1,nbr(4*nxe*nypmx),irc)
      call gpu_malloc(g_vpml_ecorr,nbc(16),irc)
      call gpu_malloc(g_vpml_bcorr,nbc(16),irc)
      if (irc /= 0) then
         write (*,*) 'GPU_PML_SETUP: GPU allocation error'
         stop
      endif
      call gpu_copyin(g_sigma,sigma,nbr(2*nxe*nypmx))
      call gpu_copyin(g_vpml_exyz,vpml_exyz,nbc(4*nye*kxp))
      call gpu_copyin(g_vpml_bxyz,vpml_bxyz,nbc(4*nye*kxp))
      call gpu_copyin(g_vpml_ecorr,vpml_exyz_corr,nbc(16))
      call gpu_copyin(g_vpml_bcorr,vpml_bxyz_corr,nbc(16))
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief GPU version of mpmaxwel2pml_init: split fields from exyz, bxyz.
      subroutine GPU_MPMAXWEL2PML_INIT(g_exyz,g_bxyz,nye,kxp,nyh)
      implicit none
      type(c_ptr), intent(in) :: g_exyz, g_bxyz
      integer, intent(in) :: nye, kxp, nyh
      complex, dimension(4,4) :: ce, cb
      complex, dimension(4) :: v1e, v1b, vqe, vqb
      integer :: q1, dim
      call cgpu_pml_init(g_vpml_exyz,g_vpml_bxyz,g_exyz,g_bxyz,nye,kxp)
      q1 = nyh + 1
! special modes from rows 1 and nyh+1 of the local column 1
      call gpu_copyout(v1e,g_vpml_exyz,nbc(4))
      call gpu_copyout(v1b,g_vpml_bxyz,nbc(4))
      call gpu_copyout_off(vqe,g_vpml_exyz,nbc(4*(q1-1)),nbc(4))
      call gpu_copyout_off(vqb,g_vpml_bxyz,nbc(4*(q1-1)),nbc(4))
      do dim = 1, 4
         ce(1,dim) = cmplx(real(v1e(dim)),0.0)
         cb(1,dim) = cmplx(real(v1b(dim)),0.0)
         ce(2,dim) = cmplx(aimag(v1e(dim)),0.0)
         cb(2,dim) = cmplx(aimag(v1b(dim)),0.0)
         ce(3,dim) = cmplx(real(vqe(dim)),0.0)
         cb(3,dim) = cmplx(real(vqb(dim)),0.0)
         ce(4,dim) = cmplx(aimag(vqe(dim)),0.0)
         cb(4,dim) = cmplx(aimag(vqb(dim)),0.0)
      enddo
      call gpu_copyin(g_vpml_ecorr,ce,nbc(16))
      call gpu_copyin(g_vpml_bcorr,cb,nbc(16))
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief GPU version of mpmaxwel2_init: special modes of exyz, bxyz for
      !> the FDTD and PSATD solvers, stored in g_ecorr(4,3), g_bcorr(4,3).
      subroutine GPU_MPMAXWEL2_INIT(g_exyz,g_bxyz,g_ecorr,g_bcorr,nyh)
      implicit none
      type(c_ptr), intent(in) :: g_exyz, g_bxyz, g_ecorr, g_bcorr
      integer, intent(in) :: nyh
      complex, dimension(4,3) :: ce, cb
      complex, dimension(3) :: v1e, v1b, vqe, vqb
      integer :: q1, dim
      q1 = nyh + 1
      call gpu_copyout(v1e,g_exyz,nbc(3))
      call gpu_copyout(v1b,g_bxyz,nbc(3))
      call gpu_copyout_off(vqe,g_exyz,nbc(3*(q1-1)),nbc(3))
      call gpu_copyout_off(vqb,g_bxyz,nbc(3*(q1-1)),nbc(3))
      do dim = 1, 3
         ce(1,dim) = cmplx(real(v1e(dim)),0.0)
         cb(1,dim) = cmplx(real(v1b(dim)),0.0)
         ce(2,dim) = cmplx(aimag(v1e(dim)),0.0)
         cb(2,dim) = cmplx(aimag(v1b(dim)),0.0)
         ce(3,dim) = cmplx(real(vqe(dim)),0.0)
         cb(3,dim) = cmplx(real(vqb(dim)),0.0)
         ce(4,dim) = cmplx(aimag(vqe(dim)),0.0)
         cb(4,dim) = cmplx(aimag(vqb(dim)),0.0)
      enddo
      call gpu_copyin(g_ecorr,ce,nbc(12))
      call gpu_copyin(g_bcorr,cb,nbc(12))
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief GPU version of mpmaxwel2pml: advances the fields with PML
      !> absorbing layers by one time step, scheme PML_scheme (1 = implicit,
      !> otherwise Yee), FDTD = 0 (spectral) or > 0 (finite difference).
      !> @details Energies as in the CPU code: wm, wf (fields), wfppml, wmppml
      !> (in the layers), wfpdump, wmpdump (accumulated dumped energy); wescx,
      !> wescy (escaping energies) are used as flags.
      subroutine GPU_MPMAXWEL2PML(pml_scheme,FDTD,g_cut,g_ffc,g_kx,g_ky, &
     &g_exyz,g_bxyz,ax,ay,affp,ci,dt,wm,wf,wescx,wescy,wfppml,wmppml,   &
     &wfpdump,wmpdump,tfield,tguard,tfft)
      implicit none
      integer, intent(in) :: pml_scheme, FDTD
      type(c_ptr), intent(in) :: g_cut, g_ffc, g_kx, g_ky, g_exyz, g_bxyz
      real, intent(in) :: ax, ay, affp, ci, dt, wescx, wescy
      real, intent(inout) :: wm, wf, wfppml, wmppml, wfpdump, wmpdump
      real, intent(inout) :: tfield, tguard
      real, dimension(2), intent(inout) :: tfft
      integer, parameter :: fully_implicit = 1
      integer :: nxh, idx, idy
      nxh = snx/2
      idx = 0; idy = 0
      if (wescx > 0.) idx = 1
      if (wescy > 0.) idy = 1
      if (pml_scheme==fully_implicit) then
         call maxwelb(wm,tfield)
         call fft(g_vpml_bxyze,g_vpml_bxyz,1,tfft)
         call GPU_WNCGUARD2(g_vpml_bxyze,snyp,snx,4,snxe,skstrt,snvp,   &
     &tguard)
         if ((wescx > 0.) .or. (wescy > 0.)) then
            call dump(g_vpml_bxyze,g_vpml_bxyze,0,tguard)
         endif
         call fft(g_vpml_bxyze,g_vpml_bxyz,-1,tfft)
         call maxwele(wf,tfield)
         call fft(g_vpml_exyze,g_vpml_exyz,1,tfft)
         call GPU_WNCGUARD2(g_vpml_exyze,snyp,snx,4,snxe,skstrt,snvp,   &
     &tguard)
         if ((wescx > 0.) .or. (wescy > 0.)) then
            call dump(g_vpml_exyze,g_vpml_exyze,0,tguard)
         endif
         call cgpu_pml_energy(g_sigma,g_vpml_exyze,idx,idy,sbcx,sbcy,    &
     &slpml,dt,sdelta(1),sdelta(2),affp,snoff,snx,sny,snyp,snxe,wfppml, &
     &wfpdump)
         call fft(g_vpml_exyze,g_vpml_exyz,-1,tfft)
         call maxwelb(wm,tfield)
         call gpu_copy_d2d(g_vpml_bxyz_np1,g_vpml_bxyz,nbc(4*snye*skxp))
         call fft(g_vpml_bxyze_np1,g_vpml_bxyz_np1,1,tfft)
         call GPU_WNCGUARD2(g_vpml_bxyze_np1,snyp,snx,4,snxe,skstrt,snvp&
     &,tguard)
         if ((wescx > 0.) .or. (wescy > 0.)) then
            call dump(g_vpml_bxyze_np1,g_vpml_bxyze_np1,0,tguard)
         endif
         call cgpu_pml_energy(g_sigma,g_vpml_bxyze_np1,idx,idy,sbcx,sbcy,&
     &slpml,dt,sdelta(1),sdelta(2),affp,snoff,snx,sny,snyp,snxe,wmppml, &
     &wmpdump)
         call fft(g_vpml_bxyze_np1,g_vpml_bxyz_np1,-1,tfft)
         call cgpu_updatefields(g_exyz,g_bxyz,g_vpml_exyz,              &
     &g_vpml_bxyz_np1,snye,skxp)
      else
! Yee scheme
         call maxwelb(wm,tfield)
         call fft(g_vpml_bxyze,g_vpml_bxyz,1,tfft)
         call GPU_WNCGUARD2(g_vpml_bxyze,snyp,snx,4,snxe,skstrt,snvp,   &
     &tguard)
         call fft(g_vpml_exyze,g_vpml_exyz,1,tfft)
         call GPU_WNCGUARD2(g_vpml_exyze,snyp,snx,4,snxe,skstrt,snvp,   &
     &tguard)
         if ((wescx > 0.) .or. (wescy > 0.)) then
            call dump(g_vpml_bxyze,g_vpml_exyze,1,tguard)
         endif
         call fft(g_vpml_bxyze,g_vpml_bxyz,-1,tfft)
         call fft(g_vpml_exyze,g_vpml_exyz,-1,tfft)
         call maxwele(wf,tfield)
         call fft(g_vpml_bxyze,g_vpml_bxyz,1,tfft)
         call GPU_WNCGUARD2(g_vpml_bxyze,snyp,snx,4,snxe,skstrt,snvp,   &
     &tguard)
         call fft(g_vpml_exyze,g_vpml_exyz,1,tfft)
         call GPU_WNCGUARD2(g_vpml_exyze,snyp,snx,4,snxe,skstrt,snvp,   &
     &tguard)
         if ((wescx > 0.) .or. (wescy > 0.)) then
            call dump(g_vpml_exyze,g_vpml_bxyze,1,tguard)
         endif
         call cgpu_pml_energy(g_sigma,g_vpml_exyze,idx,idy,sbcx,sbcy,    &
     &slpml,dt,sdelta(1),sdelta(2),affp,snoff,snx,sny,snyp,snxe,wfppml, &
     &wfpdump)
         call fft(g_vpml_bxyze,g_vpml_bxyz,-1,tfft)
         call fft(g_vpml_exyze,g_vpml_exyz,-1,tfft)
         call maxwelb(wm,tfield)
         call gpu_copy_d2d(g_vpml_bxyz_np1,g_vpml_bxyz,nbc(4*snye*skxp))
         call fft(g_vpml_bxyze_np1,g_vpml_bxyz_np1,1,tfft)
         call GPU_WNCGUARD2(g_vpml_bxyze_np1,snyp,snx,4,snxe,skstrt,snvp&
     &,tguard)
         if ((wescx > 0.) .or. (wescy > 0.)) then
            call dump(g_vpml_bxyze_np1,g_vpml_bxyze_np1,2,tguard)
         endif
         call cgpu_pml_energy(g_sigma,g_vpml_bxyze_np1,idx,idy,sbcx,sbcy,&
     &slpml,dt,sdelta(1),sdelta(2),affp,snoff,snx,sny,snyp,snxe,wmppml, &
     &wmpdump)
         call fft(g_vpml_bxyze_np1,g_vpml_bxyz_np1,-1,tfft)
         call cgpu_updatefields(g_exyz,g_bxyz,g_vpml_exyz,              &
     &g_vpml_bxyz_np1,snye,skxp)
      endif
!
      contains
!
      subroutine maxwelb(w,tf)
! mpmaxwelb2pml
      real, intent(inout) :: w, tf
      double precision :: dtime
      integer, dimension(4) :: itime
      call dtimer(dtime,itime,-1)
      if (FDTD > 0) then
         call cgpu_mppmaxwelb2yeepml(g_vpml_exyz,g_vpml_bxyz,           &
     &g_vpml_ecorr,g_vpml_bcorr,g_cut,g_ffc,affp,ci,dt,w,snx,sny,skstrt,&
     &snye,skxp,snyh,g_kx,g_ky,ax,ay)
      else
         call cgpu_mppmaxwelb2spectralpml(g_vpml_exyz,g_vpml_bxyz,g_cut,&
     &g_ffc,affp,ci,dt,w,snx,sny,skstrt,snye,skxp,snyh,g_kx,g_ky,ax,ay)
      endif
      call gpu_sync()
      call dtimer(dtime,itime,1)
      tf = tf + real(dtime)
      end subroutine
!
      subroutine maxwele(w,tf)
! mpmaxwele2pml
      real, intent(inout) :: w, tf
      double precision :: dtime
      integer, dimension(4) :: itime
      call dtimer(dtime,itime,-1)
      if (FDTD > 0) then
         call cgpu_mppmaxwele2yeepml(g_vpml_exyz,g_vpml_bxyz,           &
     &g_vpml_ecorr,g_vpml_bcorr,g_cut,g_ffc,affp,ci,dt,w,snx,sny,skstrt,&
     &snye,skxp,snyh,g_kx,g_ky,ax,ay)
      else
         call cgpu_mppmaxwele2spectralpml(g_vpml_exyz,g_vpml_bxyz,g_cut,&
     &g_ffc,affp,ci,dt,w,snx,sny,skstrt,snye,skxp,snyh,g_kx,g_ky,ax,ay)
      endif
      call gpu_sync()
      call dtimer(dtime,itime,1)
      tf = tf + real(dtime)
      end subroutine
!
      subroutine fft(g_f,g_g,isign,tf)
! wmpfft2rn of 4 component split fields
      type(c_ptr), intent(in) :: g_f, g_g
      integer, intent(in) :: isign
      real, dimension(2), intent(inout) :: tf
      call GPU_WFFT2RN(g_f,g_g,isign,4,snxe,nxh,sny,snye,skxp,skyp,      &
     &skstrt,snvp,tf)
      end subroutine
!
      subroutine dump(g_f,g_g,mode,tg)
! mpdumppml_implicit (mode 0), mpdumppml_yee (1), mpdumppml_yee2 (2)
      type(c_ptr), intent(in) :: g_f, g_g
      integer, intent(in) :: mode
      real, intent(inout) :: tg
      call cgpu_dumppml(g_f,g_g,mode,idx,idy,g_sigma,dt,snx,snxe,snyp)
      call GPU_WNCGUARD2(g_f,snyp,snx,4,snxe,skstrt,snvp,tg)
      if (mode==1) call GPU_WNCGUARD2(g_g,snyp,snx,4,snxe,skstrt,snvp,tg)
      end subroutine
!
      end subroutine GPU_MPMAXWEL2PML
!
!-----------------------------------------------------------------------
      !> @brief GPU version of UPDATE_POYNTING: Poynting vector pixyze and
      !> energy flux into the absorbing layers (wpescx, wpescy accumulate).
      subroutine GPU_UPDATE_POYNTING(ci,affp,dt,L_PML,delta,g_fxyze,     &
     &g_bxyze,BCx,BCy,nx,ny,nyp,nxe,noff,g_pixyze,wpesc,wpescx,wpescy,  &
     &tdiag)
      implicit none
      real, intent(in) :: ci, affp, dt, L_PML
      real, dimension(2), intent(in) :: delta
      type(c_ptr), intent(in) :: g_fxyze, g_bxyze, g_pixyze
      integer, intent(in) :: BCx, BCy, nx, ny, nyp, nxe, noff
      real, intent(inout) :: wpesc, wpescx, wpescy, tdiag
      double precision :: dtime
      integer, dimension(4) :: itime
      call dtimer(dtime,itime,-1)
      call cgpu_poynting(g_fxyze,g_bxyze,g_pixyze,ci,affp,dt,L_PML,     &
     &delta(1),delta(2),BCx,BCy,noff,nx,ny,nyp,nxe,wpescx,wpescy)
      wpesc = wpescx + wpescy
      call dtimer(dtime,itime,1)
      tdiag = tdiag + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief GPU version of LaunchLaser (plane wave, shape = 0, or Gaussian
      !> beam, shape = 1): adds the antenna current sheet to the current g_cu.
      !> @details Same arithmetic as LaunchPlaneAntenna_fst; for shape = 1 the
      !> rows get the amplitude and phase of GaussBeamAtAntenna (beam focused at
      !> xfocal, yfocal with intensity FWHM FWHMs; noff = first global row of
      !> this partition, for the y positions).  For propdir = 2
      !> the CPU routine uses an uninitialized phase phi; phi = 0 is used here.
      subroutine GPU_LAUNCHLASER(g_cu,g_bxyze,wl,affp,delta,ci,dt,phtime,&
     &L_PML,polardir,tlaunch,FWHMt,omega0,a0,BCx,BCy,nx,nyp,nxe,propdir,&
     &shape,laserpulse,FWHMs,xfocal,yfocal,noff)
      use antenna, only: GaussBeamAtAntenna
      implicit none
      real, intent(in) :: FWHMs, xfocal, yfocal
      integer, intent(in) :: noff
      type(c_ptr), intent(in) :: g_cu, g_bxyze
      real, intent(inout) :: wl
      real, intent(in) :: affp, ci, dt, phtime, L_PML, polardir, tlaunch
      real, intent(in) :: FWHMt, omega0, a0
      real, dimension(2), intent(in) :: delta
      integer, intent(in) :: BCx, BCy, nx, nyp, nxe, propdir, shape
      logical, intent(inout) :: laserpulse
! local data
      integer :: ix, iy, dim1, dim2
      real :: a, alpha, beta, phase, env, sin_phase, phi
      real :: gamp, gw, gkc, ggouy
      if ((shape /= 0) .and. (shape /= 1)) return
      alpha = sqrt(abs(polardir))
      beta  = sqrt(1. - abs(polardir))
      phase = omega0*(phtime-tlaunch)
      env = 0.0
      if ((phtime .gt. tlaunch).and. (phtime .lt. (tlaunch + FWHMt))) then
         env = sin(3.1415926*(phtime-tlaunch)/FWHMt)*                   &
     &sin(3.1415926*(phtime-tlaunch)/FWHMt)
      endif
      sin_phase = sin(phase)
      ix = 1; iy = 1
      if (propdir == 1) then
         if (BCx == 0) then
            ix = L_PML/delta(1)+5
         else
            ix = 2
         end if
         dim1 = 2
         dim2 = 3
         a = 2.0 * a0 * omega0 / (delta(1) * affp)
         if (shape == 1) then
! Gaussian beam: rows get amplitude and phase of GaussBeamAtAntenna
            call GaussBeamAtAntenna(omega0*ci,FWHMs,real(ix-1)*delta(1)- &
     &xfocal,gamp,gw,gkc,ggouy)
            call cgpu_antenna_gauss(g_cu,g_bxyze,ix,dim1,dim2,           &
     &env*a*alpha,env*a*beta,phase,gamp,gw,gkc,ggouy,yfocal,delta(2),   &
     &noff,nx,nxe,nyp)
         else
         call cgpu_antenna_plane(g_cu,g_bxyze,1,ix,iy,dim1,dim2,         &
     &env*a*alpha*sin_phase,env*a*beta*sin_phase,nx,nxe,nyp)
         end if
      else if (propdir == 2) then
         if (BCy == 0) then
            iy = L_PML/delta(2)+1
         else
            iy = 2
         end if
         dim1 = 3
         dim2 = 1
         phi = 0.0
         call cgpu_antenna_plane(g_cu,g_bxyze,2,ix,iy,dim1,dim2,         &
     &a0*omega0*alpha*sin(phi),a0*omega0*beta*sin(phi),nx,nxe,nyp)
      else
         call cgpu_antenna_plane(g_cu,g_bxyze,0,ix,iy,1,1,0.0,0.0,nx,&
     &nxe,nyp)
      end if
      if (phtime >= (tlaunch + 2.*FWHMt)) then
         laserpulse = .false.
         wl = 0.
      endif
      end subroutine
!
      end module gpupml2
