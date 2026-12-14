!> @file modmpfield2.f90
!> @brief Fortran 90 wrappers (module modmpfield2) for the field solvers of libmpfield2.f.

!-----------------------------------------------------------------------
!
      !> @brief Fortran90 wrappers to 2d MPI/OpenMP PIC library libmpfield2.f
      !> mppois2_init calculates table needed by 2d poisson solver calls MPPOIS22
      !> mppois2 solves 2d or 2-1/2d poisson's equation for smoothed electric field
      !> calls MPPOIS22 or MPPOIS23 mpcuperp2 calculates the transverse current in
      !> fourier space calls MPPCUPERP2 mpibpois2 solves 2-1/2d poisson's equation for
      !> unsmoothed magnetic field calls MIPPBPOISP23 mpmaxwel2 solves 2-1/2d maxwell's
      !> equation for unsmoothed transverse electric and magnetic fields calls
      !> MPPMAXWEL2 mpemfield2 adds and smooths or copies and smooths complex vector
      !> fields in fourier space calls MPPEMFIELD2 mpbaddext2 adds constant to magnetic
      !> field for 2-1/2d code calls PPBADDEXT2 mpaddvrfield2 calculates a = b + c
      !> calls PPADDVRFIELD2 mpbbpois2 solves 2-1/2d poisson's equation in fourier
      !> space for smoothed magnetic field calls MPPBBPOISP23 mpdcuperp2 calculates
      !> transverse part of the derivative of the current density from the momentum
      !> flux calls MPPDCUPERP23 mpadcuperp2 calculates transverse part of the
      !> derivative of the current density from the momentum flux and acceleration
      !> density calls MPPADCUPERP23 mpepois2_init calculates table needed by 2-1/2d
      !> poisson solver for transverse electric field calls MPPEPOISP23 mpepois2 solves
      !> 2-1/2d poisson's equation for smoothed transverse electric field calls
      !> MPPEPOISP23 mppot2 solves 2d poisson's equation for potential calls MPPOTP2
      !> mpelfield2 solves 2d or 2-1/2d poisson's equation for unsmoothed longitudinal
      !> electric field calls MPPELFIELD22 or MPPELFIELD23 mpdivf2 calculates the
      !> divergence in fourier space calls MPPDIVF2 mpgradf2 calculates the gradient in
      !> fourier space calls MPPGRADF2 mpcurlf2 calculates the curl in fourier space
      !> calls MPPCURLF2 mpavpot2 calculates 2-1/2d vector potential from magnetic
      !> field calls MPPAVPOT23 mpavrpot2 solves 2-1/2d poisson's equation for the
      !> radiative part of the vector potential calls MPPAVRPOT23 mpapot2 solves 2-1/2d
      !> poisson's equation for vector potential calls MPPAPOTP23 mpetfield2 solves
      !> 2-1/2d poisson's equation for unsmoothed transverse electric field calls
      !> MPPETFIELD23 mpsmooth2 provides a 2d scalar smoothing function calls
      !> MPPSMOOTH2 mpsmooth23 provides a 2d vector smoothing function calls
      !> MPPSMOOTH23 mprdmodes2 extracts and stores lowest order scalar modes to
      !> unpacked array calls PPRDMODES2 mpwrmodes2 reads and copies lowest order
      !> scalar modes to packed array, writing zeroes to high order modes calls
      !> PPWRMODES2 mprdvmodes2 extracts and stores lowest order vector modes to
      !> unpacked array calls PPRDVMODES2 mpwrvmodes2 reads and copies lowest order
      !> vector modes to packed array writing zeroes to high order modes calls
      !> PPWRVMODES2
      !>
      !> @author Viktor k. decyk, ucla
      module modmpfield2
!
! Fortran90 wrappers to 2d MPI/OpenMP PIC library libmpfield2.f
! mppois2_init calculates table needed by 2d poisson solver
!              calls MPPOIS22
! mppois2 solves 2d or 2-1/2d poisson's equation for smoothed electric
!         field
!         calls MPPOIS22 or MPPOIS23
! mpcuperp2 calculates the transverse current in fourier space
!           calls MPPCUPERP2
! mpibpois2 solves 2-1/2d poisson's equation for unsmoothed magnetic
!           field
!           calls MIPPBPOISP23
! mpmaxwel2 solves 2-1/2d maxwell's equation for unsmoothed transverse
!           electric and magnetic fields
!           calls MPPMAXWEL2
! mpemfield2 adds and smooths or copies and smooths complex vector
!            fields in fourier space
!            calls MPPEMFIELD2
! mpbaddext2 adds constant to magnetic field for 2-1/2d code
!            calls PPBADDEXT2
! mpaddvrfield2 calculates a = b + c
!               calls PPADDVRFIELD2
! mpbbpois2 solves 2-1/2d poisson's equation in fourier space for
!           smoothed magnetic field
!           calls MPPBBPOISP23
! mpdcuperp2 calculates transverse part of the derivative of the current
!            density from the momentum flux
!            calls MPPDCUPERP23
! mpadcuperp2 calculates transverse part of the derivative of the
!             current density from the momentum flux and acceleration
!             density
!             calls MPPADCUPERP23
! mpepois2_init calculates table needed by 2-1/2d poisson solver for
!               transverse electric field
!               calls MPPEPOISP23
! mpepois2 solves 2-1/2d poisson's equation for smoothed transverse
!          electric field
!          calls MPPEPOISP23
! mppot2 solves 2d poisson's equation for potential
!        calls MPPOTP2
! mpelfield2 solves 2d or 2-1/2d poisson's equation for unsmoothed
!            longitudinal electric field
!            calls MPPELFIELD22 or MPPELFIELD23
! mpdivf2 calculates the divergence in fourier space
!         calls MPPDIVF2
! mpgradf2 calculates the gradient in fourier space
!          calls MPPGRADF2
! mpcurlf2 calculates the curl in fourier space
!          calls MPPCURLF2
! mpavpot2 calculates 2-1/2d vector potential from magnetic field
!          calls MPPAVPOT23
! mpavrpot2 solves 2-1/2d poisson's equation for the radiative part of
!           the vector potential
!           calls MPPAVRPOT23
! mpapot2 solves 2-1/2d poisson's equation for vector potential
!         calls MPPAPOTP23
! mpetfield2 solves 2-1/2d poisson's equation for unsmoothed transverse
!            electric field
!            calls MPPETFIELD23
! mpsmooth2 provides a 2d scalar smoothing function
!           calls MPPSMOOTH2
! mpsmooth23 provides a 2d vector smoothing function
!            calls MPPSMOOTH23
! mprdmodes2 extracts and stores lowest order scalar modes to unpacked
!            array
!            calls PPRDMODES2
! mpwrmodes2 reads and copies lowest order scalar modes to packed array,
!            writing zeroes to high order modes
!            calls PPWRMODES2
! mprdvmodes2 extracts and stores lowest order vector modes to unpacked
!             array
!             calls PPRDVMODES2
! mpwrvmodes2 reads and copies lowest order vector modes to packed array
!             writing zeroes to high order modes
!             calls PPWRVMODES2
! written by viktor k. decyk, ucla
! copyright 2016, regents of the university of california
! update: february 12, 2016
!
      use libmpfield2_h
      implicit none
!
      contains
!
!-----------------------------------------------------------------------
!      subroutine mppois2_init(ffc,ax,ay,affp,nx,ny,kstrt)                     ! M. Touati
      !> @brief Calculates table needed by 2d poisson solver
      !>
      !> @param[in,out] ffc form factor array: real part = potential Green's function
      !>        g(k), imaginary part = particle shape factor s(k)
      !> @param[in] ax half-width of the Gaussian particle shape in x (smoothing
      !>        length)
      !> @param[in] ay half-width of the Gaussian particle shape in y (smoothing
      !>        length)
      !> @param[in] affp normalization constant of the field solvers (cell area /
      !>        (macro particles per cell * den_me))
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      !> @param[in] kx kx(i) = 2*pi*(i-1)/(nx*delta(1)), wavenumbers in x
      !> @param[in] ky ky(j) = 2*pi*(j-1)/(ny*delta(2)), wavenumbers in y
      subroutine mppois2_init(ffc,ax,ay,affp,nx,ny,kstrt,kx,ky)                ! M. Touati
! calculates table needed by 2d poisson solver
      implicit none
      integer, intent(in) :: nx, ny, kstrt
      real, intent(in) :: ax, ay, affp
      real, dimension(:), intent(in) :: kx, ky                                 ! M. Touati 
      complex, dimension(:,:), intent(inout) :: ffc
! local data
      integer :: isign = 0
      integer :: nyv, nyhd, kxp
      real :: we
      complex, dimension(1,1)  :: q
      complex, dimension(2,1,1) :: fxy
      nyv = size(q,1)
      nyhd = size(ffc,1); kxp = size(ffc,2)
!      call MPPOIS22(q,fxy,isign,ffc,ax,ay,affp,we,nx,ny,kstrt,nyv,kxp,  &
!     &nyhd)                                                                   ! M. Touati
      call MPPOIS22(q,fxy,isign,ffc,ax,ay,affp,we,nx,ny,kstrt,nyv,kxp,  &
     &nyhd,kx,ky)                                                              ! M. Touati
      end subroutine
!
!-----------------------------------------------------------------------
!      subroutine mppois2(q,fxy,ffc,we,tfield,nx,ny,kstrt)                     ! M. Touati
      !> @brief Solves 2d or 2-1/2d poisson's equation for smoothed electric field
      !>
      !> @param[in] q charge density with guard cells, q(nxe,nypmx)
      !> @param[in,out] fxy electric field (force/charge), fxy(1:3,...) = x, y, z
      !>        components
      !> @param[in,out] ffc form factor array: real part = potential Green's function
      !>        g(k), imaginary part = particle shape factor s(k)
      !> @param[in,out] we electrostatic field energy
      !> @param[in,out] tfield accumulated time spent in the field solver
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      !> @param[in] kx kx(i) = 2*pi*(i-1)/(nx*delta(1)), wavenumbers in x
      !> @param[in] ky ky(j) = 2*pi*(j-1)/(ny*delta(2)), wavenumbers in y
      subroutine mppois2(q,fxy,ffc,we,tfield,nx,ny,kstrt,kx,ky)                ! M. Touati
! solves 2d or 2-1/2d poisson's equation for smoothed electric field
      implicit none
      integer, intent(in) :: nx, ny, kstrt
      real, intent(inout) :: we, tfield
      real, dimension(:), intent(in) :: kx,ky                                  ! M. Touati
      complex, dimension(:,:), intent(in)  :: q
      complex, dimension(:,:,:), intent(inout) :: fxy
      complex, dimension(:,:), intent(inout) :: ffc
! local data
      integer :: isign = -1
      integer :: nyv, kxp, ndim, nyhd
      real :: ax, ay, affp
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      nyv = size(q,1); kxp = size(q,2)
      ndim = size(fxy,1); nyhd = size(ffc,1)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      select case(ndim)
      case (2)
!         call MPPOIS22(q,fxy,isign,ffc,ax,ay,affp,we,nx,ny,kstrt,nyv,kxp&
!     &,nyhd)                                                                  ! M. Touati
         call MPPOIS22(q,fxy,isign,ffc,ax,ay,affp,we,nx,ny,kstrt,nyv,kxp&
     &,nyhd,kx,ky)                                                             ! M. Touati
      case (3)
!         call MPPOIS23(q,fxy,isign,ffc,ax,ay,affp,we,nx,ny,kstrt,nyv,kxp&
!     &,nyhd)                                                                  ! M. Touati
         call MPPOIS23(q,fxy,isign,ffc,ax,ay,affp,we,nx,ny,kstrt,nyv,kxp&
     &,nyhd,kx,ky)                                                             ! M. Touati
      case default
         write (*,*) 'mppois2: unsupported dimension ndim = ' , ndim
      end select
! record time
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
!      subroutine mpcuperp2(cu,tfield,nx,ny,kstrt)                             ! M. Touati
      !> @brief Calculates the transverse current in fourier space
      !>
      !> @param[in,out] cu current density, cu(1:3,...) = x, y, z components
      !> @param[in] FDTD Maxwell solver: 0 = spectral (pseudo-spectral), N \> 0 =
      !>        emulate an N-th order finite-difference (Yee) scheme
      !> @param[in,out] tfield accumulated time spent in the field solver
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      !> @param[in] kx kx(i) = 2*pi*(i-1)/(nx*delta(1)), wavenumbers in x
      !> @param[in] ky ky(j) = 2*pi*(j-1)/(ny*delta(2)), wavenumbers in y
      subroutine mpcuperp2(cu,FDTD,tfield,nx,ny,kstrt,kx,ky)                   ! M. Touati
! calculates the transverse current in fourier space
      implicit none
      integer, intent(in) :: nx, ny, kstrt, FDTD
      real, intent(inout) :: tfield
      complex, dimension(:,:,:), intent(inout) :: cu
      real, dimension(:), intent(in) :: kx, ky                                 ! M. Touati
! local data
      integer :: nyv, kxp
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      nyv = size(cu,2); kxp = size(cu,3)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
!      call MPPCUPERP2(cu,nx,ny,kstrt,nyv,kxp)                                 ! M. Touati
	  if (FDTD==0) then
      	call MPPCUPERP2(cu,nx,ny,kstrt,nyv,kxp,kx,ky)                          ! M. Touati
      else
      	call MPPCUPERP2YEE(cu,nx,ny,kstrt,nyv,kxp,kx,ky)                       ! M. Touati      
      end if
! record time
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
!      subroutine mpibpois2(cu,bxy,ffc,ci,wm,tfield,nx,ny,kstrt)               ! M. Touati
      !> @brief Solves 2-1/2d poisson's equation for unsmoothed magnetic field
      !>
      !> @param[in] cu current density, cu(1:3,...) = x, y, z components
      !> @param[in,out] bxy magnetic field, bxy(1:3,...) = x, y, z components
      !> @param[in] ffc form factor array: real part = potential Green's function g(k),
      !>        imaginary part = particle shape factor s(k)
      !> @param[in] ci reciprocal of the speed of light, 1/c
      !> @param[in,out] wm magnetic field energy
      !> @param[in,out] tfield accumulated time spent in the field solver
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      !> @param[in] kx kx(i) = 2*pi*(i-1)/(nx*delta(1)), wavenumbers in x
      !> @param[in] ky ky(j) = 2*pi*(j-1)/(ny*delta(2)), wavenumbers in y
      subroutine mpibpois2(cu,bxy,ffc,ci,wm,tfield,nx,ny,kstrt,kx,ky)          ! M. Touati
! solves 2-1/2d poisson's equation for unsmoothed magnetic field
      implicit none
      integer, intent(in) :: nx, ny, kstrt
      real, intent(in) :: ci
      real, intent(inout) :: wm, tfield
      complex, dimension(:,:,:), intent(in) :: cu
      complex, dimension(:,:,:), intent(inout) :: bxy
      complex, dimension(:,:), intent(in) :: ffc
      real, dimension(:), intent(in) :: kx,ky                                  ! M. Touati
! local data
      integer :: nyv, kxp, nyhd
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      nyv = size(cu,2); kxp = size(cu,3)
      nyhd = size(ffc,1)
! initialize timer
      call dtimer(dtime,itime,-1)      
! call low level procedure
!      call MIPPBPOISP23(cu,bxy,ffc,ci,wm,nx,ny,kstrt,nyv,kxp,  &
!     &nyhd)                                                                   ! M. Touati
      call MIPPBPOISP23(cu,bxy,ffc,ci,wm,nx,ny,kstrt,nyv,kxp,  &
     &nyhd,kx,ky)                                                              ! M. Touati
! record time
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime)
      end subroutine
!
      !> @brief Initialize the 4 particular modes : kx = 0 and ky = 0
      !>
      !> @param[in] exyz transverse electric field in Fourier space, exyz(1:3,nye,kxp)
      !> @param[in] bxyz magnetic field in Fourier space, bxyz(1:3,nye,kxp)
      !> @param[out] exyz_corr Fourier modes (kx,ky) = (0,0), (pi/dx,0), (0,pi/dy),
      !>        (pi/dx,pi/dy) of the transverse electric field, stored separately
      !> @param[out] bxyz_corr Fourier modes (kx,ky) = (0,0), (pi/dx,0), (0,pi/dy),
      !>        (pi/dx,pi/dy) of the magnetic field, stored separately
      !> @param[in] nye first dimension of Fourier-space field arrays, ny + 2
      !> @param[in] kxp number of complex grid points in x in each Fourier-space
      !>        partition, (nx/2 - 1)/nvp + 1
      !> @param[in] nyh ny/2 (at least 1)
      subroutine mpmaxwel2_init(exyz,bxyz,exyz_corr,bxyz_corr,nye,kxp,nyh)
! This subroutine initialize the 4 particular modes : kx = 0     and ky = 0
!                                                     kx = pi/dx and ky = 0
!                                                     kx = 0     and ky = pi/dy
!                                                     kx = pi/dx and ky = pi/dy
		implicit none
! input
		integer, intent(in)                        :: nye, kxp, nyh
		complex, dimension(3,nye,kxp), intent(in)  :: exyz, bxyz
! output 
		complex, dimension(4,3), intent(out)       :: exyz_corr, bxyz_corr
! locals
		integer :: q1, dim
!
		q1 = nyh + 1
		do dim = 1,3,1
			! mode (kx,ky) = (0,0) :
			exyz_corr(1,dim) = cmplx(real(exyz(dim,1,1)),0.0)
			bxyz_corr(1,dim) = cmplx(real(bxyz(dim,1,1)),0.0)
			! mode (kx,ky) = (pi/delta_x,0) :
			exyz_corr(2,dim) = cmplx(aimag(exyz(dim,1,1)),0.0)
			bxyz_corr(2,dim) = cmplx(aimag(bxyz(dim,1,1)),0.0)
			! mode (kx,ky) = (0,pi/delta_y) :
			exyz_corr(3,dim) = cmplx(real(exyz(dim,q1,1)),0.0)
			bxyz_corr(3,dim) = cmplx(real(bxyz(dim,q1,1)),0.0)
			! mode (kx,ky) = (pi/delta_x,pi/delta_y) :
			exyz_corr(4,dim) = cmplx(aimag(exyz(dim,q1,1)),0.0)
			bxyz_corr(4,dim) = cmplx(aimag(bxyz(dim,q1,1)),0.0)
		end do
    end subroutine mpmaxwel2_init
!
!-----------------------------------------------------------------------
!      subroutine mpmaxwel2(exy,bxy,cu,ffc,affp,ci,dt,wf,wm,tfield,nx,ny,&
!     &kstrt)                                                                  ! M. Touati
!23456789*123456789*123456789*123456789*123456789*123456789*123456789*123456
      !> @brief Solves 2-1/2d maxwell's equation for unsmoothed transverse electric and
      !> magnetic fields
      !>
      !> @param[in,out] exy transverse electric field in Fourier space, exy(1:3,ky,kx)
      !> @param[in,out] bxy magnetic field, bxy(1:3,...) = x, y, z components
      !> @param[in] FDTD Maxwell solver: 0 = spectral (pseudo-spectral), N \> 0 =
      !>        emulate an N-th order finite-difference (Yee) scheme
      !> @param[in,out] exy_corr Fourier modes (kx,ky) = (0,0), (pi/dx,0), (0,pi/dy),
      !>        (pi/dx,pi/dy) of the transverse electric field, stored separately:
      !>        exy_corr(1:4,1:3)
      !> @param[in,out] bxy_corr Fourier modes (kx,ky) = (0,0), (pi/dx,0), (0,pi/dy),
      !>        (pi/dx,pi/dy) of the magnetic field, stored separately: bxy_corr(1:4,1:3)
      !> @param[in] cu current density, cu(1:3,...) = x, y, z components
      !> @param[in] ffc form factor array: real part = potential Green's function g(k),
      !>        imaginary part = particle shape factor s(k)
      !> @param[in] affp normalization constant of the field solvers (cell area /
      !>        (macro particles per cell * den_me))
      !> @param[in] ci reciprocal of the speed of light, 1/c
      !> @param[in] dt time step
      !> @param[in,out] wf transverse electric field energy
      !> @param[in,out] wm magnetic field energy
      !> @param[in,out] tfield accumulated time spent in the field solver
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      !> @param[in] kx kx(i) = 2*pi*(i-1)/(nx*delta(1)), wavenumbers in x
      !> @param[in] ky ky(j) = 2*pi*(j-1)/(ny*delta(2)), wavenumbers in y
      !> @param[in] ax half-width of the Gaussian particle shape in x (smoothing
      !>        length)
      !> @param[in] ay half-width of the Gaussian particle shape in y (smoothing
      !>        length)
      !> @param[in] psatd optional; .true. calls MPPMAXWEL2_PSATD (exact vacuum
      !>        dispersion) instead of MPPMAXWEL2 when FDTD = 0
      subroutine mpmaxwel2(exy,bxy,FDTD,exy_corr,bxy_corr,cu,ffc,       &
     &                  affp,ci,dt,wf,wm,tfield,nx,ny,kstrt,kx,ky,ax,ay,psatd) ! M. Touati
! solves 2-1/2d maxwell's equation for unsmoothed transverse electric
! and magnetic fields
      implicit none
      integer, intent(in)                      :: nx, ny, kstrt, FDTD
      real, intent(in)                         :: affp, ci, dt, ax, ay
      real, intent(inout)                      :: wf, wm, tfield
      complex, dimension(:,:,:), intent(inout) :: exy, bxy
      complex, dimension(:,:), intent(inout)   :: exy_corr, bxy_corr
      complex, dimension(:,:,:), intent(in)    :: cu
      complex, dimension(:,:), intent(in)      :: ffc
      real, dimension(:), intent(in)           :: kx, ky                       
      logical, intent(in), optional            :: psatd
! local data
      integer :: nyv, kxp, nyhd
      logical :: use_psatd
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      nyv = size(cu,2); kxp = size(cu,3)
      nyhd = size(ffc,1)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
!      call MPPMAXWEL2(exy,bxy,cu,ffc,affp,ci,dt,wf,wm,nx,ny,kstrt,nyv,   &
!     &kxp,nyhd)                                                               
      use_psatd = .false.
      if (present(psatd)) use_psatd = psatd
	  if ((FDTD == 0) .and. (.not. use_psatd)) then
! old leap-frog
!23456789*123456789*123456789*123456789*123456789*123456789*123456789*123456
       call MPPMAXWEL2(exy, bxy, exy_corr, bxy_corr, cu, ffc,             &
     &      affp,ci,                                                      &
      &     dt,wf,wm,nx,ny,kstrt,nyv,kxp,nyhd,kx,ky,ax,ay)      
      else if (FDTD == 0) then
! leap-frog with exact vacuum dispersion (PSATD-like)
       call MPPMAXWEL2_PSATD(exy,bxy,exy_corr,bxy_corr,cu,ffc,            &
     &      affp,ci,dt,wf,wm,nx,ny,kstrt,nyv,kxp,nyhd,kx,ky,ax,ay)
      else if (FDTD > 0) then
! old leap-frog in time, center difference in space
      call MPPMAXWEL2YEE(exy,bxy,exy_corr,bxy_corr,cu,ffc,               &
                   affp,ci,dt,wf,wm,nx,ny,kstrt,nyv,kxp,nyhd,kx,ky,ax,ay)     
! new PSATD
!     call MPPMAXWEL2YEE_PSATD(exy,bxy,exy_corr,bxy_corr,cu,ffc,          &
!                  affp,ci,dt,wf,wm,nx,ny,kstrt,nyv,kxp,nyhd,kx,ky,ax,ay)     
      else
      	  write(*,*) 'FDTD < 0 not supported'
      	  stop
      end if
! record time
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Low-pass filter of a complex vector field in Fourier space, used on
      !> the current (and, through mpfilter2s, on the charge) to damp the numerical
      !> Cherenkov instability of relativistic beams.
      !>
      !> @details Multiplies every Fourier mode by
      !> f(kx,ky) = exp(-(kx/kcx)**8) * exp(-(ky/kcy)**8), with
      !> kcx = filter_k*kx(nx/2+1) and kcy = filter_k*ky(ny/2+1), so modes below
      !> about 0.8*filter_k of the Nyquist wavenumber are kept to better than 1%
      !> and the highest modes are removed.  The packed kx = 0 / kx = nx/2 column
      !> (first column of MPI rank 1) is handled mode by mode.  Added December 2026.
      !>
      !> @param[in,out] cu complex field in Fourier space, cu(n,nye,kxp), any n
      !> @param[in] filter_k cut-off as a fraction of the Nyquist wavenumber; \<= 0
      !>        returns without filtering
      !> @param[in] kx kx(i) = 2*pi*(i-1)/(nx*delta(1)), wavenumbers in x
      !> @param[in] ky ky(j) = 2*pi*(j-1)/(ny*delta(2)), wavenumbers in y
      !> @param[in] nx number of grid points (cells) in x
      !> @param[in] ny number of grid points (cells) in y
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      !> @param[in,out] tfield accumulated time spent in the field solver
      subroutine mpfilter2(cu,filter_k,kx,ky,nx,ny,kstrt,tfield)
      implicit none
      integer, intent(in) :: nx, ny, kstrt
      real, intent(in) :: filter_k
      real, intent(inout) :: tfield
      complex, dimension(:,:,:), intent(inout) :: cu
      real, dimension(:), intent(in) :: kx, ky
! local data
      integer :: kxp, nxh, nyh, ny2, joff, kxps, j, k, k1, i
      real :: kcx, kcy, fx, fxn, fyk
      integer, dimension(4) :: itime
      double precision :: dtime
      if (filter_k <= 0.) return
      call dtimer(dtime,itime,-1)
      kxp = size(cu,3)
      nxh = nx/2
      nyh = max(1,ny/2)
      ny2 = ny + 2
      joff = kxp*(kstrt - 1)
      kxps = min(kxp,max(0,nxh-joff))
      kcx = filter_k*kx(nxh+1)
      kcy = filter_k*ky(nyh+1)
      fxn = exp(-(kx(nxh+1)/kcx)**8)
!$OMP PARALLEL DO PRIVATE(j,k,k1,i,fx,fyk)
      do j = 1, kxps
         if ((j+joff) > 1) then
! ordinary column: kx = kx(j+joff), ky >= 0 in rows 1..nyh+1, ky < 0 in rows ny2-k
            fx = exp(-(kx(j+joff)/kcx)**8)
            do k = 1, nyh+1
               fyk = fx*exp(-(ky(k)/kcy)**8)
               cu(:,k,j) = fyk*cu(:,k,j)
               if ((k > 1) .and. (k <= nyh)) then
                  k1 = ny2 - k
                  cu(:,k1,j) = fyk*cu(:,k1,j)
               endif
            enddo
         else
! packed column: rows 2..nyh hold kx = 0, rows ny2-k hold kx = nx/2;
! rows 1 and nyh+1 hold kx = 0 in the real part and kx = nx/2 in the imaginary part
            do k = 2, nyh
               k1 = ny2 - k
               fyk = exp(-(ky(k)/kcy)**8)
               cu(:,k,j) = fyk*cu(:,k,j)
               cu(:,k1,j) = fxn*fyk*cu(:,k1,j)
            enddo
            do i = 1, size(cu,1)
               cu(i,1,j) = cmplx(real(cu(i,1,j)),fxn*aimag(cu(i,1,j)))
            enddo
            if (ny > 1) then
               fyk = exp(-(ky(nyh+1)/kcy)**8)
               do i = 1, size(cu,1)
                  cu(i,nyh+1,j) = cmplx(fyk*real(cu(i,nyh+1,j)),           &
     &                                  fxn*fyk*aimag(cu(i,nyh+1,j)))
               enddo
            endif
         endif
      enddo
!$OMP END PARALLEL DO
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Same low-pass filter as mpfilter2, for a complex scalar field
      !> (the charge density) in Fourier space, q(nye,kxp).
      !>
      !> @details The charge must be filtered with the same f(k) as the current:
      !> the longitudinal field (from rho) and the magnetic and transverse
      !> fields (from j) of a relativistic beam cancel to 1/gamma^2 in the
      !> force, so filtering only j breaks that balance near the cut-off.
      !> Added December 2026.
      !>
      !> @param[in,out] q complex scalar field in Fourier space, q(nye,kxp)
      !> @param[in] filter_k cut-off as a fraction of the Nyquist wavenumber
      !> @param[in] kx kx(i) = 2*pi*(i-1)/(nx*delta(1)), wavenumbers in x
      !> @param[in] ky ky(j) = 2*pi*(j-1)/(ny*delta(2)), wavenumbers in y
      !> @param[in] nx number of grid points (cells) in x
      !> @param[in] ny number of grid points (cells) in y
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      !> @param[in,out] tfield accumulated time spent in the field solver
      subroutine mpfilter2s(q,filter_k,kx,ky,nx,ny,kstrt,tfield)
      implicit none
      integer, intent(in) :: nx, ny, kstrt
      real, intent(in) :: filter_k
      real, intent(inout) :: tfield
      complex, dimension(:,:), intent(inout) :: q
      real, dimension(:), intent(in) :: kx, ky
      complex, dimension(:,:,:), allocatable :: q3
      if (filter_k <= 0.) return
      allocate(q3(1,size(q,1),size(q,2)))
      q3(1,:,:) = q
      call mpfilter2(q3,filter_k,kx,ky,nx,ny,kstrt,tfield)
      q = q3(1,:,:)
      deallocate(q3)
      end subroutine
!
!-----------------------------------------------------------------------    
      !> @brief Adds and smooths or copies and smooths complex vector fields in fourier
      !> space
      !>
      !> @param[in,out] fxy electric field (force/charge), fxy(1:3,...) = x, y, z
      !>        components
      !> @param[in] exy transverse electric field in Fourier space, exy(1:3,ky,kx)
      !> @param[in] FDTD Maxwell solver: 0 = spectral (pseudo-spectral), N \> 0 =
      !>        emulate an N-th order finite-difference (Yee) scheme
      !> @param[in] ffc form factor array: real part = potential Green's function g(k),
      !>        imaginary part = particle shape factor s(k)
      !> @param[in] isign transform direction: -1 = real space to Fourier space, +1 =
      !>        Fourier space to real space
      !> @param[in] kx kx(i) = 2*pi*(i-1)/(nx*delta(1)), wavenumbers in x
      !> @param[in] ky ky(j) = 2*pi*(j-1)/(ny*delta(2)), wavenumbers in y
      !> @param[in] ax half-width of the Gaussian particle shape in x (smoothing
      !>        length)
      !> @param[in] ay half-width of the Gaussian particle shape in y (smoothing
      !>        length)
      !> @param[in,out] tfield accumulated time spent in the field solver
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      subroutine mpemfield2(fxy,exy,FDTD,ffc,isign,kx,ky,ax,ay,tfield,nx,ny,kstrt)
! adds and smooths or copies and smooths complex vector fields in
! fourier space
      implicit none
      integer, intent(in) :: FDTD, isign, nx, ny, kstrt
      real, intent(inout) :: tfield
      complex, dimension(:,:,:), intent(inout) :: fxy
      complex, dimension(:,:,:), intent(in) :: exy
      complex, dimension(:,:), intent(in) :: ffc
      real, intent(in) :: ax, ay
      real, dimension(:), intent(in) :: kx, ky
! local data
      integer :: nyv, kxp, nyhd
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      nyv = size(fxy,2); kxp = size(fxy,3)
      nyhd = size(ffc,1)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      if (FDTD == 0) then
      	call MPPEMFIELD2(fxy,exy,ffc,isign,nx,ny,kstrt,nyv,kxp,nyhd)
      else
      	call MPPEMFIELD2YEE(fxy,exy,ffc,isign,kx,ky,ax,ay,nx,ny,kstrt,nyv,kxp,nyhd)
      end if
! record time
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Adds and smooths or copies and smooths complex vector fields in fourier
      !> space
      !>
      !> @param[in] fxy electric field (force/charge), fxy(1:3,...) = x, y, z
      !>        components
      !> @param[in,out] exy transverse electric field in Fourier space, exy(1:3,ky,kx)
      !> @param[in,out] tfield accumulated time spent in the field solver
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      subroutine mplsremfield2(fxy,exy,tfield,nx,ny,kstrt)
! adds and smooths or copies and smooths complex vector fields in
! fourier space
      implicit none
      integer, intent(in) :: nx, ny, kstrt
      real, intent(inout) :: tfield
      complex, dimension(:,:,:), intent(in)    :: fxy
      complex, dimension(:,:,:), intent(inout) :: exy
! local data
      integer :: nyv, kxp
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      nyv = size(fxy,2); kxp = size(fxy,3)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call MPPLSREMFIELD2(fxy,exy,nx,ny,kstrt,nyv,kxp)
! record time
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Adds constant to magnetic field for 2-1/2d code
      !>
      !> @param[in,out] bxy magnetic field, bxy(1:3,...) = x, y, z components
      !> @param[in] nyp number of primary (complete) grid points in y in this particle
      !>        partition
      !> @param[in,out] tfield accumulated time spent in the field solver
      !> @param[in] omx external magnetic field in x (as a cyclotron frequency)
      !> @param[in] omy external magnetic field in y (as a cyclotron frequency)
      !> @param[in] omz external magnetic field in z (as a cyclotron frequency)
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      subroutine mpbaddext2(bxy,nyp,tfield,omx,omy,omz,nx)
! adds constant to magnetic field for 2-1/2d code
      implicit none
      integer, intent(in) :: nyp, nx
      real, intent(inout) :: tfield
      real, intent(in) :: omx, omy, omz
      real, dimension(:,:,:), intent(inout) :: bxy
! local data
      integer :: nxe, nypmx
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      nxe = size(bxy,2); nypmx = size(bxy,3)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call PPBADDEXT2(bxy,nyp,omx,omy,omz,nx,nxe,nypmx)
! record time
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Calculates a = b + c
      !>
      !> @param[in,out] a result, a = b + c (real vector field with guard cells)
      !> @param[in] b first real vector field
      !> @param[in] c second real vector field
      !> @param[in,out] tfield accumulated time spent in the field solver
      subroutine mpaddvrfield2(a,b,c,tfield)
! calculates a = b + c
      implicit none
      real, intent(inout) :: tfield
      real, dimension(:,:,:), intent(inout) :: a
      real, dimension(:,:,:), intent(in) :: b, c
! local data
      integer :: ndim, nxe, nypmx
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      ndim = size(a,1); nxe = size(a,2); nypmx = size(a,3)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call PPADDVRFIELD2(a,b,c,ndim,nxe,nypmx)
! record time
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Solves 2-1/2d poisson's equation in fourier space for smoothed magnetic
      !> field
      !>
      !> @param[in] cu current density, cu(1:3,...) = x, y, z components
      !> @param[in,out] bxy magnetic field, bxy(1:3,...) = x, y, z components
      !> @param[in] ffc form factor array: real part = potential Green's function g(k),
      !>        imaginary part = particle shape factor s(k)
      !> @param[in] ci reciprocal of the speed of light, 1/c
      !> @param[in,out] wm magnetic field energy
      !> @param[in,out] tfield accumulated time spent in the field solver
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      subroutine mpbbpois2(cu,bxy,ffc,ci,wm,tfield,nx,ny,kstrt)
! solves 2-1/2d poisson's equation in fourier space for smoothed
! magnetic field
      implicit none
      integer, intent(in) :: nx, ny, kstrt
      real, intent(in) :: ci
      real, intent(inout) :: wm, tfield
      complex, dimension(:,:,:), intent(in) :: cu
      complex, dimension(:,:,:), intent(inout) :: bxy
      complex, dimension(:,:), intent(in) :: ffc
! local data
      integer :: nyv, kxp, nyhd
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      nyv = size(cu,2); kxp = size(cu,3)
      nyhd = size(ffc,1)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call MPPBBPOISP23(cu,bxy,ffc,ci,wm,nx,ny,kstrt,nyv,kxp,nyhd)
! record time
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
!      subroutine mpdcuperp2(dcu,amu,tfield,nx,ny,kstrt)                       ! M. Touati
      !> @brief Calculates transverse part of the derivative of the current density
      !> from the momentum flux
      !>
      !> @param[in,out] dcu acceleration density (time derivative of the current) in
      !>        Fourier space
      !> @param[in] amu momentum flux tensor components (xx-yy, xy, zx, zy) with guard
      !>        cells
      !> @param[in,out] tfield accumulated time spent in the field solver
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      !> @param[in] kx kx(i) = 2*pi*(i-1)/(nx*delta(1)), wavenumbers in x
      !> @param[in] ky ky(j) = 2*pi*(j-1)/(ny*delta(2)), wavenumbers in y
      subroutine mpdcuperp2(dcu,amu,tfield,nx,ny,kstrt,kx,ky)                  ! M. Touati
! calculates transverse part of the derivative of the current density
! from the momentum flux
      implicit none
      integer, intent(in) :: nx, ny, kstrt
      real, intent(inout) :: tfield
      complex, dimension(:,:,:), intent(inout) :: dcu
      complex, dimension(:,:,:), intent(in) :: amu
      real, dimension(:), intent(in) :: kx, ky                                 ! M. Touati
! local data
      integer :: nyv, kxp
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      nyv = size(dcu,2); kxp = size(dcu,3)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
!      call MPPDCUPERP23(dcu,amu,nx,ny,kstrt,nyv,kxp)                          ! M. Touati
      call MPPDCUPERP23(dcu,amu,nx,ny,kstrt,nyv,kxp,kx,ky)                     ! M. Touati
! record time
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Calculates transverse part of the derivative of the current density
      !> from the momentum flux and acceleration density
      !>
      !> @param[in,out] dcu acceleration density (time derivative of the current) in
      !>        Fourier space
      !> @param[in] amu momentum flux tensor components (xx-yy, xy, zx, zy) with guard
      !>        cells
      !> @param[in,out] tfield accumulated time spent in the field solver
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      subroutine mpadcuperp2(dcu,amu,tfield,nx,ny,kstrt)
! calculates transverse part of the derivative of the current density
! from the momentum flux and acceleration density
      implicit none
      integer, intent(in) :: nx, ny, kstrt
      real, intent(inout) :: tfield
      complex, dimension(:,:,:), intent(inout) :: dcu
      complex, dimension(:,:,:), intent(in) :: amu
! local data
      integer :: nyv, kxp
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      nyv = size(dcu,2); kxp = size(dcu,3)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call MPPADCUPERP23(dcu,amu,nx,ny,kstrt,nyv,kxp)
! record time
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Calculates table needed by 2-1/2d poisson solver for transverse
      !> electric field
      !>
      !> @param[in,out] ffe form factor array of the transverse electric field solver:
      !>        real part = Green's function g, imaginary part = shape factor s
      !> @param[in] ax half-width of the Gaussian particle shape in x (smoothing
      !>        length)
      !> @param[in] ay half-width of the Gaussian particle shape in y (smoothing
      !>        length)
      !> @param[in] affp normalization constant of the field solvers (cell area /
      !>        (macro particles per cell * den_me))
      !> @param[in] wp0 normalized total plasma frequency squared
      !> @param[in] ci reciprocal of the speed of light, 1/c
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      subroutine mpepois2_init(ffe,ax,ay,affp,wp0,ci,nx,ny,kstrt)
! calculates table needed by 2-1/2d poisson solver for transverse
! electric field
      implicit none
      integer, intent(in) :: nx, ny, kstrt
      real, intent(in) :: ax, ay, affp, wp0, ci
      complex, dimension(:,:), intent(inout) :: ffe
! local data
      integer :: isign = 0
      integer :: nyv, nyhd, kxp
      real :: wf
      complex, dimension(3,1,1)  :: dcu
      complex, dimension(3,1,1) :: exy
      nyv = size(dcu,2)
      nyhd = size(ffe,1); kxp = size(ffe,2)
      call MPPEPOISP23(dcu,exy,isign,ffe,ax,ay,affp,wp0,ci,wf,nx,ny,    &
     &kstrt,nyv,kxp,nyhd)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Solves 2-1/2d poisson's equation for smoothed transverse electric field
      !>
      !> @param[in] dcu acceleration density (time derivative of the current) in
      !>        Fourier space
      !> @param[in,out] exy transverse electric field in Fourier space, exy(1:3,ky,kx)
      !> @param[in,out] ffe form factor array of the transverse electric field solver:
      !>        real part = Green's function g, imaginary part = shape factor s
      !> @param[in] affp normalization constant of the field solvers (cell area /
      !>        (macro particles per cell * den_me))
      !> @param[in] ci reciprocal of the speed of light, 1/c
      !> @param[in,out] wf transverse electric field energy
      !> @param[in,out] tfield accumulated time spent in the field solver
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      subroutine mpepois2(dcu,exy,ffe,affp,ci,wf,tfield,nx,ny,kstrt)
! solves 2-1/2d poisson's equation for smoothed transverse electric
! field
      implicit none
      integer, intent(in) :: nx, ny, kstrt
      real, intent(in) :: affp, ci
      real, intent(inout) :: wf, tfield
      complex, dimension(:,:,:), intent(in) :: dcu
      complex, dimension(:,:,:), intent(inout) :: exy
      complex, dimension(:,:), intent(inout) :: ffe
! local data
      integer :: isign = -1
      integer :: nyv, kxp, nyhd
      real :: ax, ay, wp0
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      nyv = size(dcu,2); kxp = size(dcu,3)
      nyhd = size(ffe,1)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call MPPEPOISP23(dcu,exy,isign,ffe,ax,ay,affp,wp0,ci,wf,nx,ny,    &
     &kstrt,nyv,kxp,nyhd)
! record time
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Solves 2d poisson's equation for potential
      !>
      !> @param[in] q charge density with guard cells, q(nxe,nypmx)
      !> @param[in,out] pot potential in Fourier space
      !> @param[in] ffc form factor array: real part = potential Green's function g(k),
      !>        imaginary part = particle shape factor s(k)
      !> @param[in,out] we electrostatic field energy
      !> @param[in,out] tfield accumulated time spent in the field solver
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      subroutine mppot2(q,pot,ffc,we,tfield,nx,ny,kstrt)
! solves 2d poisson's equation for potential
      implicit none
      integer, intent(in) :: nx, ny, kstrt
      real, intent(inout) :: we, tfield
      complex, dimension(:,:), intent(in) :: q
      complex, dimension(:,:), intent(inout) :: pot
      complex, dimension(:,:), intent(in) :: ffc
! local data
      integer :: nyv, kxp, nyhd
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      nyv = size(q,1); kxp = size(q,2)
      nyhd = size(ffc,1)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call MPPOTP2(q,pot,ffc,we,nx,ny,kstrt,nyv,kxp,nyhd)
! record time
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Solves 2d or 2-1/2d poisson's equation for unsmoothed longitudinal
      !> electric field
      !>
      !> @param[in] q charge density with guard cells, q(nxe,nypmx)
      !> @param[in,out] fxy electric field (force/charge), fxy(1:3,...) = x, y, z
      !>        components
      !> @param[in,out] ffc form factor array: real part = potential Green's function
      !>        g(k), imaginary part = particle shape factor s(k)
      !> @param[in,out] we electrostatic field energy
      !> @param[in,out] tfield accumulated time spent in the field solver
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      subroutine mpelfield2(q,fxy,ffc,we,tfield,nx,ny,kstrt)
! solves 2d or 2-1/2d poisson's equation for unsmoothed longitudinal
! electric field
      implicit none
      integer, intent(in) :: nx, ny, kstrt
      real, intent(inout) :: we, tfield
      complex, dimension(:,:), intent(in)  :: q
      complex, dimension(:,:,:), intent(inout) :: fxy
      complex, dimension(:,:), intent(inout) :: ffc
! local data
      integer :: nyv, kxp, ndim, nyhd
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      nyv = size(q,1); kxp = size(q,2)
      ndim = size(fxy,1); nyhd = size(ffc,1)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      select case(ndim)
      case (2)
         call MPPELFIELD22(q,fxy,ffc,we,nx,ny,kstrt,nyv,kxp,nyhd)
      case (3)
         call MPPELFIELD23(q,fxy,ffc,we,nx,ny,kstrt,nyv,kxp,nyhd)
      case default
         write (*,*) 'mpelfield2: unsupported dimension ndim = ' , ndim
      end select
! record time
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Calculates the divergence in fourier space
      !>
      !> @param[in] f field array (see the routine description for its layout)
      !> @param[in,out] df divergence in Fourier space
      !> @param[in,out] tfield accumulated time spent in the field solver
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      subroutine mpdivf2(f,df,tfield,nx,ny,kstrt)
! calculates the divergence in fourier space
      implicit none
      integer, intent(in) :: nx, ny, kstrt
      real, intent(inout) :: tfield
      complex, dimension(:,:,:), intent(in) :: f
      complex, dimension(:,:), intent(inout) :: df
! local data
      integer :: ndim, nyv, kxp
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      ndim = size(f,1); nyv = size(f,2); kxp = size(f,3)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call MPPDIVF2(f,df,nx,ny,kstrt,ndim,nyv,kxp)
! record time
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Calculates the gradient in fourier space
      !>
      !> @param[in] df divergence in Fourier space
      !> @param[in,out] f field array (see the routine description for its layout)
      !> @param[in,out] tfield accumulated time spent in the field solver
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      subroutine mpgradf2(df,f,tfield,nx,ny,kstrt)
! calculates the gradient in fourier space
      implicit none
      integer, intent(in) :: nx, ny, kstrt
      real, intent(inout) :: tfield
      complex, dimension(:,:), intent(in) :: df
      complex, dimension(:,:,:), intent(inout) :: f
! local data
      integer :: ndim, nyv, kxp
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      nyv = size(df,1); kxp = size(df,2)
      ndim = size(f,1)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call MPPGRADF2(df,f,nx,ny,kstrt,ndim,nyv,kxp)
! record time
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Calculates the curl in fourier space
      !>
      !> @param[in] f field array (see the routine description for its layout)
      !> @param[in,out] g second field array (see the routine description)
      !> @param[in,out] tfield accumulated time spent in the field solver
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      subroutine mpcurlf2(f,g,tfield,nx,ny,kstrt)
! calculates the curl in fourier space
      implicit none
      integer, intent(in) :: nx, ny, kstrt
      real, intent(inout) :: tfield
      complex, dimension(:,:,:), intent(in) :: f
      complex, dimension(:,:,:), intent(inout) :: g
! local data
      integer :: nyv, kxp
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      nyv = size(f,2); kxp = size(f,3)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call MPPCURLF2(f,g,nx,ny,kstrt,nyv,kxp)
! record time
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Calculates 2-1/2d vector potential from magnetic field
      !>
      !> @param[in] bxy magnetic field, bxy(1:3,...) = x, y, z components
      !> @param[in,out] axy vector potential in Fourier space
      !> @param[in,out] tfield accumulated time spent in the field solver
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      subroutine mpavpot2(bxy,axy,tfield,nx,ny,kstrt)
! calculates 2-1/2d vector potential from magnetic field
      implicit none
      integer, intent(in) :: nx, ny, kstrt
      real, intent(inout) :: tfield
      complex, dimension(:,:,:), intent(in) :: bxy
      complex, dimension(:,:,:), intent(inout) :: axy
! local data
      integer :: nyv, kxp
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      nyv = size(bxy,2); kxp = size(bxy,3)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call MPPAVPOT23(bxy,axy,nx,ny,kstrt,nyv,kxp)
! record time
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Solves 2-1/2d poisson's equation for the radiative part of the vector
      !> potential
      !>
      !> @param[in,out] axy vector potential in Fourier space
      !> @param[in] bxy magnetic field, bxy(1:3,...) = x, y, z components
      !> @param[in] ffc form factor array: real part = potential Green's function g(k),
      !>        imaginary part = particle shape factor s(k)
      !> @param[in] affp normalization constant of the field solvers (cell area /
      !>        (macro particles per cell * den_me))
      !> @param[in] ci reciprocal of the speed of light, 1/c
      !> @param[in,out] tfield accumulated time spent in the field solver
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      subroutine mpavrpot2(axy,bxy,ffc,affp,ci,tfield,nx,ny,kstrt)
! solves 2-1/2d poisson's equation for the radiative part of the vector
! potential
      implicit none
      integer, intent(in) :: nx, ny, kstrt
      real, intent(in) :: affp, ci
      real, intent(inout) :: tfield
      complex, dimension(:,:,:), intent(inout) :: axy
      complex, dimension(:,:,:), intent(in) :: bxy
      complex, dimension(:,:), intent(in) :: ffc
! local data
      integer :: nyv, kxp, nyhd
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      nyv = size(bxy,2); kxp = size(bxy,3)
      nyhd = size(ffc,1)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call MPPAVRPOT23(axy,bxy,ffc,affp,ci,nx,ny,kstrt,nyv,kxp,nyhd)
! record time
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Solves 2-1/2d poisson's equation in fourier space for vector potential
      !>
      !> @param[in] cu current density, cu(1:3,...) = x, y, z components
      !> @param[in,out] axy vector potential in Fourier space
      !> @param[in] ffc form factor array: real part = potential Green's function g(k),
      !>        imaginary part = particle shape factor s(k)
      !> @param[in] ci reciprocal of the speed of light, 1/c
      !> @param[in,out] wm magnetic field energy
      !> @param[in,out] tfield accumulated time spent in the field solver
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      subroutine mpapot2(cu,axy,ffc,ci,wm,tfield,nx,ny,kstrt)
! solves 2-1/2d poisson's equation in fourier space for vector potential
      implicit none
      integer, intent(in) :: nx, ny, kstrt
      real, intent(in) :: ci
      real, intent(inout) :: wm, tfield
      complex, dimension(:,:,:), intent(in) :: cu
      complex, dimension(:,:,:), intent(inout) :: axy
      complex, dimension(:,:), intent(in) :: ffc
! local data
      integer :: nyv, kxp, nyhd
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      nyv = size(cu,2); kxp = size(cu,3)
      nyhd = size(ffc,1)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call MPPAPOTP23(cu,axy,ffc,ci,wm,nx,ny,kstrt,nyv,kxp,nyhd)
! record time
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Solves 2-1/2d poisson's equation for unsmoothed transverse electric
      !> field
      !>
      !> @param[in] dcu acceleration density (time derivative of the current) in
      !>        Fourier space
      !> @param[in,out] exy transverse electric field in Fourier space, exy(1:3,ky,kx)
      !> @param[in] ffe form factor array of the transverse electric field solver: real
      !>        part = Green's function g, imaginary part = shape factor s
      !> @param[in] affp normalization constant of the field solvers (cell area /
      !>        (macro particles per cell * den_me))
      !> @param[in] ci reciprocal of the speed of light, 1/c
      !> @param[in,out] wf transverse electric field energy
      !> @param[in,out] tfield accumulated time spent in the field solver
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      subroutine mpetfield2(dcu,exy,ffe,affp,ci,wf,tfield,nx,ny,kstrt)
! solves 2-1/2d poisson's equation for unsmoothed transverse electric
! field
      implicit none
      integer, intent(in) :: nx, ny, kstrt
      real, intent(in) :: affp, ci
      real, intent(inout) :: wf, tfield
      complex, dimension(:,:,:), intent(in) :: dcu
      complex, dimension(:,:,:), intent(inout) :: exy
      complex, dimension(:,:), intent(in) :: ffe
! local data
      integer :: nyv, kxp, nyhd
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      nyv = size(dcu,2); kxp = size(dcu,3)
      nyhd = size(ffe,1)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call MPPETFIELD23(dcu,exy,ffe,affp,ci,wf,nx,ny,kstrt,nyv,kxp,nyhd)
! record time
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Provides a 2d scalar smoothing function
      !>
      !> @param[in] q charge density with guard cells, q(nxe,nypmx)
      !> @param[in,out] qs smoothed charge density in Fourier space
      !> @param[in] ffc form factor array: real part = potential Green's function g(k),
      !>        imaginary part = particle shape factor s(k)
      !> @param[in,out] tfield accumulated time spent in the field solver
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      subroutine mpsmooth2(q,qs,ffc,tfield,nx,ny,kstrt)
! provides a 2d scalar smoothing function
      implicit none
      integer, intent(in) :: nx, ny, kstrt
      real, intent(inout) :: tfield
      complex, dimension(:,:), intent(in) :: q
      complex, dimension(:,:), intent(inout) :: qs
      complex, dimension(:,:), intent(in) :: ffc
! local data
      integer :: nyv, kxp, nyhd
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      nyv = size(q,1); kxp = size(q,2)
      nyhd = size(ffc,1)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call MPPSMOOTH2(q,qs,ffc,nx,ny,kstrt,nyv,kxp,nyhd)
! record time
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime)
      end subroutine
!
      !> @brief Provides a 2d vector smoothing function
      !>
      !> @param[in] cu current density, cu(1:3,...) = x, y, z components
      !> @param[in,out] cus smoothed current density in Fourier space
      !> @param[in] ffc form factor array: real part = potential Green's function g(k),
      !>        imaginary part = particle shape factor s(k)
      !> @param[in,out] tfield accumulated time spent in the field solver
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      subroutine mpsmooth23(cu,cus,ffc,tfield,nx,ny,kstrt)
! provides a 2d vector smoothing function
      implicit none
      integer, intent(in) :: nx, ny, kstrt
      real, intent(inout) :: tfield
      complex, dimension(:,:,:), intent(in) :: cu
      complex, dimension(:,:,:), intent(inout) :: cus
      complex, dimension(:,:), intent(in) :: ffc
! local data
      integer :: nyv, kxp, nyhd
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      nyv = size(cu,2); kxp = size(cu,3)
      nyhd = size(ffc,1)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call MPPSMOOTH23(cu,cus,ffc,nx,ny,kstrt,nyv,kxp,nyhd)
! record time
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Extracts and stores lowest order scalar modes to unpacked array
      !>
      !> @param[in] pot potential in Fourier space
      !> @param[in,out] pott array of the lowest Fourier modes of pot (unpacked)
      !> @param[in,out] tfield accumulated time spent in the field solver
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] modesx number of Fourier modes to keep in x
      !> @param[in] modesy number of Fourier modes to keep in y
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      subroutine mprdmodes2(pot,pott,tfield,nx,ny,modesx,modesy,kstrt)
! extracts and stores lowest order scalar modes to unpacked array
      implicit none
      integer, intent(in) :: nx, ny, modesx, modesy, kstrt
      real, intent(inout) :: tfield
      complex, dimension(:,:), intent(in) :: pot
      complex, dimension(:,:), intent(inout) :: pott
! local data
      integer :: nyv, kxp, modesyd, modesxpd
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      nyv = size(pot,1); kxp = size(pot,2)
      modesyd = size(pott,1); modesxpd = size(pott,2)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call PPRDMODES2(pot,pott,nx,ny,modesx,modesy,kstrt,nyv,kxp,       &
     &modesxpd,modesyd)
! record time
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Reads and copies lowest order scalar modes to packed array, writing
      !> zeroes to high order modes
      !>
      !> @param[in,out] pot potential in Fourier space
      !> @param[in] pott array of the lowest Fourier modes of pot (unpacked)
      !> @param[in,out] tfield accumulated time spent in the field solver
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] modesx number of Fourier modes to keep in x
      !> @param[in] modesy number of Fourier modes to keep in y
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      subroutine mpwrmodes2(pot,pott,tfield,nx,ny,modesx,modesy,kstrt)
! reads and copies lowest order scalar modes to packed array, writing
! zeroes to high order modes
      implicit none
      integer, intent(in) :: nx, ny, modesx, modesy, kstrt
      real, intent(inout) :: tfield
      complex, dimension(:,:), intent(inout) :: pot
      complex, dimension(:,:), intent(in) :: pott
! local data
      integer :: nyv, kxp, modesyd, modesxpd
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      nyv = size(pot,1); kxp = size(pot,2)
      modesyd = size(pott,1); modesxpd = size(pott,2)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call PPWRMODES2(pot,pott,nx,ny,modesx,modesy,kstrt,nyv,kxp,       &
     &modesxpd,modesyd)
! record time
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Extracts and stores lowest order vector modes to unpacked array
      !>
      !> @param[in] vpot complex vector array in Fourier space (packed)
      !> @param[in,out] vpott array of the lowest Fourier modes of vpot (unpacked)
      !> @param[in,out] tfield accumulated time spent in the field solver
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] modesx number of Fourier modes to keep in x
      !> @param[in] modesy number of Fourier modes to keep in y
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      subroutine mprdvmodes2(vpot,vpott,tfield,nx,ny,modesx,modesy,kstrt&
     &)
! extracts and stores lowest order vector modes to unpacked array
      implicit none
      integer, intent(in) :: nx, ny, modesx, modesy, kstrt
      real, intent(inout) :: tfield
      complex, dimension(:,:,:), intent(in) :: vpot
      complex, dimension(:,:,:), intent(inout) :: vpott
! local data
      integer :: ndim, nyv, kxp, modesyd, modesxpd
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      ndim = size(vpot,1); nyv = size(vpot,2); kxp = size(vpot,3)
      modesyd = size(vpott,2); modesxpd = size(vpott,3)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call PPRDVMODES2(vpot,vpott,nx,ny,modesx,modesy,ndim,kstrt,nyv,kxp&
     &,modesxpd,modesyd)
! record time
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Extracts and stores lowest order vector modes to unpacked array
      !>
      !> @param[in,out] vpot complex vector array in Fourier space (packed)
      !> @param[in] vpott array of the lowest Fourier modes of vpot (unpacked)
      !> @param[in,out] tfield accumulated time spent in the field solver
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] modesx number of Fourier modes to keep in x
      !> @param[in] modesy number of Fourier modes to keep in y
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      subroutine mpwrvmodes2(vpot,vpott,tfield,nx,ny,modesx,modesy,kstrt&
     &)
! extracts and stores lowest order vector modes to unpacked array
      implicit none
      integer, intent(in) :: nx, ny, modesx, modesy, kstrt
      real, intent(inout) :: tfield
      complex, dimension(:,:,:), intent(inout) :: vpot
      complex, dimension(:,:,:), intent(in) :: vpott
! local data
      integer :: ndim, nyv, kxp, modesyd, modesxpd
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      ndim = size(vpot,1); nyv = size(vpot,2); kxp = size(vpot,3)
      modesyd = size(vpott,2); modesxpd = size(vpott,3)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call PPWRVMODES2(vpot,vpott,nx,ny,modesx,modesy,ndim,kstrt,nyv,kxp&
     &,modesxpd,modesyd)
! record time
      call dtimer(dtime,itime,1)
      tfield = tfield + real(dtime)
      end subroutine
!
      end module
