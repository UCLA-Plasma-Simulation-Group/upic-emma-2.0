!> @file modmpgard2.f90
!> @brief Fortran 90 wrappers (module modmpgard2) for the guard-cell routines of libmpgard2.f.

!-----------------------------------------------------------------------
!
      !> @brief Fortran90 wrappers to 2d MPI/OpenMP PIC library libmpgard2.f mpdguard2x
      !> replicates local periodic scalar field calls PPDGUARD2XL mpcguard2x replicates
      !> local periodic vector field calls PPCGUARD2XL mpaguard2x accumulates local
      !> periodic scalar field calls PPAGUARD2XL mpacguard2x accumulates local periodic
      !> vector field calls PPACGUARD2XL
      !>
      !> @author Viktor k. decyk, ucla
      module modmpgard2
!
! Fortran90 wrappers to 2d MPI/OpenMP PIC library libmpgard2.f
! mpdguard2x replicates local periodic scalar field
!            calls PPDGUARD2XL
! mpcguard2x replicates local periodic vector field
!            calls PPCGUARD2XL
! mpaguard2x accumulates local periodic scalar field
!            calls PPAGUARD2XL
! mpacguard2x accumulates local periodic vector field
!             calls PPACGUARD2XL
! written by viktor k. decyk, ucla
! copyright 2016, regents of the university of california
! update: january 30, 2016
!
      use libmpgard2_h
      implicit none
!
      contains
!
!-----------------------------------------------------------------------
      !> @brief Replicates local periodic scalar field
      !>
      !> @param[in,out] q charge density with guard cells, q(nxe,nypmx)
      !> @param[in] nyp number of primary (complete) grid points in y in this particle
      !>        partition
      !> @param[in,out] tguard accumulated time spent in guard-cell operations
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      subroutine mpdguard2x(q,nyp,tguard,nx)
! replicates local periodic scalar field
      implicit none
      integer, intent(in) :: nyp, nx
      real, intent(inout) :: tguard
      real, dimension(:,:), intent(inout) :: q
! local data
      integer :: nxe, nypmx
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      nxe = size(q,1); nypmx = size(q,2)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call PPDGUARD2XL(q,nyp,nx,nxe,nypmx)
! record time
      call dtimer(dtime,itime,1)
      tguard = tguard + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Replicates local periodic vector field
      !>
      !> @param[in,out] fxy electric field (force/charge), fxy(1:3,...) = x, y, z
      !>        components
      !> @param[in] nyp number of primary (complete) grid points in y in this particle
      !>        partition
      !> @param[in,out] tguard accumulated time spent in guard-cell operations
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      subroutine mpcguard2x(fxy,nyp,tguard,nx)
! replicates local periodic vector field
      implicit none
      integer, intent(in) :: nyp, nx
      real, intent(inout) :: tguard
      real, dimension(:,:,:), intent(inout) :: fxy
! local data
      integer :: ndim, nxe, nypmx
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      ndim = size(fxy,1); nxe = size(fxy,2); nypmx = size(fxy,3)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call PPCGUARD2XL(fxy,nyp,nx,ndim,nxe,nypmx)
! record time
      call dtimer(dtime,itime,1)
      tguard = tguard + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Accumulates local periodic scalar field
      !>
      !> @param[in,out] q charge density with guard cells, q(nxe,nypmx)
      !> @param[in] nyp number of primary (complete) grid points in y in this particle
      !>        partition
      !> @param[in,out] tguard accumulated time spent in guard-cell operations
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      subroutine mpaguard2x(q,nyp,tguard,nx)
! accumulates local periodic scalar field
      implicit none
      integer, intent(in) :: nyp, nx
      real, intent(inout) :: tguard
      real, dimension(:,:), intent(inout) :: q
! local data
      integer :: nxe, nypmx
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      nxe = size(q,1); nypmx = size(q,2)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call PPAGUARD2XL(q,nyp,nx,nxe,nypmx)
! record time
      call dtimer(dtime,itime,1)
      tguard = tguard + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Accumulates local periodic vector field
      !>
      !> @param[in,out] cu current density, cu(1:3,...) = x, y, z components
      !> @param[in] nyp number of primary (complete) grid points in y in this particle
      !>        partition
      !> @param[in,out] tguard accumulated time spent in guard-cell operations
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      subroutine mpacguard2x(cu,nyp,tguard,nx)
! accumulates local periodic vector field
      implicit none
      integer, intent(in) :: nyp, nx
      real, intent(inout) :: tguard
      real, dimension(:,:,:), intent(inout) :: cu
! local data
      integer :: ndim, nxe, nypmx
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      ndim = size(cu,1); nxe = size(cu,2); nypmx = size(cu,3)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call PPACGUARD2XL(cu,nyp,nx,ndim,nxe,nypmx)
! record time
      call dtimer(dtime,itime,1)
      tguard = tguard + real(dtime)
      end subroutine
!
      end module
