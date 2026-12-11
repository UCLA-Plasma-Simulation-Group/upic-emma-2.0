!> @file libmpgard2_h.f90
!> @brief Explicit Fortran 90 interfaces to the routines of libmpgard2.f.

!-----------------------------------------------------------------------
! Interface file for libmpgard2.f
      !> @brief Explicit interfaces to the F77 routines of libmpgard2.f.
      module libmpgard2_h
      implicit none
!
      interface
         !> @brief Explicit interface to PPDGUARD2XL (source/f77/libmpgard2.f).
         subroutine PPDGUARD2XL(q,nyp,nx,nxe,nypmx)
         implicit none
         integer, intent(in) :: nyp, nx, nxe, nypmx
         real, dimension(nxe,nypmx), intent(inout) :: q
         end subroutine
      end interface
!
      interface
         !> @brief Explicit interface to PPCGUARD2XL (source/f77/libmpgard2.f).
         subroutine PPCGUARD2XL(fxy,nyp,nx,ndim,nxe,nypmx)
         implicit none
         integer, intent(in) :: nyp, nx, ndim, nxe, nypmx
         real, dimension(ndim,nxe,nypmx), intent(inout) :: fxy
         end subroutine
      end interface
!
      interface
         !> @brief Explicit interface to PPAGUARD2XL (source/f77/libmpgard2.f).
         subroutine PPAGUARD2XL(q,nyp,nx,nxe,nypmx)
         implicit none
         integer, intent(in) :: nyp, nx, nxe, nypmx
         real, dimension(nxe,nypmx), intent(inout) :: q
         end subroutine
      end interface
!
      interface
         !> @brief Explicit interface to PPACGUARD2XL (source/f77/libmpgard2.f).
         subroutine PPACGUARD2XL(cu,nyp,nx,ndim,nxe,nypmx)
         implicit none
         integer, intent(in) :: nyp, nx, ndim, nxe, nypmx
         real, dimension(ndim,nxe,nypmx), intent(inout) :: cu
         end subroutine
      end interface
!
      end module