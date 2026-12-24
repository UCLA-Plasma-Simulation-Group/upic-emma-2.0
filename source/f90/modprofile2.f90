!> @file modprofile2.f90
!> @brief Placement of particles along one direction according to a density expression (module libprofile_h).

!-----------------------------------------------------------------------
!> @brief Placement of particles following a density profile given as an
!> expression.
module libprofile_h
use m_rvm
implicit none

public :: getdensity1d, getexpr1d
contains

!> @brief Places npx particles along one direction so that their density follows
!> an expression.
!>
!> @details The expression is evaluated at sr points per cell over the whole box,
!> integrated with the trapezoidal rule, and the cumulative charge is inverted so
!> that each particle carries the same charge (piecewise-linear profile inside
!> each sub-cell).
!>
!> @param[in] expr density expression (shape only; the normalization is
!>        irrelevant)
!> @param[in] varname name of the variable in expr (x1 or x2)
!> @param[in] edges coordinate of the lower edge of the box
!> @param[in] dx cell size
!> @param[in] nx number of cells
!> @param[in] npx number of particles to place
!> @param[in] sr number of sampling points per cell
!> @param[in,out] x particle positions
!>
!> @warning An expression that is exactly zero next to a decreasing edge can
!> divide by zero; a step profile with a tiny floor avoids it.  (Positions are
!> returned in physical units, edges + dx*(cell coordinate).)
subroutine getdensity1d(expr, varname, edges, dx, nx, npx, sr, x)
    character (len=*), intent(in) :: expr, varname
    double precision, intent(in) :: edges
    double precision, dimension(:), intent(inout) :: x
    double precision, intent(in) :: dx
    integer, intent(in) :: npx, nx, sr

    ! local
    integer :: i, ierr
    integer :: part_nx, gppe
    double precision, parameter :: epslon = 1D-14
    double precision, dimension(:), allocatable :: pcharge
    double precision :: qlow, den_ltot, pvol, qx, dxp_2

    type(t_parser) :: dens

    call setup(dens, expr, (/varname/), ierr)

    ! get half distance between sampling grid points
    dxp_2 = 0.5/sr
    !enddo

    ! find total number sampling grid points per cell
    gppe = nx * sr + 1

    ! initialize temp buffers
    allocate( pcharge(gppe) )
    den_ltot = 0.0
    ! Get position of sampling points for the full box
    ! Inject particles

    ! evaluate the density expression
    do i = 1, gppe
        ! overwrite in one direction
        pcharge(i) = eval(dens, (/ edges + (2 * i - 2) * dxp_2 * dx /))
    enddo
    ! numerically integrate the density expression
    den_ltot = 0
    do i = 1, gppe-1
        den_ltot = den_ltot + 0.5 * (pcharge(i)+pcharge(i+1))
    enddo
    qx = den_ltot / npx

    part_nx = 0
    qlow = qx * 0.5
    i = 1
    do while (.true.)
        if (qlow < qx) then
            if ( i < gppe) then
                qlow = qlow + 0.5 * (pcharge(i) + pcharge(i+1))
            else
                exit
            endif
            i = i + 1
        else
            part_nx = part_nx + 1
            qlow = qlow - qx
            ! here pvol is used as tmp storing the density gradient.
            pvol = pcharge(i)-pcharge(i-1) 
            if (pvol <= epslon) then  ! piece-wise constant
                x(part_nx) = edges + dx * dxp_2 * 2.0 * (i - qlow/pcharge(i) - 1)
            else  ! assuming linear gradient within this piece
                x(part_nx) = edges + dx * dxp_2 * 2.0 * (i - (sqrt(pcharge(i)**2 + &
                        & 2*qlow*pvol) - pcharge(i))/pvol - 1)
            endif
        endif
    enddo
    
    call delete( dens )
    deallocate( pcharge )


end subroutine getdensity1d

!> @brief Evaluates the expression expr of the variable varname at the points x.
subroutine getexpr1d(expr, varname, x, f)
    character (len=*), intent(in) :: expr, varname
    double precision, dimension(:), intent(in) :: x
    double precision, dimension(:), intent(out) :: f
    integer :: i, ierr
    type(t_parser) :: ex
    call setup(ex, expr, (/varname/), ierr)
    do i = 1, size(x)
        f(i) = eval(ex, (/ x(i) /))
    enddo
    call delete( ex )
end subroutine getexpr1d

end module

