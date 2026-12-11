!> @file modmpsort2.f90
!> @brief Fortran 90 wrappers (module modmpsort2) for the particle sorting routines of libmpsort2.f.

!-----------------------------------------------------------------------
!
      !> @brief Fortran90 wrappers to 2d MPI/OpenMP PIC library libmpsort2.f mporder2a
      !> creates list of particles which are leaving tile, and buffers outgoing
      !> particles calls PPPORDER2LA mporderf2a buffers outgoing particles calls
      !> PPPORDERF2LA mporder2b copies buffers into particle array calls PPPORDER2LB
      !>
      !> @author Viktor k. decyk, ucla
      module modmpsort2
!
! Fortran90 wrappers to 2d MPI/OpenMP PIC library libmpsort2.f
! mporder2a creates list of particles which are leaving tile, and
!           buffers outgoing particles
!           calls PPPORDER2LA
! mporderf2a buffers outgoing particles
!            calls PPPORDERF2LA
! mporder2b copies buffers into particle array
!           calls PPPORDER2LB
! written by viktor k. decyk, ucla
! copyright 2016, regents of the university of california
! update: january 14, 2016
!
      use libmpsort2_h
      implicit none
!
      contains
!
!-----------------------------------------------------------------------
!      subroutine mporder2a(ppart,ppbuff,sbufl,sbufr,kpic,ncl,ihole,ncll,&
!     &nclr,noff,nyp,tsort,nx,ny,mx,my,irc)                                    ! M. Touati
      !> @brief Performs first part of particle reordering into tiles
      !>
      !> @param[in,out] ppart tiled particle array: ppart(1:2,n,m) = position x, y and
      !>        ppart(3:5,n,m) = velocity (momentum if relativistic) of particle n in tile m
      !> @param[in,out] ppbuff buffer for particles leaving tiles, ppbuff(i,n,k) =
      !>        coordinate i of particle n in tile k
      !> @param[in,out] sbufl buffer for particles sent to the lower (previous) MPI
      !>        process
      !> @param[in,out] sbufr buffer for particles sent to the upper (next) MPI process
      !> @param[in] kpic number of particles in each tile
      !> @param[in,out] ncl ncl(i,k) = number of particles leaving tile k in direction
      !>        i (i = 1..8)
      !> @param[in,out] ihole ihole(1,:,k) = location of the hole left by a particle
      !>        leaving tile k, ihole(2,:,k) = its destination; ihole(1,1,k) = number of holes
      !> @param[in,out] ncll offsets and counts of particles sent to the lower MPI
      !>        process, by tile
      !> @param[in,out] nclr offsets and counts of particles sent to the upper MPI
      !>        process, by tile
      !> @param[in] noff lowermost global grid point (in y) of this particle partition
      !> @param[in] nyp number of primary (complete) grid points in y in this particle
      !>        partition
      !> @param[in,out] tsort accumulated time spent sorting particles by tile
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] mx number of grid cells in a sorting tile in x
      !> @param[in] my number of grid cells in a sorting tile in y
      !> @param[in] x x(i) = (i-1)*delta(1), position of grid point i in x (size nx+2)
      !> @param[in] y y(j) = (j-1)*delta(2), position of grid point j in y over the
      !>        whole box (size ny+2)
      !> @param[in,out] irc error code, returned \> 0 (required size) if an array
      !>        overflows, otherwise unchanged
      subroutine mporder2a(ppart,ppbuff,sbufl,sbufr,kpic,ncl,ihole,ncll,&
     &nclr,noff,nyp,tsort,nx,ny,mx,my,x,y,irc)                                 ! M. Touati
! performs first part of particle reordering into tiles
      implicit none
      integer, intent(in) :: nx, ny, mx, my
      integer, intent(in) :: noff, nyp
      real, intent(inout) :: tsort
      integer, intent(inout) :: irc
      real, dimension(:,:,:), intent(inout) :: ppart
      real, dimension(:,:,:), intent(inout) :: ppbuff
      real, dimension(:,:), intent(inout) :: sbufl, sbufr
      integer, dimension(:), intent(in) :: kpic
      integer, dimension(:,:), intent(inout) :: ncl
      integer, dimension(:,:,:), intent(inout) :: ihole
      integer, dimension(:,:), intent(inout) :: ncll, nclr
      real, dimension(:), intent(in) :: x, y                                   ! M. Touati      
! local data
      integer :: idimp, nppmx, npbmx, nbmax, ntmax, mx1, myp1
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      idimp = size(ppart,1); nppmx = size(ppart,2)
      npbmx = size(ppbuff,2); nbmax = size(sbufl,2)
      ntmax = size(ihole,2) - 1
      mx1 = size(ncll,2); myp1 = size(kpic,1)/mx1
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
!      call PPPORDER2LA(ppart,ppbuff,sbufl,sbufr,kpic,ncl,ihole,ncll,nclr&
!     &,noff,nyp,idimp,nppmx,nx,ny,mx,my,mx1,myp1,npbmx,ntmax,nbmax,irc)       ! M. Touati
      call PPPORDER2LA(ppart,ppbuff,sbufl,sbufr,kpic,ncl,ihole,ncll,nclr&
     &,noff,nyp,idimp,nppmx,nx,ny,mx,my,mx1,myp1,npbmx,ntmax,nbmax,x,y,irc)    ! M. Touati
! record time
      call dtimer(dtime,itime,1)
      tsort = tsort + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Performs first part of particle reordering into tiles, does not create
      !> list of particles which are leaving tile
      !>
      !> @param[in,out] ppart tiled particle array: ppart(1:2,n,m) = position x, y and
      !>        ppart(3:5,n,m) = velocity (momentum if relativistic) of particle n in tile m
      !> @param[in,out] ppbuff buffer for particles leaving tiles, ppbuff(i,n,k) =
      !>        coordinate i of particle n in tile k
      !> @param[in,out] sbufl buffer for particles sent to the lower (previous) MPI
      !>        process
      !> @param[in,out] sbufr buffer for particles sent to the upper (next) MPI process
      !> @param[in,out] ncl ncl(i,k) = number of particles leaving tile k in direction
      !>        i (i = 1..8)
      !> @param[in] ihole ihole(1,:,k) = location of the hole left by a particle
      !>        leaving tile k, ihole(2,:,k) = its destination; ihole(1,1,k) = number of holes
      !> @param[in,out] ncll offsets and counts of particles sent to the lower MPI
      !>        process, by tile
      !> @param[in,out] nclr offsets and counts of particles sent to the upper MPI
      !>        process, by tile
      !> @param[in,out] tsort accumulated time spent sorting particles by tile
      !> @param[in,out] irc error code, returned \> 0 (required size) if an array
      !>        overflows, otherwise unchanged
      subroutine mporderf2a(ppart,ppbuff,sbufl,sbufr,ncl,ihole,ncll,nclr&
     &,tsort,irc)
! performs first part of particle reordering into tiles,
! does not create list of particles which are leaving tile
      implicit none
      real, intent(inout) :: tsort
      integer, intent(inout) :: irc
      real, dimension(:,:,:), intent(inout) :: ppart
      real, dimension(:,:,:), intent(inout) :: ppbuff
      real, dimension(:,:), intent(inout) :: sbufl, sbufr
      integer, dimension(:,:), intent(inout) :: ncl
      integer, dimension(:,:,:), intent(in) :: ihole
      integer, dimension(:,:), intent(inout) :: ncll, nclr
! local data
      integer :: idimp, nppmx, npbmx, nbmax, mx1, ntmax, myp1
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      idimp = size(ppart,1); nppmx = size(ppart,2)
      npbmx = size(ppbuff,2); nbmax = size(sbufl,2)
      mx1 = size(ncll,2)
      ntmax = size(ihole,2) - 1; myp1 = size(ihole,3)/mx1
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call PPPORDERF2LA(ppart,ppbuff,sbufl,sbufr,ncl,ihole,ncll,nclr,   &
     &idimp,nppmx,mx1,myp1,npbmx,ntmax,nbmax,irc)
! record time
      call dtimer(dtime,itime,1)
      tsort = tsort + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Performs second part of particle reordering into tiles
      !>
      !> @param[in,out] ppart tiled particle array: ppart(1:2,n,m) = position x, y and
      !>        ppart(3:5,n,m) = velocity (momentum if relativistic) of particle n in tile m
      !> @param[in] ppbuff buffer for particles leaving tiles, ppbuff(i,n,k) =
      !>        coordinate i of particle n in tile k
      !> @param[in] rbufl buffer for particles received from the lower MPI process
      !> @param[in] rbufr buffer for particles received from the upper MPI process
      !> @param[in,out] kpic number of particles in each tile
      !> @param[in] ncl ncl(i,k) = number of particles leaving tile k in direction i (i
      !>        = 1..8)
      !> @param[in] ihole ihole(1,:,k) = location of the hole left by a particle
      !>        leaving tile k, ihole(2,:,k) = its destination; ihole(1,1,k) = number of holes
      !> @param[in] mcll offsets and counts of particles received from the lower MPI
      !>        process, by tile
      !> @param[in] mclr offsets and counts of particles received from the upper MPI
      !>        process, by tile
      !> @param[in,out] tsort accumulated time spent sorting particles by tile
      !> @param[in,out] irc error code, returned \> 0 (required size) if an array
      !>        overflows, otherwise unchanged
      subroutine mporder2b(ppart,ppbuff,rbufl,rbufr,kpic,ncl,ihole,mcll,&
     &mclr,tsort,irc)
! performs second part of particle reordering into tiles
      implicit none
      real, intent(inout) :: tsort
      integer, intent(inout) :: irc
      real, dimension(:,:,:), intent(inout) :: ppart
      real, dimension(:,:,:), intent(in) :: ppbuff
      real, dimension(:,:), intent(in) :: rbufl, rbufr
      integer, dimension(:), intent(inout) :: kpic
      integer, dimension(:,:), intent(in) :: ncl
      integer, dimension(:,:,:), intent(in) :: ihole
      integer, dimension(:,:), intent(in) :: mcll, mclr
! local data
      integer :: idimp, nppmx, npbmx, nbmax, mx1, ntmax, myp1
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      idimp = size(ppart,1); nppmx = size(ppart,2)
      npbmx = size(ppbuff,2); nbmax = size(rbufl,2)
      mx1 = size(mcll,2)
      ntmax = size(ihole,2) - 1; myp1 = size(kpic,1)/mx1
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call PPPORDER2LB(ppart,ppbuff,rbufl,rbufr,kpic,ncl,ihole,mcll,mclr&
     &,idimp,nppmx,mx1,myp1,npbmx,ntmax,nbmax,irc)
! record time
      call dtimer(dtime,itime,1)
      tsort = tsort + real(dtime)
      end subroutine
!
      end module
