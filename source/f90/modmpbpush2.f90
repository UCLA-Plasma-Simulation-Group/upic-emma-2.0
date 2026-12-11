!> @file modmpbpush2.f90
!> @brief Fortran 90 wrappers (module modmpbpush2) for the particle push and charge deposit of libmpbpush2.f.

!-----------------------------------------------------------------------
!
      !> @brief Fortran90 wrappers to 2d MPI/OpenMP PIC library libmpbpush2.f mpmovin2
      !> reorder and copy particles to ordered array calls PPPMOVIN2L mpcopyout2 copy
      !> ordered particles to unordered array calls PPPCOPYOUT mpcheck2 verify
      !> particles are all in correct tiles calls PPPCHECK2L mppost2 deposits charge
      !> density calls PPGPPOST2L mpbpush2 push magnetized particles calls PPGBPPUSH23L
      !> mpbpushf2 push magnetized particles and determine which particles are leaving
      !> tile calls PPGBPPUSHF23L mprbpush2 push relativistic, magnetized particles
      !> calls PPGRBPPUSH23L mprbpushf2 push relativistic, magnetized particles and
      !> determine which particles are leaving tile calls PPGRBPPUSHF23L wmpbpush2
      !> generic procedure to push magnetized particles calls mprbpushf2, mpbpushf2,
      !> mprbpush2, or mpbpush2
      !>
      !> @author Viktor k. decyk, ucla
      module modmpbpush2
!
! Fortran90 wrappers to 2d MPI/OpenMP PIC library libmpbpush2.f
! mpmovin2 reorder and copy particles to ordered array
!          calls PPPMOVIN2L
! mpcopyout2 copy ordered particles to unordered array
!            calls PPPCOPYOUT
! mpcheck2 verify particles are all in correct tiles
!          calls PPPCHECK2L
! mppost2 deposits charge density
!         calls PPGPPOST2L
! mpbpush2 push magnetized particles
!          calls PPGBPPUSH23L
! mpbpushf2 push magnetized particles and determine which particles are
!           leaving tile
!           calls PPGBPPUSHF23L
! mprbpush2 push relativistic, magnetized particles
!           calls PPGRBPPUSH23L
! mprbpushf2 push relativistic, magnetized particles and determine which
!            particles are leaving tile
!            calls PPGRBPPUSHF23L
! wmpbpush2 generic procedure to push magnetized particles
!           calls mprbpushf2, mpbpushf2, mprbpush2, or mpbpush2
! written by viktor k. decyk, ucla
! copyright 2016, regents of the university of california
! update: january 29, 2016
!
      use libmpbpush2_h
      implicit none
!
      contains  
!
!-----------------------------------------------------------------------
!      subroutine mpmovin2(part,ppart,kpic,npp,noff,mx,my,mx1,irc)             ! M. Touati
      !> @brief Order particles in part by tiles and copy to ppart store number of
      !> particles in each tile in kpic
      !>
      !> @param[in] part particle array, part(1:idimp,n): part(1:2,n) = position x, y
      !>        and part(3:5,n) = velocity (momentum if relativistic) of particle n
      !> @param[in,out] ppart tiled particle array: ppart(1:2,n,m) = position x, y and
      !>        ppart(3:5,n,m) = velocity (momentum if relativistic) of particle n in tile m
      !> @param[in,out] kpic number of particles in each tile
      !> @param[in] npp number of particles in this partition
      !> @param[in] noff lowermost global grid point (in y) of this particle partition
      !> @param[in] mx number of grid cells in a sorting tile in x
      !> @param[in] my number of grid cells in a sorting tile in y
      !> @param[in] mx1 number of tiles in x, (nx - 1)/mx + 1
      !> @param[in] delta delta(1), delta(2) = cell size in x and y
      !> @param[in,out] irc error code, returned \> 0 (required size) if an array
      !>        overflows, otherwise unchanged
      subroutine mpmovin2(part,ppart,kpic,npp,noff,mx,my,mx1,delta,irc)        ! M. Touati
! order particles in part by tiles and copy to ppart
! store number of particles in each tile in kpic
      implicit none
      integer, intent(in) :: mx, my, mx1
      integer, intent(in) :: npp, noff
      integer, intent(inout) :: irc
      real, dimension(:,:), intent(in) :: part
      real, dimension(:,:,:), intent(inout) :: ppart
      integer, dimension(:), intent(inout) :: kpic
      real, dimension(:), intent(in) :: delta                                  ! M. Touati
! local data
      integer :: idimp, npmax, nppmx, mxyp1
! extract dimensions
      idimp = size(part,1); npmax = size(part,2)
      nppmx = size(ppart,2)
      mxyp1 = size(kpic,1)
! call low level procedure
!      call PPPMOVIN2L(part,ppart,kpic,npp,noff,nppmx,idimp,npmax,mx,my, &
!     &mx1,mxyp1,irc)                                                          ! M. Touati
      call PPPMOVIN2L(part,ppart,kpic,npp,noff,nppmx,idimp,npmax,mx,my, &
     &mx1,mxyp1,delta,irc)                                                     ! M. Touati
! check for errors
      if (irc /= 0) then
         write (*,*) 'mpmovin2 overflow error, irc=', irc
         call PPABORT()
         stop
      endif
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Copy ordered particles in array ppart to unordered array part store
      !> total particle number in npp
      !>
      !> @param[in,out] part particle array, part(1:idimp,n): part(1:2,n) = position x,
      !>        y and part(3:5,n) = velocity (momentum if relativistic) of particle n
      !> @param[in] ppart tiled particle array: ppart(1:2,n,m) = position x, y and
      !>        ppart(3:5,n,m) = velocity (momentum if relativistic) of particle n in tile m
      !> @param[in] kpic number of particles in each tile
      !> @param[in,out] npp number of particles in this partition
      !> @param[in,out] irc error code, returned \> 0 (required size) if an array
      !>        overflows, otherwise unchanged
      subroutine mpcopyout2(part,ppart,kpic,npp,irc)
! copy ordered particles in array ppart to unordered array part
! store total particle number in npp
      implicit none
      integer, intent(inout) :: npp, irc
      real, dimension(:,:), intent(inout) :: part
      real, dimension(:,:,:), intent(in) :: ppart
      integer, dimension(:), intent(in) :: kpic
! local data
      integer :: idimp, npmax, nppmx, mxyp1
! extract dimensions
      idimp = size(part,1); npmax = size(part,2)
      nppmx = size(ppart,2)
      mxyp1 = size(kpic,1)
! call low level procedure
      call PPPCOPYOUT2(part,ppart,kpic,npp,npmax,nppmx,idimp,mxyp1,irc)
      end subroutine
!
!-----------------------------------------------------------------------
!      subroutine mpcheck2(ppart,kpic,noff,nyp,nx,mx,my,mx1,irc)               ! M. Touati
      !> @brief Perform a sanity check to make sure particles ordered by tiles are all
      !> within bounds
      !>
      !> @param[in] ppart tiled particle array: ppart(1:2,n,m) = position x, y and
      !>        ppart(3:5,n,m) = velocity (momentum if relativistic) of particle n in tile m
      !> @param[in] kpic number of particles in each tile
      !> @param[in] noff lowermost global grid point (in y) of this particle partition
      !> @param[in] nyp number of primary (complete) grid points in y in this particle
      !>        partition
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] mx number of grid cells in a sorting tile in x
      !> @param[in] my number of grid cells in a sorting tile in y
      !> @param[in] mx1 number of tiles in x, (nx - 1)/mx + 1
      !> @param nypmx maximum size of the particle partition in y, including guard
      !>        cells
      !> @param x x(i) = (i-1)*delta(1), position of grid point i in x (size nx+2)
      !> @param yp yp(j) = y(j+noff), y position of local grid point j of this
      !>        partition
      !> @param[in,out] irc error code, returned \> 0 (required size) if an array
      !>        overflows, otherwise unchanged
      subroutine mpcheck2(ppart,kpic,noff,nyp,nx,mx,my,mx1,nypmx,x,yp,irc)     ! M. Touati
! perform a sanity check to make sure particles ordered by tiles are all
! within bounds.
      implicit none
      integer, intent(in) :: nx, mx, my, mx1
      integer, intent(in) :: noff, nyp
      integer, intent(inout) :: irc
      real, dimension(:,:,:), intent(in) :: ppart
      integer, dimension(:), intent(in) :: kpic
      integer :: nypmx                                                         ! M. Touati
      real, dimension(:) :: x, yp                                              ! M. Touati
! local data
      integer :: idimp, nppmx, myp1
! extract dimensions
      idimp = size(ppart,1); nppmx = size(ppart,2)
      myp1 = size(kpic,1)/mx1
! call low level procedure
!      call PPPCHECK2L(ppart,kpic,noff,nyp,idimp,nppmx,nx,mx,my,mx1,myp1,&
!     &irc)                                                                    ! M. Touati
      call PPPCHECK2L(ppart,kpic,noff,nyp,idimp,nppmx,nx,mx,my,mx1,myp1,&
     &nypmx,x,yp,irc)                                                          ! M. Touati
! check error
      if (irc /= 0) then
         write (*,*) 'mpcheck2 error: irc=', irc
         call PPABORT()
         stop
      endif
      end subroutine
!
!-----------------------------------------------------------------------
!      subroutine mppost2(ppart,q,kpic,noff,qm,tdpost,mx,my,mx1)               ! M. Touati
      !> @brief Deposit charge
      !>
      !> @param[in] ppart tiled particle array: ppart(1:2,n,m) = position x, y and
      !>        ppart(3:5,n,m) = velocity (momentum if relativistic) of particle n in tile m
      !> @param[in,out] q charge density with guard cells, q(nxe,nypmx)
      !> @param[in] kpic number of particles in each tile
      !> @param[in] noff lowermost global grid point (in y) of this particle partition
      !> @param[in] qm charge per particle, in units of e (negative for electrons)
      !> @param[in,out] tdpost accumulated time spent in the charge deposit
      !> @param[in] mx number of grid cells in a sorting tile in x
      !> @param[in] my number of grid cells in a sorting tile in y
      !> @param[in] mx1 number of tiles in x, (nx - 1)/mx + 1
      !> @param[in] x x(i) = (i-1)*delta(1), position of grid point i in x (size nx+2)
      !> @param[in] yp yp(j) = y(j+noff), y position of local grid point j of this
      !>        partition
      !> @param[in] delta delta(1), delta(2) = cell size in x and y
      subroutine mppost2(ppart,q,kpic,noff,qm,tdpost,mx,my,mx1,x,yp,delta)     ! M. Touati
! deposit charge
      implicit none
      integer, intent(in) :: mx, my, mx1
      integer, intent(in) :: noff
      real, intent(in) :: qm
      real, intent(inout) :: tdpost
      real, dimension(:,:,:), intent(in) :: ppart
      real, dimension(:,:), intent(inout) :: q
      integer, dimension(:), intent(in) :: kpic
      real, dimension(:), intent(in) :: x, yp, delta                           ! M. Touati 
! local data
      integer :: idimp, nppmx, nxv, nypmx, mxyp1
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      idimp = size(ppart,1); nppmx = size(ppart,2)
      nxv = size(q,1); nypmx = size(q,2)
      mxyp1 = size(kpic,1)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
!      call PPGPPOST2L(ppart,q,kpic,noff,qm,idimp,nppmx,mx,my,nxv,nypmx, &
!     &mx1,mxyp1)                                                              ! M. Touati
      call PPGPPOST2L(ppart,q,kpic,noff,qm,idimp,nppmx,mx,my,nxv,nypmx, &
     &mx1,mxyp1,x,yp,delta)                                                    ! M. Touati
! record time
      call dtimer(dtime,itime,1)
      tdpost = tdpost + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
!      subroutine mpbpush2(ppart,fxy,bxy,kpic,noff,nyp,qbm,dt,dtc,ek,    &
!     &tpush,nx,ny,mx,my,mx1,ipbc)                                             ! M. Touati
      !> @brief Push magnetized particles with 2d electromagnetic fields
      !>
      !> @param[in,out] ppart tiled particle array: ppart(1:2,n,m) = position x, y and
      !>        ppart(3:5,n,m) = velocity (momentum if relativistic) of particle n in tile m
      !> @param[in] fxy electric field (force/charge), fxy(1:3,...) = x, y, z
      !>        components
      !> @param[in] bxy magnetic field, bxy(1:3,...) = x, y, z components
      !> @param[in] kpic number of particles in each tile
      !> @param[in] noff lowermost global grid point (in y) of this particle partition
      !> @param[in] nyp number of primary (complete) grid points in y in this particle
      !>        partition
      !> @param[in] ci reciprocal of the speed of light, 1/c
      !> @param[in] qbm particle charge/mass ratio
      !> @param[in] dt time step
      !> @param[in] dtc time step used to advance the particle positions
      !> @param[in,out] ek kinetic energy of the particles, accumulated (mass factored
      !>        out)
      !> @param[in,out] tpush accumulated time spent in the particle push
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] mx number of grid cells in a sorting tile in x
      !> @param[in] my number of grid cells in a sorting tile in y
      !> @param[in] mx1 number of tiles in x, (nx - 1)/mx + 1
      !> @param[in] x x(i) = (i-1)*delta(1), position of grid point i in x (size nx+2)
      !> @param[in] y y(j) = (j-1)*delta(2), position of grid point j in y over the
      !>        whole box (size ny+2)
      !> @param[in] delta delta(1), delta(2) = cell size in x and y
      !> @param[in] ipbc particle boundary condition: 0 = none, 1 = 2D periodic, 2 = 2D
      !>        reflecting, 3 = mixed reflecting/periodic
      subroutine mpbpush2(ppart,fxy,bxy,kpic,noff,nyp,ci,qbm,dt,dtc,ek,  &
     &tpush,nx,ny,mx,my,mx1,x,y,delta,ipbc)                                    ! M. Touati
! push magnetized particles with 2d electromagnetic fields
      implicit none
      integer, intent(in) :: nx, ny, mx, my, mx1, ipbc
      integer, intent(in) :: noff, nyp
      real, intent(in) :: ci, qbm, dt, dtc
      real, intent(inout) :: ek, tpush
      real, dimension(:,:,:), intent(inout) :: ppart
      real, dimension(:,:,:), intent(in) :: fxy, bxy
      integer, dimension(:), intent(in) :: kpic
      real, dimension(:), intent(in) :: x, y, delta                            ! M. Touati
! local data
      integer :: idimp, nppmx, nxv, nypmx, mxyp1
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      idimp = size(ppart,1); nppmx = size(ppart,2)
      nxv = size(fxy,2); nypmx = size(fxy,3)
      mxyp1 = size(kpic,1)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
!      call PPGBPPUSH23L(ppart,fxy,bxy,kpic,noff,nyp,qbm,dt,dtc,ek,idimp,&
!     &nppmx,nx,ny,mx,my,nxv,nypmx,mx1,mxyp1,ipbc)                             ! M. Touati
      call PPGBPPUSH23L(ppart,fxy,bxy,kpic,noff,nyp,ci,qbm,dt,dtc,ek,   &
     &idimp,nppmx,nx,ny,mx,my,nxv,nypmx,mx1,mxyp1,x,y,delta,ipbc)                    ! M. Touati
! record time
      call dtimer(dtime,itime,1)
      tpush = tpush + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
!      subroutine mpbpushf2(ppart,fxy,bxy,kpic,ncl,ihole,noff,nyp,qbm,dt,&
!     &dtc,ek,tpush,nx,ny,mx,my,mx1,irc)                                       ! M. Touati
      !> @brief Push magnetized particles with 2d electromagnetic fields determine
      !> which particles are leaving tile
      !>
      !> @param[in,out] ppart tiled particle array: ppart(1:2,n,m) = position x, y and
      !>        ppart(3:5,n,m) = velocity (momentum if relativistic) of particle n in tile m
      !> @param[in] fxy electric field (force/charge), fxy(1:3,...) = x, y, z
      !>        components
      !> @param[in] bxy magnetic field, bxy(1:3,...) = x, y, z components
      !> @param[in] kpic number of particles in each tile
      !> @param[in,out] ncl ncl(i,k) = number of particles leaving tile k in direction
      !>        i (i = 1..8)
      !> @param[in,out] ihole ihole(1,:,k) = location of the hole left by a particle
      !>        leaving tile k, ihole(2,:,k) = its destination; ihole(1,1,k) = number of holes
      !> @param[in] noff lowermost global grid point (in y) of this particle partition
      !> @param[in] nyp number of primary (complete) grid points in y in this particle
      !>        partition
      !> @param[in] ci reciprocal of the speed of light, 1/c
      !> @param[in] qbm particle charge/mass ratio
      !> @param[in] dt time step
      !> @param[in] dtc time step used to advance the particle positions
      !> @param[in,out] ek kinetic energy of the particles, accumulated (mass factored
      !>        out)
      !> @param[in,out] tpush accumulated time spent in the particle push
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] mx number of grid cells in a sorting tile in x
      !> @param[in] my number of grid cells in a sorting tile in y
      !> @param[in] mx1 number of tiles in x, (nx - 1)/mx + 1
      !> @param[in] x x(i) = (i-1)*delta(1), position of grid point i in x (size nx+2)
      !> @param[in] y y(j) = (j-1)*delta(2), position of grid point j in y over the
      !>        whole box (size ny+2)
      !> @param[in] delta delta(1), delta(2) = cell size in x and y
      !> @param[in,out] irc error code, returned \> 0 (required size) if an array
      !>        overflows, otherwise unchanged
      subroutine mpbpushf2(ppart,fxy,bxy,kpic,ncl,ihole,noff,nyp,ci,qbm,&
     &dt,dtc,ek,tpush,nx,ny,mx,my,mx1,x,y,delta,irc)                           ! M. Touati
! push magnetized particles with 2d electromagnetic fields
! determine which particles are leaving tile
      implicit none
      integer, intent(in) :: nx, ny, mx, my, mx1
      integer, intent(in) :: noff, nyp
      integer, intent(inout) :: irc
      real, intent(in) :: ci, qbm, dt, dtc
      real, intent(inout) :: ek, tpush
      real, dimension(:,:,:), intent(inout)  :: ppart
      real, dimension(:,:,:), intent(in) :: fxy, bxy
      integer, dimension(:), intent(in) :: kpic
      integer, dimension(:,:), intent(inout)  :: ncl
      integer, dimension(:,:,:), intent(inout)  :: ihole
      real, dimension(:), intent(in) :: x, y, delta                            ! M. Touati
! local data
      integer :: idimp, nppmx, nxv, nypmx, mxyp1, ntmax
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      idimp = size(ppart,1); nppmx = size(ppart,2)
      nxv = size(fxy,2); nypmx = size(fxy,3)
      mxyp1 = size(kpic,1); ntmax = size(ihole,2) - 1
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
!      call PPGBPPUSHF23L(ppart,fxy,bxy,kpic,ncl,ihole,noff,nyp,qbm,dt,  &
!     &dtc,ek,idimp,nppmx,nx,ny,mx,my,nxv,nypmx,mx1,mxyp1,ntmax,irc)           ! M. Touati
      call PPGBPPUSHF23L(ppart,fxy,bxy,kpic,ncl,ihole,noff,nyp,ci,qbm,  &
     &dt,dtc,ek,idimp,nppmx,nx,ny,mx,my,nxv,nypmx,mx1,mxyp1,ntmax,x,y,     &
     &delta,irc)                                                               ! M. Touati
! record time
      call dtimer(dtime,itime,1)
      tpush = tpush + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
!      subroutine mprbpush2(ppart,fxy,bxy,kpic,noff,nyp,qbm,dt,dtc,ci,ek,&
!     &tpush,nx,ny,mx,my,mx1,ipbc)                                             ! M. Touati
      !> @brief Push relativistic, magnetized particles with 2d electromagnetic fields
      !>
      !> @param[in,out] ppart tiled particle array: ppart(1:2,n,m) = position x, y and
      !>        ppart(3:5,n,m) = velocity (momentum if relativistic) of particle n in tile m
      !> @param[in] fxy electric field (force/charge), fxy(1:3,...) = x, y, z
      !>        components
      !> @param[in] bxy magnetic field, bxy(1:3,...) = x, y, z components
      !> @param[in] kpic number of particles in each tile
      !> @param[in] noff lowermost global grid point (in y) of this particle partition
      !> @param[in] nyp number of primary (complete) grid points in y in this particle
      !>        partition
      !> @param[in] qbm particle charge/mass ratio
      !> @param[in] dt time step
      !> @param[in] dtc time step used to advance the particle positions
      !> @param[in] ci reciprocal of the speed of light, 1/c
      !> @param[in,out] ek kinetic energy of the particles, accumulated (mass factored
      !>        out)
      !> @param[in,out] tpush accumulated time spent in the particle push
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] mx number of grid cells in a sorting tile in x
      !> @param[in] my number of grid cells in a sorting tile in y
      !> @param[in] mx1 number of tiles in x, (nx - 1)/mx + 1
      !> @param[in] x x(i) = (i-1)*delta(1), position of grid point i in x (size nx+2)
      !> @param[in] y y(j) = (j-1)*delta(2), position of grid point j in y over the
      !>        whole box (size ny+2)
      !> @param[in] delta delta(1), delta(2) = cell size in x and y
      !> @param[in] ipbc particle boundary condition: 0 = none, 1 = 2D periodic, 2 = 2D
      !>        reflecting, 3 = mixed reflecting/periodic
      subroutine mprbpush2(ppart,fxy,bxy,kpic,noff,nyp,qbm,dt,dtc,ci,ek,&
     &tpush,nx,ny,mx,my,mx1,x,y,delta,ipbc)                                    ! M. Touati
! push relativistic, magnetized particles with 2d electromagnetic fields
      implicit none
      integer, intent(in) :: nx, ny, mx, my, mx1, ipbc
      integer, intent(in) :: noff, nyp
      real, intent(in) :: qbm, dt, dtc, ci
      real, intent(inout) :: ek, tpush
      real, dimension(:,:,:), intent(inout) :: ppart
      real, dimension(:,:,:), intent(in) :: fxy, bxy
      integer, dimension(:), intent(in) :: kpic
      real, dimension(:), intent(in) :: x, y, delta                            ! M. Touati
! local data
      integer :: idimp, nppmx, nxv, nypmx, mxyp1
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      idimp = size(ppart,1); nppmx = size(ppart,2)
      nxv = size(fxy,2); nypmx = size(fxy,3)
      mxyp1 = size(kpic,1)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
!      call PPGRBPPUSH23L(ppart,fxy,bxy,kpic,noff,nyp,qbm,dt,dtc,ci,ek,  &
!     &idimp,nppmx,nx,ny,mx,my,nxv,nypmx,mx1,mxyp1,ipbc)                       ! M. Touati
      call PPGRBPPUSH23L(ppart,fxy,bxy,kpic,noff,nyp,qbm,dt,dtc,ci,ek,  &
     &idimp,nppmx,nx,ny,mx,my,nxv,nypmx,mx1,mxyp1,x,y,delta,ipbc)              ! M. Touati
! record time
      call dtimer(dtime,itime,1)
      tpush = tpush + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
!      subroutine mprbpushf2(ppart,fxy,bxy,kpic,ncl,ihole,noff,nyp,qbm,dt&
!     &,dtc,ci,ek,tpush,nx,ny,mx,my,mx1,irc)                                   ! M. Touati
      !> @brief Push relativistic, magnetized particles with 2d electromagnetic fields
      !> determine which particles are leaving tile
      !>
      !> @param[in,out] ppart tiled particle array: ppart(1:2,n,m) = position x, y and
      !>        ppart(3:5,n,m) = velocity (momentum if relativistic) of particle n in tile m
      !> @param[in] fxy electric field (force/charge), fxy(1:3,...) = x, y, z
      !>        components
      !> @param[in] bxy magnetic field, bxy(1:3,...) = x, y, z components
      !> @param[in] kpic number of particles in each tile
      !> @param[in,out] ncl ncl(i,k) = number of particles leaving tile k in direction
      !>        i (i = 1..8)
      !> @param[in,out] ihole ihole(1,:,k) = location of the hole left by a particle
      !>        leaving tile k, ihole(2,:,k) = its destination; ihole(1,1,k) = number of holes
      !> @param[in] noff lowermost global grid point (in y) of this particle partition
      !> @param[in] nyp number of primary (complete) grid points in y in this particle
      !>        partition
      !> @param[in] qbm particle charge/mass ratio
      !> @param[in] dt time step
      !> @param[in] dtc time step used to advance the particle positions
      !> @param[in] ci reciprocal of the speed of light, 1/c
      !> @param[in,out] ek kinetic energy of the particles, accumulated (mass factored
      !>        out)
      !> @param[in,out] tpush accumulated time spent in the particle push
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] mx number of grid cells in a sorting tile in x
      !> @param[in] my number of grid cells in a sorting tile in y
      !> @param[in] mx1 number of tiles in x, (nx - 1)/mx + 1
      !> @param[in] x x(i) = (i-1)*delta(1), position of grid point i in x (size nx+2)
      !> @param[in] y y(j) = (j-1)*delta(2), position of grid point j in y over the
      !>        whole box (size ny+2)
      !> @param[in] delta delta(1), delta(2) = cell size in x and y
      !> @param[in,out] irc error code, returned \> 0 (required size) if an array
      !>        overflows, otherwise unchanged
      subroutine mprbpushf2(ppart,fxy,bxy,kpic,ncl,ihole,noff,nyp,qbm,dt&
     &,dtc,ci,ek,tpush,nx,ny,mx,my,mx1,x,y,delta,irc)                          ! M. Touati
! push relativistic, magnetized particles with 2d electromagnetic fields
! determine which particles are leaving tile
      implicit none
      integer, intent(in) :: nx, ny, mx, my, mx1
      integer, intent(in) :: noff, nyp
      integer, intent(inout) :: irc
      real, intent(in) :: qbm, dt, dtc, ci
      real, intent(inout) :: ek, tpush
      real, dimension(:,:,:), intent(inout)  :: ppart
      real, dimension(:,:,:), intent(in) :: fxy, bxy
      integer, dimension(:), intent(in) :: kpic
      integer, dimension(:,:), intent(inout)  :: ncl
      integer, dimension(:,:,:), intent(inout)  :: ihole
      real, dimension(:), intent(in) :: x, y, delta                            ! M. Touati
! local data
      integer :: idimp, nppmx, nxv, nypmx, mxyp1, ntmax
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      idimp = size(ppart,1); nppmx = size(ppart,2)
      nxv = size(fxy,2); nypmx = size(fxy,3)
      mxyp1 = size(kpic,1); ntmax = size(ihole,2) - 1
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
!      call PPGRBPPUSHF23L(ppart,fxy,bxy,kpic,ncl,ihole,noff,nyp,qbm,dt, &
!     &dtc,ci,ek,idimp,nppmx,nx,ny,mx,my,nxv,nypmx,mx1,mxyp1,ntmax,irc)        ! M. Touati
      call PPGRBPPUSHF23L(ppart,fxy,bxy,kpic,ncl,ihole,noff,nyp,qbm,dt, &
     &dtc,ci,ek,idimp,nppmx,nx,ny,mx,my,nxv,nypmx,mx1,mxyp1,ntmax,x,y,  &
     &delta,irc)                                                               ! M. Touati
! record time
      call dtimer(dtime,itime,1)
      tpush = tpush + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
!      subroutine wmpbpush2(ppart,fxy,bxy,kpic,ncl,ihole,noff,nyp,qbm,dt,&
!     &dtc,ci,ek,tpush,nx,ny,mx,my,mx1,ipbc,relativity,list,irc)               ! M. Touati
      !> @brief Generic procedure to push magnetized particles
      !>
      !> @param[in,out] ppart tiled particle array: ppart(1:2,n,m) = position x, y and
      !>        ppart(3:5,n,m) = velocity (momentum if relativistic) of particle n in tile m
      !> @param[in] fxy electric field (force/charge), fxy(1:3,...) = x, y, z
      !>        components
      !> @param[in] bxy magnetic field, bxy(1:3,...) = x, y, z components
      !> @param[in] kpic number of particles in each tile
      !> @param[in,out] ncl ncl(i,k) = number of particles leaving tile k in direction
      !>        i (i = 1..8)
      !> @param[in,out] ihole ihole(1,:,k) = location of the hole left by a particle
      !>        leaving tile k, ihole(2,:,k) = its destination; ihole(1,1,k) = number of holes
      !> @param[in] noff lowermost global grid point (in y) of this particle partition
      !> @param[in] nyp number of primary (complete) grid points in y in this particle
      !>        partition
      !> @param[in] qbm particle charge/mass ratio
      !> @param[in] dt time step
      !> @param[in] dtc time step used to advance the particle positions
      !> @param[in] ci reciprocal of the speed of light, 1/c
      !> @param[in,out] ek kinetic energy of the particles, accumulated (mass factored
      !>        out)
      !> @param[in,out] tpush accumulated time spent in the particle push
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] mx number of grid cells in a sorting tile in x
      !> @param[in] my number of grid cells in a sorting tile in y
      !> @param[in] mx1 number of tiles in x, (nx - 1)/mx + 1
      !> @param[in] ipbc particle boundary condition: 0 = none, 1 = 2D periodic, 2 = 2D
      !>        reflecting, 3 = mixed reflecting/periodic
      !> @param[in] relativity relativity flag: 1 = relativistic (ppart(3:5) hold
      !>        momenta), 0 = non-relativistic
      !> @param[in] list if .true., the list of particles leaving each tile (ncl,
      !>        ihole) is built during the push or deposit
      !> @param[in] x x(i) = (i-1)*delta(1), position of grid point i in x (size nx+2)
      !> @param[in] y y(j) = (j-1)*delta(2), position of grid point j in y over the
      !>        whole box (size ny+2)
      !> @param[in] delta delta(1), delta(2) = cell size in x and y
      !> @param[in,out] irc error code, returned \> 0 (required size) if an array
      !>        overflows, otherwise unchanged
      subroutine wmpbpush2(ppart,fxy,bxy,kpic,ncl,ihole,noff,nyp,qbm,dt,&
     &dtc,ci,ek,tpush,nx,ny,mx,my,mx1,ipbc,relativity,list,x,y,delta,irc)      ! M. Touati
! generic procedure to push magnetized particles
! list = (true,false) = list of particles leaving tiles found in push
      implicit none
      integer, intent(in) :: nx, ny, mx, my, mx1, ipbc, relativity
      integer, intent(in) :: noff, nyp
      integer, intent(inout) :: irc
      logical, intent(in) :: list
      real, intent(in) :: qbm, dt, dtc, ci
      real, intent(inout) :: ek, tpush
      real, dimension(:,:,:), intent(inout)  :: ppart
      real, dimension(:,:,:), intent(in) :: fxy, bxy
      integer, dimension(:), intent(in) :: kpic
      integer, dimension(:,:), intent(inout)  :: ncl
      integer, dimension(:,:,:), intent(inout)  :: ihole
      real, dimension(:), intent(in) :: x, y, delta                            ! M. Touati
! also calculate list of particles leaving tile
      if (list) then
! updates ppart, wke, ncl, ihole, irc
         if (relativity==1) then
!            call mprbpushf2(ppart,fxy,bxy,kpic,ncl,ihole,noff,nyp,qbm,dt&
!     &,dtc,ci,ek,tpush,nx,ny,mx,my,mx1,irc)                                   ! M. Touati
            call mprbpushf2(ppart,fxy,bxy,kpic,ncl,ihole,noff,nyp,qbm,dt&
     &,dtc,ci,ek,tpush,nx,ny,mx,my,mx1,x,y,delta,irc)                          ! M. Touati
         else
!            call mpbpushf2(ppart,fxy,bxy,kpic,ncl,ihole,noff,nyp,qbm,dt,&
!     &dtc,ek,tpush,nx,ny,mx,my,mx1,irc)                                       ! M. Touati
            call mpbpushf2(ppart,fxy,bxy,kpic,ncl,ihole,noff,nyp,ci,qbm,&
     &dt,dtc,ek,tpush,nx,ny,mx,my,mx1,x,y,delta,irc)                              ! M. Touati
         endif
! do not also calculate list of particles leaving tile
      else
! updates ppart and wke
         if (relativity==1) then
!            call mprbpush2(ppart,fxy,bxy,kpic,noff,nyp,qbm,dt,dtc,ci,ek,&
!     &tpush,nx,ny,mx,my,mx1,ipbc)                                             ! M. Touati
            call mprbpush2(ppart,fxy,bxy,kpic,noff,nyp,qbm,dt,dtc,ci,ek,&
     &tpush,nx,ny,mx,my,mx1,x,y,delta,ipbc)                                    ! M. Touati
         else
!            call mpbpush2(ppart,fxy,bxy,kpic,noff,nyp,qbm,dt,dtc,ek,    &
!     &tpush,nx,ny,mx,my,mx1,ipbc)                                             ! M. Touati
            call mpbpush2(ppart,fxy,bxy,kpic,noff,nyp,ci,qbm,dt,dtc,ek, &
     &tpush,nx,ny,mx,my,mx1,x,y,delta,ipbc)                                    ! M. Touati
         endif
      endif
      end subroutine
!
      end module
