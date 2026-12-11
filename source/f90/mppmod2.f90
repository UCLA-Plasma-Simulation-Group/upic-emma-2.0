!> @file mppmod2.f90
!> @brief Higher-level MPI communication wrappers (module mppmod2): guard cells, field moves, transposes and particle moves.

!-----------------------------------------------------------------------
!
      !> @brief Fortran90 wrappers to 2d MPI/OpenMP PIC library mpplib2.f90 these
      !> wrappers encapulate MPI communications mpcguard2 copies scalar data to guard
      !> cells calls PPNCGUARD2L mpncguard2 copies vector data to guard cells calls
      !> PPNCGUARD2L mpnaguard2 adds scalar data from guard cells calls PPNAGUARD2L
      !> mpnacguard2 adds vector data from guard cells calls PPNACGUARD2L mpfmove2
      !> moves scalar grids into appropriate spatial regions calls PPFMOVE2 mpfnmove2
      !> moves vector grids into appropriate spatial regions calls PPFMOVE2 mpmove2
      !> moves particles into appropriate spatial regions calls PPPMOVE2
      !>
      !> @author Viktor k. decyk, ucla
      module mppmod2
!
! Fortran90 wrappers to 2d MPI/OpenMP PIC library mpplib2.f90
! these wrappers encapulate MPI communications
! mpcguard2 copies scalar data to guard cells
!           calls PPNCGUARD2L
! mpncguard2 copies vector data to guard cells
!            calls PPNCGUARD2L
! mpnaguard2 adds scalar data from guard cells
!            calls PPNAGUARD2L
! mpnacguard2 adds vector data from guard cells
!             calls PPNACGUARD2L
! mpfmove2 moves scalar grids into appropriate spatial regions
!          calls PPFMOVE2
! mpfnmove2 moves vector grids into appropriate spatial regions
!           calls PPFMOVE2
! mpmove2 moves particles into appropriate spatial regions
!         calls PPPMOVE2
! written by viktor k. decyk, ucla
! copyright 2016, regents of the university of california
! update: february 9, 2016
!
      use mpplib2
      implicit none
!
! scr = guard cell buffer received from nearby processors
      real, dimension(:), allocatable  :: scr
      integer :: szscr = 0
! fbuf = scratch memory for field manager
      real, dimension(:,:), allocatable :: fbuf
      integer :: szfbuf = 0
      save
!
      private :: fbuf, scr, szscr, szfbuf
!
      contains
!
!-----------------------------------------------------------------------
      !> @brief Copies scalar data to guard cells in non-uniform partitions
      !>
      !> @param[in,out] f field array (see the routine description for its layout)
      !> @param[in] nyp number of primary (complete) grid points in y in this particle
      !>        partition
      !> @param[in,out] tguard accumulated time spent in guard-cell operations
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      !> @param[in] nvp number of MPI processes
      subroutine mpcguard2(f,nyp,tguard,kstrt,nvp)
! copies scalar data to guard cells in non-uniform partitions
      implicit none
      integer, intent(in) :: nyp, kstrt, nvp
      real, intent(inout) :: tguard
      real, dimension(:,:), intent(inout) :: f
! local data
      integer :: nxv, nypmx
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      nxv = size(f,1); nypmx = size(f,2)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call PPNCGUARD2L(f,nyp,kstrt,nvp,nxv,nypmx)
! record time
      call dtimer(dtime,itime,1)
      tguard = tguard + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Copies vector data to guard cells in non-uniform partitions
      !>
      !> @param[in,out] f field array (see the routine description for its layout)
      !> @param[in] nyp number of primary (complete) grid points in y in this particle
      !>        partition
      !> @param[in,out] tguard accumulated time spent in guard-cell operations
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      !> @param[in] nvp number of MPI processes
      subroutine mpncguard2(f,nyp,tguard,kstrt,nvp)
! copies vector data to guard cells in non-uniform partitions
      implicit none
      integer, intent(in) :: nyp, kstrt, nvp
      real, intent(inout) :: tguard
      real, dimension(:,:,:), intent(inout) :: f
! local data
      integer :: nxv, nypmx
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      nxv = size(f,1)*size(f,2); nypmx = size(f,3)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call PPNCGUARD2L(f,nyp,kstrt,nvp,nxv,nypmx)
! record time
      call dtimer(dtime,itime,1)
      tguard = tguard + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Adds scalar data from guard cells in non-uniform partitions
      !>
      !> @param[in,out] f field array (see the routine description for its layout)
      !> @param[in] nyp number of primary (complete) grid points in y in this particle
      !>        partition
      !> @param[in,out] tguard accumulated time spent in guard-cell operations
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      !> @param[in] nvp number of MPI processes
      subroutine mpnaguard2(f,nyp,tguard,nx,kstrt,nvp)
! adds scalar data from guard cells in non-uniform partitions
      implicit none
      integer, intent(in) :: nyp, kstrt, nvp, nx
      real, intent(inout) :: tguard
      real, dimension(:,:), intent(inout) :: f
! local data
      integer :: nxv, nypmx
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      nxv = size(f,1); nypmx = size(f,2)
! check if required size of buffer has increased
      if (szscr < nxv) then
         if (szscr /= 0) deallocate(scr)
! allocate new buffer
         allocate(scr(nxv))
         szscr = nxv
      endif
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call PPNAGUARD2L(f,scr,nyp,nx,kstrt,nvp,nxv,nypmx)
! record time
      call dtimer(dtime,itime,1)
      tguard = tguard + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Adds vector data from guard cells in non-uniform partitions
      !>
      !> @param[in,out] f field array (see the routine description for its layout)
      !> @param[in] nyp number of primary (complete) grid points in y in this particle
      !>        partition
      !> @param[in,out] tguard accumulated time spent in guard-cell operations
      !> @param[in] nx number of grid points (cells) in x, nx = 2**indx
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      !> @param[in] nvp number of MPI processes
      subroutine mpnacguard2(f,nyp,tguard,nx,kstrt,nvp)
! adds vector data from guard cells in non-uniform partitions
      implicit none
      integer, intent(in) :: nyp, kstrt, nvp, nx
      real, intent(inout) :: tguard
      real, dimension(:,:,:), intent(inout) :: f
! local data
      integer :: ndim, nxv, nypmx
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      ndim = size(f,1); nxv = size(f,2); nypmx = size(f,3)
! check if required size of buffer has increased
      if (szscr < ndim*nxv) then
         if (szscr /= 0) deallocate(scr)
! allocate new buffer
         allocate(scr(ndim*nxv))
         szscr = ndim*nxv
      endif
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call PPNACGUARD2L(f,scr,nyp,nx,ndim,kstrt,nvp,nxv,nypmx)
! record time
      call dtimer(dtime,itime,1)
      tguard = tguard + real(dtime)
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Field manager: moves scalar grids into appropriate spatial regions
      !>
      !> @param[in,out] f field array (see the routine description for its layout)
      !> @param[in] noff lowermost global grid point (in y) of this particle partition
      !> @param[in] nyp number of primary (complete) grid points in y in this particle
      !>        partition
      !> @param[in] isign transform direction: -1 = real space to Fourier space, +1 =
      !>        Fourier space to real space
      !> @param[in,out] tfmov accumulated time spent moving fields between partitions
      !> @param[in] kyp number of grid points in y in each uniform field partition, (ny
      !>        - 1)/nvp + 1
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      !> @param[in] nvp number of MPI processes
      !> @param[in,out] mter number of shifts required by the field manager; if 0 on
      !>        input, it is determined and returned
      !> @param[in,out] ierr error flag (0 = no error)
      subroutine mpfmove2(f,noff,nyp,isign,tfmov,kyp,ny,kstrt,nvp,mter, &
     &ierr)
! field manager: moves scalar grids into appropriate spatial regions
      implicit none
      integer, intent(in) :: noff, nyp, isign, kyp, ny, kstrt, nvp
      integer, intent(inout) :: mter, ierr
      real, intent(inout) :: tfmov
      real, dimension(:,:), intent(inout) :: f
! local data
      integer :: noffs, nyps, noffd, nypd, nxv, nypmx
      integer, dimension(4) :: itime
      double precision :: dtime
      if (isign==0) return
! extract dimensions
      nxv = size(f,1); nypmx = size(f,2)
! check if required size of buffer has increased
      if (szfbuf < nxv*nypmx) then
         if (szfbuf /= 0) deallocate(fbuf)
! allocate new buffer
         allocate(fbuf(nxv,nypmx))
         szfbuf = nxv*nypmx
      endif
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call PPFMOVE2(f,fbuf,noff,nyp,noffs,nyps,noffd,nypd,isign,kyp,ny, &
     &kstrt,nvp,nxv,nypmx,mter,ierr)
! record time
      call dtimer(dtime,itime,1)
      tfmov = tfmov + real(dtime)
! check for error
      if (ierr > 0) then
         if (kstrt==1) then
            write (*,*) 'mpfmove2 repartition error: ierr=', ierr
         endif
         call PPEXIT()
         stop
      endif
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Field manager: moves vector grids into appropriate spatial regions
      !>
      !> @param[in,out] f field array (see the routine description for its layout)
      !> @param[in] noff lowermost global grid point (in y) of this particle partition
      !> @param[in] nyp number of primary (complete) grid points in y in this particle
      !>        partition
      !> @param[in] isign transform direction: -1 = real space to Fourier space, +1 =
      !>        Fourier space to real space
      !> @param[in,out] tfmov accumulated time spent moving fields between partitions
      !> @param[in] kyp number of grid points in y in each uniform field partition, (ny
      !>        - 1)/nvp + 1
      !> @param[in] ny number of grid points (cells) in y, ny = 2**indy
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      !> @param[in] nvp number of MPI processes
      !> @param[in,out] mter number of shifts required by the field manager; if 0 on
      !>        input, it is determined and returned
      !> @param[in,out] ierr error flag (0 = no error)
      subroutine mpfnmove2(f,noff,nyp,isign,tfmov,kyp,ny,kstrt,nvp,mter,&
     &ierr)
! field manager: moves vector grids into appropriate spatial regions
      implicit none
      integer, intent(in) :: noff, nyp, isign, kyp, ny, kstrt, nvp
      integer, intent(inout) :: mter, ierr
      real, intent(inout) :: tfmov
      real, dimension(:,:,:), intent(inout) :: f
! local data
      integer :: noffs, nyps, noffd, nypd, nxv, nypmx
      integer, dimension(4) :: itime
      double precision :: dtime
      if (isign==0) return
! extract dimensions
      nxv = size(f,1)*size(f,2); nypmx = size(f,3)
! check if required size of buffer has increased
      if (szfbuf < nxv*nypmx) then
         if (szfbuf /= 0) deallocate(fbuf)
! allocate new buffer
         allocate(fbuf(nxv,nypmx))
         szfbuf = nxv*nypmx
      endif
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call PPFMOVE2(f,fbuf,noff,nyp,noffs,nyps,noffd,nypd,isign,kyp,ny, &
     &kstrt,nvp,nxv,nypmx,mter,ierr)
! record time
      call dtimer(dtime,itime,1)
      tfmov = tfmov + real(dtime)
! check for error
      if (ierr > 0) then
         if (kstrt==1) then
            write (*,*) 'mpfnmove2 repartition error: ierr=', ierr
         endif
         call PPEXIT()
         stop
      endif
      end subroutine
!
!-----------------------------------------------------------------------
      !> @brief Particle manager: moves particles into appropriate spatial regions
      !>
      !> @param[in] sbufr buffer for particles sent to the upper (next) MPI process
      !> @param[in] sbufl buffer for particles sent to the lower (previous) MPI process
      !> @param[in,out] rbufr buffer for particles received from the upper MPI process
      !> @param[in,out] rbufl buffer for particles received from the lower MPI process
      !> @param[in] ncll offsets and counts of particles sent to the lower MPI process,
      !>        by tile
      !> @param[in] nclr offsets and counts of particles sent to the upper MPI process,
      !>        by tile
      !> @param[in,out] mcll offsets and counts of particles received from the lower
      !>        MPI process, by tile
      !> @param[in,out] mclr offsets and counts of particles received from the upper
      !>        MPI process, by tile
      !> @param[in,out] tmov accumulated time spent moving particles between MPI
      !>        processes
      !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
      !> @param[in] nvp number of MPI processes
      subroutine mpmove2(sbufr,sbufl,rbufr,rbufl,ncll,nclr,mcll,mclr,   &
     &tmov,kstrt,nvp)
! particle manager: moves particles into appropriate spatial regions
      implicit none
      integer, intent(in) :: kstrt, nvp
      real, intent(inout) :: tmov
      real, dimension(:,:), intent(in) :: sbufl, sbufr
      real, dimension(:,:), intent(inout) :: rbufl, rbufr
      integer, dimension(:,:), intent(in) :: ncll, nclr
      integer, dimension(:,:), intent(inout) :: mcll, mclr
! local data
      integer :: idimp, nbmax, mx1
      integer, dimension(4) :: itime
      double precision :: dtime
! extract dimensions
      idimp = size(sbufl,1); nbmax = size(sbufl,2)
      mx1 = size(ncll,2)
! initialize timer
      call dtimer(dtime,itime,-1)
! call low level procedure
      call PPPMOVE2(sbufr,sbufl,rbufr,rbufl,ncll,nclr,mcll,mclr,kstrt,  &
     &nvp,idimp,nbmax,mx1)
! record time
      call dtimer(dtime,itime,1)
      tmov = tmov + real(dtime)
      end subroutine
!
      end module
