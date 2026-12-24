!> @file upic-emma.f90
!> @brief Main program of UPIC-EMMA, the 2-1/2D electromagnetic MPI/OpenMP PIC code.
!> @details See program upic_emma for the structure of a time step.

!-----------------------------------------------------------------------
! 2-1/2D Electromagnetic MPI/OpenMP PIC code
! written by Viktor K. Decyk, UCLA
! Non Squared Cells implemented by Michael J. Touati, UCLA, 2016, March
! -> New subroutine       : GRID
! -> Modified subroutines : mpdcomp2, mppois2_init, mpdistr2h, mpdblkp2
!                           mpmovin2, mpcheck2, wmpdjpost2, ompmove2,
!                           mppost2, mpcuperp2, mpibpois2, wmpgmjpost2,
!                           mpdcuperp2, mpmaxwel2, mppois2, wmpbpush2
! Simple diagnostic tool for code testing added by Michael J. Touati, UCLA, 2016, March
! -> New module diag.f90 with new subroutines : DIAG_INIT, DIAG_REAL_MOMENTS, 
!                                               DIAG_FOURIER_MOMENTS, DIAG_FOURIER_FIELDS, 
!                                               DIAG_REAL_FIELDS, DIAG_PART, DIAG_ENERGY
! Moving ions implemented by Michael J. Touati, UCLA, 2016, July 
! Input deck implemented by Michael J. Touati, UCLA, 2016, August
! -> New module :: input.f90
! Finite Time and Arbitrary Order Spatial Finite Difference Scheme implemented
! by Michael J. Touati, UCLA, 2016, October
! -> New module FDTDfield2.f90
      !> @brief UPIC-EMMA: 2-1/2D fully electromagnetic, relativistic MPI/OpenMP
      !> particle-in-cell code.
      !>
      !> @details Based on the UPIC 2.0 framework of Viktor K. Decyk (UCLA), extended
      !> by Michael J. Touati
      !> (non-square cells, finite-difference operators, PML absorbing boundaries,
      !> mobile ions, laser antenna,
      !> input deck, text diagnostics) and Frank S. Tsung (PSATD solver, openPMD/HDF5
      !> output, density
      !> profiles).  Space is 2D (x, y), velocities and fields have 3 components.  The
      !> y direction is divided
      !> among MPI processes; particles are sorted in tiles of mx x my cells handled by
      !> OpenMP threads.
      !> Fields are advanced in Fourier space with a spectral (FDTD = 0) or
      !> finite-difference (FDTD = N)
      !> operator.
      !>
      !> <b>Initialization</b>: read_input_deck; normalization; PPINIT2 and INIT_OMP; mpdcomp2 (y
      !> partition); GRID (x, y, kx, ky arrays); DIAG_INIT; dt from the CFL condition
      !> (reduced by setup_pml
      !> when BCx or BCy is 0); FFT tables; mppois2_init (form factors); particle
      !> loading; mpdblkp2,
      !> mpmovin2, mpcheck2 (tiles).
      !>
      !> <b>Time step</b> (n = 1..nloop, physical time phtime):
      !>  1. if plasma: deposit current (wmpdjpost2, advances positions by dth), move
      !>  particles between tiles
      !>     and processes (ompmove2), deposit charge (mppost2), add guard cells; sum
      !>     electrons and ions into
      !>     qtot, cutot; write rho and j to e-CURRENT/ and i-CURRENT/ (HDF5) at output times.
      !>  2. if laserpulse and phtime \>= tlaunch: LaunchLaser adds the antenna current to cutot.
      !>  3. FFT of qtot and cutot; mpcuperp2 keeps the transverse current.
      !>  4. first step: Darwin initial fields (mpibpois2, wmpgmjpost2, mpdcuperp2,
      !>  mpetfield2) and PML
      !>     initialization; later steps: Maxwell solve, mpmaxwel2 (periodic) or
      !>     mpmaxwel2pml (PML).
      !>  5. mppois2: longitudinal field from the charge; mpemfield2 adds it to the
      !>  transverse field.
      !>  6. inverse FFT of E and B to real space, guard cells, Poynting vector
      !>  (UPDATE_POYNTING); write
      !>     E1..E3, B1..B3 to EMF/ (HDF5) at output times.
      !>  7. if plasma: push electrons and ions (wmpbpush2, advances positions by dth),
      !>  reorder (ompmove2),
      !>     binary collisions (modmpcoll2) if \#collisions, phase-space output (DIAG_PART).
      !>  8. energy sums over processes (PPDSUM) and DIAG_ENERGY.
      !>
      !> Output is written when mod(phtime, Delta_t_diag) \< dt and at the last step.
      !>
      !> @note Plasma loading (mpdistr2h) runs when plasma = .true.; the single
      !> test-charge set-up used during development (np = 1, qbme = 0, fields zeroed
      !> before the push) was removed in December 2026 (see @ref example_laser).
      program upic_emma
      use upic_m_parameters
      use modmpinit2
      use modmpbpush2
      use modmpcurd2
      use modmpfield2
      use modmpfieldpml2
      use mppmod2
      use omplib
      use ompplib2
      use diag
      use antenna
      use input
      use modadiabatic2
      use modmpcoll2
      use modmpheat2
! HDF5/OpenPMD modules
      use parallel_class
      use hdf5io_class
! 
      use mpi

      
      implicit none
! npx/npy = number of macro electrons distributed in x/y direction.
! de = number of electrons per macro electron
      real            :: de
      integer         :: npx
      integer         :: npy
! Cells dimensions in x/y directions in spatial unit choosen by the user ( M Touati)
      real, dimension(2) :: delta
! ndim = number of velocity coordinates = 3
      integer, parameter :: ndim = 3
! tend = time at end of simulation, in units of plasma frequency.
! dt = time interval between successive calculations.
      real :: tend
      real :: dt
! vtx/vty = thermal velocity of electrons in x/y direction
! vx0/vy0 = drift velocity of electrons in x/y direction.
	  real :: vtx, vty, vx0, vy0
! vtz/vz0 = thermal/drift velocity of electrons in z direction
!           which is not spatially resolved in this 2D-3P code
      real :: vtz, vz0
! BOOST
      real :: gamma0, beta0, p0
! ci = reciprocal of velocity of light.
	  real :: ci
! idimp = dimension of phase space = 5
! ipbc = particle boundary condition: 1 = periodic 
! relativity = (no,yes) = (0,1) = relativity is used
      integer :: idimp = 5
      integer :: ipbc = 1
      integer :: relativity
! omx/omy/omz = external magnetic field in x/y/z 
      real :: omx = 0.0, omy = 0.0, omz = 0.0
! idps = number of partition boundaries
      integer, parameter :: idps = 2
! wke/we = particle kinetic/electrostatic field energy
! wf/wm/wt = magnetic field/transverse electric field/total energy
! wsrc  = time integrated source of electrical energy in the simulation box
! wpsrc = time integrated source of electrical energy in the simulation box per MPI node
      integer, dimension(2) :: ae_iter = 0, ae_itmax = 0
      real :: wke = 0.0, we = 0.0, wf = 0.0, wm = 0.0, wt = 0.0, wsrc = 0., wpsrc = 0., wl =0.0
! sorting tiles, should be less than or equal to 32
      integer :: mx = 8, my = 2048
! fraction of extra particles needed for particle management
      real :: xtras = 0.5 !xtras = 0.2
! list = (true,false) = list of particles leaving tiles found in push
      logical :: list = .true.
! declare scalars for standard code
      integer :: n,i,j
      integer :: nx, ny, nxh, nyh, nxe, nye, nxeh, nnxe, nxyh, nxhy
      integer :: mx1, ntime, nloop, isign, ierr
      integer :: ierr_grid
      real :: affp, dth, omt, wp0
      double precision :: np
      
!
! declare scalars for MPI code
      integer :: nvp, idproc, kstrt, npmax, kxp, kyp, nypmx, nypmn
      integer :: nyp, noff, npp, nps, myp1, mxyp1
      integer :: nterf
!
! declare scalars for OpenMP code
      integer :: nppmx, nppmx0, nbmaxp, ntmaxp, npbmx, irc
! nvpp = number of shared memory nodes (0=default)
      integer :: nvpp
!
! declare arrays for standard code
! part = macro electron array
      real, dimension(:,:), allocatable :: part
! qe = electron charge density with guard cells
      real, dimension(:,:), allocatable :: qe
! cue = electron current density with guard cells
	  real, dimension(:,:,:), allocatable :: cue
! fxyze/bxyze = smoothed electric/magnetic field with guard cells
      real, dimension(:,:,:), allocatable :: fxyze, bxyze
! pixyze = smoothed Poynting vector with guard cells 
!        = (c / 4 pi) * fxyze x bxyze in non-normalized units
      real, dimension(:,:,:), allocatable :: pixyze
! exyz/bxyz = transverse electric/magnetic field in fourier space
      complex, dimension(:,:,:), allocatable :: exyz, bxyz
! exyzl/bxyzl = laser electric/magnetic field in fourier space
      complex, dimension(:,:,:), allocatable :: exyzl, bxyzl
! qt = scalar charge density field array in fourier space
      complex, dimension(:,:), allocatable :: qt
! cut = vector current density field array in fourier space
! fxyt/bxyt = vector electric/magnetic field in fourier space
      complex, dimension(:,:,:), allocatable :: cut, fxyt, bxyt
! DEBUG - FST
      complex, dimension(:,:,:), allocatable :: cut_diag
! DEBUG

! ffc = form factor array for poisson solver
      complex, dimension(:,:), allocatable :: ffc
! mixup = bit reverse table for FFT
      integer, dimension(:), allocatable :: mixup
! sct = sine/cosine table for FFT
      complex, dimension(:), allocatable :: sct
      double precision, dimension(15) :: wtot, work
! arrays required for darwin initial fields
      real, dimension(:,:,:), allocatable :: amu
      complex, dimension(:,:,:), allocatable :: dcut, amut
! x, y, kx, ky = spatial grid points/spatial frequency gridpoint arrays ( M Touati )
! yp, kpx = spatial grid points (y-dir) and spatial frequency (x-dir) arrays 
!           for each MPI node ( M Touati )
! moff = lowermost global spatial freq. array kpx in particle partition ( M Touati )
      real, dimension(:), allocatable :: x, y, kx, ky, yp, kpx
      integer :: moff
!
! declare arrays for MPI code
! edges(1:2) = lower:upper y boundaries of particle partition
      real, dimension(:), allocatable  :: edges
!
! declare arrays for OpenMP code
! ppart = tiled macro electron array
      real, dimension(:,:,:), allocatable :: ppart
      real, dimension(:,:,:), allocatable :: ppart_test
! kpic = number of macro electrons in each tile
      integer, dimension(:), allocatable :: kpic
! ncl = number of macro electrons departing tile in each direction
      integer, dimension(:,:), allocatable :: ncl
! ihole = location/destination of each macro electron departing tile
      integer, dimension(:,:,:), allocatable :: ihole
!
! declare and initialize timing data
      real :: time
      integer, dimension(4) :: itime, ltime
      real :: tinit = 0.0, tloop = 0.0
      real :: tdpost = 0.0, tguard = 0.0, ttp = 0.0, tfield = 0.0
      real :: tdjpost = 0.0, tpush = 0.0, tsort = 0.0, tmov = 0.0
      real :: tfmov = 0.0
      real, dimension(2) :: tfft = 0.0
      double precision :: dtime
!
! declare and initialize macro ions quantities 
! movion = .true. allows for simulating a fully ionized plasma with one moving ion species
      logical :: movion
! Z_ato
! Z_ion = ionization state (fully ionized ->   ionization state Z_ion
!                                                 = Atomic number Z)
! A_ion = Standard atomic weight (Atomic_mass_unit is in unit of the electron mass!)
      real, parameter    :: Atomic_mass_unit = 1836.2
      real               :: Z_ato
      real               :: A_ion
      integer            :: Z_ion
! me = macro electron mass ( = - qme in such a way to conserve the correct ratio 
!                              charge/mass)
! qmi = macro ions charge (= - qme because we choose the same number of macro ions 
!                            than macro electrons and we want to respect electrical
!                            neutrality)
! me_real  = real electron mass in units of electron mass (me_real = 1.)
! me       = macro electron mass in units of me_real
! qme_real = real electron charge in units of e
! qme      = macro electron charge in units of e
! qbme     = macro (or real) electron charge / mass ratio
! di       = number of real ion per macro ion
!            such that there is the same number of macro electrons and macro ions
!            in the simulation
! mi_real  = real ion mass in units of me_real
! mi       = macro ion mass in units of me_real
! qmi_real = real ion charge in units of e
! qmi      = macro ion charge in units of e
! qbmi     = macro (or real) ion charge / mass ration
      real :: me_real, me, qme_real, qme, qbme
      real :: di, mi_real, mi, qmi_real, qmi, qbmi
      real :: vtxi, vtyi, vtzi
      real :: vx0i, vy0i, vz0i
      real :: wki = 0.
! parti = macro ion array
      real, dimension(:,:), allocatable :: parti
! declare scalars for MPI code
      integer :: nppi, npsi
! declare scalars for OpenMP code
      integer :: nppmxi, nppmx0i, nbmaxpi, ntmaxpi, npbmxi
! pparti = tiled macro ion array
      real, dimension(:,:,:), allocatable :: pparti
! kpici = number of macro ions in each tile
      integer, dimension(:), allocatable :: kpici
! ncli = number of macro ions departing tile in each direction
      integer, dimension(:,:), allocatable :: ncli
! iholei = location/destination of each macro ion departing tile
      integer, dimension(:,:,:), allocatable :: iholei
! qi = ion charge density with guard cells
      real, dimension(:,:), allocatable :: qi
! cui = ion current density with guard cells
	  real, dimension(:,:,:), allocatable :: cui 
! qtot = total charge density with guard cells
      real, dimension(:,:), allocatable :: qtot
! cutot = total current density with guard cells
	  real, dimension(:,:,:), allocatable :: cutot
! DEBUG
	  real, dimension(:,:,:), allocatable :: cu_diag
! DEBUG
! declare PML variables : 
! sigma = 2D PML conductivity. sigma(1,i,j) = sigma_x(x(i)) and sigma(2,i,j) = sigma_y(yp(j))
! vpml_exyz, vpml_bxyz = PML EM fields in the Fourier space
! For example, in 2D : vpml_exyz(1,q,p) = IDFT{E_xy^{i,j}}^{q,p},
!                      vpml_exyz(2,q,p) = IDFT{E_yx^{i,j}}^{q,p},
!                      vpml_exyz(3,q,p) = IDFT{E_zx^{i,j}}^{q,p} and 
!                      vpml_exyz(4,q,p) = IDFT{E_zy^{i,j}}^{q,p}.
! wmppml/wfppml     = instantaneous magnetic field/transverse electric field 
!                     energy in the pml layers per MPI node
! wmpml/wfpml/wtpml = instantaneous magnetic field/transverse electric field/total 
!                     energy in the pml layers
! wmsim/wfsim/wtsim = instantaneous magnetic field/transverse electric field/total 
!                     energy in the effective simulation box
! wmpdump/wfpdump      = time integrated dumped magnetic/transverse electric
!                        energy in the pml layers per MPI node
! wmdump/wfdump/wtdump = time integrated dumped magnetic/transverse electric/total 
!                        energy in the pml layers
! wesc  = instantaneous escaping/entering energy from/to the effective simulation box / pml layers
! wpesc = same but per MPI node
      real, dimension(:,:,:), allocatable    :: sigma
      complex, dimension(:,:,:), allocatable :: vpml_exyz, vpml_bxyz
      complex, dimension(:,:), allocatable   :: vpml_exyz_corr, vpml_bxyz_corr
! owx = damping factors of the one-way absorbing boundary in x (BCx = 2)
      real, dimension(:,:), allocatable      :: owx
      real :: wfppml = 0.0, wmppml = 0.0
      real :: wfpml = 0.0, wmpml = 0.0, wtpml = 0.0
      real :: wfsim = 0.0, wmsim = 0.0, wtsim = 0.0
      real :: wfpdump = 0., wmpdump = 0.
      real :: wfdump = 0., wmdump = 0., wtdump = 0.
      real :: wescx  = 0., wescy  = 0., wesc  = 0.
      real :: wpescx = 0., wpescy = 0., wpesc = 0.
! declare variables for emulating a Finite Time Finite Difference Yee Scheme
! stencil             = order of acuracy / 2
! exyz_corr/bxyz_corr = array containing the 4 particular modes of transverse 
!                       electric/magnetic field in fourier space. For example :
!                       exyz_corr(1,1) = Ex(kx=0,ky=0),
!                       exyz_corr(2,1) = Ex(kx=pi/dx,ky=0),
!                       exyz_corr(3,2) = Ey(kx=0,ky=pi/dy) and 
!                       exyz_corr(4,3) = Ez(kx=pi/dx,ky=pi/dy).
	  integer :: stencil
      complex, dimension(:,:), allocatable :: exyz_corr, bxyz_corr
! declare and initialize diagnostic tools data ( M Touati)
! phtime  = physical time in / omega_p
! dphtime = time interval in / omega_p at which the sim. results are stored
! Ndiag   = only one macro-particle orbit out of Ndiag is stored 
      real    :: phtime
      real    :: dphtime
      integer :: Ndiag
      logical :: store_cond
! binned phase space work arrays (added December 2026)
      double precision, dimension(:,:), allocatable :: hps, wps
      real :: pmax_ps
      character(len=8) :: cps
      real, dimension(:,:), allocatable :: part_temp
! binary collisions: species (1 electrons, 2 ions), Coulomb logarithms,
! time step; qbn = density neutralized by the immobile ion background
      type(coll_species), dimension(2) :: csp
      real, dimension(2,2) :: clnl
      real :: tcoll = 0.0, dtc
      real, dimension(:,:), allocatable :: qbn
! heat flux and temperature on the grid; hci = 1/c, or 0 if not relativistic
      type(hf_accum) :: hfe, hfi
      real :: hci
! data needed to diagnose physical quantities in Fourier space
      integer :: modesx, modesy, modesxpd, modesyd
      complex, dimension(:,:), allocatable :: qf
      complex, dimension(:,:,:), allocatable :: cuf, exyzf, bxyzf
! tdiag = timing data of the diagnostic tools
      real :: tdiag = 0.0
! volume = volume of a spatial cell in (Delta^3)
      real :: volume

! test case variables
      integer :: ii, jj
      real    :: x1, x2, y1, y2, cu0, n0, v0

! HDF5 output
! sfield => 2d array for HDF5 dump
      real*4, allocatable  :: sfield(:,:)
! p, pp => parallel configuration needed for HDF5 dumps
      type(parallel), target :: p
      class(parallel), pointer :: pp => null()
      type(hdf5file) :: file
      integer ix,iy 
! HDF5
      
!
! start timing initialization
      call dtimer(dtime,itime,-1)
! read the input deck ( M Touati)
      call read_input_deck()
! grid size: #nx/#ny, or 2**indx/2**indy
      call grid_cells(nx,ny,ierr_grid)
      laser_trise = t_rise
      write(*,*) 'before normalization'
      relativity = 0
      if (relativistic) relativity = 1
      movion     = moving_ions
      delta(1)   = delta_x
      delta(2)   = delta_y
      tend       = t_end
      Z_ato      = atomic_number
      A_ion      = atomic_weight
      Z_ion      = ionization_state
      ierr = 0
      if (movion .or. collisions) call ion_charge(Z_ion,ierr)
      de         = den_me
      npx        = int((NpicX)*nx)
      npy        = int((NpicY)*ny)
      dphtime    = Delta_t_diag
      store_cond = .false.
      select case (units)
      	case ('ES')
      		ci = real(param)
      		vtx = ptx
      		vty = pty
      		vtz = ptz
      		! if (((vtx**2.)+(vty**2.)+(vtz**2.)) .ne. 3. ) then
      		!	vtx = vtx * sqrt(3. / ((ptx**2.)+(pty**2.)+(ptz**2.)))
      		!	vty = vty * sqrt(3. / ((ptx**2.)+(pty**2.)+(ptz**2.)))
      		!	vtz = vtz * sqrt(3. / ((ptx**2.)+(pty**2.)+(ptz**2.)))
      		! else
      		!	vtx = vtx
      		!	vty = vty
      		!	vtz = vtz
      		! end if
      		vx0 = px0
      		vy0 = py0
      		vz0 = pz0
      	case ('EM')
      		ci  = 1.
      		vtx = ptx
      		vty = pty
      		vtz = ptz
      		vx0 = px0
      		vy0 = py0
      		vz0 = pz0
      end select
      Ndiag = nx*nx - 1
      if (Ndiag_in > 0) Ndiag = Ndiag_in
! initialize scalars for standard code
! np = total number of particles in simulation
      np =  dble(npx)*dble(npy)
! nx/ny = number of grid points in x/y direction
      nxh = nx/2; nyh = max(1,ny/2)
      nxe = nx + 2; nye = ny + 2; nxeh = nxe/2; nnxe = ndim*nxe
      nxyh = max(nx,ny)/2; nxhy = max(nxh,ny)
! mx1 = number of tiles in x direction
      mx1 = (nx - 1)/mx + 1
! regular normalization (plasma): affp = (number of cells) / (number of macro electrons)
      affp = dble(nx)*dble(ny)/np
!     affp = dble(nx)*dble(ny)
! regular normalization
!     affp = dble(nx)*dble(ny)/np

!     

! Modification of affp for non square cells ( M Touati )
      volume = delta(1) * delta(2) * 1.
      affp = affp*volume
! Modification of affp for higher than 1 electron per macro electron ( M Touati )
	  affp = affp / den_me

! DEBUG
      write(*,*) 'after normalization'
      write(*,*) 'affp=',affp
      write(*,*) 'ci=', ci
      write(*,*) 'de=', de
! DEBUG
	  
! Real and macro particles masses and charges ( M. Touati )
	  qme_real = - 1.
	  qme      = den_me * qme_real
	  me_real  = 1.
	  me       = den_me * me_real
	  qbme     = qme / me
	  di       = den_me / Z_ion
	  qmi_real = Z_ion
	  qmi      = di * qmi_real
	  mi_real  = A_ion * Atomic_mass_unit
	  mi       = di * mi_real
      qbmi     = qmi / mi
      if (movion) then
        	vtxi = vtx / sqrt(mi_real) ! vtx,y,z are thermal velocities if relativity == 0
         	vtyi = vty / sqrt(mi_real) ! ( v_Ti = (kB Ti / mi)^1/2 = v_Te * (me/mi)^1/2 )
         	vtzi = vtz / sqrt(mi_real) 
         	vx0i = vx0
         	vy0i = vy0
         	vz0i = vz0
      else
         vtxi = 0.
         vtyi = 0. 
         vtzi = 0.
         vx0i = 0.
         vy0i = 0.
         vz0i = 0.
      endif

! DEBUG
      write(*,*)'electron parameters:'
      write(*,*)'qme=',qme
      write(*,*)'me=',me
! DEBUG

!
! nvp = number of distributed memory nodes
! initialize for distributed memory parallel processing
      call PPINIT2(idproc,nvp)
      kstrt = idproc + 1
! the charge number of the ions is an integer
      if (ierr /= 0) then
         if (kstrt==1) write (*,*) '#ionization_state (Z) must be an ',   &
     &'integer of at least 1: ', ionization_state
         call PPEXIT()
         stop
      endif
! nx and ny must be even (Fourier-space layout)
      if (ierr_grid /= 0) then
         if (kstrt==1) then
         write (*,*) 'nx and ny must be even numbers of at least 2: nx, ny=', nx, ny
         endif
         call PPEXIT()
         stop
      endif
! check if too many processors
      if (nvp > ny) then
         if (kstrt==1) then
         write (*,*) 'Too many processors requested: ny, nvp=', ny, nvp
         endif
         call PPEXIT()
         stop
      endif
! initialize for shared memory parallel processing
	  nvpp = N_threads
      call INIT_OMP(kstrt, nvp, nvpp)
!
! initialize data for MPI code
      allocate(edges(idps))
! calculate partition variables: edges, nyp, noff, nypmx
! edges(1:2) = lower:upper boundary of particle partition
! nyp = number of primary (complete) gridpoints in particle partition
! noff = lowermost global gridpoint in particle partition
! nypmx = maximum size of particle partition, including guard cells
! nypmn = minimum value of nyp
      call mpdcomp2(edges,nyp,noff,nypmx,nypmn,ny,kstrt,nvp,delta)
!
! check for unimplemented features
      if ((list).and.(ipbc.ne.1)) then
         if (kstrt==1) then
            write (*,*) 'ipbc /= 1 and list = .true. not yet supported'
            write (*,*) 'list reset to .false.'
            list = .false.
         endif
      endif
!
! initialize additional scalars for MPI code
! kxp = number of complex grids in each field partition in x direction
      kxp = (nxh - 1)/nvp + 1
! kyp = number of complex grids in each field partition in y direction
      kyp = (ny - 1)/nvp + 1
! npmax = maximum number of electrons in each partition
      npmax = (np/nvp) * part_factor + 100
! myp1 = number of tiles in y direction
      myp1 = (nyp - 1)/my + 1; mxyp1 = mx1*myp1
! nterf = number of shifts required by field manager (0=search)
      nterf = 0
!
	  if (kstrt==1) then
      	print*,'=================='
      	print*,'| Initialization |'
      	print*,'=================='
      end if
!
! allocate and initialize data for standard code
      allocate(part(idimp,npmax))
      allocate(qe(nxe,nypmx),fxyze(ndim,nxe,nypmx))
      allocate(cue(ndim,nxe,nypmx),bxyze(ndim,nxe,nypmx))
      allocate(pixyze(ndim,nxe,nypmx))
      allocate(exyz(ndim,nye,kxp),bxyz(ndim,nye,kxp))
      allocate(exyz_corr(4,ndim), bxyz_corr(4,ndim) )
! they were left unset; MPPMAXWEL2_PSATD reads them, so psatd runs blew up
! on the first step wherever new memory was not already zero
      exyz_corr = cmplx(0.,0.); bxyz_corr = cmplx(0.,0.)
      allocate(qt(nye,kxp),fxyt(ndim,nye,kxp))
      allocate(cut(ndim,nye,kxp),bxyt(ndim,nye,kxp))
      allocate(ffc(nyh,kxp),mixup(nxhy),sct(nxyh))
      allocate(kpic(mxyp1),kpici(mxyp1))
      allocate(sfield(nx,nyp))
      if (laserpulse) then
	      allocate(exyzl(ndim,nye,kxp),bxyzl(ndim,nye,kxp))
      	  exyzl = 0.
          bxyzl = 0.
      end if
! allocate and initialize data for ions ( M. Touati )
      if (movion) then 
      	allocate(parti(idimp,npmax))
      	allocate(qi(nxe,nypmx),cui(ndim,nxe,nypmx))
      end if
      allocate(qtot(nxe,nypmx),cutot(ndim,nxe,nypmx))
! DEBUG --> observe transverse current
      allocate(cu_diag(ndim,nxe,nypmx))
      allocate(cut_diag(ndim,nye,kxp))

!
! Prepare spatial gridpoint and spatial frequency arrays ( M. Touati )
      allocate(x(nxe),y(nye),kx(nxe),ky(nye),yp(nypmx),kpx(kxp))
      moff = kxp * (kstrt - 1)
      call GRID(x,y,kx,ky,yp,kpx,nxe,nye,nypmx,kxp,noff,moff,nx,ny,delta)
!
! open diagnostic files to write results during the simulation ( M. Touati )
	  call DIAG_INIT(movion, kstrt, N_rho, N_rho_ele, N_rho_ion,&
           			 N_jx, N_jy, N_jz,&  
           			 N_jex, N_jey, N_jez,&
           			 N_jix, N_jiy, N_jiz,&
           			 N_rho_Fourier, N_rho_ele_Fourier, N_rho_ion_Fourier,&
           			 N_jx_Fourier, N_jy_Fourier,N_jz_Fourier,&
           			 N_histogram_ele, N_histogram_ion,N_jez_Fourier,&
           		 	 N_jix_Fourier, N_jiy_Fourier,N_jiz_Fourier,&
           			 N_rho_Fourier_arg, N_rho_ele_Fourier_arg, N_rho_ion_Fourier_arg,&
				     N_jx_Fourier_arg, N_jy_Fourier_arg, N_jz_Fourier_arg,&
				     N_jex_Fourier_arg, N_jey_Fourier_arg, N_jez_Fourier_arg,&
           			 N_jix_Fourier_arg, N_jiy_Fourier_arg, N_jiz_Fourier_arg,&
           			 N_Ex_Fourier, N_Ey_Fourier,N_Ez_Fourier,&
           			 N_Bx_Fourier, N_By_Fourier, N_Bz_Fourier,&
           			 N_Ex_Fourier_arg, N_Ey_Fourier_arg, N_Ez_Fourier_arg,&
           			 N_Bx_Fourier_arg, N_By_Fourier_arg, N_Bz_Fourier_arg,&
           			 N_Ex, N_Ey, N_Ez, N_Bx, N_By, N_Bz,N_Pix, N_Piy, N_Piz,&
           			 N_ele_px_vs_xy, N_ele_py_vs_xy, N_ele_pz_vs_xy,&
           			 N_ion_px_vs_xy, N_ion_py_vs_xy, N_ion_pz_vs_xy,&
           			 N_es_fields, N_el_fields, N_ma_fields,&
           			 N_kinetic_energy, N_ele_kinetic_energy, N_ion_kinetic_energy,&
           			 N_el_fields_pml, N_ma_fields_pml, N_fields_src,&
           			 N_fields_esc, N_el_dumped, N_ma_dumped)
! Initialize Diagnostics for HDF5/OpenPMD
      call p%new()
      pp => p
! the openPMD writer's init_parallel calls omp_set_num_threads(1), which
! silently ran every OpenMP loop on one thread: restore the count INIT_OMP chose
      call SETNTHSIZE(GETNTHSIZE())
! OpenPMD
!	
! Variables needed to unpack array containing Fourier quantities ( M. Touati )
      modesx = nx/4; modesy = ny/4
      modesxpd = min(modesx,kxp); modesyd = min(2*modesy-1,ny)
      if (modesx==(nx/2+1)) modesxpd = modesxpd + 1
      allocate(qf(modesyd,modesxpd))
      allocate(cuf(ndim,modesyd,modesxpd))
      allocate(exyzf(ndim,modesyd,modesxpd))
      allocate(bxyzf(ndim,modesyd,modesxpd))
! Time step : dt < 2 / (k_max c) with k_max = pi * sqrt( (1/delta)^2 + (1/delta)^2 )  -- spectral
!             dt < 1 / c sqrt( ... ) -- FDTD
      if(FDTD .eq. 0) then
          dt = cfl*0.636619772*ci ! (2/pi = 0.636619772)      
      else
          dt = cfl * ci
      endif
! Modification of the CFL condition for non square cells ( )
      dt = dt / sqrt(((1./delta(1)**2.)+(1./delta(2)**2.)))
! Allocate pml arrays and set up coefficients needed to computed the PML equations and
! modification of the CFL condition for solving the PML equations
! check the solver options
      if (psatd .and. ((FDTD /= 0) .or. (BCx == 0) .or. (BCy == 0))) then
         if (kstrt == 1) write (*,*) 'psatd needs FDTD 0 and periodic fields (BCx = BCy = 1)'
         call PPEXIT()
         stop
      endif
      if (kstrt == 1) then
         if (psatd) write (*,*) 'Maxwell solver: spectral with exact vacuum dispersion (psatd)'
         if (filter_k > 0.) write (*,*) 'current filter: filter_k = ', filter_k
         if (x_collide > 0.) write (*,*) 'colliding flows: drift reversed for x >= ', x_collide
      endif
	  if ((BCx == 0) .or. (BCy == 0)) then
	  	  call setup_pml(sigma,vpml_exyz,vpml_bxyz,FDTD,vpml_exyz_corr,vpml_bxyz_corr,&
	  	                 ax,ay,dt,x,yp,delta,L_PML,n_cond_PML,ci,&
	                     nx,ny,nxe,nye,BCx,BCy,nyp,nypmx,kxp,nvp,kstrt)
	  end if  
! one-way (characteristic) absorbing boundary in x: periodic field solve
! plus absorbing layers of width L_PML at the x walls
      if (BCx == 2) then
         if (BCy /= 1) then
            if (kstrt == 1) write (*,*) '#BCx 2 needs #BCy 1'
            call PPEXIT(); stop
         endif
         call oneway_setup(owx,x,dt,ci,L_PML,nx,delta)
         if (kstrt == 1) write (*,*) 'one-way absorbing layers in x, width ', L_PML
      endif
!
! nloop = number of time steps in simulation
! ntime = current time step
      nloop = tend/dt + .0001; ntime = 0
      dth = 0.0
!
! prepare fft tables
      call mpfft2_init(mixup,sct,nx,ny)
! Emulation of a Finite Time Finite Difference Yee Scheme
      stencil = 0
      if (FDTD .ge. 2) then
      	stencil = floor(FDTD/2.)
      	call setup_bracket(stencil,nx,ny,delta,kx,ky)
      end if
! calculate form factors
      call mppois2_init(ffc,ax,ay,affp,nx,ny,kstrt,kx,ky)
! adiabatic electrons: Boltzmann electron fluid, kinetic ions
      if (adiabatic_electrons) then
         if ((.not. plasma) .or. (.not. movion) .or. (abs(ci-1.0) > 1.e-6) &
     &       .or. (Te_ae <= 0.)) then
            if (kstrt==1) write (*,*) '#adiabatic_electrons needs ',     &
     &'#plasma .true., #moving_ions .true., #units EM and #Te (or ',     &
     &'#Te_keV) > 0'
            call PPEXIT(); stop
         endif
         call ae_init(Te_ae,Up_tau,omega0,quasineutral,ae_tol,affp,ax,ay, &
     &mixup,sct,kx,ky,nx,ny,nxe,nye,kxp,kyp,kstrt,nvp,noff,nyp,nypmx)
         if (kstrt==1) write (*,'(a,es11.4,a,f9.4,a,f8.4,a,l2)')         &
     &' adiabatic electrons: Te = ', Te_ae, ' m c^2 = ', Te_ae*510.99895,&
     &' keV, Up_tau = ', Up_tau, ', quasineutral =', quasineutral
      endif
! binary collisions
      if (collisions) then
         if ((.not. plasma) .or. (omega_pe_MKS <= 0.) .or. (ncoll < 1)) then
            if (kstrt==1) write (*,*) '#collisions needs #plasma .true.,',&
     &' #omega_pe_MKS > 0 and #ncoll >= 1'
            call PPEXIT(); stop
         endif
         csp(1) = coll_species(z=-1,m=me_real,w=den_me*affp/volume,vt=vtx)
         csp(2) = coll_species(z=Z_ion,m=mi_real,w=di*affp/volume,vt=vtxi)
         if (.not. movion) csp(2)%w = 0.
         if (adiabatic_electrons) then
            csp(1)%vt = sqrt(Te_ae); csp(1)%w = 0.
         endif
         dtc = ncoll*dt
         call coll_setup(omega_pe_MKS,ci,relativistic,csp,                &
     &(/ 1., 1./Z_ion /),coulomb_log,dtc,kstrt,clnl)
         if (.not. movion) then
            allocate(qbn(nxe,nypmx))
            qbn = 1.
         endif
      endif
! initialize electrons
      nps = 1
      npp = 0
      write(*,*)' initialize electrons'
      write(*,*)'vtx,vty,vtz=',vtx,vty,vtz
      write(*,*)'vx0,vy0,vz0=',vx0,vy0,vz0
      write(*,*)' before call '
! test charge
! 
      npp = 0
      ierr = 0
      if (plasma .and. (.not. adiabatic_electrons)) then
      call mpdistr2h(relativity,me_real,ci,part,edges,npp,nps,vtx,vty,vtz,vx0,vy0,vz0,npx,npy,&
     		        &nx,ny,ipbc,x,y,density_x,density_y,ierr,x_flip=x_collide)
      end if
      write(*,*)'initialize electrons -- done '
! check for macro electrons initialization error
      if (ierr /= 0) then
        if (kstrt==1) then
            write (*,*) 'particle initialization error: ierr=', ierr
         endif
         call PPEXIT()
         stop
      endif
! initialize ions if moving ions
      if (movion) then 
      	npsi = 1
        nppi = 0
      	call mpdistr2h(relativity,mi_real,ci,parti,edges,nppi,npsi,vtxi,vtyi,vtzi,vx0i,vy0i,vz0i,npx,npy,&
                      &nx,ny,ipbc,x,y,density_x,density_y,ierr,x_flip=x_collide)
! check for macro ions initialization error
     	if (ierr /= 0) then
        	if (kstrt==1) then
           		write (*,*) 'particle initialization error: ierr=', ierr
        	end if
         	call PPEXIT()
         	stop
      	endif
      end if
!
! find number of macro electrons in each of mx, my tiles: updates kpic, nppmx
      irc = 0
      call mpdblkp2(part,kpic,npp,noff,nppmx,mx,my,mx1,delta,irc)
! allocate vector macro electrons data
      nppmx0 = max(1.0 + xtras, tile_density)*nppmx + 10
      ntmaxp = max(1,int(xtras*nppmx))
      npbmx = max(1,int(xtras*nppmx))
      nbmaxp = max(1,int(0.25*mx1*npbmx))
      allocate(ppart(idimp,nppmx0,mxyp1))
      allocate(ncl(8,mxyp1),ihole(2,ntmaxp+1,mxyp1))
!
! copy ordered macro electrons data for OpenMP
      call mpmovin2(part,ppart,kpic,npp,noff,mx,my,mx1,delta,irc)
! sanity check for macro electrons
      call mpcheck2(ppart,kpic,noff,nyp,nx,mx,my,mx1,nypmx,x,yp,irc)
!     do i=1,size(kpic) 
!         if(kpic(i)==1) then 
!             write(*,*) 'i=',i
!             write(*,*) ppart(1,1,i),ppart(2,1,i), ppart(3,1,i), ppart(4,1,i), ppart(5,1,i)
!         end if
!     end do

!
! find number of macro ions in each of mx, my tiles: updates kpici, nppmxi
	  if (movion) then
      	call mpdblkp2(parti,kpici,nppi,noff,nppmxi,mx,my,mx1,delta,irc)
! allocate vector macro ions data
      	nppmx0i = max(1.0 + xtras, tile_density)*nppmxi + 10
      	ntmaxpi = xtras*nppmxi
      	npbmxi  = xtras*nppmxi
      	nbmaxpi = 0.25*mx1*npbmxi
      	allocate(pparti(idimp,nppmx0i,mxyp1))
      	allocate(ncli(8,mxyp1),iholei(2,ntmaxpi+1,mxyp1))
!
! copy ordered macro ions data for OpenMP
      	call mpmovin2(parti,pparti,kpici,nppi,noff,mx,my,mx1,delta,irc)
! sanity check for macro ions
      	call mpcheck2(pparti,kpici,noff,nyp,nx,mx,my,mx1,nypmx,x,yp,irc)
	  end if
!
	  if (plasma) then
! Particle loading diagnostics for checking particles momentum/velocity initialization
! in some particular spatial cells
 	  	allocate(part_temp(idimp,nppmx0))
 	  	part_temp(:,:) =  ppart(:,:,1)
      	call DIAG_HISTOGRAM(ci,vtx,vty,vtz,N_histogram_ele,nppmx0,idimp,nppmx0,nxe,nypmx,&
                            part_temp,x,yp,delta,tdiag)
      	deallocate(part_temp)
      	if (movion) then
      		allocate(part_temp(idimp,nppmx0i))
			part_temp(:,:) = pparti(:,:,1)      
			call DIAG_HISTOGRAM(ci,vtxi,vtyi,vtzi,N_histogram_ion,nppmx0i,idimp,nppmx0i,&
		                        nxe,nypmx,part_temp,x,yp,delta,tdiag)
      		deallocate(part_temp)
      	end if
      end if
!
! initialize transverse electromagnetic fields
      exyz = cmplx(0.0,0.0)
      bxyz = cmplx(0.0,0.0)
! set magnitude of external magnetic field
      omt = sqrt(omx*omx + omy*omy + omz*omz)
!
      if (dt > 0.45*ci) then
         if (kstrt==1) then
            write (*,*) 'Warning: Courant condition may be exceeded!'
         endif
      endif
!
! initialization time
      	call dtimer(dtime,itime,1)
      	tinit = tinit + real(dtime)
!
! start timing loop
      call dtimer(dtime,ltime,-1)   
!
! * * * start main iteration loop * * *
!
! Initialization of physical time
      phtime = 0.
! ------------------------------------------------------------------------
! ------------------------------------------------------------------------
! LOOP STARTS
! ------------------------------------------------------------------------
! ------------------------------------------------------------------------
      do n = 1, nloop 
      ntime = n - 1
! Simulation results are saved every dphtime :
	  store_cond = (mod(phtime,dphtime) < dt).or.(ntime == nloop - 1)
!
! Just for information during the simulation run
	  if ( (kstrt==1) .and. (store_cond))then
		write (*,*) '============================='
		write (*,*) '| time = ', phtime,        ' |'
		write (*,*) '============================='
	  end if
!
      if (plasma) then
! deposit current with OpenMP:
! updates ppart and cue, and possibly ncl, ihole, irc
      	call dtimer(dtime,itime,-1)
      	call dtimer(dtime,itime,1)
      	tdjpost = tdjpost + real(dtime)
		cue = 0.
		if (.not. adiabatic_electrons)                                 &
		&call wmpdjpost2(ppart,cue,kpic,ncl,ihole,noff,nyp,qme,dth,ci,     &
		                &tdjpost,nx,ny,mx,my,mx1,ipbc,relativity,list,x,y,delta,irc)
!
! updates pparti and cui, and possibly ncli, iholei, irc ( M. Touati )
	  	if (movion) then
	  	    cui = 0.
			call wmpdjpost2(pparti,cui,kpici,ncli,iholei,noff,nyp,qmi,dth,ci,     &
		                  &tdjpost,nx,ny,mx,my,mx1,ipbc,relativity,list,x,y,delta,irc)
	  	end if
!
! reorder particles by tile with OpenMP and MPI
! updates: ppart, kpic, and irc and possibly ncl and ihole
		 if (.not. adiabatic_electrons)                                 &
		 &call ompmove2(ppart,kpic,ncl,ihole,noff,nyp,tsort,tmov,kstrt,nvp, &
		              &nx,ny,mx,my,npbmx,nbmaxp,mx1,list,x,y,irc)
! updates: pparti, kpici, and irc and possibly ncli and iholei ( M. Touati )
	  	if (movion) then
			call ompmove2(pparti,kpici,ncli,iholei,noff,nyp,tsort,tmov,kstrt,nvp, &
			             &nx,ny,mx,my,npbmxi,nbmaxpi,mx1,list,x,y,irc)
	  	end if
!
! deposit electron charge with OpenMP: updates qe
      	call dtimer(dtime,itime,-1)
      	call dtimer(dtime,itime,1)
      	tdpost = tdpost + real(dtime)
      	qe = 0.
     	if (.not. adiabatic_electrons)                                 &
     	&call mppost2(ppart,qe,kpic,noff,qme,tdpost,mx,my,mx1,x,yp,delta)
!
! add guard cells with OpenMP: updates cue, qe
     	call wmpnacguard2(cue,nyp,tguard,nx,kstrt,nvp)
     	call wmpaguard2(qe,nyp,tguard,nx,kstrt,nvp)
! deposit ion charge with OpenMP: updates qi ( M. Touati )
	  	if (movion) then
	  	    qi = 0.
	  		call mppost2(pparti,qi,kpici,noff,qmi,tdpost,mx,my,mx1,x,yp,delta)
! add guard cells with OpenMP: updates cui, qi ( M. Touati )
	    	call wmpnacguard2(cui,nyp,tguard,nx,kstrt,nvp)
      		call wmpaguard2(qi,nyp,tguard,nx,kstrt,nvp)
	  	end if
! adiabatic electrons: add the fluid electron charge and current
      if (adiabatic_electrons) then
         call ae_step(exyz,bxyz,qi,qe,cue,dt,tfft,tfmov,ae_iter)
         ae_itmax = max(ae_itmax,ae_iter)
         if (store_cond .and. (kstrt==1)) then
            write (*,'(a,2i6)') ' adiabatic electrons: max Newton and CG '&
     &//'iterations since the last output: ', ae_itmax
            ae_itmax = 0
         endif
      endif
! Diagnostic of the two first particle distribution moments in real space ( M Touati )
      cutot = cue
      qtot  = qe
      if (movion) then
        cutot = cutot + cui
        qtot  = qtot  + qi
      end if

      if (store_cond) then
         do ix=1,nx
             do iy=1,nyp
                 sfield(ix,iy) = qe(ix,iy)
              end do
         end do
         write(*,*) 'write rho'
         call file%new(iter=ntime, basePath='MS', axisLabels=(/'x','y'/), &
     &   gridSpacing = real(delta,4), position=(/ 0.0_4, 0.0_4 /), & 
     &   gridGlobalOffset=(/ 0.0d0, 0.0d0 /) , records='rho', filenamebase = 'currents',  &
     &   filepath='e-CURRENT/' )
!    &   gridGlobalOffset=(/0.0d0, 0.0d0/),&
         call pwfield(pp,file,sfield,(/nx,ny/),(/nx,nyp/),(/0,noff/),ierr)
         if (adiabatic_electrons) then
            do ix=1,nx
               do iy=1,nyp
                  sfield(ix,iy) = ae_phi(ix,iy)
               end do
            end do
            call file%new(iter=ntime, basePath='MS', axisLabels=(/'x','y'/), &
     &      gridSpacing = real(delta,4), position=(/ 0.0_4, 0.0_4 /), &
     &      gridGlobalOffset=(/ 0.0d0, 0.0d0 /) , records='phi', filenamebase = 'currents',  &
     &      filepath='e-CURRENT/' )
            call pwfield(pp,file,sfield,(/nx,ny/),(/nx,nyp/),(/0,noff/),ierr)
         end if
      do ix=1,nx
             do iy=1,nyp
                 sfield(ix,iy) = cue(1,ix,iy)
              end do
         end do
         write(*,*) 'write jx'
         call file%new(iter=ntime, basePath='MS', axisLabels=(/'x','y'/), &
     &   gridSpacing = real(delta,4), position=(/ 0.0_4, 0.0_4 /), & 
     &   gridGlobalOffset=(/ 0.0d0, 0.0d0 /) , records='jx', filenamebase = 'currents',  &
     &   filepath='e-CURRENT/' )
!    &   gridGlobalOffset=(/0.0d0, 0.0d0/),&
!    &   position=(/0.0,0.0/))
         call pwfield(pp,file,sfield,(/nx,ny/),(/nx,nyp/),(/0,noff/),ierr)
      do ix=1,nx
             do iy=1,nyp
                 sfield(ix,iy) = cue(2,ix,iy)
              end do
         end do
         write(*,*) 'write jy'
         call file%new(iter=ntime, basePath='MS', axisLabels=(/'x','y'/), &
     &   gridSpacing = real(delta,4), position=(/ 0.0_4, 0.0_4 /), & 
     &   gridGlobalOffset=(/ 0.0d0, 0.0d0 /) , records='jy', filenamebase = 'currents',  &
     &   filepath='e-CURRENT/' )
!    &   gridGlobalOffset=(/0.0d0, 0.0d0/),&
!    &   position=(/0.0,0.0/))
         call pwfield(pp,file,sfield,(/nx,ny/),(/nx,nyp/),(/0,noff/),ierr)
         do ix=1,nx
             do iy=1,nyp
                 sfield(ix,iy) = cue(3,ix,iy)
              end do
         end do
         write(*,*) 'write jz'
         call file%new(iter=ntime, basePath='MS', axisLabels=(/'x','y'/), &
     &   gridSpacing = real(delta,4), position=(/ 0.0_4, 0.0_4 /), & 
     &   gridGlobalOffset=(/ 0.0d0, 0.0d0 /) , records='jz', filenamebase = 'currents',  &
     &   filepath='e-CURRENT/' )
!    &   gridGlobalOffset=(/0.0d0, 0.0d0/),&
!    &   position=(/0.0,0.0/))
         call pwfield(pp,file,sfield,(/nx,ny/),(/nx,nyp/),(/0,noff/),ierr)
! ion (positron) charge and current; jx, jy, jz used to be the transverse
! part of the TOTAL current of the previous step (cu_diag), mislabelled
      if (movion) then 
         do ix=1,nx
             do iy=1,nyp
                 sfield(ix,iy) = qi(ix,iy)
              end do
         end do
         call file%new(iter=ntime, basePath='MS', axisLabels=(/'x','y'/), &
     &   gridSpacing = real(delta,4), position=(/ 0.0_4, 0.0_4 /), & 
     &   gridGlobalOffset=(/ 0.0d0, 0.0d0 /) , records='rho', filenamebase = 'currents',  &
     &   filepath='i-CURRENT/' )
!    &   gridGlobalOffset=(/0.0d0, 0.0d0/),&
         call pwfield(pp,file,sfield,(/nx,ny/),(/nx,nyp/),(/0,noff/),ierr)
      do ix=1,nx
             do iy=1,nyp
                 sfield(ix,iy) = cui(1,ix,iy)
              end do
         end do
         call file%new(iter=ntime, basePath='MS', axisLabels=(/'x','y'/), &
     &   gridSpacing = real(delta,4), position=(/ 0.0_4, 0.0_4 /), & 
     &   gridGlobalOffset=(/ 0.0d0, 0.0d0 /) , records='jx', filenamebase = 'currents',  &
     &   filepath='i-CURRENT/' )
!    &   gridGlobalOffset=(/0.0d0, 0.0d0/),&
!    &   position=(/0.0,0.0/))
         call pwfield(pp,file,sfield,(/nx,ny/),(/nx,nyp/),(/0,noff/),ierr)
      do ix=1,nx
             do iy=1,nyp
                 sfield(ix,iy) = cui(2,ix,iy)
              end do
         end do
         call file%new(iter=ntime, basePath='MS', axisLabels=(/'x','y'/), &
     &   gridSpacing = real(delta,4), position=(/ 0.0_4, 0.0_4 /), & 
     &   gridGlobalOffset=(/ 0.0d0, 0.0d0 /) , records='jy', filenamebase = 'currents',  &
     &   filepath='i-CURRENT/' )
!    &   gridGlobalOffset=(/0.0d0, 0.0d0/),&
!    &   position=(/0.0,0.0/))
         call pwfield(pp,file,sfield,(/nx,ny/),(/nx,nyp/),(/0,noff/),ierr)
         do ix=1,nx
             do iy=1,nyp
                 sfield(ix,iy) = cui(3,ix,iy)
              end do
         end do
         call file%new(iter=ntime, basePath='MS', axisLabels=(/'x','y'/), &
     &   gridSpacing = real(delta,4), position=(/ 0.0_4, 0.0_4 /), & 
     &   gridGlobalOffset=(/ 0.0d0, 0.0d0 /) , records='jz', filenamebase = 'currents',  &
     &   filepath='i-CURRENT/' )
!    &   gridGlobalOffset=(/0.0d0, 0.0d0/),&
!    &   position=(/0.0,0.0/))
         call pwfield(pp,file,sfield,(/nx,ny/),(/nx,nyp/),(/0,noff/),ierr)
      end if ! (movion)
      end if ! (store_cond)

      end if
!
! test case : generate a 2D-cylidrical EM wave generated from x1,y1 < x,y < x2,y2
!     cutot = 0.
!     qtot  = 0.
!     ! centered case :
!     x1 = 255.
!     x2 = 257.
!     y1 = 255.
!     y2 = 257.
!     cu0    = -1.e1
!     v0     = 1.e-3 / ci
!     n0     = - cu0/v0 

! pulse to check dispersion
!     if (phtime .lt. 0.1) then 
!     write(*,*)'time=',phtime
!     do ii=1,nxe
!           do jj=1,nypmx
!                 if ( (x(ii)  >= x1) .and. (x(ii)  <= x2)) then 
!                 if ( (yp(jj) >= y1) .and. (yp(jj) <= y2)) then
!                       cutot(3,ii,jj) = cu0*sin(omega0*(phtime+0.5*dt))
!                       wpsrc = wpsrc - (cutot(3,ii,jj)*fxyze(3,ii,jj)*delta(1)*delta(2)*dt)
!                 end if
!                 end if
!           end do
!     end do
!     end if
!  point charge in space + time 

! Add laser pulse fields in real space
        if ((phtime >= tlaunch) .and. laserpulse) then
         !  isign = 1

            call LaunchLaser(cutot,bxyze,wl,x,yp,affp,delta,ci,dt,phtime,L_PML,theta,polardir,tlaunch,FWHMt,&
                           FWHMs,xfocal,yfocal,omega0,a0,BCx,BCy,nx,nyp,nxe,nypmx,ntime,propdir,shape,laserpulse)
            ! copy guard cells with OpenMP: updates fxyze, bxyze
            ! The antenna is a current sheet added to cutot by LaunchLaser;
            ! the field-injection path below is left disabled (as before the
            ! test-charge work).
    !       call wmpncguard2(fxyze,nyp,tguard,nx,kstrt,nvp)
    !       call wmpncguard2(bxyze,nyp,tguard,nx,kstrt,nvp)
    !       call wmpfft2rn(fxyze,exyzl,noff,nyp,isign,mixup,sct,tfft,tfmov,nx,  &
    !           &ny,kstrt,nvp,kyp,nterf,ierr)
    !       call wmpfft2rn(bxyze,bxyzl,noff,nyp,isign,mixup,sct,tfft,tfmov,nx,  &
    !           &ny,kstrt,nvp,kyp,nterf,ierr)
    !       call mpemfield2(exyz,exyzl,FDTD,ffc,isign,kx,ky,ax,ay,tfield,nx,ny,kstrt)
    !       call mpemfield2(bxyz,bxyzl,FDTD,ffc,isign,kx,ky,ax,ay,tfield,nx,ny,kstrt)
    !       exyz = exyz + exyzl
    !       bxyz = bxyz + bxyzl
        end if



!
! transform charge to fourier space with OpenMP:
! updates qt, nterf, and ierr, modifies qtot
      isign = -1
      call wmpfft2r(qtot,qt,noff,nyp,isign,mixup,sct,tfft,tfmov,nx,ny,&
     &kstrt,nvp,kyp,nterf,ierr)
! filter the charge with the same f(k) as the current (keeps the electric
! and magnetic forces on a relativistic beam consistent)
      if (filter_k > 0.) call mpfilter2s(qt,filter_k,kx,ky,nx,ny,kstrt,tfield)
!
! transform current to fourier space with OpenMP:
! updates cut, nterf, and ierr, modifies cut
      isign = -1
      call wmpfft2rn(cutot,cut,noff,nyp,isign,mixup,sct,tfft,tfmov,nx,  &
     &ny,kstrt,nvp,kyp,nterf,ierr)
!
! Diagnostic of the two first particle distribution moments in Fourier space ( M Touati )
!     if (store_cond) then
!       call mprdvmodes2(cut,cuf,tdiag,nx,ny,modesx,modesy,kstrt)
!       call mprdmodes2(qt,qf,tdiag,nx,ny,modesx,modesy,kstrt)
!        call DIAG_FOURIER_MOMENTS(N_rho_Fourier, N_rho_Fourier_arg,&
!                                  N_jx_Fourier, N_jx_Fourier_arg,&
!                                  N_jy_Fourier, N_jy_Fourier_arg,&
!                                 N_jz_Fourier, N_jz_Fourier_arg,&
!                                 modesyd, modesxpd, kxp, nye,&
!                                 de, phtime, kpx, ky, qf, cuf, tdiag)
!     end if
!
! take transverse part of current with OpenMP: updates cut
      call mpcuperp2(cut,FDTD,tfield,nx,ny,kstrt,kx,ky)
! low-pass filter of the current (numerical Cherenkov mitigation)
      if (filter_k > 0.) call mpfilter2(cut,filter_k,kx,ky,nx,ny,kstrt,tfield)

      isign = 1
      cut_diag = cut
      call wmpfft2rn(cu_diag,cut_diag,noff,nyp,isign,mixup,sct,tfft,tfmov,nx,  &
     &ny,kstrt,nvp,kyp,nterf,ierr)
!
! calculate electromagnetic fields in fourier space with OpenMP:
! updates exyz, bxyz, wf, wm
      if (ntime==0) then
! initialize electromagnetic fields from darwin fields
! calculate initial darwin magnetic field
         call mpibpois2(cut,bxyz,ffc,ci,wm,tfield,nx,ny,kstrt,kx,ky)
         wf = 0.0
! calculate initial darwin electric field
         allocate(amu(4,nxe,nypmx),amut(4,nye,kxp),dcut(ndim,nye,kxp))
         amu = 0.0
         call wmpgmjpost2(ppart,amu,kpic,noff,qme,ci,tdjpost,mx,my,mx1, &
     &relativity,x,yp,delta)
         call wmpnacguard2(amu,nyp,tguard,nx,kstrt,nvp)
         isign = -1
         call wmpfft2rn(amu,amut,noff,nyp,isign,mixup,sct,tfft,tfmov,   &
     &nx,ny,kstrt,nvp,kyp,nterf,ierr)
         
         call mpdcuperp2(dcut,amut,tfield,nx,ny,kstrt,kx,ky)
         
         call mpetfield2(dcut,exyz,ffc,affp,ci,wf,tfield,nx,ny,kstrt)
         deallocate(amu)
         deallocate(amut)
         deallocate(dcut)
         dth = 0.5*dt
! initialize pml fields in case of absorbing boundary conditions
         if (((BCx == 0) .or. (BCy == 0))) then
			 call mpmaxwel2pml_init(vpml_exyz,vpml_bxyz,vpml_exyz_corr,vpml_bxyz_corr,&
	  	                            exyz,bxyz,nye,kxp,nyh)
	  	 else if (FDTD > 0) then
	  	 	call mpmaxwel2_init(exyz,bxyz,exyz_corr,bxyz_corr,nye,kxp,nyh)
         end if
! update electromagnetic fields
      else
! absorbing boundary conditions case
      	 if (((BCx == 0) .or. (BCy == 0))) then
      	 	call mpmaxwel2pml(PML_scheme,ndim,nx,nxe,ny,nye,nyp,nypmx,nxhy,nxyh,nyh,kxp,kyp,&
	                          nvp,kstrt,noff,BCx,BCy,L_PML,ax,ay,affp,ci,dt,kx,ky,x,yp,delta,sigma,&
	                          ffc,cut,nterf,ierr,mixup,wm,wf,tfield,tfmov,tguard,&
	                          tfft,vpml_exyz,vpml_bxyz,FDTD,vpml_exyz_corr,vpml_bxyz_corr,&
	  	                      sct,exyz,bxyz,wescx,wescy,wfppml,wmppml,wfpdump,wmpdump)
       	 else
! periodic boundary conditions case
         	call mpmaxwel2(exyz,bxyz,FDTD,exyz_corr,bxyz_corr,cut,ffc,&
         	               affp,ci,dt,wf,wm,tfield,nx,ny,kstrt,kx,ky,ax,ay,psatd=psatd)
            if (BCx == 2) call oneway_apply(exyz,bxyz,owx,ci,FDTD,kx,ky,  &
     &tfield,ndim,nx,ny,nxe,nypmx,nyp,noff,kyp,kstrt,nvp,mixup,sct,tfft,&
     &tfmov,nterf,ierr)
     	 endif
      endif
!
! Modification of cells volume in case of Non Square Cells
      we = we * volume
      wf = wf * volume
      wm = wm * volume

!
! calculate longitudinal force/charge in fourier space with OpenMP:
! updates fxyt, we
      call mppois2(qt,fxyt,ffc,we,tfield,nx,ny,kstrt,kx,ky)
! quasi-neutral adiabatic electrons: field from the Boltzmann potential
      if (adiabatic_electrons) call ae_efield(fxyt,tfft,tfmov)
! DEBUG
!      if((fxyt(1,1,1)) .ne. fxyt(1,1,1)) write(*,*) 'FXYT NAN alert, TIME=',n, we
! DEBUG
!

!
! add longitudinal and transverse electric fields with OpenMP:
! updates fxyt
      isign = 1
      call mpemfield2(fxyt,exyz,FDTD,ffc,isign,kx,ky,ax,ay,tfield,nx,ny,kstrt)
! copy magnetic field with OpenMP: updates bxyt
      isign = -1
      call mpemfield2(bxyt,bxyz,FDTD,ffc,isign,kx,ky,ax,ay,tfield,nx,ny,kstrt)
! DEBUG
!      if((bxyz(1,1,1)) .ne. bxyz(1,1,1)) write(*,*) 'BXYZ NAN alert, TIME=',n, wm
! DEBUG

!     do i=1,nye
!         do j=1,kxp
!             if((bxyz(1,i,j)) .ne. bxyz(1,i,j)) write(*,*) 'BXYZ NAN alert',i,j,'TIME=',n
!         end do
!     end do

! Diagnostic of electromagnetic fields in Fourier space ( M Touati )
!     if (store_cond) then
!       call mprdvmodes2(exyz,exyzf,tdiag,nx,ny,modesx,modesy,kstrt)
!       call mprdvmodes2(bxyz,bxyzf,tdiag,nx,ny,modesx,modesy,kstrt)
!       call DIAG_FOURIER_FIELDS(N_Ex_Fourier, N_Ey_Fourier, N_Ez_Fourier,&
!                                N_Bx_Fourier, N_By_Fourier, N_Bz_Fourier,&
!                                N_Ex_Fourier_arg, N_Ey_Fourier_arg, N_Ez_Fourier_arg,&
!                                N_Bx_Fourier_arg, N_By_Fourier_arg, N_Bz_Fourier_arg,&
!                                modesxpd, modesyd, kxp, nye,&
!                                de, phtime, kpx, ky, exyzf, bxyzf, tdiag)
!     end if

!
! transform force to real space with OpenMP:
! updates fxyze, nterf, and ierr, modifies fxyt
      isign = 1
      call wmpfft2rn(fxyze,fxyt,noff,nyp,isign,mixup,sct,tfft,tfmov,nx&
     &,ny,kstrt,nvp,kyp,nterf,ierr)
!     do i=1,nye
!         do j=1,kxp
!             if((fxyt(1,i,j)) .ne. fxyt(1,i,j)) write(*,*) 'NAN alert',i,j
!         end do
!     end do
!
! transform magnetic field to real space with OpenMP:
! updates bxyze, nterf, and ierr, modifies bxyt
      isign = 1
      call wmpfft2rn(bxyze,bxyt,noff,nyp,isign,mixup,sct,tfft,tfmov,nx&
     &,ny,kstrt,nvp,kyp,nterf,ierr)
!     do i=1,nye
!         do j=1,kxp
!             if((bxyt(1,i,j)) .ne. bxyt(1,i,j)) write(*,*) 'NAN alert',i,j
!         end do
!     end do

!
! add constant to magnetic field with OpenMP: updates bxyze
      if (omt > 0.0) call mpbaddext2(bxyze,nyp,tfield,omx,omy,omz,nx)
!
! copy guard cells with OpenMP: updates fxyze, bxyze
      call wmpncguard2(fxyze,nyp,tguard,nx,kstrt,nvp)
      call wmpncguard2(bxyze,nyp,tguard,nx,kstrt,nvp)
! Update the Poynting vector
	  call UPDATE_POYNTING(ci,affp,dt,L_PML,delta,x,yp,fxyze,bxyze,&
	                       BCx,BCy,nx,ny,nyp,nxe,nypmx,pixyze,wpesc,wpescx,wpescy,tdiag)
	  call wmpncguard2(pixyze,nyp,tguard,nx,kstrt,nvp)
! Diagnostic of electromagnetic fields in real space ( M Touati )
      if (store_cond) then
         do ix=1,nx
             do iy=1,nyp
                 sfield(ix,iy) = fxyze(1,ix,iy)
              end do
         end do
         write(*,*) 'write ex'
         call file%new(iter=ntime, basePath='MS', axisLabels=(/'x','y'/), &
     &   gridSpacing = real(delta,4), position=(/ 0.0_4, 0.0_4 /), & 
     &   gridGlobalOffset=(/ 0.0d0, 0.0d0 /) , records='E1', filenamebase = 'EandB',  &
     &   filepath='EMF/' )
!    &   gridGlobalOffset=(/0.0d0, 0.0d0/),&
!    &   position=(/0.0,0.0/))

         write(*,*) 'write ey'
!        call file%new(iter=ntime, axisLabels = (/'x','y'/), &
!    & gridSpacing=delta, gridGlobalOffset=(/ 0.0d0, 0.0d0 /), &
!    & basePath='MS',  records='E1')
         call pwfield(pp,file,sfield,(/nx,ny/),(/nx,nyp/),(/0,noff/),ierr)
         do ix=1,nx
             do iy=1,nyp
                 sfield(ix,iy) = fxyze(2,ix,iy)
              end do
         end do
         write(*,*) 'write ez'
         call file%new(iter=ntime, basePath='MS', axisLabels=(/'x','y'/), &
     &   gridSpacing = real(delta,4), position=(/ 0.0_4, 0.0_4 /), & 
     &   gridGlobalOffset=(/ 0.0d0, 0.0d0 /) , records='E2',filenamebase ='EandB',filepath='EMF/')
!        call file%new(iter=ntime,axisLabels = (/'x','y'/), &
!    & gridSpacing=delta, gridGlobalOffset=(/ 0.0d0, 0.0d0 /),&
!    & basePath='MS', meshesPath='FLD', records='E2')
         call pwfield(pp,file,sfield,(/nx,ny/),(/nx,nyp/),(/0,noff/),ierr)
         do ix=1,nx
             do iy=1,nyp
                 sfield(ix,iy) = fxyze(3,ix,iy)
              end do
         end do

         write(*,*) 'write bx'
         call file%new(iter=ntime, basePath='MS', axisLabels=(/'x','y'/), &
     &   gridSpacing = real(delta,4), position=(/ 0.0_4, 0.0_4 /), & 
     &   gridGlobalOffset=(/ 0.0d0, 0.0d0 /) , records='E3',filenamebase ='EandB',filepath='EMF/')
!        call file%new(iter=ntime,axisLabels = (/'x','y'/), &
!    & gridSpacing=delta, gridGlobalOffset=(/ 0.0d0, 0.0d0 /),&
!    & basePath='MS', meshesPath='FLD', records='E3')
         call pwfield(pp,file,sfield,(/nx,ny/),(/nx,nyp/),(/0,noff/),ierr)

! DIAG B Fields
         do ix=1,nx
             do iy=1,nyp
                 sfield(ix,iy) = bxyze(1,ix,iy)
              end do
         end do
         write(*,*) 'write by'
         call file%new(iter=ntime, basePath='MS', axisLabels=(/'x','y'/), &
     &   gridSpacing = real(delta,4), position=(/ 0.0_4, 0.0_4 /), & 
     &   gridGlobalOffset=(/ 0.0d0, 0.0d0 /) , records='B1', filenamebase = 'EandB',  &
     &   filepath='EMF/' )
!    &   gridGlobalOffset=(/0.0d0, 0.0d0/),&
!    &   position=(/0.0,0.0/))

!        call file%new(iter=ntime, axisLabels = (/'x','y'/), &
!    & gridSpacing=delta, gridGlobalOffset=(/ 0.0d0, 0.0d0 /), &
!    & basePath='MS',  records='B1')
         call pwfield(pp,file,sfield,(/nx,ny/),(/nx,nyp/),(/0,noff/),ierr)
         do ix=1,nx
             do iy=1,nyp
                 sfield(ix,iy) = bxyze(2,ix,iy)
              end do
         end do
         call file%new(iter=ntime, basePath='MS', axisLabels=(/'x','y'/), &
     &   gridSpacing = real(delta,4), position=(/ 0.0_4, 0.0_4 /), & 
     &   gridGlobalOffset=(/ 0.0d0, 0.0d0 /) , records='B2',filenamebase ='EandB',filepath='EMF/')
!        call file%new(iter=ntime,axisLabels = (/'x','y'/), &
!    & gridSpacing=delta, gridGlobalOffset=(/ 0.0d0, 0.0d0 /),&
!    & basePath='MS', meshesPath='FLD', records='B2')
         call pwfield(pp,file,sfield,(/nx,ny/),(/nx,nyp/),(/0,noff/),ierr)
         do ix=1,nx
             do iy=1,nyp
                 sfield(ix,iy) = bxyze(3,ix,iy)
              end do
         end do
         write(*,*) 'write bz'
         call file%new(iter=ntime, basePath='MS', axisLabels=(/'x','y'/), &
     &   gridSpacing = real(delta,4), position=(/ 0.0_4, 0.0_4 /), & 
     &   gridGlobalOffset=(/ 0.0d0, 0.0d0 /) , records='B3',filenamebase ='EandB',filepath='EMF/')
!        call file%new(iter=ntime,axisLabels = (/'x','y'/), &
!    & gridSpacing=delta, gridGlobalOffset=(/ 0.0d0, 0.0d0 /),&
!    & basePath='MS', meshesPath='FLD', records='B3')
         call pwfield(pp,file,sfield,(/nx,ny/),(/nx,nyp/),(/0,noff/),ierr)
        call DIAG_POYNTING(N_Pix,N_Piy,N_Piz,&
                           nxe, nypmx, nyp, nx,&
                           de, phtime, yp, x, pixyze, tdiag)
      end if
!
	 if (plasma) then
! push particles with OpenMP:
! updates ppart and wke, and possibly ncl, ihole, irc
    	wke = 0.0
!	write(*,*)' BEFORE PUSH we, CHARGE, npp, test charge =', we, qbme, npp, ppart(:,1,265)
     	if (.not. adiabatic_electrons)                                 &
     	&call wmpbpush2(ppart,fxyze,bxyze,kpic,ncl,ihole,noff,nyp,qbme,dt, &
    				  &dth,ci,wke,tpush,nx,ny,mx,my,mx1,ipbc,relativity,list,x,y,delta,  &
    				  &irc)   
! XX
!       do i=1,mxyp1 
!           do j=1,kpic(i)
!               if (ppart(4,j,i) .lt. 100) ppart(4,j,i) = ppart(4,j,i)+10.0
!           end do
!       end do
!	write(*,*)' AFTER PUSH npp, test charge =', npp, ppart(:,1,265)
! XX
    	wke = me_real * wke
! updates pparti and wki, and possibly ncli, iholei, irc ( M. Touati )
	  	wki = 0.
    	if (movion) then
   			call wmpbpush2(pparti,fxyze,bxyze,kpici,ncli,iholei,noff,nyp,qbmi,dt, &
   						  &dth,ci,wki,tpush,nx,ny,mx,my,mx1,ipbc,relativity,list,x,y,delta,  &
   						  &irc)
    		wki = mi_real * wki
    	end if
! reorder particles by tile with OpenMP and MPI
! updates: ppart, kpic, and irc and possibly ncl and ihole
     	if (.not. adiabatic_electrons)                                 &
     	&call ompmove2(ppart,kpic,ncl,ihole,noff,nyp,tsort,tmov,kstrt,nvp, &
    				 &nx,ny,mx,my,npbmx,nbmaxp,mx1,list,x,y,irc)
! updates: pparti, kpici, and irc and possibly ncli and iholei ( M. Touati )
  		if (movion) then
    		call ompmove2(pparti,kpici,ncli,iholei,noff,nyp,tsort,tmov,kstrt,nvp, &
   						 &nx,ny,mx,my,npbmxi,nbmaxpi,mx1,list,x,y,irc)     
     	end if
!
! binary collisions, particles sorted by tile
      if (collisions .and. (mod(n,ncoll) == 0)) then
         if (.not. adiabatic_electrons) then
            call mpcoll2_like(ppart,kpic,csp(1),clnl(1,1),dtc,            &
     &(/n,1/),noff,nyp,nx,mx,my,mx1,delta,tcoll)
            if (movion) then
               call mpcoll2_unlike(ppart,kpic,csp(1),pparti,kpici,csp(2), &
     &clnl(1,2),dtc,(/n,2/),noff,nyp,nx,mx,my,mx1,delta,tcoll)
            else
               call mpcoll2_fixed(ppart,kpic,csp(1),Z_ion,qbn,clnl(1,2),  &
     &dtc,(/n,2/),noff,nyp,nx,mx,my,mx1,delta,tcoll)
            endif
         endif
         if (movion) call mpcoll2_like(pparti,kpici,csp(2),clnl(2,2),dtc, &
     &(/n,3/),noff,nyp,nx,mx,my,mx1,delta,tcoll)
      endif
!
! heat flux and temperature: a sample every nmom steps and at the output
      if (heat_flux) then
         hci = 0.
         if (relativity == 1) hci = ci
         if ((mod(ntime,max(1,nmom)) == 0) .or. store_cond) then
            if (.not. adiabatic_electrons) call hf_sample(hfe,ppart,kpic,&
     &noff,nyp,nx,mx,my,mx1,nxe,nypmx,delta,hci,tdiag)
            if (movion) call hf_sample(hfi,pparti,kpici,noff,nyp,nx,mx,  &
     &my,mx1,nxe,nypmx,delta,hci,tdiag)
         endif
         if (store_cond) then
            call hf_write(hfe,den_me*affp/volume,me_real,hci,pp,ntime,   &
     &'e-CURRENT/',noff,nyp,nx,ny,delta,kstrt,nvp,tdiag)
            call hf_write(hfi,di*affp/volume,mi_real,hci,pp,ntime,       &
     &'i-CURRENT/',noff,nyp,nx,ny,delta,kstrt,nvp,tdiag)
         endif
      endif
!
! Diagnostic of macro-particle phase space ( M Touati )
      	if (store_cond) then
        	call DIAG_PART(N_ele_px_vs_xy, N_ele_py_vs_xy, N_ele_pz_vs_xy, &
                           npp, idimp, nppmx0, mxyp1, Ndiag, de, phtime, ppart, tdiag)
        	if (movion) then
        		call DIAG_PART(N_ion_px_vs_xy, N_ion_py_vs_xy, N_ion_pz_vs_xy, &
                               nppi, idimp, nppmx0i, mxyp1, Ndiag, de, phtime, pparti, tdiag)
        	end if
! binned longitudinal phase space (x, px) of each species, summed over y
! and over the MPI ranks; rank 1 writes it (added December 2026)
            if (phase_space) then
               pmax_ps = phase_pmax
               if (pmax_ps <= 0.) pmax_ps = 1.5*max(abs(vx0), 1.)
               allocate(hps(nx,phase_np), wps(nx,phase_np))
               write(cps,'(i8.8)') ntime
               hps = 0.d0
               call DIAG_PHASE_BIN(hps, ppart, kpic, idimp, nppmx0, mxyp1, nx, &
                                   phase_np, delta(1), pmax_ps, tdiag)
               call PPDSUM(hps, wps, nx*phase_np)
               if (kstrt == 1) call DIAG_PHASE_WRITE('results/phase_x_px_ele_'//cps//'.bin', &
                                  hps, nx, phase_np, phtime, nx*delta(1), pmax_ps)
               if (movion) then
                  hps = 0.d0
                  call DIAG_PHASE_BIN(hps, pparti, kpici, idimp, nppmx0i, mxyp1, nx, &
                                      phase_np, delta(1), pmax_ps, tdiag)
                  call PPDSUM(hps, wps, nx*phase_np)
                  if (kstrt == 1) call DIAG_PHASE_WRITE('results/phase_x_px_ion_'//cps//'.bin', &
                                     hps, nx, phase_np, phtime, nx*delta(1), pmax_ps)
               end if
               deallocate(hps, wps)
            end if
      	end if
     end if
!
! energy diagnostic                   
      wt = we + wf + wm
      wtot(1) = wt
      wtot(2) = wke
      wtot(3) = wki
      wtot(4) = wfpdump
      wtot(5) = wmpdump
      wtot(6) = we
      wtot(7) = wf
      wtot(8) = wm
      wtot(9) = wpsrc
      wtot(10) = wfppml
      wtot(11) = wmppml
      wtot(12) = wpesc
      wtot(13) = wpescx
      wtot(14) = wpescy
      wtot(15) = wl
      call PPDSUM(wtot,work,15)
      wt   = wtot(1)
      wke  = wtot(2)
      wki  = wtot(3)
      wfdump = wtot(4)
      wmdump = wtot(5)
      wtdump = wfdump + wmdump
      we   = wtot(6)
      wf   = wtot(7)
      wm   = wtot(8)
      wsrc = wtot(9)
      wfpml = wtot(10)
      wfsim = wf - wfpml
      wmpml = wtot(11) 
      wmsim = wm - wmpml
      wtpml = wfpml + wmpml
      wtsim = wt - wtpml
      wesc  = wtot(12)
      wescx = wtot(13)
      wescy = wtot(14)
      wl    = wtot(15)
      if ( (kstrt==1) .and. (store_cond)) then
      	write (*,*)
        write (*,*) 'e- total particle instantaneous kinetic energy :' 
        write (*,*) '------------------------------------------------'
        write (*,'(3e14.7)') wke
        write (*,*)
        write (*,*) 'ions total particle instantaneous kinetic energy :' 
        write (*,*) '--------------------------------------------------'
        write (*,'(3e14.7)') wki
        write (*,*)
        write (*,*) 'instantaneous laser energy :' 
        write (*,*) '--------------------------------------------------'
        write (*,'(3e14.7)') wl
        write (*,*)
        if ((BCx == 1.) .and. (BCy == 1.)) then
			write (*,*) 'Instantaneous Electrostatic, Transverse Electric, Magnetic Field and Total Field Energies :'
			write (*,*) '-------------------------------------------------------------------------------------------'
			write (*,'(4e14.7)') we, wf, wm, wt
			write (*,*)
			write (*,*) 'Total Instantaneous Energy in the simulation box:'
			write (*,*) '-------------------------------------------------'
			write (*,'(3e14.7)') wki + wke + wt
			write (*,*)
        end if
        if ((BCx == 0.) .or. (BCy == 0.)) then
			write (*,*) 'Time integrated source of Electric energy in the effective simulation box :'
			write (*,*) '---------------------------------------------------------------------------'
			write (*,'(3e14.7)') wsrc
			write (*,*)
			write (*,*) 'Instantaneous Magnetic, Transverse Electric and Total energy in the effective simulation box :'
			write (*,*) '----------------------------------------------------------------------------------------------'
			write (*,'(3e14.7)') wmsim, wfsim, wtsim
			write (*,*)
			write (*,*) 'Instantaneous escaping energy from the effective simulation box to the pml layers:'
			write (*,*) '---------------------------------------------------------------------------------'
			write (*,'(3e14.7)') wesc
			write (*,*)
			write (*,*) 'Instantaneous Magnetic, Transverse Electric and Total energy in the PML layers :'
			write (*,*) '--------------------------------------------------------------------------------'
			write (*,'(3e14.7)') wmpml, wfpml, wtpml
			write (*,*)
			write (*,*) 'Time integrated Magnetic, Transverse Electric and Total Energy dumped in the PML layers :' 
			write (*,*) '-----------------------------------------------------------------------------------------'
			write (*,'(3e14.7)') wfdump, wmdump, wtdump
			write (*,*)
			write (*,*) 'Total Instantaneous Energy in the effective simulation box:'
        	write (*,*) '-----------------------------------------------------------'
        	write (*,'(3e14.7)') wki + wke + wtsim
        	write (*,*)
        end if 
      endif
      if (kstrt.eq.1) then
        call DIAG_ENERGY(BCx,BCy,movion,phtime,tdiag, &
                         N_es_fields, N_el_fields, N_ma_fields, &
                         N_kinetic_energy,N_ele_kinetic_energy, N_ion_kinetic_energy, &
                         N_el_fields_pml, N_ma_fields_pml, N_fields_src, &
           				 N_fields_esc, N_el_dumped, N_ma_dumped, &
                         we, wf, wm, wki+wke, wke, wki, wsrc, wfsim, wmsim, &
                         wesc,wfpml,wmpml,wfdump,wmdump)
      end if
! Physical time increment
      phtime = phtime + dt
      end do
!
! * * * end main iteration loop * * *
!
      ntime = ntime + 1
!
! loop time
      call dtimer(dtime,ltime,1)
      tloop = tloop + real(dtime)
!
      if (kstrt.eq.1) then
         write (*,*)
         write (*,*) 'ntime, relativity = ', ntime, relativity
         write (*,*) 'MPI nodes nvp = ', nvp
         wt = we + wf + wm
         write (*,*) 'Final Total Field, Kinetic and Total Energies:'
         write (*,'(3e14.7)') wt, wke, wke + wt
         write (*,*) 'Final Electrostatic, Transverse Electric and Magne&
     &tic Field Energies:'
         write (*,'(3e14.7)') we, wf, wm
!
         write (*,*)
         write (*,*) 'initialization time = ', tinit
         write (*,*) 'deposit time = ', tdpost
         write (*,*) 'current deposit time = ', tdjpost
         tdpost = tdpost + tdjpost
         write (*,*) 'total deposit time = ', tdpost
         write (*,*) 'guard time = ', tguard
         write (*,*) 'solver time = ', tfield
         write (*,*) 'field move time = ', tfmov
         write (*,*) 'fft and transpose time = ', tfft(1), tfft(2)
         write (*,*) 'push time = ', tpush
         write (*,*) 'particle move time = ', tmov
         write (*,*) 'sort time = ', tsort
         tfield = tfield + tguard + tfft(1) + tfmov
         write (*,*) 'total solver time = ', tfield
         tsort = tsort + tmov
         time = tdpost + tpush + tsort
         write (*,*) 'total particle time = ', time
         if (collisions) write (*,*) 'collision time = ', tcoll
         write (*,*) 'diagnostic time = ', tdiag
         wt = time + tfield
         tloop = tloop - wt
         write (*,*) 'total and additional time = ', wt, tloop
         write (*,*)
!
         wt = 1.0e+09/(real(nloop)*real(np))
         write (*,*) 'Push Time (nsec) = ', tpush*wt
         write (*,*) 'Deposit Time (nsec) = ', tdpost*wt
         write (*,*) 'Sort Time (nsec) = ', tsort*wt
         write (*,*) 'Total Particle Time (nsec) = ', time*wt
      endif
!
      call PPEXIT()
      end program
