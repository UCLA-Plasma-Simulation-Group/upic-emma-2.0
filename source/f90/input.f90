!> @file input.f90
!> @brief Reader of the text input deck 'input_deck' (module input).
!> @details Every line of the form '\#keyword value' (no space between '\#' and the keyword) sets the
!> public variable of the same name; any other line is a comment.  Keywords that are not listed in
!> read_input_deck are silently ignored (for example '\#Npic', '\#FTFD').  See the page
!> @ref input_deck for the meaning of every keyword.

!> @brief Reads the input deck and holds the simulation parameters.
!>
!> @details Call read_input_deck once at start-up; the public variables then hold
!> the values of the keywords found in the file input_deck.  Variables whose
!> keyword is absent keep their default (undefined for most of them), so every
!> keyword used by the main program should be present in the deck.
module input

	implicit none
	public :: read_input_deck, grid_cells
	
!=====================================================================================
!                      Public variables known in the whole code 
!            (see the input deck file 'input_deck' for the definitions)
!=====================================================================================
! Simulation options :
		!> \#N_threads: OpenMP threads per MPI process (0 = all available).
		integer, public          :: N_threads
		!> \#FDTD: Maxwell solver, 0 = spectral; N \> 0 = emulate an N-th order finite-difference (Yee) scheme (N even).
		integer, public          :: FDTD
		!> \#cfl: time step as a fraction (0..1) of the stability limit.
		real, public             :: cfl
		!> \#relativistic: relativistic particle push and loading (must be .true. in this version).
		logical, public          :: relativistic
		!> \#moving_ions: load and push one mobile ion species (otherwise ions are a uniform background).
		logical, public          :: moving_ions
		!> \#laserpulse: launch a laser with the antenna.
		logical, public          :: laserpulse
		!> \#plasma: load particles (.false. = vacuum).
		logical, public          :: plasma
		!> Test-charge flag (not read from the deck).
		logical, public          :: test_charge
		!> \#Delta_x: cell size in x.
		real, public             :: delta_x
		!> \#Delta_y: cell size in y.
		real, public             :: delta_y
      	        !> \#nx, \#ny: number of cells in x and y (MPI decomposition is along y).
      	        !> Any even numbers with the FFTW build, powers of two with
      	        !> FFT=builtin; FFTW is fastest when they have only small prime factors.
      	        !> When given, they override \#indx and \#indy.
      	        integer, public          :: nx_cells = 0, ny_cells = 0
      	        !> \#indx: nx = 2**indx cells in x (if \#nx is not given).
      	        integer, public          :: indx = 0
      	        !> \#indy: ny = 2**indy cells in y (if \#ny is not given).
      	        integer, public          :: indy = 0
		!> \#t_end: end time of the simulation.
		real, public             :: t_end
		!> \#units: ES (Debye length, 1/omega_p) or EM (c/omega_p, 1/omega_p).
		character(len=3), public :: units
! Plasma properties  :
		!> \#atomic_weight: ion atomic weight A.
		real, public             :: atomic_weight
		!> \#atomic_number: ion atomic number Z.
		real, public             :: atomic_number
		!> \#ionization_state: ion charge state Z* (converted to an integer).
		real, public             :: ionization_state
		!> \#param: vTe/c, used as 1/ci in ES units.
		real, public             :: param
		!> \#ax, \#ay: half-widths of the Gaussian particle shape (smoothing).
		real, public             :: ax, ay
		!> \#den_me: real electrons per macro electron.
		real, public             :: den_me
		!> \#NpicX, \#NpicY: macro electrons per cell in x and y, averaged over the box.
		real, public             :: NpicX,NpicY
		!> \#ptx, \#pty, \#ptz: thermal momenta (velocities if non-relativistic).
		real, public             :: ptx, pty, ptz
		!> \#px0, \#py0, \#pz0: drift momenta (velocities if non-relativistic).
		real, public             :: px0, py0, pz0
! Laser pulse properties
		!> \#propdir: laser propagation direction, 1 = x, 2 = y.
		integer, public          :: propdir
		!> \#theta: angle of incidence (not used by the plane-wave antenna).
		real, public             :: theta
                !> \#polardir: polarization, 0 = linear with E along z for propdir = 1.
                real, public             :: polardir
		!> \#shape: 0 = plane wave, 1 = Gaussian beam (propdir 1: propagation along x).
		integer, public          :: shape
		!> \#tlaunch: antenna switch-on time.
		real, public             :: tlaunch
		!> \#FWHMt: total duration of the sin^2 envelope; \#FWHMs: intensity FWHM of the
		!> Gaussian beam at focus (shape 1).
		real, public             :: FWHMt, FWHMs
		!> \#xfocal, \#yfocal: focus (waist) position of the Gaussian beam (shape 1).
		real, public             :: xfocal, yfocal
		!> \#omega0: laser frequency; \#a0: normalized peak vector potential.
		real, public             :: omega0, a0
! Boundary conditions
		!> \#BCx, \#BCy: field boundary conditions, 1 = periodic, 0 = PML (particles are always periodic).
		!> \#BCx 2 (with \#BCy 1): one-way absorbing layers of width \#L_PML at the x walls (vacuum there).
		integer, public          :: BCx, BCy
		!> \#PML_scheme: 0 = Yee-like, 1 = implicit PML update.
		integer, public          :: PML_scheme
		!> \#n_cond_PML: exponent of the PML conductivity profile (3 to 4 recommended).
		real, public             :: n_cond_PML
		!> \#L_PML: PML thickness in length units.
		real, public             :: L_PML
! Diagnostics :
		!> \#Delta_t_diag: time between HDF5/text outputs.
		real, public             :: Delta_t_diag		
! density
        !> \#density_x, \#density_y: density shape in x (variable x1) and y (variable x2).
        character(len=2048), public :: density_x, density_y
! Maxwell solver, current filter and counterstreaming load (December 2026)
        !> \#psatd: .true. = spectral solver with exact vacuum dispersion
        !> (MPPMAXWEL2_PSATD, needs FDTD 0 and periodic field boundaries);
        !> .false. (default) = spectral leap-frog.
        logical, public          :: psatd = .false.
        !> \#filter_k: low-pass filter of the current and the charge in Fourier space,
        !> f = exp(-(kx/(filter_k*kx_max))**8 - (ky/(filter_k*ky_max))**8);
        !> 0 (default) = no filter.  Typical value for relativistic beams: 0.5.
        real, public             :: filter_k = 0.
        !> \#x_collide: particles loaded at x \>= x_collide get the drift
        !> (-px0, py0, pz0) instead of (px0, py0, pz0), which sets up two
        !> colliding flows; 0 (default) = the same drift everywhere.
        real, public             :: x_collide = 0.
        !> \#tile_density: capacity of the particle tile arrays, as a multiple of
        !> the largest number of particles per tile at t = 0 (default 1.5).  Raise
        !> it when the density grows (colliding flows, shocks, compression);
        !> otherwise the run stops with "mporder2b error: nppmx".
        real, public             :: tile_density = 1.5
        !> \#phase_space: write the binned longitudinal phase space (x, px), summed
        !> over y, of electrons and ions at every dump to
        !> results/phase_x_px_\<ele|ion\>_\<iteration\>.bin (default .false.).
        logical, public          :: phase_space = .false.
        !> \#phase_pmax: px range of the phase space, -phase_pmax..phase_pmax in
        !> m c (default 0 = 1.5 max(|px0|, 1)).
        real, public             :: phase_pmax = 0.
        !> \#phase_np: number of px bins of the phase space (default 400); x is
        !> binned per cell.
        integer, public          :: phase_np = 400
        !> \#Ndiag: stride of the raw particle samples in results/ele_px_vs_xy\<rank\>.dat
        !> and the like (every Ndiag-th particle slot of each tile); 0 (default) =
        !> nx*nx - 1, which keeps about one particle per tile.
        integer, public          :: Ndiag_in = 0
! electrostatic code (upic-es) only
        !> \#dt: time step of upic-es, in 1/omega_pe (the EM code sets dt from cfl).
        real, public             :: dt_in = 0.
        !> \#e0: amplitude of the upic-es driver field E_x, in m omega_pe^2 dx / e.
        real, public             :: e0 = 0.
        !> \#modes: mode number of the upic-es driver along x, k = 2 pi modes / nx;
        !> also the mode written to results/es_mode.dat.
        integer, public          :: modes = 0
        !> \#w0: transverse 1/e half-width of the upic-es driver in dx (0 = uniform in y).
        real, public             :: w0 = 0.
        !> \#t_drive: the upic-es driver is on for 0 <= t < t_drive (<= 0: the whole run).
        real, public             :: t_drive = 0.
        !> \#counter_stream: upic-es loads half of the electrons with drift +(px0,py0,pz0)
        !> and half with the opposite drift (two-stream set-up).
        logical, public          :: counter_stream = .false.
        !> \#Ti_Te: ion to electron temperature ratio of upic-es (mobile ions).
        real, public             :: Ti_Te = 1.
! adiabatic (Boltzmann) electrons with kinetic ions (SBS, filamentation)
        !> \#adiabatic_electrons: electrons are a Boltzmann fluid, not particles.
        logical, public          :: adiabatic_electrons = .false.
        !> \#Te: electron temperature in m_e c^2 (or \#Te_keV in keV); EM code only,
        !> upic-es takes Te = ptx**2.
        real, public             :: Te_ae = 0.
        !> \#quasineutral: rho_e = -rho_i instead of the nonlinear Poisson solve.
        logical, public          :: quasineutral = .false.
        !> \#Up_tau: < 0 (default): cycle-averaged ponderomotive potential from A and E_T
        !> (needs #omega0); > 0: time constant of a filter of gamma - 1; 0: instantaneous.
        real, public             :: Up_tau = -1.
        !> \#ae_tol: convergence of the potential, relative to Te.
        real, public             :: ae_tol = 1.e-6
        !> \#t_rise: rise/fall time of a flat-topped laser envelope of total length
        !> \#FWHMt (0 = the sin^2 pulse).
        real, public             :: t_rise = 0.
! binary collisions and f(v) diagnostic of upic-es (module modibcoll2)
        !> \#collisions: binary Coulomb collisions (upic-es with immobile
        !> ions; upic-es-gpu and upic-emma-gpu also with mobile ions).
        logical, public          :: collisions = .false.
        !> \#omega_pe_MKS: omega_pe of the box-averaged density in rad/s.
        real, public             :: omega_pe_MKS = 0.
        !> \#coulomb_log: Coulomb logarithm (must be > 0 here).
        real, public             :: coulomb_log = 0.
        !> \#ncoll: steps between collisions.
        integer, public          :: ncoll = 1
        !> \#coll_avg_current: upic-emma-gpu deposits the mean of the currents before
        !> and after the collisions (Vay et al., arXiv:2410.14859, mid x-push),
        !> which removes numerical heating; .false. = the current after them.
        logical, public          :: coll_avg_current = .true.
        !> \#Delta_t_fv: interval of the f(|v-<v>|) output (0 = off).
        real, public             :: Delta_t_fv = 0.
        !> \#heat_flux: write the heat flux q1, q2, q3 and the temperature T of
        !> every particle species on the grid at every output, averaged since the
        !> last one (on this branch: upic-es-gpu and upic-emma-gpu, CUDA).
        logical, public          :: heat_flux = .false.
        !> \#nmom: number of steps between two samples of \#heat_flux.
        integer, public          :: nmom = 10
! large runs
        !> \#temperature_x: electron temperature profile (upic-es, GPU codes), an
        !> expression in x1 relative to \#ptx**2 (default: uniform).
        character(len=2048), public :: temperature_x = '1.0'
        !> \#fast_load: upic-es particle load where each rank draws only its own
        !> random numbers, seeded by row (the load does not depend on the number
        !> of ranks, but differs from the default load).
        logical, public          :: fast_load = .false.
        !> \#Delta_t_mom: interval of the velocity moments along x (GPU codes),
        !> results/moments_x.bin (0 = off); \#mom_nx: number of bins in x.
        real, public             :: Delta_t_mom = 0.
        integer, public          :: mom_nx = 512
        !> \#field_dumps: write the HDF5 fields and the text Poynting vector (GPU codes).
        logical, public          :: field_dumps = .true.
        !> \#lineouts: upic-emma-gpu writes the y-averaged E and B at each output
        !> time to results/lineouts.bin.
        logical, public          :: lineouts = .false.
! test charge
        !> \#q_test, \#x1_test, \#x2_test: charge and position of a test charge (read but not used).
        real, public 			:: q_test,x1_test,x2_test
        !> \#p1_test, \#p2_test, \#p3_test: momentum of the test charge (read but not used).
        real, public			:: p1_test,p2_test,p3_test
        
        

	contains

	!> @brief Reads the file input_deck in the working directory and sets the module
	!> variables.
	!>
	!> @details Each line is read with get_str; lines that start with '\#keyword '
	!> where keyword is one of the names below assign the value that follows
	!> (converted with get_integer, get_real, get_logical, get_char or get_line).
	!> Unknown keywords are ignored.
	!>
	!> @note get_line copies the expression instead of reading it with a format:
	!> under -std=legacy a formatted read stopped at the first comma and truncated
	!> expressions such as if(...), min(...) or max(...).
	subroutine read_input_deck()
		implicit none
		Character(len=2048)       :: str
		Integer                   :: i, istr
! read the file 'init_parameters'
		open (unit=1, file='input_deck',&
			& position='rewind', access='sequential',&
			& form='formatted', action='read',status='old')
		read: do
		call get_str(str)
		if (str == 'end') exit read
		if (str(1:1) /= '#') cycle read
		istr = len(str)
		do i = 1, len(str)
			if (str(i:i) == ' ') then
			istr = i
			exit
			end if
		end do
		select case (str(1:istr))
! Simulation options :
			case ('#N_threads')
				N_threads = get_integer(str(istr+1:))
			case ('#FDTD')
				FDTD = get_integer(str(istr+1:))
			case ('#cfl')
				cfl = get_real(str(istr+1:))
			case ('#laserpulse')  
				laserpulse = get_logical(str(istr+1:))
			case ('#plasma')
				plasma = get_logical(str(istr+1:))
			case ('#relativistic')  
				relativistic = get_logical(str(istr+1:))
			case ('#moving_ions')
				moving_ions = get_logical(str(istr+1:))
			case ('#Delta_x')
				delta_x = get_real(str(istr+1:))
			case ('#Delta_y')
				delta_y = get_real(str(istr+1:))
			case ('#indx')
				indx = get_real(str(istr+1:))
			case ('#indy')
				indy = get_real(str(istr+1:))
			case ('#nx')
				nx_cells = get_integer(str(istr+1:))
			case ('#ny')
				ny_cells = get_integer(str(istr+1:))
			case ('#t_end')
				t_end = get_real(str(istr+1:))
			case ('#units')
				units = get_char(str(istr+1:))
! Plasma properties  :
			case ('#atomic_weight')
				Atomic_weight = get_real(str(istr+1:))
			case ('#atomic_number')
				Atomic_number = get_real(str(istr+1:))
			case ('#ionization_state')
				ionization_state = get_real(str(istr+1:))
			case ('#param')
				param = get_real(str(istr+1:))
			case ('#den_me')
				den_me = get_real(str(istr+1:))
			case ('#ax')
				ax = get_real(str(istr+1:))
			case ('#ay')
				ay = get_real(str(istr+1:))
			case ('#NpicX')
				NpicX = get_real(str(istr+1:))
			case ('#NpicY')
				NpicY = get_real(str(istr+1:))
			case ('#ptx')
				ptx = get_real(str(istr+1:))
			case ('#pty')
				pty = get_real(str(istr+1:))
			case ('#ptz')
				ptz = get_real(str(istr+1:))
			case ('#px0')
				px0 = get_real(str(istr+1:))
			case ('#py0')
				py0 = get_real(str(istr+1:))
			case ('#pz0')
				pz0 = get_real(str(istr+1:))
! Laser pulse properties  :
			case ('#propdir')
				propdir = get_integer(str(istr+1:))
			case ('#theta')
				theta = get_real(str(istr+1:))
        	case ('#polardir') 
        		polardir = get_real(str(istr+1:))
			case ('#shape') 
				shape = get_integer(str(istr+1:))
			case ('#tlaunch')
				tlaunch = get_real(str(istr+1:))
			case ('#FWHMt') 
				FWHMt = get_real(str(istr+1:))
			case ('#FWHMs') 
				FWHMs = get_real(str(istr+1:))
			case ('#xfocal')
				xfocal = get_real(str(istr+1:))
		 	case ('#yfocal')
				yfocal = get_real(str(istr+1:))
			case ('#omega0')
				omega0 = get_real(str(istr+1:)) 
			case ('#a0')
				a0 = get_real(str(istr+1:))
! Boundary conditions
			case ('#BCx')
				BCx = get_integer(str(istr+1:))
			case ('#BCy')
				BCy = get_integer(str(istr+1:))
			case ('#PML_scheme')
				PML_scheme = get_integer(str(istr+1:))
			case ('#L_PML')
				L_PML = get_real(str(istr+1:))
			case ('#n_cond_PML')
				n_cond_PML = get_real(str(istr+1:))
! Diagnostics :
			case ('#Delta_t_diag')
				Delta_t_diag = get_real(str(istr+1:))
! Density :
			case ('#density_x')
				density_x = get_line(str(istr+1:))
			case ('#density_y')
				density_y = get_line(str(istr+1:))
! Maxwell solver, current filter, counterstreaming load (Dec. 2026):
			case ('#psatd')
				psatd = get_logical(str(istr+1:))
			case ('#filter_k')
				filter_k = get_real(str(istr+1:))
			case ('#x_collide')
				x_collide = get_real(str(istr+1:))
			case ('#tile_density')
				tile_density = get_real(str(istr+1:))
			case ('#phase_space')
				phase_space = get_logical(str(istr+1:))
			case ('#phase_pmax')
				phase_pmax = get_real(str(istr+1:))
			case ('#phase_np')
				phase_np = get_integer(str(istr+1:))
			case ('#Ndiag')
				Ndiag_in = get_integer(str(istr+1:))
			case ('#dt')
				dt_in = get_real(str(istr+1:))
			case ('#e0')
				e0 = get_real(str(istr+1:))
			case ('#modes')
				modes = get_integer(str(istr+1:))
			case ('#w0')
				w0 = get_real(str(istr+1:))
			case ('#t_drive')
				t_drive = get_real(str(istr+1:))
			case ('#Ti_Te')
				Ti_Te = get_real(str(istr+1:))
			case ('#counter_stream')
				counter_stream = get_logical(str(istr+1:))
			case ('#adiabatic_electrons')
				adiabatic_electrons = get_logical(str(istr+1:))
			case ('#Te')
				Te_ae = get_real(str(istr+1:))
			case ('#Te_keV')
				Te_ae = get_real(str(istr+1:))/510.99895
			case ('#quasineutral')
				quasineutral = get_logical(str(istr+1:))
			case ('#Up_tau')
				Up_tau = get_real(str(istr+1:))
			case ('#ae_tol')
				ae_tol = get_real(str(istr+1:))
			case ('#t_rise')
				t_rise = get_real(str(istr+1:))
			case ('#collisions')
				collisions = get_logical(str(istr+1:))
			case ('#omega_pe_MKS')
				omega_pe_MKS = get_real(str(istr+1:))
			case ('#coulomb_log')
				coulomb_log = get_real(str(istr+1:))
			case ('#coll_avg_current')
				coll_avg_current = get_logical(str(istr+1:))
			case ('#ncoll')
				ncoll = get_integer(str(istr+1:))
			case ('#temperature_x')
				temperature_x = get_line(str(istr+1:))
			case ('#fast_load')
				fast_load = get_logical(str(istr+1:))
			case ('#heat_flux')
				heat_flux = get_logical(str(istr+1:))
			case ('#nmom')
				nmom = get_integer(str(istr+1:))
			case ('#Delta_t_mom')
				Delta_t_mom = get_real(str(istr+1:))
			case ('#mom_nx')
				mom_nx = get_integer(str(istr+1:))
			case ('#field_dumps')
				field_dumps = get_logical(str(istr+1:))
			case ('#lineouts')
				lineouts = get_logical(str(istr+1:))
			case ('#Delta_t_fv')
				Delta_t_fv = get_real(str(istr+1:))

! Test charge (Jan. 2019):
			case ('#q_test')
			     q_test = get_real(str(istr+1:))
		    case ('#x1_test')
			     x1_test = get_real(str(istr+1:))
			case ('#x2_test')
			     x2_test = get_real(str(istr+1:))
			case ('#p1_test')
			     p1_test = get_real(str(istr+1:))
			case ('#p2_test')
			     p2_test = get_real(str(istr+1:))
		    case ('#p3_test')
			     p3_test = get_real(str(istr+1:))          
		end select
		end do read
		close(1)
	end subroutine read_input_deck

	!> @brief Grid size from the deck: \#nx and \#ny, or 2**indx and
	!> 2**indy when they are not given.
	!> @param[out] nx number of cells in x
	!> @param[out] ny number of cells in y
	!> @param[out] ierr 0, or 1 if nx or ny is not an even number of at
	!>        least 2 (the code's Fourier-space layout needs even sizes)
	subroutine grid_cells(nx,ny,ierr)
		implicit none
		integer, intent(out) :: nx, ny, ierr
		if (nx_cells > 0) then
			nx = nx_cells
		else
			nx = 2**indx
		end if
		if (ny_cells > 0) then
			ny = ny_cells
		else
			ny = 2**indy
		end if
		ierr = 0
		if ((nx < 2) .or. (ny < 2) .or. (mod(nx,2) /= 0) .or. (mod(ny,2) /= 0)) ierr = 1
	end subroutine grid_cells

	!> @brief Reads the next line of unit 1 (left-adjusted); returns 'end' at end of
	!> file.
	!>
	!> @param[in,out] str the line that was read, or 'end'
	subroutine get_str(str)
		character(len=*), intent(inout) :: str
		read (1,'(A)',end=10) str
		str = adjustl(str)
		return
		continue ; 10 str = 'end'
	end subroutine get_str

	!> @brief Converts a string to a logical (list-directed read).
	!>
	!> @param[in] str string holding .true. or .false.
	!>
	!> @return the logical value
	elemental function get_logical(str)
		character(len=*), intent(in) :: str
		logical :: get_logical
		read (str, *) get_logical
		return
	end function get_logical

	!> @brief Converts a string to an integer (list-directed read).
	!>
	!> @param[in] str string holding an integer
	!>
	!> @return the integer value
	elemental function get_integer(str)
		character(len=*), intent(in) :: str
		integer :: get_integer
		read (str, *) get_integer
		return
	end function get_integer

	!> @brief Converts a string to a real (list-directed read).
	!>
	!> @param[in] str string holding a real number
	!>
	!> @return the real value
	elemental function get_real(str)
		character(len=*), intent(in) :: str
		real :: get_real
		read (str, *) get_real
		return
	end function get_real

	!> @brief Returns the first word of a string, as two characters (used for units).
	!>
	!> @param[in] str string holding the value
	!>
	!> @return two-character string, e.g. 'EM'
	elemental function get_char(str)
		character(len=*), intent(in) :: str
		Character(len=2) :: get_char
		read (str, *) get_char
		return
		end function get_char

        !> @brief Returns the rest of the line, used for the density expressions.
        !>
        !> @param[in] str string holding the expression
        !>
        !> @return the expression (up to 2048 characters)
        function get_line(str)
                character(len=*), intent(in) :: str
                Character(len=2048) :: get_line
                get_line = str
                return
                end function get_line
end module input
