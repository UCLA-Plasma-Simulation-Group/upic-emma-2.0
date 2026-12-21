# upic-emma-2.0

## PSTAD Branch

(December 13, 2018 -- make a version for PSTAD solver.)

##


This is the repo for UPIC-EMMA 2.0, a UPIC-EMMA based on UPIC 2.0 by Viktor Decyk (which includes MPI/OpenMP parallelization). 

New features include:

* non-square cells
* FDTD operators for benchmarking
* PSATD operator for boosted-frame simulation
* additional boundary conditions for fields and particles to allow the study of laser plasma interactions at different intensities.
* OpenPMD support

Upcoming features include:

* binary collision
* Galilean transformation
* OpenACC/OpenMP with offloading support



It also supports Doxygen documentation, to use it, type:

doxygen Doxyfile


## Electrostatic code (upic-es)

`upic-es` (CPU), `upic-es-gpu` (CUDA) and `upic-es-kokkos` (Kokkos) are 2D electrostatic versions of the
code. They have no Maxwell solver or magnetic field, use periodic boundaries,
and take the time step `#dt` from the deck. Lengths are in cells along x
(dx = 1, and dy may differ), and time is in 1/ω_pe. An external field
E_x = e0 exp(−((y − Ly/2)/w0)²) sin(kx − ω0 t) can drive plasma waves:

    make -f makefile-tp12 upic-es             # CPU
    make -f makefile-tp12-gpu upic-es-gpu     # tp12 GPU (single precision)
    make -f makefile-gpu upic-es-gpu          # GPU (double precision)
    make -f makefile-kokkos upic-es-kokkos    # Kokkos (single precision; PRECISION=double)

See `examples/es-plasma-wave/README.md` for the units, the keywords and the
tests. The examples are `examples/es-plasma-wave` (driven plasma waves),
`examples/es-two-stream` (two-stream instability) and
`examples/es-landau-damping` (linear Landau damping).

## FFT

The CPU code does the 1D stages of its parallel 2D FFT with FFTW 3
(`source/c/fftw2.c`); the MPI transposes, the data layout and the
normalization are those of the original code, so the field solvers are
unchanged.  The CPU makefiles (`makefile-tp12`, `makefile-gnu`,
`makefile-wsl`, `makefile-hoffman2`) take two options:

    make -f makefile-tp12                     # FFTW (needs libfftw3-dev)
    make -f makefile-tp12 FFT=builtin         # original radix-2 FFT, no FFTW
    make -f makefile-tp12 FFTW_DIR=/path      # FFTW installed in /path/include, /path/lib
    make -f makefile-tp12 test-fft            # FFTW against the built-in FFT

### Grid size

With FFTW the grid can be any even size, set in the input deck with

    #nx 1536
    #ny 192

`#indx`/`#indy` (nx = 2**indx, ny = 2**indy) still work and are used
when `#nx`/`#ny` are not given.  nx and ny must be even (the Fourier-space
layout keeps the kx = nx/2 mode in the kx = 0 column), and FFTW is
fastest when they have only small prime factors (2, 3, 5, 7).  The
built-in FFT (`FFT=builtin`) needs powers of two and stops otherwise.
`make -f makefile-tp12 test-fft` also checks FFTW against numpy on grids
that are not powers of two.  The PML absorbs properly only when its
thickness `#L_PML` is a whole number of cells (`#L_PML`/`#Delta_x`); keep
it so when choosing `#Delta_x`.

The plans use `FFTW_ESTIMATE`, so repeated runs give identical results;
`export UPIC_FFTW_MEASURE=1` lets FFTW time its algorithms instead
(slightly faster, but the last bits can then change from run to run).
The GPU build (`README-GPU.md`) does its transforms with cuFFT, which
also takes any even nx and ny; its host-side code (setup, and the CPU
reference in its tests) uses FFTW too, or the built-in FFT with
`make -f makefile-gpu FFT=builtin` (powers of two only).



## Input parameters:

* N_threads (integer): number of OpenMP threads
* FDTD (integer): FDTD=1 -> finite difference operator of N-th order (N is even), or 0 -> use traditional difference opreator ( i k )
* cfl (real): timestep in terms of the CFL condition, if cfl=0.95 then dt is 0.95 * CFL limit
* laserpulse (logical): if laserpulse = .TRUE. then a laser is initialized
* relativistic (logical): if relativistic = .TRUE., then relativity is turned on for orbit integration
* moving_ions (logical): if moving_ions = .TRUE., then ions are mobile and have mass, if .FALSE., then ions are treated as immobile fluid
* Delta_x, Delta_y   = spatial cells dimension in units of (Delta)
* nx, ny = number of cells along x and y: any even numbers with the
                      FFTW build (the default), powers of 2 with
                      FFT=builtin.  The box is Lx = nx*Delta_x,
                      Ly = ny*Delta_y.  See "Grid size" above.
* indx, indy = the older way to give the grid: nx = 2^indx, ny = 2^indy,
                      used when nx/ny are not given.  For example,
                      with Delta = 1., indx = 10 gives Lx = 1024.

* t_end = time at end of simulation, in units of              
                      (/ omega_p) or (/ omega_0) depending on units



###             Plasma properties (useful only if plasma = 1) :         #
* atomic_weight      = plasma atomic weight A (g/mol)                 #
* atomic_number      = plasma atomic number Z ()                      #
* ionization_state   = plasma ionization state Z* ()                  #
* ax/ay          = smoothed particle size in x/y direction            #
* den_me         = Number of electrons per macro electron             #
* Npic           = Number of macro electrons per spatial cell         #
* param          = vTe / c with c the velocity of light in vacuum     #
* ptx, pty, ptz  = root mean square electron momentum (relativistic=1)
                  or velocity (relativistic = 0) components in the x,
                  components in the x, y and z directions resp.     
                  in units of ( me ) Delta omega_p                 
                  Be careful, since Te = (Te,x + Te,y + Te,z) / 3, 
                  vTe = sqrt( (vtx^2 + vty^2 + vtz^2) / 3 )        
                  must be respected                                 

* px0, py0, pz0  = mean plasma momentum (relativistic=1) or velocity  
                  (relativistic = 0) components in the x, y and z    
                  directions resp.                                   
                                                                     


###         Laser pulse properties (useful only if laser = 1) :         #
* propdir  = 1 (x) or 2 (y) = main propagation direction              #
            (MPI parallelization is done along the y-direction)      #
                                                                     #
* polardir = polarisation parameter such that -1. <= polardir < 1. :  #
          _ polardir =     0.  corresponds to a linear polarization  #
                                           along : _ z (propdir = 1) #
                                                   _ x (propdir = 2) #
          _ polardir =   - 1.  correspond to a linear polarization   #
                                          along : _ y (propdir = 1)  #
                                                  _ z (propdir = 2)  #
          _ polardir = +/- 0.5 correspond to a circular polarization #
          _ polardir =    else correspond to elliptic polarizations  #
                       polardir > 0 -> clockwise                     #
                       polardir < 0 -> counterclockwise              #
                       
* shape    = 1 (Gaussian wave shape) or 0 (Plane wave)                #
* theta    = angle of incidence relative to the 'propdir'-axis        #
            assuming that shape = 1 (for a plane wave, rotate the    #
            plasma!!!)                                               #
            Be careful : theta must be between -45. and 45. so       #
                                                                     #
* tlaunch  = time at which the laser pulse starts to be launched      #
            in units of omega^-1                                     #
 * FWHMt    = time duration Full Width at Half Maximum of the laser    #
            pulse envelop in units of omega^-1                       #
                                                                     #
 * xfocal/yfocal = focal point coordinates along x and y in units of   #
                 (Delta) for Gaussian waves                          #
 * FWHMs    = laser pulse spot size Full Width at Half Maximum at the  #
            focal point in units of (Delta) for Gaussian waves       #
            (the laser pulse waist at focal point :                  #
                           W0 = FWHMx / sqrt(4ln2) )                 #
                                                                     #
* omega0   = Laser pulse angular frequency in units of (omega)        #
            -> omega0 = 1. is imposed if units = LPI                 #
                                                                     #
* a0       = Maximum amplitude of the laser pulse potential vector    #
            in units of (me Delta omega / e)                         #
            -> E0 = omega0 * a0 is the maximum amplitude of the      #
                    laser pulse electric/magnetic field              #
                                                                     #

###                       Boundary conditions                           #
                                                                    
 * BCx = 1 (periodic) or 0 (absorbing)                                 #
       condition along the x-axis for both particles and fields      #
                                                                     #
 * BCy = 1 (periodic) or 0 (absorbing)                                 #
       condition along the y-axis for both particles and fields      #
                                                                     #
 * For absorbing cond., the Perfectly Matched Layer (PML) technique    #
                      is used for the E-M fields (Berenger, 1996) :  #
                      _ PML_scheme = 0 : Yee scheme                  #
                        PML_scheme = 1 : Implicit scheme             #
                      _ L_PML is the PML layer thickness in units    #
                        of Delta                                     #
                      _ n_cond_PML is the integer n such that the PML#
                        electrical and magnetic conductivity read :  #
                        sigma(x) = sigma_m * (|x-x_I|/L_PML)^n       #
                        where x_I is the position of the interface   #
                        between the PML and the effective sim. box.  #
                        3 < n_cond_PML < 4 is optimal                #
                                                                     #

###                            Diagnostics :                            #
* Delta_t_diag = results are saved in text files in results/          #
                every Delta_t_diag in unit of (omega_p or omega0)^-1 #

###                        density profile :                            #
* density_x/y, write down expressions for density along x/y           #
              directions. The names of coordinate of x is x1         #
              and y is x2. many math functions and branching         #
              function are supported.                                #
                                                                     #

Revision History:

* 1/8/2018:  Initial README (F. S. Tsung)
* 11/19/2020: Adding documentation for input deck

