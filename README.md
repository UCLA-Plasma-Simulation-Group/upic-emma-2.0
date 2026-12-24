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
* heat flux and temperature on the grid (`#heat_flux`, CPU codes), see `documentation/input_deck.md`
* binary Coulomb collisions (CPU codes), see `examples/collisions/README.md`

Upcoming features include:

* Galilean transformation
* OpenACC/OpenMP with offloading support



It also supports Doxygen documentation, to use it, type:

doxygen Doxyfile


## Electrostatic code (upic-es)

`upic-es` (CPU), `upic-es-gpu` (CUDA) and `upic-es-kokkos` (Kokkos) are 2D electrostatic versions of the
code. They have no Maxwell solver or magnetic field, use periodic boundaries,
and take the time step `#dt` from the deck. Lengths are in cells along x
(dx = 1, and dy may differ), and time is in 1/ω_pe. An external field
E_x = e0 exp(−((y − Ly/2)/w0)²) sin(kx − ω0 t) can drive plasma waves.

See `examples/es-plasma-wave/README.md` for the units, the keywords and the
tests. The examples are `examples/es-plasma-wave` (driven plasma waves),
`examples/es-two-stream` (two-stream instability) and
`examples/es-landau-damping` (linear Landau damping) and
`examples/es-ion-acoustic` (kinetic ions with adiabatic electrons).

### Compiling the electrostatic code

Run these from the top of the repository. Each command builds one program:

| Version | Command | Program | Precision |
|---|---|---|---|
| CPU | `make -f makefile-tp12 upic-es` | `upic-es` | double |
| CUDA | `make -f makefile-tp12-gpu upic-es-gpu` | `upic-es-gpu` | single |
| Kokkos | `make -f makefile-kokkos upic-es-kokkos` | `upic-es-kokkos` | single |

The CUDA line is for tp12 (GeForce RTX 2060); for another GPU use
`makefile-gpu`, below.

**Needed for all versions** (Ubuntu packages):

    sudo apt install gfortran g++ make openmpi-bin libopenmpi-dev libfftw3-dev libhdf5-openmpi-dev

The GPU versions also need the CUDA toolkit, with a g++ that it accepts
(see `README-GPU.md`).

**Kokkos** also needs:

* a Kokkos install with the CUDA backend. The default place is
  `~/software/kokkos-install`; give another one with
  `KOKKOS_HOME=/path/to/kokkos-install`. `README-GPU.md` shows how to build
  Kokkos. With an OpenMP-only install the program runs on the CPU, for
  testing, and needs `OMP_NUM_THREADS=8` or more.
* the openPMD writer, compiled once next to this repository:

      cd ..
      git clone https://github.com/UCLA-Plasma-Simulation-Group/Fortran-OpenPMD-File-Writers.git
      cd Fortran-OpenPMD-File-Writers
      H=/usr/lib/x86_64-linux-gnu/hdf5/openmpi
      mpif90 -O2 -fopenmp -ffree-form -I$H/include -c parallel_class.f
      mpif90 -O2 -fopenmp -ffree-form -I$H/include -c hdf5io_class.f

  `makefile-gpu` needs it too; `makefile-tp12` and `makefile-tp12-gpu`
  compile it themselves.

**Double precision, or another GPU.** Set `GPUARCH` to the compute capability
of the GPU (`sm_75` RTX 20xx, `sm_80` A100, `sm_90` H100):

    H=/usr/lib/x86_64-linux-gnu/hdf5/openmpi
    make -f makefile-gpu upic-es-gpu GPUARCH=sm_75 FINC=-I$H/include \
         HDF_LIBPATH="-L$H/lib -Wl,-rpath,$H/lib -lhdf5_fortran -lhdf5_hl -lhdf5"
    make -f makefile-kokkos upic-es-kokkos PRECISION=double

`cannot find -lhdf5_fortran` means that `HDF_LIBPATH` points to the wrong
folder. The programs have the same name in single and double precision: delete
the old one (`rm -f upic-es-gpu upic-es-kokkos`) before you change `PRECISION`,
`GPUARCH` or `KOKKOS_HOME`, or make may keep it. When you change `GPUARCH`,
also delete the object folder (`build-gpu` or `build-gpu-single`).

**Test and run:**

    make -f makefile-tp12-gpu test-cuda       # CUDA kernels against the CPU routines
    make -f makefile-kokkos test              # the same for Kokkos
    cd examples/es-plasma-wave
    ./run.sh 4 run_cpu                        # CPU, 4 MPI ranks
    ./run.sh --gpu 1 run_cuda                 # CUDA, 1 GPU
    ./run.sh --kokkos 1 run_kokkos            # Kokkos, 1 GPU

## Adiabatic electrons (SBS, filamentation)

With `#adiabatic_electrons .true.` and `#Te_keV` the EM code runs kinetic
ions with Boltzmann electrons: a nonlinear Poisson solve with the
ponderomotive potential, and the electron current from canonical momentum
(any laser polarization). `#BCx 2` gives one-way absorbing layers in x. Both
work on the CPU, with CUDA and with Kokkos:

    make -f makefile-tp12 upic-emma             # CPU
    make -f makefile-tp12-gpu upic-emma-gpu     # CUDA, tp12 (single precision)
    make -f makefile-kokkos upic-emma-kokkos    # Kokkos (single precision)
    cd examples/adiabatic-electrons
    ./run.sh --gpu 1 run_iaw input_deck_ion_acoustic     # or --kokkos, or neither
    python3 check_ae.py run_iaw                          # against kinetic theory

The packages, the Kokkos install, double precision and other GPUs are as for
the electrostatic code above. See `examples/adiabatic-electrons/README.md` for
the model and `examples/filamentation/README.md` for laser-plasma decks;
SBS needs the full Poisson solve (`make_deck.py --poisson`).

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
 * BCx = 2 (with BCy = 1): one-way absorbing layers of width L_PML     #
       at the x walls, on a periodic field solve (the                #
       layers must be in vacuum). See examples/filamentation.        #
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

