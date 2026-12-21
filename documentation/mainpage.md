# UPIC-EMMA 2.0 {#mainpage}

UPIC-EMMA is a 2-1/2D (two spatial dimensions, three velocity and field components) fully
electromagnetic, relativistic particle-in-cell code parallelized with MPI and OpenMP.  It
is built on the UPIC 2.0 framework of Viktor K. Decyk (UCLA).  Michael J. Touati added
non-square cells, finite-difference field operators, PML absorbing boundaries, mobile ions,
the laser antenna, the input deck and the text diagnostics.  Frank S. Tsung added the PSATD
solver, openPMD/HDF5 output and density profiles, and Han Wen wrote the expression parser.

- @ref input_deck : every input keyword and its meaning
- @ref example_laser : a laser launched into a uniform plasma, with the fixes it needs
- @ref example_shock : a relativistic pair shock from colliding γ = 20 flows (psatd + current filter)
- @ref example_overdense : a focused Gaussian laser beam reflected by an overdense plasma slab
- @ref example_gradient : a weak laser propagating up a density gradient in an underdense plasma
- program upic_emma : the structure of a time step

## Building

```sh
make -f makefile-tp12 -j8     # Ubuntu with libopenmpi-dev and libhdf5-openmpi-dev
make -f makefile-gnu          # or makefile-hoffman2, makefile-wsl
```

`makefile-tp12` builds in build/, fetches and compiles the openPMD writer if it is missing,
and has `check`, `doc`, `extract` and `clean` targets.

The makefile needs an MPI Fortran compiler with OpenMP, parallel HDF5, and the openPMD
writer [Fortran-OpenPMD-File-Writers](https://github.com/UCLA-Plasma-Simulation-Group/Fortran-OpenPMD-File-Writers)
compiled in `OPENPMD_PATH` (default `../../Fortran-OpenPMD-File-Writers`).  Reals are
compiled as double precision (`-fdefault-real-8`).  @ref example_laser shows how to set
the paths on the command line.

## Running

```sh
mkdir -p results EMF e-CURRENT i-CURRENT   # the code does not create these
mpirun -np 4 ./upic-emma                    # reads ./input_deck
```

The number of MPI processes must not exceed (and should divide) ny = 2<sup>indy</sup>,
because the domain is decomposed along y.

## Units and normalization

With `units EM`, lengths are in c/ω<sub>p</sub>, times in 1/ω<sub>p</sub>, momenta in m<sub>e</sub>c and fields
in m<sub>e</sub>cω<sub>p</sub>/e.  ω<sub>p</sub> is the plasma frequency of the *box-averaged* electron density:
the loader places `NpicX*NpicY` macro electrons per cell on average, and `density_x`,
`density_y` only set the shape of the profile.  With `units ES`, lengths are in Debye
lengths and c = 1/`param`.

## Output

| Folder | Content | Written by |
|---|---|---|
| `EMF/` | E1, E2, E3, B1, B2, B3 (openPMD HDF5) every `Delta_t_diag` | upic_emma |
| `e-CURRENT/`, `i-CURRENT/` | electron and ion rho, jx, jy, jz (openPMD HDF5) | upic_emma |
| `results/` | energies every step, Poynting vector, phase spaces, histograms (text) | module diag |

## Code layout

| Layer | Files |
|---|---|
| Main program | upic-emma.f90 |
| Input and set-up | input.f90, upic-params.f90, modprofile2.f90, parser.f90 |
| UPIC-EMMA physics | antenna.f90, modmpfieldpml2.f90 (PML), diag.f90 |
| Fortran 90 wrappers | modmpinit2.f90, modmpbpush2.f90, modmpcurd2.f90, modmpfield2.f90, modmpfft2.f90, modmpgard2.f90, modmpsort2.f90 |
| Parallel layer | mpplib2.f90, mppmod2.f90, omplib.f90, ompplib2.f90 |
| Fortran 77 kernels | libmpinit2.f, libmpbpush2.f, libmpcurd2.f, libmpfield2.f, libmpfieldpml2.f, libmpfft2.f, libmpgard2.f, libmpsort2.f, with interfaces in the matching *_h.f90 files |
| Utilities | dtimer.c (timer), extract.py and read_and_plot.py (plots of results/) |

The Fortran 77 kernels keep their original comment block (algorithm, equations and the
definition of every argument) at the start of each routine; with `SOURCE_BROWSER` these
are shown on the source pages linked from each routine.

## Known limitations of the current master branch

- The non-relativistic loader crashes: use `relativistic .true.`.
- `units LPI` is not implemented in the driver.
- The Gaussian laser antenna (`shape 1`) is implemented for propagation along x (`propdir 1`) only.
- diag_hdf5.f90 is an unused copy of diag.f90 and is excluded from this documentation.

## Generating this documentation

```sh
doxygen Doxyfile      # HTML in html/index.html
```
