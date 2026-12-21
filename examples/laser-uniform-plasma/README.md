# Example: launching a laser into a uniform plasma {#example_laser}

This example launches a plane-wave laser pulse from an antenna in vacuum into a slab of
uniform, cold hydrogen plasma and checks the result against the cold-plasma dispersion
relation.

```
x = 0 ..... 5 ......... 20 ........................ 71.2 ..... 102.4
    | PML | antenna  vac |      uniform plasma      |   vac  | PML |
            (x = 5.4)
```

| Quantity | Value |
|---|---|
| Units | `EM`: length c/ω<sub>p</sub>, time 1/ω<sub>p</sub> |
| Box | 1024 × 16 cells, Δx = Δy = 0.1 (102.4 × 1.6) |
| Field boundaries | PML in x (`BCx 0`, `L_PML 5`), periodic in y |
| Plasma | hydrogen, mobile ions, cold, slab 20 ≤ x ≤ 71.2, density n = 2 |
| Laser | ω<sub>0</sub> = 3, a<sub>0</sub> = 0.1, E along z, sin² envelope of total length 20 |
| Expected | k = √(ω<sub>0</sub>² − n) = 2.646 (2.672 with the code's particle smoothing), v<sub>g</sub> = 0.874 |

## Files

| File | Purpose |
|---|---|
| `input_deck_laser_uniform_plasma` | commented input deck (copied to `input_deck` by `run.sh`) |
| `input_deck_laser_wakefield` | variant with a short, strong pulse that drives a visible plasma wake |
| `upic-emma-plasma-fixes.patch` | the source fixes this example needs, already applied here; for older checkouts |
| `run.sh` | creates a run folder with a deck and the output folders, then runs `mpirun` (`--gpu`: on GPUs, `--kokkos`: on GPUs with the Kokkos build) |
| `plot_laser.py` | plots the laser and the wake at each dump and compares them with theory |

## Step 1: build

This example needs the fixes made to the source in December 2026, which are already
applied in this repository.  They are also kept as `upic-emma-plasma-fixes.patch`, to
apply to an older checkout (`git apply`; it does not apply twice).  Before them, the
`master` branch was set up for a single test charge (the plasma loader was commented
out, q/m was forced to 0 and the fields were zeroed before the push).  The patch
restores plasma loading and fixes four bugs:

1. **Driver** (`upic-emma.f90`): restores `mpdistr2h` for electrons and ions (only when
   `plasma` is `.true.`), the normalization `affp = nx*ny/np * Δx*Δy / den_me` and
   q/m = −1; stops zeroing the fields before the push; removes the test particle, the
   unused laser-field injection block and the per-step debug prints.
2. **Field gather** (`libmpbpush2.f`, four push routines): the interpolation weight of
   the upper grid point was not divided by the cell size.  With Δ = 0.1 the particles
   felt about 30% of the field (ω<sub>p</sub> measured as 0.55 instead of 1); with the fix,
   a Langmuir oscillation gives ω<sub>p</sub> = 0.994.
3. **Density profile** (`modprofile2.f90`): particle positions were returned in cell
   units; they are now multiplied by the cell size.
4. **Antenna** (`antenna.f90`): the envelope was undefined outside the launch window, and
   the current amplitude ignored the solver normalization `affp`.  The antenna current is
   now `2 a0 ω0 / (Δx affp)`, so `a0` is the normalized vector potential of the
   launched wave (E<sub>0</sub> = a<sub>0</sub>ω<sub>0</sub>, reduced by the particle smoothing factor
   exp(−(k<sub>0</sub>a<sub>x</sub>)²) ≈ 0.91 for `ax 0.1`).
5. **Input deck** (`input.f90`): `get_line` now copies the string instead of reading it.
   gfortran with `-std=legacy` stopped at the first comma, which truncated density
   expressions such as `if(x1>20, 1, 0)`.

From the top of the repository:

```sh
make -f makefile-tp12 -j8      # Ubuntu + OpenMPI + libhdf5-openmpi-dev; fetches the openPMD writer
```

`makefile-tp12` finds everything on a standard Ubuntu install (`make -f makefile-tp12 check`
lists what it found).  With the original makefiles instead:

```sh
make -f makefile-gnu
```

`makefile-gnu` expects the openPMD writer
([Fortran-OpenPMD-File-Writers](https://github.com/UCLA-Plasma-Simulation-Group/Fortran-OpenPMD-File-Writers))
in `../../Fortran-OpenPMD-File-Writers` and parallel HDF5 in `/usr/local/lib`.  Both can be
overridden on the command line, for example on Ubuntu with `libhdf5-openmpi-dev`:

```sh
H=/usr/lib/x86_64-linux-gnu/hdf5/openmpi
make -f makefile-gnu OPENPMD_PATH=/path/to/Fortran-OpenPMD-File-Writers \
     HDF_LIBPATH="-L$H/lib -lhdf5_fortran -lhdf5_hl -lhdf5" \
     OPTSF90="-O3 -fdefault-real-8 -fdefault-double-8 -std=legacy -I$H/include -I/path/to/Fortran-OpenPMD-File-Writers"
```

## Step 2: run

```sh
cd examples/laser-uniform-plasma
./run.sh 2            # 2 MPI ranks (must divide 16); output in ./run
```

The run takes about 2 minutes on 2 cores.  The time step is set by the PML
(dt = 0.0113), giving 6200 steps.  Fields are written every 10 time units to `run/EMF/`
and the densities to `run/e-CURRENT/` and `run/i-CURRENT/` (openPMD HDF5).  Energies are
written every step to `run/results/`.

### Running on a GPU

```sh
make -f makefile-tp12-gpu      # at the top of the repository (tp12: RTX 2060, single
                               # precision); or makefile-gpu (double precision)
cd examples/laser-uniform-plasma
./run.sh --gpu                 # one MPI rank on one GPU; output in ./run
./run.sh --gpu 1 wake input_deck_laser_wakefield
./run.sh --kokkos              # the same with upic-emma-kokkos (makefile-kokkos)
```

`--gpu` runs `upic-emma-gpu` (see `README-GPU.md` at the top of the repository), with one MPI
rank per GPU (default 1; the ranks must divide 16).  The decks, the output and the plots are
the same as for the CPU code, PML included.  `--kokkos` does the same with `upic-emma-kokkos`,
the Kokkos build of the GPU code (`makefile-kokkos`, see `README-GPU.md`).

## Step 3: check

```sh
python3 plot_laser.py run
```

Output of the reference run:

```
plasma slab: 20.0 < x < 71.2, density n = 1.996
theory in plasma : k = 2.672 (no smoothing: 2.646), v_group = 0.874
...
measured in plasma: k = 2.671, v_group = 0.873
```

`laser_Ez.png` shows the pulse at each dump.  It crosses the vacuum gap, enters the slab
with a ~6% reflection at the vacuum–plasma edge (expected (k<sub>0</sub> − k)/(k<sub>0</sub> + k) = 6%),
which is absorbed by the left PML, and propagates through the plasma at v<sub>g</sub> ≈ 0.87c.
In vacuum the measured wavenumber is k = 2.995 and the peak field 0.27 (0.3 × 0.91).

## The plasma wake

`plot_laser.py` also writes `wake.png` (the longitudinal field E<sub>x</sub> at every dump, over the
laser envelope) and `wake_zoom.png` (laser E<sub>z</sub>, wake E<sub>x</sub> and electron density
perturbation dn/n<sub>0</sub> around the pulse).  It measures the wake wavelength between the slab
edge and the tail of the pulse and compares it with 2π v<sub>g</sub>/ω<sub>pe</sub>.

The wake of the main deck is weak (E<sub>x</sub> ≈ 0.001): its pulse is 4.5 plasma wavelengths long
and a<sub>0</sub> = 0.1.  `input_deck_laser_wakefield` drives a resonant wake instead: ω<sub>0</sub> = 5,
a<sub>0</sub> = 0.5 and a sin² envelope of total length 6, about 0.4 plasma wavelength in intensity
FWHM, into a slab of density 1.255:

```sh
./run.sh 2 wake input_deck_laser_wakefield     # about 10 minutes on 2 cores
python3 plot_laser.py wake
```

Output of the reference run:

```
plasma slab: 12.0 < x < 114.0, density n = 1.254, omega_pe = 1.117
theory, wake  : wavelength = 5.470 (2 pi v_group / omega_pe)
measured, laser: ..., v_group = 0.971
measured, wake (t = 60): wavelength = 5.453, max |Ex| = 0.1020, max |dn/n0| = 0.1114
```

For this short, strong pulse the laser wavenumber printed per dump scatters (only a few
cycles, a<sub>0</sub> = 0.5), so judge the laser by its group velocity (0.971, theory 0.973).

The cell size of this deck is 0.0625, exact in binary, so that `L_PML 5` is exactly 80
cells.  The PML only switches on when a grid point falls exactly on its inner edge; with
Δx = 0.06 it never does, and the backward half of the antenna pulse wraps round the box.

## Adapting the example

- **Density**: `density_x` and `density_y` set only the *shape* of the profile.  The
  loader always places `NpicX*2^indx` particles per row, so the box-averaged density is
  the reference density (ω<sub>p</sub> = 1).  A slab filling a fraction f of the box has
  density 1/f; here f = 0.5, so n = 2.
- **Uniform plasma everywhere**: set `density_x 1.0` and `BCx 1`.  The antenna then sits
  at the second grid point and radiates in both directions through the periodic box.
  The ions can stay immobile (`moving_ions .false.`) since a uniform plasma is neutral
  with the uniform background.
- **A slab needs mobile ions**: with `moving_ions .false.` the neutralizing background is
  uniform over the whole box, so a slab of electrons alone is not neutral and the run
  blows up.
- **Expressions**: use `step(x1-a)*step(b-x1)` for a slab.  Avoid an expression that is
  exactly zero right after a decreasing edge (the loader can divide by zero); multiply by
  a step or add a tiny floor instead.
- **Resolution**: keep the plasma out of the PML (particles are periodic in x) and
  resolve the laser with ~20 cells per wavelength.
- **PML thickness**: make `L_PML` a whole number of cells that is exact in floating point
  (for example Δx = 0.1 or 0.0625 with `L_PML 5`); otherwise the PML never switches on.
- **Polarization**: `polardir 0` gives E along z.  Other values mix y and z in phase, so
  circular polarization is not available with this antenna.
- **Gaussian beams** (`shape 1`) are not implemented; nothing is launched.
