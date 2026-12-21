# Example: a focused laser on an overdense plasma slab {#example_overdense}

This example focuses a Gaussian laser beam onto the front surface of a slab of cold,
overdense hydrogen plasma in the middle of the box.  The beam cannot propagate in the
slab: it is reflected, and its field decays into the plasma over a skin depth.  The plot
script checks the focusing of the beam, the skin depth and the reflectivity.

```
x = 0 ... 5 ......................... 46.2 ...... 56.2 ......... 102.4
    | PML | antenna     vacuum         | overdense |   vacuum    | PML |
           (x = 5.4)          focus -->|   slab    |
y = 0 .. 51.2, periodic; beam axis y = 25.6
```

| Quantity | Value |
|---|---|
| Units | `EM`: length c/ω<sub>p</sub>, time 1/ω<sub>p</sub> (ω<sub>p</sub> of the box-averaged density) |
| Box | 1024 × 256 cells, Δx = 0.1, Δy = 0.2 (102.4 × 51.2) |
| Field boundaries | PML in x (`BCx 0`, `L_PML 5`), periodic in y |
| Plasma | hydrogen, mobile ions, cold, slab 46.2 ≤ x ≤ 56.2, density n = 10.24 = 2.56 n<sub>c</sub> |
| Laser | Gaussian beam (`shape 1`), ω<sub>0</sub> = 2, a<sub>0</sub> = 0.1, E along z, sin² envelope of total length 30 |
| Focus | at the slab surface (`xfocal 46.2`, `yfocal 25.6`), intensity FWHM 6 (`FWHMs 6`) |
| Expected | waist w<sub>0</sub> = 5.1, Rayleigh length z<sub>R</sub> = 26; skin depth 1/√(n − ω<sub>0</sub>²) = 0.40 (0.38 with the code's particle smoothing); reflectivity ≈ 1 |

The slab density comes from the code's normalization: `density_x` only sets the shape of
the profile, and the density is normalized to 1 on average over the box.  The slab fills
10/102.4 of the box, so its density is 10.24.

## Files

| File | Purpose |
|---|---|
| `input_deck_overdense_slab` | commented input deck (copied to `input_deck` by `run.sh`) |
| `run.sh` | creates a run folder with a deck and the output folders, then runs `mpirun` (`--gpu`: on GPUs, `--kokkos`: on GPUs with the Kokkos build) |
| `plot_overdense.py` | plots the field and checks focusing, skin depth and reflectivity |

## The Gaussian beam (`shape 1`)

`shape 1` makes the antenna launch a two-dimensional Gaussian beam propagating along x
(`propdir 1`).  The antenna is the same one-cell current sheet as for a plane wave
(`shape 0`), with each row y given the amplitude and phase of a paraxial Gaussian beam at
the antenna's distance z = x<sub>antenna</sub> − `xfocal` from the focus:

- field 1/e half width at focus w<sub>0</sub> = `FWHMs`/√(2 ln 2) (`FWHMs` is the intensity FWHM),
  Rayleigh length z<sub>R</sub> = ω<sub>0</sub>w<sub>0</sub>²/2;
- at the antenna: amplitude √(w<sub>0</sub>/w) exp(−(y − `yfocal`)²/w²), with
  w = w<sub>0</sub>√(1 + (z/z<sub>R</sub>)²), and phase ω<sub>0</sub>t − k<sub>0</sub>(y − `yfocal`)²/(2R) + ½ atan(z/z<sub>R</sub>),
  with R = z(1 + (z<sub>R</sub>/z)²).

`a0` is then the normalized vector potential at focus.  A test in vacuum (focus at
x = 30, `FWHMs 6`, ω<sub>0</sub> = 2) gave a width at focus of 5.08 against 5.10, widths along the
path within 2% of w(x), and a peak field of 0.193 against a<sub>0</sub>ω<sub>0</sub> = 0.2 times the
smoothing factor exp(−(k<sub>0</sub>a<sub>x</sub>)²) = 0.96, i.e. 0.192.

## Step 1: build

From the top of the repository, as for the other examples:

```sh
make -f makefile-tp12 -j8      # CPU (see examples/laser-uniform-plasma/README.md)
make -f makefile-tp12-gpu      # GPU, if wanted (README-GPU.md)
```

## Step 2: run

```sh
cd examples/laser-overdense-slab
./run.sh 4            # 4 MPI ranks (must divide 256); output in ./run
./run.sh --gpu        # or: on one GPU
./run.sh --kokkos     # or: on one GPU, Kokkos build (makefile-kokkos)
```

All 1M macro electrons and 1M ions are in the slab (41 per cell there).  Fields are
written every 5 time units to `run/EMF/`, densities to `run/e-CURRENT/` and
`run/i-CURRENT/` (openPMD HDF5), energies every step to `run/results/`.

The run takes about 35 minutes with 2 MPI ranks of one core each (7700 steps,
dt = 0.0142); more ranks or a GPU cut this down.

## Step 3: check

```sh
python3 plot_overdense.py run
```

It writes `run/overdense_Ez.png` (the field at four times) and `run/overdense_check.png`,
and prints the measured values next to the theory:

```
slab: 46.2 < x < 56.2, density n = 10.14 = 2.53 n_c
theory: w0 = 5.10, zR = 26.0, skin depth = 0.382 (no smoothing: 0.404)
beam width: 26 samples between x = 13 and 38, rms deviation from w(x) 1.9%; near focus (x > 33): 5.52 (theory 5.45)
measured skin depth (fit over 1.15 from the surface): 0.385
field energy: 277.4 at t = 39 (incident), 277.3 at t = 74 (reflected): reflectivity 1.000
plasma kinetic energy at t = 110: 0.03344 (0.01% of the incident energy)
```

- **Focusing (a).**  The width of the incident beam follows the Gaussian-beam w(x) to
  2% (rms), down from 8.4 at x = 13 to 5.5 near the focus.  Close to the slab the beam
  overlaps its own reflection and is not measured.
- **Skin depth (b).**  In front of the slab the incident and reflected waves form a
  standing wave (nodes half a wavelength apart); inside, the field decays as
  exp(−x/0.385), against 0.382 from cold-plasma theory with the code's particle
  smoothing (0.404 without).
- **Reflectivity (c).**  The field energy in the box after the reflection equals that
  before it: a cold overdense plasma at a<sub>0</sub> = 0.1 reflects all of the light.  The
  plasma kinetic energy rises while the light is at the surface (the electrons quiver in
  the evanescent field) and falls back to 0.01% of the laser energy afterwards.  The
  slab density, measured from the particles, is 10.14 instead of 10.24 because the edge
  cells are only partly filled.

## Adapting the example

- **Density.**  The slab density is set by its width through the normalization: a slab
  of width L in a box of length L<sub>x</sub> has n = L<sub>x</sub>/L.  It is overdense for
  n > ω<sub>0</sub>².  Keep the skin depth 1/√(n − ω<sub>0</sub>²) at 3 cells or more.
- **Focus and spot.**  `xfocal`, `yfocal` and `FWHMs` place and size the focus.  Keep the
  box at least 4 beam widths w across in y (the beam is widest at the antenna), or use
  PML in y as well (`BCy 0`).
- **Intensity.**  At a<sub>0</sub> ≳ 1 the light pressure pushes the surface (hole boring) and
  electrons are heated; raise `t_end` and look at `run/e-CURRENT/` for the density.
- **Grid.**  With the FFTW build (branch `fftw`), `#nx` and `#ny` take any even numbers.
  Keep `L_PML` a whole number of cells.
