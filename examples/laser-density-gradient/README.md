# Example: a weak laser propagating up a density gradient {#example_gradient}

This example sends a low-intensity plane-wave laser pulse up a linear density ramp in an
underdense hydrogen plasma.  As the density rises the wave stretches (its wavenumber
falls), the pulse slows down and its field grows.  The plot script compares all three
with geometric optics (WKB) for a cold plasma.

```
x = 0 ... 5 ...... 20 ...................... 180 ..... 194.8 ... 204.8
    | PML | antenna |   linear density ramp   | plateau |  vac | PML |
           (x=5.4)  0 ---------------------> n_max
```

| Quantity | Value |
|---|---|
| Units | `EM`: length c/ω<sub>p</sub>, time 1/ω<sub>p</sub> (ω<sub>p</sub> of the box-averaged density) |
| Box | 2048 × 16 cells, Δx = Δy = 0.1 (204.8 × 1.6) |
| Field boundaries | PML in x (`BCx 0`, `L_PML 5`), periodic in y |
| Plasma | hydrogen, mobile ions, cold; density rising linearly from 0 at x = 20 to n<sub>max</sub> = 2.16 = 0.54 n<sub>c</sub> at x = 180, then flat to 194.8 |
| Laser | plane wave, ω<sub>0</sub> = 2, a<sub>0</sub> = 0.02 (a<sub>0</sub>² ≪ 1: linear), E along z, sin² envelope of total length 30 |
| Expected at the top of the ramp | k = √(ω<sub>0</sub>² − n) = 1.36 (vacuum: 2), v<sub>g</sub> = k/ω<sub>0</sub> = 0.68, field × (ω<sub>0</sub>/k)<sup>½</sup> = 1.21 |

The density comes from the code's normalization: `density_x` only sets the shape of the
profile, and the density is normalized to 1 on average over the box.  The profile
averages 0.463 over the box, so its top is n<sub>max</sub> = 2.16.  The ramp is 160 long,
51 vacuum wavelengths, so the wave follows it adiabatically (WKB).

## Files

| File | Purpose |
|---|---|
| `input_deck_density_gradient` | commented input deck (copied to `input_deck` by `run.sh`) |
| `run.sh` | creates a run folder with a deck and the output folders, then runs `mpirun` (`--gpu`: on GPUs, `--kokkos`: on GPUs with the Kokkos build) |
| `plot_gradient.py` | plots the pulse at a series of times and checks it against geometric optics |

## Step 1: build

From the top of the repository, as for the other examples:

```sh
make -f makefile-tp12 -j8      # CPU (see examples/laser-uniform-plasma/README.md)
make -f makefile-tp12-gpu      # GPU, if wanted (README-GPU.md)
```

## Step 2: run

```sh
cd examples/laser-density-gradient
./run.sh 4            # 4 MPI ranks (must divide 16); output in ./run
./run.sh --gpu        # or: on one GPU
./run.sh --kokkos     # or: on one GPU, Kokkos build (makefile-kokkos)
```

Fields are written every 10 time units to `run/EMF/`, densities to `run/e-CURRENT/` and
`run/i-CURRENT/` (openPMD HDF5), energies every step to `run/results/`.  The pulse centre
reaches the top of the ramp at t ≈ 221; the run stops at t = 230.

The run takes about 26 minutes with 2 MPI ranks of one core each (20400 steps,
dt = 0.0113); more ranks or a GPU cut this down.

## Step 3: check

```sh
python3 plot_gradient.py run
```

It writes `run/gradient_Ez.png` (the pulse every 20 time units, over the density) and
`run/gradient_check.png`:

- **(a)** the local wavenumber, from the spacing of the zero crossings of E<sub>z</sub>, against
  the cold-plasma dispersion ω<sub>0</sub>² = k² + n(x) exp(−(k a<sub>x</sub>)²), which includes the
  code's particle smoothing a<sub>x</sub>;
- **(b)** the position of the pulse (centroid of E<sub>z</sub>²) against time, and the trajectory
  dx/dt = v<sub>g</sub>(x) from geometric optics;
- **(c)** the peak field against position, against two predictions.  Geometric optics
  (WKB) gives E ∝ k<sup>−½</sup>: the energy flux, field energy × group velocity ∝ E² k,
  stays constant as the pulse slows and shortens.  The script also solves the same
  problem in 1D (Maxwell's equations with a cold electron fluid, the same antenna pulse,
  the measured density), which in addition includes group-velocity dispersion.

The density n(x) used for the theory is measured from the initial electron density in
`run/e-CURRENT/`.  The script prints the measured values next to the theory:

```
density: peak n = 2.160 = 0.540 n_c
theory: k from 2.00 (vacuum) to 1.371, v_g from 1.000 to 0.671, field x 1.208
                 pulse centroid x           peak |Ez|
     t    simulation   WKB  1D model    simulation   WKB    1D model
    40        30.3    30.3     30.4        0.0388   0.0388    0.0388
    80        68.1    68.2     68.4        0.0402   0.0401    0.0399
   120       103.2   103.3    103.7        0.0418   0.0416    0.0416
   160       135.4   135.7    136.3        0.0430   0.0433    0.0427
   200       164.9   165.3    166.3        0.0406   0.0452    0.0411
   230       185.1   185.8    187.2        0.0376   0.0464    0.0372
local k: 106 samples, mean deviation from theory -0.05%, rms 2.96%
```

(every 40 time units shown here; the script prints every dump.)

- **Wavenumber (a).**  The wave stretches from k = 2 to 1.37 as the theory predicts
  (mean deviation 0.05%).  The scatter grows towards the top of the ramp: by then
  dispersion has chirped the pulse, so its local wavelength varies from front to back.
- **Group velocity (b).**  The pulse slows from c to 0.67c; its position follows
  dx/dt = v<sub>g</sub>(x) to within 0.7 (0.4%) after 155 units of travel.
- **Amplitude (c).**  The peak field grows as k<sup>−½</sup> up to x ≈ 135 (n ≈ 0.39 n<sub>c</sub>),
  then falls, to 0.0376 at the end, where WKB predicts 0.0464.  This is physics, not a
  numerical loss: the pulse is short (about 10 cycles), and on the upper part of the
  ramp group-velocity dispersion stretches it (the delay between its spectral
  components, ≈ L n/k³ Δω, reaches its own length), so its energy is spread over a
  longer pulse with a lower peak.  The 1D cold-plasma model, which includes dispersion,
  gives 0.0372 at the end and follows the simulation all along.  With a longer pulse
  (`FWHMt 80`) the peak would follow WKB further up the ramp.

## Adapting the example

- **Steeper or higher ramps.**  WKB needs the ramp to be many wavelengths long.  Up to
  n<sub>c</sub> (`density_x` scaled so that n<sub>max</sub> ≥ ω<sub>0</sub>²), the pulse turns around where
  n = n<sub>c</sub> and is reflected; there the field swells far more (Airy pattern).
- **Higher intensity.**  At a<sub>0</sub> ≳ 0.3 the pulse drives a visible wake and its
  frequency shifts; at a<sub>0</sub> ≳ 1 relativistic self-focusing needs a finite spot
  (`shape 1`, see `examples/laser-overdense-slab`) and a wider box.
- **Grid.**  With the FFTW build (branch `fftw`), `#nx` and `#ny` take any even numbers.
  Keep `L_PML` a whole number of cells.
