# Filamentation with adiabatic electrons {#example_filamentation}

A Gaussian laser beam in a long, underdense plasma, with kinetic ions and
Boltzmann (adiabatic) electrons (see `examples/adiabatic-electrons`). Runs on
the `sbs` branch, with `upic-emma` (CPU), `upic-emma-gpu` (CUDA) or
`upic-emma-kokkos` (Kokkos).

`input_deck_filamentation` was written by `make_deck.py` with its defaults:

| quantity | value |
|---|---|
| laser | λ0 = 0.353 µm, a0 = 0.1 at focus (I = 1.1·10¹⁷ W/cm²), E along z |
| beam | w0 = 20 λ0 = 7.06 µm (1/e² intensity radius), focused at the center of the box |
| time envelope | flat top, rise time 0.1 ps |
| box length | 2 Rayleigh lengths: z_R = π w0²/λ0 = 1257 λ0 = 444 µm, so the box is 2520 λ0 = 0.89 mm |
| box width | 4 w0 = 80 λ0 |
| plasma (assumed: change with options) | n_e = 0.1 n_c, T_e = 2 keV, T_i = 1 keV, hydrogen |
| plasma layout | 20 λ0 linear ramps, vacuum gaps of 10 λ0 at each end |
| power | P = 86 GW: P/P_c ≈ 130 (ponderomotive), 0.5 (relativistic) |
| grid | 40320 × 640 cells (dx = λ0/16, dy = λ0/8); 16 ions per cell, 413 M ions |
| boundaries | one-way absorbing layers in x (`#BCx 2`, 4 λ0 wide), periodic in y |
| run time | 10 ps, with dumps every 0.25 ps |
| electrons | quasi-neutral (λ_De = dx/2); `--poisson` gives the full Poisson solve, which SBS needs (2k0 λ_De = 0.40) |

Regenerate the deck with other parameters, for example:

```
python3 make_deck.py --ne 0.05 --Te 3 --A 4 --Z 2 > input_deck_filamentation
python3 make_deck.py --help
```

Code units are c/ω_p and 1/ω_p of the **box-averaged** density, which is
0.984 of the plasma density because of the vacuum gaps. The script works out
ω0 (3.18768), the cell sizes, the PML (a whole number of cells), the focus
and the times, and prints the conversions in the deck header.

**Quasi-neutral electrons.** Until 21 December 2026 the ions felt no
electrostatic force with `#quasineutral .true.`, so runs made before then with
the default decks show no ponderomotive density response and have to be redone.
Without smoothing, ion noise heats the ions by about 5 % per ps at these
parameters (16 ions per cell), against 1 % with `--poisson`.

## Cost

These figures are extrapolated from a scaled-down run (w0 = 4 λ0) on this
machine. Grid operations cost about 2.6 core-µs per cell per step, and the
ions about 40 ns per ion per step.

- **Time step.** dt = 0.063 (0.9 of the Courant limit, about 31 steps per
  laser period). The full run takes about 265 k steps. This needs the PML
  time-step fix in `modmpfieldpml2.f90` (patch 0010): before it, `setup_pml`
  divided dt by σ_m = 0.8(n+1) = 3.6, giving dt = 0.0175 and 955 k steps.
- **CPU time.** About 6,100 core-hours, roughly 12 h on 512 cores (about
  22,000 core-hours without the PML fix).
- **Memory.** About 40 GB in total.
- **MPI layout.** The decomposition is in y, so use at most ny = 640 ranks,
  with OpenMP threads for the remaining cores.
- **Output.** About 1.4 GB per dump, 58 GB for 40 dumps.

Run it with:

```
mkdir run && cd run && cp ../input_deck_filamentation input_deck
mkdir -p results EMF e-CURRENT i-CURRENT
mpirun -np 512 ../../../upic-emma > upic-emma.log
```

## Plane-wave breakup deck

`input_deck_plane_wave` is a plane wave in a 100 × 100 µm box, run for 2 ps,
to watch the beam break up (filamentation and forward and backward SBS grow
from the ion noise). It was written by

```
python3 make_deck.py --plane --Lx_um 100 --Ly_um 100 --t_ps 2 --dump_ps 0.1 > input_deck_plane_wave
```

| quantity | value |
|---|---|
| laser | λ0 = 0.353 µm, a0 = 0.1 (I = 1.1·10¹⁷ W/cm²), E along z, uniform in y, flat top with 0.1 ps rise |
| plasma | as above: n_e = 0.1 n_c, T_e = 2 keV, T_i = 1 keV, hydrogen; flat from 30 λ0 to 253.5 λ0 (79 µm) |
| grid | 4536 × 2268 cells (dx = λ0/16, dy = λ0/8); 165 M ions |
| time step | dt = 0.059 (Courant), about 53 k steps for 2 ps (26.5 k for 1 ps) |
| cost | about 400 core-hours for 2 ps (scaled from a 40 × 8 µm run here at 0.95 core-s per step); memory about 16 GB; 20 dumps of about 0.5 GB |
| boundaries | one-way absorbing layers in x (`#BCx 2`), periodic in y |

For 1 ps, use `--t_ps 1`. The MPI decomposition is in y, so up to 2268 ranks.

## Boundaries in x

The PML (`#BCx 0`) can let the backward half of the antenna's wave through:
it crosses the left layer, wraps around the periodic box and comes back in
from the right. In vacuum tests with a flat-topped plane wave this field
reached about 70% of the laser amplitude (0.27 against 0.39) for dx = 0.101
with L_PML = 5 or 6.46, for dx = 0.1 with L_PML = 5.05, and for
dx = 0.186 and 0.054 with L_PML = 5. It did not appear for dx = 0.1 with
L_PML = 5 or 6.4, for dx = 0.125 or 0.2 with L_PML = 5, or for dx = 0.101 with
L_PML = 5.05. The cause is not found yet, and it was the same before the PML
time-step fix.

`#BCx 2` (with `#BCy 1`) keeps the periodic field solve and adds a one-way
absorbing layer of width `#L_PML` at each x wall. In each layer, the part of
the transverse field coming in through the periodic seam is damped
(right-going at x = 0, left-going at x = Lx), and the outgoing part passes
untouched. At normal incidence this reflects nothing (the first-order one-way
wave equation); at angle θ the reflection is about (1 − cos θ)/(1 + cos θ).
The layers must be in vacuum. Tests (CPU code):

- Flat-topped plane wave in vacuum, dx = 0.101, at t = 41: the field coming in
  from the right is 0.002 (0.27 with the PML). The 0.001 level left is the
  spectral solver's own fast high-k noise from the one-cell antenna, which is
  there with the PML too.
- The same box with the adiabatic plasma: 0.009, against 0.287 with the PML.
- Short plane-wave pulse in vacuum (dx = 0.1, L_PML = 5, a working PML case):
  9.2·10⁻⁷ of the peak field energy is left after the pulse exits, against
  1.2·10⁻⁷ with the PML.
- Strongly diverging Gaussian beam (FWHM 1.5): 1.7·10⁻³ left, against
  2.1·10⁻³ with the PML.

## Checks

The scaled-down run (w0 = 4 λ0, 0.25 ps) gave:

- **Beam radius.** It follows vacuum Gaussian-beam theory on the way to the
  focus: 7.72 against 7.73 at x = 20, and 6.80 against 6.89 at x = 40
  (c/ω_p).
- **Density profile.** The ramps and plateau follow the deck, and the
  electron and ion charge balance in the plasma (ratio 1.0000).
- **Envelope.** The flat-top envelope (`#t_rise`) rises as intended.

**Note.** The Gaussian antenna computes the beam's curvature and Gouy phase
for vacuum. The plasma (k = 0.95 k0) moves the focus and z_R by about 5%.
