# Filamentation with adiabatic electrons {#example_filamentation}

A Gaussian laser beam in a long, underdense plasma, with kinetic ions and
Boltzmann (adiabatic) electrons (see `examples/adiabatic-electrons`). Runs on
the `sbs` branch, with the CPU code `upic-emma`.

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
| boundaries | PML in x, periodic in y |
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
