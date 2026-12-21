# Example: relativistic pair shock from colliding slabs {#example_shock}

Two cold electron-positron plasmas stream toward each other with Lorentz factor
γ<sub>0</sub> = 20 each.  Where they interpenetrate, the Weibel (current filamentation)
instability grows and saturates; its magnetic turbulence isotropizes the flows and two
shocks form and move outward from the middle of the box.  The run uses the spectral solver
with exact vacuum dispersion (`psatd`) and a low-pass filter of the current and charge
(`filter_k`) to suppress the numerical Cherenkov instability (NCI) of the γ = 20 beams.

| File | Contents |
|---|---|
| `input_deck_pair_shock` | the deck (2048 × 256 cells, 1024 × 128 c/ω<sub>p</sub>, t = 340) |
| `run.sh` | `./run.sh [--gpu|--kokkos] [MPI ranks] [run folder] [deck]` |
| `plot_shock.py` | density and B<sub>z</sub> maps, space-time diagrams, phase space, density profiles, shock speed |
| `upic-emma-shock.patch` | the source changes this example needs (already applied here) |

## Running

```sh
make -f makefile-tp12 -j8                  # at the top of the repository
cd examples/relativistic-shock
./run.sh                                   # one rank per core (a power of 2), folder ./run
python3 plot_shock.py run                  # needs python3-h5py, python3-matplotlib
```

`run.sh` starts the largest power of two ≤ the number of cores as MPI ranks (the ranks must
divide n<sub>y</sub> = 256) and the deck uses one OpenMP thread per rank.  On 2 cores the run
takes about 10 minutes and under 2 GB of memory (0.7 GB at start; the tile arrays fill as
the density grows).  The plots are written into the run
folder: `shock_XXXXX.png` for every dump (every 25 ω<sub>p</sub><sup>-1</sup>) and
`shock_profiles.png` with all the density profiles.

### Running on a GPU

```sh
make -f makefile-tp12-gpu                  # at the top of the repository (tp12: RTX 2060,
                                           # single precision); or makefile-gpu (double)
cd examples/relativistic-shock
./run.sh --gpu                             # one rank per GPU, folder ./run
./run.sh --kokkos 1 run_kokkos             # or: the Kokkos build (makefile-kokkos)
python3 plot_shock.py run
```

`--gpu` runs `upic-emma-gpu` (see `README-GPU.md` at the top of the repository) with one MPI
rank per GPU; the default number of ranks is the number of GPUs (a power of 2, from
`nvidia-smi`).  The deck, the output and the plots are the same as for the CPU code.  The
executable can be chosen with `UPIC_EMMA=/path/to/upic-emma-gpu ./run.sh --gpu`.  `--kokkos`
does the same with `upic-emma-kokkos`, the Kokkos build of the GPU code (`makefile-kokkos`).

## Set-up

- **Units:** lengths in c/ω<sub>p</sub>, times in 1/ω<sub>p</sub>, where ω<sub>p</sub> is
  the electron plasma frequency of the lab-frame density n<sub>0</sub> of one flow.  The
  density profile fills the box, so n<sub>0</sub> is the box average and equals 1.
- **Pairs:** the ion species is a positron: `atomic_weight 0.000544603` (= 1/1836.2,
  the code's atomic mass unit), `atomic_number 1`, `moving_ions .true.`.
- **Flows:** `px0 19.975` = √(γ<sub>0</sub>² − 1).  Particles loaded at
  x ≥ `x_collide` = 512 get −px0.  `ptx = pty = ptz = 0.1` is the temperature in the rest
  frame of each flow (T = 0.01 m c²).
- **Resolution:** the relativistic skin depth √γ<sub>0</sub> c/ω<sub>p</sub> = 4.5 is
  resolved by 9 cells (dx = 0.5).  The Weibel growth rate is about
  ω<sub>p</sub>/√γ<sub>0</sub> = 0.22.
- **Box:** periodic in x and y (required by `psatd`).  Both slabs move away from the box
  edge x = 0 = 1024, so a vacuum gap opens there.  The tail of each flow leaves the edge at
  c and reaches the shock at t ≈ 512/1.45 ≈ 350, after which there is no upstream plasma;
  hence `t_end 340`.  For longer runs increase `indx` and `x_collide` together.
- **Memory:** `tile_density 6` sizes the particle tile arrays for six times the initial
  density (the flows overlap at 2 n<sub>0</sub>, the shocked plasma reaches ~3 n<sub>0</sub>
  per species, more in filaments).

## What to expect

From a run of this deck (t = 450, 2 MPI ranks):

- t ≈ 25–75: the overlapping flows (2 n<sub>0</sub> per species) filament.  B<sub>z</sub>
  grows to a few m c ω<sub>p</sub>/e.
- t ≈ 75: a compressed region forms in the middle.  Its two fronts then move outward at
  **0.45 c** (t = 75–350), and the downstream density is **3.15 n<sub>0</sub>** per species.
  Particle-flux conservation gives n<sub>down</sub>/n<sub>0</sub> = 1 + 1/β<sub>sh</sub>
  = 3.2, and a 2D relativistic pair shock (adiabatic index 3/2) has β<sub>sh</sub> ≈ 0.5,
  n<sub>down</sub> ≈ 3 n<sub>0</sub> in the downstream frame.
- Ahead of each shock, the upstream carries Weibel filaments (B<sub>z</sub> ≈ ±6).
  Downstream the field decays and the plasma is isotropic.
- After t ≈ 350 the fronts stop and recede (no upstream left).
- Total energy is conserved to 2% (most of the error comes during the Weibel saturation);
  the field energy peaks at about 5% of the total (t ≈ 275).

## Numerical Cherenkov instability

A beam moving at v = 0.99875 c resonates with aliased light modes at large k (in this test
at k<sub>x</sub> ≈ 28, k<sub>y</sub> ≈ 10–24 for dx = 0.1).  A uniform, drifting γ = 20
pair plasma (256 × 64 cells, dx = 0.1, rest-frame p<sub>th</sub> = 0.1, no particle
smoothing) gave, at t = 100:

| Solver | Field energy / beam kinetic energy | Beam energy lost |
|---|---|---|
| spectral leap-frog | 2.2 × 10<sup>-2</sup> | 2.1% |
| `psatd .true.` | 2.4 × 10<sup>-2</sup> | 2.4% |
| `psatd .true.` + `filter_k 0.5` | 6 × 10<sup>-6</sup> (noise) | < 10<sup>-5</sup> |
| spectral leap-frog + `ax = ay = 0.1` smoothing | 4 × 10<sup>-6</sup> (noise) | < 10<sup>-5</sup> |

So the exact-dispersion solver by itself does not remove NCI: the resonances are spatial
aliases, which any grid has.  The filter removes them.  With `filter_k 0.5` the cut-off
is at k = 0.5 π/dx (= 3.1 for dx = 0.5), well above the Weibel wavenumbers
(k ≈ 0.2–1).  Modes below 0.8 of the cut-off are kept to better than 1%.  The filter acts
on both the current and the charge.  For a relativistic beam the electric and magnetic
forces cancel to 1/γ², so filtering only the current would leave an imbalance near the
cut-off.

## Source changes (December 2026)

These are in `upic-emma-shock.patch` and already applied in this repository.  The first
item affects every 2D run, not only this example.

1. **Transverse current projection (bug fix).**  `MPPCUPERP2` and `MPPCUPERP2YEE`
   (`source/f77/libmpfield2.f`) used `ky(k1)` (k1 = ny + 2 − k) instead of `ky(k)` for the
   modes with both k<sub>x</sub> ≠ 0 and k<sub>y</sub> ≠ 0.  The "transverse" current kept a
   longitudinal part and the transverse E field violated Gauss's law.  After the fix, the
   dumped E agrees with the Poisson solution of the dumped charge to 0.1%.  Before it, the
   two were uncorrelated for oblique modes.  The error is invisible in 1D-like problems
   (laser along x, k<sub>y</sub> = 0).  With drifting relativistic plasmas it drove a
   spurious instability at k ≈ ω<sub>p</sub>/c, with growth rate ≈ ω<sub>p</sub>/√γ in every
   solver, which crashed a uniform γ = 20 pair plasma at t ≈ 40.
2. **`#psatd`:** selects `MPPMAXWEL2_PSATD` (exact vacuum dispersion) with `FDTD 0`.
   Tested in vacuum: at ω<sub>0</sub> = 15, dx = 0.1, the leap-frog gives k = 14.750
   (theory 14.770) and psatd gives k = 14.970 (exact 15).  The uniform (k = 0) fields were
   driven with the wrong sign there and grew without bound in a plasma.  They are now kept
   at zero as in the leap-frog solver.
3. **`#filter_k`:** new `mpfilter2` (current) and `mpfilter2s` (charge) in
   `modmpfield2.f90`.
4. **Relativistic drift as a Lorentz boost** (`mpdistr2h`): the thermal momenta are drawn
   in the rest frame and each particle is boosted by (px0, py0, pz0).  The old code added
   px0 to p<sub>x</sub>.  That left a γ = 20 plasma 20 times colder along the drift than
   across it in its own frame, which is unstable (Weibel).
5. **`#x_collide`:** particles at x ≥ x_collide get −px0 (colliding flows).
6. **`#tile_density`:** capacity of the particle tile arrays (the old fixed margin of 50%
   stops a shock run as soon as the flows overlap).
7. **i-CURRENT output:** the `jx`, `jy`, `jz` records in `i-CURRENT/` now hold the ion
   (positron) current.  They held the transverse part of the total current of the previous
   step.
8. **Uninitialized field-correction arrays (bug fix).**  `exyz_corr` and `bxyz_corr`
   (`upic-emma.f90`) were allocated but never set.  The leap-frog solver does not read them;
   `MPPMAXWEL2_PSATD` does.  So a `psatd` run worked wherever freshly allocated memory
   happened to be zero, and gave infinite fields on the first step elsewhere (as on tp12).
   They are now zeroed at allocation.
9. **OpenMP threads (bug fix).**  Starting the openPMD writer (`p%new()`) calls the writer's
   own `init_omp(1)`, which set the OpenMP thread count to 1 after UPIC-EMMA had chosen
   `N_threads`, so every run used one thread per rank whatever the deck said.  The count is
   now restored right after (`SETNTHSIZE(GETNTHSIZE())`).
10. **`#phase_space`, `#phase_pmax`, `#phase_np`:** binned longitudinal phase space
    (x, p<sub>x</sub>) of both species at every dump (`DIAG_PHASE_BIN`, `DIAG_PHASE_WRITE` in
    `diag.f90`), summed over y and over the MPI ranks.  `plot_shock.py` draws it in
    `shock_phase.png`.  **`#Ndiag`** sets the stride of the existing raw particle samples
    (`ele_px_vs_xy*.dat`), which was fixed at 4<sup>indx</sup> − 1 (one particle per tile).

## Known limitations

- `psatd` needs periodic fields; the PML works only with the leap-frog solvers.
- A y-uniform electromagnetic pulse (E<sub>y</sub> ≈ −B<sub>z</sub>) rides on the leading
  edge of the beams that cross the collision region into the vacuum gap.  It moves away
  from the shocks at c and cannot wrap round the box before t ≈ 700.  It is weaker without
  the filter, and weaker since the filter also acts on the charge.
- The thermal momenta must be equal (`ptx = pty = ptz`) or all zero: the relativistic
  loader stops without a message otherwise.
