# upic-es: electrostatic plasma waves {#example_es}

`upic-es` (CPU) and `upic-es-gpu` (one GPU per MPI rank) are the 2D
electrostatic versions of UPIC-EMMA. They use the same libraries for the
charge deposit, the FFTs (FFTW on the CPU, cuFFT on the GPU), the Poisson
solver, particle sorting, density profiles and openPMD output. A time step
has no Maxwell solver, no current deposit and no magnetic field:

1. deposit the charge, then add the guard cells
2. do a forward FFT, solve Poisson's equation, do an inverse FFT, then fill the guard cells
3. add the driver field
4. push the particles with a leap-frog push and re-sort them into tiles

## Units

| quantity | unit |
|---|---|
| length | the cell size along x: **dx = 1**. `#Delta_y` sets dy in units of dx, and may differ from 1 |
| time | 1/ω_pe of the box-averaged electron density |
| velocity | dx·ω_pe, so `#ptx` = λ_De/dx |
| electric field | m ω_pe² dx / e |
| time step | `#dt`, in 1/ω_pe; it is not set from a Courant condition |

Boundaries are periodic in x and y. Electrons have charge −1 and mass 1.

With `#moving_ions .false.`, the ions are an immobile background equal to the
initial electron charge, as if each ion stays where its electron was loaded.
That is neutral for any `#density_x`/`#density_y` profile. With `.true.`, one
ion species of mass `#atomic_weight`·1836.2/`#ionization_state` is loaded at
the electron positions.

## Driver

```
E_x(x, y, t) = e0 · exp(-((y - Ly/2)/w0)²) · sin(k x - omega0 t),   k = 2π·modes/nx
```

The driver is added to the self-consistent field before every push. The
`EMF/` dumps hold only the self-consistent field.

| keyword | meaning |
|---|---|
| `#e0` | amplitude; 0 switches the driver off |
| `#modes` | mode number along x. This mode (kx, ky = 0) of E_x and of the charge density is written to `results/es_mode.dat` every step, with or without a driver |
| `#omega0` | driver frequency, in ω_pe |
| `#w0` | 1/e half-width of the transverse profile, in dx; 0 = uniform in y |
| `#t_drive` | the driver is on for 0 ≤ t < t_drive; 0 (default) = the whole run |

Other ES keywords: `#dt` (the time step), and `#counter_stream .true.`, which
gives half of the electrons the drift +(px0,py0,pz0) and half the opposite drift
(two-stream set-up). `#relativistic`, `#cfl`, `#FDTD`, the laser and the PML
keywords are not used.

## Output

| file | contents |
|---|---|
| `results/es_energy.dat` | t, field energy, electron kinetic, ion kinetic, total (every step) |
| `results/es_mode.dat` | t, Re/Im of E_x(k), Re/Im of ρ(k), and e0·sin(−ω0 t). A field A·cos(kx+φ) has E_x(k) = (A/2)·e^{iφ} |
| `EMF/EandB*.h5` | E1, E2 = E_x, E_y, every `#Delta_t_diag` |
| `e-CURRENT/currents*.h5` | rho, the electron charge density (and `i-CURRENT/` for mobile ions) |
| `results/phase_x_px_ele_*.bin` | x–v_x phase space, with `#phase_space .true.` |

## Build and run

```
make -f makefile-tp12 upic-es              # CPU (FFTW)
make -f makefile-tp12-gpu upic-es-gpu      # tp12 GPU, single precision
make -f makefile-gpu upic-es-gpu           # GPU, double precision
make -f makefile-kokkos upic-es-kokkos     # Kokkos, single precision (PRECISION=double)
make -f makefile-gpu es-emu                # GPU code emulated on the CPU (testing)

cd examples/es-plasma-wave
./run.sh                                    # driven wave, 2 ranks, into ./run
./run.sh --gpu                              # the same on 1 GPU
./run.sh --kokkos                           # the same with upic-es-kokkos
./run.sh 2 run_ts input_deck_two_stream     # two-stream instability
./run.sh 2 run_g input_deck_gaussian_driver_kld035   # Gaussian driver, k lambda_De = 0.35
./run.sh 2 run_p input_deck_pulse_kld035             # short strong drive, then free damping
python3 plot_es.py run                      # run/es_summary.png
python3 plot_es.py run --time 150           # snapshots at t = 150
```

The `run.sh` script must be executable; if it isn't, run `chmod +x run.sh`.

## The decks

- **`input_deck_driven_wave`**: a 256 × 64 grid with 128 electrons per cell
  (2.1 M electrons) and λ_De = 2 dx, run to t = 200 (about 1.5 minutes on 2
  CPU cores). A driver at mode 6 (kλ_De = 0.295) with e0 = 0.01, ω0 = 1.15 and
  w0 = 12 is close to the Langmuir resonance; kinetic theory gives
  ω = 1.1535 − 0.0109i. The wave grows past the linear steady state, because
  its trapping frequency soon exceeds the Landau damping rate. The phase space
  shows trapped electrons at the phase velocity ω0/k = 7.8. For a linear
  response, use e0 ≤ 0.0005 and more particles per cell, so that the wave
  rises above the thermal noise.
- **`input_deck_two_stream`**: two cold beams at ±3.12 dx ω_pe. The fastest
  mode, k v0 = 0.612, has a cold-beam growth rate γ = 0.354.

- **`input_deck_gaussian_driver_kld035`**: a Gaussian driver (w0 = 12) on a
  256 × 128 grid with 256 electrons per cell (8.4 M electrons), run to
  t = 200 (about 6.5 minutes on 2 CPU cores).
  - The driver is at mode 7 with λ_De = 2.0372 dx, so kλ_De = 0.350, and
    on resonance at ω0 = 1.221. Kinetic theory gives
    ω = 1.2210 − 0.0343i, a phase velocity of 3.49 v_te, and
    |E_self/E_drive| = 11.7.
  - With e0 = 0.01, the wave is confined to the driver's Gaussian profile.
    The y-averaged mode (ky = 0) sees the averaged drive, 0.166 e0. That
    mode grows past the linear steady state: 0.023 against 0.019 at
    t > 120. At the center of the beam, the trapping frequency √(kE) ≈ 0.13
    is four times the Landau rate.
  - For a linear response, keep the wave below E = γ²/k = 0.007
    (e0 ≤ 5·10⁻⁴), with more particles per cell.

- **`input_deck_pulse_kld035`**: the same plasma, with e0 = 1/3 on
  resonance for t < 6 only (`#t_drive 6.0`), then a free wave to t = 200
  (about 7 minutes on 2 CPU cores; dumps every 2).
  - The y-averaged mode peaks at 0.13 and then damps at about the Landau
    rate (γ = −0.041 for t = 7–25; theory −0.034; ω = 1.196, theory 1.221)
    by a factor of about five.
  - Its trapping frequency √(kE) at the peak is 0.15, still about four
    times the Landau rate, so electrons trapped near the phase velocity
    (v = 5–9) then stop the damping (γ = −0.0003 for t > 60).
  - With e0 = 1.0 the wave reached 0.36 and also trapped electrons moving
    in the negative direction; e0 = 1/3 avoids that.
  - The wave packet spreads in y at the thermal group velocity 3v_te²k_y/ω.
  - `plot_es.py` fits the free decay and draws the Landau rate when
    `#t_drive` > 0. Use `--time 20` to see the trapped electrons.

## Tests

These were run while writing the code. The tests used ax = ay = 0 (no
smoothing).

- **Langmuir waves from thermal noise.** The peak of the spectrum of the mode
  amplitude was compared with the kinetic Langmuir root:

  | kλ_De | λ_De/dx | dy | measured ω | kinetic theory |
  |---|---|---|---|---|
  | 0.196 | 1 | 1 | 1.058 | 1.0615 |
  | 0.295 | 2 | 1 | 1.1526 | 1.1535 |
  | 0.295 | 2 | 2 | 1.1506 | 1.1535 |
  | 0.295 | 1 | 1 | 1.131 | 1.1535 |

  The last row is 2% low: with λ_De = dx and k·dx = 0.29, the grid modifies the
  dispersion. Total energy changed by 0.03% over t = 400 with λ_De = 2 dx, and
  by 0.3% with λ_De = dx (grid heating).
- **Two-stream.** The measured growth rate was 0.33–0.37, depending on the fit
  window, against 0.354 from theory. Energy was conserved to 0.2% through
  saturation.
- **Driver, cold plasma** (no noise; 2 ranks, dy = 2). The response
  E_self/E_drive at ω0 = 0.5, 0.8, 1.3 and 2.0 matched 1/(ω0² − 1) to within
  0.7%, after including the linear-weighting factor S(k)² = sinc⁴(k dx/2).
  With w0 = 6, the transverse profile of the response matched linear theory
  to 3%. In that theory each ky component of the drive is multiplied by
  kx²/(kx² + ky²).
- **Driver, warm plasma.** Away from resonance, the response matched kinetic
  theory (1/ε − 1) to about 10%. Near resonance it was larger and shifted to
  lower frequency, as expected once trapping turns off Landau damping.
- **CPU against the GPU code.** The GPU code was run in emulation in double
  precision, on 1 and 2 ranks, with mobile ions, dy ≠ 1 and a Gaussian driver.
  The energies and mode histories were identical to the printed 9 digits, and
  the field dumps and phase space were identical. The real CUDA builds compile
  in single and double precision.
