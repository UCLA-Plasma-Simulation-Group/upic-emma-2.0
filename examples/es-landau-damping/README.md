# upic-es: linear Landau damping {#example_es_landau}

A short, weak driver (t < 4) starts a plasma wave with kλ_De = 0.5 in a
Maxwellian plasma with immobile ions. The wave is then free and damps. Units
and keywords are described in `examples/es-plasma-wave/README.md`.

Linear kinetic theory gives ω = 1.4157 − 0.1534i.

## Run

```
make -f makefile-tp12 upic-es             # at the top of the repository (CPU)
cd examples/es-landau-damping
./run.sh                                  # CPU, 2 ranks
./run.sh --gpu                            # upic-es-gpu (CUDA)
./run.sh --kokkos                         # upic-es-kokkos
python3 plot_landau.py run                # run/landau_damping.png (needs scipy)
```

`run.sh` makes two runs: `run`, and `run_ref` with the driver off. Both load the
same particles, so subtracting the second removes most of the thermal noise,
which would otherwise hide the wave after about one damping time.

## Result (CPU code, double precision, 1024 electrons per cell)

| | simulation | theory |
|---|---|---|
| frequency | 1.420 | 1.4157 |
| damping rate | −0.150 | −0.1534 |

- The fit covers t = 6 to 16. After t of about 20 the amplitude falls more
  slowly than theory: the driver also perturbs the random part of the particle
  distribution, and the subtraction does not remove that. More particles per
  cell lower this floor.
- The ripple on the amplitude is the weak wave in the −x direction, which the
  short driver also excites.
- The wave is linear: the trapping frequency √(kE) is 0.06 at the peak, well
  below the damping rate. For a strongly driven wave that traps electrons, see
  `input_deck_pulse_kld035` in `examples/es-plasma-wave`.
- The two runs take about 80 s in total on one CPU core.
