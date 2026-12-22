# upic-es: ion-acoustic wave with adiabatic electrons {#example_es_ion_acoustic}

With `#adiabatic_electrons .true.` the electrostatic codes (`upic-es`,
`upic-es-gpu`, `upic-es-kokkos`) have kinetic ions and a fluid of Boltzmann
electrons, n_e = N exp((φ − U)/T_e), instead of electron particles. φ solves
the nonlinear Poisson equation, as in the EM code
(`examples/adiabatic-electrons/README.md`). There are no electron plasma waves
to resolve, so the time step only has to follow the ions.

## Keywords

Units and the other keywords are in `examples/es-plasma-wave/README.md`.

| keyword | meaning |
|---|---|
| `#adiabatic_electrons .true.` | needs `#moving_ions .true.` |
| `#ptx` | λ_De/dx; the electron temperature is T_e = ptx². `#Te` and `#Te_keV` are for the EM code only |
| `#Ti_Te` | ion to electron temperature ratio (default 1; also used with particle electrons) |
| `#px0`, `#counter_stream` | drift of the **ions** (ion beams, ion-ion two-stream) |
| `#e0`, `#modes`, `#omega0`, `#w0`, `#t_drive` | driver: a ponderomotive potential U on the electrons, with force −∂U/∂x = −e0 g(y) sin(kx − ω0 t), the force that the driver field exerts on particle electrons. With `#w0` > 0 it also pushes along y. The ions feel only the φ that it sets up |
| `#quasineutral .true.` | ρ_e = −ρ_i and no Poisson solve, for λ_De much smaller than all wavelengths. Give it some smoothing (`#ax 1.0`, `#ay 1.0`): without it, ion noise heats the plasma |
| `#ae_tol` | convergence of φ, relative to T_e (default 1e-6) |

**Output.** As for particle electrons, plus φ in `e-CURRENT/`. The phase space
is that of the ions (`results/phase_x_px_ion_*.bin`; `#phase_pmax 0.` chooses
the velocity range). In `es_energy.dat` the electron column is the free energy
T_e Σ n ln(n/⟨n⟩), so that the total is conserved when there is no driver.

## The example

A driver excites an ion-acoustic wave with kλ_De = 0.2945 in hydrogen with
T_i/T_e = 0.1 for t < 800, about one period. The wave is then free. The time
step is 5/ω_pe.

```
make -f makefile-tp12 upic-es             # at the top of the repository (CPU)
cd examples/es-ion-acoustic
./run.sh                                  # CPU, 2 ranks
./run.sh --gpu                            # upic-es-gpu (CUDA)
./run.sh --kokkos                         # upic-es-kokkos
python3 plot_ion_acoustic.py run          # run/ion_acoustic.png (needs scipy)
```

`run.sh` also makes `run_ref`, the same run without the driver, which the plot
subtracts to remove most of the ion noise.

| CPU code, double precision | simulation | kinetic theory |
|---|---|---|
| frequency | 0.00787 | 0.00788 |
| damping rate | −0.00019 | −0.00016 |

The damping rate is sensitive to the remaining ion noise. The two runs take
about 40 s in total on one CPU core.
