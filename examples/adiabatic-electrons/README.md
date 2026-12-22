# Adiabatic (Boltzmann) electrons with kinetic ions {#example_ae}

With `#adiabatic_electrons .true.` the EM code (`upic-emma`, `upic-emma-gpu`, `upic-emma-kokkos`) runs kinetic
ions with a fluid of isothermal Boltzmann electrons instead of electron
particles. This is the standard model for stimulated Brillouin scattering
(SBS), filamentation and ion-acoustic physics: no electron noise or heating,
with the ion response kinetic.

## Model

On the grid, every time step:

- **Vector potential.** A comes from the fields in Fourier space, in Coulomb gauge:
  A = i k × B / k². The field at t + dt/2 for the current is
  A(t) − (dt/2)·E_T(t).
- **Ponderomotive potential, cycle-averaged.**
  U_p = ⟨γ⟩ − 1, with ⟨γ⟩ = √(1 + ⟨a²⟩/2) and ⟨a²⟩ = |A|² + |E_T|²/ω0².
  This holds for linear and circular polarization and needs no time history.
  Alternatives: `#Up_tau τ > 0` filters γ − 1 over time (2 stages, lag 2τ), and
  `#Up_tau 0` uses the instantaneous γ − 1.
- **Electron density, Boltzmann.** n_e = N exp((φ − U_p)/T_e), where N makes
  the box neutral. φ solves the nonlinear Poisson equation
  −∇²φ = ρ_i + ρ_e(φ), using Newton iterations with preconditioned conjugate
  gradients. The preconditioner treats plasma and vacuum regions separately,
  so slabs with vacuum gaps converge. With `#quasineutral .true.`, ρ_e = −ρ_i
  (smoothed) and no Poisson solve is done (for λ_De ≪ dx).
- **Electron current.** For a cold fluid with zero generalized vorticity, the
  electron momentum is p = a, so J_e = ρ_e a/γ. This is the same for any
  polarization: E_z out of the plane (`#polardir 0.`), E_y in the plane
  (`#polardir 1.0`), or both. The field solver keeps the transverse part.

The ions are particles as usual. The longitudinal field comes from the
standard Poisson solve of ρ_i + ρ_e.

## Keywords

| keyword | meaning |
|---|---|
| `#adiabatic_electrons .true.` | needs `#plasma .true.`, `#moving_ions .true.`, `#units EM` |
| `#Te` or `#Te_keV` | electron temperature, in m_e c² or in keV |
| `#quasineutral .false.` | `.true.` gives ρ_e = −ρ_i with no Poisson solve; the ions feel E = −∇φ with φ = U_p + T_e ln(n_i/⟨n_i⟩) |
| `#Up_tau -1.` | < 0: cycle average (needs `#omega0`); > 0: time filter; 0: instantaneous |
| `#ae_tol 1.e-6` | convergence of φ, relative to T_e |
| `#ptx` | sets the **ion** temperature: T_i = ptx² m_e c² (there are no electron particles) |

**Output.** `e-CURRENT/` holds the electron fluid charge (`rho`), its current
(`jx`, `jy`, `jz`) and the potential `phi`. The log prints the most Newton and
CG iterations used since the last output.

## Examples and tests

```
make -f makefile-tp12
cd examples/adiabatic-electrons
./run.sh                                        # laser in a slab, 2 ranks
./run.sh 2 run_iaw input_deck_ion_acoustic       # ion-acoustic wave
./run.sh --gpu 1 run_gpu                         # CUDA (make -f makefile-tp12-gpu)
./run.sh --kokkos 1 run_kokkos                   # Kokkos (make -f makefile-kokkos)
python3 check_ae.py run                          # or run_iaw, ...
```

`run.sh` must be executable; if it isn't, run `chmod +x run.sh`.

**`input_deck_laser_slab`.** This is the deck of `laser-uniform-plasma` with
Boltzmann electrons (T_e = 1 keV): ω0 = 3, a0 = 0.1, slab density n = 2.
Results:

- **Wavenumber in the slab.** k = 2.650 for both polarizations. Theory gives
  √(ω0² − n) = 2.646. Including the solver's smoothing of the current
  (`#ax 0.1`, s(k) = 0.966, which also applies to particle electrons) and the
  numerical vacuum dispersion (k_vac = 2.993) gives 2.652.
- **Potential.** While the ions have not moved yet, φ rises by ⟨U_p⟩ = a²/4
  inside the pulse; the check gives φ/⟨U_p⟩ = 1.00–1.01.
- **Vacuum gaps.** The electron density in the gaps is 4·10⁻⁵ of the slab
  density.
- **Run time.** About 9 minutes to t = 70 on one core.

**`input_deck_ion_acoustic`.** A periodic box with a 5% ion density
perturbation. The parameters are T_e = 10 keV, T_i = T_e/10,
m_i = 92 m_e (reduced to keep the run short) and kλ_De = 0.293. Results:

| | Simulation | Kinetic theory |
|---|---|---|
| ω | 0.03518 | 0.03508 |
| γ (ion Landau damping) | −0.00074 | −0.00071 |
| electron/ion density response | 0.9209 | 1/(1 + k²λ_De²) = 0.9209 |

This run takes about 8 minutes.

**The standard EM code is unchanged.** With particle electrons it gives
bit-identical energies and field dumps to the code before this change.

## Not in the model

- Electron kinetics: Langmuir waves, stimulated Raman scattering, electron
  Landau damping of ion waves, hot electrons.
- Thermal filamentation and heat transport.
- The time step is still set by the light CFL condition.
- The CUDA and Kokkos versions use the same algorithm (`gpuadiabatic2.f90`,
  `gpuae2.cu`, `kkae2.cpp`). In double precision they match the CPU code to
  the solver tolerance. In single precision the tolerance is at least 1.2·10⁻⁵.
