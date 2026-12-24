# Input deck reference {#input_deck}

UPIC-EMMA reads the file `input_deck` in the working directory (see read_input_deck in
module input).  A line is read only if it has the form `#keyword value`, with no space
between `#` and the keyword; every other line is a comment.  Unknown keywords are ignored
without a warning, and keywords that are missing leave their variable undefined, so keep
every keyword below in the deck.

<b>Keywords that look valid but are ignored:</b> `#Npic` (use `#NpicX` and `#NpicY`) and
`#FTFD` (the keyword is `#FDTD`).  Several decks in input-deck/ still use these old names.

## Simulation

| Keyword | Type | Meaning |
|---|---|---|
| `N_threads` | integer | OpenMP threads per MPI process (0 = all available) |
| `FDTD` | integer | 0 = spectral Maxwell solver; N (even) = emulate an N-th order finite-difference (Yee) scheme |
| `psatd` | logical | with `FDTD 0`: spectral solver with exact vacuum dispersion ω = ck (no light-speed error, no vacuum time-step limit); needs periodic fields (`BCx 1`, `BCy 1`).  Default `.false.` (spectral leap-frog).  It does not by itself remove the numerical Cherenkov instability: combine it with `filter_k` |
| `filter_k` | real | low-pass filter of the current and the charge in Fourier space, f = exp(−(k<sub>x</sub>/k<sub>cx</sub>)<sup>8</sup> − (k<sub>y</sub>/k<sub>cy</sub>)<sup>8</sup>) with k<sub>c</sub> = `filter_k` × Nyquist; modes below ~0.8 k<sub>c</sub> are kept to 1%.  0 = off (default); 0.5 for relativistic beams |
| `cfl` | real | time step as a fraction of the stability limit, dt = cfl × (2/π or 1) × (1/c) / √(1/Δx² + 1/Δy²); further reduced when a PML is used |
| `relativistic` | logical | relativistic push and Maxwell-Juttner loading; must be `.true.` (the non-relativistic loader crashes) |
| `moving_ions` | logical | load and push one mobile ion species; otherwise the ions are a uniform neutralizing background |
| `laserpulse` | logical | launch a laser with the antenna |
| `plasma` | logical | load particles (`.false.` = vacuum) |
| `Delta_x`, `Delta_y` | real | cell sizes |
| `nx`, `ny` | integer | number of cells in x and y: any even numbers with the FFTW build, powers of two with `FFT=builtin`; MPI decomposition is along y |
| `indx`, `indy` | integer | nx = 2<sup>indx</sup>, ny = 2<sup>indy</sup> cells, when `nx`/`ny` are not given |
| `t_end` | real | end time |
| `units` | ES or EM | ES: lengths in λ<sub>D</sub>, c = 1/`param`.  EM: lengths in c/ω<sub>p</sub>.  Times in 1/ω<sub>p</sub>.  LPI is not implemented |

## Plasma

| Keyword | Type | Meaning |
|---|---|---|
| `atomic_weight` | real | ion atomic weight A (ion mass = 1836.2 A m<sub>e</sub>) |
| `atomic_number` | real | nuclear charge of the ions (not used; the charge is `ionization_state`) |
| `ionization_state` | integer | charge number Z of the ions (Z* if partly ionized): an integer of at least 1, otherwise the CPU codes stop |
| `ax`, `ay` | real | half-widths of the Gaussian particle shape (smoothing), in length units |
| `den_me` | real | real electrons per macro electron (scales the macro charge and mass, not the physics) |
| `NpicX`, `NpicY` | real | macro electrons per cell in x and y, averaged over the box |
| `param` | real | v<sub>Te</sub>/c, used only for `units ES` |
| `ptx`, `pty`, `ptz` | real | thermal momenta in m<sub>e</sub>c (relativistic), in the rest frame of the drifting plasma; must be equal (or all 0) for the Maxwell-Juttner loader |
| `px0`, `py0`, `pz0` | real | drift 4-velocity γv/c (relativistic); applied as a Lorentz boost of each particle, so a drifting plasma stays isotropic in its own frame |
| `x_collide` | real | if \> 0, particles loaded at x ≥ `x_collide` get the drift (−px0, py0, pz0): two colliding flows.  0 = off (default) |
| `tile_density` | real | capacity of the particle tile arrays as a multiple of the initial maximum per tile (default 1.5).  Raise it when the density grows (colliding flows, shocks); otherwise the run stops with `mporder2b error: nppmx` |
| `phase_space` | logical | write the binned longitudinal phase space (x, p<sub>x</sub>), summed over y, of electrons and ions at every dump to `results/phase_x_px_<ele|ion>_<iteration>.bin` (int32 nx, n<sub>p</sub>; float64 t, x<sub>min</sub>, x<sub>max</sub>, p<sub>min</sub>, p<sub>max</sub>; float64 counts, x fastest).  Default `.false.` |
| `phase_pmax` | real | p<sub>x</sub> range of the phase space, −phase_pmax … phase_pmax (m c); 0 (default) = 1.5 max(\|px0\|, 1) |
| `phase_np` | integer | number of p<sub>x</sub> bins (default 400); x is binned per cell |
| `Ndiag` | integer | stride of the raw particle samples in `results/ele_px_vs_xy<rank>.dat` and the like; 0 (default) = nx² − 1, about one particle per tile |

## Laser (antenna)

| Keyword | Type | Meaning |
|---|---|---|
| `propdir` | integer | 1 = propagate along x (2 = y is not finished) |
| `polardir` | real | 0 = linear polarization with E along z (propdir = 1); other values mix y and z in phase |
| `shape` | integer | 0 = plane wave; 1 = Gaussian beam (`propdir 1` only) |
| `xfocal`, `yfocal` | real | focus (waist) of the Gaussian beam (`shape 1`) |
| `FWHMs` | real | intensity FWHM of the Gaussian beam at focus (`shape 1`) |
| `theta` | real | angle of incidence, not used |
| `tlaunch` | real | antenna switch-on time |
| `FWHMt` | real | total duration of the sin² envelope (the field FWHM is FWHMt/2) |
| `omega0` | real | laser frequency in units of ω<sub>p</sub> |
| `a0` | real | normalized vector potential, E<sub>0</sub> = a<sub>0</sub> ω<sub>0</sub> (reduced by the particle smoothing factor exp(−(k<sub>0</sub>a<sub>x</sub>)²)) |

The antenna is a sheet of current one cell thick at x = `L_PML` + 5 cells (PML in x) or at
the second grid point (periodic in x).  It radiates in both directions.

## Boundary conditions

| Keyword | Type | Meaning |
|---|---|---|
| `BCx`, `BCy` | integer | fields: 1 = periodic, 0 = absorbing PML.  Particles are always periodic |
| `PML_scheme` | integer | 0 = Yee-like, 1 = implicit PML time integration |
| `L_PML` | real | PML thickness in length units |
| `n_cond_PML` | real | exponent n of the conductivity σ(x) = σ<sub>m</sub>(\|x − x<sub>I</sub>\|/L<sub>PML</sub>)<sup>n</sup> (3 to 4 recommended) |

## Diagnostics and density

| Keyword | Type | Meaning |
|---|---|---|
| `Delta_t_diag` | real | time between HDF5 and text outputs |
| `density_x` | expression | density shape in x, variable `x1` |
| `density_y` | expression | density shape in y, variable `x2` |
| `q_test`, `x1_test`, `x2_test`, `p1_test`, `p2_test`, `p3_test` | real | test-charge parameters (read but not used) |

The density expressions are evaluated by module m_rvm (functions such as `step`, `exp`,
`sin`, `if(cond, a, b)`, `min`, `max`; constants `pi`, `e`).  They set only the shape: the
box-averaged density is always the reference density.  A slab can be written
`step(x1-20.0)*step(71.2-x1)` or `if((x1>20.0)&&(x1<71.2),1.0,0.0)`.

## Electrostatic code (upic-es)

`upic-es` and `upic-es-gpu` (see @ref example_es) read the same deck format.
They use `nx`/`ny` (or `indx`/`indy`), `Delta_y`, `t_end`, `N_threads`,
`NpicX`/`NpicY`, `ptx`..`pz0`, `density_x`/`density_y`, `moving_ions`,
`atomic_weight`, `ionization_state`, `ax`/`ay`, `tile_density`,
`Delta_t_diag` and `phase_space`/`phase_pmax`/`phase_np`, and in addition:

| Keyword | Type | Meaning |
|---|---|---|
| `dt` | real | time step, in 1/ω<sub>pe</sub> |
| `e0` | real | amplitude of the driver E<sub>x</sub> = e0 exp(−((y − L<sub>y</sub>/2)/w0)²) sin(kx − ω0 t), in m ω<sub>pe</sub>² dx/e; 0 = no driver |
| `modes` | integer | driver mode number along x, k = 2π modes/nx; also the mode written to `results/es_mode.dat` |
| `omega0` | real | driver frequency, in ω<sub>pe</sub> |
| `w0` | real | 1/e half-width of the driver in y, in dx; 0 = uniform |
| `Ti_Te` | real | ion to electron temperature ratio (default 1) |
| `adiabatic_electrons` | logical | Boltzmann electrons with T<sub>e</sub> = ptx², kinetic ions; see @ref example_es_ion_acoustic |
| `temperature_x` | expression | CPU: electron temperature along x (variable `x1`), a factor on `ptx`², `pty`², `ptz`²; blank = uniform |
| `moments` | logical | CPU: write electron moments along x (sums of 1, v<sub>x</sub>, v<sub>y</sub>, v<sub>z</sub>, v<sub>x</sub>², v², v<sub>x</sub>v<sub>y</sub>, v<sub>x</sub>v<sub>z</sub>, v<sub>x</sub>v²; averaged since the last output) to `results/moments_x_ele_<iteration>.bin`; see @ref example_es_heat |
| `counter_stream` | logical | half of the electrons drift with +(px0, py0, pz0), half with the opposite drift |

In upic-es, lengths are in cells along x (dx = 1, and `Delta_x` is not read),
`Delta_y` is dy/dx, time is in 1/ω<sub>pe</sub> and velocities are in dx ω<sub>pe</sub>
(`ptx` = λ<sub>De</sub>/dx).

## Heat flux and temperature

For `upic-emma` and `upic-es` (CPU; the GPU codes ignore it with a message).

| Keyword | Type | Meaning |
|---|---|---|
| `heat_flux` | logical | write the heat flux `q1`, `q2`, `q3` and the temperature `T` of every particle species on the grid, at every output, to the files of its density and current (`e-CURRENT/`, `i-CURRENT/`).  Default `.false.` |
| `nmom` | integer | sample every `nmom` steps (default 10) and average the moments since the last output |

In the frame of the local mean flow (no net particle flux), q = Σ(E − mc²)v and
T = P/n; without relativity this is q = ½ n m ⟨w w²⟩ and T = m⟨w²⟩/3,
w = v − ⟨v⟩.  For a relativistic flow q1..q3 are the space components in the
laboratory of the heat-flux four-vector.  Units: q in n₀ m<sub>e</sub>u³ and T in
m<sub>e</sub>u², with n₀ the box-averaged electron density and u the unit of
velocity: c for `units EM` (T = 1 is 511 keV), dx ω<sub>pe</sub> in upic-es.

The mean flow is taken at each grid point, so with N particles behind a grid
value T is low by a factor of about 1 − 1/N and q by about 1 − 3/N.  Use enough
particles per cell; averaging q over y afterwards does not remove this.  The
option `moments` of upic-es sums over y first and does not have the problem.

`make -f makefile-tp12 test-heat` tests the formulas.  In Python:

    h5py.File('e-CURRENT/currents00000100.h5')['data/00000100/fields/q1'][()]   # [y, x]

## Binary collisions

`upic-emma` and `upic-es` (CPU only; the GPU codes stop if `collisions` is set).
See @ref example_coll (`examples/collisions/README.md`).

| Keyword | Type | Meaning |
|---|---|---|
| `collisions` | logical | binary Coulomb collisions between all particle species (default `.false.`) |
| `omega_pe_MKS` | real | ω<sub>pe</sub> in rad/s of the density that is 1 in the code, i.e. of the box-averaged electron density; needed |
| `Te_keV` or `Te` | real | upic-es only, needed: the electron temperature that belongs to `ptx`; it fixes the cell size in metres |
| `coulomb_log` | real | Coulomb logarithm of all pairs; 0 (default) = computed for each pair of species at the start |
| `ncoll` | integer | collide every `ncoll` steps, with the time step `ncoll`·dt (default 1) |

## Adiabatic electrons

See @ref example_ae (`examples/adiabatic-electrons/README.md`).

| Keyword | Type | Meaning |
|---|---|---|
| `adiabatic_electrons` | logical | electrons are an isothermal Boltzmann fluid (no electron particles); needs `plasma`, `moving_ions`, `units EM` |
| `Te`, `Te_keV` | real | electron temperature in m<sub>e</sub>c² or keV |
| `quasineutral` | logical | ρ<sub>e</sub> = −ρ<sub>i</sub> instead of the nonlinear Poisson solve |
| `Up_tau` | real | < 0 (default): cycle-averaged ponderomotive potential from A and E<sub>T</sub> (needs `omega0`); > 0: time filter of γ − 1; 0: instantaneous |
| `ae_tol` | real | convergence of the potential, relative to T<sub>e</sub> (default 1e-6) |
| `t_rise` | real | flat-topped laser envelope: rise and fall time; `FWHMt` is then the total duration (0 = sin² pulse) |

With adiabatic electrons `ptx`, `pty`, `ptz` set the ion temperature, T<sub>i</sub> = ptx² m<sub>e</sub>c².
