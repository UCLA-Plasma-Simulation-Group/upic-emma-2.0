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
| `cfl` | real | time step as a fraction of the stability limit, dt = cfl × (2/π or 1) × (1/c) / √(1/Δx² + 1/Δy²); further reduced when a PML is used |
| `relativistic` | logical | relativistic push and Maxwell-Juttner loading; must be `.true.` (the non-relativistic loader crashes) |
| `moving_ions` | logical | load and push one mobile ion species; otherwise the ions are a uniform neutralizing background |
| `laserpulse` | logical | launch a laser with the antenna |
| `plasma` | logical | load particles (`.false.` = vacuum) |
| `Delta_x`, `Delta_y` | real | cell sizes |
| `indx`, `indy` | integer | nx = 2<sup>indx</sup>, ny = 2<sup>indy</sup> cells; MPI decomposition is along y |
| `t_end` | real | end time |
| `units` | ES or EM | ES: lengths in λ<sub>D</sub>, c = 1/`param`.  EM: lengths in c/ω<sub>p</sub>.  Times in 1/ω<sub>p</sub>.  LPI is not implemented |

## Plasma

| Keyword | Type | Meaning |
|---|---|---|
| `atomic_weight` | real | ion atomic weight A (ion mass = 1836.2 A m<sub>e</sub>) |
| `atomic_number` | real | ion atomic number Z |
| `ionization_state` | real | ion charge state Z* (converted to an integer) |
| `ax`, `ay` | real | half-widths of the Gaussian particle shape (smoothing), in length units |
| `den_me` | real | real electrons per macro electron (scales the macro charge and mass, not the physics) |
| `NpicX`, `NpicY` | real | macro electrons per cell in x and y, averaged over the box |
| `param` | real | v<sub>Te</sub>/c, used only for `units ES` |
| `ptx`, `pty`, `ptz` | real | thermal momenta in m<sub>e</sub>c (relativistic); must be equal for the Maxwell-Juttner loader |
| `px0`, `py0`, `pz0` | real | drift momenta |

## Laser (antenna)

| Keyword | Type | Meaning |
|---|---|---|
| `propdir` | integer | 1 = propagate along x (2 = y is not finished) |
| `polardir` | real | 0 = linear polarization with E along z (propdir = 1); other values mix y and z in phase |
| `shape` | integer | 0 = plane wave; 1 = Gaussian is not implemented (nothing is launched) |
| `theta`, `xfocal`, `yfocal`, `FWHMs` | real | Gaussian-beam parameters, not used |
| `tlaunch` | real | antenna switch-on time |
| `FWHMt` | real | total duration of the sin² envelope (the field FWHM is FWHMt/2) |
| `omega0` | real | laser frequency in units of ω<sub>p</sub> |
| `a0` | real | normalized vector potential, E<sub>0</sub> = a<sub>0</sub> ω<sub>0</sub> (true only with the antenna fix of @ref example_laser) |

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
box-averaged density is always the reference density.  With the makefile flag
`-std=legacy`, an expression is cut at its first comma unless the input fix of
@ref example_laser is applied; `step(x1-20.0)*step(71.2-x1)` works either way.
