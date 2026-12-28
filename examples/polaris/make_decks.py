#!/usr/bin/env python3
"""Input decks for large collisional runs on GPUs (Polaris: 4 GPUs per node).

  make_decks.py langdon --gpus N [options]   upic-es-gpu:   flat-topped f(v)
  make_decks.py laser   --gpus N [options]   upic-emma-gpu: laser absorption
  make_decks.py spitzer --gpus N [options]   upic-es-gpu:   heat conduction
  make_decks.py spitzer-em --gpus N [opt.]   upic-emma-gpu: heat conduction
  make_decks.py ...     --bench S            the same grid, S steps, no dumps

The size per GPU is fixed and ny grows with N (weak scaling); the physics,
and so the expected answer, is the same for every N.  Prints the deck."""
import argparse, math, sys
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("case", choices=["langdon", "laser", "spitzer", "spitzer-em"])
p.add_argument("--gpus", type=int, default=4)
p.add_argument("--nx", type=int, default=0, help="cells in x (langdon 512; laser, spitzer: from the box length)")
p.add_argument("--rows", type=int, default=0, help="rows of cells (y) per GPU, a multiple of 16")
p.add_argument("--ppc", type=int, default=0, help="electrons per cell, a square or twice a square")
p.add_argument("--slab", type=float, default=200., help="laser: slab length, c/omega_pe")
p.add_argument("--klam", type=float, default=0., help="spitzer: 2 pi/L times the mean free path v_te/nu_ei (0.01; spitzer-em 0.06)")
p.add_argument("--dt", type=float, default=.2, help="spitzer-em: time step, 1/omega_pe")
p.add_argument("--dT", type=float, default=.1, help="spitzer: T = T0 (1 + dT sin(2 pi x/L))")
p.add_argument("--ne", type=float, default=0., help="electron density, cm^-3 (langdon 1e21, laser 2.5e23, spitzer 1e23)")
p.add_argument("--Te", type=float, default=0., help="keV (1; spitzer 0.3)")
p.add_argument("--Z", type=int, default=0, help="langdon 13, laser 4, spitzer 1"); p.add_argument("--A", type=float, default=27.)
p.add_argument("--lnL", type=float, default=0., help="6.6; spitzer 3.224, as in OSHUN's sample-spitzer.py")
p.add_argument("--omega0", type=float, default=3., help="omega0/omega_pe")
p.add_argument("--a0", type=float, default=0., help="langdon 0.02, laser 0.004")
p.add_argument("--tend", type=float, default=0.)
p.add_argument("--no-collisions", action="store_true")
p.add_argument("--heat-flux", type=float, default=0., metavar="DT",
               help="write q1, q2, q3, T on the grid every DT/omega_pe (*-CURRENT/, large files)")
p.add_argument("--mobile", action="store_true", help="langdon: mobile ions")
p.add_argument("--bench", type=int, default=0, metavar="STEPS")
a = p.parse_args()
em = a.case == "spitzer-em"
if em: a.case = "spitzer"
las, spi = a.case == "laser", a.case == "spitzer"
a.klam = a.klam or (.06 if em else .01)
a.ne = a.ne or dict(laser=2.5e23, langdon=1.e21, spitzer=1.e23)[a.case]; a.Te = a.Te or (.3 if spi else 1.)
a.Z = a.Z or dict(laser=4, langdon=13, spitzer=1)[a.case]; a.lnL = a.lnL or (3.224 if spi else 6.6)
ppc = a.ppc or dict(laser=64, langdon=512, spitzer=128 if em else 64)[a.case]
rows = a.rows or dict(laser=128, langdon=64, spitzer=16)[a.case]
def smooth(n, m=32):
    """smallest multiple of m >= n with no prime factor above 7 (fast FFT)"""
    n = m*math.ceil(n/m - 1e-9)
    while True:
        q = n
        for f in (2, 3, 5, 7):
            while q % f == 0: q //= f
        if q == 1: return n
        n += m
a0 = a.a0 or (.004 if las else .02)
if rows % 16: sys.exit("--rows must be a multiple of 16 (tile size)")
py = int(math.sqrt(ppc) + 1.e-9)
while ppc % py: py -= 1
px, ny = ppc//py, rows*a.gpus
wp = 5.6414602e4*math.sqrt(a.ne)                       # rad/s, in the plasma
vt = math.sqrt(a.Te/510.99895)
L = []
def k(name, v): L.append(f"#{name} {v}")
if spi:
    c0 = a.lnL*a.Z/(4*math.pi*a.ne*(vt*2.99792458e10/wp)**3)
    nu = c0*math.sqrt(2/math.pi)/3                     # Braginskii 1/tau_ei, omega_pe
    nx = a.nx or smooth(2*math.pi/(nu*a.klam)); dt = a.dt if em else .2
    tend = a.bench*dt if a.bench else a.tend or (6000. if a.klam < .03 else 2500.)
    kl = 2*math.pi/nx/nu
    head = f"""Spitzer heat conduction, {'upic-emma-gpu' if em else 'upic-es-gpu'}: {a.gpus} GPUs, {nx} x {ny} cells, {nx*ny*ppc/1e6:.0f} M electrons
T = {a.Te:g} keV (1 + {a.dT:g} sin(2 pi x/L)), n_e = {a.ne:.3g} cm^-3, Z = {a.Z}, immobile ions, nu_ei/omega_pe = {nu:.4e}
k lambda_mfp = {kl:.5f}; unit of length = {'c/omega_pe (cell = lambda_De)' if em else 'lambda_De'}, of time = 1/omega_pe"""
    if em:
# Cells of one Debye length, as in upic-es.  The leap-frog solver would need
# dt < 0.45 vt/c/omega_pe; the solver with exact vacuum dispersion has no such limit
# but is unstable where |k| c dt is close to pi.  So light waves and charge
# are kept only up to k_c = 1.68/(c dt) along x and y (#filter_k, in units of
# the largest k of the grid).  k_c lambda_De = 0.20 for dt = 0.2, 0.3 keV.
        fk = 1.68*vt/(math.pi*dt)
        for n, v in (("units", "EM"), ("param", 1.), ("FDTD", 0), ("psatd", ".true."), ("filter_k", f"{min(fk, 1.):.6f}"),
                     ("cfl", f"{dt*math.pi/math.sqrt(2.)/vt:.10f}"), ("nx", nx), ("ny", ny), ("Delta_x", f"{vt:.12f}"), ("Delta_y", f"{vt:.12f}"),
                     ("t_end", tend + .01*dt), ("NpicX", px), ("NpicY", py), ("density_x", 1.), ("density_y", 1.),
                     ("temperature_x", f"1.0+{a.dT:.6f}*sin(x1*{2*math.pi/nx/vt:.12e})"), ("ptx", f"{vt:.10f}"), ("pty", f"{vt:.10f}"),
                     ("ptz", f"{vt:.10f}"), ("px0", 0.), ("py0", 0.), ("pz0", 0.), ("ax", f"{1.5*vt:.10f}"), ("ay", f"{1.5*vt:.10f}"),
                     ("laserpulse", ".false."), ("BCx", 1), ("BCy", 1), ("omega_pe_MKS", f"{wp:.6e}"), ("moving_ions", ".false."),
                     ("Delta_t_diag", 1.e6), ("Ndiag", 2000000000), ("Delta_t_mom", 1.e6 if a.bench else 10.), ("mom_nx", 256)): k(n, v)
    else:
      for n, v in (("nx", nx), ("ny", ny), ("Delta_y", 1.), ("dt", dt), ("t_end", tend + .01*dt), ("NpicX", px), ("NpicY", py),
                 ("density_x", 1.), ("density_y", 1.), ("temperature_x", f"1.0+{a.dT:.6f}*sin(x1*{2*math.pi/nx:.12e})"),
                 ("ptx", 1.), ("pty", 1.), ("ptz", 1.), ("px0", 0.), ("py0", 0.), ("pz0", 0.), ("counter_stream", ".false."),
                 ("e0", 0.), ("modes", 1), ("ax", 1.5), ("ay", 1.5), ("Te_keV", a.Te), ("Ti_Te", 1.),
                 ("omega_pe_MKS", f"{wp:.6e}"), ("moving_ions", ".false."), ("Delta_t_diag", 1.e6),
                 ("Delta_t_mom", 1.e6 if a.bench else 10.), ("mom_nx", 256)): k(n, v)
elif not las:
    nx, dt = a.nx or 512, .1
    tend = a.tend or 5000.
    if a.bench: tend = a.bench*dt
    e0 = a0/vt*a.omega0
    head = f"""Langdon distribution, upic-es-gpu: {a.gpus} GPUs, {nx} x {ny} cells, {nx*ny*ppc/1e6:.0f} M electrons
v_osc/v_te = {a0/vt:.3f}, Z v_osc^2/v_te^2 = {a.Z*(a0/vt)**2:.2f}; unit of length = lambda_De, of time = 1/omega_pe"""
    for n, v in (("nx", nx), ("ny", ny), ("Delta_y", 1.), ("dt", dt), ("t_end", tend + .01*dt), ("NpicX", px), ("NpicY", py),
                 ("density_x", 1.), ("density_y", 1.), ("ptx", 1.), ("pty", 1.), ("ptz", 1.), ("px0", f"{-e0/a.omega0:.6f}"),
                 ("py0", 0.), ("pz0", 0.), ("counter_stream", ".false."), ("e0", f"{e0:.6f}"), ("modes", 0),
                 ("omega0", a.omega0), ("w0", 0.), ("ax", 1.5), ("ay", 1.5), ("Te_keV", a.Te), ("Ti_Te", 1.),
                 ("omega_pe_MKS", f"{wp:.6e}"), ("moving_ions", ".true." if a.mobile else ".false."),
                 ("Delta_t_diag", 1.e6), ("Delta_t_fv", 1.e6 if a.bench else 10.)): k(n, v)
else:
# x: absorbing layer, antenna, vacuum | ramp 10 | slab | ramp 10 | vacuum, layer
    dx, vac, ramp = .1, 40., 10.
    lx = 2*vac + 2*ramp + a.slab
    nx = a.nx or smooth(lx/dx)
    dx = lx/nx
    frac = (a.slab + ramp)/lx                          # box-averaged / slab density
    r = math.sqrt(frac)                                # omega_p(box average)/omega_p(slab)
    dy = 2*dx
    dt = .9*2/math.pi/math.sqrt(1/dx**2 + 1/dy**2)
    tend = a.tend or 1.35*lx + 60.
    if a.bench: tend = a.bench*dt
    x1, x2 = vac, vac + 2*ramp + a.slab
    vg = math.sqrt(1 - 1/a.omega0**2)
    nu = a.lnL*a.Z/(4*math.pi*a.ne*(2.99792458e10/wp)**3)/vt**3*math.sqrt(2/math.pi)/3
    kap = nu/a.omega0**2/vg
    head = f"""Laser absorption, upic-emma-gpu: {a.gpus} GPUs, {nx} x {ny} cells, {nx*ny*ppc/1e6:.0f} M electrons and as many ions
slab {a.slab:g} c/omega_pe at n_e = {a.ne:.3g} cm^-3 = n_c/{a.omega0**2:g}, nu_ei/omega_pe = {nu:.4e}
expected intensity loss: kappa = {kap:.4e} omega_pe/c, {100*(1-math.exp(-kap*(a.slab+ramp))):.1f} % in the slab
units of the deck: c/omega_p and 1/omega_p of the BOX-AVERAGED density, omega_p = {r:.6f} omega_pe(slab)"""
    X = lambda q: f"{q*r:.6f}"
    dens = f"max(0.0,min(1.0,min((x1-{X(x1)})/{X(ramp)},({X(x2)}-x1)/{X(ramp)})))"
    for n, v in (("units", "EM"), ("param", 1.), ("FDTD", 0), ("cfl", .9), ("nx", nx), ("ny", ny), ("Delta_x", f"{dx*r:.8f}"),
                 ("Delta_y", f"{dy*r:.8f}"), ("t_end", X(tend + .01*dt)), ("NpicX", px), ("NpicY", py),
                 ("density_x", dens), ("density_y", 1.), ("ptx", f"{vt:.6f}"), ("pty", f"{vt:.6f}"), ("ptz", f"{vt:.6f}"),
                 ("px0", 0.), ("py0", 0.), ("pz0", 0.), ("ax", f"{dx*r:.6f}"), ("ay", f"{dx*r:.6f}"), ("x_collide", "1.e9"),
                 ("laserpulse", ".true."), ("propdir", 1), ("theta", 0.), ("polardir", 0.), ("shape", 0), ("tlaunch", 0.),
                 ("t_rise", X(50.)), ("FWHMt", X(10*lx)), ("FWHMs", 1.), ("xfocal", 0.), ("yfocal", 0.),
                 ("omega0", f"{a.omega0/r:.6f}"), ("a0", a0), ("BCx", 2), ("BCy", 1), ("PML_scheme", 0),
                 ("L_PML", f"{round(8/dx)*dx*r:.8f}"), ("n_cond_PML", 3.5), ("omega_pe_MKS", f"{wp*r:.6e}"), ("moving_ions", ".true."),
                 ("Delta_t_diag", 1.e6 if a.bench else X(.25*lx)), ("Ndiag", 2000000000),
                 ("Delta_t_fv", 1.e6 if a.bench else X(.25*lx))): k(n, v)
for n, v in (("N_threads", 1), ("relativistic", ".true."), ("plasma", ".true."), ("den_me", 1.), ("atomic_weight", a.A),
             ("atomic_number", a.Z), ("ionization_state", a.Z), ("collisions", ".false." if a.no_collisions else ".true."),
             ("coulomb_log", a.lnL), ("fast_load", ".true."), ("field_dumps", ".false."), ("lineouts", ".true."), ("ncoll", max(1, int(.2/dt + .01)) if em else 1), ("phase_space", ".false."), ("tile_density", 1.5)): k(n, v)
if a.heat_flux > 0. and not a.bench:
    L = [s for s in L if not s.startswith("#Delta_t_diag ")]
    k("Delta_t_diag", X(a.heat_flux) if las else a.heat_flux); k("heat_flux", ".true."); k("nmom", 10)
print("\n".join("# " + s for s in head.splitlines()) + "\n# written by make_decks.py " + " ".join(sys.argv[1:]) + "\n#\n" + "\n".join(L))
