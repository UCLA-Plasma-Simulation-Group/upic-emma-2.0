#!/usr/bin/env python3
"""Write the input deck of a filamentation run with adiabatic electrons.

Physical inputs (defaults: the filamentation example):
  --lambda0   laser wavelength in micron                    0.353
  --ne        plasma density in units of n_c                0.1
  --Te, --Ti  electron and ion temperature in keV           2.0, 1.0
  --A, --Z    ion mass number and charge                    1, 1
  --w0        beam waist (1/e^2 intensity radius) in lambda0 20
  --a0        normalized vector potential at focus          0.1
  --zR        box length in Rayleigh lengths                2
  --width     box width in w0                               4
  --t_ps      run time in ps                                10
  --ppl_x, --ppl_y  cells per laser wavelength in x, y      16, 8
  --ppc       ions per cell (NpicX*NpicY = ppc)             16
  --dump_ps   time between dumps in ps                      0.25
  --polardir  0 = E along z (s), 1 = E along y (p)          0
  --poisson   full nonlinear Poisson instead of quasi-neutral
  --plane     plane wave (uniform in y) instead of a Gaussian beam
  --bcx       field boundary in x: 2 = one-way absorbing layers (default),
              0 = PML (leaks for some dx and L_PML: see README)
  --Lx_um, --Ly_um  box length and width in micron (override --zR and
              --width; needed with --plane)

Layout along x (in lambda0): PML (4) | antenna | vacuum | ramp (20) |
uniform plasma | ramp (20) | vacuum | PML (4), plasma from 10 lambda0 to
Lx - 10 lambda0; the beam is focused at the centre of the box.
Periodic in y.  UPIC-EMMA normalizes to the box-averaged density, so the
script computes the code units (c/omega_p and 1/omega_p of that average)
and prints the conversions.

Usage:  python3 make_deck.py [options] > input_deck_filamentation
"""
import argparse
import math
import sys

ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
ap.add_argument('--lambda0', type=float, default=0.353)
ap.add_argument('--ne', type=float, default=0.1)
ap.add_argument('--Te', type=float, default=2.0)
ap.add_argument('--Ti', type=float, default=1.0)
ap.add_argument('--A', type=float, default=1.0)
ap.add_argument('--Z', type=float, default=1.0)
ap.add_argument('--w0', type=float, default=20.0)
ap.add_argument('--a0', type=float, default=0.1)
ap.add_argument('--zR', type=float, default=2.0)
ap.add_argument('--width', type=float, default=4.0)
ap.add_argument('--t_ps', type=float, default=10.0)
ap.add_argument('--ppl_x', type=int, default=16)
ap.add_argument('--ppl_y', type=int, default=8)
ap.add_argument('--ppc', type=int, default=16)
ap.add_argument('--dump_ps', type=float, default=0.25)
ap.add_argument('--polardir', type=float, default=0.0)
ap.add_argument('--threads', type=int, default=4)
ap.add_argument('--poisson', action='store_true')
ap.add_argument('--plane', action='store_true')
ap.add_argument('--bcx', type=int, default=2, choices=[0, 2])
ap.add_argument('--Lx_um', type=float, default=0.0)
ap.add_argument('--Ly_um', type=float, default=0.0)
a = ap.parse_args()


def good(n):
    """Smallest even n' >= n with prime factors 2, 3, 5, 7 only (fast FFTW)."""
    n = max(2, int(math.ceil(n)))
    while True:
        if n % 2 == 0:
            m = n
            for p in (2, 3, 5, 7):
                while m % p == 0:
                    m //= p
            if m == 1:
                return n
        n += 1


c = 2.99792458e8
mc2 = 510.99895
# geometry in units of lambda0
zR = math.pi * a.w0**2                    # vacuum Rayleigh length / lambda0
if a.plane and (a.Lx_um <= 0 or a.Ly_um <= 0):
    sys.exit('--plane needs --Lx_um and --Ly_um')
nx = good((a.Lx_um / a.lambda0 if a.Lx_um > 0 else a.zR * zR) * a.ppl_x)
ny = good((a.Ly_um / a.lambda0 if a.Ly_um > 0 else a.width * a.w0) * a.ppl_y)
Lx = nx / a.ppl_x
Ly = ny / a.ppl_y
lpml, gap, ramp = 4.0, 10.0, 20.0
x1, x2, x3, x4 = gap, gap + ramp, Lx - gap - ramp, Lx - gap
fill = ((x3 - x2) + ramp) / Lx            # box-averaged density / plasma density
# code units: omega_p of the box-averaged density
w0n = math.sqrt(1.0 / (a.ne * fill))      # omega0 / omega_p,avg  (n_pl = 1/fill)
lam = 2 * math.pi / w0n                   # lambda0 in c/omega_p,avg
omega_L = 2 * math.pi * c / (a.lambda0 * 1e-6)
omega_p = omega_L / w0n                   # omega_p,avg in 1/s
tunit = 1.0 / omega_p
dx, dy = lam / a.ppl_x, lam / a.ppl_y
npy = max(d for d in range(1, int(math.sqrt(a.ppc)) + 1) if a.ppc % d == 0)
npx = a.ppc // npy
t_end = a.t_ps * 1e-12 / tunit
dump = a.dump_ps * 1e-12 / tunit
t_rise = 0.1e-12 / tunit
FWHMs = a.w0 * math.sqrt(2 * math.log(2)) * lam   # intensity FWHM
Te, Ti = a.Te / mc2, a.Ti / mc2
lDe = math.sqrt(Te / (1.0 / fill))       # Debye length in the plasma, c/omega_p,avg
# power and critical powers
I = 1.37e18 * a.a0**2 / a.lambda0**2      # W/cm^2 (linear polarization)
P = I * math.pi * (a.w0 * a.lambda0 * 1e-4)**2 / 2
Pc_rel = 17e9 / a.ne
Pc_pond = 34e6 * a.Te / a.ne               # ponderomotive self-focusing (Max et al.)
dens = (f'max(0.0,min(1.0,min((x1-{x1*lam:.6f})/{ramp*lam:.6f},'
        f'({x4*lam:.6f}-x1)/{ramp*lam:.6f})))')
if a.plane:
    laser_text = (f"# Laser: lambda0 = {a.lambda0} micron, a0 = {a.a0} ({'E along z' if a.polardir == 0 else 'E along y'}),\n"
                  f"#   I = {I:.3g} W/cm^2, plane wave (uniform in y), flat-topped, rise time 0.1 ps.\n"
                  f"#   Breakup (filamentation, forward and backward SBS) grows from the ion noise.")
    box_text = ''
else:
    laser_text = (f"# Laser: lambda0 = {a.lambda0} micron, a0 = {a.a0} at focus ({'E along z' if a.polardir == 0 else 'E along y'}),\n"
                  f"#   I = {I:.3g} W/cm^2, Gaussian beam w0 = {a.w0:g} lambda0 = {a.w0*a.lambda0:.2f} micron\n"
                  f"#   (1/e^2 intensity radius; intensity FWHM {a.w0*math.sqrt(2*math.log(2)):.2f} lambda0),\n"
                  f"#   Rayleigh length zR = pi w0^2/lambda0 = {zR:.1f} lambda0 = {zR*a.lambda0:.0f} micron,\n"
                  f"#   focused at the centre of the box; flat-topped, rise time 0.1 ps.\n"
                  f"#   Power P = {P/1e9:.3g} GW; P/P_c(relativistic) = {P/Pc_rel:.2f},\n"
                  f"#   P/P_c(ponderomotive, 34 MW Te[keV] nc/ne) = {P/Pc_pond:.0f}.")
    box_text = f' = {Lx/zR:.3f} zR x {Ly/a.w0:.2f} w0'
deck = f'''#######################################################################
##                                                                   ##
##   UPIC-EMMA EXAMPLE : {'PLANE-WAVE BREAKUP' if a.plane else 'FILAMENTATION'}, ADIABATIC ELECTRONS{'     ' if a.plane else '          '}##
##                                                                   ##
#######################################################################
#
# Written by make_deck.py {' '.join(sys.argv[1:])}
#
{laser_text}
# Plasma: n_e = {a.ne} n_c, Te = {a.Te} keV, Ti = {a.Ti} keV, A = {a.A:g}, Z = {a.Z:g};
#   lambda_De = {lDe/lam:.4f} lambda0 = {lDe/dx:.2f} dx.
# Box: {Lx:g} x {Ly:g} lambda0 = {Lx*a.lambda0:.1f} x {Ly*a.lambda0:.1f} micron{box_text};
#   nx x ny = {nx} x {ny} cells, dx = lambda0/{a.ppl_x}, dy = lambda0/{a.ppl_y};
#   x (lambda0): {'absorber' if a.bcx == 2 else 'PML'} 0-{lpml:g} | antenna | vacuum | ramp {x1:g}-{x2:g} |
#   plasma | ramp {x3:g}-{x4:g} | vacuum | {'absorber' if a.bcx == 2 else 'PML'} {Lx-lpml:g}-{Lx:g}; periodic in y.
#   {a.ppc} ions per cell: {nx*ny*a.ppc/1e6:.0f} million ions.
# Run: {a.t_ps} ps = {t_end:.1f} code time units (dumps every {a.dump_ps} ps).
#
# Code units (EM units of UPIC-EMMA, box-averaged density n_avg =
# {fill:.5f} n_plasma): length c/omega_p = {c/omega_p*1e6:.5f} micron, time
# 1/omega_p = {tunit*1e15:.4f} fs, omega0 = {w0n:.5f} omega_p, lambda0 = {lam:.5f}.
#
# Electrons: Boltzmann fluid (#adiabatic_electrons), {'nonlinear Poisson' if a.poisson else 'quasi-neutral (lambda_De < dx; use --poisson for the'}
# {'' if a.poisson else ' full Poisson solve, needed for SBS: 2 k0 lambda_De = %.2f)' % (2*2*math.pi*lDe/lam)}
# #ptx sets the ION temperature (Ti = ptx^2 m_e c^2).
#
# Only lines of the form "#keyword value" are read.
#
#N_threads {a.threads}
#FDTD 0
#cfl 0.9
#relativistic .true.
#moving_ions .true.
#laserpulse .true.
#plasma .true.
#units EM
#param 1.
#den_me 1.0
#nx {nx}
#ny {ny}
#Delta_x {dx:.8f}
#Delta_y {dy:.8f}
#t_end {t_end:.3f}
#Delta_t_diag {dump:.3f}
#
# plasma
#atomic_weight {a.A:g}
#atomic_number {a.Z:g}
#ionization_state {a.Z:g}
#NpicX {npx}.
#NpicY {npy}.
#ptx {math.sqrt(Ti):.6f}
#pty {math.sqrt(Ti):.6f}
#ptz {math.sqrt(Ti):.6f}
#px0 0.
#py0 0.
#pz0 0.
#x_collide 1.e9
#density_x {dens}
#density_y 1.0
#ax 0.0
#ay 0.0
#adiabatic_electrons .true.
#Te_keV {a.Te}
#quasineutral {'.false.' if a.poisson else '.true.'}
#
# laser: {'plane wave (#shape 0)' if a.plane else 'Gaussian beam (#shape 1)'}, flat top of rise time #t_rise
#propdir 1
#theta 0.
#polardir {a.polardir:g}
#shape {0 if a.plane else 1}
#tlaunch 0.
#FWHMt {2.0*t_end:.3f}
#t_rise {t_rise:.3f}
#FWHMs {FWHMs:.6f}
#xfocal {0.5*Lx*lam:.6f}
#yfocal {0.5*Ly*lam:.6f}
#omega0 {w0n:.6f}
#a0 {a.a0}
#
# boundaries in x: {'one-way absorbing layers of width #L_PML (#BCx 2)' if a.bcx == 2 else 'PML (#BCx 0)'}; periodic in y
#BCx {a.bcx}
#BCy 1
#PML_scheme 0
#L_PML {lpml*a.ppl_x*dx:.8f}
#n_cond_PML 3.5
#
#phase_space .false.
#tile_density 1.5
end
'''
sys.stdout.write(deck)
sys.stderr.write(f'nx x ny = {nx} x {ny}, {nx*ny*a.ppc/1e6:.0f} M ions, t_end = {t_end:.1f}, '
                 f'omega0 = {w0n:.5f}, P/Pc_pond = {P/Pc_pond:.0f}\n')
