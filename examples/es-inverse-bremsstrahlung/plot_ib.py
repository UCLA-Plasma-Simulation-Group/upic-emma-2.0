#!/usr/bin/env python3
"""Flat-topped (Langdon) distribution from an upic-es run.
usage: python3 plot_ib.py run_folder [output.png] [collisionless_folder]
Reads results/fv_ele.dat and input_deck, fits f ~ exp(-(v/vm)^m) and compares
with a direct solution of Langdon's Fokker-Planck equation.
Needs numpy, scipy, matplotlib."""
import sys, os
import numpy as np
from scipy.special import gamma
from scipy.optimize import brentq
from scipy.linalg import solve_banded
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

# --- reference without particles: Langdon's equation (PRL 44, 575, 1980)
# df/dt = (Z G v0^2/6) v^-2 d/dv( v^-1 df/dv ) + C_ee(f),  G = lnL/(4 pi n_e dx^3)
def solve(Z=13., v0=1.3563/3, G=6.6/(4*np.pi*410.83), tend=7000., ee=1., dt=2., n=500, vmax=12.):
    """returns t, T, <v^4>/<v^2>^2 and f at each output; ee scales C_ee"""
    e = np.linspace(0, vmax, n+1); v = .5*(e[1:]+e[:-1]); d = e[1]
    vol = 4*np.pi*(e[1:]**3-e[:-1]**3)/3
    f = np.exp(-v*v/2); f /= (f*vol).sum()
    ei = e[1:-1]; out = []
    for k in range(int(round(tend/dt))+1):
        v2 = (f*vol*v*v).sum()
        out.append((k*dt, v2/3, (f*vol*v**4).sum()/v2**2, f.copy()))
        q = f*vol
        I0 = np.cumsum(q)[:-1]; I2 = np.cumsum(q*v*v)[:-1]
        J = (q/v)[::-1].cumsum()[::-1][1:]
        a = ee*G*I0                                   # drag : flux = a f + b df/dv
        b = ee*G/3*(I2/ei + ei**2*J) + Z*G*v0*v0/6/ei
        c = 4*np.pi*dt
        lo = c*(-a/2 + b/d); up = c*(a/2 + b/d)       # flux = up*f[i+1] - lo*f[i]
        M = np.zeros((3, n)); M[1] = vol
        M[1,:-1] += lo; M[0,1:] = -up; M[1,1:] += up; M[2,:-1] = -lo
        f = solve_banded((1,1), M, vol*f)
    return np.array([o[0] for o in out]), np.array([o[1] for o in out]), np.array([o[2] for o in out]), v, [o[3] for o in out]

if len(sys.argv) < 2: sys.exit(__doc__)
run = sys.argv[1]
out = sys.argv[2] if len(sys.argv) > 2 else "ib_distribution.png"
off = sys.argv[3] if len(sys.argv) > 3 else None
deck = {}
for l in open(os.path.join(run, "input_deck")):
    w = l.split()
    if len(w) > 1 and l[0] == "#" and len(w[0]) > 1: deck[w[0][1:]] = w[1]
Z, w0, e0 = (float(deck[k]) for k in ("ionization_state", "omega0", "e0"))
vosc, T0 = e0 / w0, float(deck["Te_keV"]) / float(deck["ptx"])**2

def load(d):
    a = np.loadtxt(os.path.join(d, "results/fv_ele.dat"))
    return a[:, 0], a[:, 4:7].mean(1), a[:, 4:7], a[:, 7], a[0, 8], a[:, 9:]
t, T, Tc, w4, vmax, h = load(run)

trapz = getattr(np, 'trapezoid', None) or np.trapz
def kurt(m): return gamma(7/m) * gamma(3/m) / gamma(5/m)**2      # <v^4>/<v^2>^2
def m_of(K): return brentq(lambda m: kurt(m) - K, 1.2, 12)
def sg(x, m):                                                    # vt = 1, 3D norm 1
    vm = np.sqrt(3 * gamma(3/m) / gamma(5/m))
    return m / (4*np.pi*vm**3*gamma(3/m)) * np.exp(-(x/vm)**m)
def matte(T): a = Z*vosc**2/T; return 2 + 3/(1 + 1.66/a**0.724)

dxm = np.sqrt(T0/510.99895)*2.99792458e8/float(deck["omega_pe_MKS"])
ne = float(deck["omega_pe_MKS"])**2*8.8541878e-12*9.1093837e-31/1.60217663e-19**2
tf, Tf, Kf, vf, ff = solve(Z, vosc, float(deck["coulomb_log"])/(4*np.pi*ne*dxm**3), t[-1])
W = max(1, int(round(200/(t[1]-t[0]))))
nb = len(t)//W
if nb < 1: sys.exit('run too short: needs at least 200/omega_pe of output')
B = lambda q: q[:nb*W].reshape(nb, W).mean(1)
tb, Tb = B(t), B(T)
Kw = (w4/(9*T**2))[:nb*W].reshape(nb, W)
mb = np.array([m_of(k) for k in Kw.mean(1)])

ed = np.linspace(0, vmax, h.shape[1]+1)
xb = np.linspace(0, 5.5, 45); xc = .5*(xb[1:]+xb[:-1])
def fscaled(i):
    """f(v/vt) of window i, each output scaled by its own vt"""
    s = slice(i*W, (i+1)*W); tot = np.zeros(len(xc)); n = 0
    for hh, TT in zip(h[s], T[s]):
        c = np.concatenate([[0], np.cumsum(hh)])
        # exact counts at bin edges, interpolated in v^3 (uniform f inside a bin)
        tot += np.diff(np.interp((xb*np.sqrt(TT))**3, ed**3, c)); n += hh.sum()
    return tot/n/(4*np.pi/3*np.diff(xb**3))

I = range(nb-min(5, nb), nb)                                     # last 1000/omega_pe
f = np.mean([fscaled(k) for k in I], 0); mK = m_of(np.mean([Kw[k].mean() for k in I]))
Tk = Tb[I].mean(); t1, t2 = t[I[0]*W], t[(I[-1]+1)*W-1]
jf = int(np.argmin(abs(tf-.5*(t1+t2)))); mf = m_of(Kf[jf])
xf, fr = vf/np.sqrt(Tf[jf]), ff[jf]*Tf[jf]**1.5
g = np.linspace(1.5, 6, 901); ok = (f > 0) & (xc < 4)
wt = 4*np.pi*xc**2                                            # Poisson weights ~ counts
bn = lambda m: np.array([trapz(sg(np.linspace(a,b,9),m)*np.linspace(a,b,9)**2,
     np.linspace(a,b,9))*3/(b**3-a**3) for a,b in zip(xb[:-1],xb[1:])])
mfit = g[np.argmin([np.sum((wt*(f-bn(m))**2/np.maximum(f,1e-6))[ok]) for m in g])]
print(f"window t = {t1:.0f}-{t2:.0f}: T = {Tk*T0:.3f} keV, alpha = {Z*vosc**2/Tk:.2f}")
print(f"  m from <v^4>: {mK:.3f}; least-squares fit of f(v): {mfit:.3f}; Fokker-Planck: {mf:.3f}; Matte: {matte(Tk):.3f}")
print(f"  T Fokker-Planck {Tf[jf]*T0:.3f} keV; f(0)/Maxw. Fokker-Planck {fr[0]/sg(0,2.):.3f}")
print(f"  f(0)/Maxwellian(0): {f[0]/sg(0,2.):.3f} (super-Gaussian {sg(0,mfit)/sg(0,2.):.3f})")
print(f"  anisotropy Tx/Tperp: {np.mean([Tc[k*W:(k+1)*W,0].mean()/Tc[k*W:(k+1)*W,1:].mean() for k in I]):.4f}")
print("  t      T/keV   alpha   m     F-P   Matte")
for k in range(0, nb, max(1, nb//12)):
    print(f"  {tb[k]:6.0f} {Tb[k]*T0:.3f}  {Z*vosc**2/Tb[k]:.2f}  {mb[k]:.2f}  {m_of(np.interp(tb[k],tf,Kf)):.2f}  {matte(Tb[k]):.2f}")

plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "legend.fontsize": 8, "axes.titlesize": 9,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False})
C, G, A = "#0B5FA5", "#6B6B6B", "#C2410C"
fig, ax = plt.subplots(1, 3, figsize=(10, 3.6))
fig.subplots_adjust(left=.065, right=.985, top=.9, bottom=.25, wspace=.27)
x = np.linspace(0, 5.5, 400); n = sg(0, 2.)
for a in ax[:2]:
    X = (lambda v: v) if a is ax[0] else (lambda v: v**2)
    a.plot(X(x), sg(x, 2.)/n, "--", color=G, lw=1.4, label="Maxwellian, same temperature")
    a.plot(X(xf), fr/n, "-", color=A, lw=1.6, label="Fokker-Planck (no particles)")
    a.plot(X(xc), np.where(f > 0, f, np.nan)/n, "o", ms=3.6, mfc="white", mec=C, mew=1.1, label="upic-es electrons")
ax[0].set(xlim=(0, 4), ylim=(0, 1.08), xlabel="speed v / v$_{te}$(t)", ylabel="f(v) / Maxwellian f(0)", title="Flat top at low speed")
ax[1].set(yscale="log", xlim=(0, 20), ylim=(1e-5, 2), xlabel="(v / v$_{te}$)$^2$", title="Depleted tail")
ax[2].plot(tb, mb, "o", ms=3.6, mfc="white", mec=C, mew=1.1, label="_")
ax[2].plot(tf, [m_of(k) for k in Kf], "-", color=A, lw=1.6)
ax[2].plot(tb, matte(Tb), ":", color="k", lw=1.6, label="Matte formula at current T$_e$")
ax[2].axhline(2, color=G, ls="--", lw=1.4)
if off:
    to, To, _, w4o, _, _ = load(off); no = len(to)//W
    Ko = (w4o/(9*To**2))[:no*W].reshape(no, W).mean(1)
    ax[2].plot(to[:no*W].reshape(no, W).mean(1), [m_of(k) for k in Ko], "s", ms=3.2, color=G, label="collisions off")
    print(f"collisions off: T {To[0]*T0:.4f} -> {To[-1]*T0:.4f} keV, m at end {m_of(Ko[-1]):.3f}")
ax[2].axvspan(t1, t2, color="#0B5FA5", alpha=.1, lw=0, label="time averaged at left")
ax[2].set(ylim=(1.8, 4.6), xlim=(0, None), xlabel="time (1/$\\omega_{pe}$)", ylabel="exponent m", title="Exponent in f ~ exp[$-$(v/v$_m$)$^m$]")
ax[2].legend(loc="upper left")
fig.legend(*ax[0].get_legend_handles_labels(), loc="lower center", ncol=3)
fig.savefig(out, dpi=250)
print("wrote", out)
