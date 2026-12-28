#!/usr/bin/env python3
"""Checks a run made with make_decks.py against theory.  Needs numpy, scipy.
  check_run.py RUN_FOLDER [collisionless laser run]     (folder or .tar.gz)
On Polaris:  module use /soft/modulefiles; module load conda; conda activate base"""
import sys, os, re, math, tarfile, tempfile
import numpy as np

def folder(p):
    if os.path.isdir(p): return p
    d = tempfile.mkdtemp()
    with tarfile.open(p) as t:
        for m in t.getmembers():
            if m.isfile() and not m.name.startswith("/") and ".." not in m.name: t.extract(m, d)
    for r, _, f in os.walk(d):
        if "input_deck" in f: return r
    sys.exit("no input_deck in " + p)
def deck(d):
    q = {}
    for l in open(d + "/input_deck"):
        w = l.split()
        if len(w) > 1 and l[0] == "#" and len(w[0]) > 1: q[w[0][1:]] = w[1]
    return q
bad = 0
def verdict(name, v, ref, tol, unit=""):
    global bad
    ok = abs(v - ref) <= tol*abs(ref); bad += not ok
    print(f"{'PASS' if ok else 'FAIL'}  {name}: {v:.4g}{unit}, expected {ref:.4g}{unit} (within {100*tol:.0f} %)")
def nu_ei(q):
    """Braginskii 1/tau_ei in units of omega_pe, of the deck's unit density"""
    wp, Te = float(q["omega_pe_MKS"]), q.get("Te_keV")
    vt = math.sqrt(float(Te)/510.99895) if Te else float(q["ptx"])
    n = wp**2*8.8541878e-12*9.1093837e-31/1.60217663e-19**2
    g = float(q["coulomb_log"])/(4*math.pi*n*(vt*2.99792458e8/wp)**3)
    return g*float(q["ionization_state"])*math.sqrt(2/math.pi)/3, g

def timing(d):
    f = [x for x in os.listdir(d) if x.endswith(".log")]
    if not f: return
    s = open(os.path.join(d, f[0]), errors="replace").read()
    for key in ("total loop time", "total and additional time", "Push Time", "Deposit Time", "Sort Time", "Collision Time"):
        m = re.findall(key + r".*=\s*(.*)", s)
        if m: print(f"      {key}: {m[-1].strip()}")
    if "overflow" in s or "failed" in s.lower(): print("  !!  the log reports an error"); globals()["bad"] = bad + 1

def fp(Z, v0, G, tend, dt=2., n=500, vmax=12.):
    """Langdon's equation with isotropic e-e collisions; returns t, T, <v^4>/<v^2>^2"""
    from scipy.linalg import solve_banded
    e = np.linspace(0, vmax, n+1); v = .5*(e[1:]+e[:-1]); h = e[1]; vol = 4*np.pi*(e[1:]**3-e[:-1]**3)/3
    f = np.exp(-v*v/2); f /= (f*vol).sum(); ei = e[1:-1]; o = []
    for k in range(int(round(tend/dt))+1):
        q = f*vol; v2 = (q*v*v).sum(); o.append((k*dt, v2/3, (q*v**4).sum()/v2**2))
        a = G*np.cumsum(q)[:-1]
        b = G/3*(np.cumsum(q*v*v)[:-1]/ei + ei**2*(q/v)[::-1].cumsum()[::-1][1:]) + Z*G*v0*v0/6/ei
        c = 4*np.pi*dt; lo, up = c*(-a/2+b/h), c*(a/2+b/h)
        M = np.zeros((3, n)); M[1] = vol; M[1,:-1] += lo; M[0,1:] = -up; M[1,1:] += up; M[2,:-1] = -lo
        f = solve_banded((1,1), M, vol*f)
    return np.array(o).T
def m_of(K):
    from scipy.special import gamma; from scipy.optimize import brentq
    return brentq(lambda m: gamma(7/m)*gamma(3/m)/gamma(5/m)**2 - K, 1.2, 12)

def langdon(d, q):
    a = np.loadtxt(d + "/results/fv_ele.dat"); t, T, w4 = a[:,0], a[:,4:7].mean(1), a[:,7]
    nu, G = nu_ei(q); s = t > t[-1] - 500
    r = fp(float(q["ionization_state"]), float(q["e0"])/float(q["omega0"]), G, t[-1])
    print(f"      t = {t[s][0]:.0f} to {t[-1]:.0f}, {a[-1,9:].sum():.4g} electrons in the histogram")
    verdict("T_e/T_e(0)", T[s].mean(), np.interp(t[s], r[0], r[1]).mean(), .02)
    verdict("super-Gaussian exponent m", m_of((w4/(9*T*T))[s].mean()), m_of(np.interp(t[s], r[0], r[2]).mean()), .06)

def lineout(d, q):
    a = np.fromfile(d + "/results/lineouts.bin"); nx = int(a[1]); a = a.reshape(-1, 4+6*nx)
    return a[-1,0], a[-1,2], a[-1,4+2*nx:4+3*nx]          # time, dx, E3 of the last output
def envelope(dx, E, k, i0, i1):
    """ln(amplitude) of E ~ A exp(i k x) in windows of 4 wavelengths; returns x, ln A"""
    n = int(round(4*2*math.pi/k/dx)); X, Y = [], []
    for i in range(i0, i1-n, n//2):
        x = dx*np.arange(i, i+n); M = np.c_[np.cos(k*x), np.sin(k*x)]
        X.append(x.mean()); Y.append(.5*math.log((np.linalg.lstsq(M, E[i:i+n], rcond=None)[0]**2).sum()))
    return np.array(X), np.array(Y)
def laser(d, q, ref=None):
    x = re.search(r"\(x1-([\d.]+)\)/([\d.]+),\(([\d.]+)-x1\)", q["density_x"]); x1, rmp, x2 = map(float, x.groups())
    L = x2 - x1 - rmp; dx0, nx = float(q["Delta_x"]), int(q["nx"]); ns = nx*dx0/L    # slab density / box average
    w0 = float(q["omega0"]); eta = math.sqrt(1 - ns/w0**2); k = w0*eta
    nu, _ = nu_ei(q); kap = nu*ns*ns/w0**2/eta                                        # nu ~ n
    def slope(dd):
        t, dx, E = lineout(dd, q); X, Y = envelope(dx, E, k, int((x1+1.5*rmp)/dx), int((x2-1.5*rmp)/dx))
        c, cov = np.polyfit(X, Y, 1, cov=True); return -2*c[0], 2*math.sqrt(cov[0,0]), t
    K, e, t = slope(d); print(f"      t = {t:.0f} (box units), kappa = {K:.4e} +- {e:.1e} omega_p/c, theory {kap:.4e}")
    if ref:
        K0, e0, _ = slope(ref); print(f"      collisions off: kappa = {K0:.2e} +- {e0:.1e}"); K -= K0
    if q["collisions"].lower().startswith(".f"): return print("      collisions are off: kappa should be close to 0")
    verdict("absorption coefficient", K/kap, 1., .12)

def spitzer(d, q):
    a = np.fromfile(d + "/results/moments_x.bin"); nb, Lx = int(a[1]), a[2]; a = a[4:]
    a = a[:len(a)//(1+8*nb)*(1+8*nb)].reshape(-1, 1+8*nb); t = a[:,0]; s = a[:,1:].reshape(len(t), nb, 8)
    em = q.get("units") == "EM"
    if em:                                       # velocities in c, lengths in c/omega_pe: to v_te and lambda_De
        vt = float(q["ptx"]); Lx /= vt; s = s/vt**np.array([0, 1, 1, 1, 2, 2, 2, 3])
    n = s[:,:,0]; u, P, E, Q = s[:,:,1]/n, s[:,:,4]/n, s[:,:,4:7].sum(2)/n, s[:,:,7]/n
    qx = .5*(Q - u*E - 2*u*P + 2*u**3)*n/n.mean(); T = (E - (s[:,:,1:4]/n[:,:,None]).__pow__(2).sum(2))/3
    x = (np.arange(nb)+.5)/nb*2*np.pi; k = 2*math.pi/Lx
    dT, q1, T0 = 2*(T*np.sin(x)).mean(1), 2*(qx*np.cos(x)).mean(1), T.mean(1)
    nu, _ = nu_ei(q); kl = k/nu; w = t > max(.4*t[-1], 1500. if kl < .03 else 600.)
    if w.sum() < 10: sys.exit("run too short")
    a2 = 1 + 15/32*(dT/T0)**2                                                         # T**2.5 averaged over the sine
    kt = -q1*nu/(k*dT*T0**2.5*a2)                                                        # q = -kappa n T tau dT/dx
    blk = np.array_split(kt[w], 8); err = np.std([b.mean() for b in blk])/math.sqrt(8)
    c = np.polyfit(t[w], np.log(dT[w]), 1)[0]; ke = -1.5*c*nu/k**2/(T0**2.5*a2)[w].mean()
    print(f"      k lambda_mfp = {kl:.4f}, average over t = {t[w][0]:.0f} to {t[-1]:.0f}, {s[0,:,0].sum():.4g} electrons")
    print(f"      kappa from the heat flux: {kt[w].mean():.3f} +- {err:.3f}; from the decay of dT: {ke:.3f}; dT = {dT[0]:.4f} -> {dT[-1]:.4f}")
    print(f"      mean temperature drift: {100*(T0[-1]/T0[0]-1):+.3f} %")
    if q["ionization_state"] in ("1", "1.0"):
# local value 3.20 and 2.91 at k lambda = 0.06 are the project's OSHUN and upic-es results
        verdict("kappa", kt[w].mean(), 3.20/(1 + (2.95*kl)**(4/3)), .05)

d = folder(sys.argv[1]) if len(sys.argv) > 1 else sys.exit(__doc__)
q = deck(d); h = open(d + "/input_deck").read(400).splitlines(); print(h[0][2:] if len(h) else "")
timing(d)
if float(q.get("Delta_t_fv", q.get("Delta_t_mom", 0))) > 1e5: print("      timing run: no physics check")
elif "temperature_x" in q: spitzer(d, q)
elif q.get("units") == "EM": laser(d, q, folder(sys.argv[2]) if len(sys.argv) > 2 else None)
else: langdon(d, q)
print("result:", "FAILED" if bad else "ok"); sys.exit(bad > 0)
