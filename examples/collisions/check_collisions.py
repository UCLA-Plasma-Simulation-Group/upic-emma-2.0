#!/usr/bin/env python3
"""Collisional relaxation in upic-es and upic-emma against theory.

Usage:  python3 check_collisions.py [run folder]      (default: run_es)
Reads the binned phase space of <run> and <run>_off (no collisions).
ES deck (Z = 13): Tx(t) of an anisotropic plasma.  Scattering on fixed ions
keeps the speed v and isotropizes each shell at 3 C Z/v^3, which is solved
exactly; electron-electron collisions enter with the NRL formulary's rate.
EM deck (Z = 13): decay of the electron drift, against a Lorentz gas (no
electron-electron collisions).
For comparison: the same with a Maxwellian at all times, which is too fast
because the slow electrons relax first.
Writes <run>/collisions.png.
"""
import glob
import re
import sys

import numpy as np

run = (sys.argv[1] if len(sys.argv) > 1 else 'run_es').rstrip('/')
deck = {k: v for k, v in re.findall(r'^#(\w+)[ \t]+(\S+)',
                                    open(run + '/input_deck').read(), re.M)}
f = lambda k: float(deck[k])
vt, Z, lnl = f('ptx'), f('ionization_state'), f('coulomb_log')
es = 'Te_keV' in deck
eps0, e, me, c = 8.8541878128e-12, 1.602176634e-19, 9.1093837e-31, 2.99792458e8
w = f('omega_pe_MKS')
n0 = eps0 * me * (w / e)**2
L0 = (np.sqrt(f('Te_keV') / 510.99895) / vt if es else 1.) * c / w
C = lnl / (4 * np.pi * n0 * L0**3)
print(f'n0 = {n0*1e-6:.3e} cm^-3, unit of length = {L0*1e6:.3e} um')


def moments(d):
    out = []
    for fn in sorted(glob.glob(d + '/results/phase_x_px_ele_*.bin')):
        b = open(fn, 'rb').read()
        nx, npx = np.frombuffer(b, 'i4', 2)
        t, _, _, p0, p1 = np.frombuffer(b, 'f8', 5, 8)
        h = np.frombuffer(b, 'f8', nx * npx, 48).reshape(npx, nx).sum(1)
        p = p0 + (np.arange(npx) + 0.5) * (p1 - p0) / npx
        m = (h * p).sum() / h.sum()
        out.append((t, m, (h * p * p).sum() / h.sum() - m * m))
    return np.array(out).T


t, m, v = moments(run)
t2, m2, v2 = moments(run + '_off')
r = (np.arange(4000) + 0.5) * 0.002          # speed / thermal velocity
tt = np.linspace(0, t[-1], 401)
if es:
    # bi-Maxwellian at all times
    #   dTx/dt = 2 nu_T (Ty - Tx) [ee, NRL] - <C Z (3 vx^2 - v^2)/v^3> [ei]
    mu = np.polynomial.legendre.leggauss(32)
    R, M = np.meshgrid(r[::10] + 0.009, mu[0], indexing='ij')

    def rates(tx, ty):
        a = ty / tx - 1
        q = np.sqrt(abs(a))
        g = (-3 + (a + 3) * (np.arctan(q) if a > 0 else np.arctanh(q)) / q) / a**2
        nut = 2 * np.sqrt(np.pi) / (4 * np.pi) * C / tx**1.5 * g
        s = np.sqrt(ty)
        F = np.exp(-(R * s)**2 * (M**2 / tx + (1 - M**2) / ty) / 2) * mu[1]
        ei = C * Z * (F * (3 * M**2 - 1) * R).sum() / (F * R**2).sum() / s
        return nut, ei

    tot = v[0] + f('pty')**2 + f('ptz')**2
    dt = tt[1]
    y, ee = [v[0]], [1.]
    for _ in tt[1:]:
        nut, ei = rates(y[-1], (tot - y[-1]) / 2)
        y.append(y[-1] + dt * (nut * (tot - 3 * y[-1]) - ei))
        ee.append(ee[-1] * (1 - 3 * nut * dt))
    y = np.array(y)
    # electrons keep their speed, each shell isotropizes at 3 C Z/v^3
    W = r**6 * np.exp(-r**2 / 2)
    lor = np.array([(W * np.exp(-3 * C * Z * x / (r**3 * (tot / 3)**1.5))).sum()
                    for x in tt]) / W.sum()
    y2 = tot / 3 + (v[0] - tot / 3) * lor * np.array(ee)
    q, q2, lab = v, v2, '$T_x$'
    names = 'theory, Maxwellian', 'theory, fixed speeds'
else:
    # Lorentz gas: electrons keep their speed, u_x decays at C Z/v^3;
    # drifting Maxwellian: rate sqrt(2/pi)/3 C Z/vt^3
    W = r**4 * np.exp(-r**2 / 2)
    y2 = np.array([(W * np.exp(-C * Z * x / (r * vt)**3)).sum() for x in tt]) / W.sum()
    y = np.exp(-np.sqrt(2 / np.pi) / 3 * C * Z / vt**3 * tt)
    q, q2, lab = m / m[0], m2 / m2[0], 'drift / initial drift'
    names = 'theory, Maxwellian', 'theory, Lorentz gas (large Z)'
print('   t      simulation  %s  %s  no collisions' % names)
for a in zip(t, q, np.interp(t, tt, y), np.interp(t, tt, y2), q2):
    print('%6.1f %10.4f %14.4f %18.4f %18.4f' % a)
print('largest difference from %s: %.4f'
      % (names[1], abs(q - np.interp(t, tt, y2)).max()))

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig, ax = plt.subplots(figsize=(6, 4), constrained_layout=True)
ax.plot(t2, q2, 's-', color='0.6', ms=4, label='no collisions')
ax.plot(t, q, 'o', color='C0', label='collisions')
ax.plot(tt, y, 'k:', lw=1, label=names[0])
ax.plot(tt, y2, 'k--', lw=1, label=names[1])
ax.set_xlabel('t  (1/$\\omega_{pe}$)')
ax.set_ylabel(lab)
ax.legend()
fig.savefig(run + '/collisions.png', dpi=150)
