#!/usr/bin/env python3
"""Ion-acoustic wave with adiabatic electrons (upic-es) against kinetic theory.

Usage:  python3 plot_ion_acoustic.py [run folder]      (default: run)
Reads <run>/results/es_mode.dat and <run>_ref/results/es_mode.dat, the same
run without the driver; the difference is the wave without ion noise.
Writes <run>/ion_acoustic.png.  Needs numpy, scipy, matplotlib.
"""
import re
import sys

import numpy as np
from scipy.optimize import fsolve
from scipy.special import wofz

run = (sys.argv[1] if len(sys.argv) > 1 else 'run').rstrip('/')
deck = dict(re.findall(r'^#(\w+)[ \t]+(\S+)', open(run + '/input_deck').read(), re.M))
vt, t_drive = float(deck['ptx']), float(deck['t_drive'])
k = 2 * np.pi * int(deck['modes']) / int(deck['nx'])
kl = k * vt
mi = float(deck['atomic_weight']) * 1836.2 / float(deck['ionization_state'])
tr = float(deck.get('Ti_Te', 1)) / float(deck['ionization_state'])   # Ti/(Z Te)
vti = vt * np.sqrt(tr / mi)
qn = deck.get('quasineutral', '.false.').startswith('.t')


def eps(v):
    """kinetic ions, Boltzmann electrons; v = omega in units of 1e-3"""
    w = (v[0] + 1j * v[1]) * 1e-3
    z = w / (np.sqrt(2) * k * vti)
    chi = (1 + 1j * np.sqrt(np.pi) * z * wofz(z)) / tr
    e = (0 if qn else kl**2) + 1 + chi
    return e.real, e.imag


w0 = k * vt * np.sqrt((1 / (1 + (0 if qn else kl**2)) + 3 * tr) / mi)
om, gam = np.array(fsolve(eps, [w0 * 1e3, -20 * w0])) * 1e-3
d = np.loadtxt(run + '/results/es_mode.dat')
r = np.loadtxt(run + '_ref/results/es_mode.dat')
t = d[:, 0]
raw = d[:, 1] + 1j * d[:, 2]
e = raw - (r[:, 1] + 1j * r[:, 2])
# free wave, from shortly after the driver stops
w = (t >= 1.25 * t_drive) & (t <= t_drive + 25 / om)
gfit, a = np.polyfit(t[w], np.log(2 * np.abs(e[w])), 1)
ofit = -np.polyfit(t[w], np.unwrap(np.angle(e[w])), 1)[0]
print(f'k lambda_De = {kl:.3f}, fit over t = {t[w][0]:.0f} to {t[w][-1]:.0f}')
print(f'  frequency:    simulation {ofit:.5f}, theory {om:.5f}')
print(f'  damping rate: simulation {gfit:.5f}, theory {gam:.5f}')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), constrained_layout=True)
i0 = np.argmax(w)
th = 2 * np.exp(gam * (t - t[i0])) * np.exp(a + gfit * t[i0]) / 2
ax[0].semilogy(t[1:], 2 * np.abs(raw[1:]), color='0.7', lw=1, label='with ion noise')
ax[0].semilogy(t[1:], 2 * np.abs(e[1:]), color='C0', label='noise subtracted')
ax[0].semilogy(t[i0:], th[i0:], 'k--', lw=1, label=f'theory, $\\gamma$ = {gam:.5f}')
ax[0].set_ylim(0.1 * th[-1], 3 * np.abs(2 * e).max())
ax[0].set_ylabel('|$E_x$| of mode  (m $\\omega_{pe}^2$ dx/e)')
ax[0].set_title(f'(a) amplitude: measured $\\gamma$ = {gfit:.5f}', loc='left')
ph = np.angle(e[i0]) - om * (t - t[i0])
ax[1].plot(t, 2 * e.real, color='C0', label='simulation, noise subtracted')
ax[1].plot(t[i0:], (th * np.cos(ph))[i0:], 'k--', lw=1, label=f'theory, $\\omega$ = {om:.5f}')
ax[1].set_ylabel('$E_x$ at x = 0  (m $\\omega_{pe}^2$ dx/e)')
ax[1].set_title(f'(b) field: measured $\\omega$ = {ofit:.5f}', loc='left')
for x in ax:
    x.axvspan(0, t_drive, color='0.92', lw=0, label='driver on')
    x.set_xlim(0, t[-1])
    x.set_xlabel('t  (1/$\\omega_{pe}$)')
    x.legend(frameon=False, fontsize=8)
fig.suptitle(f'upic-es: ion-acoustic wave, adiabatic electrons, k $\\lambda_{{De}}$ = {kl:.2f}', x=0.01, ha='left')
fig.savefig(run + '/ion_acoustic.png', dpi=130)
print('wrote', run + '/ion_acoustic.png')
