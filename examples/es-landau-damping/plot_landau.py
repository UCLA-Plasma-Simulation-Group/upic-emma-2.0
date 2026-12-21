#!/usr/bin/env python3
"""Landau damping of a plasma wave (upic-es): simulation against theory.

Usage:  python3 plot_landau.py [run folder]      (default: run)
Reads <run>/results/es_mode.dat and <run>_ref/results/es_mode.dat, the same
run without the driver; the difference is the wave without thermal noise.
Writes <run>/landau_damping.png.  Needs numpy, scipy, matplotlib.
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


def eps(v):
    """real and imaginary part of the kinetic dielectric function"""
    z = (v[0] + 1j * v[1]) / (np.sqrt(2) * kl)
    e = 1 + (1 + 1j * np.sqrt(np.pi) * z * wofz(z)) / kl**2
    return e.real, e.imag


om, gam = fsolve(eps, [np.sqrt(1 + 3 * kl**2), -0.1])
d = np.loadtxt(run + '/results/es_mode.dat')
r = np.loadtxt(run + '_ref/results/es_mode.dat')
t = d[:, 0]
raw = d[:, 1] + 1j * d[:, 2]
e = raw - (r[:, 1] + 1j * r[:, 2])
# free wave: from 2 after the driver stops, for 10/omega_pe
w = (t >= t_drive + 2) & (t <= t_drive + 12)
gfit, a = np.polyfit(t[w], np.log(2 * np.abs(e[w])), 1)
ofit = -np.polyfit(t[w], np.unwrap(np.angle(e[w])), 1)[0]
print(f'k lambda_De = {kl:.3f}, fit over t = {t[w][0]:.0f} to {t[w][-1]:.0f}')
print(f'  frequency:    simulation {ofit:.4f}, theory {om:.4f}')
print(f'  damping rate: simulation {gfit:.4f}, theory {gam:.4f}')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), constrained_layout=True)
i0 = np.argmax(w)
th = 2 * np.exp(gam * (t - t[i0])) * np.exp(a + gfit * t[i0]) / 2
ax[0].semilogy(t[1:], 2 * np.abs(raw[1:]), color='0.7', lw=1, label='with thermal noise')
ax[0].semilogy(t[1:], 2 * np.abs(e[1:]), color='C0', label='noise subtracted')
ax[0].semilogy(t[i0:], th[i0:], 'k--', lw=1, label=f'theory, $\\gamma$ = {gam:.4f}')
ax[0].set_ylim(1e-4, 0.05)
ax[0].set_ylabel('|$E_x$| of mode  (m $\\omega_{pe}^2$ dx/e)')
ax[0].set_title(f'(a) amplitude: measured $\\gamma$ = {gfit:.4f}', loc='left')
ph = np.angle(e[i0]) - om * (t - t[i0])
ax[1].plot(t, 2 * e.real, color='C0', label='simulation, noise subtracted')
ax[1].plot(t[i0:], (th * np.cos(ph))[i0:], 'k--', lw=1, label=f'theory, $\\omega$ = {om:.4f}')
ax[1].set_ylabel('$E_x$ at x = 0  (m $\\omega_{pe}^2$ dx/e)')
ax[1].set_title(f'(b) field: measured $\\omega$ = {ofit:.4f}', loc='left')
for x in ax:
    x.axvspan(0, t_drive, color='0.92', lw=0, label='driver on')
    x.set_xlim(0, t[-1])
    x.set_xlabel('t  (1/$\\omega_{pe}$)')
    x.legend(frameon=False, fontsize=8)
fig.suptitle(f'upic-es: Landau damping, k $\\lambda_{{De}}$ = {kl:.2f}', x=0.01, ha='left')
fig.savefig(run + '/landau_damping.png', dpi=130)
print('wrote', run + '/landau_damping.png')
