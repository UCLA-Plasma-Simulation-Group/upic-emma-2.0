#!/usr/bin/env python3
"""Two-stream instability (upic-es): growth rate and electron phase space.

Usage:  python3 plot_two_stream.py [run folder]      (default: run)
Reads results/es_mode.dat, es_energy.dat and phase_x_px_ele_*.bin; writes
<run>/two_stream.png.  Needs numpy, matplotlib.
"""
import glob
import re
import sys

import numpy as np

run = (sys.argv[1] if len(sys.argv) > 1 else 'run').rstrip('/')
deck = dict(re.findall(r'^#(\w+)[ \t]+(\S+)', open(run + '/input_deck').read(), re.M))
v0, dt = float(deck['px0']), float(deck['dt'])
k = 2 * np.pi * int(deck['modes']) / int(deck['nx'])
# cold beams: 1 = (1/2)/(w - k v0)^2 + (1/2)/(w + k v0)^2
a2 = (k * v0)**2
u = (2 * a2 + 1 - np.sqrt(8 * a2 + 1)) / 2
gam = np.sqrt(max(-u, 0))
m = np.loadtxt(run + '/results/es_mode.dat')
en = np.loadtxt(run + '/results/es_energy.dat')
t, amp = m[:, 0], 2 * np.hypot(m[:, 1], m[:, 2])
# saturation: first maximum above half of the largest amplitude
i = np.argmax(amp > 0.5 * amp.max())
while i < len(amp) - 1 and amp[i + 1] > amp[i]:
    i += 1
j1 = np.where(amp[:i] < 0.01 * amp[i])[0][-1]
j2 = np.where(amp[:i] < 0.2 * amp[i])[0][-1]
gfit, c = np.polyfit(t[j1:j2], np.log(amp[j1:j2]), 1)
print(f'k v0 = {k * v0:.3f} omega_pe, fit over t = {t[j1]:.0f} to {t[j2]:.0f}')
print(f'  growth rate: simulation {gfit:.4f}, cold-beam theory {gam:.4f}')
print(f'  saturation at t = {t[i]:.0f}; total energy changed by at most '
      f'{np.abs(en[:, 4] / en[0, 4] - 1).max():.2%}')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig, ax = plt.subplots(2, 2, figsize=(11, 7.5), constrained_layout=True)
ax = ax.ravel()
ax[0].semilogy(t[1:], amp[1:], color='C0', label='simulation')
tt = t[j1 // 2:i]
ax[0].semilogy(tt, np.exp(c + gfit * t[j2] + gam * (tt - t[j2])), 'k--', lw=1,
               label=f'cold-beam theory, $\\gamma$ = {gam:.3f}')
ax[0].set_ylim(amp[t > 1].min() / 3, amp.max() * 3)
ax[0].set_xlabel('t  (1/$\\omega_{pe}$)')
ax[0].set_ylabel('|$E_x$| of mode  (m $\\omega_{pe}^2$ dx/e)')
ax[0].set_title(f'(a) mode {deck["modes"]}: measured $\\gamma$ = {gfit:.3f}', loc='left')
ax[0].legend(frameon=False, fontsize=8)
files = sorted(glob.glob(run + '/results/phase_x_px_ele_*.bin'))
times = np.array([int(re.findall(r'(\d+)\.bin$', f)[0]) for f in files]) * dt
for x, tw, lab, what in zip(ax[1:], (t[i] - 6, t[i], t[-1]), 'bcd',
                            ('before saturation', 'saturation', 'end of the run')):
    n = np.argmin(np.abs(times - tw))
    with open(files[n], 'rb') as f:
        nxp, npp = np.fromfile(f, dtype=np.int32, count=2)
        hd = np.fromfile(f, dtype=np.float64, count=5)
        h = np.fromfile(f, dtype=np.float64).reshape(npp, nxp)
    x.imshow(np.log10(h + 1), origin='lower', aspect='auto', cmap='viridis',
             extent=[0, hd[2], hd[3], hd[4]])
    x.set_xlabel('x  (dx)')
    x.set_ylabel('$v_x$  (dx $\\omega_{pe}$)')
    x.set_title(f'({lab}) electron phase space, t = {times[n]:.0f} ({what})', loc='left')
fig.suptitle(f'upic-es: two-stream instability, beams at $\\pm${v0:g} dx $\\omega_{{pe}}$',
             x=0.01, ha='left')
fig.savefig(run + '/two_stream.png', dpi=130)
print('wrote', run + '/two_stream.png')
