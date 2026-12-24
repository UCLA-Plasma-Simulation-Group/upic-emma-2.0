#!/usr/bin/env python3
"""Heat flux of <run> and <run>_b against OSHUN: python3 check_heat.py [run]"""
import glob, os, re, sys
import numpy as np
run = (sys.argv[1] if len(sys.argv) > 1 else 'run').rstrip('/')
deck = dict(re.findall(r'^#(\w+)[ \t]+(\S+)', open(run + '/input_deck').read(), re.M))
ppc = float(deck['NpicX']) * float(deck['NpicY']) * int(deck['ny'])
def amps(d):
    out = []
    for fn in sorted(glob.glob(d + '/results/moments_x_ele_*.bin')):
        b = open(fn, 'rb').read()
        nx, m = np.frombuffer(b, 'i4', 2)
        t = np.frombuffer(b, 'f8', 1, 8)[0]
        s = np.frombuffer(b, 'f8', nx * m, 48).reshape(m, nx).reshape(m, -1, 32).sum(2)
        n, (vx, vy, vz, xx, v2, xy, xz, xv) = s[0], s[1:] / s[0]
        u2 = vx**2 + vy**2 + vz**2
        q = .5 * n / (32 * ppc) * (xv - vx * v2 - 2 * (vx * xx + vy * xy + vz * xz) + 2 * vx * u2)
        x = 2 * np.pi * (np.arange(len(n)) + .5) / len(n)
        out.append((t, 2 * np.mean((v2 - u2) / 3 * np.sin(x)), -2 * np.mean(q * np.cos(x))))
    return np.array(out)
a, b = amps(run), amps(run + '_b')
t, T, q = a[:, 0], (a[:, 1] - b[:, 1]) / 2, (a[:, 2] - b[:, 2]) / 2
r = np.loadtxt(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'oshun_reference.txt'))
qo, qt = np.interp(t, r[:, 0], r[:, 2]), np.interp(t, r[:, 0], r[:, 4])
print('    t   T amplitude  q upic-es  q OSHUN')
for z in zip(t, T, q, qo): print('%6.1f %10.5f %10.5f %10.5f' % z)
m = t > 500
if m.any(): print('t > 500: q/OSHUN = %.3f (full operator), %.3f (tridiagonal)' % ((q[m] / qo[m]).mean(), (q[m] / qt[m]).mean()))
