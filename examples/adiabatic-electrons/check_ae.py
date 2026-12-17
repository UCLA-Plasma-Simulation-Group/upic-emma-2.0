#!/usr/bin/env python3
"""Check a run of examples/adiabatic-electrons against theory.

  laser slab   : wavenumber of the laser inside the slab (phase gradient of
                 the analytic signal) against k = sqrt(omega0^2 - n), with and
                 without the smoothing factor s(k); potential phi against the
                 cycle-averaged ponderomotive potential <U_p> = a^2/4
  ion acoustic : frequency and damping of the ion density mode, and the
                 electron/ion density response, against kinetic theory with
                 Boltzmann electrons

Usage:  python3 check_ae.py [run folder]
Needs:  numpy, h5py, scipy
"""
import glob
import os
import re
import sys

import h5py
import numpy as np
from scipy.optimize import curve_fit, fsolve
from scipy.signal import hilbert
from scipy.special import wofz


def deck(run):
    d = {}
    for line in open(os.path.join(run, 'input_deck')):
        m = re.match(r'#(\w+)\s+(\S.*)$', line.strip())
        if m:
            d[m.group(1)] = m.group(2).strip()
    return d


def rd(f, r):
    with h5py.File(f) as h:
        it = list(h['data'])[0]
        g = h['data'][it]
        m = g['fields'] if 'fields' in g else g[list(g)[0]]
        return m[r][()]


def laser(run, d):
    dx, w0, ax = float(d['Delta_x']), float(d['omega0']), float(d['ax'])
    comp = 'E2' if abs(float(d['polardir'])) > 0.5 else 'E3'
    # slab density: the box average is 1, so n = 1/(filled fraction)
    files = sorted(glob.glob(os.path.join(run, 'EMF', 'EandB*.h5')))
    nx = rd(files[0], comp).shape[1]
    xs = np.arange(nx) * dx
    q = np.array([abs(rd(sorted(glob.glob(os.path.join(run, 'i-CURRENT', '*.h5')))[0], 'rho')).mean(axis=0)])[0]
    inside = q > 0.5 * q.max()
    n = 1.0 / inside.mean()
    print(f'laser in a slab: {comp}, omega0 = {w0:g}, slab density n = {n:.3f}')
    kth = np.sqrt(w0**2 - n)
    for f in files:
        it = f[-11:-3]
        E = rd(f, comp).mean(axis=0)
        if np.abs(E).max() < 1e-4:
            continue
        z = hilbert(E)
        a = np.abs(z)
        ph = np.unwrap(np.angle(z))
        m = inside & (a > 0.5 * a.max())
        m[:int(3 / dx)] = False
        if m.sum() < 40:
            continue
        k = abs(np.polyfit(xs[m], ph[m], 1)[0])
        s = np.exp(-(k * ax)**2 / 2)
        line = (f'  step {it}: k = {k:.4f}; theory {kth:.4f}, with smoothing '
                f'{np.sqrt(w0**2 - n * s):.4f}')
        pf = os.path.join(run, 'e-CURRENT', f'currents{it}.h5')
        try:
            phi = rd(pf, 'phi').mean(axis=0)
            aa = a / w0 / s                       # unsmoothed amplitude
            U = np.sqrt(1 + aa**2 / 2) - 1
            ref = np.median(phi[inside & (a < 0.05 * a.max())])
            i = np.argmax(a * inside)
            line += f'; (phi - phi0)/<U_p> at the pulse peak = {(phi[i] - ref) / U[i]:.3f}'
        except (KeyError, OSError, ValueError):
            pass
        print(line)


def ion_acoustic(run, d):
    te = float(d['Te']) if 'Te' in d else float(d['Te_keV']) / 510.99895
    ti = float(d['ptx'])**2
    mi = float(d['atomic_weight']) * 1836.2
    dxx = float(d['Delta_x'])
    fi = sorted(glob.glob(os.path.join(run, 'i-CURRENT', '*.h5')))
    fe = sorted(glob.glob(os.path.join(run, 'e-CURRENT', '*.h5')))
    r0 = rd(fi[0], 'rho')
    L = r0.shape[1] * dxx
    k = 2 * np.pi / L
    amp = lambda r: np.fft.rfft(r.mean(axis=0))[1].real * 2 / r.mean() / r.shape[1]
    A = np.array([amp(rd(f, 'rho')) for f in fi])
    resp = np.mean([amp(rd(g, 'rho')) / amp(rd(f, 'rho')) for f, g in zip(fi[:5], fe[:5])])
    t = np.array([int(f[-11:-3]) for f in fi], float)
    t = t / t[1] * float(d['Delta_t_diag']) if len(t) > 1 else t
    Z = lambda z: 1j * np.sqrt(np.pi) * wofz(z)
    vti = np.sqrt(ti / mi)

    def eps(w):
        z = w / (np.sqrt(2) * k * vti)
        return 1 + 1 / (k * k * te) + (1 + z * Z(z)) / (k * k * ti)

    w = fsolve(lambda v: [eps(v[0] + 1j * v[1]).real, eps(v[0] + 1j * v[1]).imag],
               [k * np.sqrt(te / mi) / np.sqrt(1 + k * k * te), -1e-4])
    fit = lambda t, a, om, g, ph, c: a * np.cos(om * t + ph) * np.exp(g * t) + c
    m = t >= 0.2 * t[-1]
    p, _ = curve_fit(fit, t[m], A[m], p0=[A[0], w[0], w[1], 0, 0])
    print(f'ion-acoustic wave: k lambda_De = {k * np.sqrt(te):.3f}, ZTe/Ti = {te / ti:.1f}')
    print(f'  kinetic theory: omega = {w[0]:.5f}, gamma = {w[1]:.5f}')
    print(f'  simulation (fit t >= {0.2 * t[-1]:.0f}): omega = {p[1]:.5f}, gamma = {p[2]:.5f}')
    print(f'  electron/ion density response {resp:.4f}; 1/(1 + k^2 lambda_De^2) = '
          f'{1 / (1 + k * k * te):.4f}')


if __name__ == '__main__':
    run = sys.argv[1] if len(sys.argv) > 1 else '.'
    d = deck(run)
    if d.get('laserpulse', '.false.').lower().startswith('.t'):
        laser(run, d)
    else:
        ion_acoustic(run, d)
