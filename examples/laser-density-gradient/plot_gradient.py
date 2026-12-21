#!/usr/bin/env python3
"""Plot and check the laser / density-gradient example.

Reads the openPMD/HDF5 output of UPIC-EMMA (EMF/, e-CURRENT/) and writes

  gradient_Ez.png     the laser field E_z(x) at a series of times, over the
                      density profile
  gradient_check.png  three checks against geometric optics (WKB):
                      (a) local wavenumber k(x)
                      (b) position of the pulse against time (group velocity)
                      (c) peak field against position (amplitude swelling)

Theory (units c = omega_p = 1, omega_p of the box-averaged density; n(x) is
the local electron density, ax the particle-shape smoothing length):
  dispersion      omega0^2 = k^2 + n(x) exp(-(k ax)^2)   (cold plasma)
  group velocity  v_g = k (1 - ax^2 n exp(-(k ax)^2)) / omega0
  amplitude       E ~ k^(-1/2) (constant energy flux of a slowly varying
                  wave), i.e. E(x) = E(x0) sqrt(k(x0) / k(x)) from the first
                  dump with the whole pulse launched
  1D model        the same antenna pulse in a 1D solution of Maxwell's
                  equations with a cold electron fluid, dJ/dt = n_eff(x) E,
                  n_eff = n exp(-(k ax)^2), on the measured density.  Unlike
                  WKB it includes group-velocity dispersion, which stretches
                  this short pulse (10 cycles) on the upper part of the ramp
                  and lowers its peak field.

Usage:  python3 plot_gradient.py [run folder]   (default: current folder)
        (the run folder must contain input_deck, EMF/ and e-CURRENT/)
Needs:  numpy, h5py, matplotlib
"""
import glob
import os
import re
import sys

import h5py
import numpy as np


def read_deck(path):
    """Return the '#keyword value' entries of an input deck as strings."""
    deck = {}
    with open(path) as f:
        for line in f:
            m = re.match(r'#(\w+)\s+(\S.*)$', line.strip())
            if m:
                deck[m.group(1)] = m.group(2).strip()
    return deck


def read_fields(fname, records):
    """Return (iteration, {record: 2-D array[y, x]})."""
    with h5py.File(fname, 'r') as h:
        it = list(h['data'].keys())[0]
        grp = h['data'][it]
        mesh = grp['fields'] if 'fields' in grp else grp[list(grp.keys())[0]]
        return int(it), {r: mesh[r][()] for r in records}


def zero_crossings(x, e):
    """Positions where e(x) changes sign, interpolated linearly."""
    i = np.where(np.sign(e[1:]) != np.sign(e[:-1]))[0]
    return x[i] + (x[1] - x[0]) * e[i] / (e[i] - e[i + 1])


def envelope(e, x, width):
    """Running maximum of |e| over a window of the given width."""
    w = max(1, int(round(width / (x[1] - x[0]))))
    pad = np.pad(np.abs(e), w // 2, mode='edge')
    return np.array([pad[i:i + w].max() for i in range(e.size)])


def time_step(run, deck, last_it):
    """Time step: from the time column of results/Uel.dat (one row per step),
    else assume the last dump is at t_end."""
    p = os.path.join(run, 'results', 'Uel.dat')
    if os.path.exists(p) and os.path.getsize(p) > 0:
        t = np.loadtxt(p, usecols=0)
        if t.size > 2:
            return float(np.median(np.diff(t)))
    return float(deck['t_end']) / last_it


def cold_plasma_1d(x_data, n_eff, x_ant, omega0, fwhmt, tlaunch, times):
    """1D Maxwell + cold electron fluid (Yee scheme), driven by the code's
    antenna (one-cell current sheet, sin^2 envelope of total length fwhmt).
    Returns the grid and E_z at the requested times (arbitrary amplitude).
    The box reaches far enough left and right that nothing comes back."""
    hx, ht = 0.05, 0.04
    X = np.arange(-(max(times) + 30), x_data[-1] + 0.5 * max(times) + 30, hx)
    N = X.size
    ne = np.interp(X, x_data, n_eff, left=0.0, right=0.0)
    ez, by, jz = np.zeros(N), np.zeros(N - 1), np.zeros(N)
    ia = np.argmin(np.abs(X - x_ant))
    out, want, t = {}, sorted(times), 0.0
    for _ in range(int(round(max(times) / ht)) + 2):
        jz += ht * ne * ez
        src = 0.0
        if tlaunch < t < tlaunch + fwhmt:
            src = np.sin(np.pi * (t - tlaunch) / fwhmt)**2 * np.sin(omega0 * (t - tlaunch)) / hx
        ez[1:-1] += ht * ((by[1:] - by[:-1]) / hx - jz[1:-1])
        ez[ia] -= ht * src
        by += ht * (ez[1:] - ez[:-1]) / hx
        t += ht
        while want and t >= want[0] - 0.5 * ht:
            out[want.pop(0)] = ez.copy()
    return X, out


def main():
    run = sys.argv[1] if len(sys.argv) > 1 else '.'
    deck = read_deck(os.path.join(run, 'input_deck'))
    dx, dy = float(deck['Delta_x']), float(deck['Delta_y'])
    omega0, a0 = float(deck['omega0']), float(deck['a0'])
    t_end, smooth = float(deck['t_end']), float(deck.get('ax', 0.0))
    affp = dx * dy / (float(deck['NpicX']) * float(deck['NpicY']) * float(deck['den_me']))
    x_ant = float(deck['L_PML']) + 5 * dx         # antenna column (PML along x)

    files = sorted(glob.glob(os.path.join(run, 'EMF', 'EandB*.h5')))
    if len(files) < 3:
        sys.exit('no EMF/EandB*.h5 files found in ' + run)
    rho_files = sorted(glob.glob(os.path.join(run, 'e-CURRENT', 'currents*.h5')))
    last_it = read_fields(files[-1], ['E3'])[0]
    dt = time_step(run, deck, last_it)

    # ---- density profile from the initial electron charge, smoothed over 2 ----
    _, f0 = read_fields(rho_files[0], ['rho'])
    n_raw = -f0['rho'].mean(axis=0) * affp
    x = np.arange(n_raw.size) * dx
    w = int(round(2.0 / dx))
    n_x = np.convolve(n_raw, np.ones(w) / w, mode='same')
    n_max = np.percentile(n_x, 99)
    print(f'density: peak n = {n_max:.3f} = {n_max / omega0**2:.3f} n_c')

    # ---- theory as a function of x ------------------------------------------
    def k_of_n(n):
        k = np.sqrt(np.maximum(omega0**2 - n, 1e-12))
        for _ in range(50):
            k = np.sqrt(np.maximum(omega0**2 - n * np.exp(-(k * smooth)**2), 1e-12))
        return k
    k_th = k_of_n(n_x)
    vg_th = k_th * (1 - smooth**2 * n_x * np.exp(-(k_th * smooth)**2)) / omega0
    print(f'theory: k from {omega0:.2f} (vacuum) to {k_th.min():.3f}, v_g from '
          f'{vg_th.max():.3f} to {vg_th.min():.3f}, field x {np.sqrt(omega0 / k_th.min()):.3f}')

    # ---- every dump ------------------------------------------------------------
    snaps = []
    for f in files:
        it, fl = read_fields(f, ['E3'])
        ez = fl['E3'].mean(axis=0)
        snaps.append(dict(t=it * dt, ez=ez))
    lam0 = 2 * np.pi / omega0
    away = x > x_ant + 2 * lam0          # away from the antenna
    rows = []                            # (t, centroid, peak field)
    kx, kk = [], []                      # local wavenumber samples
    for s in snaps:
        ez = s['ez']
        e2 = np.where(away, ez**2, 0.0)
        if e2.max() < 1e-4 * (a0 * omega0)**2:
            continue
        xc = np.sum(x * e2) / np.sum(e2)
        env = envelope(np.where(away, ez, 0.0), x, 1.5 * lam0)
        rows.append((s['t'], xc, env.max()))
        strong = env > 0.5 * env.max()
        zc = zero_crossings(x, np.where(strong, ez, 0.0))
        zc = zc[(zc > x[strong].min() + lam0) & (zc < x[strong].max() - lam0)]
        if len(zc) > 2:
            kx.extend(0.5 * (zc[1:] + zc[:-1]))
            kk.extend(np.pi / np.diff(zc))
    rows = np.array(rows)
    kx, kk = np.array(kx), np.array(kk)

    # reference for (b) and (c): the first dump with the whole pulse launched
    # and clear of the antenna (the earlier dumps are left out)
    t_ref = float(deck['FWHMt']) + float(deck.get('tlaunch', 0.0)) + 2 * lam0
    rows = rows[rows[:, 0] >= t_ref]
    t0, x0, e0 = rows[0]
    # trajectory from geometric optics: dx/dt = v_g(x)
    tt = np.linspace(t0, rows[-1, 0], 2000)
    xt = np.empty_like(tt)
    xt[0] = x0
    for i in range(1, tt.size):
        xt[i] = xt[i - 1] + (tt[i] - tt[i - 1]) * np.interp(xt[i - 1], x, vg_th)
    # E ~ k^(-1/2), from the reference
    k0 = np.interp(x0, x, k_th)
    e_th = e0 * np.sqrt(k0 / np.interp(rows[:, 1], x, k_th))
    # 1D cold-plasma model of the same pulse (includes dispersion), scaled to
    # the simulation at the reference dump
    n_eff = n_x * np.exp(-(k_th * smooth)**2)
    X, mod = cold_plasma_1d(x, n_eff, x_ant, omega0, float(deck['FWHMt']),
                            float(deck.get('tlaunch', 0.0)), list(rows[:, 0]))
    clear = X > x_ant + 2 * lam0
    m_x = np.array([np.sum(X * np.where(clear, mod[t]**2, 0)) /
                    np.sum(np.where(clear, mod[t]**2, 0)) for t in rows[:, 0]])
    m_e = np.array([envelope(np.where(clear, mod[t], 0.0), X, 1.5 * lam0).max()
                    for t in rows[:, 0]])
    m_e *= e0 / m_e[0]

    print('                 pulse centroid x           peak |Ez|')
    print('     t    simulation   WKB  1D model    simulation   WKB    1D model')
    for (t, xc, ep), et, mx, me in zip(rows, e_th, m_x, m_e):
        xi = np.interp(t, tt, xt)
        print(f'{t:6.0f} {xc:11.1f} {xi:7.1f} {mx:8.1f} {ep:13.4f} {et:8.4f} {me:9.4f}')
    if len(kx):
        dev = kk / np.interp(kx, x, k_th) - 1
        print(f'local k: {len(kx)} samples, mean deviation from theory {dev.mean():+.2%}, '
              f'rms {np.sqrt(np.mean(dev**2)):.2%}')

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    # ---- figure 1: Ez(x) at a series of times ----------------------------------
    show = [s for s in snaps if s['t'] > 0][::2]
    fig, ax = plt.subplots(figsize=(10, 6), constrained_layout=True)
    sp = 2.5 * a0 * omega0
    for j, s in enumerate(show):
        ax.plot(x, s['ez'] + j * sp, lw=0.6, color='C0')
        ax.text(1.0, j * sp + 0.3 * sp, f"t = {s['t']:.0f}", va='center', fontsize=8)
    ax2 = ax.twinx()
    ax2.fill_between(x, n_x / omega0**2, color='0.6', alpha=0.25, lw=0)
    ax2.set_ylim(0, 1.0)
    ax2.set_ylabel('electron density  n / $n_c$ (shaded)')
    ax.set_xlim(0, x[-1])
    ax.set_xlabel('x  (c/$\\omega_p$)')
    ax.set_ylabel('$E_z$, shifted up by time  (m c $\\omega_p$/e)')
    ax.set_title(f'Laser ($\\omega_0$ = {omega0:g}, $a_0$ = {a0:g}) up a density ramp '
                 f'to {n_max / omega0**2:.2f} $n_c$', loc='left')
    fig.savefig(os.path.join(run, 'gradient_Ez.png'), dpi=150)
    plt.close(fig)

    # ---- figure 2: checks -------------------------------------------------------
    fig, axs = plt.subplots(1, 3, figsize=(13, 3.8), constrained_layout=True)
    ax = axs[0]
    if len(kx):
        ax.plot(kx, kk, '.', ms=2, color='C1', label='simulation (zero crossings)')
    ax.plot(x, k_th, 'k-', lw=1, label='theory, cold plasma')
    ax.set_xlim(x_ant, x[-1])
    ax.set_xlabel('x  (c/$\\omega_p$)')
    ax.set_ylabel('local wavenumber k  ($\\omega_p$/c)')
    ax.set_title('(a) the wave stretches', loc='left')
    ax.legend(frameon=False, loc='lower left')

    ax = axs[1]
    ax.plot(rows[:, 0], rows[:, 1], 'o', color='C1', ms=4, label='simulation')
    ax.plot(tt, xt, 'k-', lw=1, label='theory, dx/dt = $v_g$(x)')
    ax.plot(rows[:, 0], m_x, '--', color='C2', lw=1, label='1D cold-plasma model')
    ax.plot(tt, x0 + (tt - t0), ':', color='0.5', lw=1, label='speed of light')
    ax.set_xlabel('t  (1/$\\omega_p$)')
    ax.set_ylabel('pulse position  (c/$\\omega_p$)')
    ax.set_title('(b) the pulse slows down', loc='left')
    ax.legend(frameon=False, loc='upper left')

    ax = axs[2]
    ax.plot(rows[:, 1], rows[:, 2], 'o', color='C1', ms=4, label='simulation')
    order = np.argsort(rows[:, 1])
    ax.plot(rows[order, 1], e_th[order], 'k-', lw=1, label='WKB, E ~ $k^{-1/2}$')
    ax.plot(rows[order, 1], m_e[order], '--', color='C2', lw=1.2,
            label='1D model (with dispersion)')
    ax.set_xlabel('pulse position  (c/$\\omega_p$)')
    ax.set_ylabel('peak |$E_z$|  (m c $\\omega_p$/e)')
    ax.set_title('(c) the field grows, then dispersion\n     stretches the pulse', loc='left')
    ax.legend(frameon=False, loc='upper left')
    fig.savefig(os.path.join(run, 'gradient_check.png'), dpi=150)
    plt.close(fig)
    print('wrote', os.path.join(run, 'gradient_Ez.png'), 'and',
          os.path.join(run, 'gradient_check.png'))


if __name__ == '__main__':
    main()
