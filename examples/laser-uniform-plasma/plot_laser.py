#!/usr/bin/env python3
"""Plot and check the laser-in-uniform-plasma example.

Reads the openPMD/HDF5 output of UPIC-EMMA (EMF/ and e-CURRENT/), plots
the laser field E_z(x) and the electron density at every dump, and compares
the measured wavenumber and group velocity in the plasma slab with the
cold-plasma dispersion relation  omega0^2 = n + k^2  (units c = omega_p = 1).

Usage:  python3 plot_laser.py [run folder]      (default: current folder)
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


def read_field(fname, record):
    """Return (iteration, 2-D array[y, x]) for one openPMD mesh record."""
    with h5py.File(fname, 'r') as h:
        it = list(h['data'].keys())[0]
        grp = h['data'][it]
        mesh = grp['fields'] if 'fields' in grp else grp[list(grp.keys())[0]]
        return int(it), mesh[record][()]


def wavenumber(x, e, x_lo, x_hi):
    """Wavenumber from the zero crossings of e(x) between x_lo and x_hi."""
    i = np.where(np.sign(e[1:]) != np.sign(e[:-1]))[0]
    dx = x[1] - x[0]
    zc = x[i] + dx * e[i] / (e[i] - e[i + 1])
    zc = zc[(zc > x_lo) & (zc < x_hi)]
    return np.pi / np.mean(np.diff(zc)) if len(zc) > 3 else np.nan


def main():
    run = sys.argv[1] if len(sys.argv) > 1 else '.'
    deck = read_deck(os.path.join(run, 'input_deck'))
    dx, dy = float(deck['Delta_x']), float(deck['Delta_y'])
    omega0 = float(deck['omega0'])
    t_end = float(deck['t_end'])
    ax = float(deck.get('ax', 0.0))
    # deposited charge -> density in units of the box-averaged density
    affp = dx * dy / (float(deck['NpicX']) * float(deck['NpicY']) * float(deck['den_me']))

    files = sorted(glob.glob(os.path.join(run, 'EMF', 'EandB*.h5')))
    if not files:
        sys.exit('no EMF/EandB*.h5 files found in ' + run)
    last_it = read_field(files[-1], 'E3')[0]

    # electron density (deposited charge is -n) averaged over y
    rho_files = sorted(glob.glob(os.path.join(run, 'e-CURRENT', 'currents*.h5')))
    _, rho0 = read_field(rho_files[0], 'rho')
    n_e = -rho0.mean(axis=0) * affp
    x = np.arange(n_e.size) * dx
    inside = n_e > 0.5 * n_e.max()
    x_lo, x_hi = x[inside].min(), x[inside].max()
    n0 = n_e[inside].mean()
    # cold plasma: omega0^2 = k^2 + n s(k)^2, where s(k) = exp(-(k ax)^2/2) is
    # the particle-shape (smoothing) factor of the code; solve by iteration
    k_th = np.sqrt(omega0**2 - n0)
    for _ in range(50):
        k_th = np.sqrt(omega0**2 - n0 * np.exp(-(k_th * ax)**2))
    vg_th = k_th * (1.0 - ax**2 * n0 * np.exp(-(k_th * ax)**2)) / omega0   # d(omega)/dk
    print(f'plasma slab: {x_lo:.1f} < x < {x_hi:.1f}, density n = {n0:.3f}')
    print(f'theory in plasma : k = {k_th:.3f} (no smoothing: {np.sqrt(omega0**2 - n0):.3f}),'
          f' v_group = {vg_th:.3f}')

    snaps = []
    for f in files:
        it, ez = read_field(f, 'E3')
        t = t_end * it / last_it          # dumps are equally spaced in time
        e = ez.mean(axis=0)
        peak = np.sum(x * e**2) / np.sum(e**2) if np.any(e) else 0.0  # pulse centroid
        k = wavenumber(x, e, max(x_lo, peak - 6), min(x_hi, peak + 6))
        snaps.append((t, e, peak, k))
        where = 'plasma' if x_lo + 6 < peak < x_hi - 6 else 'edge/vacuum'
        print(f't = {t:5.1f}  max |Ez| = {np.abs(e).max():.4f}, centroid x = {peak:5.1f}'
              f'  ({where})  k = {k:.3f}')

    in_slab = [(t, p, k) for t, _, p, k in snaps if x_lo + 6 < p < x_hi - 6]
    if len(in_slab) >= 2:
        t_s, p_s, k_s = map(np.array, zip(*in_slab))
        vg = np.polyfit(t_s, p_s, 1)[0]
        print(f'measured in plasma: k = {np.nanmean(k_s):.3f}, v_group = {vg:.3f}')

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(len(snaps), 1, sharex=True,
                             figsize=(8, 1.2 * len(snaps) + 1))
    for ax, (t, e, _, _) in zip(np.atleast_1d(axes), snaps):
        ax.axvspan(x_lo, x_hi, color='0.9', lw=0)
        ax.plot(x, e, lw=0.8, color='C0')
        ax.set_ylabel(f't = {t:.0f}', rotation=0, ha='right', va='center')
        ax.set_ylim(-1.1 * omega0 * float(deck['a0']), 1.1 * omega0 * float(deck['a0']))
    np.atleast_1d(axes)[-1].set_xlabel('x  [c / omega_p]')
    np.atleast_1d(axes)[0].set_title('E_z (shaded: plasma slab)')
    fig.tight_layout()
    out = os.path.join(run, 'laser_Ez.png')
    fig.savefig(out, dpi=120)
    print('wrote', out)


if __name__ == '__main__':
    main()
