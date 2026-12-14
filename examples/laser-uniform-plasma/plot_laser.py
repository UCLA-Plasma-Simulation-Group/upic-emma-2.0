#!/usr/bin/env python3
"""Plot and check the laser examples: the laser pulse and the plasma wake it drives.

Reads the openPMD/HDF5 output of UPIC-EMMA (EMF/ and e-CURRENT/) and writes

  laser_Ez.png  the laser field E_z(x) at every dump
  wake.png      the wake field E_x(x) at every dump, over the laser envelope
  wake_zoom.png laser E_z, wake E_x and electron density perturbation
                dn/n0 around the pulse, at the last dump with the pulse
                well inside the plasma

and compares with cold-plasma theory (units c = omega_p = 1, omega_p of the
box-averaged density):
  laser   omega0^2 = k^2 + n s(k)^2, group velocity d(omega)/dk
  wake    wavelength 2 pi v_phase / omega_pe, with v_phase = v_group
where n is the slab density, omega_pe = sqrt(n) s(k_p) and
s(k) = exp(-(k ax)^2/2) is the particle-shape (smoothing) factor of the code.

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


def read_fields(fname, records):
    """Return (iteration, {record: 2-D array[y, x]}) for openPMD mesh records."""
    with h5py.File(fname, 'r') as h:
        it = list(h['data'].keys())[0]
        grp = h['data'][it]
        mesh = grp['fields'] if 'fields' in grp else grp[list(grp.keys())[0]]
        return int(it), {r: mesh[r][()] for r in records}


def zero_crossings(x, e):
    """Positions where e(x) changes sign, interpolated linearly."""
    i = np.where(np.sign(e[1:]) != np.sign(e[:-1]))[0]
    return x[i] + (x[1] - x[0]) * e[i] / (e[i] - e[i + 1])


def wavenumber(x, e, x_lo, x_hi):
    """Wavenumber from the zero crossings of e(x) between x_lo and x_hi."""
    zc = zero_crossings(x, e)
    zc = zc[(zc > x_lo) & (zc < x_hi)]
    return np.pi / np.mean(np.diff(zc)) if len(zc) > 3 else np.nan


def envelope(e, x, wavelength):
    """Envelope of an oscillating field: running maximum of |e| over one wavelength."""
    w = max(1, int(round(wavelength / (x[1] - x[0]))))
    pad = np.pad(np.abs(e), w // 2, mode='edge')
    return np.array([pad[i:i + w].max() for i in range(e.size)])


def main():
    run = sys.argv[1] if len(sys.argv) > 1 else '.'
    deck = read_deck(os.path.join(run, 'input_deck'))
    dx, dy = float(deck['Delta_x']), float(deck['Delta_y'])
    omega0 = float(deck['omega0'])
    a0 = float(deck['a0'])
    t_end = float(deck['t_end'])
    smooth = float(deck.get('ax', 0.0))
    # deposited charge -> density in units of the box-averaged density
    affp = dx * dy / (float(deck['NpicX']) * float(deck['NpicY']) * float(deck['den_me']))

    files = sorted(glob.glob(os.path.join(run, 'EMF', 'EandB*.h5')))
    if not files:
        sys.exit('no EMF/EandB*.h5 files found in ' + run)
    rho_files = {int(re.findall(r'(\d+)\.h5$', f)[0]): f
                 for f in glob.glob(os.path.join(run, 'e-CURRENT', 'currents*.h5'))}
    last_it = read_fields(files[-1], ['E3'])[0]

    # initial electron density (deposited charge is -n), averaged over y
    _, f0 = read_fields(rho_files[min(rho_files)], ['rho'])
    n_init = -f0['rho'].mean(axis=0) * affp
    x = np.arange(n_init.size) * dx
    inside = n_init > 0.5 * n_init.max()
    x_lo, x_hi = x[inside].min(), x[inside].max()
    n0 = n_init[inside].mean()

    # ---- theory -------------------------------------------------------------
    k_th = np.sqrt(omega0**2 - n0)
    for _ in range(50):
        k_th = np.sqrt(omega0**2 - n0 * np.exp(-(k_th * smooth)**2))
    vg_th = k_th * (1.0 - smooth**2 * n0 * np.exp(-(k_th * smooth)**2)) / omega0
    wpe = np.sqrt(n0)
    for _ in range(50):
        wpe = np.sqrt(n0) * np.exp(-(wpe / vg_th * smooth)**2 / 2)
    lam_wake = 2 * np.pi * vg_th / wpe
    print(f'plasma slab: {x_lo:.1f} < x < {x_hi:.1f}, density n = {n0:.3f}, '
          f'omega_pe = {wpe:.3f}')
    print(f'theory, laser : k = {k_th:.3f} (no smoothing: {np.sqrt(omega0**2 - n0):.3f}),'
          f' v_group = {vg_th:.3f}')
    print(f'theory, wake  : wavelength = {lam_wake:.3f} (2 pi v_group / omega_pe)')

    # ---- read every dump ------------------------------------------------------
    snaps = []
    for f in files:
        it, fl = read_fields(f, ['E1', 'E3'])
        t = t_end * it / last_it          # dumps are equally spaced in time
        ez, ex = fl['E3'].mean(axis=0), fl['E1'].mean(axis=0)
        if it in rho_files:
            n_e = -read_fields(rho_files[it], ['rho'])[1]['rho'].mean(axis=0) * affp
            dn = np.where(inside, n_e / n0 - 1.0, 0.0)
        else:
            dn = np.zeros_like(ez)
        peak = np.sum(x * ez**2) / np.sum(ez**2) if np.any(ez) else 0.0  # pulse centroid
        k = wavenumber(x, ez, max(x_lo, peak - 6), min(x_hi, peak + 6))
        snaps.append(dict(t=t, ez=ez, ex=ex, dn=dn, peak=peak, k=k))

    # ---- laser ----------------------------------------------------------------
    for s in snaps:
        where = 'plasma' if x_lo + 6 < s['peak'] < x_hi - 6 else 'edge/vacuum'
        print(f"t = {s['t']:5.1f}  max |Ez| = {np.abs(s['ez']).max():.4f}, "
              f"centroid x = {s['peak']:5.1f}  ({where})  k = {s['k']:.3f}")
    in_slab = [s for s in snaps if x_lo + 6 < s['peak'] < x_hi - 6]
    if len(in_slab) >= 2:
        vg = np.polyfit([s['t'] for s in in_slab], [s['peak'] for s in in_slab], 1)[0]
        print(f"measured, laser: k = {np.nanmean([s['k'] for s in in_slab]):.3f}, "
              f"v_group = {vg:.3f}")

    # ---- wake: the last dump with at least two wake periods behind the pulse --
    # measured between one wake wavelength past the slab edge (edge ringing) and
    # the tail of the pulse (inside it E_x also oscillates at 2 omega0)
    lam0 = 2 * np.pi / omega0
    half_len = 0.5 * float(deck['FWHMt']) * vg_th + lam0
    zoom = None
    for s in snaps:
        if s['peak'] - half_len - (x_lo + lam_wake) > 2 * lam_wake and s['peak'] < x_hi - half_len:
            zoom = s
    if zoom is not None:
        behind_lo, behind_hi = x_lo + lam_wake, zoom['peak'] - half_len
        sel = (x > behind_lo) & (x < behind_hi)
        zc = zero_crossings(x[sel], zoom['ex'][sel])
        lam_meas = 2 * np.mean(np.diff(zc)) if len(zc) > 3 else np.nan
        print(f"measured, wake (t = {zoom['t']:.0f}): wavelength = {lam_meas:.3f}, "
              f"max |Ex| = {np.abs(zoom['ex'][sel]).max():.4f}, "
              f"max |dn/n0| = {np.abs(zoom['dn'][sel]).max():.4f}")
    else:
        print('wake: no dump has the pulse far enough inside the plasma to measure it')

    # ---- figures --------------------------------------------------------------
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    def stack(title, fname, draw):
        fig, axes = plt.subplots(len(snaps), 1, sharex=True,
                                 figsize=(8, 1.2 * len(snaps) + 1))
        for a, s in zip(np.atleast_1d(axes), snaps):
            a.axvspan(x_lo, x_hi, color='0.93', lw=0)
            draw(a, s)
            a.set_ylabel(f"t = {s['t']:.0f}", rotation=0, ha='right', va='center')
        np.atleast_1d(axes)[-1].set_xlabel('x  [c / omega_p]')
        np.atleast_1d(axes)[0].set_title(title)
        fig.tight_layout()
        out = os.path.join(run, fname)
        fig.savefig(out, dpi=120)
        plt.close(fig)
        print('wrote', out)

    lim_ez = 1.1 * omega0 * a0
    lim_ex = 1.1 * max(max(np.abs(s['ex']).max() for s in snaps), 1e-12)

    def draw_laser(a, s):
        a.plot(x, s['ez'], lw=0.8, color='C0')
        a.set_ylim(-lim_ez, lim_ez)

    def draw_wake(a, s):
        env = envelope(s['ez'], x, lam0) / lim_ez * lim_ex
        a.fill_between(x, -env, env, color='0.75', lw=0)
        a.plot(x, s['ex'], lw=0.9, color='C0')
        a.set_ylim(-lim_ex, lim_ex)

    stack('E_z, laser (shaded: plasma slab)', 'laser_Ez.png', draw_laser)
    stack(f'E_x, wake (blue), over the laser envelope (grey, scaled); '
          f'max |E_x| = {lim_ex / 1.1:.3g}', 'wake.png', draw_wake)

    if zoom is not None:
        lo, hi = max(x_lo - 2, zoom['peak'] - 6 * lam_wake), min(x_hi + 2, zoom['peak'] + 2 * lam_wake)
        m = (x > lo) & (x < hi)
        fig, axes = plt.subplots(3, 1, sharex=True, figsize=(8, 6.5))
        axes[0].plot(x[m], zoom['ez'][m], lw=0.7, color='0.35')
        axes[0].set_ylabel('E_z\nlaser')
        axes[1].plot(x[m], zoom['ex'][m], lw=1.0, color='C0')
        axes[1].axhline(0, color='0.6', lw=0.5)
        axes[1].set_ylabel('E_x\nwake')
        axes[2].plot(x[m], zoom['dn'][m], lw=1.0, color='C0')
        axes[2].axhline(0, color='0.6', lw=0.5)
        axes[2].set_ylabel('dn / n0\nelectrons')
        # one theoretical wake wavelength, drawn behind the pulse
        x1 = zoom['peak'] - half_len
        axes[1].annotate('', xy=(x1 - lam_wake, 0), xytext=(x1, 0),
                         arrowprops=dict(arrowstyle='<->', color='C3', lw=1))
        axes[1].text(x1 - lam_wake / 2, 0.08 * np.abs(zoom['ex'][m]).max(),
                     f'theory {lam_wake:.2f}', color='C3', ha='center', va='bottom')
        for a in axes:
            a.axvspan(max(lo, x_lo), min(hi, x_hi), color='0.93', lw=0, zorder=0)
        axes[0].set_title(f"Laser and wake at t = {zoom['t']:.0f}: wake wavelength "
                          f"{lam_meas:.2f} measured, {lam_wake:.2f} expected")
        axes[2].set_xlabel('x  [c / omega_p]')
        fig.tight_layout()
        out = os.path.join(run, 'wake_zoom.png')
        fig.savefig(out, dpi=120)
        plt.close(fig)
        print('wrote', out)


if __name__ == '__main__':
    main()
