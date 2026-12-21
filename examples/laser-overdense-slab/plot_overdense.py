#!/usr/bin/env python3
"""Plot and check the focused-laser / overdense-slab example.

Reads the openPMD/HDF5 output of UPIC-EMMA (EMF/, e-CURRENT/) and the energy
histories in results/, and writes

  overdense_Ez.png     the laser field E_z(x, y) at four times: the beam
                       focusing onto the slab, at the slab, reflecting, and
                       the reflected beam leaving
  overdense_check.png  three checks against theory:
                       (a) width of the incident beam against the Gaussian
                           beam w(x) = w0 sqrt(1 + ((x - xfocal)/zR)^2)
                       (b) the field inside the slab against the skin depth
                       (c) field and plasma energy against time, and the
                           reflectivity

Theory (units c = omega_p = 1, omega_p of the box-averaged density; n is the
slab density, ax the particle-shape smoothing length of the code):
  Gaussian beam  w0 = FWHMs / sqrt(2 ln 2), zR = omega0 w0^2 / 2
  skin depth     1/kappa with kappa^2 = n exp((kappa ax)^2) - omega0^2
                 (cold plasma, n > omega0^2; without smoothing
                 kappa = sqrt(n - omega0^2))
  reflectivity   ~ 1 for a cold overdense plasma at low intensity

With --tmin/--tmax it also writes

  overdense_Ez_late.png  E_z(x, y) at up to --panels dumps between tmin and
                         tmax, with the edge of the slab's electrons (half the
                         initial slab density) drawn as a black contour
  overdense_Ez_movie.gif (with --movie) one frame per dump in that window;
                         also overdense_Ez_movie.mp4 if ffmpeg is installed

Usage:  python3 plot_overdense.py [run folder] [--tmin T] [--tmax T]
                                  [--panels N] [--movie] [--fps F]
        (the run folder must contain input_deck, EMF/, e-CURRENT/, results/;
         default: current folder)
Examples:
        python3 plot_overdense.py run                       # as before
        python3 plot_overdense.py run --tmin 100            # t >= 100, 6 panels
        python3 plot_overdense.py run --tmin 100 --movie    # plus a movie
        python3 plot_overdense.py run --tmin 0 --movie      # movie of the whole run
Needs:  numpy, h5py, matplotlib (and ffmpeg for the .mp4)
"""
import argparse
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
    """Return (iteration, time, {record: 2-D array[y, x]})."""
    with h5py.File(fname, 'r') as h:
        it = list(h['data'].keys())[0]
        grp = h['data'][it]
        mesh = grp['fields'] if 'fields' in grp else grp[list(grp.keys())[0]]
        return int(it), {r: mesh[r][()] for r in records}


def grid_size(deck):
    """Number of cells: #nx/#ny, or 2**indx/2**indy."""
    nx = int(deck['nx']) if 'nx' in deck else 2**int(float(deck['indx']))
    ny = int(deck['ny']) if 'ny' in deck else 2**int(float(deck['indy']))
    return nx, ny


def energy(run, name):
    """(t, value) of results/<name>.dat, or None if missing or empty."""
    p = os.path.join(run, 'results', name + '.dat')
    if not os.path.exists(p) or os.path.getsize(p) == 0:
        return None
    a = np.loadtxt(p)
    return a[:, 0], a[:, 1]


def time_step(run, deck, last_it):
    """Time step: from the time column of results/Uel.dat (one row per step),
    else assume the last dump is at t_end."""
    p = os.path.join(run, 'results', 'Uel.dat')
    if os.path.exists(p) and os.path.getsize(p) > 0:
        t = np.loadtxt(p, usecols=0)
        if t.size > 2:
            return float(np.median(np.diff(t)))
    return float(deck['t_end']) / last_it


def parse_args():
    ap = argparse.ArgumentParser(description='Plot the overdense-slab example.')
    ap.add_argument('run', nargs='?', default='.', help='run folder (default: .)')
    ap.add_argument('--tmin', type=float, default=None,
                    help='also plot E_z at dumps with t >= tmin')
    ap.add_argument('--tmax', type=float, default=None,
                    help='latest time for --tmin (default: the last dump)')
    ap.add_argument('--panels', type=int, default=6,
                    help='number of snapshots in overdense_Ez_late.png (default 6)')
    ap.add_argument('--movie', action='store_true',
                    help='also write a movie of every dump in [tmin, tmax]')
    ap.add_argument('--fps', type=float, default=4, help='movie frames per second')
    return ap.parse_args()


def main():
    args = parse_args()
    run = args.run
    deck = read_deck(os.path.join(run, 'input_deck'))
    dx, dy = float(deck['Delta_x']), float(deck['Delta_y'])
    nx, ny = grid_size(deck)
    omega0, a0 = float(deck['omega0']), float(deck['a0'])
    fwhms, xf, yf = float(deck['FWHMs']), float(deck['xfocal']), float(deck['yfocal'])
    t_end, smooth = float(deck['t_end']), float(deck.get('ax', 0.0))
    affp = dx * dy / (float(deck['NpicX']) * float(deck['NpicY']) * float(deck['den_me']))
    x = np.arange(nx) * dx
    y = np.arange(ny) * dy

    files = sorted(glob.glob(os.path.join(run, 'EMF', 'EandB*.h5')))
    if len(files) < 2:
        sys.exit('no EMF/EandB*.h5 files found in ' + run)
    rho_files = sorted(glob.glob(os.path.join(run, 'e-CURRENT', 'currents*.h5')))
    last_it = read_fields(files[-1], ['E3'])[0]
    dt = time_step(run, deck, last_it)

    # ---- slab from the initial electron density --------------------------
    _, f0 = read_fields(rho_files[0], ['rho'])
    n_init = -f0['rho'].mean(axis=0) * affp
    inside = n_init > 0.5 * n_init.max()
    x_s, x_e = x[inside].min(), x[inside].max()
    n0 = n_init[inside].mean()
    x_ant = float(deck['L_PML']) + 5 * dx     # antenna column (PML along x)

    # ---- theory ----------------------------------------------------------
    w0 = fwhms / np.sqrt(2 * np.log(2))
    zr = 0.5 * omega0 * w0**2
    kappa = np.sqrt(max(n0 - omega0**2, 1e-12))
    for _ in range(50):
        kappa = np.sqrt(max(n0 * np.exp((kappa * smooth)**2) - omega0**2, 1e-12))
    delta = 1 / kappa
    print(f'slab: {x_s:.1f} < x < {x_e:.1f}, density n = {n0:.2f} = '
          f'{n0 / omega0**2:.2f} n_c')
    print(f'theory: w0 = {w0:.2f}, zR = {zr:.1f}, skin depth = {delta:.3f} '
          f'(no smoothing: {1 / np.sqrt(n0 - omega0**2):.3f})')

    # ---- every dump --------------------------------------------------------
    snaps = []
    on_axis = np.abs(y - yf) <= 1.0
    for f in files:
        it, fl = read_fields(f, ['E3'])
        snaps.append(dict(t=it * dt, it=it, ez=fl['E3']))
    print(f'{len(snaps)} dumps, t = {snaps[0]["t"]:.0f} to {snaps[-1]["t"]:.0f}')

    # (a) width of the incident beam, in bins one wavelength long along x.
    # A bin is used while no reflected light can have come back to it
    # (t < 2 x_s - x_antenna - x_bin) and only if it holds at least 20% of
    # the largest bin energy of all these dumps (the noise sets the width of
    # nearly empty bins).
    lam0 = 2 * np.pi / omega0
    edges = np.arange(x_ant + 2 * lam0, x_s - 2, lam0)
    cand = []
    for s in snaps:
        i2 = s['ez']**2
        for lo in edges:
            if s['t'] > 2 * x_s - x_ant - (lo + lam0):
                continue
            iy = i2[:, (x >= lo) & (x < lo + lam0)].sum(axis=1)
            cand.append((lo + 0.5 * lam0, iy))
    big = max((iy.sum() for _, iy in cand), default=0.0)
    widths = []
    for xb, iy in cand:
        if iy.sum() < 0.2 * big:
            continue
        yc = np.sum(y * iy) / np.sum(iy)
        w = 2 * np.sqrt(np.sum((y - yc)**2 * iy) / np.sum(iy))  # I ~ exp(-2y^2/w^2)
        widths.append((xb, w))
    if widths:
        wa = np.array(widths)
        wt = w0 * np.sqrt(1 + ((wa[:, 0] - xf) / zr)**2)
        dev = wa[:, 1] / wt - 1
        near = wa[:, 0] > x_s - zr / 2
        print(f'beam width: {len(wa)} samples between x = {wa[:, 0].min():.0f} and '
              f'{wa[:, 0].max():.0f}, rms deviation from w(x) {np.sqrt(np.mean(dev**2)):.1%}; '
              f'near focus (x > {x_s - zr / 2:.0f}): {wa[near, 1].mean():.2f} '
              f'(theory {wt[near].mean():.2f})')

    # (b) field inside the slab: largest |Ez| on axis over all dumps
    env = np.max([np.abs(s['ez'][on_axis].mean(axis=0)) for s in snaps], axis=0)
    fit = (x >= x_s) & (x <= x_s + 3 * delta)
    slope = np.polyfit(x[fit] - x_s, np.log(env[fit] + 1e-30), 1)[0]
    print(f'measured skin depth (fit over {3 * delta:.2f} from the surface): '
          f'{-1 / slope:.3f}')

    # (c) energies: field energy in the box with the whole incident pulse in
    # vacuum, and after the reflection has left the slab, before it reaches
    # the left PML
    uel, uma, uk = energy(run, 'Uel'), energy(run, 'Uma'), energy(run, 'Uk')
    refl = None
    if uel is not None and uma is not None:
        te, ufield = uel[0], uel[1] + uma[1]
        pulse_len = float(deck['FWHMt'])
        # incident: all launched (t > pulse_len), head not yet at the slab;
        # reflected: tail 3 units off the slab, head not yet in the left PML
        t_in = x_s - x_ant - 2
        t_out = x_s - x_ant + pulse_len + 3
        if t_in < pulse_len or t_out > 2 * x_s - x_ant - float(deck['L_PML']):
            print('pulse too long for this box: the reflectivity check is not meaningful')
        i_in, i_out = np.searchsorted(te, t_in), np.searchsorted(te, t_out)
        if i_out < te.size:
            refl = ufield[i_out] / ufield[i_in]
            print(f'field energy: {ufield[i_in]:.4g} at t = {te[i_in]:.0f} (incident), '
                  f'{ufield[i_out]:.4g} at t = {te[i_out]:.0f} (reflected): '
                  f'reflectivity {refl:.3f}')
            if uk is not None:
                print(f'plasma kinetic energy at t = {uk[0][-1]:.0f}: {uk[1][-1]:.4g} '
                      f'({uk[1][-1] / ufield[i_in]:.2%} of the incident energy)')
        else:
            print(f'run too short for the reflectivity: needs t >= {t_out:.0f}')

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    # ---- figure 1: Ez(x, y) snapshots --------------------------------------
    t_hit = x_s - x_ant + 0.5 * float(deck['FWHMt'])
    wanted = [t_hit - 20, t_hit, t_hit + 12, t_hit + 30]
    pick = [min(snaps, key=lambda s: abs(s['t'] - tw)) for tw in wanted]
    emax = 1.2 * a0 * omega0
    fig, axs = plt.subplots(2, 2, figsize=(10, 6.2), sharex=True, sharey=True,
                            constrained_layout=True)
    for ax, s in zip(axs.flat, pick):
        im = ax.imshow(s['ez'], origin='lower', extent=[0, nx * dx, 0, ny * dy],
                       cmap='RdBu_r', vmin=-emax, vmax=emax, aspect='auto',
                       interpolation='nearest')
        ax.axvspan(x_s, x_e, color='0.3', alpha=0.15, lw=0)
        ax.set_title(f"t = {s['t']:.0f}", loc='left')
    for ax in axs[1]:
        ax.set_xlabel('x  (c/$\\omega_p$)')
    for ax in axs[:, 0]:
        ax.set_ylabel('y  (c/$\\omega_p$)')
    fig.colorbar(im, ax=axs, shrink=0.8, label='$E_z$  (m c $\\omega_p$/e)')
    fig.suptitle(f'Focused laser ($\\omega_0$ = {omega0:g}, $a_0$ = {a0:g}) on a slab '
                 f'of {n0 / omega0**2:.2f} $n_c$ (shaded)', x=0.02, ha='left')
    fig.savefig(os.path.join(run, 'overdense_Ez.png'), dpi=150)
    plt.close(fig)

    # ---- figure 2: checks --------------------------------------------------
    fig, axs = plt.subplots(1, 3, figsize=(13, 3.8), constrained_layout=True)
    ax = axs[0]
    xs = np.linspace(x_ant, x_s, 200)
    ax.plot(xs, w0 * np.sqrt(1 + ((xs - xf) / zr)**2), 'k-', lw=1,
            label='Gaussian beam theory')
    if widths:
        ax.plot(*np.array(widths).T, 'o', color='C1', label='simulation')
    ax.set_xlabel('x  (c/$\\omega_p$)')
    ax.set_ylabel('beam width w  (c/$\\omega_p$)')
    ax.set_title('(a) incident beam focusing onto the slab', loc='left')
    ax.legend(frameon=False)

    ax = axs[1]
    zoom = (x > x_s - 4) & (x < x_s + 2.5)
    ax.semilogy(x[zoom] - x_s, env[zoom], '-', color='C0', label='max |$E_z$| on axis')
    xi = np.linspace(0, 2.5, 50)
    ax.semilogy(xi, env[np.argmin(np.abs(x - x_s))] * np.exp(-xi / delta), 'k--', lw=1,
                label=f'exp(-x/{delta:.2f}), skin depth')
    ax.axvline(0, color='0.5', lw=0.8)
    ax.set_xlabel('x - slab surface  (c/$\\omega_p$)')
    ax.set_ylabel('field')
    ax.set_title('(b) field inside the slab', loc='left')
    ax.legend(frameon=False, loc='lower left')

    ax = axs[2]
    if uel is not None and uma is not None:
        ax.plot(te, ufield, color='C0', label='field energy in box')
        if uk is not None:
            ax.plot(uk[0], uk[1], color='C3', label='plasma kinetic energy')
        if refl is not None:
            ax.plot([te[i_in], te[i_out]], [ufield[i_in], ufield[i_out]], 'ko', ms=4)
            ax.text(0.5, 0.78, f'reflectivity {refl:.3f}\n(energy at the two dots)',
                    transform=ax.transAxes, ha='center', va='top')
    ax.set_xlabel('t  (1/$\\omega_p$)')
    ax.set_ylabel('energy  (code units)')
    ax.set_title('(c) energy', loc='left')
    ax.legend(frameon=False, loc='center', bbox_to_anchor=(0.5, 0.42))
    fig.savefig(os.path.join(run, 'overdense_check.png'), dpi=150)
    plt.close(fig)
    print('wrote', os.path.join(run, 'overdense_Ez.png'), 'and',
          os.path.join(run, 'overdense_check.png'))

    if args.tmin is None and not args.movie:
        return
    late_plots(args, run, deck, snaps, x, y, dx, dy, nx, ny, x_s, x_e, n0,
               omega0, a0, affp, plt)


def electron_density(run, it, affp):
    """Electron density n_e(y, x) at iteration it, or None if not dumped."""
    p = os.path.join(run, 'e-CURRENT', f'currents{it:08d}.h5')
    if not os.path.exists(p):
        return None
    return -read_fields(p, ['rho'])[1]['rho'] * affp


def late_plots(args, run, deck, snaps, x, y, dx, dy, nx, ny, x_s, x_e, n0,
               omega0, a0, affp, plt):
    """E_z snapshots (and a movie) for the dumps with tmin <= t <= tmax."""
    tmin = args.tmin if args.tmin is not None else 0.0
    tmax = args.tmax if args.tmax is not None else np.inf
    win = [s for s in snaps if tmin - 1e-6 <= s['t'] <= tmax + 1e-6]
    if not win:
        print(f'no dumps with {tmin:g} <= t <= {tmax:g}: the last dump is at '
              f't = {snaps[-1]["t"]:.1f} (t_end in the deck is {deck["t_end"]}); '
              f'the run may have stopped early, see its log')
        return
    emax = 1.2 * a0 * omega0
    ext = [0, nx * dx, 0, ny * dy]
    title = (f'Focused laser ($\\omega_0$ = {omega0:g}, $a_0$ = {a0:g}) on a slab of '
             f'{n0 / omega0**2:.2f} $n_c$; black: slab edge ($n_e$ = $n_0$/2)')

    def draw(ax, s):
        im = ax.imshow(s['ez'], origin='lower', extent=ext, cmap='RdBu_r',
                       vmin=-emax, vmax=emax, aspect='auto', interpolation='nearest')
        ne = electron_density(run, s['it'], affp)
        if ne is not None:
            ax.contour(x, y, ne, levels=[0.5 * n0], colors='k', linewidths=0.8)
        else:
            ax.axvspan(x_s, x_e, color='0.3', alpha=0.15, lw=0)
        return im

    # snapshots, evenly spread over the window
    npan = max(1, min(args.panels, len(win)))
    idx = np.unique(np.round(np.linspace(0, len(win) - 1, npan)).astype(int))
    pick = [win[i] for i in idx]
    ncol = 2 if len(pick) > 1 else 1
    nrow = (len(pick) + ncol - 1) // ncol
    fig, axs = plt.subplots(nrow, ncol, figsize=(10, 2.9 * nrow + 0.6), sharex=True,
                            sharey=True, constrained_layout=True, squeeze=False)
    for ax in axs.flat[len(pick):]:
        ax.set_visible(False)
    for ax, s in zip(axs.flat, pick):
        im = draw(ax, s)
        ax.set_title(f"t = {s['t']:.0f}", loc='left')
    for ax in axs[-1]:
        ax.set_xlabel('x  (c/$\\omega_p$)')
    for ax in axs[:, 0]:
        ax.set_ylabel('y  (c/$\\omega_p$)')
    fig.colorbar(im, ax=axs, shrink=0.8, label='$E_z$  (m c $\\omega_p$/e)')
    fig.suptitle(title, x=0.02, ha='left', fontsize=10)
    out = os.path.join(run, 'overdense_Ez_late.png')
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f'wrote {out}: {len(pick)} dumps, t = {pick[0]["t"]:.0f} to {pick[-1]["t"]:.0f}')

    if not args.movie:
        return
    from matplotlib import animation
    fig, ax = plt.subplots(figsize=(9, 4.2), constrained_layout=True)
    fig.colorbar(draw(ax, win[0]), ax=ax, label='$E_z$  (m c $\\omega_p$/e)')

    def frame(i):
        ax.clear()
        draw(ax, win[i])
        ax.set_xlabel('x  (c/$\\omega_p$)')
        ax.set_ylabel('y  (c/$\\omega_p$)')
        ax.set_title(f"t = {win[i]['t']:.1f}", loc='left')
        fig.suptitle(title, x=0.02, ha='left', fontsize=9)
        return []

    ani = animation.FuncAnimation(fig, frame, frames=len(win), blit=False)
    gif = os.path.join(run, 'overdense_Ez_movie.gif')
    ani.save(gif, writer=animation.PillowWriter(fps=args.fps), dpi=100)
    print(f'wrote {gif}: {len(win)} frames, t = {win[0]["t"]:.0f} to {win[-1]["t"]:.0f}')
    if animation.writers.is_available('ffmpeg'):
        mp4 = os.path.join(run, 'overdense_Ez_movie.mp4')
        ani.save(mp4, writer=animation.FFMpegWriter(fps=args.fps), dpi=150)
        print('wrote', mp4)
    plt.close(fig)


if __name__ == '__main__':
    main()
