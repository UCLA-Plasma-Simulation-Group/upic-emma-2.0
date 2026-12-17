#!/usr/bin/env python3
"""Plot a upic-es run (electrostatic code): driven plasma wave or two-stream.

Reads the run folder (input_deck, results/es_mode.dat, results/es_energy.dat,
EMF/EandB*.h5, results/phase_x_px_ele_*.bin) and writes es_summary.png:

  (a) amplitude of the diagnostic mode (k = 2 pi modes/nx, ky = 0) of E_x
      against time, with linear theory:
        pulsed driver (#t_drive > 0): linear Landau damping of the free wave
            after the driver stops, and the fitted frequency and decay rate
        driven wave (e0 > 0): steady-state response |E_self| = |1/eps - 1|
            times the drive of that mode (e0 times the y-average of the
            transverse profile), eps(k, omega0) the kinetic (Maxwellian)
            dielectric function
        two-stream (counter_stream): cold-beam growth rate
  (b) energies: field energy, and the change of kinetic and total energy
  (c) E_x(x, y) at the chosen dump (self-consistent field, driver excluded)
  (d) electron phase space x-vx at the chosen dump

Usage:  python3 plot_es.py [run folder] [--time T]
        (default: current folder, last dump)
Needs:  numpy, h5py, matplotlib; scipy for the kinetic theory of a driven
        wave (optional)
"""
import argparse
import glob
import os
import re

import h5py
import numpy as np


def read_deck(path):
    deck = {}
    with open(path) as f:
        for line in f:
            m = re.match(r'#(\w+)\s+(\S.*)$', line.strip())
            if m:
                deck[m.group(1)] = m.group(2).strip()
    return deck


def flag(deck, key):
    return deck.get(key, '.false.').lower().startswith('.t')


def langmuir(k, vt, omega0):
    """(Langmuir root, E_self/E_drive at omega0) from kinetic theory, or None."""
    try:
        from scipy.special import wofz
        from scipy.optimize import fsolve
    except ImportError:
        return None
    kl = k * vt

    def eps(w):
        z = w / (np.sqrt(2) * kl)
        return 1 + (1 + z * 1j * np.sqrt(np.pi) * wofz(z)) / kl**2

    def f(v):
        e = eps(v[0] + 1j * v[1])
        return [e.real, e.imag]

    r = fsolve(f, [np.sqrt(1 + 3 * kl**2), -0.01])
    return r[0] + 1j * r[1], 1 / eps(omega0) - 1


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('run', nargs='?', default='.')
    ap.add_argument('--time', type=float, default=None,
                    help='time of the snapshots (c), (d); default: last dump')
    args = ap.parse_args()
    run = args.run
    deck = read_deck(os.path.join(run, 'input_deck'))
    nx = int(deck['nx']) if 'nx' in deck else 2**int(deck['indx'])
    ny = int(deck['ny']) if 'ny' in deck else 2**int(deck['indy'])
    dy, dt = float(deck['Delta_y']), float(deck['dt'])
    vt, v0 = float(deck['ptx']), float(deck['px0'])
    e0, modes = float(deck.get('e0', 0)), int(deck.get('modes', 0))
    omega0, w0 = float(deck.get('omega0', 0)), float(deck.get('w0', 0))
    t_drive = float(deck.get('t_drive', 0))
    pulsed = (e0 != 0) and (t_drive > 0)

    mo = np.loadtxt(os.path.join(run, 'results', 'es_mode.dat'))
    with open(os.path.join(run, 'results', 'es_mode.dat')) as f:
        hdr = f.readline()
    k = float(hdr.split('k =')[1])
    m = int(hdr.split()[2].rstrip(','))
    t = mo[:, 0]
    ek = mo[:, 1] + 1j * mo[:, 2]
    amp = 2 * np.abs(ek)
    en = np.loadtxt(os.path.join(run, 'results', 'es_energy.dat'))
    print(f'mode {m}: k = {k:.4f}, k lambda_De = {k * vt:.4f}; run to t = {t[-1]:.1f}')
    print(f'energy: total changed by {(en[-1, 4] - en[0, 4]) / en[0, 4]:+.2%}; '
          f'largest field energy {en[:, 1].max() / en[0, 4]:.2%} of the total')

    theory = None
    # the mode ky = 0 sees the y-average of the driver profile
    yy = np.arange(ny) * dy
    gbar = np.mean(np.exp(-((yy - 0.5 * ny * dy) / w0)**2)) if w0 > 0 else 1.0
    edrv = e0 * gbar
    decay = None
    if pulsed and modes == m and vt > 0:
        lt = langmuir(k, vt, omega0)
        root = lt[0] if lt is not None else None
        # free oscillation after the driver stops: decay rate from |E_k|,
        # frequency from the phase of E_k (E_k ~ exp(-i omega t))
        a0i = np.argmax(t >= t_drive + 1.0)
        span = 40.0 if root is None else min(3.0 / abs(root.imag), 0.5 * (t[-1] - t[a0i]))
        w = (t >= t[a0i]) & (t <= t[a0i] + span)
        g = np.polyfit(t[w], np.log(amp[w]), 1)[0]
        om = -np.polyfit(t[w], np.unwrap(np.angle(ek[w])), 1)[0]
        print(f'driver on for t < {t_drive:g} (e0 = {e0:g}); free oscillation fitted over '
              f't = {t[w][0]:.0f} to {t[w][-1]:.0f}: omega = {om:.4f}, gamma = {g:.4f}')
        if root is not None:
            print(f'kinetic theory (linear Landau damping): omega = {root.real:.4f}, '
                  f'gamma = {root.imag:.4f}')
            decay = (t[a0i], amp[a0i], root.imag)
        amax = amp.max()
        print(f'largest mode amplitude {amax:.3g} at t = {t[np.argmax(amp)]:.1f}; trapping '
              f'frequency sqrt(k E) = {np.sqrt(k * amax):.3f}' +
              (f' (|gamma_L| = {abs(root.imag):.3f})' if root is not None else ''))
    if e0 != 0 and modes == m and not pulsed:
        lt = langmuir(k, vt, omega0) if vt > 0 else None
        if vt == 0:
            r = 1 / (omega0**2 - 1)
            print(f'cold plasma: E_self/E_drive = 1/(omega0^2 - 1) = {r:+.4f}')
            theory = ('linear steady state (cold)', abs(r) * edrv)
        elif lt is not None:
            root, r = lt
            print(f'kinetic theory: Langmuir root omega = {root.real:.4f}{root.imag:+.4f}i; '
                  f'at omega0 = {omega0:g}: |E_self/E_drive| = {abs(r):.3f}')
            theory = ('linear steady state (kinetic)', abs(r) * edrv)
        # measured steady response at late times: amplitude of the omega0 part
        late = t > 0.6 * t[-1]
        a = np.linalg.lstsq(np.exp(-1j * omega0 * t[late])[:, None], ek[late],
                            rcond=None)[0][0]
        if w0 > 0:
            print(f'w0 = {w0:g}: the mode ky = 0 sees the y-averaged drive '
                  f'{gbar:.3f} e0 = {edrv:.4g}')
        print(f'measured |E_k| at omega0 over t > {0.6 * t[-1]:.0f}: {2 * abs(a):.4g}, '
              f'linear theory {theory[1]:.4g}' if theory else '')
    growth = None
    if flag(deck, 'counter_stream') and v0 != 0:
        a2 = (k * v0)**2
        u = ((2 * a2 + 1) - np.sqrt(8 * a2 + 1)) / 2
        if u < 0:
            growth = np.sqrt(-u)
            noise = np.median(amp[(t > 1) & (t < 5)])
            i1 = np.argmax(amp > 30 * noise)
            i2 = np.argmax(amp > amp.max() / 30)
            if i2 > i1 + 5:
                g = np.polyfit(t[i1:i2], np.log(amp[i1:i2]), 1)[0]
                print(f'two-stream: cold-beam theory gamma = {growth:.4f}, measured '
                      f'{g:.4f} (fit t = {t[i1]:.0f} to {t[i2]:.0f})')

    # dumps
    files = sorted(glob.glob(os.path.join(run, 'EMF', 'EandB*.h5')))
    if not files:
        raise SystemExit('no EMF/EandB*.h5 dumps in ' + run)
    its = [int(re.findall(r'(\d+)\.h5$', f)[0]) for f in files]
    tw = args.time if args.time is not None else its[-1] * dt
    i = int(np.argmin(np.abs(np.array(its) * dt - tw)))
    with h5py.File(files[i]) as h:
        it = list(h['data'])[0]
        g = h['data'][it]
        mesh = g['fields'] if 'fields' in g else g[list(g)[0]]
        ex = mesh['E1'][()]
    ts = its[i] * dt
    ps = os.path.join(run, 'results', f'phase_x_px_ele_{its[i]:08d}.bin')

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(2, 2, figsize=(11, 7.5), constrained_layout=True)
    ax = axs[0, 0]
    ax.semilogy(t, amp, color='C0', lw=1, label=f'simulation, mode {m}')
    if theory:
        ax.axhline(theory[1], color='k', ls='--', lw=1, label=theory[0])
        ax.axhline(abs(edrv), color='0.5', ls=':', lw=1,
                   label='driver (mode ky = 0)')
    if decay:
        tt = np.linspace(decay[0], t[-1], 100)
        ax.semilogy(tt, decay[1] * np.exp(decay[2] * (tt - decay[0])), 'k--', lw=1,
                    label=f'linear Landau damping, $\\gamma$ = {decay[2]:.4f}')
        ax.set_ylim(max(amp[t > 1].min() / 3, amp.max() * 1e-4), amp.max() * 3)
        ax.axvspan(0, t_drive, color='0.85', lw=0, label=f'driver on (t < {t_drive:g})')
    if growth:
        j = np.argmax(amp > amp.max() / 30)
        tt = np.linspace(0, t[j] + 5, 50)
        ax.semilogy(tt, amp[j] * np.exp(growth * (tt - t[j])), 'k--', lw=1,
                    label=f'cold-beam growth, $\\gamma$ = {growth:.3f}')
        ax.set_ylim(amp[t > 1].min() / 3, amp.max() * 3)
    ax.axvline(ts, color='0.7', lw=0.8)
    ax.set_xlabel('t  (1/$\\omega_{pe}$)')
    ax.set_ylabel('|$E_x$| of mode  (m $\\omega_{pe}^2$ dx/e)')
    ax.set_title(f'(a) mode k = {k:.3f} (k $\\lambda_{{De}}$ = {k * vt:.3f})', loc='left')
    ax.legend(frameon=False, fontsize=8)

    ax = axs[0, 1]
    ax.plot(en[:, 0], en[:, 1], color='C0', label='field energy')
    ax.plot(en[:, 0], en[:, 2] + en[:, 3] - en[0, 2] - en[0, 3], color='C3',
            label='kinetic energy - initial')
    ax.plot(en[:, 0], en[:, 4] - en[0, 4], color='k', lw=1, label='total - initial')
    ax.set_xlabel('t  (1/$\\omega_{pe}$)')
    ax.set_ylabel('energy  (code units)')
    ax.set_title('(b) energy', loc='left')
    ax.legend(frameon=False, fontsize=8)

    ax = axs[1, 0]
    lim = np.abs(ex).max()
    im = ax.imshow(ex, origin='lower', extent=[0, nx, 0, ny * dy], cmap='RdBu_r',
                   vmin=-lim, vmax=lim, aspect='auto', interpolation='nearest')
    fig.colorbar(im, ax=ax, label='$E_x$  (m $\\omega_{pe}^2$ dx/e)')
    ax.set_xlabel('x  (dx)')
    ax.set_ylabel('y  (dx)')
    ax.set_title(f'(c) self-consistent $E_x$, t = {ts:.0f}', loc='left')

    ax = axs[1, 1]
    if os.path.exists(ps):
        with open(ps, 'rb') as f:
            nxp, npp = np.fromfile(f, dtype=np.int32, count=2)
            hd = np.fromfile(f, dtype=np.float64, count=5)
            h = np.fromfile(f, dtype=np.float64).reshape(npp, nxp)
        ax.imshow(np.log10(h + 1), origin='lower', aspect='auto', cmap='viridis',
                  extent=[0, hd[2], hd[3], hd[4]])
        ax.set_xlabel('x  (dx)')
        ax.set_ylabel('$v_x$  (dx $\\omega_{pe}$)')
        ax.set_title(f'(d) electron phase space (log10 count), t = {ts:.0f}', loc='left')
    else:
        ax.text(0.5, 0.5, 'no phase space at this time\n(#phase_space .true.)',
                ha='center', va='center', transform=ax.transAxes)
        ax.set_axis_off()
    title = 'upic-es: '
    if e0 != 0:
        title += (f'driver e0 = {e0:g}, mode {modes}, $\\omega_0$ = {omega0:g}, '
                  f'w0 = {w0:g}')
        if pulsed:
            title += f', on for t < {t_drive:g}'
    elif flag(deck, 'counter_stream'):
        title += f'two-stream, beams $\\pm${v0:g}'
    else:
        title += 'thermal plasma'
    title += f';  $\\lambda_{{De}}$/dx = {vt:g}, dy = {dy:g}'
    fig.suptitle(title, x=0.01, ha='left')
    out = os.path.join(run, 'es_summary.png')
    fig.savefig(out, dpi=130)
    print('wrote', out)


if __name__ == '__main__':
    main()
