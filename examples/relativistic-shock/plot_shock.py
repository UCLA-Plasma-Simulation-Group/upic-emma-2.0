#!/usr/bin/env python3
"""Plot a UPIC-EMMA relativistic pair-shock run (colliding slabs).

Usage:
    python3 plot_shock.py [run_folder] [--dx 0.5]

For every openPMD dump in run_folder (default: the current folder) it writes
    shock_XXXXX.png : pair density map, B_z map and the y-averaged densities
and for the whole run
    shock_profiles.png : y-averaged pair density n/n0 versus x at every dump
                         (offset vertically), with the shock fronts marked
    shock_xt.png : space-time diagrams of the y-averaged pair density and
                   magnetic energy density, with the shock fronts marked
    shock_Bz.png : B_z maps at four times
    shock_phase.png : longitudinal phase space (x, p_x) of the electrons and
                      positrons at four times, if the run wrote it (#phase_space)
It also prints the shock-front positions and the front speed.

Densities are normalized to n0, the lab-frame density of one incoming flow
(electrons and positrons separately).  The shock front is taken as the
outermost x where the y-averaged electron density exceeds 2.5 n0, half way
between the overlapping beams (2 n0) and the shocked plasma (~3 n0 in 2D).
"""
import argparse
import glob
import os

import h5py
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read(path, rec):
    """Return (iteration, time, 2D array [y, x]) of record rec in an openPMD file."""
    with h5py.File(path, "r") as h:
        it = list(h["data"].keys())[0]
        g = h["data"][it]
        t = float(g.attrs.get("time", np.nan)) if "time" in g.attrs else np.nan
        return int(it), t, g["fields"][rec][()]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder", nargs="?", default=".")
    ap.add_argument("--dx", type=float, default=0.5, help="cell size (Delta_x = Delta_y)")
    ap.add_argument("--dt", type=float, default=None,
                    help="time step, to convert iterations to time "
                         "(default: read from results/Uel.dat)")
    ap.add_argument("--threshold", type=float, default=2.5,
                    help="density n_e/n0 marking the shock front")
    a = ap.parse_args()
    R = a.folder
    fe = sorted(glob.glob(os.path.join(R, "e-CURRENT", "*.h5")))
    fi = sorted(glob.glob(os.path.join(R, "i-CURRENT", "*.h5")))
    ff = sorted(glob.glob(os.path.join(R, "EMF", "*.h5")))
    if not fe:
        raise SystemExit(f"no dumps in {R}/e-CURRENT")
    dt = a.dt
    if dt is None:
        u = np.loadtxt(os.path.join(R, "results", "Uel.dat"))
        dt = u[1, 0] - u[0, 0]

    # density normalization: the box-averaged electron charge at t = 0 is -n0
    _, _, r0 = read(fe[0], "rho")
    n0 = -r0.mean()

    profiles, times, fronts, bsq, bz_maps = [], [], [], [], []
    for a_e, a_i, a_f in zip(fe, fi, ff):
        it, _, rho_e = read(a_e, "rho")
        _, _, rho_p = read(a_i, "rho")
        _, _, bz = read(a_f, "B3")
        t = it * dt
        ne, npos = -rho_e / n0, rho_p / n0
        ny, nx = ne.shape
        x = np.arange(nx) * a.dx
        y = np.arange(ny) * a.dx
        xc = 0.5 * nx * a.dx
        prof = ne.mean(0)
        profiles.append((prof + npos.mean(0)) / 2)
        _, _, bx = read(a_f, "B1")
        _, _, by = read(a_f, "B2")
        bsq.append((bx**2 + by**2 + bz**2).mean(0))
        bz_maps.append(bz)
        times.append(t)
        hi = np.where(prof > a.threshold)[0]
        fr = (x[hi.min()] - xc, x[hi.max()] - xc) if hi.size else (np.nan, np.nan)
        fronts.append(fr)

        fig, ax = plt.subplots(3, 1, figsize=(10, 9), sharex=True,
                               constrained_layout=True)
        ext = [x[0], x[-1] + a.dx, y[0], y[-1] + a.dx]
        im = ax[0].imshow(ne + npos, origin="lower", extent=ext, aspect="auto",
                          cmap="viridis", vmin=0, vmax=max(6, np.percentile(ne + npos, 99.5)))
        fig.colorbar(im, ax=ax[0], label=r"$(n_e + n_{e^+})/n_0$")
        ax[0].set_ylabel(r"$y\ [c/\omega_p]$")
        ax[0].set_title(f"t = {t:.0f} $\\omega_p^{{-1}}$  (iteration {it})")
        bm = np.percentile(np.abs(bz), 99.5) or 1.0
        im = ax[1].imshow(bz, origin="lower", extent=ext, aspect="auto",
                          cmap="RdBu_r", vmin=-bm, vmax=bm)
        fig.colorbar(im, ax=ax[1], label=r"$B_z\ [m c \omega_p / e]$")
        ax[1].set_ylabel(r"$y\ [c/\omega_p]$")
        ax[2].plot(x, prof, label="electrons")
        ax[2].plot(x, npos.mean(0), "--", label="positrons")
        ax[2].axhline(a.threshold, color="0.6", lw=0.8)
        ax[2].set_xlabel(r"$x\ [c/\omega_p]$")
        ax[2].set_ylabel(r"$\langle n \rangle_y / n_0$")
        ax[2].legend(loc="upper right")
        fig.colorbar(im, ax=ax[2]).remove()   # keep the x axes aligned
        fig.savefig(os.path.join(R, f"shock_{it:05d}.png"), dpi=110)
        plt.close(fig)

    # space-time diagrams: density and magnetic energy versus x and t
    T = np.array(times)
    tedge = np.concatenate([[T[0] - (T[1] - T[0]) / 2], (T[1:] + T[:-1]) / 2,
                            [T[-1] + (T[-1] - T[-2]) / 2]])
    xedge = np.concatenate([x, [x[-1] + a.dx]]) - xc
    fr = np.array(fronts)
    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
                         "xtick.labelsize": 7, "ytick.labelsize": 7,
                         "legend.fontsize": 8})
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.4), sharey=True,
                           constrained_layout=True)
    im = ax[0].pcolormesh(xedge, tedge, np.array(profiles), cmap="viridis",
                          vmin=0, vmax=max(3.5, np.percentile(profiles, 99.5)),
                          shading="flat", rasterized=True)
    fig.colorbar(im, ax=ax[0], label=r"$\langle n\rangle_y / n_0$ (per species)")
    b2 = np.maximum(np.array(bsq), 1e-6)
    im = ax[1].pcolormesh(xedge, tedge, b2, cmap="magma",
                          norm=matplotlib.colors.LogNorm(vmin=max(b2.max() * 1e-4, 1e-6),
                                                         vmax=b2.max()),
                          shading="flat", rasterized=True)
    fig.colorbar(im, ax=ax[1], label=r"$\langle B^2\rangle_y\ [(m c \omega_p/e)^2]$")
    for k in (0, 1):
        for j in (0, 1):
            ax[k].plot(fr[:, j], T, "o", ms=3, mfc="none",
                       mec="w", mew=0.8, label="shock front" if (k, j) == (0, 0) else None)
        ax[k].set_xlabel(r"$x - x_{collide}\ [c/\omega_p]$")
    ax[0].set_ylabel(r"$t\ [\omega_p^{-1}]$")
    ax[0].set_title("Pair density: two shocks move out from the collision")
    ax[1].set_title("Magnetic energy: Weibel fields ahead of the shocks")
    ax[0].legend(loc="upper left", labelcolor="w", frameon=False)
    fig.savefig(os.path.join(R, "shock_xt.png"), dpi=200)
    plt.close(fig)

    # B_z maps at four times
    pick = sorted({int(round(i)) for i in np.linspace(1, len(T) - 1, 4)})
    fig, axs = plt.subplots(len(pick), 1, figsize=(7.2, 1.45 * len(pick) + 0.6),
                            sharex=True, constrained_layout=True)
    bm = max(np.percentile(np.abs(bz_maps[i]), 99.5) for i in pick)
    ny = bz_maps[0].shape[0]
    for axb, i in zip(np.atleast_1d(axs), pick):
        im = axb.imshow(bz_maps[i], origin="lower", cmap="RdBu_r", vmin=-bm, vmax=bm,
                        extent=[xedge[0], xedge[-1], 0, ny * a.dx], aspect="auto",
                        interpolation="nearest", rasterized=True)
        axb.set_ylabel(r"$y\ [c/\omega_p]$")
        axb.text(0.01, 0.92, f"t = {T[i]:.0f}", transform=axb.transAxes, va="top",
                 fontsize=8, bbox=dict(fc="w", ec="none", alpha=0.8, pad=1.5))
    np.atleast_1d(axs)[-1].set_xlabel(r"$x - x_{collide}\ [c/\omega_p]$")
    fig.colorbar(im, ax=axs, label=r"$B_z\ [m c \omega_p / e]$", shrink=0.8)
    fig.savefig(os.path.join(R, "shock_Bz.png"), dpi=200)
    plt.close(fig)

    # longitudinal phase space (x, px), if the run wrote it (#phase_space .true.)
    def read_phase(f):
        with open(f, "rb") as fh:
            nxb, npb = np.fromfile(fh, np.int32, 2)
            tt, x0, x1, p0, p1 = np.fromfile(fh, np.float64, 5)
            hh = np.fromfile(fh, np.float64).reshape(npb, nxb)
        return tt, (x0, x1, p0, p1), hh
    pe = sorted(glob.glob(os.path.join(R, "results", "phase_x_px_ele_*.bin")))
    if pe:
        sel = sorted({int(round(i)) for i in np.linspace(1, len(pe) - 1, 4)})
        species = [("ele", "electrons"), ("ion", "positrons")]
        fig, axs = plt.subplots(len(sel), 2, figsize=(7.2, 1.55 * len(sel) + 0.7),
                                sharex=True, sharey=True, constrained_layout=True)
        axs = np.atleast_2d(axs)
        data = {}
        for i in sel:
            for tag, _ in species:
                f = pe[i].replace("_ele_", "_" + tag + "_")
                if os.path.exists(f):
                    data[(i, tag)] = read_phase(f)
        vmax = max(h.max() for _, _, h in data.values())
        norm = matplotlib.colors.LogNorm(vmin=1, vmax=vmax)
        for r, i in enumerate(sel):
            for c, (tag, name) in enumerate(species):
                ax_ = axs[r, c]
                if (i, tag) not in data:
                    ax_.set_visible(False); continue
                tt, (x0, x1, p0, p1), hh = data[(i, tag)]
                im = ax_.imshow(np.where(hh > 0, hh, np.nan), origin="lower",
                                extent=[x0 - xc, x1 - xc, p0, p1], aspect="auto",
                                cmap="viridis", norm=norm, interpolation="nearest",
                                rasterized=True)
                ax_.text(0.01, 0.92, f"{name}, t = {tt:.0f}", transform=ax_.transAxes,
                         va="top", fontsize=8,
                         bbox=dict(fc="w", ec="none", alpha=0.8, pad=1.5))
                if c == 0:
                    ax_.set_ylabel(r"$p_x\ [m c]$")
        for c in range(2):
            axs[-1, c].set_xlabel(r"$x - x_{collide}\ [c/\omega_p]$")
        fig.colorbar(im, ax=axs, label="macro-particles per bin", shrink=0.8)
        fig.savefig(os.path.join(R, "shock_phase.png"), dpi=200)
        plt.close(fig)

    # stacked profiles
    fig, ax = plt.subplots(figsize=(9, 7), constrained_layout=True)
    off = 2.0
    for k, (p, t, fr) in enumerate(zip(profiles, times, fronts)):
        ax.plot(x - xc, p + k * off, color="k", lw=0.9)
        ax.text(x[-1] - xc, k * off + 1.0, f" t={t:.0f}", va="center", fontsize=8)
        for f in fr:
            if np.isfinite(f):
                ax.plot(f, a.threshold + k * off, "r|", ms=10, mew=2)
    ax.set_xlabel(r"$x - x_{collide}\ [c/\omega_p]$")
    ax.set_ylabel(r"$\langle n \rangle_y / n_0$ per species  (offset by 2 per dump)")
    ax.set_title("pair density profiles; red marks: shock fronts")
    fig.savefig(os.path.join(R, "shock_profiles.png"), dpi=110)
    plt.close(fig)

    print(" time   left front   right front   (x - x_collide, c/omega_p)")
    for t, (l, r) in zip(times, fronts):
        print(f"{t:6.0f}   {l:+9.1f}   {r:+9.1f}")
    ok = [(t, (r - l) / 2) for t, (l, r) in zip(times, fronts) if np.isfinite(l)]
    if len(ok) >= 3:
        tt, hw = np.array(ok).T
        # fit only while the fronts advance (they stop and recede once the tail
        # of the incoming flows, which leaves the box edges at c, arrives)
        last = int(np.argmax(hw)) + 1
        if last >= 3:
            v = np.polyfit(tt[:last], hw[:last], 1)[0]
            n_jump = 1 + 1 / v
            print(f"shock speed (t = {tt[0]:.0f} to {tt[last-1]:.0f}): {v:.2f} c; "
                  f"flux conservation then predicts n_down/n0 = 1 + 1/beta_sh = {n_jump:.2f}")
            print("(2D pair shock: beta_sh ~ 0.5, n_down/n0 ~ 3 in the downstream frame)")
    print(f"wrote shock_*.png, shock_profiles.png, shock_xt.png, shock_Bz.png and (with #phase_space) shock_phase.png in {os.path.abspath(R)}")


if __name__ == "__main__":
    main()
