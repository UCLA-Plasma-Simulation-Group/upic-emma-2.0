#!/usr/bin/env python3
"""Ion phase space (px against x) from results/ion_px_vs_xy1.dat of a UPIC-EMMA run.

Usage:  python3 plot_ion_phase.py [run folder] [--tmin T] [--tmax T] [--species ion|ele]
                                  [-o out.png]

The file holds one line per sampled particle per dump: t, x, y, px (px = gamma v_x / c).
The code writes every Ndiag-th particle of each tile and skips any particle with a zero
coordinate or momentum component, so a cold plasma appears only once it moves.
Left panel: px against x for every dump in [tmin, tmax], coloured by time.
Right panel: the largest positive and negative px among the sampled particles per dump.
Needs numpy and matplotlib.
"""
import argparse, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize

ap = argparse.ArgumentParser()
ap.add_argument("run", nargs="?", default=".")
ap.add_argument("--tmin", type=float, default=None)
ap.add_argument("--tmax", type=float, default=None)
ap.add_argument("--species", default="ion", choices=["ion", "ele"])
ap.add_argument("-o", "--out", default=None)
a = ap.parse_args()

d = np.loadtxt(os.path.join(a.run, "results", f"{a.species}_px_vs_xy1.dat"), ndmin=2)
t, x, px = d[:, 0], d[:, 1], d[:, 3]
ts = np.unique(np.round(t, 3))
tmin = ts[0] if a.tmin is None else a.tmin
tmax = ts[-1] if a.tmax is None else a.tmax
sel = (t >= tmin - 1e-3) & (t <= tmax + 1e-3)
print(f"{len(ts)} dumps, t = {ts[0]:.1f}-{ts[-1]:.1f}; plotting {sel.sum()} samples in t = {tmin:.1f}-{tmax:.1f}")

fig, axs = plt.subplots(1, 2, figsize=(10, 4), constrained_layout=True, gridspec_kw=dict(width_ratios=[1.6, 1]))
sc = axs[0].scatter(x[sel], px[sel], c=t[sel], s=4, lw=0, cmap="viridis", norm=Normalize(tmin, tmax))
axs[0].axhline(0, color="0.5", lw=0.5)
axs[0].set_xlabel("x (c/ω_pe)")
axs[0].set_ylabel(f"{a.species} p_x / (m c)")
axs[0].set_title(f"{a.species} phase space, t = {tmin:.0f}-{tmax:.0f}", loc="left")
fig.colorbar(sc, ax=axs[0], label="t (1/ω_pe)")
pmax = [px[abs(t - tt) < 1e-3].max() for tt in ts]
pmin = [px[abs(t - tt) < 1e-3].min() for tt in ts]
axs[1].plot(ts, pmax, color="#c0392b", label="max p_x (+x)")
axs[1].plot(ts, np.abs(pmin), color="#1f4e9c", ls="--", label="|min p_x| (−x)")
axs[1].set_xlabel("t (1/ω_pe)")
axs[1].set_ylabel("|p_x| / (m c)")
axs[1].set_title("fastest sampled particles", loc="left")
axs[1].legend(fontsize=8)
out = a.out or os.path.join(a.run, f"{a.species}_phase_space.png")
fig.savefig(out, dpi=150)
print("wrote", out)
