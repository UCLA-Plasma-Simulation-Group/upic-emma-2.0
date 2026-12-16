#!/usr/bin/env python3
"""Check the Fourier-space output of test_fft.

Two uses, from the folder holding the fft_*.bin files:

  python3 compare_fft.py <label A> <label B> [tolerance]
      compare two builds (e.g. builtin and fftw) mode by mode
  python3 compare_fft.py --numpy <label> <nx> <ny> <nranks> [tolerance]
      compare one build with numpy's FFT of the same input

Files: fft_<label>_n<ndim>_<rank>.bin, the Fourier-space array
g(ndim, ny, kxp) of each rank, and fft_<label>_in_n<ndim>_<rank>.bin, its
real-space input f(ndim, nx, kypp); complex and real Fortran kind 8.
Reports the largest difference relative to the largest mode and exits
with status 1 if it exceeds the tolerance (default 1e-12).

Layout checked against numpy (F = fft2(f)/(nx*ny), F[ky, kx]):
  kx = 1 .. nx/2-1:  g[kx][ky] = F[ky, kx]
  kx = 0 column:     ky = 1 .. ny/2-1      -> F[ky, 0]
                     ky = ny/2+1 .. ny-1   -> F[ky, nx/2]
                     ky = 0    -> (Re F[0, 0],    Re F[0, nx/2])
                     ky = ny/2 -> (Re F[ny/2, 0], Re F[ny/2, nx/2])
"""
import glob
import sys

import numpy as np


def compare_builds(a, b, tol):
    files = sorted(f for f in glob.glob(f"fft_{a}_n*_*.bin"))
    if not files:
        sys.exit(f"no files fft_{a}_n*_*.bin")
    worst = 0.0
    for fa in files:
        fb = fa.replace(f"fft_{a}_", f"fft_{b}_", 1)
        x = np.fromfile(fa, dtype=np.complex128)
        y = np.fromfile(fb, dtype=np.complex128)
        if x.shape != y.shape:
            sys.exit(f"{fa} and {fb} differ in size")
        rel = np.abs(x - y).max() / max(np.abs(x).max(), 1e-300)
        worst = max(worst, rel)
        print(f"{fa[len('fft_') + len(a) + 1:-4]:>8}: "
              f"max |{a} - {b}| / max |{a}| = {rel:.2e}")
    print(f"worst {worst:.2e} (tolerance {tol:.0e})")
    return worst <= tol


def expected(f, nx, ny):
    """Fourier array G[kx, ky] in the code's packed layout, kx < nx/2."""
    nxh, nyh = nx // 2, ny // 2
    F = np.fft.fft2(f) / (nx * ny)
    G = F[:, :nxh].T.copy()
    col = np.empty(ny, dtype=complex)
    col[1:nyh] = F[1:nyh, 0]
    col[nyh + 1:] = F[nyh + 1:, nxh]
    col[0] = F[0, 0].real + 1j * F[0, nxh].real
    col[nyh] = F[nyh, 0].real + 1j * F[nyh, nxh].real
    G[0] = col
    return G


def compare_numpy(label, nx, ny, nranks, tol):
    nxh = nx // 2
    kyp = (ny - 1) // nranks + 1
    kxp = (nxh - 1) // nranks + 1
    ndims = sorted({int(p.split("_n")[-1].split("_")[0])
                    for p in glob.glob(f"fft_{label}_in_n*_0.bin")})
    if not ndims:
        sys.exit(f"no files fft_{label}_in_n*_0.bin")
    worst = 0.0
    for nd in ndims:
        rows = []
        for r in range(nranks):
            kypp = min(kyp, max(0, ny - kyp * r))
            a = np.fromfile(f"fft_{label}_in_n{nd}_{r}.bin")
            rows.append(a.reshape(kypp, nx, nd))
        f = np.concatenate(rows, axis=0)          # (y, x, c)
        worst_nd = 0.0
        for c in range(nd):
            G = expected(f[:, :, c], nx, ny)     # (kx, ky)
            scale = np.abs(G).max()
            for r in range(nranks):
                kxpp = min(kxp, max(0, nxh - kxp * r))
                if kxpp == 0:
                    continue
                g = np.fromfile(f"fft_{label}_n{nd}_{r}.bin", dtype=complex)
                g = g.reshape(kxp, ny, nd)[:kxpp, :, c]
                ref = G[kxp * r:kxp * r + kxpp]
                worst_nd = max(worst_nd, np.abs(g - ref).max() / scale)
        worst = max(worst, worst_nd)
        print(f"  ndim {nd}: max |{label} - numpy| / max = {worst_nd:.2e}")
    print(f"worst {worst:.2e} (tolerance {tol:.0e})")
    return worst <= tol


if __name__ == "__main__":
    args = sys.argv[1:]
    if args and args[0] == "--numpy":
        ok = compare_numpy(args[1], int(args[2]), int(args[3]), int(args[4]),
                           float(args[5]) if len(args) > 5 else 1e-12)
    else:
        ok = compare_builds(args[0], args[1],
                            float(args[2]) if len(args) > 2 else 1e-12)
    sys.exit(0 if ok else 1)
