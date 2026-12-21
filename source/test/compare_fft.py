#!/usr/bin/env python3
"""Compare the Fourier-space output of test_fft for two builds.

Usage: python3 compare_fft.py <label A> <label B> [tolerance]
Reads fft_<label>_n<ndim>_<rank>.bin (complex, Fortran real kind 8)
from the current folder and reports the largest difference relative
to the largest mode, for each number of components and rank.
Exits with status 1 if any difference exceeds the tolerance
(default 1e-12).
"""
import glob
import sys

import numpy as np

a, b = sys.argv[1], sys.argv[2]
tol = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-12
files = sorted(glob.glob(f"fft_{a}_n*_*.bin"))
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
    print(f"{fa[len('fft_') + len(a) + 1:-4]:>8}: max |{a} - {b}| / max |{a}| = {rel:.2e}")
print(f"worst {worst:.2e} (tolerance {tol:.0e})")
sys.exit(0 if worst <= tol else 1)
