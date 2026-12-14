#!/bin/bash
# Checks why the openPMD/HDF5 dumps of upic-emma come out wrong.
#   bash check_hdf5.sh [MPI ranks] [full]   (default 1 rank, small grid; about 1 minute)
#   'full' keeps the deck's grid size (2048 x 256) instead of 256 x 32
# Writes everything to h5check/report.txt; each rank's output is in
# h5check/out/1/rank.N/ (stdout, stderr).
set -u
NP=${1:-1}
SIZE=${2:-small}
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../.." && pwd)
EXE=$TOP/upic-emma
D=$HERE/h5check
rm -rf "$D"; mkdir -p "$D"/{EMF,e-CURRENT,i-CURRENT,results}
R=$D/report.txt
{
  echo "== HDF5 libraries linked into upic-emma"; ldd "$EXE" | grep -i -E "hdf5|mpi"
  echo; echo "== HDF5 settings in makefile-tp12"; grep -n -E "HDF5|hdf5" "$TOP/makefile-tp12"
  echo; echo "== HDF5 installations found"
  ls -d /usr/local/lib/libhdf5* /usr/local/include/hdf5*.mod /usr/lib/x86_64-linux-gnu/hdf5/*/lib/libhdf5.so* 2>/dev/null
  dpkg -l 2>/dev/null | awk '/libhdf5/ {print $2, $3}'
  echo; echo "== environment"; echo "LD_LIBRARY_PATH=${LD_LIBRARY_PATH:-}"; which h5pfc h5fc mpif90 2>/dev/null
  mpif90 --version | head -1
} > "$R" 2>&1
# a short run: NP MPI ranks, small box, a dump every 0.5
if [ "$SIZE" = full ]; then
  sed -e 's/^#t_end .*/#t_end 1.5/' -e 's/^#Delta_t_diag .*/#Delta_t_diag 0.5/' \
      "$HERE/input_deck_pair_shock" > "$D/input_deck"
else
  sed -e 's/^#indx .*/#indx 8/' -e 's/^#indy .*/#indy 5/' -e 's/^#x_collide .*/#x_collide 64./' \
      -e 's/^#t_end .*/#t_end 1.5/' -e 's/^#Delta_t_diag .*/#Delta_t_diag 0.5/' \
      "$HERE/input_deck_pair_shock" > "$D/input_deck"
fi
echo "grid: $SIZE, MPI ranks: $NP" >> "$R"
(cd "$D" && mpirun -np "$NP" --output-filename "$D/out" "$EXE" > stdout.txt 2> stderr.txt)
{
  echo; echo "== first HDF5 error messages ($NP ranks)"; grep -v "^ *$" "$D/stderr.txt" | head -20
  for f in "$D"/out/1/rank.*/stderr; do [ -s "$f" ] && { echo "-- $f"; grep -v "^ *$" "$f" | head -40; }; done
  echo; echo "== do the dumps change between outputs? (they should)"
  python3 - "$D" <<'PY'
import sys, glob, h5py, numpy as np
d = sys.argv[1]
def rd(f, k):
    with h5py.File(f, "r") as h:
        it = list(h["data"].keys())[0]; return h["data"][it]["fields"][k][()]
fe = sorted(glob.glob(d + "/EMF/*.h5")); fc = sorted(glob.glob(d + "/e-CURRENT/*.h5"))
for f in fe:
    b = rd(f, "B3"); print(f.split("/")[-1], "B3 finite" if np.all(np.isfinite(b)) else "B3 NOT finite", "max %.3g" % np.nanmax(np.abs(b)))
print("jx identical in last two dumps:", np.array_equal(rd(fc[-2], "jx"), rd(fc[-1], "jx")))
PY
  echo; echo "== dumps written"; ls -l "$D/EMF" "$D/e-CURRENT"
  echo; echo "== field energy history (should change every step)"; head -8 "$D/results/Uma.dat"
} >> "$R" 2>&1
echo "done: see $R"
