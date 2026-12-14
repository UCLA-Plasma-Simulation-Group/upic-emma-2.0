#!/bin/bash
# One-step tests to find what makes the shock deck blow up on the first step.
#   bash debug_step1.sh [MPI ranks]        (default 4; run from this folder)
# Runs input_deck_pair_shock to t = 1 (5 steps) four ways and prints the field
# energy after step 1 for each: a finite value means that variant is stable.
# Each variant runs in its own folder dbg_<name>/; upic-emma.log there has the
# full output.
set -u
NP=${1:-4}
HERE=$(cd "$(dirname "$0")" && pwd)
EXE=${EXE:-$HERE/../../upic-emma}
DECK=$HERE/input_deck_pair_shock
echo "executable: $EXE ($(date -r "$EXE" '+%F %T'))"
mpif90 --version 2>/dev/null | head -1
grep -m1 -o 'model name.*' /proc/cpuinfo
run() {
  name=$1; shift
  d=$HERE/dbg_$name
  rm -rf "$d"; mkdir -p "$d"/{EMF,e-CURRENT,i-CURRENT,results}
  sed -e 's/^#t_end .*/#t_end 1./' -e 's/^#Delta_t_diag .*/#Delta_t_diag 100./' "$@" "$DECK" > "$d/input_deck"
  (cd "$d" && mpirun -np "$NP" "$EXE" > upic-emma.log 2>&1)
  printf '%-22s field energy after step 1: %s\n' "$name" \
    "$(awk 'NR==2{e=$2} END{print e}' "$d/results/Uel.dat") (electric)  $(awk 'NR==2{print $2}' "$d/results/Uma.dat") (magnetic)"
}
run psatd_filter
run psatd_nofilter    -e 's/^#filter_k .*/#filter_k 0./'
run leapfrog_filter   -e 's/^#psatd .*/#psatd .false./'
run leapfrog_nofilter -e 's/^#psatd .*/#psatd .false./' -e 's/^#filter_k .*/#filter_k 0./'
echo "a working build gives finite values of order 1-10 (2 or 4 ranks); inf or NaN marks the failing variant"
