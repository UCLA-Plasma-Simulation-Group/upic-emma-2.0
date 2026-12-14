#!/bin/bash
# Run an example deck of this folder in a fresh run folder.
#   ./run.sh [MPI ranks] [run folder] [deck]
#   defaults: largest power of 2 <= number of physical cores, ./run,
#             input_deck_pair_shock
#   e.g.      ./run.sh 8 shock1
# The ranks must divide 2^indy = 256 (the deck uses N_threads 1, one
# core per rank).  For OpenMP instead, set #N_threads 0 in the deck and
# run ./run.sh 1 (one rank, unpinned, threads on all cores).  The executable is ../../upic-emma
# (top of the repository) unless UPIC_EMMA points elsewhere.
set -e
# physical cores (Open MPI allows one rank per core by default; nproc also
# counts hyperthreads)
NC=$(lscpu -p=Core,Socket 2>/dev/null | grep -v '^#' | sort -u | wc -l)
[ "$NC" -gt 0 ] || NC=$(nproc)
P2=1; while [ $((P2*2)) -le $NC ]; do P2=$((P2*2)); done
NP=${1:-$P2}
RUN=${2:-run}
HERE=$(cd "$(dirname "$0")" && pwd)
DECK=${3:-input_deck_pair_shock}
[ -f "$DECK" ] || DECK="$HERE/$DECK"
DECK=$(cd "$(dirname "$DECK")" && pwd)/$(basename "$DECK")
EXE=${UPIC_EMMA:-$HERE/../../upic-emma}
mkdir -p "$RUN"
cd "$RUN"
# the code reads ./input_deck and does not create its output folders
cp "$DECK" input_deck
mkdir -p results EMF e-CURRENT i-CURRENT
# one rank with OpenMP threads (#N_threads 0 or > 1 in the deck): do not pin
# the rank to one core, or all its threads share that core
BIND=""
[ "$NP" -eq 1 ] && BIND="--bind-to none"
mpirun -np "$NP" $BIND "$EXE" > upic-emma.log
echo "done: output in $(pwd); plot with: python3 $HERE/plot_shock.py $(pwd)"
