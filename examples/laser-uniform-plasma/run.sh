#!/bin/bash
# Run an example deck of this folder in a fresh run folder.
#   ./run.sh [MPI ranks] [run folder] [deck]
#   defaults: 2 ranks, ./run, input_deck_laser_uniform_plasma
#   e.g.      ./run.sh 2 wake input_deck_laser_wakefield
# The ranks must divide 2^indy = 16.  The executable is ../../upic-emma
# (top of the repository) unless UPIC_EMMA points elsewhere.
set -e
NP=${1:-2}
RUN=${2:-run}
HERE=$(cd "$(dirname "$0")" && pwd)
DECK=${3:-input_deck_laser_uniform_plasma}
[ -f "$DECK" ] || DECK="$HERE/$DECK"
DECK=$(cd "$(dirname "$DECK")" && pwd)/$(basename "$DECK")
EXE=${UPIC_EMMA:-$HERE/../../upic-emma}
mkdir -p "$RUN"
cd "$RUN"
# the code reads ./input_deck and does not create its output folders
cp "$DECK" input_deck
mkdir -p results EMF e-CURRENT i-CURRENT
mpirun -np "$NP" "$EXE" > upic-emma.log
echo "done: output in $(pwd); plot with: python3 $HERE/plot_laser.py $(pwd)"
