#!/bin/bash
# Run the laser-in-uniform-plasma example in a fresh folder.
#   ./run.sh [MPI ranks] [run folder]      defaults: 2 ranks, ./run
# The ranks must divide 2^indy = 16.  The executable is ../../upic-emma
# (top of the repository) unless UPIC_EMMA points elsewhere.
set -e
NP=${1:-2}
RUN=${2:-run}
HERE=$(cd "$(dirname "$0")" && pwd)
EXE=${UPIC_EMMA:-$HERE/../../upic-emma}
mkdir -p "$RUN"
cd "$RUN"
# the code reads ./input_deck and does not create its output folders
cp "$HERE/input_deck_laser_uniform_plasma" input_deck
mkdir -p results EMF e-CURRENT i-CURRENT
mpirun -np "$NP" "$EXE" > upic-emma.log
echo "done: output in $(pwd); plot with: python3 $HERE/plot_laser.py $(pwd)"
