#!/bin/bash
# Run an example deck of this folder in a fresh run folder (CPU code).
#   ./run.sh [MPI ranks] [run folder] [deck]
#   defaults: 2 ranks, ./run, input_deck_laser_slab
#   e.g.      ./run.sh 2 run_iaw input_deck_ion_acoustic
# Then:       python3 check_ae.py run      (or run_iaw)
# The executable is ../../upic-emma unless UPIC_EMMA points elsewhere.
# Adiabatic electrons are not in the GPU version yet.
set -e
NP=${1:-2}
RUN=${2:-run}
HERE=$(cd "$(dirname "$0")" && pwd)
DECK=${3:-input_deck_laser_slab}
[ -f "$DECK" ] || DECK="$HERE/$DECK"
DECK=$(cd "$(dirname "$DECK")" && pwd)/$(basename "$DECK")
EXE=${UPIC_EMMA:-$HERE/../../upic-emma}
if [ ! -x "$EXE" ]; then
   echo "no executable $EXE: build it at the top of the repository with"
   echo "   make -f makefile-tp12"
   exit 1
fi
mkdir -p "$RUN"
cd "$RUN"
cp "$DECK" input_deck
mkdir -p results EMF e-CURRENT i-CURRENT
mpirun -np "$NP" "$EXE" > upic-emma.log
echo "done: output in $(pwd); check with: python3 $HERE/check_ae.py $(pwd)"
