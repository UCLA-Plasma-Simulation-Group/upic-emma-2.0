#!/bin/bash
# ./run.sh [MPI ranks] [run folder]    (defaults 1, ./run)
# Runs the deck twice, with opposite temperature perturbations (<run>_b):
# half their difference cancels part of the particle noise.
set -e
NP=${1:-1}; RUN=${2:-run}; HERE=$(cd "$(dirname "$0")" && pwd); EXE=${UPIC_ES:-$HERE/../../upic-es}
for d in "$RUN" "${RUN}_b"; do
  mkdir -p "$d"/{results,EMF,e-CURRENT,i-CURRENT}; cp "$HERE/input_deck_heat" "$d/input_deck"
  [ "$d" = "$RUN" ] || sed -i 's/^#temperature_x 1.0+/#temperature_x 1.0-/' "$d/input_deck"
  (cd "$d" && mpirun -np "$NP" "$EXE" > run.log)
done
echo "compare with: python3 $HERE/check_heat.py $RUN"
