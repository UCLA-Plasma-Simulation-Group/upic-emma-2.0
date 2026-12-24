#!/bin/bash
# Run a deck of this folder with and without collisions.
#   ./run.sh [es|em] [MPI ranks] [run folder]
#   defaults: es, 2 ranks, ./run_es (or ./run_em)
# The run without collisions goes to <run folder>_off.  Then:
#   python3 check_collisions.py <run folder>
set -e
CODE=${1:-es}; NP=${2:-2}; RUN=${3:-run_$CODE}
HERE=$(cd "$(dirname "$0")" && pwd)
case "$CODE" in
  es) EXE=${UPIC_ES:-$HERE/../../upic-es};     DECK=$HERE/input_deck_es_isotropization;;
  em) EXE=${UPIC_EMMA:-$HERE/../../upic-emma}; DECK=$HERE/input_deck_em_drift;;
  *)  echo "usage: ./run.sh [es|em] [MPI ranks] [run folder]"; exit 1;;
esac
[ -x "$EXE" ] || { echo "no executable $EXE: make -f makefile-tp12"; exit 1; }
for d in "$RUN" "${RUN}_off"; do
  mkdir -p "$d"/{results,EMF,e-CURRENT,i-CURRENT}
  cp "$DECK" "$d/input_deck"
  [ "$d" = "$RUN" ] || sed -i 's/^#collisions .*/#collisions .false./' "$d/input_deck"
  (cd "$d" && mpirun -np "$NP" "$EXE" > run.log)
done
echo "check with: python3 $HERE/check_collisions.py $RUN"
