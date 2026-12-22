#!/bin/bash
# Run the ion-acoustic wave example: with the driver (<run folder>) and
# without it (<run folder>_ref, the ion noise that the plot subtracts).
#   ./run.sh [--gpu|--kokkos] [MPI ranks] [run folder]
#   defaults: CPU code upic-es, 2 ranks (1 with --gpu or --kokkos), ./run
set -eo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
FLAG=; NPDEF=2
case "$1" in --gpu|--kokkos) FLAG=$1; NPDEF=1; shift;; esac
NP=${1:-$NPDEF}
RUN=${2:-run}
DECK="$HERE/input_deck_ion_acoustic"
REF=$(mktemp)
trap 'rm -f "$REF"' EXIT
sed 's/^#e0 .*/#e0 0.0/' "$DECK" > "$REF"
"$HERE/../es-plasma-wave/run.sh" $FLAG "$NP" "$RUN" "$DECK" | sed '/^done:/d'
"$HERE/../es-plasma-wave/run.sh" $FLAG "$NP" "${RUN}_ref" "$REF" | sed '/^done:/d'
echo "plot with: python3 $HERE/plot_ion_acoustic.py $RUN"
