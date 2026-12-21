#!/bin/bash
# Run the two-stream example.
#   ./run.sh [--gpu|--kokkos] [MPI ranks] [run folder]
#   defaults: CPU code upic-es, 2 ranks (1 with --gpu or --kokkos), ./run
set -eo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
FLAG=; NPDEF=2
case "$1" in --gpu|--kokkos) FLAG=$1; NPDEF=1; shift;; esac
"$HERE/../es-plasma-wave/run.sh" $FLAG "${1:-$NPDEF}" "${2:-run}" \
   "$HERE/input_deck_two_stream" | sed '/^done:/d'
echo "plot with: python3 $HERE/plot_two_stream.py ${2:-run}"
