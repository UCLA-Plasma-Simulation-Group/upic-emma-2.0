#!/bin/bash
# Run an example deck of this folder in a fresh run folder.
#   ./run.sh [--gpu|--kokkos] [MPI ranks] [run folder] [deck]
#   defaults: 2 ranks, ./run, input_deck_driven_wave
#   e.g.      ./run.sh 4
#             ./run.sh 2 run_p input_deck_pulse_kld035
#   --gpu     run on GPUs: one MPI rank per GPU, default 1 rank,
#             executable ../../upic-es-gpu
#   --kokkos  the same with ../../upic-es-kokkos
#   e.g.      ./run.sh --gpu
#             ./run.sh --gpu 1 run_p input_deck_pulse_kld035
# The ranks must divide ny (GPU version) and be at most ny.  The
# executable is ../../upic-es (top of the repository) unless UPIC_ES
# points elsewhere.
set -e
GPU=0
GPUEXE=upic-es-gpu
if [ "$1" = "--gpu" ]; then GPU=1; shift
elif [ "$1" = "--kokkos" ]; then GPU=1; GPUEXE=upic-es-kokkos; shift; fi
NPDEF=2
[ "$GPU" -eq 1 ] && NPDEF=1
NP=${1:-$NPDEF}
RUN=${2:-run}
HERE=$(cd "$(dirname "$0")" && pwd)
DECK=${3:-input_deck_driven_wave}
[ -f "$DECK" ] || DECK="$HERE/$DECK"
DECK=$(cd "$(dirname "$DECK")" && pwd)/$(basename "$DECK")
EXE=${UPIC_ES:-$HERE/../../upic-es}
if [ "$GPU" -eq 1 ]; then
   EXE=${UPIC_ES:-$HERE/../../$GPUEXE}
   if [ ! -x "$EXE" ]; then
      echo "no GPU executable $EXE: build it at the top of the repository with"
      echo "   make -f makefile-tp12-gpu upic-es-gpu   (tp12, single precision)"
      echo "   make -f makefile-gpu upic-es-gpu        (double precision)"
      echo "   make -f makefile-kokkos upic-es-kokkos  (Kokkos, single precision)"
      exit 1
   fi
elif [ ! -x "$EXE" ]; then
   echo "no executable $EXE: build it at the top of the repository with"
   echo "   make -f makefile-tp12 upic-es"
   exit 1
fi
mkdir -p "$RUN"
cd "$RUN"
# the code reads ./input_deck and does not create its output folders
cp "$DECK" input_deck
mkdir -p results EMF e-CURRENT i-CURRENT
LOG=upic-es.log
[ "$GPU" -eq 1 ] && LOG=$GPUEXE.log
mpirun -np "$NP" "$EXE" > $LOG
echo "done: output in $(pwd); plot with: python3 $HERE/plot_es.py $(pwd)"
