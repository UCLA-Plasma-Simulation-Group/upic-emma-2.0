#!/bin/bash
# Run an example deck of this folder in a fresh run folder.
#   ./run.sh [--gpu|--kokkos] [MPI ranks] [run folder] [deck]
#   defaults: 2 ranks, ./run, input_deck_laser_uniform_plasma
#   e.g.      ./run.sh 2 wake input_deck_laser_wakefield
#   --gpu     run on GPUs: one MPI rank per GPU, default 1 rank,
#             executable ../../upic-emma-gpu
#   e.g.      ./run.sh --gpu
#             ./run.sh --gpu 1 wake_gpu input_deck_laser_wakefield
#   --kokkos  the same with the Kokkos build, executable
#             ../../upic-emma-kokkos (makefile-kokkos); with a Kokkos
#             host (OpenMP) build set OMP_NUM_THREADS >= 8
#   e.g.      ./run.sh --kokkos 1 run_kokkos
# The ranks must divide 2^indy = 16.  The executable is ../../upic-emma
# (top of the repository) unless UPIC_EMMA points elsewhere.
set -e
# --gpu: run the GPU version (upic-emma-gpu, built with makefile-gpu,
# makefile-tp12-gpu or makefile-perlmutter), one MPI rank per GPU
# --kokkos: run the Kokkos version (upic-emma-kokkos, built with
# makefile-kokkos), one MPI rank per GPU
GPU=0
KOKKOS=0
if [ "$1" = "--gpu" ]; then GPU=1; shift
elif [ "$1" = "--kokkos" ]; then GPU=1; KOKKOS=1; shift; fi
NPDEF=2
[ "$GPU" -eq 1 ] && NPDEF=1
NP=${1:-$NPDEF}
RUN=${2:-run}
HERE=$(cd "$(dirname "$0")" && pwd)
DECK=${3:-input_deck_laser_uniform_plasma}
[ -f "$DECK" ] || DECK="$HERE/$DECK"
DECK=$(cd "$(dirname "$DECK")" && pwd)/$(basename "$DECK")
EXE=${UPIC_EMMA:-$HERE/../../upic-emma}
if [ "$KOKKOS" -eq 1 ]; then
   EXE=${UPIC_EMMA:-$HERE/../../upic-emma-kokkos}
   if [ ! -x "$EXE" ]; then
      echo "no Kokkos executable $EXE: build it at the top of the repository with"
      echo "   make -f makefile-kokkos KOKKOS_HOME=<Kokkos install>"
      echo "   (add PRECISION=single for GeForce cards)"
      exit 1
   fi
elif [ "$GPU" -eq 1 ]; then
   EXE=${UPIC_EMMA:-$HERE/../../upic-emma-gpu}
   if [ ! -x "$EXE" ]; then
      echo "no GPU executable $EXE: build it at the top of the repository with"
      echo "   make -f makefile-tp12-gpu   (tp12, single precision)"
      echo "   make -f makefile-gpu        (double precision)"
      exit 1
   fi
fi
mkdir -p "$RUN"
cd "$RUN"
# the code reads ./input_deck and does not create its output folders
cp "$DECK" input_deck
mkdir -p results EMF e-CURRENT i-CURRENT
LOG=upic-emma.log
[ "$GPU" -eq 1 ] && LOG=upic-emma-gpu.log
[ "$KOKKOS" -eq 1 ] && LOG=upic-emma-kokkos.log
# Kokkos with a host backend runs each team on several threads: do not
# pin the ranks to one core each
BIND=""
[ "$KOKKOS" -eq 1 ] && BIND="--bind-to none"
mpirun -np "$NP" $BIND "$EXE" > $LOG
echo "done: output in $(pwd); plot with: python3 $HERE/plot_laser.py $(pwd)"
