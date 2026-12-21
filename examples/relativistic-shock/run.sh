#!/bin/bash
# Run an example deck of this folder in a fresh run folder.
#   ./run.sh [--gpu|--kokkos] [MPI ranks] [run folder] [deck]
#   defaults: largest power of 2 <= number of physical cores, ./run,
#             input_deck_pair_shock
#   e.g.      ./run.sh 8 shock1
#   --gpu     run on GPUs: one MPI rank per GPU, default ranks = number of
#             GPUs (power of 2), executable ../../upic-emma-gpu
#   e.g.      ./run.sh --gpu            (all GPUs of this machine)
#             ./run.sh --gpu 1 shock_gpu
#   --kokkos  the same with the Kokkos build, executable
#             ../../upic-emma-kokkos (makefile-kokkos); with a Kokkos
#             host (OpenMP) build set OMP_NUM_THREADS >= 8
#   e.g.      ./run.sh --kokkos 1 run_kokkos
# The ranks must divide 2^indy = 256 (the deck uses N_threads 1, one
# core per rank).  For OpenMP instead, set #N_threads 0 in the deck and
# run ./run.sh 1 (one rank, unpinned, threads on all cores).  The executable is ../../upic-emma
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
# physical cores (Open MPI allows one rank per core by default; nproc also
# counts hyperthreads)
NC=$(lscpu -p=Core,Socket 2>/dev/null | grep -v '^#' | sort -u | wc -l)
[ "$NC" -gt 0 ] || NC=$(nproc)
# with --gpu: one rank per GPU
if [ "$GPU" -eq 1 ]; then
   NC=$(nvidia-smi -L 2>/dev/null | grep -c '^GPU' || true)
   [ "$NC" -gt 0 ] || NC=1
fi
P2=1; while [ $((P2*2)) -le $NC ]; do P2=$((P2*2)); done
NP=${1:-$P2}
RUN=${2:-run}
HERE=$(cd "$(dirname "$0")" && pwd)
DECK=${3:-input_deck_pair_shock}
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
# one rank with OpenMP threads (#N_threads 0 or > 1 in the deck): do not pin
# the rank to one core, or all its threads share that core
BIND=""
[ "$NP" -eq 1 ] && BIND="--bind-to none"
# Kokkos with a host backend runs each team on several threads
[ "$KOKKOS" -eq 1 ] && BIND="--bind-to none"
LOG=upic-emma.log
[ "$GPU" -eq 1 ] && LOG=upic-emma-gpu.log
[ "$KOKKOS" -eq 1 ] && LOG=upic-emma-kokkos.log
mpirun -np "$NP" $BIND "$EXE" > $LOG
echo "done: output in $(pwd); plot with: python3 $HERE/plot_shock.py $(pwd)"
