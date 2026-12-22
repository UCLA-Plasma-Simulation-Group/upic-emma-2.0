#!/bin/bash
# Run an example deck of this folder in a fresh run folder.
#   ./run.sh [--gpu|--kokkos] [MPI ranks] [run folder] [deck]
#   defaults: CPU code upic-emma, 2 ranks (1 with --gpu or --kokkos),
#             ./run, input_deck_laser_slab
#   --gpu     CUDA code upic-emma-gpu, one rank per GPU
#   --kokkos  Kokkos code upic-emma-kokkos, one rank per GPU
#   e.g.      ./run.sh 2 run_iaw input_deck_ion_acoustic
#             ./run.sh --gpu 1 run_iaw input_deck_ion_acoustic
# Then:       python3 check_ae.py run      (or run_iaw)
# The executable is at the top of the repository unless UPIC_EMMA points
# elsewhere.
set -e
NAME=upic-emma; NPDEF=2; BUILD="make -f makefile-tp12 upic-emma"
case "$1" in
--gpu)    NAME=upic-emma-gpu; NPDEF=1; shift
          BUILD="make -f makefile-tp12-gpu upic-emma-gpu";;
--kokkos) NAME=upic-emma-kokkos; NPDEF=1; shift
          BUILD="make -f makefile-kokkos upic-emma-kokkos";;
esac
NP=${1:-$NPDEF}
RUN=${2:-run}
HERE=$(cd "$(dirname "$0")" && pwd)
DECK=${3:-input_deck_laser_slab}
[ -f "$DECK" ] || DECK="$HERE/$DECK"
DECK=$(cd "$(dirname "$DECK")" && pwd)/$(basename "$DECK")
EXE=${UPIC_EMMA:-$HERE/../../$NAME}
if [ ! -x "$EXE" ]; then
   echo "no executable $EXE: build it at the top of the repository with"
   echo "   $BUILD"
   exit 1
fi
# the HDF5 writer does not replace the dumps of an earlier run
if ls "$RUN"/EMF/*.h5 >/dev/null 2>&1; then
   echo "$RUN already holds the output of a run: delete it or choose another"
   echo "run folder (existing .h5 files would not be replaced)"
   exit 1
fi
mkdir -p "$RUN"
cd "$RUN"
cp "$DECK" input_deck
mkdir -p results EMF e-CURRENT i-CURRENT
mpirun -np "$NP" "$EXE" > $NAME.log
echo "done: output in $(pwd); check with: python3 $HERE/check_ae.py $(pwd)"
