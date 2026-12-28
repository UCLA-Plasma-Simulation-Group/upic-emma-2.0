#!/bin/bash
# Writes the deck in a new run folder and submits the job.
#   submit.sh PROJECT CASE [NODES] [options of make_decks.py]
# CASE: test      kernel tests and three timing runs, 1 node, debug queue
#       langdon   flat-topped f(v), upic-es-gpu
#       laser     collisional absorption, upic-emma-gpu
#       spitzer   heat conduction, upic-es-gpu
#       spitzer-em  heat conduction with the EM code, upic-emma-gpu
# DRY=1 only writes the folder.  WALL=hh:mm:ss and QUEUE=... override the choice.
set -e
[ $# -ge 2 ] || { sed -n '2,11p' "$0"; exit 1; }
PROJ=$1; CASE=$2; NODES=${3:-1}; shift 2; [ $# -gt 0 ] && shift
TOP=$(cd "$(dirname "$0")/../.." && pwd); MK="python3 $TOP/examples/polaris/make_decks.py"
case $CASE in test) NODES=1;; langdon|laser|spitzer|spitzer-em) ;; *) echo "unknown case $CASE"; exit 1;; esac
if [ "$NODES" -le 2 ]; then Q=debug; W=01:00:00
elif [ "$NODES" -lt 10 ]; then Q=debug-scaling; W=01:00:00
else Q=prod; W=03:00:00; fi
DIR=run_${CASE}_${NODES}n; i=1
while [ -e "$DIR" ]; do i=$((i+1)); DIR=run_${CASE}_${NODES}n_$i; done
mkdir "$DIR"
if [ "$CASE" = test ]; then
   for c in langdon laser spitzer; do mkdir "$DIR/bench_$c"; done
   $MK langdon --gpus 4 --bench 500 > "$DIR/bench_langdon/input_deck"
   $MK laser   --gpus 4 --bench 500 > "$DIR/bench_laser/input_deck"
   $MK spitzer --gpus 4 --klam 0.06 --rows 32 --ppc 128 --bench 500 > "$DIR/bench_spitzer/input_deck"
else
   $MK "$CASE" --gpus $((4*NODES)) "$@" > "$DIR/input_deck"
   grep '^# ' "$DIR/input_deck"
fi
cd "$DIR"
CMD=(qsub -A "$PROJ" -q "${QUEUE:-$Q}" -l "walltime=${WALL:-$W}" -l "select=$NODES:system=polaris"
     -N "upic_$CASE" -v "TOP=$TOP,CASE=$CASE" "$TOP/examples/polaris/job.pbs")
echo "folder $PWD"; echo "${CMD[@]}"
[ -n "$DRY" ] || "${CMD[@]}"
