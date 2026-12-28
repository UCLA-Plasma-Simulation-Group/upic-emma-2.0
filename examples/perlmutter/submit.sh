#!/bin/bash
# Collision test cases on Perlmutter.  Run it from a folder on $PSCRATCH:
#   submit.sh PROJECT CASE [NODES] [options of make_decks.py]
# CASE: test      kernel tests and 100-step timings of all cases, 1 node
#       spitzer   heat conduction, upic-es-gpu
#       langdon   flat-topped f(v) (inverse bremsstrahlung), upic-es-gpu
#       laser     collisional absorption, upic-emma-gpu
#       spitzer-em  heat conduction with the EM code, upic-emma-gpu
# On a login node it submits a batch job.  Inside salloc it runs at once, on
# all nodes of the allocation (NODES is then ignored).
# Environment:  WALL=minutes (test 30, else 60)   QOS=regular|debug|premium
#               MAIL=you@example.edu              DRY=1: only write the folder
[ $# -ge 2 ] || { sed -n '2,12p' "$0"; exit 1; }
PROJ=$1; CASE=$2; shift 2
NODES=1; case ${1:-} in ''|-*) ;; *) NODES=$1; shift;; esac
[ -n "$SLURM_JOB_ID" ] && NODES=$SLURM_JOB_NUM_NODES
[ "$NODES" -ge 1 ] 2>/dev/null || { echo "NODES must be a number, not '$NODES'"; exit 1; }
HERE=$(cd "$(dirname "$0")" && pwd); TOP=$(cd "$HERE/../.." && pwd)
MK="python3 $TOP/examples/polaris/make_decks.py"
case $CASE in
   test) [ -n "$SLURM_JOB_ID" ] || NODES=1; NEED="upic-es-gpu upic-emma-gpu test_coll test_heat";;
   laser|spitzer-em) NEED=upic-emma-gpu;; langdon|spitzer) NEED=upic-es-gpu;;
   *) echo "unknown case $CASE"; exit 1;; esac
for f in $NEED; do [ -x "$TOP/$f" ] || { echo "$TOP/$f is not built"; exit 1; }; done
if [ "$CASE" = test ]; then WALL=${WALL:-30}; QOS=${QOS:-debug}; else WALL=${WALL:-60}; QOS=${QOS:-regular}; fi
NG=$((4*NODES)); DIR=run_${CASE}_${NODES}n; i=1
while [ -e "$DIR" ]; do i=$((i+1)); DIR=run_${CASE}_${NODES}n_$i; done
if [ "$CASE" = test ]; then
   for c in langdon spitzer laser; do
      mkdir -p "$DIR/timing_$c" && $MK $c --gpus $NG --bench 100 > "$DIR/timing_$c/input_deck" || exit 1
   done
else
   mkdir -p "$DIR/timing" && $MK "$CASE" --gpus $NG "$@" > "$DIR/input_deck" &&
   $MK "$CASE" --gpus $NG "$@" --bench 100 > "$DIR/timing/input_deck" || exit 1
   grep '^# ' "$DIR/input_deck"
fi
cd "$DIR" || exit 1
export TOP CASE LIMIT=$((WALL-5))
echo "folder $PWD"
if [ -n "$SLURM_JOB_ID" ]; then
   [ -n "$DRY" ] || bash "$HERE/job.sh"
   exit
fi
CMD=(sbatch -A "$PROJ" -C gpu -q "$QOS" -t "$WALL" -N "$NODES" -J "upic_$CASE")
[ -n "$MAIL" ] && [[ $MAIL == *@* ]] && CMD+=(--mail-user="$MAIL" --mail-type=BEGIN,END,FAIL)
CMD+=("$HERE/job.sh")
echo "${CMD[@]}"
[ -n "$DRY" ] || "${CMD[@]}"
