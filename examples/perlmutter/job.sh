#!/bin/bash
# Started by submit.sh, in the run folder; TOP, CASE and LIMIT (minutes) come
# from there.  One MPI process per GPU, 4 GPUs per node.
#SBATCH --ntasks-per-node=4
#SBATCH --gpus-per-task=1
#SBATCH -c 32
#SBATCH -o job-%j.log
T0=$SECONDS
source "$TOP/examples/perlmutter/env.sh"
ulimit -s unlimited 2>/dev/null
N=${SLURM_JOB_NUM_NODES:-1}; NG=$((4*N))
run() {   # run FOLDER PROGRAM MINUTES
   ( cd "$1" && mkdir -p results EMF e-CURRENT i-CURRENT &&
     timeout -k 30 "$3m" srun -N $N -n $NG --ntasks-per-node=4 -c 32 --gpus-per-task=1 \
        --cpu-bind=cores "$TOP/$2" > run.log 2>&1 )
   rc=$?
}
prog() { case $1 in laser|spitzer-em) echo upic-emma-gpu;; *) echo upic-es-gpu;; esac; }
if [ "$CASE" = test ]; then
   ( cd "$TOP" && make -f makefile-perlmutter test-coll ) 2>&1 | tee test-coll.log
   ( cd "$TOP" && make -f makefile-perlmutter test-heat ) 2>&1 | tee test-heat.log
   for c in langdon spitzer laser; do
      run timing_$c $(prog $c) 8
      echo "timing $c: exit code $rc, $(grep 'total loop time\|total and additional time' timing_$c/run.log | tail -1)"
   done
   exit
fi
P=$(prog "$CASE")
# inside salloc the allocation may be older than this run: use the time that is left
END=$(date -d "$(squeue -h -j "$SLURM_JOB_ID" -o %e 2>/dev/null)" +%s 2>/dev/null)
if [ -n "$END" ]; then
   REAL=$(( (END - $(date +%s))/60 - 3 ))
   if [ $REAL -gt 0 ] && [ $REAL -lt $LIMIT ]; then LIMIT=$REAL; echo "$LIMIT min are left in this allocation"; fi
fi
echo "timing 100 steps on $NG GPUs ..."
S=$SECONDS; run timing $P 15
[ $rc -eq 0 ] || { echo "timing run failed ($rc):"; tail -20 timing/run.log; exit 1; }
LEFT=$((LIMIT - (SECONDS-T0)/60)); [ $LEFT -ge 1 ] || LEFT=1
python3 - $((SECONDS-S)) $LEFT <<'PY'
import re, sys
wall, lim = float(sys.argv[1]), float(sys.argv[2])
s = open("timing/run.log", errors="replace").read()
g = lambda k: [float(x) for x in re.findall(k + r"\s*=\s*([-+.\dEe]+)\s*([-+.\dEe]*)", s)[-1] if x]
loop = sum(g("total loop time") if "total loop time" in s else g("total and additional time"))
t_end = lambda f: float(re.search(r"^#t_end (\S+)", open(f).read(), re.M).group(1))
m = loop*t_end("input_deck")/t_end("timing/input_deck")/60 + max(0., wall - loop)/60
print("%.0f ms per step; the case needs about %.0f min, %.0f min are left" % (10*loop, m, lim))
if m > lim: print("it will be stopped at the limit: set a longer WALL, or halve --ppc")
PY
run . $P $LEFT
case $rc in 0) echo finished;; 124|137) echo "stopped after $LEFT min: the output so far is kept";;
   *) echo "exit code $rc"; tail -20 run.log;; esac
bash "$TOP/examples/polaris/collect.sh" .
