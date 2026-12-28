#!/bin/bash
# Runs a case inside an interactive job, on all GPUs of the job:
#   qsub -I -A PROJECT -q debug -l select=2:system=polaris -l walltime=01:00:00 -l filesystems=home:eagle
#   cd /eagle/PROJECT/...
#   /path/to/upic-emma-2.0/examples/polaris/run_here.sh CASE [options of make_decks.py]
# CASE: langdon, laser, spitzer or spitzer-em.  First 100 steps are timed; then the case
# runs for at most LIMIT minutes (default 45) and the results are packed.
# A run that is stopped by LIMIT keeps its output and can still be checked.
[ $# -ge 1 ] || { sed -n '2,9p' "$0"; exit 1; }
[ -f "$PBS_NODEFILE" ] || { echo "not inside a PBS job (qsub -I first)"; exit 1; }
CASE=$1; shift
case $CASE in laser|spitzer-em) EXE=upic-emma-gpu;; langdon|spitzer) EXE=upic-es-gpu;; *) echo "unknown case $CASE"; exit 1;; esac
TOP=$(cd "$(dirname "$0")/../.." && pwd)
source "$TOP/examples/polaris/env.sh"
[ -x "$TOP/$EXE" ] || { echo "$TOP/$EXE is not built"; exit 1; }
ulimit -s unlimited 2>/dev/null
NG=$((4*$(sort -u "$PBS_NODEFILE" | wc -l))); LIMIT=${LIMIT:-45}
MK="python3 $TOP/examples/polaris/make_decks.py"
DIR=run_${CASE}_${NG}gpu; i=1
while [ -e "$DIR" ]; do i=$((i+1)); DIR=run_${CASE}_${NG}gpu_$i; done
mkdir -p "$DIR/timing" || exit 1
$MK "$CASE" --gpus $NG "$@" > "$DIR/input_deck" || exit 1
$MK "$CASE" --gpus $NG "$@" --bench 100 > "$DIR/timing/input_deck" || exit 1
grep '^# ' "$DIR/input_deck"
run() {   # run FOLDER MINUTES
   ( cd "$1" && mkdir -p results EMF e-CURRENT i-CURRENT &&
     timeout "$2m" mpiexec -n $NG --ppn 4 --depth=8 --cpu-bind depth \
        "$TOP/examples/polaris/set_affinity_gpu.sh" "$TOP/$EXE" > run.log 2>&1 )
}
echo "timing 100 steps on $NG GPUs in $DIR ..."
S=$SECONDS; run "$DIR/timing" 15; rc=$?
[ $rc -eq 0 ] || { echo "timing run failed ($rc):"; tail -20 "$DIR/timing/run.log"; exit 1; }
python3 - "$DIR" $((SECONDS-S)) "$LIMIT" <<'PY'
import re, sys
d, wall, lim = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
s = open(d + "/timing/run.log", errors="replace").read()
g = lambda k: [float(x) for x in re.findall(k + r"\s*=\s*([-+.\dEe]+)\s*([-+.\dEe]*)", s)[-1] if x]
loop = sum(g("total loop time") if "total loop time" in s else g("total and additional time"))
def t_end(f):
    return float(re.search(r"^#t_end (\S+)", open(f).read(), re.M).group(1))
m = loop*t_end(d + "/input_deck")/t_end(d + "/timing/input_deck")/60
start = max(0., wall - loop)/60
print(f"{1000*loop/100:.0f} ms per step; the case needs about {m+start:.0f} min ({start:.1f} min to start), the limit is {lim:.0f} min")
if m + start > lim: print("it will be stopped at the limit; halve --ppc to finish in about half the time")
PY
echo "running, follow it with: tail -f $DIR/run.log"
run "$DIR" "$LIMIT"; rc=$?
case $rc in 0) echo finished;; 124) echo "stopped at $LIMIT min: the output so far is kept";; *) echo "exit code $rc"; tail -20 "$DIR/run.log";; esac
bash "$TOP/examples/polaris/collect.sh" "$DIR"
