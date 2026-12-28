# Collision test cases on Perlmutter (NERSC)

The cases, decks and checks are those of `examples/polaris/README.md`; only the modules and the job
scripts differ. One MPI process per A100, 4 per node.

    source examples/perlmutter/env.sh
    make -f makefile-perlmutter check
    make -f makefile-perlmutter -j 8
    make -f makefile-perlmutter test_coll test_heat

    cd $PSCRATCH
    S=/path/to/upic-emma-2.0/examples/perlmutter/submit.sh
    export MAIL=you@example.edu                    # optional: mail at start, end and failure
    $S PROJECT test                                # kernel tests and timings, 1 node, debug
    $S PROJECT spitzer 2 --ppc 32 --dT 0.2         # 8 GPUs, k lambda_mfp = 0.01, 255 M electrons
    $S PROJECT spitzer-em 2 --dT 0.2               # the same with the EM code, k lambda_mfp = 0.06
    $S PROJECT langdon 2                           # inverse bremsstrahlung
    $S PROJECT laser 2

Each run times 100 steps, prints how long the case needs (`job-*.log`), runs it, and packs the
results into `RUN_FOLDER.tar.gz`. `WALL=minutes` sets the time limit (default 60) and `QOS=debug`
the queue (at most 30 minutes). A run that reaches the limit keeps its output and can be checked.

Without waiting for a batch job: the same command inside

    salloc -A PROJECT -C gpu -q interactive -N 2 -t 60 --ntasks-per-node=4 --gpus-per-task=1 -c 32

runs at once on the nodes of the allocation.

    module load python
    python3 examples/polaris/check_run.py run_spitzer_2n.tar.gz
