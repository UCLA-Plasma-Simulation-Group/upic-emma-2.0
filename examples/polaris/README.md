# Large collisional runs on Polaris (ALCF)

Four cases with a known answer. The size per GPU is fixed, so more nodes means a wider box, not
different physics: the same answer must come out on 1 node and on 100.

| case | program | default size | answer |
|---|---|---|---|
| `langdon` | upic-es-gpu | 17 M electrons per GPU, 50 000 steps | flat-topped f(v): T and exponent m from the Fokker-Planck equation |
| `laser` | upic-emma-gpu, relativistic, mobile ions, Z = 4 | 25 M electrons + 25 M ions per GPU, about 9 100 steps | damping of the laser in a 200 c/omega_pe slab: 41 % |
| `spitzer` | upic-es-gpu | 64 M electrons per GPU, 30 000 steps | Spitzer heat conductivity |
| `spitzer-em` | upic-emma-gpu, relativistic collisions | 21 M electrons per GPU, 12 500 steps | the same conductivity from the electromagnetic code |

## Steps

    source examples/polaris/env.sh
    make -f makefile-polaris check
    make -f makefile-polaris -j 8
    make -f makefile-polaris test_coll test_heat test_gpu

    S=/path/to/upic-emma-2.0/examples/polaris/submit.sh     # run it from a folder on /eagle
    $S PROJECT test                        # 1 node: kernel tests and timing of the three cases
    $S PROJECT langdon 1                   # 4 GPUs
    $S PROJECT laser 1
    $S PROJECT laser 1 --no-collisions     # reference: no damping
    $S PROJECT spitzer 1 --klam 0.06 --rows 32 --ppc 128
    $S PROJECT spitzer 16                  # 64 GPUs, 4.1 G electrons, k lambda_mfp = 0.01
    $S PROJECT spitzer-em 2 --dT 0.2       # EM code, 8 GPUs, k lambda_mfp = 0.06, 170 M electrons

Run `test` first. The speed on an A100 has not been measured: `total loop time` of the timing runs
(500 steps) times (steps of the case / 500) is the time the case needs. Then set `WALL=hh:mm:ss`, or
make the case smaller (`--rows`, `--ppc`, `--tend`). `DRY=1` writes the folder and shows the qsub
command without submitting. The code has no restart: a job that runs out of time loses nothing
already written, and `check_run.py` works on the part that is there.

`make_decks.py --help` lists the options (density, temperature, Z, Coulomb logarithm, a0, sizes).

## Interactive: 8 GPUs, 1 hour

    qsub -I -A PROJECT -q debug -l select=2:system=polaris -l walltime=01:00:00 -l filesystems=home:eagle
    cd /eagle/PROJECT/...
    H=/path/to/upic-emma-2.0/examples/polaris/run_here.sh
    $H spitzer --ppc 32 --dT 0.2          # k lambda_mfp = 0.01, 255 M electrons
    LIMIT=20 $H laser                     # LIMIT: minutes, default 45

It times 100 steps, says how long the case needs, runs it, and packs the results. If the limit stops
the run, the output so far is kept and can be checked.

## Results

Each job ends by packing the deck, logs and small result files into `RUN_FOLDER.tar.gz`
(`collect.sh RUN_FOLDER` does it by hand); no particle or field dumps. To check a run:

    module load conda; conda activate base
    python3 examples/polaris/check_run.py run_spitzer_16n.tar.gz
    python3 examples/polaris/check_run.py run_laser_1n.tar.gz run_laser_1n_2.tar.gz   # second: no collisions

## Heat flux on the grid

    $H spitzer --ppc 32 --dT 0.2 --heat-flux 1000

adds `#heat_flux`: q1, q2, q3 and T of every species on the full grid, every 1000/omega_pe, averaged
over samples taken every 10 steps (`#nmom`), in `e-CURRENT/` (and `i-CURRENT/` with mobile ions). All
three cases can use it, also `laser` (relativistic). One output of the 8-GPU Spitzer case is about
130 MB; these files are not packed by `collect.sh`. The Spitzer check does not need them: it uses
`moments_x.bin`, which sums over y first. On the grid, with N particles behind a value, T is low by
1/N and q by 3/N (N: about the number of particles per cell; averaging over y afterwards does not remove this).

    import h5py                                                       # module load conda
    f = h5py.File('e-CURRENT/currents00005000.h5')
    q1 = f['data/00005000/fields/q1'][()]                             # [y, x]

`make -f makefile-polaris test-heat` compares the GPU kernel with the CPU routine (inside a job).

## Heat conduction with the EM code

`spitzer-em` is `spitzer` in the units of upic-emma (velocities in c, lengths in c/omega_pe), with
cells of one Debye length. The default box is the short one of the OSHUN comparison
(k lambda_mfp = 0.06, expected kappa about 2.91); `--klam 0.01` gives the box of `spitzer`.

At 0.3 keV a Debye length is 0.024 c/omega_pe, and the leap-frog Maxwell solver would need
dt < 0.011/omega_pe. The deck uses the solver with exact vacuum dispersion instead (`#psatd`), with
dt = 0.2 (`--dt`), as in `spitzer`. That solver is unstable where |k| c dt is close to pi, so `#filter_k` removes the
current and charge above k_c = 1.68/(c dt), 0.20/lambda_De here. Do not change `#dt`, `#cfl` or
`#filter_k` by hand: with a cut-off only 1.5 times higher a test blew up
within 35/omega_pe (dt = 0.1).

Checked with the CPU code (same deck, 32 per cell, 10368 x 8 cells, mean of two runs): kappa = 2.73,
against 2.81 from upic-es, each +- 0.05 from run to run; 2.91 is expected without particle noise,
which lowers it by about 4.5 % at 32 per cell and 1 % at the default 128.

The deck uses `#temperature_x` (temperature profile, Maxwellian in momentum/mass, for T << m c^2) and
`#Delta_t_mom` (`results/moments_x.bin`: with relativistic particles v = u/gamma, u v for the squares
and the flux of kinetic energy).

## Collisions and the current (upic-emma-gpu)

Collisions act in the middle of the position push, and the current is the mean of those before and
after them (Vay et al., arXiv:2410.14859, "mid x-push"); this costs one more current deposit per
collision step. `#coll_avg_current .false.` restores the current after the collisions only, which
heats the plasma at a rate of order nu (omega_pe dt)^2 / (particles per cell). With the CPU code at
nu = 0.3, dt = 0.3, 4 per cell: T 14 % above its minimum at t = 1200 without the mean, no heating with it.

## Noise

Scatter in the results falls as 1/sqrt(all particles), so more GPUs help. Particle noise also acts like
extra electron-electron collisions: this falls as 1/(particles per cell) and does NOT improve with more
GPUs. Measured with upic-es, collisions off, relative to the real e-e rate of the case: langdon 1.4 with
64 per cell, 0.17 with 512, 0.09 with 1024 (no smoothing); spitzer 0.011 with 64 and 0.005 with 128
(`#ax`, `#ay` 1.5). Smoothing by 1.5 cells lowers it about 4 times, so keep it, and raise `--ppc`, not
only `--gpus`, if this matters. In the laser case the numerical damping is estimated at about 4 %;
subtract the `--no-collisions` run.

## Limits

* One GPU holds at most about 280 M particles per species (32-bit array sizes), less if memory runs out:
  about 85 bytes per electron or ion in double precision.
* `--rows` is a multiple of 16 (the tile size), at least 16 per GPU.
* upic-emma-gpu still loads particles with every rank drawing all random numbers; its start gets slow
  beyond about 1 G particles. upic-es-gpu uses `#fast_load`.
* Collisions are in the CUDA codes only, not in the Kokkos version.
