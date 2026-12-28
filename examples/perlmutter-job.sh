#!/bin/bash
# Batch job for the GPU version of UPIC-EMMA on Perlmutter (NERSC).
# One MPI process per A100; ny of the input deck must be divisible by
# the number of processes.  Submit from a run directory that contains
# input_deck:   sbatch /path/to/upic-emma-2.0/examples/perlmutter-job.sh
#SBATCH -A m0000_g              # your project, with the _g suffix for GPU
#SBATCH -C gpu
#SBATCH -q regular
#SBATCH -t 01:00:00
#SBATCH -N 1                    # nodes (4 GPUs each)
#SBATCH --ntasks-per-node=4
#SBATCH --gpus-per-task=1
#SBATCH -c 32                   # CPU cores per process
#SBATCH -J upic-emma-gpu

module load PrgEnv-gnu cudatoolkit cray-hdf5-parallel cray-fftw
export MPICH_GPU_SUPPORT_ENABLED=0      # MPI data goes through host memory

EXE=${UPIC_EMMA_GPU:-$HOME/upic-emma-2.0/upic-emma-gpu}
mkdir -p results EMF e-CURRENT i-CURRENT
export OMP_NUM_THREADS=1
srun --cpu-bind=cores $EXE > upic-emma-gpu.log
