# Modules for UPIC-EMMA on Perlmutter:  source examples/perlmutter/env.sh
module load PrgEnv-gnu cudatoolkit
module load cray-hdf5-parallel cray-fftw
# MPI data goes through host memory; without this the MPI library may ask
# for a GPU transport library that the programs do not use
export MPICH_GPU_SUPPORT_ENABLED=0
export OMP_NUM_THREADS=1
