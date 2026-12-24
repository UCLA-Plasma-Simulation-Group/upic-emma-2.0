# Modules for UPIC-EMMA on Polaris:  source examples/polaris/env.sh
module restore 2>/dev/null
module use /soft/modulefiles
module swap PrgEnv-nvidia PrgEnv-gnu 2>/dev/null || module load PrgEnv-gnu
module unload darshan 2>/dev/null
module load cuda/13.0 || module load cudatoolkit-standalone
module load craype-x86-milan
module load cray-hdf5-parallel cray-fftw
export OMP_NUM_THREADS=1
