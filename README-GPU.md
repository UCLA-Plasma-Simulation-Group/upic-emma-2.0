# UPIC-EMMA on the GPU (branch `gpu`)

This branch runs every routine of the UPIC-EMMA time step on NVIDIA GPUs (MPI + CUDA, one GPU per MPI process).
It is a port of the GPU skeleton library of the PIC skeleton codes (`PIC-skeleton-codes/gpu/gpupbpic2`, V. K. Decyk) to UPIC-EMMA's physics:

- double precision;
- non-square cells;
- relativistic and non-relativistic push;
- mobile ions;
- spectral, FDTD ("Yee") and PSATD Maxwell solvers;
- PML absorbing layers (Yee and implicit schemes);
- current/charge filter;
- laser antenna;
- Poynting vector;
- all diagnostics.

The input deck and the output files are the same as for `upic-emma`.

## Build and run

```
make -f makefile-gpu GPUARCH=sm_80 CUDA_PATH=/usr/local/cuda   # -> upic-emma-gpu
mpirun -np <number of GPUs> ./upic-emma-gpu
```

- `GPUARCH` is the compute capability of your GPU, for example `sm_70` (V100), `sm_80` (A100) or `sm_90` (H100). It must be sm_60 or newer.
- `makefile-gpu` expects `../Fortran-OpenPMD-File-Writers` (built as for the CPU code). Set `HDF_LIBPATH` for your HDF5 installation.
- nvcc only accepts some host compiler versions (CUDA 12.4-12.6: GCC up to 13). `makefile-gpu` uses `g++-13`, `g++-12`, ... when one is installed. Otherwise install one (`sudo apt install g++-13`) or name it with `NVCC_CCBIN=<compiler>`. Objects built this way link fine with a newer gfortran.
- Older GPUs work too. Fermi cards (e.g. Tesla M2070, `GPUARCH=sm_20`) need CUDA 8.0 with gcc 5 or older and `NVSTD=c++11`. CUDA 9 and 10 also need `NVSTD=c++11`. Before Pascal, double precision `atomicAdd` is emulated with `atomicCAS`.
- No CUDA Fortran is needed: the kernels are CUDA C, called from gfortran through `iso_c_binding`.
- ny must be divisible by the number of MPI processes.

## Perlmutter (NERSC)

```
module load PrgEnv-gnu cudatoolkit cray-hdf5-parallel
make -f makefile-perlmutter openpmd      # once: builds ../Fortran-OpenPMD-File-Writers with ftn
make -f makefile-perlmutter              # -> upic-emma-gpu (A100, sm_80)
make -f makefile-perlmutter test-cuda    # on a GPU node (salloc -C gpu -q interactive -N 1 -A <project>_g)
sbatch examples/perlmutter-job.sh        # one MPI process per GPU, 4 per node
```

## Tests (no GPU needed)

```
make -f makefile-gpu test        # kernel-by-kernel comparison with the CPU routines, 1 and 2 MPI ranks
make -f makefile-gpu emu         # upic-emma-gpu-emu: the whole GPU code, kernels emulated on the CPU
make -f makefile-gpu test-cuda   # the same kernel tests on a real GPU
```

The emulation (`source/cuda/gpu_compat.h`) runs each CUDA block with real threads, barriers and atomics, and uses FFTW in place of cuFFT. It is slow and meant only for checking correctness.

## Files

| file | content | ported from |
|---|---|---|
| `source/cuda/gpu_compat.h` | CUDA / CPU-emulation layer, complex type | – |
| `source/cuda/gpulib2.cu` | device memory, guard cells, reductions | skeleton `gpulib2.cu` |
| `source/cuda/gpupush2.cu` | push, charge/current/Darwin deposits, tile sort | skeleton `gpupbpush2.cu` + `libmpbpush2.f`, `libmpcurd2.f` |
| `source/cuda/gpufft2.cu` | 2D real-to-complex FFT (cuFFT), same layout as `wmpfft2rn` | skeleton `gpupfft2.cu` + `libmpfft2.f` |
| `source/cuda/gpufield2.cu` | Fourier-space solvers: Poisson, cuperp, Darwin, MAXWEL2, PSATD, YEE, EMFIELD, PML split-field solvers | **generated** from `libmpfield2.f`, `libmpfieldpml2.f` |
| `source/cuda/gpufield2_hand.cu` | current/charge filter, external B field | `modmpfield2.f90` |
| `source/cuda/gpupml2.cu` | PML damping and energies, Poynting vector, laser antenna | `modmpfieldpml2.f90`, `diag.f90`, `antenna.f90` |
| `source/f90/gpplib2.f90` | MPI glue: FFT transpose, guard cells, particle exchange | skeleton `gpplib2.f90` |
| `source/f90/gpupml2.f90` | PML driver, special-mode init, Poynting, antenna | `modmpfieldpml2.f90` … |
| `source/f90/upic-emma-gpu.f90` | main program | `upic-emma.f90` |
| `source/test/` | `test_gpu`: every GPU routine against its CPU routine | – |

### Regenerating the solver kernels

`gpufield2.cu` and `gpufield2_c.f90` are generated from the Fortran by `source/cuda/tools/gen_gpufield2.py` (translator: `f2cu.py`). After changing a solver in `libmpfield2.f` or `libmpfieldpml2.f`, run:

```
python3 source/cuda/tools/gen_gpufield2.py
make -f makefile-gpu test
```

## Differences from the CPU code

- Particles are sorted in 16×16-cell tiles. The CPU code uses 8×2048, which cannot fit in GPU shared memory. Only the particle order changes, so results agree to round-off.
- With `plasma .false.` the current is reset every step. In the CPU code, the in-place FFT leaves `cutot` holding last step's transform, and the antenna adds to it.
- The antenna with `propdir 2` uses phase 0. The CPU routine uses an uninitialized `phi`.
- The unused `cu_diag` inverse FFT is skipped.

## Quirks of the CPU solvers, kept on purpose

The GPU solvers reproduce these exactly so that results match; they look like bugs and are worth a look:

- `MPPMAXWEL2_PSATD`: the kx=0/ky=ny/2 and kx=nx/2/ky=ny/2 modes use `dky = ky(nyh)`, the value left over from the k loop, instead of `ky(nyh+1)`. The (nx/2, ny/2) mode uses `cdth` instead of `cdth_corr`.
- `MPPMAXWELB2YEEPML`: the ky=ny/2 row of each column uses `dky = ky(nyh)`.
- CPU code (not the GPU branch): the 33×33 tile scratch arrays of the push/deposit routines overflow when a rank holds more than 32 rows of cells (my = 2048).

## Verification

- `make -f makefile-gpu test`: 108 comparisons with the CPU routines (FFT, guard cells, push/sort/deposits, all 15 field solvers, PML steps for both schemes with the spectral and FDTD operators, Poynting, antenna) on 1, 2 and 4 MPI ranks. Field kernels agree bit for bit; sums agree to ~1e-15.
- Full runs, CPU `upic-emma` against emulated `upic-emma-gpu`:
  - pair shock (PSATD, filter, relativistic pairs): all energies agree to 1e-14; HDF5 fields and phase-space bins identical;
  - laser into plasma with Yee PML (355 steps): energies, PML and escaped energies agree to 1e-14.
- Not yet run on a real GPU. `make -f makefile-gpu test-cuda` is the first thing to run on one.
