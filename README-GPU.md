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

## Single precision

`PRECISION=single` builds everything (Fortran without `-fdefault-real-8`, CUDA with `-DGPU_SINGLE`) in single precision. This is the right choice for GeForce cards, which run double precision 32× slower than single. Energy sums are still accumulated in double, as in the CPU code. Objects go to `build-gpu-single/`, so both precisions can be built side by side.

```
make -f makefile-gpu PRECISION=single GPUARCH=sm_75
make -f makefile-tp12-gpu                   # the same, for tp12 (RTX 2060)
make -f makefile-tp12-gpu test-cuda
```

Checked: all 108 kernel tests pass in single precision; the largest difference from the single precision CPU routines is 1.4e-6 relative. The pair-shock run agrees with the single precision CPU code to 1e-7 to 1e-6 in every energy over the run. In single mode the kernels do no double precision arithmetic other than the energy accumulations.

## Perlmutter (NERSC)

```
module load PrgEnv-gnu cudatoolkit cray-hdf5-parallel
make -f makefile-perlmutter openpmd      # once: builds ../Fortran-OpenPMD-File-Writers with ftn
make -f makefile-perlmutter              # -> upic-emma-gpu (A100, sm_80)
make -f makefile-perlmutter test-cuda    # on a GPU node (salloc -C gpu -q interactive -N 1 -A <project>_g)
sbatch examples/perlmutter-job.sh        # one MPI process per GPU, 4 per node
```

## Kokkos

`makefile-kokkos` builds the Kokkos version of the GPU library, `source/kokkos`, with the Fortran of the GPU branch (`upic-emma-kokkos`). The Kokkos files are written in the style of the Kokkos skeleton codes (`PIC-skeleton-codes/kokkos`): each kernel is a `KOKKOS_INLINE_FUNCTION` that takes the team handle and its scratch memory, and is launched with `kk_launch` and a `KOKKOS_LAMBDA`, with the algorithms of the CUDA kernels unchanged:

| CUDA | Kokkos |
|---|---|
| thread block | team of a `Kokkos::TeamPolicy` (one team per block) |
| `threadIdx.x`, `blockDim.x` | `team.team_rank()`, `team.team_size()` |
| `blockIdx.x + gridDim.x*blockIdx.y`, `blockIdx.x` | `team.league_rank()` |
| `gridDim.x` (1D grids) | `team.league_size()` |
| dynamic `__shared__` memory | team scratch memory, level 0 (`kk_shm`) |
| `__syncthreads()` | `team.team_barrier()` |
| `atomicAdd` | `Kokkos::atomic_fetch_add` |
| `kernel<<<grid,block,ns>>>(args)` | `kk_launch("kernel",grid,block,ns,KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {kernel(team,kk_shm,args);})` |
| `cudaMalloc`, `cudaMemcpy`, `cudaMemset` | `kokkos_malloc`, `deep_copy` of unmanaged views |
| cuFFT | cuFFT on the Kokkos stream (CUDA backend), FFTW (host backends) |

| file | content | CUDA source |
|---|---|---|
| `source/kokkos/kkdefs.h` | Kokkos types, `kk_launch`, complex type, `block_sum` | `gpu_compat.h` |
| `source/kokkos/kklib2.cpp` | Kokkos init, device memory, guard cells, reductions | `gpulib2.cu` |
| `source/kokkos/kkpush2.cpp` | push, deposits, tile sort | `gpupush2.cu` |
| `source/kokkos/kkfft2.cpp` | 2D FFT (cuFFT or FFTW) | `gpufft2.cu` |
| `source/kokkos/kkfield2.cpp`, `kkfield2_hand.cpp` | Fourier-space field solvers, filter | `gpufield2.cu`, `gpufield2_hand.cu` |
| `source/kokkos/kkpml2.cpp` | PML, Poynting vector, antenna | `gpupml2.cu` |
| `source/kokkos/kkae2.cpp` | adiabatic electrons, one-way boundary | `gpuae2.cu` |

Each `kk*.cpp` file is a routine-for-routine translation of one CUDA file: every kernel, device function and `extern "C"` entry point keeps its name, arguments and algorithm, so the Fortran interfaces (`gpulib2_c.f90`, `gpufield2_c.f90`, ...) serve both libraries. The CUDA sources in `source/cuda` are plain CUDA (plus the CPU emulation) and contain no Kokkos code. A change to a CUDA kernel, or a regenerated `gpufield2.cu`, has to be carried over to the matching `kk*.cpp` by hand; `make -f makefile-kokkos test` then checks it against the CPU routines.

Build Kokkos once (4.x or 5.x, CMake install), with the CUDA backend for GPUs (Kokkos 5 needs `-DCMAKE_CXX_STANDARD=20`):

```
git clone https://github.com/kokkos/kokkos.git
cmake -S kokkos -B kokkos/build-cuda -DCMAKE_CXX_COMPILER=$PWD/kokkos/bin/nvcc_wrapper \
      -DCMAKE_CXX_STANDARD=20 -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=$HOME/software/kokkos-install \
      -DKokkos_ENABLE_CUDA=ON -DKokkos_ENABLE_SERIAL=ON -DKokkos_ARCH_AMPERE80=ON     # or TURING75, VOLTA70, HOPPER90, ...
cmake --build kokkos/build-cuda -j 8 && cmake --install kokkos/build-cuda
```

With CUDA 12.4-12.6 set `NVCC_WRAPPER_DEFAULT_COMPILER=g++-13` (or another supported GCC) for this build. For the CPU, use `-DCMAKE_CXX_COMPILER=g++ -DKokkos_ENABLE_OPENMP=ON` instead.

```
make -f makefile-kokkos                  # -> upic-emma-kokkos, Kokkos from $HOME/software/kokkos-install
make -f makefile-kokkos upic-es-kokkos   # the electrostatic code only (default target: both codes)
make -f makefile-kokkos test             # kernel tests, 1 and 2 MPI ranks
make -f makefile-kokkos KOKKOS_HOME=<other Kokkos install>
mpirun -np <number of GPUs> ./upic-emma-kokkos
```

- The backend (CUDA or host), the C++ standard and the GPU architecture are read from the Kokkos install. An install with CUDA and OpenMP both enabled (as `~/software/kokkos-install`) runs the kernels with CUDA; the OpenMP flags are passed along because the Kokkos headers require them. `CUDA_PATH`, `NVCC_CCBIN`, `HDF_LIBPATH`, `FINC` and `PRECISION=single` work as in `makefile-gpu`.
- Objects go to `build-kokkos-<install name>[-single]/`, so several installs and precisions can be built side by side.
- With a host backend (OpenMP), a team is a group of OpenMP threads. The particle sort needs teams of at least 8, so run with `OMP_NUM_THREADS=8` or more (or `KOKKOS_NUM_THREADS`), and use `mpirun --bind-to none` so that the threads are not all pinned to one core. This build is for testing and portability, not for speed.
- Only the CUDA and host backends are supported: the FFTs use cuFFT or FFTW. HIP (AMD) would need hipFFT in `gpufft2.cu`.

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
| `source/cuda/gpuae2.cu` | adiabatic electrons, one-way boundary (`#BCx 2`) | `modadiabatic2.f90`, `modmpfieldpml2.f90` |
| `source/f90/gpuadiabatic2.f90` | Newton and conjugate-gradient iterations of the adiabatic electrons | `modadiabatic2.f90` |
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

then carry the changed kernels over to `source/kokkos/kkfield2.cpp`.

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
- On an RTX 2060 (sm_75, CUDA 12.6, Kokkos 4.7.1): the 112 kernel tests pass with `upic-emma-gpu` (CUDA) and with `upic-emma-kokkos` (Kokkos CUDA, 1 and 2 MPI ranks, double and single precision), and with Kokkos OpenMP on the CPU. In the pair-shock deck run to t = 20, all energies of the Kokkos and CUDA runs agree to 1e-14 relative, at the same speed.
- With Kokkos 5.3 (CUDA + OpenMP + Serial, `~/software/kokkos-install`): the 112 kernel tests pass for `test_gpu_kokkos`, `test_gpu` and `test_gpu_emu` on 1 and 2 ranks. In `examples/laser-uniform-plasma` (13,328 steps) the Kokkos and CUDA runs print identical energies, and the HDF5 fields and currents agree to ~1e-10 relative (round-off from the order of the atomic adds in the deposit).
