/*---------------------------------------------------------------------
  kkdefs.h : Kokkos definitions for the Kokkos version of the
  UPIC-EMMA GPU library (source/kokkos/kk*.cpp).

  The CUDA kernels of source/cuda are ported to Kokkos hierarchical
  parallelism with the same algorithms, as in the Kokkos skeleton codes
  (PIC-skeleton-codes/kokkos):
     CUDA thread block                -> Kokkos team (TeamPolicy)
     CUDA thread                      -> team member
     threadIdx.x                      -> team.team_rank()
     blockDim.x                       -> team.team_size()
     blockIdx.x (+ gridDim.x*blockIdx.y) -> team.league_rank()
     gridDim.x (1D grids)             -> team.league_size()
     dynamic __shared__ array         -> team scratch memory (level 0)
     __syncthreads()                  -> team.team_barrier()
     atomicAdd()                      -> Kokkos::atomic_fetch_add()
     kernel<<<grid,block,ns>>>(...)   -> kk_launch(...)
     cudaMalloc/cudaMemcpy/cudaMemset -> kokkos_malloc/deep_copy
  Device memory is handled through raw pointers, so the C and Fortran
  interfaces of the CUDA library (source/f90/gpulib2_c.f90, ...) are
  unchanged.

  Backends: CUDA (FFTs with cuFFT, compiled with nvcc_wrapper) and the
  host backends OpenMP, Threads, Serial (FFTs with FFTW).  With a host
  backend a team is a group of threads: the sort kernels need teams of
  at least 8.

  Working precision: double, or float with -DGPU_SINGLE (the Fortran
  must then be built without -fdefault-real-8).  Energy sums are
  accumulated in double in both.
---------------------------------------------------------------------*/
#ifndef UPIC_KKDEFS_H
#define UPIC_KKDEFS_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <Kokkos_Core.hpp>

#if defined(KOKKOS_ENABLE_CUDA)
#include <cufft.h>
#define GPU_CUFFT
#elif defined(KOKKOS_ENABLE_HIP) || defined(KOKKOS_ENABLE_SYCL) || \
      defined(KOKKOS_ENABLE_OPENMPTARGET) || defined(KOKKOS_ENABLE_OPENACC)
#error "the Kokkos version supports the CUDA and the host backends (FFT)"
#endif

typedef Kokkos::DefaultExecutionSpace kk_exec;
typedef kk_exec::memory_space kk_mem;
typedef Kokkos::TeamPolicy<kk_exec> kk_policy;
typedef kk_policy::member_type kk_team;

#if !defined(KOKKOS_ENABLE_CUDA)
/* CUDA already defines dim3 */
struct dim3 {
   unsigned int x, y, z;
   constexpr dim3(unsigned int a = 1, unsigned int b = 1,
                  unsigned int c = 1) : x(a), y(b), z(c) {}
};
#endif

#ifdef GPU_SINGLE
typedef float real_t;
#else
typedef double real_t;
#endif
/* floating point literal in the working precision */
#define RL(x) ((real_t)(x))

/* default team size (threads per block); set at run time by          */
/* gpu_setgbsize                                                      */
extern int nblock_size;
extern int maxgsx;

/* functor which runs a CUDA-style kernel body once per team, with    */
/* kk_shm pointing to ns bytes of team scratch memory                 */
template <class Body>
struct kk_kernel {
   Body body;
   size_t ns;
   KOKKOS_INLINE_FUNCTION void operator()(const kk_team &team) const {
      char *kk_shm = (char *) team.team_scratch(0).get_shmem(ns);
      body(team,kk_shm);
   }
};

/*--------------------------------------------------------------------*/
template <class Body>
void kk_launch(const char *name, dim3 grid, dim3 block, size_t ns,
               const Body &body) {
/* launch grid.x*grid.y*grid.z teams of block.x*block.y*block.z team  */
/* members, each team with ns bytes of team scratch memory.           */
/* equivalent to the CUDA launch kernel<<<grid,block,ns>>>(...)       */
   int nteams = (int) (grid.x*grid.y*grid.z);
   int nths = (int) (block.x*block.y*block.z);
   if (nteams <= 0) return;
   kk_kernel<Body> kernel = {body,ns};
   kk_policy policy(nteams,nths);
   policy.set_scratch_size(0,Kokkos::PerTeam(ns));
   int nmax = policy.team_size_max(kernel,Kokkos::ParallelForTag());
   if (nths > nmax) {
      printf("%s error: team size %d requested, maximum is %d\n",name,
             nths,nmax);
      exit(1);
   }
   Kokkos::parallel_for(name,policy,kernel);
}

/*--------------------------------------------------------------------*/
/* helpers used by the kernels translated from Fortran                */
KOKKOS_INLINE_FUNCTION double sq(double x) { return x*x; }
KOKKOS_INLINE_FUNCTION float sq(float x) { return x*x; }
#if !defined(KOKKOS_ENABLE_CUDA)
static inline int max(int a, int b) { return a > b ? a : b; }
static inline int min(int a, int b) { return a < b ? a : b; }
static inline double max(double a, double b) { return a > b ? a : b; }
static inline double min(double a, double b) { return a < b ? a : b; }
static inline float max(float a, float b) { return a > b ? a : b; }
static inline float min(float a, float b) { return a < b ? a : b; }
#endif

/* complex number in the working precision, with the memory layout of */
/* Fortran complex and of cufftDoubleComplex / cufftComplex           */
struct cplx {
   real_t re, im;
};
KOKKOS_INLINE_FUNCTION cplx cmplx(real_t a, real_t b) {
   cplx z; z.re = a; z.im = b; return z;
}
KOKKOS_INLINE_FUNCTION cplx operator+(cplx a, cplx b) {
   return cmplx(a.re+b.re,a.im+b.im);
}
KOKKOS_INLINE_FUNCTION cplx operator-(cplx a, cplx b) {
   return cmplx(a.re-b.re,a.im-b.im);
}
KOKKOS_INLINE_FUNCTION cplx operator-(cplx a) { return cmplx(-a.re,-a.im); }
KOKKOS_INLINE_FUNCTION cplx operator*(cplx a, cplx b) {
   return cmplx(a.re*b.re-a.im*b.im,a.re*b.im+a.im*b.re);
}
KOKKOS_INLINE_FUNCTION cplx operator*(real_t s, cplx a) {
   return cmplx(s*a.re,s*a.im);
}
KOKKOS_INLINE_FUNCTION cplx operator*(cplx a, real_t s) {
   return cmplx(s*a.re,s*a.im);
}
KOKKOS_INLINE_FUNCTION cplx operator/(cplx a, real_t s) {
   return cmplx(a.re/s,a.im/s);
}
KOKKOS_INLINE_FUNCTION cplx conjg(cplx a) { return cmplx(a.re,-a.im); }
KOKKOS_INLINE_FUNCTION real_t real(cplx a) { return a.re; }
KOKKOS_INLINE_FUNCTION real_t aimag(cplx a) { return a.im; }
/* |z|**2, the real part of z*conjg(z) in Fortran */
KOKKOS_INLINE_FUNCTION real_t cabs2(cplx a) { return a.re*a.re + a.im*a.im; }
/* multiply by sqrt(-1): cmplx(-aimag(z),real(z)) in Fortran */
KOKKOS_INLINE_FUNCTION cplx imul(cplx a) { return cmplx(-a.im,a.re); }

/* host <-> device copies (kklib2.cpp) */
void gpu_memcpy_h2d(void *d, const void *h, size_t n);
void gpu_memcpy_d2h(void *h, const void *d, size_t n);
void gpu_memcpy_d2d(void *d, const void *s, size_t n);

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION double block_sum(const kk_team &team, double v,
                                        double *sdata) {
/* team-wide sum of one double per team member; result valid in       */
/* member 0.  sdata must hold team_size() doubles; team_size() must be */
/* a power of 2                                                        */
   int l = team.team_rank();
   sdata[l] = v;
   team.team_barrier();
   for (int k = team.team_size() >> 1; k > 0; k >>= 1) {
      if (l < k) sdata[l] += sdata[l+k];
      team.team_barrier();
   }
   double s = sdata[0];
   team.team_barrier();
   return s;
}

#endif
