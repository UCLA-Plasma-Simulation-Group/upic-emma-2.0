/*---------------------------------------------------------------------
  gpu_compat.h : portability layer for the UPIC-EMMA GPU library.

  The kernels are written once, in CUDA style, and built with one of
  two backends:

  CUDA       nvcc (__CUDACC__ defined): plain CUDA, cuFFT.

  emulation  a host C++20 compiler with -DGPU_EMULATE: every CUDA block
             is executed by blockDim real threads that share
             "__shared__" memory and synchronize through a real barrier,
             so __syncthreads(), shared-memory scans and atomics behave
             as on a GPU.  Blocks run one after another.  This is used to
             test the GPU code path against the CPU code on machines
             without a GPU; it is slow and is not meant for production.

  The Kokkos version of this library is a separate translation of
  these files, in source/kokkos (built by makefile-kokkos).

  Kernels are launched as
      GPU_LAUNCH(kernel, grid, block, shared_bytes)(args...);
  Dynamic shared memory is declared with
      SHMEM_DECL(double, name);
  Blocks are one-dimensional, grids one- or two-dimensional.  Kernels
  must not use warp intrinsics (shuffles, ballots, ...) nor static
  __shared__ arrays.
---------------------------------------------------------------------*/
#ifndef UPIC_GPU_COMPAT_H
#define UPIC_GPU_COMPAT_H

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* working precision of the GPU library: double by default, float with  */
/* -DGPU_SINGLE (the Fortran must then be built without                  */
/* -fdefault-real-8).  Energy sums are accumulated in double in both.    */
#ifdef GPU_SINGLE
typedef float real_t;
#else
typedef double real_t;
#endif
/* floating point literal in the working precision */
#define RL(x) ((real_t)(x))

#if defined(__CUDACC__)
/*========================= real CUDA ================================*/
#include <cuda_runtime.h>
#define GPU_CUFFT
#define HD __host__ __device__
#define GPU_LAUNCH(k,g,b,s) k<<<(g),(b),(s)>>>
#define SHMEM_DECL(T,name) extern __shared__ __align__(16) unsigned char gpu_shm_raw[]; T *name = (T *) gpu_shm_raw
#define GPU_CHECK(msg) gpu_check_error(msg)
static inline void gpu_check_error(const char *msg) {
   cudaError_t crc = cudaGetLastError();
   if (crc != cudaSuccess) {
      printf("%s error=%d:%s\n",msg,(int) crc,cudaGetErrorString(crc));
      exit(1);
   }
}
/* GPUs before Pascal (compute capability < 6.0: Fermi, Kepler, Maxwell) */
/* have no double precision atomicAdd: provide it with atomicCAS (the    */
/* construction of the CUDA programming guide), for global and shared   */
/* memory                                                               */
#if defined(__CUDA_ARCH__) && (__CUDA_ARCH__ < 600)
static __device__ inline double atomicAdd(double *a, double v) {
   unsigned long long *ia = (unsigned long long *) a;
   unsigned long long old = *ia, assumed;
   do {
      assumed = old;
      old = atomicCAS(ia,assumed,__double_as_longlong(v +
                      __longlong_as_double(assumed)));
   } while (assumed != old);
   return __longlong_as_double(old);
}
#endif
static __device__ inline double gpu_atomic_add(double *a, double v) {
   return atomicAdd(a,v);
}
static __device__ inline float gpu_atomic_add(float *a, float v) {
   return atomicAdd(a,v);
}
static __device__ inline int gpu_atomic_add(int *a, int v) {
   return atomicAdd(a,v);
}

#else
/*======================== CPU emulation =============================*/
#ifndef GPU_EMULATE
#error "compile with nvcc, or define GPU_EMULATE for the CPU emulation"
#endif
#include <atomic>
#include <barrier>
#include <thread>
#include <vector>
#include <memory>
#include <string.h>

struct dim3 {
   unsigned int x, y, z;
   constexpr dim3(unsigned int a = 1, unsigned int b = 1,
                  unsigned int c = 1) : x(a), y(b), z(c) {}
};
struct emu_uint3 { unsigned int x, y, z; };

extern thread_local emu_uint3 threadIdx;
extern thread_local emu_uint3 blockIdx;
extern dim3 blockDim;
extern dim3 gridDim;
extern thread_local std::barrier<> *emu_barrier;
extern char *emu_shmem;

#define HD
#define __global__
#define __device__
#define __host__
/* blocks run one at a time, so a function-static variable is shared  */
/* by the threads of the running block, exactly like __shared__ data  */
#define __shared__ static
#define __syncthreads() emu_barrier->arrive_and_wait()
#define SHMEM_DECL(T,name) T *name = (T *) emu_shmem
#define GPU_CHECK(msg) ((void) 0)

static inline double gpu_atomic_add(double *a, double v) {
   return std::atomic_ref<double>(*a).fetch_add(v);
}
static inline float gpu_atomic_add(float *a, float v) {
   return std::atomic_ref<float>(*a).fetch_add(v);
}
static inline int gpu_atomic_add(int *a, int v) {
   return std::atomic_ref<int>(*a).fetch_add(v);
}
#define atomicAdd(a,v) gpu_atomic_add(a,v)

template <class K>
struct emu_launcher {
   K kern; dim3 g, b; size_t shm;
   template <class... A> void operator()(A... args) {
      gridDim = g; blockDim = b;
      int nt = b.x*b.y*b.z;
      long nblk = (long) g.x*g.y*g.z;
      std::vector<double> smem(shm/sizeof(double) + 2);
      emu_shmem = (char *) smem.data();
      memset(emu_shmem,0x7f,shm);   /* shared memory is not zeroed */
/* one barrier per block for __syncthreads; the same nt threads run  */
/* the blocks one after another, separated by the barrier "between"  */
      std::vector<std::unique_ptr<std::barrier<>>> bars;
      for (long i = 0; i < nblk; i++)
         bars.emplace_back(new std::barrier<>(nt));
      std::barrier<> between(nt);
      std::vector<std::thread> th;
      th.reserve(nt);
      for (int t = 0; t < nt; t++) {
         th.emplace_back([&,t]() {
            threadIdx.x = t % b.x;
            threadIdx.y = (t/b.x) % b.y;
            threadIdx.z = t/(b.x*b.y);
            for (long i = 0; i < nblk; i++) {
               blockIdx.x = i % g.x;
               blockIdx.y = (i/g.x) % g.y;
               blockIdx.z = i/((long) g.x*g.y);
               emu_barrier = bars[i].get();
               kern(args...);
/* an exited thread no longer takes part in barriers */
               bars[i]->arrive_and_drop();
               between.arrive_and_wait();
            }
         });
      }
      for (auto &x : th) x.join();
   }
};
template <class K>
emu_launcher<K> make_emu_launcher(K k, dim3 g, dim3 b, size_t s) {
   return emu_launcher<K>{k,g,b,s};
}
#define GPU_LAUNCH(k,g,b,s) make_emu_launcher(k,dim3(g),dim3(b),(size_t)(s))

#endif

/*==================== shared by both builds =========================*/
/* helpers used by the kernels translated from Fortran */
HD static inline double sq(double x) { return x*x; }
HD static inline float sq(float x) { return x*x; }
#if !defined(__CUDACC__)
static inline int max(int a, int b) { return a > b ? a : b; }
static inline int min(int a, int b) { return a < b ? a : b; }
static inline double max(double a, double b) { return a > b ? a : b; }
static inline double min(double a, double b) { return a < b ? a : b; }
static inline float max(float a, float b) { return a > b ? a : b; }
static inline float min(float a, float b) { return a < b ? a : b; }
#endif

/* complex number in the working precision, with the memory layout of   */
/* Fortran complex and of cufftDoubleComplex / cufftComplex              */
struct cplx {
   real_t re, im;
};
HD static inline cplx cmplx(real_t a, real_t b) { cplx z; z.re = a; z.im = b; return z; }
HD static inline cplx operator+(cplx a, cplx b) { return cmplx(a.re+b.re,a.im+b.im); }
HD static inline cplx operator-(cplx a, cplx b) { return cmplx(a.re-b.re,a.im-b.im); }
HD static inline cplx operator-(cplx a) { return cmplx(-a.re,-a.im); }
HD static inline cplx operator*(cplx a, cplx b) {
   return cmplx(a.re*b.re-a.im*b.im,a.re*b.im+a.im*b.re);
}
HD static inline cplx operator*(real_t s, cplx a) { return cmplx(s*a.re,s*a.im); }
HD static inline cplx operator*(cplx a, real_t s) { return cmplx(s*a.re,s*a.im); }
HD static inline cplx operator/(cplx a, real_t s) { return cmplx(a.re/s,a.im/s); }
HD static inline cplx conjg(cplx a) { return cmplx(a.re,-a.im); }
HD static inline real_t real(cplx a) { return a.re; }
HD static inline real_t aimag(cplx a) { return a.im; }
/* |z|**2, the real part of z*conjg(z) in Fortran */
HD static inline real_t cabs2(cplx a) { return a.re*a.re + a.im*a.im; }
/* multiply by sqrt(-1): cmplx(-aimag(z),real(z)) in Fortran */
HD static inline cplx imul(cplx a) { return cmplx(-a.im,a.re); }

/* host <-> device copies (gpulib2.cu) */
void gpu_memcpy_h2d(void *d, const void *h, size_t n);
void gpu_memcpy_d2h(void *h, const void *d, size_t n);
void gpu_memcpy_d2d(void *d, const void *s, size_t n);

/* default threads per block; set at run time by gpu_setgbsize */
extern int nblock_size;
extern int maxgsx;

/* block-wide sum of one double per thread; result valid in thread 0 */
/* sdata must hold blockDim.x doubles; blockDim.x must be a power of 2 */
__device__ static inline double block_sum(double v,
                                          double *sdata) {
   int l = threadIdx.x;
   sdata[l] = v;
   __syncthreads();
   for (int k = blockDim.x >> 1; k > 0; k >>= 1) {
      if (l < k) sdata[l] += sdata[l+k];
      __syncthreads();
   }
   double s = sdata[0];
   __syncthreads();
   return s;
}

#endif
