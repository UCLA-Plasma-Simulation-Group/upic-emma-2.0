/*---------------------------------------------------------------------
  gpulib2.cu : device management, memory and guard-cell kernels of the
  UPIC-EMMA GPU library.

  Ported from the GPU skeleton library gpulib2.cu and the guard-cell
  kernels of gpupbpush2.cu (V. K. Decyk) to double precision.  The guard
  cell kernels follow source/f77/libmpgard2.f and the nvp = 1 branches
  of PPNCGUARD2L, PPNAGUARD2L and PPNACGUARD2L in source/f90/mpplib2.f90.
  All functions are extern "C" and are called from Fortran through
  source/f90/gpulib2_c.f90.  Device management and memory have a CUDA
  and a CPU emulation version (see gpu_compat.h).
---------------------------------------------------------------------*/
#include "gpu_compat.h"

int nblock_size = 128;
int maxgsx = 65535;

#if defined(GPU_EMULATE)
/* state of the CPU emulation */
thread_local emu_uint3 threadIdx;
thread_local emu_uint3 blockIdx;
dim3 blockDim;
dim3 gridDim;
thread_local std::barrier<> *emu_barrier = 0;
char *emu_shmem = 0;
#endif


/*--------------------------------------------------------------------*/
void gpu_memcpy_h2d(void *d, const void *h, size_t n) {
#if defined(__CUDACC__)
   cudaError_t crc = cudaMemcpy(d,h,n,cudaMemcpyHostToDevice);
   if (crc) {
      printf("cudaMemcpyHostToDevice error=%d:%s\n",crc,
             cudaGetErrorString(crc));
      exit(1);
   }
#else
   if (n > 0) memcpy(d,h,n);
#endif
}

void gpu_memcpy_d2h(void *h, const void *d, size_t n) {
#if defined(__CUDACC__)
   cudaError_t crc = cudaMemcpy(h,d,n,cudaMemcpyDeviceToHost);
   if (crc) {
      printf("cudaMemcpyDeviceToHost error=%d:%s\n",crc,
             cudaGetErrorString(crc));
      exit(1);
   }
#else
   if (n > 0) memcpy(h,d,n);
#endif
}

void gpu_memcpy_d2d(void *d, const void *s, size_t n) {
#if defined(__CUDACC__)
   cudaError_t crc = cudaMemcpy(d,s,n,cudaMemcpyDeviceToDevice);
   if (crc) {
      printf("cudaMemcpyDeviceToDevice error=%d:%s\n",crc,
             cudaGetErrorString(crc));
      exit(1);
   }
#else
   if (n > 0) memmove(d,s,n);
#endif
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_init(int idproc, int *ndev, int *idev, int *irc) {
/* select a device for this MPI rank: device = idproc mod ndev        */
   *irc = 0;
#if defined(__CUDACC__)
   int n = 0;
   cudaError_t crc = cudaGetDeviceCount(&n);
   if ((crc) || (n < 1)) {
      printf("no CUDA device found: %s\n",cudaGetErrorString(crc));
      *irc = 1;
      return;
   }
   *ndev = n;
   *idev = idproc % n;
   crc = cudaSetDevice(*idev);
   if (crc) {
      printf("cudaSetDevice error=%d:%s\n",crc,cudaGetErrorString(crc));
      *irc = 1;
      return;
   }
   cudaDeviceProp prop;
   cudaGetDeviceProperties(&prop,*idev);
   maxgsx = prop.maxGridSize[0];
   if (idproc==0) {
      printf("GPU: %d device(s); rank 0 uses device %d: %s, sm_%d%d\n",
             n,*idev,prop.name,prop.major,prop.minor);
   }
#else
   *ndev = 1;
   *idev = 0;
   if (idproc==0)
      printf("GPU: CPU emulation of the CUDA kernels (testing only)\n");
#endif
}

extern "C" void gpu_setgbsize(int nblock) {
/* threads per block, a power of 2 */
   int n = 1;
   while (n < nblock) n <<= 1;
   nblock_size = n;
}

extern "C" int gpu_is_emulated() {
/* 1 if the kernels run in the CPU emulation */
#if defined(GPU_EMULATE)
   return 1;
#else
   return 0;
#endif
}

extern "C" int gpu_getgbsize() {
   return nblock_size;
}

extern "C" void gpu_sync() {
#if defined(__CUDACC__)
   cudaDeviceSynchronize();
   GPU_CHECK("gpu_sync");
#endif
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_zero(void *g, long nbytes);

extern "C" void gpu_malloc(void **g, long nbytes, int *irc) {
/* allocate nbytes of device memory, zeroed */
   *irc = 0;
   if (nbytes < 8) nbytes = 8;
#if defined(__CUDACC__)
   cudaError_t crc = cudaMalloc(g,(size_t) nbytes);
   if (crc) {
      printf("cudaMalloc error=%d:%s, %ld bytes\n",crc,
             cudaGetErrorString(crc),nbytes);
      *irc = 1;
      return;
   }
   cudaMemset(*g,0,(size_t) nbytes);
#else
   *g = calloc((size_t) nbytes,1);
   if (*g==0) *irc = 1;
#endif
}

extern "C" void gpu_free(void *g) {
   if (g==0) return;
#if defined(__CUDACC__)
   cudaFree(g);
#else
   free(g);
#endif
}

extern "C" void gpu_copyin(void *g, const void *h, long nbytes) {
   gpu_memcpy_h2d(g,h,(size_t) nbytes);
}

extern "C" void gpu_copyout(void *h, const void *g, long nbytes) {
   gpu_memcpy_d2h(h,g,(size_t) nbytes);
}

extern "C" void gpu_copyin_off(void *g, long offbytes, const void *h,
                               long nbytes) {
/* copy host h to device g + offbytes */
   gpu_memcpy_h2d((char *) g + offbytes,h,(size_t) nbytes);
}

extern "C" void gpu_copyout_off(void *h, const void *g, long offbytes,
                                long nbytes) {
/* copy device g + offbytes to host h */
   gpu_memcpy_d2h(h,(const char *) g + offbytes,(size_t) nbytes);
}

extern "C" void gpu_copy_d2d(void *d, const void *s, long nbytes) {
   gpu_memcpy_d2d(d,s,(size_t) nbytes);
}

extern "C" void gpu_zero(void *g, long nbytes) {
#if defined(__CUDACC__)
   cudaMemset(g,0,(size_t) nbytes);
#else
   memset(g,0,(size_t) nbytes);
#endif
}

/*--------------------------------------------------------------------*/
__global__ void gpu_dsum_kernel(const real_t a[], double *s, long n) {
   double *sdata;
   SHMEM_DECL(double,shm);
   sdata = shm;
   double v = RL(0.0);
   long i = threadIdx.x + (long) blockDim.x*blockIdx.x;
   while (i < n) {
      v += a[i];
      i += (long) blockDim.x*gridDim.x;
   }
   v = block_sum(v,sdata);
   if (threadIdx.x==0) atomicAdd(s,v);
}

static double *g_scalar = 0;

extern "C" double gpu_dsum(const real_t *g_a, long n) {
/* returns the sum, accumulated in double, of the n reals g_a on the  */
/* device */
   double s = RL(0.0);
   int irc;
   if (n <= 0) return RL(0.0);
   if (g_scalar==0) gpu_malloc((void **) &g_scalar,sizeof(double),&irc);
   gpu_zero(g_scalar,sizeof(double));
   long nb = (n - 1)/nblock_size + 1;
   if (nb > 1024) nb = 1024;
   GPU_LAUNCH(gpu_dsum_kernel,dim3(nb),dim3(nblock_size),
              nblock_size*sizeof(double))(g_a,g_scalar,n);
   GPU_CHECK("gpu_dsum_kernel");
   gpu_memcpy_d2h(&s,g_scalar,sizeof(double));
   return s;
}

/*--------------------------------------------------------------------*/
/* guard cells in x: arrays f(ndim,nxe,nypmx), rows k = 1..nyp+1      */
__global__ void gpuacguard2x(real_t f[], int nyp, int nx, int ndim,
                             int nxe) {
/* f(i,1,k) = f(i,1,k) + f(i,nx+1,k); f(i,nx+1,k) = 0  (PPACGUARD2XL, */
/* PPAGUARD2XL for ndim = 1)                                          */
   int n = threadIdx.x + blockDim.x*blockIdx.x;
   if (n < ndim*(nyp+1)) {
      int k = n/ndim;
      int i = n - ndim*k;
      f[i+ndim*nxe*k] += f[i+ndim*(nx+nxe*k)];
      f[i+ndim*(nx+nxe*k)] = RL(0.0);
   }
}

__global__ void gpucguard2x(real_t f[], int nyp, int nx, int ndim,
                            int nxe) {
/* f(i,nx+1,k) = f(i,1,k)  (PPCGUARD2XL, PPDGUARD2XL for ndim = 1)    */
   int n = threadIdx.x + blockDim.x*blockIdx.x;
   if (n < ndim*(nyp+1)) {
      int k = n/ndim;
      int i = n - ndim*k;
      f[i+ndim*(nx+nxe*k)] = f[i+ndim*nxe*k];
   }
}

/* guard cells in y on one processor (nvp = 1, periodic)              */
__global__ void gpuacguard2y(real_t f[], int nyp, int nx, int ndim,
                             int nxe) {
/* f(n,j,1) = f(n,j,1) + f(n,j,nyp+1); f(n,j,nyp+1) = 0, j = 1..nx+1  */
   int n = threadIdx.x + blockDim.x*blockIdx.x;
   if (n < ndim*(nx+1)) {
      f[n] += f[n+ndim*nxe*nyp];
      f[n+ndim*nxe*nyp] = RL(RL(0.0));
   }
}

__global__ void gpucguard2y(real_t f[], int nyp, int ndim, int nxe) {
/* f(n,j,nyp+1) = f(n,j,1), j = 1..nxe */
   int n = threadIdx.x + blockDim.x*blockIdx.x;
   if (n < ndim*nxe) {
      f[n+ndim*nxe*nyp] = f[n];
   }
}

extern "C" void cgpuacguard2x(real_t *f, int nyp, int nx, int ndim,
                              int nxe) {
   int n = ndim*(nyp+1);
   GPU_LAUNCH(gpuacguard2x,dim3((n-1)/nblock_size+1),dim3(nblock_size),
              0)(f,nyp,nx,ndim,nxe);
   GPU_CHECK("gpuacguard2x");
}

extern "C" void cgpucguard2x(real_t *f, int nyp, int nx, int ndim,
                             int nxe) {
   int n = ndim*(nyp+1);
   GPU_LAUNCH(gpucguard2x,dim3((n-1)/nblock_size+1),dim3(nblock_size),
              0)(f,nyp,nx,ndim,nxe);
   GPU_CHECK("gpucguard2x");
}

extern "C" void cgpuacguard2y(real_t *f, int nyp, int nx, int ndim,
                              int nxe) {
   int n = ndim*(nx+1);
   GPU_LAUNCH(gpuacguard2y,dim3((n-1)/nblock_size+1),dim3(nblock_size),
              0)(f,nyp,nx,ndim,nxe);
   GPU_CHECK("gpuacguard2y");
}

extern "C" void cgpucguard2y(real_t *f, int nyp, int ndim, int nxe) {
   int n = ndim*nxe;
   GPU_LAUNCH(gpucguard2y,dim3((n-1)/nblock_size+1),dim3(nblock_size),
              0)(f,nyp,ndim,nxe);
   GPU_CHECK("gpucguard2y");
}

/*--------------------------------------------------------------------*/
/* elementwise helpers on n doubles                                   */
__global__ void gpu_daxpy_kernel(real_t y[], const real_t x[], real_t a,
                                 long n) {
   long i = threadIdx.x + (long) blockDim.x*blockIdx.x;
   while (i < n) {
      y[i] += a*x[i];
      i += (long) blockDim.x*gridDim.x;
   }
}

extern "C" void gpu_daxpy(real_t *y, const real_t *x, real_t a, long n) {
/* y = y + a*x */
   long nb = (n - 1)/nblock_size + 1;
   if (nb > 65535) nb = 65535;
   if (n <= 0) return;
   GPU_LAUNCH(gpu_daxpy_kernel,dim3(nb),dim3(nblock_size),0)(y,x,a,n);
   GPU_CHECK("gpu_daxpy");
}
