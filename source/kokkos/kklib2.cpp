/* kklib2.cpp : Kokkos translation of source/cuda/gpulib2.cu, routine for
   routine: every kernel and every extern "C" function of the CUDA file
   is here with the same name, arguments and algorithm.
   CUDA -> Kokkos mapping: see kkdefs.h.  The comment below is the
   one of the CUDA file. */
/*---------------------------------------------------------------------
  gpulib2.cu : device management, memory and guard-cell kernels of the
  UPIC-EMMA GPU library.

  Ported from the GPU skeleton library gpulib2.cu and the guard-cell
  kernels of gpupbpush2.cu (V. K. Decyk) to double precision.  The guard
  cell kernels follow source/f77/libmpgard2.f and the nvp = 1 branches
  of PPNCGUARD2L, PPNAGUARD2L and PPNACGUARD2L in source/f90/mpplib2.f90.
  All functions are extern "C" and are called from Fortran through
  source/f90/gpulib2_c.f90.  Device management and memory have a CUDA,
  a Kokkos and a CPU emulation version (see gpu_compat.h).
---------------------------------------------------------------------*/
#include "kkdefs.h"

int nblock_size = 128;
int maxgsx = 65535;

/*--------------------------------------------------------------------*/
/* Kokkos: device memory is handled through raw pointers from         */
/* kokkos_malloc, copied with deep_copy of unmanaged views             */
typedef Kokkos::View<char *,Kokkos::HostSpace,
                     Kokkos::MemoryTraits<Kokkos::Unmanaged>> kk_hbytes;
typedef Kokkos::View<char *,kk_mem,
                     Kokkos::MemoryTraits<Kokkos::Unmanaged>> kk_dbytes;

/* largest team size of the default execution space */
struct kk_probe {
   KOKKOS_INLINE_FUNCTION void operator()(const kk_team &) const {}
};
static int kk_team_max() {
   kk_policy p(1,1);
   return p.team_size_max(kk_probe(),Kokkos::ParallelForTag());
}

static void kk_atexit() {
   if (Kokkos::is_initialized() && !Kokkos::is_finalized())
      Kokkos::finalize();
}

/*--------------------------------------------------------------------*/
void gpu_memcpy_h2d(void *d, const void *h, size_t n) {
   if (n > 0)
      Kokkos::deep_copy(kk_dbytes((char *) d,n),kk_hbytes((char *) h,n));
}

void gpu_memcpy_d2h(void *h, const void *d, size_t n) {
   if (n > 0)
      Kokkos::deep_copy(kk_hbytes((char *) h,n),kk_dbytes((char *) d,n));
}

void gpu_memcpy_d2d(void *d, const void *s, size_t n) {
/* the transposes copy within one buffer: use memmove semantics       */
   if ((n > 0) && (d != s)) {
      char *cd = (char *) d, *cs = (char *) s;
      if ((cd + n <= cs) || (cs + n <= cd)) {
         Kokkos::deep_copy(kk_dbytes(cd,n),kk_dbytes(cs,n));
      }
      else {
         char *t = (char *) Kokkos::kokkos_malloc<kk_mem>("gpu_d2d",n);
         Kokkos::deep_copy(kk_dbytes(t,n),kk_dbytes(cs,n));
         Kokkos::deep_copy(kk_dbytes(cd,n),kk_dbytes(t,n));
         Kokkos::kokkos_free<kk_mem>(t);
      }
   }
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_init(int idproc, int *ndev, int *idev, int *irc) {
/* select a device for this MPI rank: device = idproc mod ndev        */
   *irc = 0;
   int n = 1;
#if defined(KOKKOS_ENABLE_CUDA)
   cudaError_t crc = cudaGetDeviceCount(&n);
   if ((crc) || (n < 1)) {
      printf("no CUDA device found: %s\n",cudaGetErrorString(crc));
      *irc = 1;
      return;
   }
#endif
   *ndev = n;
   *idev = idproc % n;
   if (!Kokkos::is_initialized()) {
      Kokkos::InitializationSettings args;
#if defined(KOKKOS_ENABLE_CUDA)
      args.set_device_id(*idev);
#else
/* host backends: a team is a group of threads, and the Fortran may   */
/* have lowered the OpenMP thread count (INIT_OMP) by now: take the    */
/* count from KOKKOS_NUM_THREADS (read by Kokkos) or OMP_NUM_THREADS   */
      const char *ont = getenv("OMP_NUM_THREADS");
      if ((getenv("KOKKOS_NUM_THREADS")==0) && (ont != 0) && (atoi(ont) > 0))
         args.set_num_threads(atoi(ont));
#endif
/* host backend warnings (OMP_PROC_BIND, ...) from rank 0 only */
      args.set_disable_warnings(idproc != 0);
      Kokkos::initialize(args);
/* Kokkos::finalize at exit, after MPI_Finalize, on every path out    */
      atexit(kk_atexit);
   }
#if defined(KOKKOS_ENABLE_CUDA)
   cudaDeviceProp prop;
   cudaGetDeviceProperties(&prop,*idev);
   maxgsx = prop.maxGridSize[0];
#endif
   if (idproc==0) {
      printf("GPU: Kokkos, %s execution space, team size up to %d",
             kk_exec::name(),kk_team_max());
#if defined(KOKKOS_ENABLE_CUDA)
      printf("; %d device(s); rank 0 uses device %d: %s, sm_%d%d",
             n,*idev,prop.name,prop.major,prop.minor);
#else
      printf(", concurrency %d",(int) kk_exec().concurrency());
#endif
      printf("\n");
   }
}

extern "C" void gpu_setgbsize(int nblock) {
/* threads per block, a power of 2 */
   int n = 1;
   while (n < nblock) n <<= 1;
/* teams are limited by the execution space (host backends: by the    */
/* number of threads); the sort kernels need at least 8 threads        */
   int nmax = kk_team_max();
   while (n > nmax) n >>= 1;
   if (n < 8) {
      printf("gpu_setgbsize: teams of %d threads requested, but the %s "
             "execution space allows at most %d; at least 8 are needed\n",
             nblock,kk_exec::name(),nmax);
      exit(1);
   }
   nblock_size = n;
}

extern "C" int gpu_is_emulated() {
/* 1 if the kernels run in the CPU emulation */
   return 0;
}

extern "C" int gpu_getgbsize() {
   return nblock_size;
}

extern "C" void gpu_sync() {
   Kokkos::fence("gpu_sync");
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_zero(void *g, long nbytes);

extern "C" void gpu_malloc(void **g, long nbytes, int *irc) {
/* allocate nbytes of device memory, zeroed */
   *irc = 0;
   if (nbytes < 8) nbytes = 8;
   try {
      *g = Kokkos::kokkos_malloc<kk_mem>("gpu_malloc",(size_t) nbytes);
   }
   catch (std::exception &e) {
      printf("kokkos_malloc error: %s, %ld bytes\n",e.what(),nbytes);
      *g = 0;
      *irc = 1;
      return;
   }
   gpu_zero(*g,nbytes);
}

extern "C" void gpu_free(void *g) {
   if (g==0) return;
   if (Kokkos::is_initialized() && !Kokkos::is_finalized())
      Kokkos::kokkos_free<kk_mem>(g);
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
   if (nbytes > 0)
      Kokkos::deep_copy(kk_dbytes((char *) g,(size_t) nbytes),(char) 0);
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpu_dsum_kernel(const kk_team &team, char *kk_shm,
   const real_t a[], double *s, long n) {
   double *sdata;
   double *shm = (double *) kk_shm;
   sdata = shm;
   double v = RL(0.0);
   long i = team.team_rank() + (long) team.team_size()*team.league_rank();
   while (i < n) {
      v += a[i];
      i += (long) team.team_size()*team.league_size();
   }
   v = block_sum(team,v,sdata);
   if (team.team_rank()==0) Kokkos::atomic_fetch_add(s,v);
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
   {
      auto kk_a0 = g_scalar;
      kk_launch("gpu_dsum_kernel",dim3(nb),dim3(nblock_size),nblock_size*sizeof(double),
         KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
         gpu_dsum_kernel(team,kk_shm,g_a,kk_a0,n);
      });
   }
   gpu_memcpy_d2h(&s,g_scalar,sizeof(double));
   return s;
}

/*--------------------------------------------------------------------*/
/* guard cells in x: arrays f(ndim,nxe,nypmx), rows k = 1..nyp+1      */
KOKKOS_INLINE_FUNCTION void gpuacguard2x(const kk_team &team, char *kk_shm,
   real_t f[], int nyp, int nx, int ndim,
                             int nxe) {
/* f(i,1,k) = f(i,1,k) + f(i,nx+1,k); f(i,nx+1,k) = 0  (PPACGUARD2XL, */
/* PPAGUARD2XL for ndim = 1)                                          */
   int n = team.team_rank() + team.team_size()*team.league_rank();
   if (n < ndim*(nyp+1)) {
      int k = n/ndim;
      int i = n - ndim*k;
      f[i+ndim*nxe*k] += f[i+ndim*(nx+nxe*k)];
      f[i+ndim*(nx+nxe*k)] = RL(0.0);
   }
}

KOKKOS_INLINE_FUNCTION void gpucguard2x(const kk_team &team, char *kk_shm,
   real_t f[], int nyp, int nx, int ndim,
                            int nxe) {
/* f(i,nx+1,k) = f(i,1,k)  (PPCGUARD2XL, PPDGUARD2XL for ndim = 1)    */
   int n = team.team_rank() + team.team_size()*team.league_rank();
   if (n < ndim*(nyp+1)) {
      int k = n/ndim;
      int i = n - ndim*k;
      f[i+ndim*(nx+nxe*k)] = f[i+ndim*nxe*k];
   }
}

/* guard cells in y on one processor (nvp = 1, periodic)              */
KOKKOS_INLINE_FUNCTION void gpuacguard2y(const kk_team &team, char *kk_shm,
   real_t f[], int nyp, int nx, int ndim,
                             int nxe) {
/* f(n,j,1) = f(n,j,1) + f(n,j,nyp+1); f(n,j,nyp+1) = 0, j = 1..nx+1  */
   int n = team.team_rank() + team.team_size()*team.league_rank();
   if (n < ndim*(nx+1)) {
      f[n] += f[n+ndim*nxe*nyp];
      f[n+ndim*nxe*nyp] = RL(RL(0.0));
   }
}

KOKKOS_INLINE_FUNCTION void gpucguard2y(const kk_team &team, char *kk_shm,
   real_t f[], int nyp, int ndim, int nxe) {
/* f(n,j,nyp+1) = f(n,j,1), j = 1..nxe */
   int n = team.team_rank() + team.team_size()*team.league_rank();
   if (n < ndim*nxe) {
      f[n+ndim*nxe*nyp] = f[n];
   }
}

extern "C" void cgpuacguard2x(real_t *f, int nyp, int nx, int ndim,
                              int nxe) {
   int n = ndim*(nyp+1);
   kk_launch("gpuacguard2x",dim3((n-1)/nblock_size+1),dim3(nblock_size),0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpuacguard2x(team,kk_shm,f,nyp,nx,ndim,nxe);
   });
}

extern "C" void cgpucguard2x(real_t *f, int nyp, int nx, int ndim,
                             int nxe) {
   int n = ndim*(nyp+1);
   kk_launch("gpucguard2x",dim3((n-1)/nblock_size+1),dim3(nblock_size),0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpucguard2x(team,kk_shm,f,nyp,nx,ndim,nxe);
   });
}

extern "C" void cgpuacguard2y(real_t *f, int nyp, int nx, int ndim,
                              int nxe) {
   int n = ndim*(nx+1);
   kk_launch("gpuacguard2y",dim3((n-1)/nblock_size+1),dim3(nblock_size),0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpuacguard2y(team,kk_shm,f,nyp,nx,ndim,nxe);
   });
}

extern "C" void cgpucguard2y(real_t *f, int nyp, int ndim, int nxe) {
   int n = ndim*nxe;
   kk_launch("gpucguard2y",dim3((n-1)/nblock_size+1),dim3(nblock_size),0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpucguard2y(team,kk_shm,f,nyp,ndim,nxe);
   });
}

/*--------------------------------------------------------------------*/
/* elementwise helpers on n doubles                                   */
KOKKOS_INLINE_FUNCTION void gpu_daxpy_kernel(const kk_team &team, char *kk_shm,
   real_t y[], const real_t x[], real_t a,
                                 long n) {
   long i = team.team_rank() + (long) team.team_size()*team.league_rank();
   while (i < n) {
      y[i] += a*x[i];
      i += (long) team.team_size()*team.league_size();
   }
}

extern "C" void gpu_daxpy(real_t *y, const real_t *x, real_t a, long n) {
/* y = y + a*x */
   long nb = (n - 1)/nblock_size + 1;
   if (nb > 65535) nb = 65535;
   if (n <= 0) return;
   kk_launch("gpu_daxpy_kernel",dim3(nb),dim3(nblock_size),0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpu_daxpy_kernel(team,kk_shm,y,x,a,n);
   });
}
