/* kkfft2.cpp : Kokkos translation of source/cuda/gpufft2.cu, routine for
   routine: every kernel and every extern "C" function of the CUDA file
   is here with the same name, arguments and algorithm.
   CUDA -> Kokkos mapping: see kkdefs.h.  The comment below is the
   one of the CUDA file. */
/*---------------------------------------------------------------------
  gpufft2.cu : 2D real-to-complex FFT of the UPIC-EMMA GPU library

  Reproduces the data layout and normalization of the CPU transform
  (WPPFFT2RM / WPPFFT2RMN in source/f77/libmpfft2.f, V. K. Decyk):

  real space  f(ndim,nxe,nypmx), rows 1..kyp used (uniform partition)
  fourier     g(ndim,nyv,kxp), g(:,k,j) = mode (kx = j-1+kxp*(kstrt-1),
              ky = k-1), k = 1..ny, scaled by 1/(nx*ny) on the forward
              (isign = -1, exp(-i k x)) transform; on processor 1 the
              column j = 1 holds kx = 0 in rows 1..ny/2+1 and kx = nx/2
              in rows ny/2+2..ny, imag(g(:,1,1)) = real of mode
              (nx/2,0) and imag(g(:,ny/2+1,1)) = real of mode
              (nx/2,ny/2).

  The algorithm is the CPU one with the butterflies done by cuFFT
  (FFTW in the CPU emulation and the Kokkos host backends) as in the
  skeleton routines gpupfft2rrcux/gpupfft2rrcuy (gpupfft2.cu):
    forward: real FFT in x of each row, x-Nyquist packed into the
             imaginary part of kx = 0, transpose (on the GPU, or with
             PPNTPOSE through the host for nvp > 1), complex FFT in y,
             then the kx = 0 / kx = nx/2 unscramble of PPFFT2RMNXY.
    inverse: the reverse.  Unlike the CPU routine the inverse does not
             overwrite g and the forward transform does not overwrite f.

  The transpose between the two stages is done by the caller
  (GPUWPPFFT2RN in source/f90/gpplib2.f90), using
     gpufft2_tpose_hg / gpufft2_tpose_gh   (nvp = 1)  or
     the host buffers and PPNTPOSE          (nvp > 1).
---------------------------------------------------------------------*/
#include "kkdefs.h"
#ifdef GPU_CUFFT
#include <cufft.h>
#ifdef GPU_SINGLE
#define FFT_R2C CUFFT_R2C
#define FFT_C2R CUFFT_C2R
#define FFT_C2C CUFFT_C2C
typedef cufftReal fft_real;
typedef cufftComplex fft_cplx;
#define fftExecR2C cufftExecR2C
#define fftExecC2R cufftExecC2R
#define fftExecC2C cufftExecC2C
#else
#define FFT_R2C CUFFT_D2Z
#define FFT_C2R CUFFT_Z2D
#define FFT_C2C CUFFT_Z2Z
typedef cufftDoubleReal fft_real;
typedef cufftDoubleComplex fft_cplx;
#define fftExecR2C cufftExecD2Z
#define fftExecC2R cufftExecZ2D
#define fftExecC2C cufftExecZ2Z
#endif
#else
#include <fftw3.h>
#ifdef GPU_SINGLE
#define FFTW(name) fftwf_##name
#else
#define FFTW(name) fftw_##name
#endif
#endif

extern "C" void gpu_malloc(void **g, long nbytes, int *irc);

/* geometry */
static int fnx = 0, fny = 0, fnxh = 0, fnyh = 0, fkxp = 0, fkyp = 0;
static int fnxvh = 0, fnyv = 0, fks = 0, fkxpp = 0, fkypp = 0;

/* work arrays on the device */
static real_t *g_wr = 0;     /* real rows  (nx, ndim*kyp)            */
static cplx *g_wx = 0;       /* x spectra (nxh+1, ndim*kyp)          */
static cplx *g_h = 0;        /* x transformed (ndim,nxvh,kyp)        */
static cplx *g_wy = 0;       /* y columns (ny, ndim*kxp)             */
static cplx *g_g2 = 0;       /* inverse y transformed (ndim,nyv,kxp) */

/* FFT plans, one per number of components ndim = 1..fndmax */
#define MAXND 4
#ifdef GPU_CUFFT
static cufftHandle px_f[MAXND+1], px_b[MAXND+1], py[MAXND+1];
#else
static FFTW(plan) px_f[MAXND+1], px_b[MAXND+1], py_f[MAXND+1],
                 py_b[MAXND+1];
#endif
static int planned[MAXND+1];

static void make_plans(int nd) {
   if (planned[nd]) return;
   int bx = nd*fkyp;
   int by = nd*fkxp;
#ifdef GPU_CUFFT
   int n1[1];
   n1[0] = fnx;
   if (cufftPlanMany(&px_f[nd],1,n1,NULL,1,fnx,NULL,1,fnxh+1,FFT_R2C,
                     bx) != CUFFT_SUCCESS) {
      printf("cufftPlanMany D2Z failed\n"); exit(1);
   }
   if (cufftPlanMany(&px_b[nd],1,n1,NULL,1,fnxh+1,NULL,1,fnx,FFT_C2R,
                     bx) != CUFFT_SUCCESS) {
      printf("cufftPlanMany Z2D failed\n"); exit(1);
   }
   n1[0] = fny;
   if (cufftPlanMany(&py[nd],1,n1,NULL,1,fny,NULL,1,fny,FFT_C2C,
                     by) != CUFFT_SUCCESS) {
      printf("cufftPlanMany Z2Z failed\n"); exit(1);
   }
/* run the transforms on the stream of the Kokkos kernels, in order    */
   cudaStream_t st = kk_exec().cuda_stream();
   cufftSetStream(px_f[nd],st);
   cufftSetStream(px_b[nd],st);
   cufftSetStream(py[nd],st);
#else
   int n1[1];
   n1[0] = fnx;
   px_f[nd] = FFTW(plan_many_dft_r2c)(1,n1,bx,g_wr,NULL,1,fnx,
              (FFTW(complex) *) g_wx,NULL,1,fnxh+1,
              FFTW_ESTIMATE|FFTW_UNALIGNED);
   px_b[nd] = FFTW(plan_many_dft_c2r)(1,n1,bx,(FFTW(complex) *) g_wx,NULL,
              1,fnxh+1,g_wr,NULL,1,fnx,FFTW_ESTIMATE|FFTW_UNALIGNED);
   n1[0] = fny;
   py_f[nd] = FFTW(plan_many_dft)(1,n1,by,(FFTW(complex) *) g_wy,NULL,1,
              fny,(FFTW(complex) *) g_wy,NULL,1,fny,FFTW_FORWARD,
              FFTW_ESTIMATE|FFTW_UNALIGNED);
   py_b[nd] = FFTW(plan_many_dft)(1,n1,by,(FFTW(complex) *) g_wy,NULL,1,
              fny,(FFTW(complex) *) g_wy,NULL,1,fny,FFTW_BACKWARD,
              FFTW_ESTIMATE|FFTW_UNALIGNED);
#endif
   planned[nd] = 1;
}

/*--------------------------------------------------------------------*/
extern "C" void gpufft2_init(int indx, int indy, int kstrt, int nvp,
                             int kxp, int kyp, int nxvh, int nyv,
                             int ndmax, int *irc) {
/* prepare work arrays for transforms of up to ndmax components       */
   long n;
   *irc = 0;
   fnx = 1L << indx;
   fny = 1L << indy;
   fnxh = fnx/2;
   fnyh = fny/2 > 1 ? fny/2 : 1;
   fkxp = kxp;
   fkyp = kyp;
   fnxvh = nxvh;
   fnyv = nyv;
   fks = kstrt - 1;
   fkxpp = kxp < fnxh-kxp*fks ? kxp : fnxh-kxp*fks;
   fkxpp = fkxpp > 0 ? fkxpp : 0;
   fkypp = kyp < fny-kyp*fks ? kyp : fny-kyp*fks;
   fkypp = fkypp > 0 ? fkypp : 0;
   if (ndmax > MAXND) ndmax = MAXND;

   n = (long) fnx*ndmax*kyp;
   gpu_malloc((void **) &g_wr,n*sizeof(real_t),irc);
   n = (long) (fnxh+1)*ndmax*kyp;
   gpu_malloc((void **) &g_wx,n*sizeof(cplx),irc);
   n = (long) ndmax*nxvh*kyp;
   gpu_malloc((void **) &g_h,n*sizeof(cplx),irc);
   n = (long) fny*ndmax*kxp;
   gpu_malloc((void **) &g_wy,n*sizeof(cplx),irc);
   n = (long) ndmax*nyv*kxp;
   gpu_malloc((void **) &g_g2,n*sizeof(cplx),irc);
   for (int i = 0; i <= MAXND; i++) planned[i] = 0;
   if (nvp > fny) *irc = 1;
}

/* device pointers of the intermediate arrays, for the MPI transpose  */
extern "C" void *gpufft2_hbuf() { return (void *) g_h; }
extern "C" void *gpufft2_g2buf() { return (void *) g_g2; }

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void fft_gather_rows(const kk_team &team, char *kk_shm,
   const real_t f[], real_t wr[], int nx,
                                int nxe, int ndim, int kypp) {
/* wr(x,c,r) = f(c,x,r) */
   long n = team.team_rank() + (long) team.team_size()*team.league_rank();
   long nt = (long) nx*ndim*kypp;
   while (n < nt) {
      int x = n % nx;
      long m = n/nx;
      int c = m % ndim;
      int r = m/ndim;
      wr[n] = f[c+ndim*(x+(long)nxe*r)];
      n += (long) team.team_size()*team.league_size();
   }
}

KOKKOS_INLINE_FUNCTION void fft_scatter_rows(const kk_team &team, char *kk_shm,
   real_t f[], const real_t wr[], int nx,
                                 int nxe, int ndim, int kypp) {
/* f(c,x,r) = wr(x,c,r), x < nx; guard columns are not touched */
   long n = team.team_rank() + (long) team.team_size()*team.league_rank();
   long nt = (long) nx*ndim*kypp;
   while (n < nt) {
      int x = n % nx;
      long m = n/nx;
      int c = m % ndim;
      int r = m/ndim;
      f[c+ndim*(x+(long)nxe*r)] = wr[n];
      n += (long) team.team_size()*team.league_size();
   }
}

KOKKOS_INLINE_FUNCTION void fft_pack_x(const kk_team &team, char *kk_shm,
   const cplx wx[], cplx h[], int nxh, int nxvh,
                           int ndim, int kypp, real_t ani) {
/* h(c,kx,r) = ani*wx(kx,c,r), kx = 0..nxh-1, with the real x-Nyquist */
/* mode stored in the imaginary part of kx = 0                        */
   long n = team.team_rank() + (long) team.team_size()*team.league_rank();
   long nt = (long) nxh*ndim*kypp;
   while (n < nt) {
      int kx = n % nxh;
      long m = n/nxh;
      int c = m % ndim;
      int r = m/ndim;
      const cplx *w = &wx[(long)(nxh+1)*(c+(long)ndim*r)];
      cplx z;
      if (kx==0)
         z = cmplx(w[0].re,w[nxh].re);
      else
         z = w[kx];
      h[c+ndim*(kx+(long)nxvh*r)] = ani*z;
      n += (long) team.team_size()*team.league_size();
   }
}

KOKKOS_INLINE_FUNCTION void fft_unpack_x(const kk_team &team, char *kk_shm,
   cplx wx[], const cplx h[], int nxh,
                             int nxvh, int ndim, int kypp) {
/* inverse of fft_pack_x, without scaling */
   long n = team.team_rank() + (long) team.team_size()*team.league_rank();
   long nt = (long) (nxh+1)*ndim*kypp;
   while (n < nt) {
      int kx = n % (nxh+1);
      long m = n/(nxh+1);
      int c = m % ndim;
      int r = m/ndim;
      cplx z;
      if (kx==0) {
         z = cmplx(h[c+ndim*(long)nxvh*r].re,RL(0.0));
      }
      else if (kx==nxh) {
         z = cmplx(h[c+ndim*(long)nxvh*r].im,RL(0.0));
      }
      else {
         z = h[c+ndim*(kx+(long)nxvh*r)];
      }
      wx[n] = z;
      n += (long) team.team_size()*team.league_size();
   }
}

/* local transposes h(c,kx,r) <-> g(c,ky,j) for nvp = 1               */
KOKKOS_INLINE_FUNCTION void fft_tpose_hg(const kk_team &team, char *kk_shm,
   const cplx h[], cplx g[], int nxh, int ny,
                             int nxvh, int nyv, int ndim) {
   long n = team.team_rank() + (long) team.team_size()*team.league_rank();
   long nt = (long) ndim*ny*nxh;
   while (n < nt) {
      int c = n % ndim;
      long m = n/ndim;
      int k = m % ny;
      int j = m/ny;
      g[c+ndim*(k+(long)nyv*j)] = h[c+ndim*(j+(long)nxvh*k)];
      n += (long) team.team_size()*team.league_size();
   }
}

KOKKOS_INLINE_FUNCTION void fft_tpose_gh(const kk_team &team, char *kk_shm,
   const cplx g[], cplx h[], int nxh, int ny,
                             int nxvh, int nyv, int ndim) {
   long n = team.team_rank() + (long) team.team_size()*team.league_rank();
   long nt = (long) ndim*nxh*ny;
   while (n < nt) {
      int c = n % ndim;
      long m = n/ndim;
      int j = m % nxh;
      int k = m/nxh;
      h[c+ndim*(j+(long)nxvh*k)] = g[c+ndim*(k+(long)nyv*j)];
      n += (long) team.team_size()*team.league_size();
   }
}

KOKKOS_INLINE_FUNCTION void fft_gather_cols(const kk_team &team, char *kk_shm,
   const cplx g[], cplx wy[], int ny,
                                int nyv, int ndim, int kxpp) {
/* wy(k,c,j) = g(c,k,j) */
   long n = team.team_rank() + (long) team.team_size()*team.league_rank();
   long nt = (long) ny*ndim*kxpp;
   while (n < nt) {
      int k = n % ny;
      long m = n/ny;
      int c = m % ndim;
      int j = m/ndim;
      wy[n] = g[c+ndim*(k+(long)nyv*j)];
      n += (long) team.team_size()*team.league_size();
   }
}

KOKKOS_INLINE_FUNCTION void fft_scatter_cols(const kk_team &team, char *kk_shm,
   cplx g[], const cplx wy[], int ny,
                                 int nyv, int ndim, int kxpp) {
/* g(c,k,j) = wy(k,c,j) */
   long n = team.team_rank() + (long) team.team_size()*team.league_rank();
   long nt = (long) ny*ndim*kxpp;
   while (n < nt) {
      int k = n % ny;
      long m = n/ny;
      int c = m % ndim;
      int j = m/ndim;
      g[c+ndim*(k+(long)nyv*j)] = wy[n];
      n += (long) team.team_size()*team.league_size();
   }
}

KOKKOS_INLINE_FUNCTION void fft_unscramble(const kk_team &team, char *kk_shm,
   cplx g[], int ny, int nyh, int ndim) {
/* forward: separate kx = 0 and kx = nx/2 in column 1 (PPFFT2RMNXY,   */
/* isign = -1, ks = 0)                                                */
   int n = team.team_rank() + team.team_size()*team.league_rank();
   if (n < ndim*(nyh-1)) {
      int c = n % ndim;
      int k = n/ndim + 2;          /* Fortran k = 2..nyh */
      int ny2 = ny + 2;
      cplx s = g[c+ndim*(ny2-k-1)];
      cplx gk = g[c+ndim*(k-1)];
      g[c+ndim*(ny2-k-1)] = RL(0.5)*cmplx(aimag(gk + s),real(gk - s));
      g[c+ndim*(k-1)] = RL(0.5)*cmplx(real(gk + s),aimag(gk - s));
   }
}

KOKKOS_INLINE_FUNCTION void fft_rescramble(const kk_team &team, char *kk_shm,
   cplx wy[], int ny, int nyh, int ndim) {
/* inverse: combine kx = 0 and kx = nx/2 of column 1 (PPFFT2RMNXY,    */
/* isign = 1, ks = 0), applied to the gathered columns wy(k,c,1)      */
   int n = team.team_rank() + team.team_size()*team.league_rank();
   if (n < ndim*(nyh-1)) {
      int c = n % ndim;
      int k = n/ndim + 2;
      int ny2 = ny + 2;
      cplx *w = &wy[(long) ny*c];
      cplx s = cmplx(aimag(w[ny2-k-1]),real(w[ny2-k-1]));
      cplx gk = w[k-1];
      w[ny2-k-1] = conjg(gk - s);
      w[k-1] = gk + s;
   }
}

static dim3 grid_for(long n) {
   long nb = (n - 1)/nblock_size + 1;
   if (nb > 65535) nb = 65535;
   if (nb < 1) nb = 1;
   return dim3((unsigned int) nb);
}

/*--------------------------------------------------------------------*/
extern "C" void gpufft2_xfwd(const real_t *f, int ndim, int nxe) {
/* forward x transform of f(ndim,nxe,kyp) into the buffer h           */
   long n;
   real_t ani;
   if (fkypp <= 0) return;
   make_plans(ndim);
   n = (long) fnx*ndim*fkypp;
   {
      auto kk_a0 = g_wr;
      auto kk_a1 = fnx;
      auto kk_a2 = fkypp;
      kk_launch("fft_gather_rows",grid_for(n),dim3(nblock_size),0,
         KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
         fft_gather_rows(team,kk_shm,f,kk_a0,kk_a1,nxe,ndim,kk_a2);
      });
   }
#ifdef GPU_CUFFT
   if (fftExecR2C(px_f[ndim],(fft_real *) g_wr,
                    (fft_cplx *) g_wx) != CUFFT_SUCCESS) {
      printf("cufftExecD2Z failed\n"); exit(1);
   }
#else
   FFTW(execute_dft_r2c)(px_f[ndim],g_wr,(FFTW(complex) *) g_wx);
#endif
   ani = (real_t) (RL(1.0)/((double) fnx*(double) fny));
   n = (long) fnxh*ndim*fkypp;
   {
      auto kk_a0 = g_wx;
      auto kk_a1 = g_h;
      auto kk_a2 = fnxh;
      auto kk_a3 = fnxvh;
      auto kk_a4 = fkypp;
      kk_launch("fft_pack_x",grid_for(n),dim3(nblock_size),0,
         KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
         fft_pack_x(team,kk_shm,kk_a0,kk_a1,kk_a2,kk_a3,ndim,kk_a4,ani);
      });
   }
}

extern "C" void gpufft2_xinv(real_t *f, int ndim, int nxe) {
/* inverse x transform of the buffer h into f(ndim,nxe,kyp)           */
   long n;
   if (fkypp <= 0) return;
   make_plans(ndim);
   n = (long) (fnxh+1)*ndim*fkypp;
   {
      auto kk_a0 = g_wx;
      auto kk_a1 = g_h;
      auto kk_a2 = fnxh;
      auto kk_a3 = fnxvh;
      auto kk_a4 = fkypp;
      kk_launch("fft_unpack_x",grid_for(n),dim3(nblock_size),0,
         KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
         fft_unpack_x(team,kk_shm,kk_a0,kk_a1,kk_a2,kk_a3,ndim,kk_a4);
      });
   }
#ifdef GPU_CUFFT
   if (fftExecC2R(px_b[ndim],(fft_cplx *) g_wx,
                    (fft_real *) g_wr) != CUFFT_SUCCESS) {
      printf("cufftExecZ2D failed\n"); exit(1);
   }
#else
   FFTW(execute_dft_c2r)(px_b[ndim],(FFTW(complex) *) g_wx,g_wr);
#endif
   n = (long) fnx*ndim*fkypp;
   {
      auto kk_a0 = g_wr;
      auto kk_a1 = fnx;
      auto kk_a2 = fkypp;
      kk_launch("fft_scatter_rows",grid_for(n),dim3(nblock_size),0,
         KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
         fft_scatter_rows(team,kk_shm,f,kk_a0,kk_a1,nxe,ndim,kk_a2);
      });
   }
}

extern "C" void gpufft2_yfwd(cplx *g, int ndim) {
/* forward y transform of g(ndim,nyv,kxp) in place, with unscramble   */
   long n;
   if (fkxpp <= 0) return;
   make_plans(ndim);
   n = (long) fny*ndim*fkxpp;
   {
      auto kk_a0 = g_wy;
      auto kk_a1 = fny;
      auto kk_a2 = fnyv;
      auto kk_a3 = fkxpp;
      kk_launch("fft_gather_cols",grid_for(n),dim3(nblock_size),0,
         KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
         fft_gather_cols(team,kk_shm,g,kk_a0,kk_a1,kk_a2,ndim,kk_a3);
      });
   }
#ifdef GPU_CUFFT
   if (fftExecC2C(py[ndim],(fft_cplx *) g_wy,
                    (fft_cplx *) g_wy,CUFFT_FORWARD)
       != CUFFT_SUCCESS) {
      printf("cufftExecZ2Z failed\n"); exit(1);
   }
#else
/* the plan covers all kxp columns; unused ones are ignored */
   FFTW(execute_dft)(py_f[ndim],(FFTW(complex) *) g_wy,(FFTW(complex) *) g_wy);
#endif
   {
      auto kk_a0 = g_wy;
      auto kk_a1 = fny;
      auto kk_a2 = fnyv;
      auto kk_a3 = fkxpp;
      kk_launch("fft_scatter_cols",grid_for(n),dim3(nblock_size),0,
         KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
         fft_scatter_cols(team,kk_shm,g,kk_a0,kk_a1,kk_a2,ndim,kk_a3);
      });
   }
   if (fks==0) {
      n = (long) ndim*(fnyh-1);
      if (n > 0) {
         {
            auto kk_a0 = fny;
            auto kk_a1 = fnyh;
            kk_launch("fft_unscramble",grid_for(n),dim3(nblock_size),0,
               KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
               fft_unscramble(team,kk_shm,g,kk_a0,kk_a1,ndim);
            });
         }
      }
   }
}

extern "C" void gpufft2_yinv(const cplx *g, int ndim) {
/* inverse y transform of g(ndim,nyv,kxp) into the buffer g2; g is    */
/* not modified                                                       */
   long n;
   if (fkxpp <= 0) return;
   make_plans(ndim);
   n = (long) fny*ndim*fkxpp;
   {
      auto kk_a0 = g_wy;
      auto kk_a1 = fny;
      auto kk_a2 = fnyv;
      auto kk_a3 = fkxpp;
      kk_launch("fft_gather_cols",grid_for(n),dim3(nblock_size),0,
         KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
         fft_gather_cols(team,kk_shm,g,kk_a0,kk_a1,kk_a2,ndim,kk_a3);
      });
   }
   if (fks==0) {
      long m = (long) ndim*(fnyh-1);
      if (m > 0) {
         {
            auto kk_a0 = g_wy;
            auto kk_a1 = fny;
            auto kk_a2 = fnyh;
            kk_launch("fft_rescramble",grid_for(m),dim3(nblock_size),0,
               KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
               fft_rescramble(team,kk_shm,kk_a0,kk_a1,kk_a2,ndim);
            });
         }
      }
   }
#ifdef GPU_CUFFT
   if (fftExecC2C(py[ndim],(fft_cplx *) g_wy,
                    (fft_cplx *) g_wy,CUFFT_INVERSE)
       != CUFFT_SUCCESS) {
      printf("cufftExecZ2Z failed\n"); exit(1);
   }
#else
/* the plan covers all kxp columns; unused ones are ignored */
   FFTW(execute_dft)(py_b[ndim],(FFTW(complex) *) g_wy,(FFTW(complex) *) g_wy);
#endif
   {
      auto kk_a0 = g_g2;
      auto kk_a1 = g_wy;
      auto kk_a2 = fny;
      auto kk_a3 = fnyv;
      auto kk_a4 = fkxpp;
      kk_launch("fft_scatter_cols",grid_for(n),dim3(nblock_size),0,
         KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
         fft_scatter_cols(team,kk_shm,kk_a0,kk_a1,kk_a2,kk_a3,ndim,kk_a4);
      });
   }
}

extern "C" void gpufft2_tpose_hg(cplx *g, int ndim) {
/* nvp = 1: g(ndim,nyv,nxh) = transpose of h(ndim,nxvh,ny) */
   long n = (long) ndim*fny*fnxh;
   {
      auto kk_a0 = g_h;
      auto kk_a1 = fnxh;
      auto kk_a2 = fny;
      auto kk_a3 = fnxvh;
      auto kk_a4 = fnyv;
      kk_launch("fft_tpose_hg",grid_for(n),dim3(nblock_size),0,
         KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
         fft_tpose_hg(team,kk_shm,kk_a0,g,kk_a1,kk_a2,kk_a3,kk_a4,ndim);
      });
   }
}

extern "C" void gpufft2_tpose_gh(int ndim) {
/* nvp = 1: h(ndim,nxvh,ny) = transpose of g2(ndim,nyv,nxh) */
   long n = (long) ndim*fny*fnxh;
   {
      auto kk_a0 = g_g2;
      auto kk_a1 = g_h;
      auto kk_a2 = fnxh;
      auto kk_a3 = fny;
      auto kk_a4 = fnxvh;
      auto kk_a5 = fnyv;
      kk_launch("fft_tpose_gh",grid_for(n),dim3(nblock_size),0,
         KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
         fft_tpose_gh(team,kk_shm,kk_a0,kk_a1,kk_a2,kk_a3,kk_a4,kk_a5,ndim);
      });
   }
}
