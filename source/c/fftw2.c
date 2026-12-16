/*---------------------------------------------------------------------
  fftw2.c : x and y stages of UPIC-EMMA's parallel 2D real-to-complex
            FFT, done with FFTW 3

  Replaces source/f77/libmpfft2x.f (Decyk's radix-2 butterflies) when
  the code is built with FFT=fftw.  The routines have the same Fortran
  names, arguments, data layout and normalization, so the wrappers
  WPPFFT2RM, WPPFFT2RM2, WPPFFT2RM3, WPPFFT2RMN (libmpfft2.f), the MPI
  transposes and all field solvers are unchanged.  The tables mixup and
  sct are accepted and ignored.  nx and ny can be any even numbers
  (the built-in stages need powers of two); FFTW is fastest when they
  have only small prime factors (2, 3, 5, 7).

  Layout (Fortran indices, nxh = nx/2, ks = kstrt - 1):
    x stage, f(ndim,nxvh,kypd):
      real space    the row i holds the reals f_r(c,x), x = 1..nx, in
                    the real array f_r(ndim,2*nxvh,kypd) that f overlays
      fourier space f(c,j,i) = mode kx = j-1 of component c, j = 1..nxh,
                    forward (isign = -1, exp(-i kx x)) scaled by
                    1/(nx*ny); imag(f(c,1,i)) = real part of the mode
                    kx = nx/2
    y stage, g(ndim,nyv,kxp):
      g(c,k,j) = mode ky = k-1, complex FFT in y without scaling;
      on ks = 0 the column j = 1 holds kx = 0 in k = 1..ny/2+1 and
      kx = nx/2 in k = ny/2+2..ny (unscrambled after the forward
      transform, scrambled before the inverse, as in PPFFT2RMXY)

  Each row (x stage) or column (y stage) is gathered into an aligned
  buffer, transformed by a 1D FFTW plan and scattered back; rows and
  columns are shared among OpenMP threads.

  Precision: Fortran real must match real_t.  The CPU makefiles compile
  Fortran with -fdefault-real-8, which is the default here; add
  -DUPIC_SINGLE (and link -lfftw3f) for a single precision build.

  Plans use FFTW_ESTIMATE, so a run gives the same answer each time.
  Set the environment variable UPIC_FFTW_MEASURE=1 to let FFTW time
  its algorithms when the plans are made (slightly faster transforms,
  but the choice, and so the last bits of the result, can change from
  run to run).
---------------------------------------------------------------------*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <fftw3.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#ifdef UPIC_SINGLE
typedef float real_t;
#define FFTW(name) fftwf_##name
#else
typedef double real_t;
#define FFTW(name) fftw_##name
#endif
typedef FFTW(complex) cplx_t;

/* Fortran external names: lower case with a trailing underscore      */
/* (gfortran, ifort/ifx, nvfortran, Cray ftn defaults)                */
#ifndef FNAME
#define FNAME(name) name##_
#endif

/*--------------------------------------------------------------------*/
/* plans, one set per (nx, ny); made outside parallel regions          */
static int pnx = 0, pny = 0;
static FFTW(plan) plan_r2c = NULL, plan_c2r = NULL;
static FFTW(plan) plan_yf = NULL, plan_yb = NULL;

/* per-thread work buffers, aligned by fftw_malloc like the planning  */
/* buffers, so the new-array execute functions may use them          */
static int nthr = 0;
static long wlen = 0;
static real_t **wr = NULL;     /* nx reals                              */
static cplx_t **wc = NULL;     /* max(nx/2+1, ny) complex               */
static real_t **row = NULL;    /* one row of the x stage, all components */
static long rowlen = 0;

static int nthreads(void) {
#ifdef _OPENMP
   return omp_get_max_threads();
#else
   return 1;
#endif
}

static int thread_id(void) {
#ifdef _OPENMP
   return omp_get_thread_num();
#else
   return 0;
#endif
}

static void *xmalloc(size_t n) {
   void *p = FFTW(malloc)(n > 0 ? n : 1);
   if (p == NULL) {
      fprintf(stderr,"fftw2: out of memory (%lu bytes)\n",
              (unsigned long) n);
      exit(1);
   }
   return p;
}

static void free_buffers(void) {
   int t;
   for (t = 0; t < nthr; t++) {
      FFTW(free)(wr[t]);
      FFTW(free)(wc[t]);
      FFTW(free)(row[t]);
   }
   free(wr); free(wc); free(row);
   wr = NULL; wc = NULL; row = NULL;
   nthr = 0; wlen = 0; rowlen = 0;
}

/* make sure the plans for (nx, ny) and the buffers for rows of ndim  */
/* components exist; called serially at the start of each routine     */
static void setup(int nx, int ny, int ndim) {
   int nxh = nx/2, t, nt = nthreads();
   long need = (nxh + 1) > ny ? (nxh + 1) : ny;
   long nrow = 2L*(nxh + 1)*ndim;
   if (nt != nthr || need > wlen || nrow > rowlen || nx != pnx || ny != pny) {
      long wl = need > wlen ? need : wlen;
      long rl = nrow > rowlen ? nrow : rowlen;
      if (nthr > 0) free_buffers();
      nthr = nt;
      wlen = wl;
      rowlen = rl;
      wr = (real_t **) malloc(nthr*sizeof(real_t *));
      wc = (cplx_t **) malloc(nthr*sizeof(cplx_t *));
      row = (real_t **) malloc(nthr*sizeof(real_t *));
      if (wr == NULL || wc == NULL || row == NULL) {
         fprintf(stderr,"fftw2: out of memory\n");
         exit(1);
      }
      for (t = 0; t < nthr; t++) {
         wr[t] = (real_t *) xmalloc((size_t) (nx > 2*wlen ? nx : 2*wlen)
                                    *sizeof(real_t));
         wc[t] = (cplx_t *) xmalloc((size_t) wlen*sizeof(cplx_t));
         row[t] = (real_t *) xmalloc((size_t) rowlen*sizeof(real_t));
      }
   }
   if (nx != pnx || ny != pny) {
      unsigned flags = FFTW_ESTIMATE;
      const char *e = getenv("UPIC_FFTW_MEASURE");
      if (e != NULL && e[0] != '\0' && e[0] != '0') flags = FFTW_MEASURE;
      if (plan_r2c) {
         FFTW(destroy_plan)(plan_r2c); FFTW(destroy_plan)(plan_c2r);
         FFTW(destroy_plan)(plan_yf); FFTW(destroy_plan)(plan_yb);
      }
      /* FFTW_MEASURE overwrites the arrays: plan on thread 0's work  */
      /* buffers, which hold nothing at this point                    */
      plan_r2c = FFTW(plan_dft_r2c_1d)(nx,wr[0],wc[0],flags);
      plan_c2r = FFTW(plan_dft_c2r_1d)(nx,wc[0],wr[0],flags);
      plan_yf = FFTW(plan_dft_1d)(ny,wc[0],wc[0],FFTW_FORWARD,flags);
      plan_yb = FFTW(plan_dft_1d)(ny,wc[0],wc[0],FFTW_BACKWARD,flags);
      if (!plan_r2c || !plan_c2r || !plan_yf || !plan_yb) {
         fprintf(stderr,"fftw2: FFTW could not make plans for nx=%d ny=%d\n",
                 nx,ny);
         exit(1);
      }
      pnx = nx;
      pny = ny;
   }
}

/*--------------------------------------------------------------------*/
/* x stage for rows kypi..kypi+kypp-1 of f(ndim,nxvh,kypd)            */
static void fft_x(real_t *f, int isign, int nx, int ny, int kstrt,
                  int kypi, int kypp, int nxvh, int ndim) {
   int nxh = nx/2;
   int i;
   long nxe = 2L*nxvh;               /* reals per component row      */
   real_t ani = (real_t) (1.0/((double) nx*(double) ny));
   if (kstrt > ny || kypp <= 0) return;
   setup(nx,ny,ndim);
#pragma omp parallel for schedule(static)
   for (i = kypi - 1; i < kypi - 1 + kypp; i++) {
      int t = thread_id(), c, x, kx;
      real_t *r = wr[t];
      cplx_t *w = wc[t];
      real_t *b = row[t];
      real_t *fi = f + (long) ndim*nxe*i;   /* row i, ndim*nxe reals  */
      if (isign < 0) {
/* real (c,x) -> complex (c,kx); copy the row first, since input and  */
/* output share the row with different layouts                        */
         memcpy(b,fi,(size_t) ndim*nx*sizeof(real_t));
         for (c = 0; c < ndim; c++) {
            for (x = 0; x < nx; x++) r[x] = b[c + (long) ndim*x];
            FFTW(execute_dft_r2c)(plan_r2c,r,w);
            /* kx = 0 holds (mode 0, mode nx/2), both real            */
            fi[2*c] = ani*w[0][0];
            fi[2*c+1] = ani*w[nxh][0];
            for (kx = 1; kx < nxh; kx++) {
               long o = 2L*(c + (long) ndim*kx);
               fi[o] = ani*w[kx][0];
               fi[o+1] = ani*w[kx][1];
            }
         }
      }
      else {
/* complex (c,kx) -> real (c,x), not scaled                           */
         memcpy(b,fi,(size_t) 2*ndim*nxh*sizeof(real_t));
         for (c = 0; c < ndim; c++) {
            w[0][0] = b[2*c];
            w[0][1] = 0.0;
            w[nxh][0] = b[2*c+1];
            w[nxh][1] = 0.0;
            for (kx = 1; kx < nxh; kx++) {
               long o = 2L*(c + (long) ndim*kx);
               w[kx][0] = b[o];
               w[kx][1] = b[o+1];
            }
            FFTW(execute_dft_c2r)(plan_c2r,w,r);
            for (x = 0; x < nx; x++) fi[c + (long) ndim*x] = r[x];
         }
      }
   }
}

/*--------------------------------------------------------------------*/
/* y stage for columns kxpi..kxpi+kxpp-1 of g(ndim,nyv,kxp)           */
static void fft_y(real_t *g, int isign, int nx, int ny, int kstrt,
                  int kxpi, int kxpp, int nyv, int ndim) {
   int nxh = nx/2, nyh = ny/2;
   int ny2 = ny + 2;
   int j, c, k;
   int ks = kstrt - 1;
   if (kstrt > nxh || kxpp <= 0) return;
   setup(nx,ny,ndim);
/* inverse (Fourier to real): combine modes kx = 0 and kx = nx/2 of   */
/* column 1 first                                                     */
   if (isign > 0 && ks == 0 && kxpi == 1) {
      for (c = 0; c < ndim; c++) {
         for (k = 2; k <= nyh; k++) {
            real_t *a = g + 2L*(c + (long) ndim*(k-1));
            real_t *z = g + 2L*(c + (long) ndim*(ny2-k-1));
            real_t sr = z[1], si = z[0];          /* s = (im z, re z) */
            real_t ar = a[0], ai = a[1];
            z[0] = ar - sr;  z[1] = -(ai - si);   /* conjg(a - s)     */
            a[0] = ar + sr;  a[1] = ai + si;      /* a + s            */
         }
      }
   }
#pragma omp parallel for schedule(static)
   for (j = kxpi - 1; j < kxpi - 1 + kxpp; j++) {
      int t = thread_id(), cc, kk;
      cplx_t *w = wc[t];
      for (cc = 0; cc < ndim; cc++) {
         real_t *col = g + 2L*(cc + (long) ndim*(long) nyv*j);
         for (kk = 0; kk < ny; kk++) {
            w[kk][0] = col[2L*ndim*kk];
            w[kk][1] = col[2L*ndim*kk+1];
         }
         FFTW(execute_dft)(isign < 0 ? plan_yf : plan_yb,w,w);
         for (kk = 0; kk < ny; kk++) {
            col[2L*ndim*kk] = w[kk][0];
            col[2L*ndim*kk+1] = w[kk][1];
         }
      }
   }
/* forward (real to Fourier): separate modes kx = 0 and kx = nx/2     */
   if (isign < 0 && ks == 0 && kxpi == 1) {
      for (c = 0; c < ndim; c++) {
         for (k = 2; k <= nyh; k++) {
            real_t *a = g + 2L*(c + (long) ndim*(k-1));
            real_t *z = g + 2L*(c + (long) ndim*(ny2-k-1));
            real_t sr = z[0], si = z[1];
            real_t ar = a[0], ai = a[1];
/* z = 0.5*(aimag(a + s), real(a - s)), a = 0.5*(real(a + s), aimag(a - s)) */
            z[0] = 0.5*(ai + si);  z[1] = 0.5*(ar - sr);
            a[0] = 0.5*(ar + sr);  a[1] = 0.5*(ai - si);
         }
      }
   }
}

/*--------------------------------------------------------------------*/
/* Fortran entry points, same arguments as in libmpfft2x.f            */

/* the built-in FFT's tables are not needed: only check the sizes     */
void FNAME(wpfft2rinit)(int *mixup, real_t *sct, int *nx, int *ny,
                        int *nxhyd, int *nxyhd) {
   if (*nx < 2 || *ny < 2 || *nx % 2 != 0 || *ny % 2 != 0) {
      fprintf(stderr,"fftw2: nx = %d and ny = %d must be even and at "
              "least 2\n",*nx,*ny);
      exit(1);
   }
}

void FNAME(ppfft2rmxx)(real_t *f, int *isign, int *mixup, real_t *sct,
                       int *nx, int *ny, int *kstrt, int *kypi,
                       int *kypp, int *nxvh, int *kypd, int *nxhyd,
                       int *nxyhd) {
   fft_x(f,*isign,*nx,*ny,*kstrt,*kypi,*kypp,*nxvh,1);
}

void FNAME(ppfft2rmxy)(real_t *g, int *isign, int *mixup, real_t *sct,
                       int *nx, int *ny, int *kstrt, int *kxpi,
                       int *kxpp, int *nyv, int *kxp, int *nxhyd,
                       int *nxyhd) {
   fft_y(g,*isign,*nx,*ny,*kstrt,*kxpi,*kxpp,*nyv,1);
}

void FNAME(ppfft2rm2xx)(real_t *f, int *isign, int *mixup, real_t *sct,
                        int *nx, int *ny, int *kstrt, int *kypi,
                        int *kypp, int *nxvh, int *kypd, int *nxhyd,
                        int *nxyhd) {
   fft_x(f,*isign,*nx,*ny,*kstrt,*kypi,*kypp,*nxvh,2);
}

void FNAME(ppfft2rm2xy)(real_t *g, int *isign, int *mixup, real_t *sct,
                        int *nx, int *ny, int *kstrt, int *kxpi,
                        int *kxpp, int *nyv, int *kxp, int *nxhyd,
                        int *nxyhd) {
   fft_y(g,*isign,*nx,*ny,*kstrt,*kxpi,*kxpp,*nyv,2);
}

void FNAME(ppfft2rm3xx)(real_t *f, int *isign, int *mixup, real_t *sct,
                        int *nx, int *ny, int *kstrt, int *kypi,
                        int *kypp, int *nxvh, int *kypd, int *nxhyd,
                        int *nxyhd) {
   fft_x(f,*isign,*nx,*ny,*kstrt,*kypi,*kypp,*nxvh,3);
}

void FNAME(ppfft2rm3xy)(real_t *g, int *isign, int *mixup, real_t *sct,
                        int *nx, int *ny, int *kstrt, int *kxpi,
                        int *kxpp, int *nyv, int *kxp, int *nxhyd,
                        int *nxyhd) {
   fft_y(g,*isign,*nx,*ny,*kstrt,*kxpi,*kxpp,*nyv,3);
}

void FNAME(ppfft2rmnxx)(real_t *f, real_t *ss, int *isign, int *mixup,
                        real_t *sct, int *nx, int *ny, int *kstrt,
                        int *kypi, int *kypp, int *nxvh, int *kypd,
                        int *ndim, int *nxhyd, int *nxyhd) {
   fft_x(f,*isign,*nx,*ny,*kstrt,*kypi,*kypp,*nxvh,*ndim);
}

void FNAME(ppfft2rmnxy)(real_t *g, int *isign, int *mixup, real_t *sct,
                        int *nx, int *ny, int *kstrt, int *kxpi,
                        int *kxpp, int *nyv, int *kxp, int *ndim,
                        int *nxhyd, int *nxyhd) {
   fft_y(g,*isign,*nx,*ny,*kstrt,*kxpi,*kxpp,*nyv,*ndim);
}
