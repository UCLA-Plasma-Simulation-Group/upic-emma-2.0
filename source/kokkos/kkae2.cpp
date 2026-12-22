/*---------------------------------------------------------------------
  kkae2.cpp : Kokkos translation of source/cuda/gpuae2.cu, routine for
  routine (CUDA -> Kokkos mapping: see kkdefs.h).  Adiabatic (Boltzmann) electrons and the one-way absorbing
  boundary of UPIC-EMMA on the GPU

  kernels                      CPU routine
  gpu_ae_vecpot                vecpot         (modadiabatic2.f90)
  gpu_ae_aint                  ae_step: A(t) = A(t-dt) - dt*<E_T>
  gpu_ae_up                    ae_step: ponderomotive potential, gamma
  gpu_ae_add                   ae_step: rho_e and J_e added to qe, cue
  gpu_ae_kmul                  kmul
  gpu_ae_phi0                  density: starting potential, quasi-neutral
  gpu_ae_bexp, gpu_ae_exp      boltz
  gpu_ae_resid, gpu_ae_w12     density: residual and preconditioner weights
  gpu_ae_axpby                 z = a*z + b*x*y, the vector operations of
                               density and precond
  gpu_ae_reduce                gdot, gsum, gmax
  gpu_ae_esdrive               ae_es_step: driver potential of upic-es
  gpu_ae_gradk                 ae_efield
  gpu_oneway                   oneway_apply   (modmpfieldpml2.f90)

  The iterations are in source/f90/gpuadiabatic2.f90.  Real arrays are
  a(nxe,nypmx), of which the nx by nyp interior is used; arrays in Fourier
  space are f(nye,kxp), with the packed kx = 0 column of the CPU FFT.
---------------------------------------------------------------------*/
#include "kkdefs.h"

extern "C" void gpu_malloc(void **g, long nbytes, int *irc);

/* number of blocks for n elements                                    */
static dim3 ae_grid(long n) {
   long nb = (n - 1)/nblock_size + 1;
   if (nb > 65535) nb = 65535;
   return dim3((unsigned int) nb);
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpu_ae_vecpot(const kk_team &team, char *kk_shm,
   cplx akt[], const cplx bxyz[],
                              const real_t kx[], const real_t ky[],
                              int nx, int ny, int nye, int kxp,
                              int joff) {
/* Coulomb gauge: akt = i k x B/k**2; zero at k = 0 and at the Nyquist */
/* modes.  joff = global index of the first column                     */
   long n, ntot;
   int j, k, jj, nyh;
   real_t dkx, dky, at1;
   cplx z;
   nyh = ny/2 > 1 ? ny/2 : 1;
   ntot = (long) nye*kxp;
   n = team.team_rank() + (long) team.team_size()*team.league_rank();
   while (n < ntot) {
      j = (int) (n/nye);
      k = (int) (n - (long) nye*j);
      jj = j + joff;
      dkx = RL(0.0);
      dky = RL(0.0);
      at1 = RL(0.0);
      if ((jj < nx/2) && (k < ny) && (k != nyh)) {
         if (jj > 0) dkx = kx[jj];
         if ((k > 0) && (k < nyh)) dky = ky[k];
         if (k > nyh) dky = -ky[ny-k];
/* rows above nyh of the kx = 0 column hold kx = nx/2                  */
         if ((jj > 0) || ((k > 0) && (k < nyh)))
            at1 = RL(1.0)/(dkx*dkx + dky*dky);
      }
      if (at1 > RL(0.0)) {
         akt[3*n] = imul((at1*dky)*bxyz[3*n+2]);
         akt[3*n+1] = -imul((at1*dkx)*bxyz[3*n+2]);
         z = dkx*bxyz[3*n+1] - dky*bxyz[3*n];
         akt[3*n+2] = imul(at1*z);
      }
      else {
         akt[3*n] = cmplx(RL(0.0),RL(0.0));
         akt[3*n+1] = cmplx(RL(0.0),RL(0.0));
         akt[3*n+2] = cmplx(RL(0.0),RL(0.0));
      }
      n += (long) team.team_size()*team.league_size();
   }
}

extern "C" void cgpu_ae_vecpot(cplx *akt, cplx *bxyz, real_t *kx,
                               real_t *ky, int nx, int ny, int nye,
                               int kxp, int joff) {
   dim3 dimBlock(nblock_size);
   dim3 dimGrid = ae_grid((long) nye*kxp);
   kk_launch("gpu_ae_vecpot",dimGrid,dimBlock,0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpu_ae_vecpot(team,kk_shm,akt,bxyz,kx,ky,nx,ny,nye,kxp,joff);
   });
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpu_ae_aint(const kk_team &team, char *kk_shm,
   cplx akt[], cplx aprev[], cplx eprev[],
                            const cplx exyz[], real_t dth, int first,
                            long ntot) {
/* akt = aprev - dth*(exyz + eprev), dth = dt/2 (not on the first     */
/* step), then aprev = akt and eprev = exyz                            */
   long n = team.team_rank() + (long) team.team_size()*team.league_rank();
   while (n < ntot) {
      if (first==0) akt[n] = aprev[n] - dth*(exyz[n] + eprev[n]);
      aprev[n] = akt[n];
      eprev[n] = exyz[n];
      n += (long) team.team_size()*team.league_size();
   }
}

extern "C" void cgpu_ae_aint(cplx *akt, cplx *aprev, cplx *eprev,
                             cplx *exyz, real_t dth, int first,
                             int nye, int kxp) {
   dim3 dimBlock(nblock_size);
   long ntot = 3*(long) nye*kxp;
   dim3 dimGrid = ae_grid(ntot);
   kk_launch("gpu_ae_aint",dimGrid,dimBlock,0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpu_ae_aint(team,kk_shm,akt,aprev,eprev,exyz,dth,first,ntot);
   });
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpu_ae_up(const kk_team &team, char *kk_shm,
   real_t ub1[], real_t ub2[], real_t gam[],
                          real_t avec[], const real_t evec[], int umode,
                          int first, real_t r, real_t w0, real_t dt,
                          int nx, int nyp, int nxe) {
/* ponderomotive potential ub2 at t: umode 1 = cycle average,         */
/* 2 = filtered gamma - 1, 3 = instantaneous; then avec = A(t+dt/2)    */
/* and its gamma                                                       */
   long n, m, ntot;
   int i, j;
   real_t a2, e2, g, ax, ay, az, dth;
   dth = RL(0.5)*dt;
   ntot = (long) nx*nyp;
   n = team.team_rank() + (long) team.team_size()*team.league_rank();
   while (n < ntot) {
      j = (int) (n/nx);
      i = (int) (n - (long) nx*j);
      m = i + (long) nxe*j;
      ax = avec[3*m];
      ay = avec[3*m+1];
      az = avec[3*m+2];
      a2 = ax*ax + ay*ay + az*az;
      if (umode==1) {
         e2 = sq(evec[3*m]) + sq(evec[3*m+1]) + sq(evec[3*m+2]);
         ub2[m] = sqrt(RL(1.0) + RL(0.5)*(a2 + e2/(w0*w0))) - RL(1.0);
      }
      else {
         g = sqrt(RL(1.0) + a2) - RL(1.0);
         if (umode==2) {
            if (first != 0) {
               ub1[m] = g;
               ub2[m] = g;
            }
            else {
               ub1[m] = ub1[m] + r*(g - ub1[m]);
               ub2[m] = ub2[m] + r*(ub1[m] - ub2[m]);
            }
         }
         else {
            ub2[m] = g;
         }
      }
      ax -= dth*evec[3*m];
      ay -= dth*evec[3*m+1];
      az -= dth*evec[3*m+2];
      avec[3*m] = ax;
      avec[3*m+1] = ay;
      avec[3*m+2] = az;
      gam[m] = sqrt(RL(1.0) + ax*ax + ay*ay + az*az);
      n += (long) team.team_size()*team.league_size();
   }
}

extern "C" void cgpu_ae_up(real_t *ub1, real_t *ub2, real_t *gam,
                           real_t *avec, real_t *evec, int umode,
                           int first, real_t r, real_t w0, real_t dt,
                           int nx, int nyp, int nxe) {
   dim3 dimBlock(nblock_size);
   dim3 dimGrid = ae_grid((long) nx*nyp);
   kk_launch("gpu_ae_up",dimGrid,dimBlock,0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpu_ae_up(team,kk_shm,ub1,ub2,gam,avec,evec,umode,first,r,w0,dt,nx,nyp,nxe);
   });
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpu_ae_add(const kk_team &team, char *kk_shm,
   real_t qe[], real_t cue[], const real_t wd[],
                           const real_t gam[], const real_t avec[],
                           int nx, int nyp, int nxe) {
/* qe = qe + rho_e, cue = cue + rho_e*a/gamma                          */
   long n, m, ntot;
   int i, j;
   real_t a1;
   ntot = (long) nx*nyp;
   n = team.team_rank() + (long) team.team_size()*team.league_rank();
   while (n < ntot) {
      j = (int) (n/nx);
      i = (int) (n - (long) nx*j);
      m = i + (long) nxe*j;
      qe[m] += wd[m];
      a1 = wd[m]/gam[m];
      cue[3*m] += a1*avec[3*m];
      cue[3*m+1] += a1*avec[3*m+1];
      cue[3*m+2] += a1*avec[3*m+2];
      n += (long) team.team_size()*team.league_size();
   }
}

extern "C" void cgpu_ae_add(real_t *qe, real_t *cue, real_t *wd,
                            real_t *gam, real_t *avec, int nx, int nyp,
                            int nxe) {
   dim3 dimBlock(nblock_size);
   dim3 dimGrid = ae_grid((long) nx*nyp);
   kk_launch("gpu_ae_add",dimGrid,dimBlock,0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpu_ae_add(team,kk_shm,qe,cue,wd,gam,avec,nx,nyp,nxe);
   });
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION real_t ae_fk(real_t a, real_t b, int mode, real_t c,
                              real_t ax, real_t ay) {
/* the multipliers of gpu_ae_kmul                                      */
   real_t k2 = a*a + b*b;
   if (mode==1) return k2;
   if (mode==2) return (k2 + c > RL(0.0)) ? RL(1.0)/(k2 + c) : RL(0.0);
   return exp(-RL(0.5)*((a*ax)*(a*ax) + (b*ay)*(b*ay)));
}

KOKKOS_INLINE_FUNCTION void gpu_ae_kmul(const kk_team &team, char *kk_shm,
   cplx f[], int mode, real_t c, real_t ax,
                            real_t ay, const real_t kx[],
                            const real_t ky[], int nx, int ny, int nye,
                            int kxp, int joff) {
/* f = f*fk(kx,ky): mode 1: k**2;  mode 2: 1/(k**2 + c) (0 where that  */
/* is singular);  mode 3: particle shape.  The kx = 0 column holds     */
/* kx = 0 and kx = nx/2 packed together, as in the CPU FFT             */
   long n, ntot;
   int j, k, jj, nxh, nyh;
   real_t kxn, dky;
   nxh = nx/2;
   nyh = ny/2 > 1 ? ny/2 : 1;
   kxn = kx[nxh];
   ntot = (long) nye*kxp;
   n = team.team_rank() + (long) team.team_size()*team.league_rank();
   while (n < ntot) {
      j = (int) (n/nye);
      k = (int) (n - (long) nye*j);
      jj = j + joff;
      if ((jj < nxh) && (k < ny)) {
         dky = RL(0.0);
         if (k > 0) dky = (k <= nyh) ? ky[k] : ky[ny-k];
         if (jj > 0) {
            f[n] = ae_fk(kx[jj],dky,mode,c,ax,ay)*f[n];
         }
         else if ((k==0) || (k==nyh)) {
            f[n] = cmplx(f[n].re*ae_fk(RL(0.0),dky,mode,c,ax,ay),
                         f[n].im*ae_fk(kxn,dky,mode,c,ax,ay));
         }
         else {
            f[n] = ae_fk((k < nyh) ? RL(0.0) : kxn,dky,mode,c,ax,ay)*f[n];
         }
      }
      n += (long) team.team_size()*team.league_size();
   }
}

extern "C" void cgpu_ae_kmul(cplx *f, int mode, real_t c, real_t ax,
                             real_t ay, real_t *kx, real_t *ky, int nx,
                             int ny, int nye, int kxp, int joff) {
   dim3 dimBlock(nblock_size);
   dim3 dimGrid = ae_grid((long) nye*kxp);
   kk_launch("gpu_ae_kmul",dimGrid,dimBlock,0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpu_ae_kmul(team,kk_shm,f,mode,c,ax,ay,kx,ky,nx,ny,nye,kxp,joff);
   });
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpu_ae_phi0(const kk_team &team, char *kk_shm,
   real_t phi[], real_t wd[],
                            const real_t ub2[], const real_t qis[],
                            int qneut, real_t te, real_t qmean, int nx,
                            int nyp, int nxe) {
/* qneut = 1: rho_e = -rho_i with a floor of 1e-4 of the mean, and its  */
/* Boltzmann potential;  qneut = 0: starting potential for the Newton  */
/* iterations, phi = U + Te*ln(n_i/<n_i>)                               */
   long n, m, ntot;
   int i, j;
   ntot = (long) nx*nyp;
   n = team.team_rank() + (long) team.team_size()*team.league_rank();
   while (n < ntot) {
      j = (int) (n/nx);
      i = (int) (n - (long) nx*j);
      m = i + (long) nxe*j;
      if (qneut==1) {
         wd[m] = -max(qis[m],RL(1.0e-4)*qmean);
         phi[m] = ub2[m] + te*log(-wd[m]/qmean);
      }
      else {
         phi[m] = ub2[m] + te*log(max(qis[m]/qmean,RL(1.0e-8)));
      }
      n += (long) team.team_size()*team.league_size();
   }
}

extern "C" void cgpu_ae_phi0(real_t *phi, real_t *wd, real_t *ub2,
                             real_t *qis, int qneut, real_t te,
                             real_t qmean, int nx, int nyp, int nxe) {
   dim3 dimBlock(nblock_size);
   dim3 dimGrid = ae_grid((long) nx*nyp);
   kk_launch("gpu_ae_phi0",dimGrid,dimBlock,0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpu_ae_phi0(team,kk_shm,phi,wd,ub2,qis,qneut,te,qmean,nx,nyp,nxe);
   });
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpu_ae_bexp(const kk_team &team, char *kk_shm,
   real_t wd[], const real_t phi[],
                            const real_t ub2[], real_t te, int nx,
                            int nyp, int nxe) {
/* wd = (phi - U)/Te, the exponent of the Boltzmann density            */
   long n, m, ntot;
   int i, j;
   ntot = (long) nx*nyp;
   n = team.team_rank() + (long) team.team_size()*team.league_rank();
   while (n < ntot) {
      j = (int) (n/nx);
      i = (int) (n - (long) nx*j);
      m = i + (long) nxe*j;
      wd[m] = (phi[m] - ub2[m])/te;
      n += (long) team.team_size()*team.league_size();
   }
}

KOKKOS_INLINE_FUNCTION void gpu_ae_exp(const kk_team &team, char *kk_shm,
   real_t wd[], real_t wmax, int nx, int nyp,
                           int nxe) {
/* wd = exp(wd - wmax)                                                 */
   long n, m, ntot;
   int i, j;
   ntot = (long) nx*nyp;
   n = team.team_rank() + (long) team.team_size()*team.league_rank();
   while (n < ntot) {
      j = (int) (n/nx);
      i = (int) (n - (long) nx*j);
      m = i + (long) nxe*j;
      wd[m] = exp(wd[m] - wmax);
      n += (long) team.team_size()*team.league_size();
   }
}

extern "C" void cgpu_ae_bexp(real_t *wd, real_t *phi, real_t *ub2,
                             real_t te, int nx, int nyp, int nxe) {
   dim3 dimBlock(nblock_size);
   dim3 dimGrid = ae_grid((long) nx*nyp);
   kk_launch("gpu_ae_bexp",dimGrid,dimBlock,0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpu_ae_bexp(team,kk_shm,wd,phi,ub2,te,nx,nyp,nxe);
   });
}

extern "C" void cgpu_ae_exp(real_t *wd, real_t wmax, int nx, int nyp,
                            int nxe) {
   dim3 dimBlock(nblock_size);
   dim3 dimGrid = ae_grid((long) nx*nyp);
   kk_launch("gpu_ae_exp",dimGrid,dimBlock,0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpu_ae_exp(team,kk_shm,wd,wmax,nx,nyp,nxe);
   });
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpu_ae_resid(const kk_team &team, char *kk_shm,
   real_t wr[], real_t wc[],
                             const real_t qis[], const real_t wd[],
                             const real_t wq[], real_t affp, real_t te,
                             int nx, int nyp, int nxe) {
/* wr = affp*(qis + rho_e) - k**2 phi (in wq), wc = affp*|rho_e|/Te     */
   long n, m, ntot;
   int i, j;
   ntot = (long) nx*nyp;
   n = team.team_rank() + (long) team.team_size()*team.league_rank();
   while (n < ntot) {
      j = (int) (n/nx);
      i = (int) (n - (long) nx*j);
      m = i + (long) nxe*j;
      wr[m] = affp*(qis[m] + wd[m]) - wq[m];
      wc[m] = affp*fabs(wd[m])/te;
      n += (long) team.team_size()*team.league_size();
   }
}

KOKKOS_INLINE_FUNCTION void gpu_ae_w12(const kk_team &team, char *kk_shm,
   real_t w1[], real_t w2[], const real_t wc[],
                           real_t cbar, int nx, int nyp, int nxe) {
/* preconditioner weights: w1**2 = c/(c + 0.1*cbar), w2**2 = 1 - w1**2  */
   long n, m, ntot;
   int i, j;
   real_t w;
   ntot = (long) nx*nyp;
   n = team.team_rank() + (long) team.team_size()*team.league_rank();
   while (n < ntot) {
      j = (int) (n/nx);
      i = (int) (n - (long) nx*j);
      m = i + (long) nxe*j;
      w = sqrt(wc[m]/(wc[m] + RL(0.1)*cbar));
      w1[m] = w;
      w2[m] = sqrt(RL(1.0) - w*w);
      n += (long) team.team_size()*team.league_size();
   }
}

extern "C" void cgpu_ae_resid(real_t *wr, real_t *wc, real_t *qis,
                              real_t *wd, real_t *wq, real_t affp,
                              real_t te, int nx, int nyp, int nxe) {
   dim3 dimBlock(nblock_size);
   dim3 dimGrid = ae_grid((long) nx*nyp);
   kk_launch("gpu_ae_resid",dimGrid,dimBlock,0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpu_ae_resid(team,kk_shm,wr,wc,qis,wd,wq,affp,te,nx,nyp,nxe);
   });
}

extern "C" void cgpu_ae_w12(real_t *w1, real_t *w2, real_t *wc,
                            real_t cbar, int nx, int nyp, int nxe) {
   dim3 dimBlock(nblock_size);
   dim3 dimGrid = ae_grid((long) nx*nyp);
   kk_launch("gpu_ae_w12",dimGrid,dimBlock,0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpu_ae_w12(team,kk_shm,w1,w2,wc,cbar,nx,nyp,nxe);
   });
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpu_ae_axpby(const kk_team &team, char *kk_shm,
   real_t z[], const real_t x[],
                             const real_t y[], real_t a, real_t b,
                             int usey, int nx, int nyp, int nxe) {
/* z = a*z + b*x*y (usey = 1) or a*z + b*x (usey = 0); z is not read    */
/* when a = 0, and may be the same array as x or y                      */
   long n, m, ntot;
   int i, j;
   real_t t;
   ntot = (long) nx*nyp;
   n = team.team_rank() + (long) team.team_size()*team.league_rank();
   while (n < ntot) {
      j = (int) (n/nx);
      i = (int) (n - (long) nx*j);
      m = i + (long) nxe*j;
      t = x[m];
      if (usey==1) t *= y[m];
      if (b != RL(1.0)) t *= b;
      if (a != RL(0.0)) t += a*z[m];
      z[m] = t;
      n += (long) team.team_size()*team.league_size();
   }
}

extern "C" void cgpu_ae_axpby(real_t *z, real_t *x, real_t *y, real_t a,
                              real_t b, int usey, int nx, int nyp,
                              int nxe) {
   dim3 dimBlock(nblock_size);
   dim3 dimGrid = ae_grid((long) nx*nyp);
   kk_launch("gpu_ae_axpby",dimGrid,dimBlock,0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpu_ae_axpby(team,kk_shm,z,x,y,a,b,usey,nx,nyp,nxe);
   });
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION double block_max(const kk_team &team, double v,
                                        double *sdata) {
/* block-wide maximum of one double per thread, valid in thread 0;     */
/* the number of threads must be a power of 2                          */
   int l = team.team_rank();
   sdata[l] = v;
   team.team_barrier();
   for (int k = team.team_size() >> 1; k > 0; k >>= 1) {
      if (l < k) sdata[l] = sdata[l] > sdata[l+k] ? sdata[l] : sdata[l+k];
      team.team_barrier();
   }
   double s = sdata[0];
   team.team_barrier();
   return s;
}

KOKKOS_INLINE_FUNCTION void gpu_ae_reduce(const kk_team &team, char *kk_shm,
   const real_t a[], const real_t b[],
                              double red[], int mode, int nx, int nyp,
                              int nxe) {
/* red[block] = mode 0: sum(a);  1: sum(a*b);  2: max(|a|);  3: max(a)  */
/* over the points of this block                                       */
   long n, m, ntot;
   int i, j;
   double v, t;
   double *shm = (double *) kk_shm;
   ntot = (long) nx*nyp;
   v = (mode==3) ? -1.0e300 : 0.0;
   n = team.team_rank() + (long) team.team_size()*team.league_rank();
   while (n < ntot) {
      j = (int) (n/nx);
      i = (int) (n - (long) nx*j);
      m = i + (long) nxe*j;
      t = (double) a[m];
      if (mode==0) v += t;
      else if (mode==1) v += t*(double) b[m];
      else {
         if ((mode==2) && (t < 0.0)) t = -t;
         if (t > v) v = t;
      }
      n += (long) team.team_size()*team.league_size();
   }
   if (mode < 2) v = block_sum(team,v,shm);
   else v = block_max(team,v,shm);
   if (team.team_rank()==0) red[team.league_rank()] = v;
}

#define AE_NRED 1024
static double *g_red = 0;

extern "C" double cgpu_ae_reduce(real_t *a, real_t *b, int mode, int nx,
                                 int nyp, int nxe) {
/* sum or maximum over the interior on this MPI rank, in double         */
/* precision.  The blocks are combined on the host in a fixed order, so */
/* that the result does not change from run to run                      */
   double hred[AE_NRED], s;
   double *red;
   int irc;
   long nb = ((long) nx*nyp - 1)/nblock_size + 1;
   if (nb > AE_NRED) nb = AE_NRED;
   if (g_red==0) gpu_malloc((void **) &g_red,AE_NRED*sizeof(double),&irc);
   red = g_red;
   dim3 dimBlock(nblock_size);
   dim3 dimGrid((unsigned int) nb);
   size_t ns = nblock_size*sizeof(double);
   kk_launch("gpu_ae_reduce",dimGrid,dimBlock,ns,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpu_ae_reduce(team,kk_shm,a,b,red,mode,nx,nyp,nxe);
   });
   gpu_memcpy_d2h(hred,red,nb*sizeof(double));
   s = hred[0];
   for (long k = 1; k < nb; k++) {
      if (mode < 2) s += hred[k];
      else if (hred[k] > s) s = hred[k];
   }
   return s;
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpu_ae_esdrive(const kk_team &team, char *kk_shm,
   real_t ub2[], real_t e0, real_t ak,
                               real_t cwt, real_t swt, real_t yc,
                               real_t w0, real_t dlx, real_t dly,
                               int noff, int nx, int nyp, int nxe) {
/* ponderomotive potential of the upic-es driver:                       */
/* ub2 = -(e0/k)*g(y)*cos(k x - omega0 t); 0 when e0 = 0 or k = 0        */
   long n, m, ntot;
   int i, j;
   real_t g, y, ph;
   ntot = (long) nx*nyp;
   n = team.team_rank() + (long) team.team_size()*team.league_rank();
   while (n < ntot) {
      j = (int) (n/nx);
      i = (int) (n - (long) nx*j);
      m = i + (long) nxe*j;
      g = RL(0.0);
      if ((e0 != RL(0.0)) && (ak > RL(0.0))) {
         g = -e0/ak;
         if (w0 > RL(0.0)) {
            y = ((real_t) (noff + j)*dly - yc)/w0;
            g = g*exp(-y*y);
         }
      }
      ph = ak*(real_t) i*dlx;
      ub2[m] = g*(cos(ph)*cwt + sin(ph)*swt);
      n += (long) team.team_size()*team.league_size();
   }
}

extern "C" void cgpu_ae_esdrive(real_t *ub2, real_t e0, real_t ak,
                                real_t cwt, real_t swt, real_t yc,
                                real_t w0, real_t dlx, real_t dly,
                                int noff, int nx, int nyp, int nxe) {
   dim3 dimBlock(nblock_size);
   dim3 dimGrid = ae_grid((long) nx*nyp);
   kk_launch("gpu_ae_esdrive",dimGrid,dimBlock,0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpu_ae_esdrive(team,kk_shm,ub2,e0,ak,cwt,swt,yc,w0,dlx,dly,noff,nx,nyp,nxe);
   });
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpu_ae_gradk(const kk_team &team, char *kk_shm,
   cplx fxyt[], const cplx ft[],
                             const real_t kx[], const real_t ky[], int nx,
                             int ny, int nye, int kxp, int joff) {
/* fxyt(1:3) = (-i kx ft, -i ky ft, 0), zero for the Nyquist modes       */
   long n, ntot;
   int j, k, jj, nyh;
   real_t dkx, dky;
   cplx z;
   nyh = ny/2 > 1 ? ny/2 : 1;
   ntot = (long) nye*kxp;
   n = team.team_rank() + (long) team.team_size()*team.league_rank();
   while (n < ntot) {
      j = (int) (n/nye);
      k = (int) (n - (long) nye*j);
      jj = j + joff;
      dkx = RL(0.0);
      dky = RL(0.0);
      z = cmplx(RL(0.0),RL(0.0));
      if ((jj < nx/2) && (k < ny) && (k != nyh)
          && ((jj > 0) || ((k > 0) && (k < nyh)))) {
         if (jj > 0) dkx = kx[jj];
         if ((k > 0) && (k < nyh)) dky = ky[k];
         if (k > nyh) dky = -ky[ny-k];
         z = -imul(ft[n]);
      }
      fxyt[3*n] = dkx*z;
      fxyt[3*n+1] = dky*z;
      fxyt[3*n+2] = cmplx(RL(0.0),RL(0.0));
      n += (long) team.team_size()*team.league_size();
   }
}

extern "C" void cgpu_ae_gradk(cplx *fxyt, cplx *ft, real_t *kx, real_t *ky,
                              int nx, int ny, int nye, int kxp, int joff) {
   dim3 dimBlock(nblock_size);
   dim3 dimGrid = ae_grid((long) nye*kxp);
   kk_launch("gpu_ae_gradk",dimGrid,dimBlock,0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpu_ae_gradk(team,kk_shm,fxyt,ft,kx,ky,nx,ny,nye,kxp,joff);
   });
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpu_oneway(const kk_team &team, char *kk_shm,
   real_t er[], real_t br[], const real_t owx[],
                           real_t ci, int nx, int nyp, int nxe) {
/* one-way absorbing layers at the x walls: er, br hold the transverse  */
/* E and B on entry and their change on return.  owx(1,i), owx(2,i) =    */
/* damping of the right- and left-going waves                            */
   long n, m, ntot;
   int i, j;
   real_t c, g1, g2, r, l, dr, dl, dey, dez, dcby, dcbz;
   c = RL(1.0)/ci;
   ntot = (long) nx*nyp;
   n = team.team_rank() + (long) team.team_size()*team.league_rank();
   while (n < ntot) {
      j = (int) (n/nx);
      i = (int) (n - (long) nx*j);
      m = i + (long) nxe*j;
      dey = RL(0.0);
      dez = RL(0.0);
      dcby = RL(0.0);
      dcbz = RL(0.0);
      g1 = owx[2*i];
      g2 = owx[2*i+1];
      if ((g1 < RL(1.0)) || (g2 < RL(1.0))) {
/* (Ey, Bz): Ey = R + L, c Bz = R - L                                    */
         r = RL(0.5)*(er[3*m+1] + c*br[3*m+2]);
         l = RL(0.5)*(er[3*m+1] - c*br[3*m+2]);
         dr = (g1 - RL(1.0))*r;
         dl = (g2 - RL(1.0))*l;
         dey = dr + dl;
         dcbz = dr - dl;
/* (Ez, By): Ez = R + L, c By = L - R                                    */
         r = RL(0.5)*(er[3*m+2] - c*br[3*m+1]);
         l = RL(0.5)*(er[3*m+2] + c*br[3*m+1]);
         dr = (g1 - RL(1.0))*r;
         dl = (g2 - RL(1.0))*l;
         dez = dr + dl;
         dcby = dl - dr;
      }
      er[3*m] = RL(0.0);
      er[3*m+1] = dey;
      er[3*m+2] = dez;
      br[3*m] = RL(0.0);
      br[3*m+1] = ci*dcby;
      br[3*m+2] = ci*dcbz;
      n += (long) team.team_size()*team.league_size();
   }
}

extern "C" void cgpu_oneway(real_t *er, real_t *br, real_t *owx, real_t ci,
                            int nx, int nyp, int nxe) {
   dim3 dimBlock(nblock_size);
   dim3 dimGrid = ae_grid((long) nx*nyp);
   kk_launch("gpu_oneway",dimGrid,dimBlock,0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpu_oneway(team,kk_shm,er,br,owx,ci,nx,nyp,nxe);
   });
}
