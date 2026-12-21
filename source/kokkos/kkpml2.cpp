/* kkpml2.cpp : Kokkos translation of source/cuda/gpupml2.cu, routine for
   routine: every kernel and every extern "C" function of the CUDA file
   is here with the same name, arguments and algorithm.
   CUDA -> Kokkos mapping: see kkdefs.h.  The comment below is the
   one of the CUDA file. */
/*---------------------------------------------------------------------
  gpupml2.cu : real-space kernels of the UPIC-EMMA GPU branch for the
  PML absorbing layers, the Poynting vector and the laser antenna

  kernel                        CPU routine (source/f90)
  gpu_pml_init                  mpmaxwel2pml_init      modmpfieldpml2
  gpu_dumppml                   mpdumppml_implicit,    modmpfieldpml2
                                mpdumppml_yee, mpdumppml_yee2
  gpu_pml_energy                update_energy          modmpfieldpml2
  gpu_updatefields              mpupdatefields         modmpfieldpml2
  gpu_poynting                  UPDATE_POYNTING        diag
  gpu_antenna_plane             LaunchPlaneAntenna_fst antenna
  gpu_antenna_gauss             LaunchPlaneAntenna_fst, Gaussian beam

  Grid positions are recomputed as x(i) = (i-1)*delta(1),
  yp(j) = (j+noff-1)*delta(2), bit for bit the values of GRID, so the
  equality tests of the CPU code select the same cells.
---------------------------------------------------------------------*/
#include "kkdefs.h"

extern "C" void gpu_malloc(void **g, long nbytes, int *irc);
extern "C" void gpu_zero(void *g, long nbytes);

static double *g_psum = 0;

static void psum_zero() {
   int irc = 0;
   if (g_psum==0) {
      gpu_malloc((void **) &g_psum,8*sizeof(double),&irc);
      if (irc) { printf("gpupml2: allocation error\n"); exit(1); }
   }
   gpu_zero(g_psum,8*sizeof(double));
}

static dim3 grid_n(long n) {
   long nb = (n - 1)/nblock_size + 1;
   if (nb > 65535) nb = 65535;
   if (nb < 1) nb = 1;
   return dim3((unsigned int) nb);
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpu_pml_init(const kk_team &team, char *kk_shm,
   cplx ve[], cplx vb[], const cplx exyz[],
                             const cplx bxyz[], long n) {
/* split the fields: vpml(1:2) = (1:2), vpml(3) = vpml(4) = 0.5*(3)   */
   long i = team.team_rank() + (long) team.team_size()*team.league_rank();
   while (i < n) {
      ve[4*i]   = exyz[3*i];
      vb[4*i]   = bxyz[3*i];
      ve[4*i+1] = exyz[3*i+1];
      vb[4*i+1] = bxyz[3*i+1];
      ve[4*i+2] = RL(0.5)*exyz[3*i+2];
      vb[4*i+2] = RL(0.5)*bxyz[3*i+2];
      ve[4*i+3] = RL(0.5)*exyz[3*i+2];
      vb[4*i+3] = RL(0.5)*bxyz[3*i+2];
      i += (long) team.team_size()*team.league_size();
   }
}

extern "C" void cgpu_pml_init(cplx *ve, cplx *vb, cplx *exyz, cplx *bxyz,
                              int nye, int kxp) {
   long n = (long) nye*kxp;
   kk_launch("gpu_pml_init",grid_n(n),dim3(nblock_size),0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpu_pml_init(team,kk_shm,ve,vb,exyz,bxyz,n);
   });
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpu_updatefields(const kk_team &team, char *kk_shm,
   cplx exyz[], cplx bxyz[],
                                 const cplx ve[], const cplx vb[],
                                 long n) {
/* recombine the split fields (mpupdatefields) */
   long i = team.team_rank() + (long) team.team_size()*team.league_rank();
   while (i < n) {
      exyz[3*i]   = ve[4*i];
      exyz[3*i+1] = ve[4*i+1];
      exyz[3*i+2] = ve[4*i+2] + ve[4*i+3];
      bxyz[3*i]   = vb[4*i];
      bxyz[3*i+1] = vb[4*i+1];
      bxyz[3*i+2] = vb[4*i+2] + vb[4*i+3];
      i += (long) team.team_size()*team.league_size();
   }
}

extern "C" void cgpu_updatefields(cplx *exyz, cplx *bxyz, cplx *ve,
                                  cplx *vb, int nye, int kxp) {
   long n = (long) nye*kxp;
   kk_launch("gpu_updatefields",grid_n(n),dim3(nblock_size),0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpu_updatefields(team,kk_shm,exyz,bxyz,ve,vb,n);
   });
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpu_dumppml(const kk_team &team, char *kk_shm,
   real_t f[], real_t g[], int mode, int dx,
                            int dy, const real_t sigma[], real_t dt,
                            int nx, int nxe, int nyp) {
/* damping of the split fields f(4,nxe,nypmx) in the layers:          */
/* mode 0: f = f/(1 + sigma*dt)              (mpdumppml_implicit)     */
/* mode 1: f = f/(1 + 0.5*sigma*dt), g = g*(1 - 0.5*sigma*dt)         */
/*                                           (mpdumppml_yee)          */
/* mode 2: f = f/(1 + 0.5*sigma*dt)          (mpdumppml_yee2)         */
/* sigma(1,:,:) acts on components 2,3 if dx, sigma(2,:,:) on 1,4 if  */
/* dy (dx, dy: escaping energy wescx, wescy > 0)                      */
   long n = team.team_rank() + (long) team.team_size()*team.league_rank();
   long nt = (long) nx*nyp;
   real_t h = mode==0 ? RL(1.0) : RL(0.5);
   while (n < nt) {
      int i = n % nx;
      int j = n/nx;
      long m = 4*(i + (long) nxe*j);
      long s = 2*(i + (long) nxe*j);
      if (dx) {
         f[m+1] = f[m+1]/(RL(1.) + h*(sigma[s]*dt));
         if (mode==1) g[m+1] = g[m+1]*(RL(1.) - h*(sigma[s]*dt));
         f[m+2] = f[m+2]/(RL(1.) + h*(sigma[s]*dt));
         if (mode==1) g[m+2] = g[m+2]*(RL(1.) - h*(sigma[s]*dt));
      }
      if (dy) {
         f[m] = f[m]/(RL(1.) + h*(sigma[s+1]*dt));
         if (mode==1) g[m] = g[m]*(RL(1.) - h*(sigma[s+1]*dt));
         f[m+3] = f[m+3]/(RL(1.) + h*(sigma[s+1]*dt));
         if (mode==1) g[m+3] = g[m+3]*(RL(1.) - h*(sigma[s+1]*dt));
      }
      n += (long) team.team_size()*team.league_size();
   }
}

KOKKOS_INLINE_FUNCTION void gpu_copyguard_x2(const kk_team &team, char *kk_shm,
   real_t f[], int ndim, int nx, int nxe,
                                 int nyp) {
/* f(dim,nx+1,j) = f(dim,nx+2,j) = f(dim,1,j), j = 1..nyp */
   long n = team.team_rank() + (long) team.team_size()*team.league_rank();
   long nt = (long) ndim*nyp;
   while (n < nt) {
      int d = n % ndim;
      int j = n/ndim;
      real_t v = f[d+ndim*(long)nxe*j];
      f[d+ndim*(nx+(long)nxe*j)] = v;
      f[d+ndim*(nx+1+(long)nxe*j)] = v;
      n += (long) team.team_size()*team.league_size();
   }
}

extern "C" void cgpu_dumppml(real_t *f, real_t *g, int mode, int dx,
                             int dy, real_t *sigma, real_t dt, int nx,
                             int nxe, int nyp) {
/* the guard cells in y are copied afterwards by the caller */
   long n = (long) nx*nyp;
   kk_launch("gpu_dumppml",grid_n(n),dim3(nblock_size),0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpu_dumppml(team,kk_shm,f,g,mode,dx,dy,sigma,dt,nx,nxe,nyp);
   });
   n = 4L*nyp;
   kk_launch("gpu_copyguard_x2",grid_n(n),dim3(nblock_size),0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpu_copyguard_x2(team,kk_shm,f,4,nx,nxe,nyp);
   });
   if (mode==1) {
      kk_launch("gpu_copyguard_x2",grid_n(n),dim3(nblock_size),0,
         KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
         gpu_copyguard_x2(team,kk_shm,g,4,nx,nxe,nyp);
      });
   }
}

extern "C" void cgpu_copyguard_x2(real_t *f, int ndim, int nx, int nxe,
                                  int nyp) {
   long n = (long) ndim*nyp;
   kk_launch("gpu_copyguard_x2",grid_n(n),dim3(nblock_size),0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpu_copyguard_x2(team,kk_shm,f,ndim,nx,nxe,nyp);
   });
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpu_pml_energy(const kk_team &team, char *kk_shm,
   const real_t sigma[], const real_t vf[],
                               int dx, int dy, int bcx, int bcy,
                               real_t lpml, real_t dt, real_t dlx,
                               real_t dly, real_t affp, int noff, int nx,
                               int ny, int nyp, int nxe, double ws[]) {
/* ws[0] += energy dumped in the layers, ws[1] += energy in the layers */
/* (update_energy)                                                    */
   double *sred;
   double *shm = (double *) kk_shm;
   sred = shm;
   real_t x1 = lpml;
   real_t x2 = (real_t) nx*dlx - lpml;
   real_t y1 = lpml;
   real_t y2 = (real_t) ny*dly - lpml;
   real_t anorm = dt*dlx*dly;
   real_t anorm2 = RL(0.5)*dlx*dly/affp;
   double wdump = RL(0.0), wpml = RL(0.0);
   long n = team.team_rank() + (long) team.team_size()*team.league_rank();
   long nt = (long) nx*nyp;
   while (n < nt) {
      int i = n % nx;
      int j = n/nx;
      long m = 4*(i + (long) nxe*j);
      long s = 2*(i + (long) nxe*j);
      real_t xi = (real_t) i*dlx;
      real_t yj = (real_t) (j+noff)*dly;
      const real_t *v = &vf[m];
      bool inside = false;
      if (dx) {
         wdump += (anorm*((sigma[s]*v[1])))*(v[1] + RL(0.));
         wdump += (anorm*((sigma[s]*v[2])))*(v[2] + v[3]);
      }
      if (dy) {
         wdump += (anorm*((sigma[s+1]*v[0])))*(v[0] + RL(0.));
         wdump += (anorm*((sigma[s+1]*v[3])))*(v[2] + v[3]);
      }
      if ((bcx==0) && (bcy==1)) {
         inside = (xi <= x1) || (xi >= x2);
      }
      else if ((bcx==1) && (bcy==0)) {
         inside = (yj <= y1) || (yj >= y2);
      }
      else if ((bcx==0) && (bcy==0)) {
         inside = (xi <= x1) || (xi >= x2);
         if (!inside) inside = (yj <= y1) || (yj >= y2);
      }
      if (inside) {
         wpml += anorm2*(sq(v[0] + RL(0.)) + sq(v[1] + RL(0.)) + sq(v[2] + v[3]));
      }
      n += (long) team.team_size()*team.league_size();
   }
   wdump = block_sum(team,wdump,sred);
   wpml = block_sum(team,wpml,sred);
   if (team.team_rank()==0) {
      Kokkos::atomic_fetch_add(&ws[0],wdump);
      Kokkos::atomic_fetch_add(&ws[1],wpml);
   }
}

extern "C" void cgpu_pml_energy(real_t *sigma, real_t *vf, int dx, int dy,
                                int bcx, int bcy, real_t lpml, real_t dt,
                                real_t dlx, real_t dly, real_t affp,
                                int noff, int nx, int ny, int nyp,
                                int nxe, real_t *wpml, real_t *wdump) {
/* wpml = energy in the layers, wdump = wdump + dumped energy */
   double h[8];
   long n = (long) nx*nyp;
   psum_zero();
   {
      auto kk_a0 = g_psum;
      kk_launch("gpu_pml_energy",grid_n(n),dim3(nblock_size),nblock_size*sizeof(double),
         KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
         gpu_pml_energy(team,kk_shm,sigma,vf,dx,dy,bcx,bcy,lpml,dt,dlx,dly,affp,noff,nx,ny,nyp,nxe,kk_a0);
      });
   }
   gpu_memcpy_d2h(h,g_psum,8*sizeof(double));
   *wdump = (real_t) (*wdump + h[0]);
   *wpml = (real_t) h[1];
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpu_poynting(const kk_team &team, char *kk_shm,
   const real_t fxyze[], const real_t bxyze[],
                             real_t pixyze[], real_t ci, real_t affp,
                             real_t dt, real_t lpml, real_t dlx,
                             real_t dly, int bcx, int bcy, int noff,
                             int nx, int ny, int nyp, int nxe,
                             double ws[]) {
/* Poynting vector and energy flux into the layers (UPDATE_POYNTING) */
   double *sred;
   double *shm = (double *) kk_shm;
   sred = shm;
   real_t x1 = lpml;
   real_t x2 = (real_t) nx*dlx - lpml;
   real_t y1 = lpml;
   real_t y2 = (real_t) ny*dly - lpml;
   real_t anorm = RL(1.)/(ci*affp);
   real_t anormx = dlx*dt;
   real_t anormy = dly*dt;
   double wx = RL(0.0), wy = RL(0.0);
   long n = team.team_rank() + (long) team.team_size()*team.league_rank();
   long nt = (long) nx*nyp;
   while (n < nt) {
      int i = n % nx;
      int j = n/nx;
      long m = 3*(i + (long) nxe*j);
      const real_t *f = &fxyze[m];
      const real_t *b = &bxyze[m];
      real_t *p = &pixyze[m];
      real_t xi = (real_t) i*dlx;
      real_t yj = (real_t) (j+noff)*dly;
      p[0] = anorm*((f[1]*b[2]) - (f[2]*b[1]));
      p[1] = anorm*((f[2]*b[0]) - (f[0]*b[2]));
      p[2] = anorm*((f[0]*b[1]) - (f[1]*b[0]));
      if ((bcx==0) && (bcy==1)) {
         if (xi==x1) wx = wx - (anormy*p[0]);
         else if (xi==x2) wx = wx + (anormy*p[0]);
      }
      if ((bcx==1) && (bcy==0)) {
         if (yj==y1) wy = wy - (anormx*p[1]);
         else if (yj==y2) wy = wy + (anormx*p[1]);
      }
      if ((xi==x1) && (yj>=y1) && (yj<=y2))
         wx = wx - (anormy*p[0]);
      else if ((xi==x2) && (yj>=y1) && (yj<=y2))
         wx = wx + (anormy*p[0]);
      else if ((yj==y1) && (xi>=x1) && (xi<=x2))
         wy = wy - (anormx*p[1]);
      else if ((yj==y2) && (xi>=x1) && (xi<=x2))
         wy = wy + (anormx*p[1]);
      n += (long) team.team_size()*team.league_size();
   }
   wx = block_sum(team,wx,sred);
   wy = block_sum(team,wy,sred);
   if (team.team_rank()==0) {
      Kokkos::atomic_fetch_add(&ws[0],wx);
      Kokkos::atomic_fetch_add(&ws[1],wy);
   }
}

extern "C" void cgpu_poynting(real_t *fxyze, real_t *bxyze, real_t *pixyze,
                              real_t ci, real_t affp, real_t dt,
                              real_t lpml, real_t dlx, real_t dly, int bcx,
                              int bcy, int noff, int nx, int ny, int nyp,
                              int nxe, real_t *wpescx, real_t *wpescy) {
/* wpescx, wpescy are incremented as in UPDATE_POYNTING */
   double h[8];
   long n = (long) nx*nyp;
   psum_zero();
   {
      auto kk_a0 = g_psum;
      kk_launch("gpu_poynting",grid_n(n),dim3(nblock_size),nblock_size*sizeof(double),
         KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
         gpu_poynting(team,kk_shm,fxyze,bxyze,pixyze,ci,affp,dt,lpml,dlx,dly,bcx,bcy,noff,nx,ny,nyp,nxe,kk_a0);
      });
   }
   gpu_memcpy_d2h(h,g_psum,8*sizeof(double));
   *wpescx = (real_t) (*wpescx + h[0]);
   *wpescy = (real_t) (*wpescy + h[1]);
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpu_antenna_plane(const kk_team &team, char *kk_shm,
   real_t cu[], int propdir, int ix,
                                  int iy, int dim1, int dim2, real_t v1,
                                  real_t v2, int nx, int nxe, int nyp) {
/* propdir 1: cu(dim1,ix,j) += v1, cu(dim2,ix,j) += v2, j = 1..nyp     */
/* propdir 2: cu(dim1,i,iy) = v1, cu(dim2,i,iy) = v2, i = 1..nx        */
   int n = team.team_rank() + team.team_size()*team.league_rank();
   if (propdir==1) {
      if (n < nyp) {
         long m = 3*(ix-1 + (long) nxe*n);
         cu[m+dim1-1] += v1;
         cu[m+dim2-1] += v2;
      }
   }
   else if (propdir==2) {
      if (n < nx) {
         long m = 3*(n + (long) nxe*(iy-1));
         cu[m+dim1-1] = v1;
         cu[m+dim2-1] = v2;
      }
   }
}

extern "C" void cgpu_antenna_plane(real_t *cu, real_t *bxyze, int propdir,
                                   int ix, int iy, int dim1, int dim2,
                                   real_t v1, real_t v2, int nx, int nxe,
                                   int nyp) {
/* laser antenna of LaunchPlaneAntenna_fst, then copy of the guard     */
/* columns nx+1, nx+2 of cu and bxyze from column 1                   */
   long n = propdir==1 ? nyp : nx;
   if ((propdir==1) || (propdir==2))
   kk_launch("gpu_antenna_plane",grid_n(n),dim3(nblock_size),0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpu_antenna_plane(team,kk_shm,cu,propdir,ix,iy,dim1,dim2,v1,v2,nx,nxe,nyp);
   });
   n = 3L*nyp;
   kk_launch("gpu_copyguard_x2",grid_n(n),dim3(nblock_size),0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpu_copyguard_x2(team,kk_shm,cu,3,nx,nxe,nyp);
   });
   kk_launch("gpu_copyguard_x2",grid_n(n),dim3(nblock_size),0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpu_copyguard_x2(team,kk_shm,bxyze,3,nx,nxe,nyp);
   });
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpu_antenna_gauss(const kk_team &team, char *kk_shm,
   real_t cu[], int ix, int dim1, int dim2,
                                  real_t v1, real_t v2, real_t phase,
                                  real_t amp, real_t w, real_t kc,
                                  real_t gouy, real_t yfocal, real_t dly,
                                  int noff, int nxe, int nyp) {
/* Gaussian beam of LaunchPlaneAntenna_fst (shape 1, propdir 1):       */
/* cu(dim1,ix,j) += v1*g, cu(dim2,ix,j) += v2*g, j = 1..nyp, with      */
/* g = amp*exp(-(yy/w)**2)*sin(phase - kc*yy*yy + gouy),               */
/* yy = yp(j) - yfocal                                                 */
   int n = team.team_rank() + team.team_size()*team.league_rank();
   if (n < nyp) {
      real_t yy = (real_t) (n+noff)*dly - yfocal;
      real_t g = amp*exp(-(yy/w)*(yy/w))*sin(phase - kc*yy*yy + gouy);
      long m = 3*(ix-1 + (long) nxe*n);
      cu[m+dim1-1] += v1*g;
      cu[m+dim2-1] += v2*g;
   }
}

extern "C" void cgpu_antenna_gauss(real_t *cu, real_t *bxyze, int ix,
                                   int dim1, int dim2, real_t v1, real_t v2,
                                   real_t phase, real_t amp, real_t w,
                                   real_t kc, real_t gouy, real_t yfocal,
                                   real_t dly, int noff, int nx, int nxe,
                                   int nyp) {
/* Gaussian laser antenna, then copy of the guard columns nx+1, nx+2   */
/* of cu and bxyze from column 1                                      */
   kk_launch("gpu_antenna_gauss",grid_n(nyp),dim3(nblock_size),0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpu_antenna_gauss(team,kk_shm,cu,ix,dim1,dim2,v1,v2,phase,amp,w,kc,gouy,yfocal,dly,noff,nxe,nyp);
   });
   long n = 3L*nyp;
   kk_launch("gpu_copyguard_x2",grid_n(n),dim3(nblock_size),0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpu_copyguard_x2(team,kk_shm,cu,3,nx,nxe,nyp);
   });
   kk_launch("gpu_copyguard_x2",grid_n(n),dim3(nblock_size),0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpu_copyguard_x2(team,kk_shm,bxyze,3,nx,nxe,nyp);
   });
}
