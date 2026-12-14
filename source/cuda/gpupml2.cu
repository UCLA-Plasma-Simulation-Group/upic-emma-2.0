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

  Grid positions are recomputed as x(i) = (i-1)*delta(1),
  yp(j) = (j+noff-1)*delta(2), bit for bit the values of GRID, so the
  equality tests of the CPU code select the same cells.
---------------------------------------------------------------------*/
#include "gpu_compat.h"

extern "C" void gpu_malloc(void **g, long nbytes, int *irc);

static double *g_psum = 0;

static void psum_zero() {
   int irc = 0;
   if (g_psum==0) {
      gpu_malloc((void **) &g_psum,8*sizeof(double),&irc);
      if (irc) { printf("gpupml2: allocation error\n"); exit(1); }
   }
#ifdef __CUDACC__
   cudaMemset(g_psum,0,8*sizeof(double));
#else
   memset(g_psum,0,8*sizeof(double));
#endif
}

static dim3 grid_n(long n) {
   long nb = (n - 1)/nblock_size + 1;
   if (nb > 65535) nb = 65535;
   if (nb < 1) nb = 1;
   return dim3((unsigned int) nb);
}

/*--------------------------------------------------------------------*/
__global__ void gpu_pml_init(cplx ve[], cplx vb[], const cplx exyz[],
                             const cplx bxyz[], long n) {
/* split the fields: vpml(1:2) = (1:2), vpml(3) = vpml(4) = 0.5*(3)   */
   long i = threadIdx.x + (long) blockDim.x*blockIdx.x;
   while (i < n) {
      ve[4*i]   = exyz[3*i];
      vb[4*i]   = bxyz[3*i];
      ve[4*i+1] = exyz[3*i+1];
      vb[4*i+1] = bxyz[3*i+1];
      ve[4*i+2] = 0.5*exyz[3*i+2];
      vb[4*i+2] = 0.5*bxyz[3*i+2];
      ve[4*i+3] = 0.5*exyz[3*i+2];
      vb[4*i+3] = 0.5*bxyz[3*i+2];
      i += (long) blockDim.x*gridDim.x;
   }
}

extern "C" void cgpu_pml_init(cplx *ve, cplx *vb, cplx *exyz, cplx *bxyz,
                              int nye, int kxp) {
   long n = (long) nye*kxp;
   GPU_LAUNCH(gpu_pml_init,grid_n(n),dim3(nblock_size),0)(ve,vb,exyz,bxyz,
              n);
   GPU_CHECK("gpu_pml_init");
}

/*--------------------------------------------------------------------*/
__global__ void gpu_updatefields(cplx exyz[], cplx bxyz[],
                                 const cplx ve[], const cplx vb[],
                                 long n) {
/* recombine the split fields (mpupdatefields) */
   long i = threadIdx.x + (long) blockDim.x*blockIdx.x;
   while (i < n) {
      exyz[3*i]   = ve[4*i];
      exyz[3*i+1] = ve[4*i+1];
      exyz[3*i+2] = ve[4*i+2] + ve[4*i+3];
      bxyz[3*i]   = vb[4*i];
      bxyz[3*i+1] = vb[4*i+1];
      bxyz[3*i+2] = vb[4*i+2] + vb[4*i+3];
      i += (long) blockDim.x*gridDim.x;
   }
}

extern "C" void cgpu_updatefields(cplx *exyz, cplx *bxyz, cplx *ve,
                                  cplx *vb, int nye, int kxp) {
   long n = (long) nye*kxp;
   GPU_LAUNCH(gpu_updatefields,grid_n(n),dim3(nblock_size),0)(exyz,bxyz,
              ve,vb,n);
   GPU_CHECK("gpu_updatefields");
}

/*--------------------------------------------------------------------*/
__global__ void gpu_dumppml(double f[], double g[], int mode, int dx,
                            int dy, const double sigma[], double dt,
                            int nx, int nxe, int nyp) {
/* damping of the split fields f(4,nxe,nypmx) in the layers:          */
/* mode 0: f = f/(1 + sigma*dt)              (mpdumppml_implicit)     */
/* mode 1: f = f/(1 + 0.5*sigma*dt), g = g*(1 - 0.5*sigma*dt)         */
/*                                           (mpdumppml_yee)          */
/* mode 2: f = f/(1 + 0.5*sigma*dt)          (mpdumppml_yee2)         */
/* sigma(1,:,:) acts on components 2,3 if dx, sigma(2,:,:) on 1,4 if  */
/* dy (dx, dy: escaping energy wescx, wescy > 0)                      */
   long n = threadIdx.x + (long) blockDim.x*blockIdx.x;
   long nt = (long) nx*nyp;
   double h = mode==0 ? 1.0 : 0.5;
   while (n < nt) {
      int i = n % nx;
      int j = n/nx;
      long m = 4*(i + (long) nxe*j);
      long s = 2*(i + (long) nxe*j);
      if (dx) {
         f[m+1] = f[m+1]/(1. + h*(sigma[s]*dt));
         if (mode==1) g[m+1] = g[m+1]*(1. - h*(sigma[s]*dt));
         f[m+2] = f[m+2]/(1. + h*(sigma[s]*dt));
         if (mode==1) g[m+2] = g[m+2]*(1. - h*(sigma[s]*dt));
      }
      if (dy) {
         f[m] = f[m]/(1. + h*(sigma[s+1]*dt));
         if (mode==1) g[m] = g[m]*(1. - h*(sigma[s+1]*dt));
         f[m+3] = f[m+3]/(1. + h*(sigma[s+1]*dt));
         if (mode==1) g[m+3] = g[m+3]*(1. - h*(sigma[s+1]*dt));
      }
      n += (long) blockDim.x*gridDim.x;
   }
}

__global__ void gpu_copyguard_x2(double f[], int ndim, int nx, int nxe,
                                 int nyp) {
/* f(dim,nx+1,j) = f(dim,nx+2,j) = f(dim,1,j), j = 1..nyp */
   long n = threadIdx.x + (long) blockDim.x*blockIdx.x;
   long nt = (long) ndim*nyp;
   while (n < nt) {
      int d = n % ndim;
      int j = n/ndim;
      double v = f[d+ndim*(long)nxe*j];
      f[d+ndim*(nx+(long)nxe*j)] = v;
      f[d+ndim*(nx+1+(long)nxe*j)] = v;
      n += (long) blockDim.x*gridDim.x;
   }
}

extern "C" void cgpu_dumppml(double *f, double *g, int mode, int dx,
                             int dy, double *sigma, double dt, int nx,
                             int nxe, int nyp) {
/* the guard cells in y are copied afterwards by the caller */
   long n = (long) nx*nyp;
   GPU_LAUNCH(gpu_dumppml,grid_n(n),dim3(nblock_size),0)(f,g,mode,dx,dy,
              sigma,dt,nx,nxe,nyp);
   GPU_CHECK("gpu_dumppml");
   n = 4L*nyp;
   GPU_LAUNCH(gpu_copyguard_x2,grid_n(n),dim3(nblock_size),0)(f,4,nx,nxe,
              nyp);
   if (mode==1) {
      GPU_LAUNCH(gpu_copyguard_x2,grid_n(n),dim3(nblock_size),0)(g,4,nx,
                 nxe,nyp);
   }
   GPU_CHECK("gpu_copyguard_x2");
}

extern "C" void cgpu_copyguard_x2(double *f, int ndim, int nx, int nxe,
                                  int nyp) {
   long n = (long) ndim*nyp;
   GPU_LAUNCH(gpu_copyguard_x2,grid_n(n),dim3(nblock_size),0)(f,ndim,nx,
              nxe,nyp);
   GPU_CHECK("gpu_copyguard_x2");
}

/*--------------------------------------------------------------------*/
__global__ void gpu_pml_energy(const double sigma[], const double vf[],
                               int dx, int dy, int bcx, int bcy,
                               double lpml, double dt, double dlx,
                               double dly, double affp, int noff, int nx,
                               int ny, int nyp, int nxe, double ws[]) {
/* ws[0] += energy dumped in the layers, ws[1] += energy in the layers */
/* (update_energy)                                                    */
   double *sred;
   SHMEM_DECL(double,shm);
   sred = shm;
   double x1 = lpml;
   double x2 = (double) nx*dlx - lpml;
   double y1 = lpml;
   double y2 = (double) ny*dly - lpml;
   double anorm = dt*dlx*dly;
   double anorm2 = 0.5*dlx*dly/affp;
   double wdump = 0.0, wpml = 0.0;
   long n = threadIdx.x + (long) blockDim.x*blockIdx.x;
   long nt = (long) nx*nyp;
   while (n < nt) {
      int i = n % nx;
      int j = n/nx;
      long m = 4*(i + (long) nxe*j);
      long s = 2*(i + (long) nxe*j);
      double xi = (double) i*dlx;
      double yj = (double) (j+noff)*dly;
      const double *v = &vf[m];
      bool inside = false;
      if (dx) {
         wdump += (anorm*((sigma[s]*v[1])))*(v[1] + 0.);
         wdump += (anorm*((sigma[s]*v[2])))*(v[2] + v[3]);
      }
      if (dy) {
         wdump += (anorm*((sigma[s+1]*v[0])))*(v[0] + 0.);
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
         wpml += anorm2*(sq(v[0] + 0.) + sq(v[1] + 0.) + sq(v[2] + v[3]));
      }
      n += (long) blockDim.x*gridDim.x;
   }
   wdump = block_sum(wdump,sred);
   wpml = block_sum(wpml,sred);
   if (threadIdx.x==0) {
      atomicAdd(&ws[0],wdump);
      atomicAdd(&ws[1],wpml);
   }
}

extern "C" void cgpu_pml_energy(double *sigma, double *vf, int dx, int dy,
                                int bcx, int bcy, double lpml, double dt,
                                double dlx, double dly, double affp,
                                int noff, int nx, int ny, int nyp,
                                int nxe, double *wpml, double *wdump) {
/* wpml = energy in the layers, wdump = wdump + dumped energy */
   double h[8];
   long n = (long) nx*nyp;
   psum_zero();
   GPU_LAUNCH(gpu_pml_energy,grid_n(n),dim3(nblock_size),
              nblock_size*sizeof(double))(sigma,vf,dx,dy,bcx,bcy,lpml,dt,
              dlx,dly,affp,noff,nx,ny,nyp,nxe,g_psum);
   GPU_CHECK("gpu_pml_energy");
   gpu_memcpy_d2h(h,g_psum,8*sizeof(double));
   *wdump += h[0];
   *wpml = h[1];
}

/*--------------------------------------------------------------------*/
__global__ void gpu_poynting(const double fxyze[], const double bxyze[],
                             double pixyze[], double ci, double affp,
                             double dt, double lpml, double dlx,
                             double dly, int bcx, int bcy, int noff,
                             int nx, int ny, int nyp, int nxe,
                             double ws[]) {
/* Poynting vector and energy flux into the layers (UPDATE_POYNTING) */
   double *sred;
   SHMEM_DECL(double,shm);
   sred = shm;
   double x1 = lpml;
   double x2 = (double) nx*dlx - lpml;
   double y1 = lpml;
   double y2 = (double) ny*dly - lpml;
   double anorm = 1./(ci*affp);
   double anormx = dlx*dt;
   double anormy = dly*dt;
   double wx = 0.0, wy = 0.0;
   long n = threadIdx.x + (long) blockDim.x*blockIdx.x;
   long nt = (long) nx*nyp;
   while (n < nt) {
      int i = n % nx;
      int j = n/nx;
      long m = 3*(i + (long) nxe*j);
      const double *f = &fxyze[m];
      const double *b = &bxyze[m];
      double *p = &pixyze[m];
      double xi = (double) i*dlx;
      double yj = (double) (j+noff)*dly;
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
      n += (long) blockDim.x*gridDim.x;
   }
   wx = block_sum(wx,sred);
   wy = block_sum(wy,sred);
   if (threadIdx.x==0) {
      atomicAdd(&ws[0],wx);
      atomicAdd(&ws[1],wy);
   }
}

extern "C" void cgpu_poynting(double *fxyze, double *bxyze, double *pixyze,
                              double ci, double affp, double dt,
                              double lpml, double dlx, double dly, int bcx,
                              int bcy, int noff, int nx, int ny, int nyp,
                              int nxe, double *wpescx, double *wpescy) {
/* wpescx, wpescy are incremented as in UPDATE_POYNTING */
   double h[8];
   long n = (long) nx*nyp;
   psum_zero();
   GPU_LAUNCH(gpu_poynting,grid_n(n),dim3(nblock_size),
              nblock_size*sizeof(double))(fxyze,bxyze,pixyze,ci,affp,dt,
              lpml,dlx,dly,bcx,bcy,noff,nx,ny,nyp,nxe,g_psum);
   GPU_CHECK("gpu_poynting");
   gpu_memcpy_d2h(h,g_psum,8*sizeof(double));
   *wpescx += h[0];
   *wpescy += h[1];
}

/*--------------------------------------------------------------------*/
__global__ void gpu_antenna_plane(double cu[], int propdir, int ix,
                                  int iy, int dim1, int dim2, double v1,
                                  double v2, int nx, int nxe, int nyp) {
/* propdir 1: cu(dim1,ix,j) += v1, cu(dim2,ix,j) += v2, j = 1..nyp     */
/* propdir 2: cu(dim1,i,iy) = v1, cu(dim2,i,iy) = v2, i = 1..nx        */
   int n = threadIdx.x + blockDim.x*blockIdx.x;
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

extern "C" void cgpu_antenna_plane(double *cu, double *bxyze, int propdir,
                                   int ix, int iy, int dim1, int dim2,
                                   double v1, double v2, int nx, int nxe,
                                   int nyp) {
/* laser antenna of LaunchPlaneAntenna_fst, then copy of the guard     */
/* columns nx+1, nx+2 of cu and bxyze from column 1                   */
   long n = propdir==1 ? nyp : nx;
   if ((propdir==1) || (propdir==2))
   GPU_LAUNCH(gpu_antenna_plane,grid_n(n),dim3(nblock_size),0)(cu,propdir,
              ix,iy,dim1,dim2,v1,v2,nx,nxe,nyp);
   GPU_CHECK("gpu_antenna_plane");
   n = 3L*nyp;
   GPU_LAUNCH(gpu_copyguard_x2,grid_n(n),dim3(nblock_size),0)(cu,3,nx,nxe,
              nyp);
   GPU_LAUNCH(gpu_copyguard_x2,grid_n(n),dim3(nblock_size),0)(bxyze,3,nx,
              nxe,nyp);
   GPU_CHECK("gpu_copyguard_x2");
}
