/*---------------------------------------------------------------------
  gpuheat2.cu : moments for the heat flux and temperature on the grid
  (#heat_flux) in the UPIC-EMMA GPU library.

  The CPU version is hf_sample in source/f90/modmpheat2.f90: the same 17
  moments per particle and the same linear weights.  Everything after the
  deposit (guard cells, local mean flow, output) is done by that module.

  The sums are kept in double precision, also with -DGPU_SINGLE: the heat
  flux is a small difference of large sums.
---------------------------------------------------------------------*/
#include "gpu_compat.h"

#define NHF 17

/*--------------------------------------------------------------------*/
__global__ void gpuhfdep2l(const real_t ppart[], double h[],
                           const int kpic[], int noff, double ci,
                           int nppmx, int idimp, int mx, int my, int nxe,
                           int nypmx, int mx1, int mxyp1, real_t dlx,
                           real_t dly) {
/* one tile per block, summed in shared memory, then added to            */
/* h(17,nxe,nypmx).  ppart = velocity (ci = 0) or gamma*velocity          */
/* shared: 17*(mx+1)*(my+1) doubles                                      */
   int i, j, k, l, n, nn, mm, noffp, moffp;
   const int mxv = mx + 1, ns = NHF*mxv*(my+1);
   SHMEM_DECL(double,s);
   k = blockIdx.x + gridDim.x*blockIdx.y;
   for (i = threadIdx.x; i < ns; i += blockDim.x) s[i] = 0.0;
   __syncthreads();
   if (k >= mxyp1) return;
   const real_t *p = &ppart[(long) idimp*nppmx*k];
   noffp = mx*(k % mx1);
   moffp = my*(k/mx1);
   for (j = threadIdx.x; j < kpic[k]; j += blockDim.x) {
      double m[NHF], w[4];
      double xx = (double) p[j]/dlx - noffp;
      double yy = (double) p[j+nppmx]/dly - (moffp + noff);
      nn = (int) floor(xx);
      mm = (int) floor(yy);
/* keep the cell inside the tile, as in the charge deposit                */
      nn = nn < 0 ? 0 : (nn > mx-1 ? mx-1 : nn);
      mm = mm < 0 ? 0 : (mm > my-1 ? my-1 : mm);
      xx -= nn;
      yy -= mm;
      double ux = p[j+2*nppmx], uy = p[j+3*nppmx], uz = p[j+4*nppmx];
      double u2 = ux*ux + uy*uy + uz*uz;
      double gam = sqrt(1.0 + u2*ci*ci), ek = u2/(gam + 1.0);
      double vx = ux/gam, vy = uy/gam, vz = uz/gam;
      m[0] = 1.0;
      m[1] = vx;     m[2] = vy;     m[3] = vz;
      m[4] = ek;     m[5] = ek*vx;  m[6] = ek*vy;  m[7] = ek*vz;
      m[8] = ux;     m[9] = uy;     m[10] = uz;
      m[11] = ux*vx; m[12] = uy*vy; m[13] = uz*vz;
      m[14] = ux*vy; m[15] = ux*vz; m[16] = uy*vz;
      w[0] = (1.0-xx)*(1.0-yy);
      w[1] = xx*(1.0-yy);
      w[2] = (1.0-xx)*yy;
      w[3] = xx*yy;
      for (l = 0; l < 4; l++) {
         i = NHF*(nn + (l&1) + mxv*(mm + (l>>1)));
         for (n = 0; n < NHF; n++) gpu_atomic_add(&s[i+n],w[l]*m[n]);
      }
   }
   __syncthreads();
/* tiles share their edges, so the global array needs atomics too         */
   for (i = threadIdx.x; i < ns; i += blockDim.x) {
      if (s[i] == 0.0) continue;
      n = i/NHF;
      mm = n/mxv;
      nn = n - mxv*mm + noffp;
      mm += moffp;
      if ((nn < nxe) && (mm < nypmx))
         gpu_atomic_add(&h[i%NHF + NHF*(nn + (long) nxe*mm)],s[i]);
   }
}

/*====================================================================*/
/* host functions, called from Fortran (gpuheat2_c.f90)                 */
/*====================================================================*/
extern "C" int cgpuheat_available() { return 1; }

extern "C" void cgpuhfdep2l(real_t *ppart, double *g_h, int *kpic, int noff,
                            double ci, int nppmx, int idimp, int mx, int my,
                            int nxe, int nypmx, int mx1, int mxyp1,
                            real_t dlx, real_t dly) {
   int m = (mxyp1 - 1)/maxgsx + 1;
   int n = mxyp1 < maxgsx ? mxyp1 : maxgsx;
   size_t ns = (size_t) NHF*(mx+1)*(my+1)*sizeof(double);
/* limit of dynamic shared memory per block on all NVIDIA GPUs            */
   if (ns > 48*1024) {
      printf("heat_flux: tiles of %d x %d cells are too large for the "
             "shared memory of the GPU\n",mx,my);
      exit(1);
   }
   GPU_LAUNCH(gpuhfdep2l,dim3(n,m),dim3(nblock_size),ns)(ppart,g_h,kpic,
              noff,ci,nppmx,idimp,mx,my,nxe,nypmx,mx1,mxyp1,dlx,dly);
   GPU_CHECK("gpuhfdep2l");
}

extern "C" void cgpuhfget(double *g_h, double *h, long n) {
   gpu_memcpy_d2h(h,g_h,n*sizeof(double));
}
