/*---------------------------------------------------------------------
  gpupush2.cu : particle kernels of the UPIC-EMMA GPU library

  Ported from the GPU skeleton library gpupbpush2.cu (V. K. Decyk,
  PIC-skeleton-codes/gpu/gpupbpic2) to the working precision real_t (real_t, or float with GPU_SINGLE), with the
  UPIC-EMMA physics of source/f77/libmpbpush2.f and libmpcurd2.f:
  non-square cells (delta), the ci factor on the magnetic force,
  and particle positions in physical units.

  device particle layout (skeleton GPU layout, particle index fastest):
     ppart[j + nppmx*(i + idimp*k)],  j < nppmx, i < idimp, k < mxyp1
  device field layouts are the UPIC-EMMA CPU layouts:
     fxy(3,nxv,nypmx), q(nxv,nypmx), cu(3,nxv,nypmx), amu(4,nxv,nypmx)

  kernels                      CPU routine
  gpuppgbppush23l<false>       PPGBPPUSH23L   (mpbpush2)
  gpuppgbppush23l<true>        PPGRBPPUSH23L  (mprbpush2)
  gpu2ppdeposit2l<DEP_Q>       PPGPPOST2L     (mppost2)
  gpu2ppdeposit2l<DEP_J>       PPGJPPOST2L    (mpdjpost2)
  gpu2ppdeposit2l<DEP_RJ>      PPGRJPPOST2L   (mprdjpost2)
  gpu2ppdeposit2l<DEP_MJ>      PPGMJPPOST2L   (mpgmjpost2)
  gpu2ppdeposit2l<DEP_RMJ>     PPGRMJPPOST2L  (mpgrmjpost2)
  gpupppfnd2l + gpupppmov2l + nciscan2 + gpupppbuf2l   PPPORDER2LA
  gpupppord2l                  PPPORDER2LB
  gpuppgppush2l                mpespushf2 (upic-es, electrostatic push)
  gpu_es_driver                es_driver_add (upic-es driver field)
---------------------------------------------------------------------*/
#include "gpu_compat.h"

/*--------------------------------------------------------------------*/
__device__ static void liscan2(int *isdata, int nths) {
/* local inclusive prefix sum of integer data shared by threads,     */
/* binary tree method (from the skeleton library)                    */
   int l, mb, kxs, lb, kb;
   l = threadIdx.x;
   mb = l;
   kxs = 1;
   while (kxs < nths) {
      lb = kxs*mb;
      kb = 2*lb + kxs - 1;
      lb += l + kxs;
      if (lb < nths) {
         isdata[lb] += isdata[kb];
      }
      __syncthreads();
      mb >>= 1;
      kxs <<= 1;
   }
   return;
}

/*--------------------------------------------------------------------*/
template <bool REL>
__global__ void gpuppgbppush23l(real_t ppart[], const real_t fxy[],
                                const real_t bxy[], const int kpic[],
                                int noff, int nyp, real_t qbm, real_t dt,
                                real_t dtc, real_t ci, real_t ek[],
                                int idimp, int nppmx, int nx, int ny,
                                int mx, int my, int nxv, int nypmx,
                                int mx1, int mxyp1, real_t dlx,
                                real_t dly, int ipbc) {
/* Boris push of one tile per block, linear interpolation, magnetic  */
/* force multiplied by ci (UPIC-EMMA units).  REL = relativistic      */
/* push of the momentum.  Energy of tile k is returned in ek[k]:     */
/* 0.5*sum(v**2) (REL false) or sum(gami*p2/(1+gami)) (REL true).    */
   int noffp, moffp, npoff, nppp, mxv, i, j, k, ii, nn, mm, mnoff;
   real_t qtmh, ci2, edgelx, edgely, edgerx, edgery, dxp, dyp, amx, amy;
   real_t dx, dy, dz, ox, oy, oz, acx, acy, acz, omxt, omyt, omzt, omt;
   real_t anorm, rot1, rot2, rot3, rot4, rot5, rot6, rot7, rot8, rot9;
   real_t p2, gami, qtmg, dtg, xx, yy;
   double sum1;
   real_t *sfxy, *sbxy;
   double *sred;
   SHMEM_DECL(double,shm);
   mxv = mx + 1;
/* shared memory: blockDim.x doubles for the energy sum, then the fields */
   sred = shm;
   sfxy = (real_t *) &shm[blockDim.x];
   sbxy = &sfxy[3*mxv*(my+1)];
   qtmh = RL(0.5)*qbm*dt;
   ci2 = ci*ci;
   edgelx = RL(0.0);
   edgely = dly;
   edgerx = (real_t) nx*dlx;
   edgery = (real_t) (ny-1)*dly;
   if ((ipbc==2) || (ipbc==3)) {
      edgelx = dlx;
      edgerx = (real_t) (nx-1)*dlx;
   }
   sum1 = RL(0.0);
   k = blockIdx.x + gridDim.x*blockIdx.y;
   if (k < mxyp1) {
      noffp = k/mx1;
      moffp = my*noffp;
      noffp = mx*(k - mx1*noffp);
      nppp = kpic[k];
      mnoff = moffp + noff;
      npoff = idimp*nppmx*k;
      nn = (mx < nx-noffp ? mx : nx-noffp) + 1;
      mm = (my < nyp-moffp ? my : nyp-moffp) + 1;
/* load local fields from global arrays */
      ii = threadIdx.x;
      while (ii < mxv*(my+1)) {
         j = ii/mxv;
         i = ii - mxv*j;
         if ((i < nn) && (j < mm)) {
            sfxy[3*ii]   = fxy[3*(i+noffp+nxv*(j+moffp))];
            sfxy[1+3*ii] = fxy[1+3*(i+noffp+nxv*(j+moffp))];
            sfxy[2+3*ii] = fxy[2+3*(i+noffp+nxv*(j+moffp))];
            sbxy[3*ii]   = bxy[3*(i+noffp+nxv*(j+moffp))];
            sbxy[1+3*ii] = bxy[1+3*(i+noffp+nxv*(j+moffp))];
            sbxy[2+3*ii] = bxy[2+3*(i+noffp+nxv*(j+moffp))];
         }
         ii += blockDim.x;
      }
   }
   __syncthreads();
   if (k < mxyp1) {
      j = threadIdx.x;
      while (j < nppp) {
         xx = ppart[j+npoff];
         yy = ppart[j+nppmx+npoff];
/* nn, mm are the 1-based global cell indices of the CPU code */
         nn = 1 + (int) floor(xx/dlx);
         mm = 1 + (int) floor(yy/dly);
         dxp = xx - (real_t) (nn-1)*dlx;
         dyp = yy - (real_t) (mm-1)*dly;
/* 0-based offsets into the shared tile */
         nn = nn - 1 - noffp;
         mm = mm - 1 - mnoff;
/* keep the cell inside the tile: the sort keeps x < edge, but in     */
/* single precision floor(x/dlx) can round up to the edge cell         */
         if (nn > mx-1) { nn = mx - 1; dxp += dlx; }
         else if (nn < 0) { nn = 0; dxp -= dlx; }
         if (mm > my-1) { mm = my - 1; dyp += dly; }
         else if (mm < 0) { mm = 0; dyp -= dly; }
         amx = (dlx - dxp)/dlx;
         amy = (dly - dyp)/dly;
         dxp = dxp/dlx;
         dyp = dyp/dly;
         ii = 3*(nn + mxv*mm);
/* find electric field */
         dx = amx*sfxy[ii];
         dy = amx*sfxy[ii+1];
         dz = amx*sfxy[ii+2];
         dx = amy*(dxp*sfxy[ii+3] + dx);
         dy = amy*(dxp*sfxy[ii+4] + dy);
         dz = amy*(dxp*sfxy[ii+5] + dz);
         acx = amx*sfxy[ii+3*mxv];
         acy = amx*sfxy[ii+3*mxv+1];
         acz = amx*sfxy[ii+3*mxv+2];
         dx = dx + dyp*(dxp*sfxy[ii+3*mxv+3] + acx);
         dy = dy + dyp*(dxp*sfxy[ii+3*mxv+4] + acy);
         dz = dz + dyp*(dxp*sfxy[ii+3*mxv+5] + acz);
/* find magnetic field */
         ox = amx*sbxy[ii];
         oy = amx*sbxy[ii+1];
         oz = amx*sbxy[ii+2];
         ox = amy*(dxp*sbxy[ii+3] + ox);
         oy = amy*(dxp*sbxy[ii+4] + oy);
         oz = amy*(dxp*sbxy[ii+5] + oz);
         acx = amx*sbxy[ii+3*mxv];
         acy = amx*sbxy[ii+3*mxv+1];
         acz = amx*sbxy[ii+3*mxv+2];
         ox = ox + dyp*(dxp*sbxy[ii+3*mxv+3] + acx);
         oy = oy + dyp*(dxp*sbxy[ii+3*mxv+4] + acy);
         oz = oz + dyp*(dxp*sbxy[ii+3*mxv+5] + acz);
/* calculate half impulse */
         dx = qtmh*dx;
         dy = qtmh*dy;
         dz = qtmh*dz;
/* half acceleration */
         acx = ppart[j+2*nppmx+npoff] + dx;
         acy = ppart[j+3*nppmx+npoff] + dy;
         acz = ppart[j+4*nppmx+npoff] + dz;
         if (REL) {
/* find inverse gamma */
            p2 = acx*acx + acy*acy + acz*acz;
            gami = RL(1.0)/sqrt(RL(1.0) + p2*ci2);
            qtmg = qtmh*gami;
            sum1 += gami*p2/(RL(1.0) + gami);
            omxt = ci*qtmg*ox;
            omyt = ci*qtmg*oy;
            omzt = ci*qtmg*oz;
         }
         else {
            sum1 += (acx*acx + acy*acy + acz*acz);
            omxt = ci*qtmh*ox;
            omyt = ci*qtmh*oy;
            omzt = ci*qtmh*oz;
         }
/* calculate rotation matrix */
         omt = omxt*omxt + omyt*omyt + omzt*omzt;
         anorm = RL(2.0)/(RL(1.0) + omt);
         omt = RL(0.5)*(RL(1.0) - omt);
         rot4 = omxt*omyt;
         rot7 = omxt*omzt;
         rot8 = omyt*omzt;
         rot1 = omt + omxt*omxt;
         rot5 = omt + omyt*omyt;
         rot9 = omt + omzt*omzt;
         rot2 = omzt + rot4;
         rot4 = -omzt + rot4;
         rot3 = -omyt + rot7;
         rot7 = omyt + rot7;
         rot6 = omxt + rot8;
         rot8 = -omxt + rot8;
/* new velocity or momentum */
         dx = (rot1*acx + rot2*acy + rot3*acz)*anorm + dx;
         dy = (rot4*acx + rot5*acy + rot6*acz)*anorm + dy;
         dz = (rot7*acx + rot8*acy + rot9*acz)*anorm + dz;
         ppart[j+2*nppmx+npoff] = dx;
         ppart[j+3*nppmx+npoff] = dy;
         ppart[j+4*nppmx+npoff] = dz;
/* new position */
         if (REL) {
            p2 = dx*dx + dy*dy + dz*dz;
            dtg = dtc/sqrt(RL(1.0) + p2*ci2);
            dx = xx + dx*dtg;
            dy = yy + dy*dtg;
         }
         else {
            dx = xx + dx*dtc;
            dy = yy + dy*dtc;
         }
/* reflecting boundary conditions */
         if (ipbc==2) {
            if ((dx < edgelx) || (dx >= edgerx)) {
               dx = ppart[j+npoff];
               ppart[j+2*nppmx+npoff] = -ppart[j+2*nppmx+npoff];
            }
            if ((dy < edgely) || (dy >= edgery)) {
               dy = ppart[j+nppmx+npoff];
               ppart[j+3*nppmx+npoff] = -ppart[j+3*nppmx+npoff];
            }
         }
         else if (ipbc==3) {
            if ((dx < edgelx) || (dx >= edgerx)) {
               dx = ppart[j+npoff];
               ppart[j+2*nppmx+npoff] = -ppart[j+2*nppmx+npoff];
            }
         }
         ppart[j+npoff] = dx;
         ppart[j+nppmx+npoff] = dy;
         j += blockDim.x;
      }
   }
/* energy of this tile */
   sum1 = block_sum(sum1,sred);
   if ((k < mxyp1) && (threadIdx.x==0)) {
      ek[k] = REL ? sum1 : RL(0.5)*sum1;
   }
   return;
}

/*--------------------------------------------------------------------*/
/* deposit modes                                                      */
enum { DEP_Q = 0, DEP_J = 1, DEP_RJ = 2, DEP_MJ = 3, DEP_RMJ = 4 };

template <int MODE>
__global__ void gpu2ppdeposit2l(real_t ppart[], real_t cu[],
                                const int kpic[], int noff, real_t qm,
                                real_t dt, real_t ci, int nppmx,
                                int idimp, int nx, int ny, int mx,
                                int my, int nxv, int nypmx, int mx1,
                                int mxyp1, real_t dlx, real_t dly,
                                int ipbc) {
/* charge (MODE DEP_Q, 1 component), current (DEP_J, DEP_RJ, 3       */
/* components, positions advanced by dt unless dt = 0) or Darwin      */
/* momentum flux (DEP_MJ, DEP_RMJ, 4 components) deposit, one tile    */
/* per block, accumulated in shared memory then added to the global   */
/* array.  Weights are those of the UPIC-EMMA CPU routines:           */
/* amx = (dx - dxp)/dx**2, dxp/dx**2, ... (non-square cells).         */
   const int NC = (MODE==DEP_Q) ? 1 : ((MODE==DEP_J)||(MODE==DEP_RJ) ? 3 : 4);
   int noffp, moffp, npoff, nppp, mxv, i, j, k, ii, nn, mm, mnoff, n;
   real_t ci2, edgelx, edgely, edgerx, edgery, dxp, dyp, amx, amy;
   real_t dx, dy, xx, yy, vx, vy, vz, p2, gami, w[4], wt[4];
   real_t *scu;
   SHMEM_DECL(real_t,shm);
   mxv = mx + 1;
   scu = &shm[0];
   ci2 = ci*ci;
   edgelx = RL(0.0);
   edgely = dly;
   edgerx = (real_t) nx*dlx;
   edgery = (real_t) (ny-1)*dly;
   if ((ipbc==2) || (ipbc==3)) {
      edgelx = dlx;
      edgerx = (real_t) (nx-1)*dlx;
   }
   k = blockIdx.x + gridDim.x*blockIdx.y;
/* zero out local accumulator */
   i = threadIdx.x;
   while (i < NC*mxv*(my+1)) {
      scu[i] = RL(0.0);
      i += blockDim.x;
   }
   __syncthreads();
   if (k < mxyp1) {
      noffp = k/mx1;
      moffp = my*noffp;
      noffp = mx*(k - mx1*noffp);
      nppp = kpic[k];
      mnoff = moffp + noff;
      npoff = idimp*nppmx*k;
      j = threadIdx.x;
      while (j < nppp) {
         xx = ppart[j+npoff];
         yy = ppart[j+nppmx+npoff];
         nn = 1 + (int) floor(xx/dlx);
         mm = 1 + (int) floor(yy/dly);
         dxp = xx - (real_t) (nn-1)*dlx;
         dyp = yy - (real_t) (mm-1)*dly;
         nn = nn - 1 - noffp;
         mm = mm - 1 - mnoff;
/* keep the cell inside the tile (see the push above)                 */
         if (nn > mx-1) { nn = mx - 1; dxp += dlx; }
         else if (nn < 0) { nn = 0; dxp -= dlx; }
         if (mm > my-1) { mm = my - 1; dyp += dly; }
         else if (mm < 0) { mm = 0; dyp -= dly; }
         amx = (dlx - dxp)/(dlx*dlx);
         dxp = dxp/(dlx*dlx);
         amy = (dly - dyp)/(dly*dly);
         dyp = dyp/(dly*dly);
         if (MODE==DEP_Q) {
            w[0] = RL(1.0);
         }
         else {
            vx = ppart[j+2*nppmx+npoff];
            vy = ppart[j+3*nppmx+npoff];
            vz = ppart[j+4*nppmx+npoff];
            if ((MODE==DEP_J) || (MODE==DEP_RJ)) {
               if (MODE==DEP_RJ) {
                  p2 = vx*vx + vy*vy + vz*vz;
                  gami = RL(1.0)/sqrt(RL(1.0) + p2*ci2);
                  vx = vx*gami;
                  vy = vy*gami;
                  vz = vz*gami;
               }
               w[0] = vx; w[1] = vy; w[2] = vz;
            }
            else {
               gami = RL(1.0);
               if (MODE==DEP_RMJ) {
                  p2 = vx*vx + vy*vy + vz*vz;
                  gami = RL(1.0)/(RL(1.0) + p2*ci2);
               }
               w[0] = (vx*vx - vy*vy)*gami;
               w[1] = (vx*vy)*gami;
               w[2] = (vz*vx)*gami;
               w[3] = (vz*vy)*gami;
            }
         }
         ii = NC*(nn + mxv*mm);
         dx = qm*amx*amy;
         for (n = 0; n < NC; n++) wt[n] = w[n]*dx;
         for (n = 0; n < NC; n++) atomicAdd(&scu[ii+n],wt[n]);
         dy = qm*dxp*amy;
         for (n = 0; n < NC; n++) wt[n] = w[n]*dy;
         for (n = 0; n < NC; n++) atomicAdd(&scu[ii+NC+n],wt[n]);
         dx = qm*amx*dyp;
         for (n = 0; n < NC; n++) wt[n] = w[n]*dx;
         for (n = 0; n < NC; n++) atomicAdd(&scu[ii+NC*mxv+n],wt[n]);
         dy = qm*dxp*dyp;
         for (n = 0; n < NC; n++) wt[n] = w[n]*dy;
         for (n = 0; n < NC; n++) atomicAdd(&scu[ii+NC*mxv+NC+n],wt[n]);
/* advance position half a time step */
         if (((MODE==DEP_J) || (MODE==DEP_RJ)) && (dt != RL(0.0))) {
            dx = xx + vx*dt;
            dy = yy + vy*dt;
            if (ipbc==2) {
               if ((dx < edgelx) || (dx >= edgerx)) {
                  dx = ppart[j+npoff];
                  ppart[j+2*nppmx+npoff] = -ppart[j+2*nppmx+npoff];
               }
               if ((dy < edgely) || (dy >= edgery)) {
                  dy = ppart[j+nppmx+npoff];
                  ppart[j+3*nppmx+npoff] = -ppart[j+3*nppmx+npoff];
               }
            }
            else if (ipbc==3) {
               if ((dx < edgelx) || (dx >= edgerx)) {
                  dx = ppart[j+npoff];
                  ppart[j+2*nppmx+npoff] = -ppart[j+2*nppmx+npoff];
               }
            }
            ppart[j+npoff] = dx;
            ppart[j+nppmx+npoff] = dy;
         }
         j += blockDim.x;
      }
   }
/* wait for all threads to finish */
   __syncthreads();
   if (k < mxyp1) {
/* deposit to interior points of the global array: no other tile     */
/* writes there                                                       */
      nn = nxv - noffp;
      nn = mx < nn ? mx : nn;
      mm = nypmx - moffp;
      mm = my < mm ? my : mm;
      ii = threadIdx.x;
      while (ii < mxv*(my+1)) {
         j = ii/mxv;
         i = ii - mxv*j;
         if ((i > 0) && (i < nn) && (j > 0) && (j < mm)) {
            for (n = 0; n < NC; n++) {
               cu[n+NC*(i+noffp+nxv*(j+moffp))] += scu[n+NC*ii];
            }
         }
         ii += blockDim.x;
      }
/* deposit to edge points of the global array, shared with the        */
/* neighbouring tiles                                                 */
      mm = nypmx - moffp;
      mm = my+1 < mm ? my+1 : mm;
      ii = threadIdx.x;
      while (ii < mxv) {
         if ((ii > 0) && (ii < nn)) {
            for (n = 0; n < NC; n++) {
               atomicAdd(&cu[n+NC*(ii+noffp+nxv*moffp)],scu[n+NC*ii]);
            }
            if (mm > my) {
               for (n = 0; n < NC; n++) {
                  atomicAdd(&cu[n+NC*(ii+noffp+nxv*(mm+moffp-1))],
                            scu[n+NC*(ii+mxv*(mm-1))]);
               }
            }
         }
         ii += blockDim.x;
      }
      nn = nxv - noffp;
      nn = mx+1 < nn ? mx+1 : nn;
      ii = threadIdx.x;
      while (ii < (my+1)) {
         if (ii < mm) {
            for (n = 0; n < NC; n++) {
               atomicAdd(&cu[n+NC*(noffp+nxv*(ii+moffp))],
                         scu[n+NC*mxv*ii]);
            }
            if (nn > mx) {
               for (n = 0; n < NC; n++) {
                  atomicAdd(&cu[n+NC*(nn+noffp-1+nxv*(ii+moffp))],
                            scu[n+NC*((nn-1)+mxv*ii)]);
               }
            }
         }
         ii += blockDim.x;
      }
   }
   return;
}

/*--------------------------------------------------------------------*/
__global__ void gpupppfnd2l(real_t ppart[], const int kpic[], int ncl[],
                            int ihole[], int noff, int nyp, int idimp,
                            int nppmx, int nx, int ny, int mx, int my,
                            int mx1, int myp1, int ntmax, real_t dlx,
                            real_t dly, int *irc) {
/* finds particles leaving their tile and applies periodic boundary   */
/* conditions.  The logic is that of the list (F) versions of the     */
/* UPIC-EMMA push and deposit routines (tile edges x(noffp+1), ...,   */
/* in physical units); the parallel bookkeeping is the skeleton's     */
/* gpupppfnd2l.                                                       */
/* output: ncl(8,k) = number leaving in each direction,               */
/* ihole(1,:,k) = location, ihole(2,:,k) = direction, ihole(1,1,k) =  */
/* number of holes (negative if ntmax exceeded)                       */
   int mxyp1, noffp, moffp, nppp, j, k, ih, ist, nn, mm, nths;
   real_t anx, any, edgelx, edgely, edgerx, edgery, dx, dy;
   int *sncl, *sih, *nh;
   SHMEM_DECL(int,shm);
   sncl = (int *)&shm[0];
   sih = (int *)&shm[8];
   nh = (int *)&shm[8+blockDim.x];
   mxyp1 = mx1*myp1;
   anx = (real_t) nx*dlx;
   any = (real_t) ny*dly;
   k = blockIdx.x + gridDim.x*blockIdx.y;
   if (k < mxyp1) {
      noffp = k/mx1;
      moffp = my*noffp;
      noffp = mx*(k - mx1*noffp);
      nppp = kpic[k];
      nn = nx - noffp;
      nn = mx < nn ? mx : nn;
      mm = nyp - moffp;
      mm = my < mm ? my : mm;
      edgelx = (real_t) noffp*dlx;
      edgerx = (real_t) (noffp + nn)*dlx;
      edgely = (real_t) (noff + moffp)*dly;
      edgery = (real_t) (noff + moffp + mm)*dly;
/* clear counters */
      j = threadIdx.x;
      while (j < 8) {
         sncl[j] = 0;
         j += blockDim.x;
      }
      if (threadIdx.x==0) {
         nh[0] = 0;
      }
      __syncthreads();
/* loop over particles in tile */
      mm = (nppp - 1)/(int) blockDim.x + 1;
      noffp = 0;
      for (nn = 0; nn < mm; nn++) {
         j = threadIdx.x + blockDim.x*nn;
         sih[threadIdx.x] = 0;
         ist = 0;
         if (j < nppp) {
            dx = ppart[j+nppmx*(idimp*k)];
            dy = ppart[j+nppmx*(1+idimp*k)];
/* find particles going out of bounds */
            if (dx >= edgerx) {
               if (dx >= anx)
                  ppart[j+nppmx*(idimp*k)] = dx - anx;
               ist = 2;
            }
            else if (dx < edgelx) {
               if (dx < RL(0.0)) {
                  dx += anx;
                  if (dx < anx)
                     ist = 1;
                  else
                     dx = RL(0.0);
                  ppart[j+nppmx*(idimp*k)] = dx;
               }
               else {
                  ist = 1;
               }
            }
            if (dy >= edgery) {
               if (dy >= any)
                  ppart[j+nppmx*(1+idimp*k)] = dy - any;
               ist += 6;
            }
            else if (dy < edgely) {
               if (dy < RL(0.0)) {
                  dy += any;
                  if (dy < any)
                     ist += 3;
                  else
                     dy = RL(0.0);
                  ppart[j+nppmx*(1+idimp*k)] = dy;
               }
               else {
                  ist += 3;
               }
            }
/* using prefix scan for ih to keep holes ordered */
            if (ist > 0) {
               atomicAdd(&sncl[ist-1],1);
               sih[threadIdx.x] = 1;
            }
         }
/* synchronize threads */
         __syncthreads();
         nths = nppp - blockDim.x*nn;
         if (nths > (int) blockDim.x)
            nths = blockDim.x;
/* perform local prefix reduction */
         liscan2(sih,nths);
         if (j < nppp) {
            ih = sih[threadIdx.x];
            moffp = 0;
            if (threadIdx.x > 0)
               moffp = sih[threadIdx.x-1];
/* this thread has a hole present */
            if (ih > moffp) {
               ih += noffp;
/* ihole(:,ih+1) = location and direction of hole */
               if (ih <= ntmax) {
                  ihole[2*(ih+(ntmax+1)*k)] = j + 1;
                  ihole[1+2*(ih+(ntmax+1)*k)] = ist;
               }
/* ihole overflow */
               else {
                  nh[0] = 1;
               }
            }
         }
/* update number of holes in this iteration */
         if (nths > 0)
            noffp += sih[nths-1];
/* synchronize threads */
         __syncthreads();
      }
/* write out counters */
      j = threadIdx.x;
      while (j < 8) {
         ncl[j+8*k] = sncl[j];
         j += blockDim.x;
      }
/* set error and end of file flag */
      if (threadIdx.x==0) {
/* ihole overflow */
         ih  = noffp;
         if (nh[0] > 0) {
            *irc = ih;
            ih = -ih;
         }
         ihole[2*(ntmax+1)*k] = ih;
      }
   }
   return;
}

/*--------------------------------------------------------------------*/
__global__ void gpupppmov2l(real_t ppart[], real_t ppbuff[], int ncl[],
                            int ihole[], int idimp, int nppmx, int mx1,
                            int myp1, int npbmx, int ntmax, int *irc) {
/* copies particles leaving a tile into the buffer ppbuff, ordered by */
/* direction; ncl becomes the cumulative count (skeleton library)    */
   int mxyp1, i, j, k, ii, nh, ist, j1, ierr;
   int *sncl, *ip;
   SHMEM_DECL(int,shm);
   sncl = (int *)&shm[0];
   ip = (int *)&shm[8];
   mxyp1 = mx1*myp1;
   ierr = 0;
   ist = 0;
   k = blockIdx.x + gridDim.x*blockIdx.y;
   j = threadIdx.x;
   if (k < mxyp1) {
      if (j < 8) {
         ist = ncl[j+8*k];
         sncl[j] = ist;
      }
      if (threadIdx.x==0)
         ip[0] = 0;
   }
   __syncthreads();
   if (k < mxyp1) {
/* perform local prefix reduction */
      liscan2(sncl,8);
      if (j < 8)
         sncl[j] -= ist;
   }
   __syncthreads();
   if (k < mxyp1) {
      nh = ihole[2*(ntmax+1)*k];
/* loop over particles leaving tile */
      while (j < nh) {
/* buffer particles that are leaving tile, in direction order */
         j1 = ihole[2*(j+1+(ntmax+1)*k)] - 1;
         ist = ihole[1+2*(j+1+(ntmax+1)*k)];
         ii = atomicAdd(&sncl[ist-1],1);
         if (ii < npbmx) {
            for (i = 0; i < idimp; i++) {
               ppbuff[ii+npbmx*(i+idimp*k)]
               = ppart[j1+nppmx*(i+idimp*k)];
            }
         }
         else {
            ip[0] = 1;
         }
         j += blockDim.x;
      }
   }
   __syncthreads();
   if (k < mxyp1) {
/* write out counters */
      j = threadIdx.x;
      if (j < 8) {
         ncl[j+8*k] = sncl[j];
      }
/* set error */
      if (threadIdx.x==0) {
         if (ip[0] > 0)
            ierr = ierr > sncl[7] ? ierr : sncl[7];
      }
   }
/* ppbuff overflow */
   if (ierr > 0)
      *irc = ierr;
   return;
}

/*--------------------------------------------------------------------*/
__global__ void nciscan2(int ncl[], int ncll[], int nclr[], int nscr[],
                         int mx1, int myp1) {
/* calculate number offsets for particles leaving processor by        */
/* prefix scan (skeleton library)                                     */
   int l, koff, ii, jj, kk, nths;
   int *isdata;
   SHMEM_DECL(int,shm);
   isdata = (int *)&shm[0];
   l = threadIdx.x;
   koff = blockDim.x*blockIdx.x;
   kk = mx1*(myp1 - 1) + koff;
   nths = mx1 - koff;
   if (nths > (int) blockDim.x)
      nths = blockDim.x;
   ii = 0;
   jj = 0;
   if ((l+koff) < mx1) {
      ii = ncl[4+8*(l+koff)] - ncl[1+8*(l+koff)];
      isdata[l] = ii;
      jj = ncl[7+8*(l+kk)] - ncl[4+8*(l+kk)];
      isdata[l+blockDim.x] = jj;
   }
/* synchronize threads */
   __syncthreads();
/* perform local prefix reductions */
   liscan2(isdata,nths);
   liscan2(&isdata[blockDim.x],nths);
   if ((l+koff) < mx1) {
      ncll[3*(l+koff)] = ii;
      ncll[3*(l+koff)+1] = isdata[l] - ii;
      nclr[3*(l+koff)] = jj;
      nclr[3*(l+koff)+1] = isdata[l+blockDim.x] - jj;
   }
   if (l==0) {
      ii = 0;
      jj = 0;
      if (nths > 0) {
         ii = isdata[nths-1];
         jj = isdata[nths+blockDim.x-1];
      }
      nscr[blockIdx.x] = ii;
      nscr[blockIdx.x+gridDim.x] = jj;
   }
   return;
}

/*--------------------------------------------------------------------*/
__global__ void gpupppbuf2l(real_t ppbuff[], real_t sbufl[],
                            real_t sbufr[], int ncl[], int ncll[],
                            int nclr[], int nscr[], int idimp, int mx1,
                            int myp1, int npbmx, int nbmax, int *irc) {
/* copies particles leaving the processor into the send buffers       */
/* sbufl (down) and sbufr (up), skeleton library                      */
   int i, j, k, ii, jj, nl, nr, nn, mm, nbl, kk, ll, im;
   k = blockIdx.x;
   nbl = (mx1 - 1)/blockDim.x + 1;
   nl = 0;
   nr = 0;
   nn = 0;
   mm = 0;
   kk = mx1*(myp1 - 1);
/* create offset for this block */
   if (k < mx1) {
      j = k/blockDim.x + 1;
      for (i = 1; i < nbl; i++) {
         nl += nscr[i-1];
         nr += nscr[i+nbl-1];
         if (i==(j-1)) {
            nn = nl;
            mm = nr;
         }
      }
      nl += nscr[nbl-1];
      nr += nscr[2*nbl-1];
      ii = ncll[3*k];
      nn += ncll[3*k+1];
      im = nclr[3*k];
      mm += nclr[3*k+1];
   }
   __syncthreads();
   if (k < mx1) {
/* particles going down */
      ll = ncl[1+8*k];
      jj = nl - nn;
      jj = ii < jj ? ii : jj;
      j = threadIdx.x;
      while (j < jj) {
         for (i = 0; i < idimp; i++) {
            sbufl[j+nn+nl*i]
            = ppbuff[j+ll+npbmx*(i+idimp*k)];
         }
         j += blockDim.x;
      }
      ll = nn - ll;
      if (threadIdx.x < 3) {
         ncll[threadIdx.x+3*k] = ncl[threadIdx.x+2+8*k] + ll;
      }
      nn += ii;
/* particles going up */
      ii = im;
      ll = ncl[4+8*(k+kk)];
      jj = nr - mm;
      jj = ii < jj ? ii : jj;
      j = threadIdx.x;
      while (j < jj) {
         for (i = 0; i < idimp; i++) {
            sbufr[j+mm+nr*i]
            = ppbuff[j+ll+npbmx*(i+idimp*(k+kk))];
         }
         j += blockDim.x;
      }
      ll = mm - ll;
      if (threadIdx.x < 3) {
         nclr[threadIdx.x+3*k] = ncl[threadIdx.x+5+8*(k+kk)] + ll;
      }
      mm += ii;
/* set error */
      ii = nn > mm ? nn : mm;
      if (ii > nbmax)
         *irc = ii;
   }
   return;
}

/*--------------------------------------------------------------------*/
__global__ void gpupppord2l(real_t ppart[], real_t ppbuff[],
                            real_t rbufl[], real_t rbufr[], int kpic[],
                            int ncl[], int ihole[], int mcll[],
                            int mclr[], int idimp, int nppmx, int mx1,
                            int myp1, int npbmx, int ntmax, int nbmax,
                            int *irc) {
/* fills the holes of each tile with incoming particles from the      */
/* neighbouring tiles and processors, then compacts (skeleton)        */
   int mxyp1, nppp, ncoff, noff, moff, i, j, k, ii, jj, kx, ky, ni, nh;
   int nn, mm, ll, ip, j1, j2, kxl, kxr, kk, kl, kr, nr, mr;
   int nths;
   int *ks, *sip, *sj, *sj1, *ist;
   SHMEM_DECL(int,shm);
   ks = (int *)&shm[0];
   sip = (int *)&shm[8];
   sj = (int *)&shm[16];
   sj1 = (int *)&shm[16+blockDim.x];
   ist = (int *)&shm[17+blockDim.x];
   mxyp1 = mx1*myp1;
   noff = 0;
   moff = 0;
   nr = 0;
   mr = 0;
   k = blockIdx.x + gridDim.x*blockIdx.y;
/* the whole body is uniform over the block: k < mxyp1 for all its    */
/* threads or for none                                                */
   if (k < mxyp1) {
      nppp = kpic[k];
      ky = k/mx1;
/* loop over tiles in y */
      kk = ky*mx1;
/* find tile below */
      kl = (ky - 1)*mx1;
/* find tile above */
      kr = (ky + 1)*mx1;
/* loop over tiles in x, assume periodic boundary conditions */
      kx = k - ky*mx1;
      kxl = kx - 1;
      if (kxl < 0)
         kxl += mx1;
      kxr = kx + 1;
      if (kxr >= mx1)
         kxr -= mx1;
/* find tile number for different directions */
      if (threadIdx.x==0) {
         ks[0] = kxr + kk;
         ks[1] = kxl + kk;
         ks[2] = kx + kr;
         ks[3] = kxr + kr;
         ks[4] = kxl + kr;
         ks[5] = kx + kl;
         ks[6] = kxr + kl;
         ks[7] = kxl + kl;
         sj1[0] = 0;
         ist[0] = 0;
      }
/* synchronize threads */
      __syncthreads();
/* find number of incoming particles */
      kk = 0;
      if (ky==0) {
         nr = mcll[3*mx1-1];
         if (kx > 0)
            noff = mcll[3*kx-1];
      }
      if (ky==(myp1-1)) {
         mr = mclr[3*mx1-1];
         if (kx > 0)
            moff = mclr[3*kx-1];
      }
      ncoff = 0;
      ip = 0;
      ii = threadIdx.x;
      if (ii < 8) {
         kk = ks[ii];
/* ip = number of particles coming from direction ii */
         if (kk < 0) {
            if (ii > 5)
               noff = mcll[ii-6+3*(kk+mx1)];
            ip = mcll[ii-5+3*(kk+mx1)] - noff;
            kk = noff;
         }
         else if (kk >= mxyp1) {
            if (ii > 2)
               moff = mclr[ii-3+3*(kk-mxyp1)];
            ip = mclr[ii-2+3*(kk-mxyp1)] - moff;
            kk = moff;
         }
         else {
            if (ii > 0)
               ncoff = ncl[ii-1+8*kk];
            ip = ncl[ii+8*kk] - ncoff;
            kk = ncoff + idimp*npbmx*kk;
         }
         sip[ii] = ip;
      }
/* synchronize threads */
      __syncthreads();
/* perform local prefix reduction */
      liscan2(sip,8);
      ni = sip[7];
/* loop over directions */
      nh = ihole[2*(ntmax+1)*k];
      j1 = 0;
      mm = (ni - 1)/(int) blockDim.x + 1;
      for (nn = 0; nn < mm; nn++) {
         j = threadIdx.x + blockDim.x*nn;
         sj[threadIdx.x] = 0;
         if (threadIdx.x==0)
            sj[0] = sj1[0];
         __syncthreads();
/* calculate offset for reading from particle buffer */
         jj = 0;
         if (ii < 8) {
/* mark next location where direction ii changes */
            jj = sip[ii] - blockDim.x*nn;
            if ((jj >= 0) && (jj < (int) blockDim.x)) {
               if (ip > 0)
                  sj[jj] -= kk + ip;
            }
         }
/* synchronize threads */
         __syncthreads();
/* calculate offset for reading from particle buffer */
         if (ii < 8) {
/* mark location where direction ii starts */
            jj -= ip;
            if ((jj >= 0) && (jj < (int) blockDim.x)) {
               if (ip > 0)
                  sj[jj] += kk;
            }
         }
         nths = ni - blockDim.x*nn;
         if (nths > (int) blockDim.x)
            nths = blockDim.x;
/* synchronize threads */
         __syncthreads();
/* perform local prefix reduction */
         liscan2(sj,nths);
/* save last value for next time */
         if (threadIdx.x==0) {
            jj = 0;
            if (nths > 0)
               jj = sj[nths-1];
            sj1[0] = jj;
         }
         if (j < ni) {
/* insert incoming particles into holes */
            if (j < nh) {
               j1 = ihole[2*(j+1+(ntmax+1)*k)] - 1;
            }
/* place overflow at end of array */
            else {
               j1 = nppp + (j - nh);
            }
            if (j1 < nppmx) {
               jj = sj[threadIdx.x];
               if ((ky==0) && (j>=sip[4]) && (j<sip[7])) {
                  for (i = 0; i < idimp; i++) {
                     ppart[j1+nppmx*(i+idimp*k)]
                     = rbufl[j+jj+nr*i];
                  }
               }
               else if ((ky==(myp1-1)) && (j>=sip[1]) && (j<sip[4])) {
                  for (i = 0; i < idimp; i++) {
                     ppart[j1+nppmx*(i+idimp*k)]
                     = rbufr[j+jj+mr*i];
                  }
               }
               else {
                  for (i = 0; i < idimp; i++) {
                     ppart[j1+nppmx*(i+idimp*k)]
                     = ppbuff[j+jj+npbmx*i];
                  }
               }
            }
            else {
               ist[0] = 1;
            }
         }
/* synchronize threads */
         __syncthreads();
      }
/* update particle number if all holes have been filled */
      jj = ni - nh;
      if (jj > 0)
         nppp += jj;
/* fill up remaining holes in particle array with particles from end */
      ip = nh - ni;
      if (ip > 0) {
         mm = (ip - 1)/(int) blockDim.x + 1;
         kk = 0;
         ll = 0;
/* loop over holes */
         for (nn = 0; nn < mm; nn++) {
            j = threadIdx.x + blockDim.x*nn;
/* j1 = locations of particles to fill holes, in decreasing order */
            j1 = 0;
            if (j < ip) {
               j1 = nppp - j - 1;
            }
/* j2 = locations of holes at the end, in decreasing order */
            j2 = 0;
            jj = nh - ll - threadIdx.x;
            if (jj > 0) {
               j2 = ihole[2*(jj+(ntmax+1)*k)] - 1;
            }
/* holes with locations greater than nppp-ip do not need to be filled */
/* identify such holes */
            sj[threadIdx.x] = 1;
/* synchronize threads */
            __syncthreads();
/* omit particles at end that are holes */
            ii = nppp - (j2 + blockDim.x*nn) - 1;
            if ((ii >= 0) && (ii < (int) blockDim.x))
               sj[ii] = 0;
            nths = ip - blockDim.x*nn;
            if (nths > (int) blockDim.x)
               nths = blockDim.x;
/* synchronize threads */
            __syncthreads();
/* perform local prefix reduction */
            liscan2(sj,nths);
/* ii = number particles at end to be moved */
            ii = 0;
            if (nths > 0)
               ii = sj[nths-1];
/* identify which particles at end to be moved */
            if (ii < nths) {
               ncoff = 0;
               if (j < ip) {
                  if (threadIdx.x > 0)
                    ncoff = sj[threadIdx.x-1];
                  jj = sj[threadIdx.x];
               }
/* synchronize threads */
               __syncthreads();
               if (j < ip) {
                  if (jj > ncoff) {
                     sj[jj-1] = j1;
                  }
               }
/* synchronize threads */
               __syncthreads();
            }
/* j2 = locations of holes to be filled in increasing order */
            j2 = 0;
            if (j < ip) {
               j1 = nppp - j - 1;
               jj = threadIdx.x + ni + kk + 1;
               if (jj <= nh)
                  j2 = ihole[2*(jj+(ntmax+1)*k)] - 1;
            }
/* move particles from end into remaining holes */
            if (j < (ii+(int) blockDim.x*nn)) {
               if (ii < nths)
                  j1 = sj[threadIdx.x];
               for (i = 0; i < idimp; i++) {
                  ppart[j2+nppmx*(i+idimp*k)]
                  = ppart[j1+nppmx*(i+idimp*k)];
               }
            }
/* accumulate number of holes filled */
            kk += ii;
/* accumulate number of holes skipped over */
            ii = nths - ii;
            ll += ii;
/* the next iteration reuses sj: wait until all threads are done      */
            __syncthreads();
         }
/* update number of particles */
         nppp -= ip;
      }
/* set error and update particle */
      if (threadIdx.x==0) {
/* ppart overflow */
         if (ist[0] > 0)
            *irc = nppp;
         kpic[k] = nppp;
      }
   }
   return;
}

/*--------------------------------------------------------------------*/
__global__ void gpuppgppush2l(real_t ppart[], const real_t fxy[],
                              const int kpic[], int noff, int nyp,
                              real_t qbm, real_t dt, real_t ek[],
                              int idimp, int nppmx, int nx, int ny,
                              int mx, int my, int nxv, int nypmx,
                              int mx1, int mxyp1, real_t dlx,
                              real_t dly) {
/* electrostatic leap-frog push of one tile per block (upic-es),     */
/* linear interpolation of fxy(1:2); vz is not changed.  Energy of    */
/* tile k is returned in ek[k]:                                       */
/* sum(0.125*((vx+vx')**2 + (vy+vy')**2) + 0.5*vz**2).                */
/* Particles leaving the tile are moved by gpupppfnd2l and friends.   */
   int noffp, moffp, npoff, nppp, mxv, i, j, k, ii, nn, mm, mnoff;
   real_t qtm, dxp, dyp, amx, amy, fx, fy, vx, vy, vz, xx, yy;
   double sum1;
   real_t *sfxy;
   double *sred;
   SHMEM_DECL(double,shm);
   mxv = mx + 1;
/* shared memory: blockDim.x doubles for the energy sum, then E_x, E_y */
   sred = shm;
   sfxy = (real_t *) &shm[blockDim.x];
   qtm = qbm*dt;
   sum1 = 0.0;
   k = blockIdx.x + gridDim.x*blockIdx.y;
   if (k < mxyp1) {
      noffp = k/mx1;
      moffp = my*noffp;
      noffp = mx*(k - mx1*noffp);
      nppp = kpic[k];
      mnoff = moffp + noff;
      npoff = idimp*nppmx*k;
      nn = (mx < nx-noffp ? mx : nx-noffp) + 1;
      mm = (my < nyp-moffp ? my : nyp-moffp) + 1;
      ii = threadIdx.x;
      while (ii < mxv*(my+1)) {
         j = ii/mxv;
         i = ii - mxv*j;
         if ((i < nn) && (j < mm)) {
            sfxy[2*ii]   = fxy[3*(i+noffp+nxv*(j+moffp))];
            sfxy[1+2*ii] = fxy[1+3*(i+noffp+nxv*(j+moffp))];
         }
         ii += blockDim.x;
      }
   }
   __syncthreads();
   if (k < mxyp1) {
      j = threadIdx.x;
      while (j < nppp) {
         xx = ppart[j+npoff];
         yy = ppart[j+nppmx+npoff];
         nn = 1 + (int) floor(xx/dlx);
         mm = 1 + (int) floor(yy/dly);
         dxp = (xx - (real_t) (nn-1)*dlx)/dlx;
         dyp = (yy - (real_t) (mm-1)*dly)/dly;
         nn = nn - 1 - noffp;
         mm = mm - 1 - mnoff;
/* keep the cell inside the tile (see gpuppgbppush23l); dxp, dyp are   */
/* in units of the cell size here                                     */
         if (nn > mx-1) { nn = mx - 1; dxp += RL(1.0); }
         else if (nn < 0) { nn = 0; dxp -= RL(1.0); }
         if (mm > my-1) { mm = my - 1; dyp += RL(1.0); }
         else if (mm < 0) { mm = 0; dyp -= RL(1.0); }
         amx = RL(1.0) - dxp;
         amy = RL(1.0) - dyp;
         ii = 2*(nn + mxv*mm);
         fx = amy*(amx*sfxy[ii] + dxp*sfxy[ii+2])
            + dyp*(amx*sfxy[ii+2*mxv] + dxp*sfxy[ii+2*mxv+2]);
         fy = amy*(amx*sfxy[ii+1] + dxp*sfxy[ii+3])
            + dyp*(amx*sfxy[ii+2*mxv+1] + dxp*sfxy[ii+2*mxv+3]);
         vx = ppart[j+2*nppmx+npoff];
         vy = ppart[j+3*nppmx+npoff];
         vz = ppart[j+4*nppmx+npoff];
         fx = vx + qtm*fx;
         fy = vy + qtm*fy;
         sum1 += 0.25*((double) (vx + fx)*(double) (vx + fx)
                     + (double) (vy + fy)*(double) (vy + fy))
                 + (double) vz*(double) vz;
         ppart[j+2*nppmx+npoff] = fx;
         ppart[j+3*nppmx+npoff] = fy;
         ppart[j+npoff] = xx + fx*dt;
         ppart[j+nppmx+npoff] = yy + fy*dt;
         j += blockDim.x;
      }
   }
   sum1 = block_sum(sum1,sred);
   if ((k < mxyp1) && (threadIdx.x==0)) {
      ek[k] = RL(0.5)*sum1;
   }
   return;
}

/*--------------------------------------------------------------------*/
__global__ void gpu_es_driver(real_t fxy[], int nx, int nyp, int noff,
                              int nxv, real_t dlx, real_t dly, real_t e0,
                              real_t ak, real_t cwt, real_t swt,
                              real_t yc, real_t w0) {
/* adds e0*g(y)*sin(k x - omega0 t) to E_x at the grid points          */
/* i = 0..nx, j = 0..nyp (guard cells included), g = exp(-((y-yc)/w0)**2) */
/* (1 if w0 <= 0); cwt, swt = cos and sin of omega0 t                 */
   int n, i, j, ntot;
   real_t g, ph, y;
   ntot = (nx + 1)*(nyp + 1);
   n = threadIdx.x + blockDim.x*(blockIdx.x + gridDim.x*blockIdx.y);
   while (n < ntot) {
      j = n/(nx + 1);
      i = n - (nx + 1)*j;
      g = RL(1.0);
      if (w0 > RL(0.0)) {
         y = ((real_t) (noff + j)*dly - yc)/w0;
         g = exp(-y*y);
      }
      ph = ak*(real_t) i*dlx;
      fxy[3*(i + nxv*j)] += e0*g*(sin(ph)*cwt - cos(ph)*swt);
      n += blockDim.x*gridDim.x*gridDim.y;
   }
   return;
}

/*====================================================================*/
/* host functions, called from Fortran through iso_c_binding          */
/*====================================================================*/
static void tile_grid(int mxyp1, dim3 *g) {
   int m = (mxyp1 - 1)/maxgsx + 1;
   int n = mxyp1 < maxgsx ? mxyp1 : maxgsx;
   *g = dim3(n,m);
}

/*--------------------------------------------------------------------*/
extern "C" void cgpuppgbppush23l(real_t *ppart, real_t *fxy, real_t *bxy,
                                 int *kpic, int noff, int nyp, real_t qbm,
                                 real_t dt, real_t dtc, real_t ci,
                                 real_t *ek, int idimp, int nppmx, int nx,
                                 int ny, int mx, int my, int nxv,
                                 int nypmx, int mx1, int mxyp1,
                                 real_t dlx, real_t dly, int ipbc,
                                 int relativity) {
/* push particles, relativistic if relativity = 1; ek(mxyp1) receives */
/* the kinetic energy of each tile                                    */
   dim3 dimBlock(nblock_size);
   dim3 dimGrid;
   size_t ns;
   tile_grid(mxyp1,&dimGrid);
   ns = 6*(mx+1)*(my+1)*sizeof(real_t) + nblock_size*sizeof(double);
   if (relativity==1) {
      GPU_LAUNCH(gpuppgbppush23l<true>,dimGrid,dimBlock,ns)(ppart,fxy,
                 bxy,kpic,noff,nyp,qbm,dt,dtc,ci,ek,idimp,nppmx,nx,ny,
                 mx,my,nxv,nypmx,mx1,mxyp1,dlx,dly,ipbc);
   }
   else {
      GPU_LAUNCH(gpuppgbppush23l<false>,dimGrid,dimBlock,ns)(ppart,fxy,
                 bxy,kpic,noff,nyp,qbm,dt,dtc,ci,ek,idimp,nppmx,nx,ny,
                 mx,my,nxv,nypmx,mx1,mxyp1,dlx,dly,ipbc);
   }
   GPU_CHECK("gpuppgbppush23l");
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void cgpu2ppdeposit2l(real_t *ppart, real_t *cu, int *kpic,
                                 int noff, real_t qm, real_t dt,
                                 real_t ci, int nppmx, int idimp, int nx,
                                 int ny, int mx, int my, int nxv,
                                 int nypmx, int mx1, int mxyp1,
                                 real_t dlx, real_t dly, int ipbc,
                                 int mode) {
/* deposit: mode = 0 charge, 1 current, 2 relativistic current,       */
/* 3 Darwin momentum flux, 4 relativistic Darwin momentum flux.       */
/* Current deposits advance the positions by dt unless dt = 0.        */
   dim3 dimBlock(nblock_size);
   dim3 dimGrid;
   size_t ns;
   int nc = (mode==0) ? 1 : ((mode<=2) ? 3 : 4);
   tile_grid(mxyp1,&dimGrid);
   ns = nc*(mx+1)*(my+1)*sizeof(real_t);
#define DEPOSIT_ARGS ppart,cu,kpic,noff,qm,dt,ci,nppmx,idimp,nx,ny,mx,my, \
                     nxv,nypmx,mx1,mxyp1,dlx,dly,ipbc
   switch (mode) {
   case DEP_Q:
      GPU_LAUNCH(gpu2ppdeposit2l<DEP_Q>,dimGrid,dimBlock,ns)(DEPOSIT_ARGS);
      break;
   case DEP_J:
      GPU_LAUNCH(gpu2ppdeposit2l<DEP_J>,dimGrid,dimBlock,ns)(DEPOSIT_ARGS);
      break;
   case DEP_RJ:
      GPU_LAUNCH(gpu2ppdeposit2l<DEP_RJ>,dimGrid,dimBlock,ns)(DEPOSIT_ARGS);
      break;
   case DEP_MJ:
      GPU_LAUNCH(gpu2ppdeposit2l<DEP_MJ>,dimGrid,dimBlock,ns)(DEPOSIT_ARGS);
      break;
   case DEP_RMJ:
      GPU_LAUNCH(gpu2ppdeposit2l<DEP_RMJ>,dimGrid,dimBlock,ns)(DEPOSIT_ARGS);
      break;
   default:
      printf("cgpu2ppdeposit2l: unknown mode %d\n",mode);
      exit(1);
   }
#undef DEPOSIT_ARGS
   GPU_CHECK("gpu2ppdeposit2l");
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void cgpupppord2la(real_t *ppart, real_t *ppbuff,
                              real_t *sbufl, real_t *sbufr, int *kpic,
                              int *ncl, int *ihole, int *ncll, int *nclr,
                              int *nscr, int noff, int nyp, int idimp,
                              int nppmx, int nx, int ny, int mx, int my,
                              int mx1, int myp1, int npbmx, int ntmax,
                              int nbmax, real_t dlx, real_t dly,
                              int *irc) {
/* first part of the particle reordering: find particles leaving      */
/* tiles, buffer them, and fill the send buffers for the processors   */
/* below and above.  nscr = int scratch of 2*((mx1-1)/nblock_size+1)  */
   int mxyp1, nbl;
   size_t ns;
   dim3 dimBlock(nblock_size);
   dim3 dimGrid;
   mxyp1 = mx1*myp1;
   tile_grid(mxyp1,&dimGrid);
   ns = (nblock_size+9)*sizeof(int);
   GPU_LAUNCH(gpupppfnd2l,dimGrid,dimBlock,ns)(ppart,kpic,ncl,ihole,noff,
              nyp,idimp,nppmx,nx,ny,mx,my,mx1,myp1,ntmax,dlx,dly,irc);
   GPU_CHECK("gpupppfnd2l");
   ns = 9*sizeof(int);
   GPU_LAUNCH(gpupppmov2l,dimGrid,dimBlock,ns)(ppart,ppbuff,ncl,ihole,
              idimp,nppmx,mx1,myp1,npbmx,ntmax,irc);
   GPU_CHECK("gpupppmov2l");
   nbl = (mx1 - 1)/nblock_size + 1;
   dim3 dimGrids(nbl);
   ns = 2*nblock_size*sizeof(int);
   GPU_LAUNCH(nciscan2,dimGrids,dimBlock,ns)(ncl,ncll,nclr,nscr,mx1,myp1);
   GPU_CHECK("nciscan2");
   dim3 dimGridg(mx1);
   GPU_LAUNCH(gpupppbuf2l,dimGridg,dimBlock,0)(ppbuff,sbufl,sbufr,ncl,
              ncll,nclr,nscr,idimp,mx1,myp1,npbmx,nbmax,irc);
   GPU_CHECK("gpupppbuf2l");
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void cgpupppord2lb(real_t *ppart, real_t *ppbuff,
                              real_t *rbufl, real_t *rbufr, int *kpic,
                              int *ncl, int *ihole, int *mcll, int *mclr,
                              int idimp, int nppmx, int mx1, int myp1,
                              int npbmx, int ntmax, int nbmax,
                              int *irc) {
/* second part of the particle reordering: place incoming particles  */
   int mxyp1;
   size_t ns;
   dim3 dimBlock(nblock_size);
   dim3 dimGrid;
   mxyp1 = mx1*myp1;
   tile_grid(mxyp1,&dimGrid);
   ns = (nblock_size+18)*sizeof(int);
   GPU_LAUNCH(gpupppord2l,dimGrid,dimBlock,ns)(ppart,ppbuff,rbufl,rbufr,
              kpic,ncl,ihole,mcll,mclr,idimp,nppmx,mx1,myp1,npbmx,ntmax,
              nbmax,irc);
   GPU_CHECK("gpupppord2l");
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_ppart_copyin(const real_t *ppart, real_t *g_ppart,
                                 int idimp, int nppmx, int mxyp1) {
/* copy host ppart(idimp,nppmx,mxyp1) to device layout                */
/* g_ppart(nppmx,idimp,mxyp1)                                         */
   size_t n = (size_t) idimp*nppmx*mxyp1;
   real_t *t = (real_t *) malloc(n*sizeof(real_t));
   for (int k = 0; k < mxyp1; k++) {
      for (int j = 0; j < nppmx; j++) {
         for (int i = 0; i < idimp; i++) {
            t[j+(size_t)nppmx*(i+idimp*k)] = ppart[i+(size_t)idimp*(j+nppmx*k)];
         }
      }
   }
   gpu_memcpy_h2d(g_ppart,t,n*sizeof(real_t));
   free(t);
}

extern "C" void gpu_ppart_copyout(real_t *ppart, const real_t *g_ppart,
                                  int idimp, int nppmx, int mxyp1) {
/* copy device g_ppart(nppmx,idimp,mxyp1) to host ppart(idimp,nppmx,  */
/* mxyp1)                                                             */
   size_t n = (size_t) idimp*nppmx*mxyp1;
   real_t *t = (real_t *) malloc(n*sizeof(real_t));
   gpu_memcpy_d2h(t,g_ppart,n*sizeof(real_t));
   for (int k = 0; k < mxyp1; k++) {
      for (int j = 0; j < nppmx; j++) {
         for (int i = 0; i < idimp; i++) {
            ppart[i+(size_t)idimp*(j+nppmx*k)] = t[j+(size_t)nppmx*(i+idimp*k)];
         }
      }
   }
   free(t);
}

/*--------------------------------------------------------------------*/
extern "C" void cgpuppgppush2l(real_t *ppart, real_t *fxy, int *kpic,
                               int noff, int nyp, real_t qbm, real_t dt,
                               real_t *ek, int idimp, int nppmx, int nx,
                               int ny, int mx, int my, int nxv,
                               int nypmx, int mx1, int mxyp1,
                               real_t dlx, real_t dly) {
/* electrostatic push of upic-es; ek(mxyp1) receives the kinetic      */
/* energy of each tile                                                */
   dim3 dimBlock(nblock_size);
   dim3 dimGrid;
   size_t ns;
   tile_grid(mxyp1,&dimGrid);
   ns = 2*(mx+1)*(my+1)*sizeof(real_t) + nblock_size*sizeof(double);
   GPU_LAUNCH(gpuppgppush2l,dimGrid,dimBlock,ns)(ppart,fxy,kpic,noff,
              nyp,qbm,dt,ek,idimp,nppmx,nx,ny,mx,my,nxv,nypmx,mx1,
              mxyp1,dlx,dly);
   GPU_CHECK("gpuppgppush2l");
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void cgpu_es_driver(real_t *fxy, int nx, int nyp, int noff,
                               int nxv, real_t dlx, real_t dly,
                               real_t e0, real_t ak, real_t cwt,
                               real_t swt, real_t yc, real_t w0) {
/* driver field of upic-es, added to E_x on the device                */
   dim3 dimBlock(nblock_size);
   int nb = ((nx + 1)*(nyp + 1) - 1)/nblock_size + 1;
   if (nb > maxgsx) nb = maxgsx;
   dim3 dimGrid(nb);
   GPU_LAUNCH(gpu_es_driver,dimGrid,dimBlock,0)(fxy,nx,nyp,noff,nxv,
              dlx,dly,e0,ak,cwt,swt,yc,w0);
   GPU_CHECK("gpu_es_driver");
   return;
}
