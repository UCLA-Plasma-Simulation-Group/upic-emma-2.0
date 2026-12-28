/*---------------------------------------------------------------------
  gpucoll2.cu : binary Coulomb collisions for the UPIC-EMMA GPU library

  One block handles one tile, as in gpupush2.cu.  Call the collisions
  right after the tile sort (GPU_PORDER2L): every particle of a cell is
  then in the same tile, so no guard cells and no MPI are needed, and no
  two blocks touch the same particle.

  Method: Takizuka-Abe random pairs in a CELL (never across the tile),
  cumulative scattering angle of Nanbu, relativistic kinematics of Perez
  et al., Phys. Plasmas 19, 083104 (2012), unequal weights by rejection.

    <1 - cos chi> ~ s, with charges in e, masses in m_e, n0 = mean n_e:
    s = c0 (Z1 Z2/mu)**2 (n/n0) dt/g**3            non-relativistic
    s = c0 (Z1 Z2)**2 (n/n0) dt/(m1 g1 m2 g2)
          * gc ps/(m1 g1 + m2 g2) * (m1 g1s m2 g2s/ps**2 + 1)**2   (c = 1)
      ps, g1s, g2s: momentum and gammas in the frame of the c.m., gc its gamma
    c0 = lnL/(4 pi n0 L**3), L = unit of length (upic-es: dx, EM: c/wp)

  Everything is written in terms of d = 1 - cos chi: d is typically 1e-3
  to 1e-7, and 1 - cos(chi) or sqrt(1-cos**2) would lose it in single
  precision.  The change of momentum of a pair is computed once and
  applied with opposite signs, so momentum is conserved to round-off.

  kernels
  gpucellsort2l   list of the particles of each cell of a tile
  gpucollsame2l   collisions within one species
  gpucollinter2l  collisions between two species
  gpucollfix2l    electrons on ions at rest (immobile background)
  gpufvmom, gpufvhist   moments and histogram of |v - <v>|
  gpumomx         velocity moments along x (heat flux)

  Random numbers: Philox4x32-10 (Salmon et al. 2011), keyed on step and
  rank, counted by tile, cell and draw: no state is stored.
---------------------------------------------------------------------*/
#include "gpu_compat.h"
#include <stdint.h>

#define TWOPI 6.2831853071795864

/*--------------------------------------------------------------------*/
HD static inline void philox(uint32_t c[4], uint32_t k0, uint32_t k1) {
   for (int i = 0; i < 10; i++) {
      uint64_t p0 = (uint64_t) 0xD2511F53u*c[0];
      uint64_t p1 = (uint64_t) 0xCD9E8D57u*c[2];
      uint32_t a = (uint32_t)(p1 >> 32)^c[1]^k0;
      uint32_t b = (uint32_t)(p0 >> 32)^c[3]^k1;
      c[1] = (uint32_t) p1;
      c[3] = (uint32_t) p0;
      c[0] = a;
      c[2] = b;
      k0 += 0x9E3779B9u;
      k1 += 0xBB67AE85u;
   }
}

/* key and counter of one cell */
struct rng_t {
   uint32_t k0, k1, tile, cell, n;
};
HD static inline void rng_draw(rng_t *r, uint32_t c[4]) {
   c[0] = r->n++; c[1] = r->cell; c[2] = r->tile; c[3] = 0;
   philox(c,r->k0,r->k1);
}
/* uniform in (0,1] */
HD static inline real_t uni(uint32_t i) {
   return (real_t) (((double) i + 0.5)*2.3283064365386963e-10);
}

/*--------------------------------------------------------------------*/
HD static inline real_t coll_delta(real_t s, real_t u) {
/* 1 - cos(chi) for the isotropisation parameter s, u uniform in (0,1] */
/* distribution exp(A cos chi), with 1/A from the fit of Perez et al.  */
   real_t a, d;
   if (s < RL(0.1)) {
      d = -s*log(u);
   }
   else if (s < RL(6.0)) {
      if (s < RL(3.0)) {
         a = RL(1.0)/(RL(0.0056958) + s*(RL(0.9560202) + s*(RL(-0.508139)
           + s*(RL(0.47913906) + s*(RL(-0.12788975) + s*RL(0.02389567))))));
      }
      else {
         a = RL(3.0)*exp(-s);
      }
      d = exp(RL(-2.0)*a);
      d = -log(d + u*(RL(1.0) - d))/a;
   }
   else {
      d = RL(2.0)*u;
   }
   if (d > RL(2.0)) d = RL(2.0);
   if (d < RL(0.0)) d = RL(0.0);
   return d;
}

/*--------------------------------------------------------------------*/
HD static inline void coll_turn(const real_t g[3], real_t d, uint32_t iph,
                                real_t dg[3]) {
/* dg = change of the vector g turned by chi (d = 1 - cos chi), with     */
/* a random azimuth                                                     */
   real_t sn, ph, cp, sp, gp, gm;
   sn = sqrt(d*(RL(2.0) - d));
   ph = RL(TWOPI)*uni(iph);
   cp = sn*cos(ph);
   sp = sn*sin(ph);
   gp = sqrt(g[1]*g[1] + g[2]*g[2]);
   gm = sqrt(gp*gp + g[0]*g[0]);
   if (gp > RL(1.0e-6)*gm) {
      real_t a = RL(1.0)/gp;
      dg[0] = gp*cp - d*g[0];
      dg[1] = -(g[0]*g[1]*cp + gm*g[2]*sp)*a - d*g[1];
      dg[2] = -(g[0]*g[2]*cp - gm*g[1]*sp)*a - d*g[2];
   }
   else {
      dg[0] = -d*g[0];
      dg[1] = gm*cp;
      dg[2] = gm*sp;
   }
}

/*--------------------------------------------------------------------*/
template <bool REL>
HD static inline void coll_pair(real_t u1[3], real_t u2[3], real_t m1,
                                real_t m2, real_t cs, const uint32_t c[4],
                                bool do1, bool do2) {
/* collision of one pair.  u = velocity, or momentum/mass when REL     */
/* cs = c0 (Z1 Z2)**2 (n/n0) dt.  do1, do2: apply the result (weights)  */
   real_t dp[3];
   int i;
   if (!REL) {
      real_t g[3], g2, mu, s;
      g2 = RL(0.0);
      for (i = 0; i < 3; i++) { g[i] = u1[i] - u2[i]; g2 += g[i]*g[i]; }
      if (!(g2 > RL(0.0))) return;
      mu = m1*m2/(m1 + m2);
      s = cs/(mu*mu*g2*sqrt(g2));
      coll_turn(g,coll_delta(s,uni(c[0])),c[1],dp);
      for (i = 0; i < 3; i++) dp[i] *= mu;
   }
   else {
      real_t g1, g2, e1, e2, vc[3], vc2, gc, gf, vu1, vu2, ps[3], ps2;
      real_t g1s, g2s, s, q, vd;
/* e = m*gamma of each particle, vc = velocity of the pair's c.m.       */
      g1 = sqrt(RL(1.0) + u1[0]*u1[0] + u1[1]*u1[1] + u1[2]*u1[2]);
      g2 = sqrt(RL(1.0) + u2[0]*u2[0] + u2[1]*u2[1] + u2[2]*u2[2]);
      e1 = m1*g1; e2 = m2*g2;
      vc2 = vu1 = vu2 = RL(0.0);
      for (i = 0; i < 3; i++) {
         vc[i] = (m1*u1[i] + m2*u2[i])/(e1 + e2);
         vc2 += vc[i]*vc[i];
         vu1 += vc[i]*u1[i];
         vu2 += vc[i]*u2[i];
      }
      gc = RL(1.0)/sqrt(RL(1.0) - vc2);
      gf = gc*gc/(gc + RL(1.0));         /* (gc - 1)/vc**2              */
      g1s = gc*(g1 - vu1);
      g2s = gc*(g2 - vu2);
      ps2 = RL(0.0);
      for (i = 0; i < 3; i++) {
         ps[i] = m1*(u1[i] + vc[i]*(gf*vu1 - gc*g1));
         ps2 += ps[i]*ps[i];
      }
      if (!(ps2 > RL(0.0))) return;
      q = m1*g1s*m2*g2s/ps2 + RL(1.0);
      s = cs*gc*sqrt(ps2)*q*q/(e1*e2*(e1 + e2));
      coll_turn(ps,coll_delta(s,uni(c[0])),c[1],dp);
/* back to the lab: the energies in the c.m. frame do not change        */
      vd = gf*(vc[0]*dp[0] + vc[1]*dp[1] + vc[2]*dp[2]);
      for (i = 0; i < 3; i++) dp[i] += vd*vc[i];
   }
   if (do1) for (i = 0; i < 3; i++) u1[i] += dp[i]/m1;
   if (do2) for (i = 0; i < 3; i++) u2[i] -= dp[i]/m2;
}

/*--------------------------------------------------------------------*/
__global__ void gpucellsort2l(const real_t ppart[], const int kpic[],
                              int idx[], int cst[], int noff, int idimp,
                              int nppmx, int mx, int my, int mx1,
                              int mxyp1, real_t dlx, real_t dly) {
/* counting sort of the particles of tile k by cell.  On return         */
/* idx[nppmx*k + i], cst[l] <= i < cst[l+1], are the particles of cell   */
/* l = i_x + mx*i_y (cst at (mx*my+1)*k).  Particles do not move.        */
/* shared: 2*mx*my ints                                                 */
   int k, nc, noffp, moffp, nppp, npoff, j, l, i, ii, mm, m, kk, step;
   int *cnt, *scr, *a, *b, *t;
   SHMEM_DECL(int,shm);
   nc = mx*my;
   cnt = shm;
   scr = shm + nc;
   k = blockIdx.x + gridDim.x*blockIdx.y;
   for (l = threadIdx.x; l < nc; l += blockDim.x) cnt[l] = 0;
   __syncthreads();
   if (k >= mxyp1) return;
   kk = k/mx1;
   moffp = my*kk + noff;
   noffp = mx*(k - mx1*kk);
   nppp = kpic[k];
   npoff = idimp*nppmx*k;
#define CELL_OF(j) \
      ii = (int) floor(ppart[(j)+npoff]/dlx) - noffp; \
      mm = (int) floor(ppart[(j)+nppmx+npoff]/dly) - moffp; \
      ii = ii < 0 ? 0 : (ii > mx-1 ? mx-1 : ii); \
      mm = mm < 0 ? 0 : (mm > my-1 ? my-1 : mm); \
      l = ii + mx*mm
   for (j = threadIdx.x; j < nppp; j += blockDim.x) {
      CELL_OF(j);
      atomicAdd(&cnt[l],1);
   }
   __syncthreads();
/* exclusive prefix sum: shift, then pointer jumping between two buffers */
   for (l = threadIdx.x; l < nc; l += blockDim.x) scr[l] = l > 0 ? cnt[l-1] : 0;
   __syncthreads();
   a = scr; b = cnt;
   for (step = 1; step < nc; step <<= 1) {
      for (l = threadIdx.x; l < nc; l += blockDim.x) {
         b[l] = a[l] + (l >= step ? a[l-step] : 0);
      }
      __syncthreads();
      t = a; a = b; b = t;
   }
   m = (nc + 1)*k;
   for (l = threadIdx.x; l < nc; l += blockDim.x) cst[m+l] = a[l];
   if (threadIdx.x == 0) cst[m+nc] = nppp;
   __syncthreads();
   for (j = threadIdx.x; j < nppp; j += blockDim.x) {
      CELL_OF(j);
      i = atomicAdd(&a[l],1);
      idx[i+(long)nppmx*k] = j;
   }
#undef CELL_OF
}

/*--------------------------------------------------------------------*/
__device__ static void cell_shuffle(int *ix, int n, rng_t *r) {
/* random permutation of the n entries of ix (Fisher-Yates) */
   uint32_t c[4];
   int nl = 0;
   for (int i = n-1; i > 0; i--) {
      if (nl == 0) { rng_draw(r,c); nl = 4; }
      int m = (int) (((uint64_t) c[--nl]*(uint64_t) (i+1)) >> 32);
      int t = ix[i]; ix[i] = ix[m]; ix[m] = t;
   }
}

#define GETV(v,p,j,nm) { v[0] = p[(j)+2*nm]; v[1] = p[(j)+3*nm]; v[2] = p[(j)+4*nm]; }
#define PUTV(v,p,j,nm) { p[(j)+2*nm] = v[0]; p[(j)+3*nm] = v[1]; p[(j)+4*nm] = v[2]; }

/*--------------------------------------------------------------------*/
template <bool REL>
__global__ void gpucollsame2l(real_t ppart[], int idx[], const int cst[],
                              real_t cs, real_t am, int idimp, int nppmx,
                              int nc, int mxyp1, unsigned int k0,
                              unsigned int k1) {
/* collisions within one species, mass am.  cs = c0*Z**4*dt/(particles  */
/* per cell at the density n0 of this charge's real density unit)       */
   int k, l, n, i, m;
   k = blockIdx.x + gridDim.x*blockIdx.y;
   if (k >= mxyp1) return;
   real_t *p = &ppart[(long) idimp*nppmx*k];
   for (l = threadIdx.x; l < nc; l += blockDim.x) {
      m = cst[l+(nc+1)*k];
      n = cst[l+1+(nc+1)*k] - m;
      if (n < 2) continue;
      int *ix = &idx[m+(long)nppmx*k];
      rng_t r = {k0,k1,(uint32_t) k,(uint32_t) l,0};
      uint32_t c[4];
/* a particle has n-1 partners in its cell                               */
      real_t w = cs*(real_t) (n-1), a[3], b[3];
      cell_shuffle(ix,n,&r);
      i = 0;
      if (n & 1) {
/* three particles: pairs 01, 02, 12 with half the time each             */
         for (int q = 0; q < 3; q++) {
            int ia = ix[q == 2 ? 1 : 0], ib = ix[q == 0 ? 1 : 2];
            GETV(a,p,ia,nppmx); GETV(b,p,ib,nppmx);
            rng_draw(&r,c);
            coll_pair<REL>(a,b,am,am,RL(0.5)*w,c,true,true);
            PUTV(a,p,ia,nppmx); PUTV(b,p,ib,nppmx);
         }
         i = 3;
      }
      for (; i < n; i += 2) {
         int ia = ix[i], ib = ix[i+1];
         GETV(a,p,ia,nppmx); GETV(b,p,ib,nppmx);
         rng_draw(&r,c);
         coll_pair<REL>(a,b,am,am,w,c,true,true);
         PUTV(a,p,ia,nppmx); PUTV(b,p,ib,nppmx);
      }
   }
}

/*--------------------------------------------------------------------*/
template <bool REL>
__global__ void gpucollinter2l(real_t part1[], real_t part2[], int idx1[],
                               int idx2[], const int cst1[],
                               const int cst2[], real_t cs, real_t am1,
                               real_t am2, real_t w1, real_t w2, int idimp,
                               int nppmx1, int nppmx2, int nc, int mxyp1,
                               unsigned int k0, unsigned int k1) {
/* collisions between species 1 and 2 of masses am1, am2 and weights    */
/* w1, w2 (real particles per macro particle).  The longer list is used */
/* once, the shorter one is repeated.  Density in s: n1 n2/n12, with    */
/* n12 = sum of min(w1,w2) over the pairs.  With unequal weights the     */
/* heavier-weight particle takes the result with probability            */
/* wmin/w: momentum and energy are then conserved on average only.       */
   int k, l, n1, n2, i, m1, m2, np;
   real_t wmin, f, p1, p2;
   k = blockIdx.x + gridDim.x*blockIdx.y;
   if (k >= mxyp1) return;
   real_t *a1 = &part1[(long) idimp*nppmx1*k];
   real_t *a2 = &part2[(long) idimp*nppmx2*k];
   wmin = w1 < w2 ? w1 : w2;
   p1 = wmin/w1; p2 = wmin/w2;
   for (l = threadIdx.x; l < nc; l += blockDim.x) {
      m1 = cst1[l+(nc+1)*k]; n1 = cst1[l+1+(nc+1)*k] - m1;
      m2 = cst2[l+(nc+1)*k]; n2 = cst2[l+1+(nc+1)*k] - m2;
      if ((n1 < 1) || (n2 < 1)) continue;
      int *ix1 = &idx1[m1+(long)nppmx1*k];
      int *ix2 = &idx2[m2+(long)nppmx2*k];
      rng_t r = {k0,k1,(uint32_t) k,(uint32_t) l,0};
      uint32_t c[4];
      real_t a[3], b[3];
      cell_shuffle(ix1,n1,&r);
      cell_shuffle(ix2,n2,&r);
      np = n1 > n2 ? n1 : n2;
      f = cs*((real_t) n1*w1)*((real_t) n2*w2)/((real_t) np*wmin);
      for (i = 0; i < np; i++) {
         int ia = ix1[i % n1], ib = ix2[i % n2];
         GETV(a,a1,ia,nppmx1); GETV(b,a2,ib,nppmx2);
         rng_draw(&r,c);
         coll_pair<REL>(a,b,am1,am2,f,c,uni(c[2]) <= p1,uni(c[3]) <= p2);
         PUTV(a,a1,ia,nppmx1); PUTV(b,a2,ib,nppmx2);
      }
   }
}

/*--------------------------------------------------------------------*/
template <bool REL>
__global__ void gpucollfix2l(real_t ppart[], const int kpic[],
                             const real_t dni[], real_t cs, int idimp,
                             int nppmx, int mxyp1, unsigned int k0,
                             unsigned int k1) {
/* electrons on ions at rest, of infinite mass.  dni[k] = ion charge    */
/* density of the tile in units of n0.  No pairs, no cell list.          */
   int k, j, i;
   k = blockIdx.x + gridDim.x*blockIdx.y;
   if (k >= mxyp1) return;
   real_t *p = &ppart[(long) idimp*nppmx*k];
   real_t w = cs*dni[k];
   for (j = threadIdx.x; j < kpic[k]; j += blockDim.x) {
      real_t u[3], du[3], u2, s;
      uint32_t c[4];
      rng_t r = {k0,k1,(uint32_t) k,(uint32_t) j,0};
      GETV(u,p,j,nppmx);
      u2 = u[0]*u[0] + u[1]*u[1] + u[2]*u[2];
      if (!(u2 > RL(0.0))) continue;
      rng_draw(&r,c);
      s = w/(u2*sqrt(u2));
/* 1/(p**2 v) instead of 1/v**3                                          */
      if (REL) s *= sqrt(RL(1.0) + u2);
      coll_turn(u,coll_delta(s,uni(c[0])),c[1],du);
      for (i = 0; i < 3; i++) u[i] += du[i];
      PUTV(u,p,j,nppmx);
   }
}

/*--------------------------------------------------------------------*/
__global__ void gpufvmom(const real_t ppart[], const int kpic[],
                         double tmom[], double v0x, double v0y, double v0z,
                         int idimp, int nppmx, int mxyp1) {
/* per tile: sum of w(1:3), w(1:3)**2, w**4 with w = v - v0             */
/* shared: blockDim.x doubles                                           */
   int k, j, i;
   double s[7], w[3], w2;
   SHMEM_DECL(double,shm);
   k = blockIdx.x + gridDim.x*blockIdx.y;
   for (i = 0; i < 7; i++) s[i] = 0.0;
   if (k < mxyp1) {
      const real_t *p = &ppart[(long) idimp*nppmx*k];
      for (j = threadIdx.x; j < kpic[k]; j += blockDim.x) {
         w[0] = p[j+2*nppmx] - v0x;
         w[1] = p[j+3*nppmx] - v0y;
         w[2] = p[j+4*nppmx] - v0z;
         w2 = 0.0;
         for (i = 0; i < 3; i++) {
            s[i] += w[i]; s[3+i] += w[i]*w[i]; w2 += w[i]*w[i];
         }
         s[6] += w2*w2;
      }
   }
   for (i = 0; i < 7; i++) {
      w2 = block_sum(s[i],shm);
      if ((k < mxyp1) && (threadIdx.x == 0)) tmom[i+7*k] = w2;
   }
}

/*--------------------------------------------------------------------*/
__global__ void gpufvhist(const real_t ppart[], const int kpic[],
                          int hist[], real_t v0x, real_t v0y, real_t v0z,
                          real_t vmax, int nb, int idimp, int nppmx,
                          int mxyp1) {
/* counts of |v - v0| in nb equal bins of [0,vmax]; shared: nb ints      */
   int k, j, i;
   SHMEM_DECL(int,sh);
   k = blockIdx.x + gridDim.x*blockIdx.y;
   for (i = threadIdx.x; i < nb; i += blockDim.x) sh[i] = 0;
   __syncthreads();
   if (k >= mxyp1) return;
   const real_t *p = &ppart[(long) idimp*nppmx*k];
   for (j = threadIdx.x; j < kpic[k]; j += blockDim.x) {
      real_t x = p[j+2*nppmx] - v0x, y = p[j+3*nppmx] - v0y;
      real_t z = p[j+4*nppmx] - v0z;
      i = (int) (sqrt(x*x + y*y + z*z)/vmax*(real_t) nb);
      if ((i >= 0) && (i < nb)) atomicAdd(&sh[i],1);
   }
   __syncthreads();
   for (i = threadIdx.x; i < nb; i += blockDim.x) {
      if (sh[i] > 0) atomicAdd(&hist[i],sh[i]);
   }
}

/*--------------------------------------------------------------------*/
__global__ void gpumomx(const real_t ppart[], const int kpic[],
                        double cm[], int idimp, int nppmx, int mx, int mx1,
                        int mxyp1, real_t dlx, real_t ci) {
/* sums over the particles of each column of cells of a tile:            */
/* cm(1:8,i,k) = 1, vx, vy, vz, vx**2, vy**2, vz**2, vx*v**2              */
/* ci = 1/c > 0: ppart holds u = momentum/mass.  Then v = u/gamma, the    */
/* squares are u*v (n T for any T) and v**2 is 2(gamma-1)c**2, so that    */
/* half of the last sum is the flux of kinetic energy.                   */
/* shared: 8*mx doubles                                                 */
   int k, j, i, l, noffp;
   SHMEM_DECL(double,s);
   k = blockIdx.x + gridDim.x*blockIdx.y;
   for (i = threadIdx.x; i < 8*mx; i += blockDim.x) s[i] = 0.0;
   __syncthreads();
   if (k >= mxyp1) return;
   const real_t *p = &ppart[(long) idimp*nppmx*k];
   noffp = mx*(k % mx1);
   for (j = threadIdx.x; j < kpic[k]; j += blockDim.x) {
      double v[8];
      v[0] = 1.0;
      v[1] = p[j+2*nppmx]; v[2] = p[j+3*nppmx]; v[3] = p[j+4*nppmx];
      v[4] = v[1]*v[1]; v[5] = v[2]*v[2]; v[6] = v[3]*v[3];
      v[7] = v[4] + v[5] + v[6];
      if (ci > RL(0.0)) {
         double g = sqrt(1.0 + v[7]*(double) ci*(double) ci);
         v[7] *= 2.0/(1.0 + g);
         for (l = 1; l < 7; l++) v[l] /= g;
      }
      v[7] *= v[1];
      i = (int) floor(p[j]/dlx) - noffp;
      i = i < 0 ? 0 : (i > mx-1 ? mx-1 : i);
      for (l = 0; l < 8; l++) atomicAdd(&s[l+8*i],v[l]);
   }
   __syncthreads();
   for (i = threadIdx.x; i < 8*mx; i += blockDim.x) cm[i+(long)8*mx*k] = s[i];
}

/*====================================================================*/
/* host functions, called from Fortran (gpucoll2_c.f90)                 */
/*====================================================================*/
static dim3 coll_grid(int mxyp1) {
   int m = (mxyp1 - 1)/maxgsx + 1;
   int n = mxyp1 < maxgsx ? mxyp1 : maxgsx;
   return dim3(n,m);
}

extern "C" int cgpucoll_available() { return 1; }

extern "C" void cgpucellsort2l(real_t *ppart, int *kpic, int *idx, int *cst,
                               int noff, int idimp, int nppmx, int mx,
                               int my, int mx1, int mxyp1, real_t dlx,
                               real_t dly) {
   GPU_LAUNCH(gpucellsort2l,coll_grid(mxyp1),dim3(nblock_size),
              2*mx*my*sizeof(int))(ppart,kpic,idx,cst,noff,idimp,nppmx,
              mx,my,mx1,mxyp1,dlx,dly);
   GPU_CHECK("gpucellsort2l");
}

extern "C" void cgpucollsame2l(real_t *ppart, int *idx, int *cst, double cs,
                               real_t am, int idimp, int nppmx, int nc,
                               int mxyp1, int relativity, int k0, int k1) {
   dim3 g = coll_grid(mxyp1), b = dim3(nblock_size);
   if (relativity == 1)
      GPU_LAUNCH(gpucollsame2l<true>,g,b,0)(ppart,idx,cst,(real_t) cs,am,
                 idimp,nppmx,nc,mxyp1,(unsigned int) k0,(unsigned int) k1);
   else
      GPU_LAUNCH(gpucollsame2l<false>,g,b,0)(ppart,idx,cst,(real_t) cs,am,
                 idimp,nppmx,nc,mxyp1,(unsigned int) k0,(unsigned int) k1);
   GPU_CHECK("gpucollsame2l");
}

extern "C" void cgpucollinter2l(real_t *part1, real_t *part2, int *idx1,
                                int *idx2, int *cst1, int *cst2, double cs,
                                real_t am1, real_t am2, real_t w1,
                                real_t w2, int idimp, int nppmx1,
                                int nppmx2, int nc, int mxyp1,
                                int relativity, int k0, int k1) {
   dim3 g = coll_grid(mxyp1), b = dim3(nblock_size);
#define INTER_ARGS part1,part2,idx1,idx2,cst1,cst2,(real_t) cs,am1,am2,w1, \
                   w2,idimp,nppmx1,nppmx2,nc,mxyp1,(unsigned int) k0,      \
                   (unsigned int) k1
   if (relativity == 1)
      GPU_LAUNCH(gpucollinter2l<true>,g,b,0)(INTER_ARGS);
   else
      GPU_LAUNCH(gpucollinter2l<false>,g,b,0)(INTER_ARGS);
#undef INTER_ARGS
   GPU_CHECK("gpucollinter2l");
}

extern "C" void cgpucollfix2l(real_t *ppart, int *kpic, real_t *dni,
                              double cs, int idimp, int nppmx, int mxyp1,
                              int relativity, int k0, int k1) {
   dim3 g = coll_grid(mxyp1), b = dim3(nblock_size);
   if (relativity == 1)
      GPU_LAUNCH(gpucollfix2l<true>,g,b,0)(ppart,kpic,dni,(real_t) cs,idimp,
                 nppmx,mxyp1,(unsigned int) k0,(unsigned int) k1);
   else
      GPU_LAUNCH(gpucollfix2l<false>,g,b,0)(ppart,kpic,dni,(real_t) cs,idimp,
                 nppmx,mxyp1,(unsigned int) k0,(unsigned int) k1);
   GPU_CHECK("gpucollfix2l");
}

extern "C" void cgpufvmom(real_t *ppart, int *kpic, double *g_tmom,
                          const double *v0, double *mom, int idimp,
                          int nppmx, int mxyp1) {
/* mom(7) on the host: sums over the tiles of this rank                 */
   GPU_LAUNCH(gpufvmom,coll_grid(mxyp1),dim3(nblock_size),
              nblock_size*sizeof(double))(ppart,kpic,g_tmom,v0[0],v0[1],
              v0[2],idimp,nppmx,mxyp1);
   GPU_CHECK("gpufvmom");
   double *t = (double *) malloc(7*mxyp1*sizeof(double));
   gpu_memcpy_d2h(t,g_tmom,7*mxyp1*sizeof(double));
   for (int i = 0; i < 7; i++) {
      mom[i] = 0.0;
      for (int k = 0; k < mxyp1; k++) mom[i] += t[i+7*k];
   }
   free(t);
}

extern "C" void cgpumomx(real_t *ppart, int *kpic, double *g_cm, double *xm,
                         int nxm, int idimp, int nppmx, int nx, int mx,
                         int mx1, int mxyp1, real_t dlx, real_t ci) {
/* xm(8,nxm) on the host: sums of this rank in nxm bins of nx/nxm cells  */
   size_t n = (size_t) 8*mx*mxyp1;
   GPU_LAUNCH(gpumomx,coll_grid(mxyp1),dim3(nblock_size),
              8*mx*sizeof(double))(ppart,kpic,g_cm,idimp,nppmx,mx,mx1,
              mxyp1,dlx,ci);
   GPU_CHECK("gpumomx");
   double *t = (double *) malloc(n*sizeof(double));
   gpu_memcpy_d2h(t,g_cm,n*sizeof(double));
   for (int i = 0; i < 8*nxm; i++) xm[i] = 0.0;
   for (int k = 0; k < mxyp1; k++) for (int i = 0; i < mx; i++) {
      int ic = i + mx*(k % mx1);
      if (ic >= nx) continue;
      int ib = (int) ((long) ic*nxm/nx);
      for (int l = 0; l < 8; l++) xm[l+8*ib] += t[l+8*(i+(size_t)mx*k)];
   }
   free(t);
}

extern "C" void cgpufvhist(real_t *ppart, int *kpic, int *g_hist,
                           const double *v0, double vmax, int nb, int idimp,
                           int nppmx, int mxyp1) {
/* g_hist(nb) must be zero on entry                                     */
   GPU_LAUNCH(gpufvhist,coll_grid(mxyp1),dim3(nblock_size),nb*sizeof(int))
              (ppart,kpic,g_hist,(real_t) v0[0],(real_t) v0[1],
              (real_t) v0[2],(real_t) vmax,nb,idimp,nppmx,mxyp1);
   GPU_CHECK("gpufvhist");
}
