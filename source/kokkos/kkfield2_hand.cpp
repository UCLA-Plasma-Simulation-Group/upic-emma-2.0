/* kkfield2_hand.cpp : Kokkos translation of source/cuda/gpufield2_hand.cu, routine for
   routine: every kernel and every extern "C" function of the CUDA file
   is here with the same name, arguments and algorithm.
   CUDA -> Kokkos mapping: see kkdefs.h.  The comment below is the
   one of the CUDA file. */
/*---------------------------------------------------------------------
  gpufield2_hand.cu : hand-written field kernels of the UPIC-EMMA GPU
  branch, included at the end of kkfield2.cpp
---------------------------------------------------------------------*/

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpu_mpfilter2(const kk_team &team, char *kk_shm,
   cplx cu[], int ndim, real_t filter_k,
                              const real_t kx[], const real_t ky[],
                              int nx, int ny, int kstrt, int nyv,
                              int kxp) {
/* low-pass filter of a fourier space array cu(ndim,nyv,kxp):          */
/* f = exp(-(kx/(filter_k*kx_max))**8 - (ky/(filter_k*ky_max))**8),    */
/* port of mpfilter2 / mpfilter2s (source/f90/modmpfield2.f90)          */
#define CU(i,k,j) cu[((i)-1)+ndim*(((k)-1)+nyv*((j)-1))]
#define KX(i) kx[(i)-1]
#define KY(i) ky[(i)-1]
   int nxh, nyh, ny2, joff, kxps, j, k, k1, i;
   real_t kcx, kcy, fxn, fx, fyk, t;
   nxh = nx/2;
   nyh = max(1,ny/2);
   ny2 = ny + 2;
   joff = kxp*(kstrt - 1);
   kxps = min(kxp,max(0,nxh-joff));
   kcx = filter_k*KX(nxh+1);
   kcy = filter_k*KY(nyh+1);
   t = KX(nxh+1)/kcx; t = t*t; t = t*t;
   fxn = exp(-(t*t));
   j = team.league_rank() + 1;
   if (j <= kxps) {
      if ((j+joff) > 1) {
         t = KX(j+joff)/kcx; t = t*t; t = t*t;
         fx = exp(-(t*t));
         for (k = 1 + team.team_rank(); k <= nyh+1; k += team.team_size()) {
            t = KY(k)/kcy; t = t*t; t = t*t;
            fyk = fx*exp(-(t*t));
            for (i = 1; i <= ndim; i++) CU(i,k,j) = fyk*CU(i,k,j);
            if ((k > 1) && (k <= nyh)) {
               k1 = ny2 - k;
               for (i = 1; i <= ndim; i++) CU(i,k1,j) = fyk*CU(i,k1,j);
            }
         }
      }
      else {
/* column kx = 0 with kx = nx/2 packed in */
         for (k = 2 + team.team_rank(); k <= nyh; k += team.team_size()) {
            k1 = ny2 - k;
            t = KY(k)/kcy; t = t*t; t = t*t;
            fyk = exp(-(t*t));
            for (i = 1; i <= ndim; i++) CU(i,k,j) = fyk*CU(i,k,j);
            for (i = 1; i <= ndim; i++) CU(i,k1,j) = fxn*fyk*CU(i,k1,j);
         }
         if (team.team_rank() == 0) {
            for (i = 1; i <= ndim; i++)
               CU(i,1,j) = cmplx(real(CU(i,1,j)),fxn*aimag(CU(i,1,j)));
            if (ny > 1) {
               t = KY(nyh+1)/kcy; t = t*t; t = t*t;
               fyk = exp(-(t*t));
               for (i = 1; i <= ndim; i++)
                  CU(i,nyh+1,j) = cmplx(fyk*real(CU(i,nyh+1,j)),
                                        fxn*fyk*aimag(CU(i,nyh+1,j)));
            }
         }
      }
   }
#undef CU
#undef KX
#undef KY
}

extern "C" void cgpu_mpfilter2(cplx *cu, int ndim, real_t filter_k,
                               real_t *kx, real_t *ky, int nx, int ny,
                               int kstrt, int nyv, int kxp) {
/* ndim = 3 for the current (mpfilter2), 1 for the charge (mpfilter2s) */
   if (filter_k <= RL(0.0)) return;
   int nb = kxp > 1 ? kxp : 1;
   kk_launch("gpu_mpfilter2",dim3(nb),dim3(nblock_size),0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpu_mpfilter2(team,kk_shm,cu,ndim,filter_k,kx,ky,nx,ny,kstrt,nyv,kxp);
   });
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpu_ppbaddext2(const kk_team &team, char *kk_shm,
   real_t bxy[], int nyp, real_t omx,
                               real_t omy, real_t omz, int nx, int nxe) {
/* adds a constant external magnetic field, port of PPBADDEXT2 */
   long n = team.team_rank() + (long) team.team_size()*team.league_rank();
   long nt = (long) nx*nyp;
   while (n < nt) {
      int j = n % nx;
      int k = n/nx;
      long m = 3*(j + (long) nxe*k);
      bxy[m] += omx;
      bxy[m+1] += omy;
      bxy[m+2] += omz;
      n += (long) team.team_size()*team.league_size();
   }
}

extern "C" void cgpu_ppbaddext2(real_t *bxy, int nyp, real_t omx,
                                real_t omy, real_t omz, int nx, int nxe,
                                int nypmx) {
   long n = (long) nx*nyp;
   long nb = (n - 1)/nblock_size + 1;
   if (nb > 65535) nb = 65535;
   if (n <= 0) return;
   kk_launch("gpu_ppbaddext2",dim3(nb),dim3(nblock_size),0,
      KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpu_ppbaddext2(team,kk_shm,bxy,nyp,omx,omy,omz,nx,nxe);
   });
}
