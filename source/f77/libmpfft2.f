!> @file libmpfft2.f
!> @brief Parallel 2D real-to-complex FFTs (Fortran 77).
!> @details Table setup and MPI/OpenMP real-to-complex FFTs for scalar, 2-, 3- and n-component arrays.
!> Data are distributed in y in real space and in x (kx) in Fourier space; the wrappers call the
!> x and y transforms and the transpose.  Each routine keeps its original comment block (algorithm, equations and the meaning of every argument) at the start of its body; it is shown on the routine's source page.

!-----------------------------------------------------------------------
! Fortran Library for performing Fast Fourier Transforms
! 2D MPI/OpenMP PIC Code:
! WPFFT2RINIT calculates tables needed by 2d FFTs
! WPPFFT2RM wrapper function for scalar 2d real/complex FFT
! WPPFFT2RM2 wrapper function for 2 component vector 2d real/complex FFT
! WPPFFT2RM3 wrapper function for 3 component vector 2d real/complex FFT
! WPPFFT2RMN wrapper function for n component vector 2d real/complex FFT
! The x and y parts they call (PPFFT2RM*XX, PPFFT2RM*XY) are in
! libmpfft2x.f (built-in butterflies) or source/c/fftw2.c (FFTW); the
! makefile option FFT selects one.
! written by Viktor K. Decyk, UCLA
! copyright 2016, regents of the university of california
! update: january 20, 2016
!-----------------------------------------------------------------------
!> @brief Calculates tables needed by a two dimensional real to complex fast
!> fourier transform and its inverse
!>
!> @param[out] mixup array of bit reversed addresses
!> @param[out] sct sine/cosine table
!> @param[in] indx exponent which determines length in x direction, where
!>        nx=2**indx, ny=2**indy
!> @param[in] indy exponent which determines length in y direction, where
!>        nx=2**indx, ny=2**indy
!> @param[in] nxhyd first dimension of mixup, must be \>= max(nx/2, ny)
!> @param[in] nxyhd one half of maximum of (nx,ny)
!>
!> @author Viktor k. decyk, ucla
      subroutine WPFFT2RINIT(mixup,sct,indx,indy,nxhyd,nxyhd)
! this subroutine calculates tables needed by a two dimensional
! real to complex fast fourier transform and its inverse.
! input: indx, indy, nxhyd, nxyhd
! output: mixup, sct
! mixup = array of bit reversed addresses
! sct = sine/cosine table
! indx/indy = exponent which determines length in x/y direction,
! where nx=2**indx, ny=2**indy
! nxhyd = maximum of (nx/2,ny)
! nxyhd = one half of maximum of (nx,ny)
! written by viktor k. decyk, ucla
      implicit none
      integer indx, indy, nxhyd, nxyhd
      integer mixup
      complex sct
      dimension mixup(nxhyd), sct(nxyhd)
! local data
      integer indx1, indx1y, nx, ny, nxy, nxhy, nxyh
      integer j, k, lb, ll, jb, it
      real dnxy, arg
      indx1 = indx - 1
      indx1y = max0(indx1,indy)
      nx = 2**indx
      ny = 2**indy
      nxy = max0(nx,ny)
      nxhy = 2**indx1y
! bit-reverse index table: mixup(j) = 1 + reversed bits of (j - 1)
      do 20 j = 1, nxhy
      lb = j - 1
      ll = 0
      do 10 k = 1, indx1y
      jb = lb/2
      it = lb - 2*jb
      lb = jb
      ll = 2*ll + it
   10 continue
      mixup(j) = ll + 1
   20 continue
! sine/cosine table for the angles 2*n*pi/nxy
      nxyh = nxy/2
      dnxy = 6.28318530717959/real(nxy)
      do 30 j = 1, nxyh
      arg = dnxy*real(j - 1)
      sct(j) = cmplx(cos(arg),-sin(arg))
   30 continue
      return
      end
!-----------------------------------------------------------------------
!> @brief Wrapper function for parallel real to complex fft parallelized with
!> OpenMP
!>
!> @param f field array (see the routine description for its layout)
!> @param g second field array (see the routine description)
!> @param bs complex scratch buffer used by the transpose
!> @param br complex scratch buffer used by the transpose
!> @param isign transform direction: -1 = real space to Fourier space, +1 =
!>        Fourier space to real space
!> @param ntpose transpose flag: 0 = return the data in the original layout, 1 =
!>        leave the result transposed
!> @param mixup array of bit reversed addresses
!> @param sct sine/cosine table
!> @param ttp accumulated time spent in the transpose
!> @param indx exponent which determines length in x direction, where nx=2**indx,
!>        ny=2**indy
!> @param indy exponent which determines length in y direction, where nx=2**indx,
!>        ny=2**indy
!> @param kstrt starting data block number, i.e. MPI rank + 1
!> @param nvp number of MPI processes
!> @param nxvh first dimension of f, must be \>= nx/2
!> @param nyv first dimension of Fourier-space field arrays, must be \>= ny
!> @param kxp number of complex grid points in x in each Fourier-space partition,
!>        (nx/2 - 1)/nvp + 1
!> @param kyp number of grid points in y in each uniform field partition, (ny -
!>        1)/nvp + 1
!> @param kypd second dimension of f, must be \>= kyp
!> @param nxhyd first dimension of mixup, must be \>= max(nx/2, ny)
!> @param nxyhd one half of maximum of (nx,ny)
      subroutine WPPFFT2RM(f,g,bs,br,isign,ntpose,mixup,sct,ttp,indx,   &
     &indy,kstrt,nvp,nxvh,nyv,kxp,kyp,kypd,nxhyd,nxyhd)
! wrapper function for parallel real to complex fft
! parallelized with OpenMP
      implicit none
      integer isign, ntpose, indx, indy, kstrt, nvp, nxvh, nyv, kxp, kyp
      integer kypd, nxhyd, nxyhd, mixup
      real ttp
      complex f, g, bs, br, sct
      dimension f(nxvh,kypd), g(nyv,kxp)
      dimension bs(kxp,kyp), br(kxp,kyp)
      dimension mixup(nxhyd), sct(nxyhd)
! local data
      integer nxh, ny, kxpi, kypi, ks, kxpp, kypp
      real tf
      double precision dtime
      data kxpi, kypi /1,1/
! calculate range of indices
      nxh = 2**(indx - 1)
      ny = 2**indy
      ks = kstrt - 1
      kxpp = min(kxp,max(0,nxh-kxp*ks))
      kypp = min(kyp,max(0,ny-kyp*ks))
! inverse fourier transform
      if (isign.lt.0) then
! perform x fft
         call PPFFT2RMXX(f,isign,mixup,sct,indx,indy,kstrt,kypi,kypp,   &
     &nxvh,kypd,nxhyd,nxyhd)
! transpose f array to g
         call PWTIMERA(-1,ttp,dtime)
         call PPTPOSE(f,g,bs,br,nxh,ny,kxp,kyp,kstrt,nvp,nxvh,nyv,kxp,  &
     &kypd)
         call PWTIMERA(1,ttp,dtime)
! perform y fft
         call PPFFT2RMXY(g,isign,mixup,sct,indx,indy,kstrt,kxpi,kxpp,nyv&
     &,kxp,nxhyd,nxyhd)
! transpose g array to f
         if (ntpose.eq.0) then
            call PWTIMERA(-1,tf,dtime)
            call PPTPOSE(g,f,br,bs,ny,nxh,kyp,kxp,kstrt,nvp,nyv,nxvh,   &
     &kypd,kxp)
            call PWTIMERA(1,tf,dtime)
         endif
! forward fourier transform
      else if (isign.gt.0) then
! transpose f array to g
         if (ntpose.eq.0) then
            call PWTIMERA(-1,tf,dtime)
            call PPTPOSE(f,g,bs,br,nxh,ny,kxp,kyp,kstrt,nvp,nxvh,nyv,kxp&
     &,kypd)
            call PWTIMERA(1,tf,dtime)
         endif
! perform y fft
         call PPFFT2RMXY(g,isign,mixup,sct,indx,indy,kstrt,kxpi,kxpp,nyv&
     &,kxp,nxhyd,nxyhd)
! transpose g array to f
         call PWTIMERA(-1,ttp,dtime)
         call PPTPOSE(g,f,br,bs,ny,nxh,kyp,kxp,kstrt,nvp,nyv,nxvh,kypd, &
     &kxp)
         call PWTIMERA(1,ttp,dtime)
! perform x fft
         call PPFFT2RMXX(f,isign,mixup,sct,indx,indy,kstrt,kypi,kypp,   &
     &nxvh,kypd,nxhyd,nxyhd)
      endif
      if (ntpose.eq.0) ttp = ttp + tf
      return
      end
!-----------------------------------------------------------------------
!> @brief Wrapper function for 2 component parallel real to complex fft
!> parallelized with OpenMP
!>
!> @param f field array (see the routine description for its layout)
!> @param g second field array (see the routine description)
!> @param bs complex scratch buffer used by the transpose
!> @param br complex scratch buffer used by the transpose
!> @param isign transform direction: -1 = real space to Fourier space, +1 =
!>        Fourier space to real space
!> @param ntpose transpose flag: 0 = return the data in the original layout, 1 =
!>        leave the result transposed
!> @param mixup array of bit reversed addresses
!> @param sct sine/cosine table
!> @param ttp accumulated time spent in the transpose
!> @param indx exponent which determines length in x direction, where nx=2**indx,
!>        ny=2**indy
!> @param indy exponent which determines length in y direction, where nx=2**indx,
!>        ny=2**indy
!> @param kstrt starting data block number, i.e. MPI rank + 1
!> @param nvp number of MPI processes
!> @param nxvh first dimension of f, must be \>= nx/2
!> @param nyv first dimension of Fourier-space field arrays, must be \>= ny
!> @param kxp number of complex grid points in x in each Fourier-space partition,
!>        (nx/2 - 1)/nvp + 1
!> @param kyp number of grid points in y in each uniform field partition, (ny -
!>        1)/nvp + 1
!> @param kypd second dimension of f, must be \>= kyp
!> @param nxhyd first dimension of mixup, must be \>= max(nx/2, ny)
!> @param nxyhd one half of maximum of (nx,ny)
      subroutine WPPFFT2RM2(f,g,bs,br,isign,ntpose,mixup,sct,ttp,indx,  &
     &indy,kstrt,nvp,nxvh,nyv,kxp,kyp,kypd,nxhyd,nxyhd)
! wrapper function for 2 component parallel real to complex fft
! parallelized with OpenMP
      implicit none
      integer isign, ntpose, indx, indy, kstrt, nvp, nxvh, nyv, kxp, kyp
      integer kypd, nxhyd, nxyhd, mixup
      real ttp
      complex f, g, bs, br, sct
      dimension f(2,nxvh,kypd), g(2,nyv,kxp)
      dimension bs(2,kxp,kyp), br(2,kxp,kyp)
      dimension mixup(nxhyd), sct(nxyhd)
! local data
      integer nxh, ny, kxpi, kypi, ks, kxpp, kypp
      real tf
      double precision dtime
      data kxpi, kypi /1,1/
! calculate range of indices
      nxh = 2**(indx - 1)
      ny = 2**indy
      ks = kstrt - 1
      kxpp = min(kxp,max(0,nxh-kxp*ks))
      kypp = min(kyp,max(0,ny-kyp*ks))
! inverse fourier transform
      if (isign.lt.0) then
! perform x fft
         call PPFFT2RM2XX(f,isign,mixup,sct,indx,indy,kstrt,kypi,kypp,  &
     &nxvh,kypd,nxhyd,nxyhd)
! transpose f array to g
         call PWTIMERA(-1,ttp,dtime)
         call PPNTPOSE(f,g,bs,br,nxh,ny,kxp,kyp,kstrt,nvp,2,nxvh,nyv,kxp&
     &,kypd)
         call PWTIMERA(1,ttp,dtime)
! perform y fft
         call PPFFT2RM2XY(g,isign,mixup,sct,indx,indy,kstrt,kxpi,kxpp,  &
     &nyv,kxp,nxhyd,nxyhd)
! transpose g array to f
         if (ntpose.eq.0) then
            call PWTIMERA(-1,tf,dtime)
            call PPNTPOSE(g,f,br,bs,ny,nxh,kyp,kxp,kstrt,nvp,2,nyv,nxvh,&
     &kypd,kxp)
            call PWTIMERA(1,tf,dtime)
         endif
! forward fourier transform
      else if (isign.gt.0) then
! transpose f array to g
         if (ntpose.eq.0) then
            call PWTIMERA(-1,tf,dtime)
            call PPNTPOSE(f,g,bs,br,nxh,ny,kxp,kyp,kstrt,nvp,2,nxvh,nyv,&
     &kxp,kypd)
            call PWTIMERA(1,tf,dtime)
         endif
! perform y fft
         call PPFFT2RM2XY(g,isign,mixup,sct,indx,indy,kstrt,kxpi,kxpp,  &
     &nyv,kxp,nxhyd,nxyhd)
! transpose g array to f
         call PWTIMERA(-1,ttp,dtime)
         call PPNTPOSE(g,f,br,bs,ny,nxh,kyp,kxp,kstrt,nvp,2,nyv,nxvh,   &
     &kypd,kxp)
         call PWTIMERA(1,ttp,dtime)
! perform x fft
         call PPFFT2RM2XX(f,isign,mixup,sct,indx,indy,kstrt,kypi,kypp,  &
     &nxvh,kypd,nxhyd,nxyhd)
      endif
      if (ntpose.eq.0) ttp = ttp + tf
      return
      end
!-----------------------------------------------------------------------
!> @brief Wrapper function for 3 component parallel real to complex fft
!> parallelized with OpenMP
!>
!> @param f field array (see the routine description for its layout)
!> @param g second field array (see the routine description)
!> @param bs complex scratch buffer used by the transpose
!> @param br complex scratch buffer used by the transpose
!> @param isign transform direction: -1 = real space to Fourier space, +1 =
!>        Fourier space to real space
!> @param ntpose transpose flag: 0 = return the data in the original layout, 1 =
!>        leave the result transposed
!> @param mixup array of bit reversed addresses
!> @param sct sine/cosine table
!> @param ttp accumulated time spent in the transpose
!> @param indx exponent which determines length in x direction, where nx=2**indx,
!>        ny=2**indy
!> @param indy exponent which determines length in y direction, where nx=2**indx,
!>        ny=2**indy
!> @param kstrt starting data block number, i.e. MPI rank + 1
!> @param nvp number of MPI processes
!> @param nxvh first dimension of f, must be \>= nx/2
!> @param nyv first dimension of Fourier-space field arrays, must be \>= ny
!> @param kxp number of complex grid points in x in each Fourier-space partition,
!>        (nx/2 - 1)/nvp + 1
!> @param kyp number of grid points in y in each uniform field partition, (ny -
!>        1)/nvp + 1
!> @param kypd second dimension of f, must be \>= kyp
!> @param nxhyd first dimension of mixup, must be \>= max(nx/2, ny)
!> @param nxyhd one half of maximum of (nx,ny)
      subroutine WPPFFT2RM3(f,g,bs,br,isign,ntpose,mixup,sct,ttp,indx,  &
     &indy,kstrt,nvp,nxvh,nyv,kxp,kyp,kypd,nxhyd,nxyhd)
! wrapper function for 3 component parallel real to complex fft
! parallelized with OpenMP
      implicit none
      integer isign, ntpose, indx, indy, kstrt, nvp, nxvh, nyv, kxp, kyp
      integer kypd, nxhyd, nxyhd, mixup
      real ttp
      complex f, g, bs, br, sct
      dimension f(3,nxvh,kypd), g(3,nyv,kxp)
      dimension bs(3,kxp,kyp), br(3,kxp,kyp)
      dimension mixup(nxhyd), sct(nxyhd)
! local data
      integer nxh, ny, kxpi, kypi, ks, kxpp, kypp
      real tf
      double precision dtime
      data kxpi, kypi /1,1/
! calculate range of indices
      nxh = 2**(indx - 1)
      ny = 2**indy
      ks = kstrt - 1
      kxpp = min(kxp,max(0,nxh-kxp*ks))
      kypp = min(kyp,max(0,ny-kyp*ks))
! inverse fourier transform
      if (isign.lt.0) then
! perform x fft
         call PPFFT2RM3XX(f,isign,mixup,sct,indx,indy,kstrt,kypi,kypp,  &
     &nxvh,kypd,nxhyd,nxyhd)
! transpose f array to g
         call PWTIMERA(-1,ttp,dtime)
         call PPNTPOSE(f,g,bs,br,nxh,ny,kxp,kyp,kstrt,nvp,3,nxvh,nyv,kxp&
     &,kypd)
         call PWTIMERA(1,ttp,dtime)
! perform y fft
         call PPFFT2RM3XY(g,isign,mixup,sct,indx,indy,kstrt,kxpi,kxpp,  &
     &nyv,kxp,nxhyd,nxyhd)
! transpose g array to f
         if (ntpose.eq.0) then
            call PWTIMERA(-1,tf,dtime)
            call PPNTPOSE(g,f,br,bs,ny,nxh,kyp,kxp,kstrt,nvp,3,nyv,nxvh,&
     &kypd,kxp)
            call PWTIMERA(1,tf,dtime)
         endif
! forward fourier transform
      else if (isign.gt.0) then
! transpose f array to g
         if (ntpose.eq.0) then
            call PWTIMERA(-1,tf,dtime)
            call PPNTPOSE(f,g,bs,br,nxh,ny,kxp,kyp,kstrt,nvp,3,nxvh,nyv,&
     &kxp,kypd)
            call PWTIMERA(1,tf,dtime)
         endif
! perform y fft
         call PPFFT2RM3XY(g,isign,mixup,sct,indx,indy,kstrt,kxpi,kxpp,  &
     &nyv,kxp,nxhyd,nxyhd)
! transpose g array to f
         call PWTIMERA(-1,ttp,dtime)
         call PPNTPOSE(g,f,br,bs,ny,nxh,kyp,kxp,kstrt,nvp,3,nyv,nxvh,   &
     &kypd,kxp)
         call PWTIMERA(1,ttp,dtime)
! perform x fft
         call PPFFT2RM3XX(f,isign,mixup,sct,indx,indy,kstrt,kypi,kypp,  &
     &nxvh,kypd,nxhyd,nxyhd)
      endif
      if (ntpose.eq.0) ttp = ttp + tf
      return
      end
!-----------------------------------------------------------------------
!> @brief Wrapper function for n component parallel real to complex fft
!> parallelized with OpenMP
!>
!> @param f field array (see the routine description for its layout)
!> @param g second field array (see the routine description)
!> @param bs complex scratch buffer used by the transpose
!> @param br complex scratch buffer used by the transpose
!> @param ss complex scratch array for the n-component transform
!> @param isign transform direction: -1 = real space to Fourier space, +1 =
!>        Fourier space to real space
!> @param ntpose transpose flag: 0 = return the data in the original layout, 1 =
!>        leave the result transposed
!> @param mixup array of bit reversed addresses
!> @param sct sine/cosine table
!> @param ttp accumulated time spent in the transpose
!> @param indx exponent which determines length in x direction, where nx=2**indx,
!>        ny=2**indy
!> @param indy exponent which determines length in y direction, where nx=2**indx,
!>        ny=2**indy
!> @param kstrt starting data block number, i.e. MPI rank + 1
!> @param nvp number of MPI processes
!> @param nxvh first dimension of f, must be \>= nx/2
!> @param nyv first dimension of Fourier-space field arrays, must be \>= ny
!> @param kxp number of complex grid points in x in each Fourier-space partition,
!>        (nx/2 - 1)/nvp + 1
!> @param kyp number of grid points in y in each uniform field partition, (ny -
!>        1)/nvp + 1
!> @param kypd second dimension of f, must be \>= kyp
!> @param ndim number of vector components (leading dimension of the field
!>        arrays)
!> @param nxhyd first dimension of mixup, must be \>= max(nx/2, ny)
!> @param nxyhd one half of maximum of (nx,ny)
      subroutine WPPFFT2RMN(f,g,bs,br,ss,isign,ntpose,mixup,sct,ttp,indx&
     &,indy,kstrt,nvp,nxvh,nyv,kxp,kyp,kypd,ndim,nxhyd,nxyhd)
! wrapper function for n component parallel real to complex fft
! parallelized with OpenMP
      implicit none
      integer isign, ntpose, indx, indy, kstrt, nvp, nxvh, nyv, kxp, kyp
      integer kypd, ndim, nxhyd, nxyhd, mixup
      real ttp
      complex f, g, bs, br, ss, sct
      dimension f(ndim,nxvh,kypd), g(ndim,nyv,kxp)
      dimension bs(ndim,kxp,kyp), br(ndim,kxp,kyp)
      dimension ss(ndim*nxvh,kypd)
      dimension mixup(nxhyd), sct(nxyhd)
! local data
      integer nxh, ny, kxpi, kypi, ks, kxpp, kypp
      real tf
      double precision dtime
      data kxpi, kypi /1,1/
! calculate range of indices
      nxh = 2**(indx - 1)
      ny = 2**indy
      ks = kstrt - 1
      kxpp = min(kxp,max(0,nxh-kxp*ks))
      kypp = min(kyp,max(0,ny-kyp*ks))
! inverse fourier transform
      if (isign.lt.0) then
! perform x fft
         call PPFFT2RMNXX(f,ss,isign,mixup,sct,indx,indy,kstrt,kypi,kypp&
     &,nxvh,kypd,ndim,nxhyd,nxyhd)
! transpose f array to g
         call PWTIMERA(-1,ttp,dtime)
         call PPNTPOSE(f,g,bs,br,nxh,ny,kxp,kyp,kstrt,nvp,ndim,nxvh,nyv,&
     &kxp,kypd)
         call PWTIMERA(1,ttp,dtime)
! perform y fft
         call PPFFT2RMNXY(g,isign,mixup,sct,indx,indy,kstrt,kxpi,kxpp,  &
     &nyv,kxp,ndim,nxhyd,nxyhd)
! transpose g array to f
         if (ntpose.eq.0) then
            call PWTIMERA(-1,tf,dtime)
            call PPNTPOSE(g,f,br,bs,ny,nxh,kyp,kxp,kstrt,nvp,ndim,nyv,  &
     &nxvh,kypd,kxp)
            call PWTIMERA(1,tf,dtime)
         endif
! forward fourier transform
      else if (isign.gt.0) then
! transpose f array to g
         if (ntpose.eq.0) then
            call PWTIMERA(-1,tf,dtime)
            call PPNTPOSE(f,g,bs,br,nxh,ny,kxp,kyp,kstrt,nvp,ndim,nxvh, &
     &nyv,kxp,kypd)
            call PWTIMERA(1,tf,dtime)
         endif
! perform y fft
         call PPFFT2RMNXY(g,isign,mixup,sct,indx,indy,kstrt,kxpi,kxpp,  &
     &nyv,kxp,ndim,nxhyd,nxyhd)
! transpose g array to f
         call PWTIMERA(-1,ttp,dtime)
         call PPNTPOSE(g,f,br,bs,ny,nxh,kyp,kxp,kstrt,nvp,ndim,nyv,nxvh,&
     &kypd,kxp)
         call PWTIMERA(1,ttp,dtime)
! perform x fft
         call PPFFT2RMNXX(f,ss,isign,mixup,sct,indx,indy,kstrt,kypi,kypp&
     &,nxvh,kypd,ndim,nxhyd,nxyhd)
      endif
      if (ntpose.eq.0) ttp = ttp + tf
      return
      end
