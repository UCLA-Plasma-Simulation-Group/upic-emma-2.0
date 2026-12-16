!> @file libmpfft2x.f
!> @brief Built-in 1D FFT stages of the parallel 2D real-to-complex FFT (Fortran 77).
!> @details The x and y parts (PPFFT2RM*XX, PPFFT2RM*XY) called by the
!> wrappers in libmpfft2.f, done with Decyk's radix-2 butterflies.  The
!> FFTW build replaces this file with source/c/fftw2.c, which has the same
!> routines, data layout and normalization (makefile option FFT=builtin
!> selects this file, FFT=fftw the C one).

!-----------------------------------------------------------------------
! Fortran Library for performing Fast Fourier Transforms
! 2D MPI/OpenMP PIC Code (moved here from libmpfft2.f):
! WPFFT2RINIT calculates tables needed by 2d FFTs
! LOG2EXACT gives the exponent of a power of two, or stops
! PPFFT2RMXX performs x part of scalar 2d real/complex FFT
! PPFFT2RMXY performs y part of scalar 2d real/complex FFT
! PPFFT2RM2XX performs x part of 2 component vector 2d real/complex FFT
! PPFFT2RM2XY performs y part of 2 component vector 2d real/complex FFT
! PPFFT2RM3XX performs x part of 3 component vector 2d real/complex FFT
! PPFFT2RM3XY performs y part of 3 component vector 2d real/complex FFT
! PPFFT2RMNXX performs x part of n component vector 2d real/complex FFT
! PPFFT2RMNXY performs y part of n component vector 2d real/complex FFT
! MPPSWAPC2N swaps components for multiple ffts
! written by Viktor K. Decyk, UCLA
! copyright 2016, regents of the university of california
! update: january 20, 2016
!-----------------------------------------------------------------------
!> @brief Calculates tables needed by a two dimensional real to complex fast
!> fourier transform and its inverse
!>
!> @param[out] mixup array of bit reversed addresses
!> @param[out] sct sine/cosine table
!> @param[in] nxi number of grid points in x, nx (a power of two)
!> @param[in] nyi number of grid points in y, ny (a power of two)
!> @param[in] nxhyd first dimension of mixup, must be \>= max(nx/2, ny)
!> @param[in] nxyhd one half of maximum of (nx,ny)
!>
!> @author Viktor k. decyk, ucla
      subroutine WPFFT2RINIT(mixup,sct,nxi,nyi,nxhyd,nxyhd)
! this subroutine calculates tables needed by a two dimensional
! real to complex fast fourier transform and its inverse.
! input: nxi, nyi, nxhyd, nxyhd
! output: mixup, sct
! mixup = array of bit reversed addresses
! sct = sine/cosine table
! nxi/nyi = length in x/y direction, nx and ny (powers of two)
! nxhyd = maximum of (nx/2,ny)
! nxyhd = one half of maximum of (nx,ny)
! written by viktor k. decyk, ucla
      implicit none
      integer nxi, nyi, nxhyd, nxyhd
      integer mixup
      complex sct
      dimension mixup(nxhyd), sct(nxyhd)
! local data
      integer indx, indy, indx1, indx1y, nx, ny, nxy, nxhy, nxyh
      integer LOG2EXACT
      integer j, k, lb, ll, jb, it
      real dnxy, arg
      indx = LOG2EXACT(nxi,'nx')
      indy = LOG2EXACT(nyi,'ny')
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
!> @brief Exponent k of n = 2**k; stops with a message when n is not a
!> power of two of at least 2, which the built-in FFT needs (build with
!> FFT=fftw for other even sizes).
!> @param[in] n length of the transform
!> @param[in] name name of the length, for the message
      function LOG2EXACT(n,name)
      implicit none
      integer LOG2EXACT, n
      character*(*) name
      integer k
      k = 0
   10 if (2**(k+1).le.n) then
         k = k + 1
         go to 10
      endif
      if ((n.lt.2).or.(2**k.ne.n)) then
         write (*,*) 'built-in FFT: ', name, ' = ', n,                  &
     &   ' is not a power of two; build with FFT=fftw for other sizes'
         stop 1
      endif
      LOG2EXACT = k
      return
      end
!-----------------------------------------------------------------------
!> @brief Performs the x part of a two dimensional real to complex fast fourier
!> transform and its inverse, for a subset of y, using complex arithmetic, with
!> OpenMP, for data which is distributed in blocks
!>
!> @param[in,out] f field array (see the routine description for its layout)
!> @param[in] isign transform direction: -1 = real space to Fourier space, +1 =
!>        Fourier space to real space
!> @param[in] mixup array of bit reversed addresses
!> @param[in] sct sine/cosine table
!> @param nxi number of grid points in x, nx (a power of two)
!> @param nyi number of grid points in y, ny (a power of two)
!> @param[in] kstrt starting data block number
!> @param[in] kypi initial y index used
!> @param[in] kypp number of y indices used
!> @param[in] nxvh first dimension of f
!> @param[in] kypd second dimension of f
!> @param[in] nxhyd first dimension of mixup, must be \>= max(nx/2, ny)
!> @param[in] nxyhd one half of maximum of (nx,ny)
!>
!> @author Viktor k. decyk, ucla
      subroutine PPFFT2RMXX(f,isign,mixup,sct,nxi,nyi,kstrt,kypi,kypp,  &
     &nxvh,kypd,nxhyd,nxyhd)
! this subroutine performs the x part of a two dimensional real to
! complex fast fourier transform and its inverse, for a subset of y,
! using complex arithmetic, with OpenMP,
! for data which is distributed in blocks
! for isign = (-1,1), input: all, output: f
! for isign = -1, approximate flop count: N*(5*log2(N) + 10)/nvp
! for isign = 1,  approximate flop count: N*(5*log2(N) + 8)/nvp
! where N = (nx/2)*ny, and nvp = number of procs
! nxi/nyi = length in x/y direction, nx and ny (powers of two)
! if isign = -1, an inverse fourier transform is performed
! f(n,m) = (1/nx*ny)*sum(f(j,k)*exp(-sqrt(-1)*2pi*n*j/nx)
! if isign = 1, a forward fourier transform is performed
! f(j,k) = sum(f(n,m)*exp(sqrt(-1)*2pi*n*j/nx)
! kstrt = starting data block number
! kypi = initial y index used
! kypp = number of y indices used
! nxvh = first dimension of f
! kypd = second dimension of f
! mixup = array of bit reversed addresses
! sct = sine/cosine table
! nxhyd = maximum of (nx/2,ny)
! nxyhd = one half of maximum of (nx,ny)
! the real data is stored in a complex array of length nx/2, ny
! with the odd/even x points stored in the real/imaginary parts.
! in complex notation, fourier coefficients are stored as follows:
! f(j,k) = mode j-1,kk-1, where kk = k + kyp*(kstrt - 1)
! 1 <= j <= nx/2 and 1 <= kk <= ny, except for
! f(1,k) = mode nx/2,kk-1, where ny/2+2 <= kk <= ny, and
! imaginary part of f(1,1) = real part of mode nx/2,0 on mode kstrt=0
! imaginary part of f(1,1) = real part of mode nx/2,ny/2
! on mode kstrt=(ny/2)/kyp
! written by viktor k. decyk, ucla
! parallel, RISC optimized version
      implicit none
      integer isign, nxi, nyi, kstrt, nxvh, kypi, kypp, kypd
      integer nxhyd, nxyhd, mixup
      complex f, sct
      dimension f(nxvh,kypd)
      dimension mixup(nxhyd), sct(nxyhd)
! local data
      integer LOG2EXACT
      integer indx, indy, indx1, indx1y, nx, nxh, nxhh, nxh2, ny
      integer nxy, nxhy, kypt, j, k, nrx
      integer i, m, ns, ns2, km, kmr, k1, k2, j1, j2, nrxb
      real ani
      complex s, t, t1
      indx = LOG2EXACT(nxi,'nx')
      indy = LOG2EXACT(nyi,'ny')
      indx1 = indx - 1
      indx1y = max0(indx1,indy)
      nx = 2**indx
      nxh = nx/2
      nxhh = nx/4
      nxh2 = nxh + 2
      ny = 2**indy
      nxy = max0(nx,ny)
      nxhy = 2**indx1y
      kypt = kypi + kypp - 1
      if (kstrt.gt.ny) return
      if (isign.gt.0) go to 70
! inverse fourier transform
      ani = 0.5/(real(nx)*real(ny))
      nrxb = nxhy/nxh
      nrx = nxy/nxh
!$OMP PARALLEL DO
!$OMP& PRIVATE(i,j,k,m,ns,ns2,km,kmr,k1,k2,j1,j2,s,t,t1)
      do 60 i = kypi, kypt
! bit-reverse array elements in x
      do 10 j = 1, nxh
      j1 = (mixup(j) - 1)/nrxb + 1
      if (j.lt.j1) then
         t = f(j1,i)
         f(j1,i) = f(j,i)
         f(j,i) = t
      endif
   10 continue
! then transform in x
      do 40 m = 1, indx1
      ns = 2**(m - 1)
      ns2 = ns + ns
      km = nxhh/ns
      kmr = km*nrx
      do 30 k = 1, km
      k1 = ns2*(k - 1)
      k2 = k1 + ns
      do 20 j = 1, ns
      j1 = j + k1
      j2 = j + k2
      s = sct(1+kmr*(j-1))
      t = s*f(j2,i)
      f(j2,i) = f(j1,i) - t
      f(j1,i) = f(j1,i) + t
   20 continue
   30 continue
   40 continue
! unscramble coefficients and normalize
      kmr = nxy/nx
      do 50 j = 2, nxhh
      t1 = cmplx(aimag(sct(1+kmr*(j-1))),-real(sct(1+kmr*(j-1))))
      t = conjg(f(nxh2-j,i))
      s = f(j,i) + t
      t = (f(j,i) - t)*t1
      f(j,i) = ani*(s + t)
      f(nxh2-j,i) = ani*conjg(s - t)
   50 continue
      f(1,i) = 2.0*ani*cmplx(real(f(1,i)) + aimag(f(1,i)),              &
     &                       real(f(1,i)) - aimag(f(1,i)))
      if (nxhh.gt.0) f(nxhh+1,i) = 2.0*ani*conjg(f(nxhh+1,i))
   60 continue
!$OMP END PARALLEL DO
      return
! forward fourier transform
   70 nrxb = nxhy/nxh
      nrx = nxy/nxh
! (was nxhy/nxh, which gave wrong sines when nx > ny; nothing in the
! code used the scalar inverse, test_fft found it)
!$OMP PARALLEL DO
!$OMP& PRIVATE(i,j,k,m,ns,ns2,km,kmr,k1,k2,j1,j2,s,t,t1)
      do 130 i = kypi, kypt
! scramble coefficients
      kmr = nxy/nx
      do 80 j = 2, nxhh
      t1 = cmplx(aimag(sct(1+kmr*(j-1))),real(sct(1+kmr*(j-1))))
      t = conjg(f(nxh2-j,i))
      s = f(j,i) + t
      t = (f(j,i) - t)*t1
      f(j,i) = s + t
      f(nxh2-j,i) = conjg(s - t)
   80 continue
      f(1,i) = cmplx(real(f(1,i)) + aimag(f(1,i)),                      &
     &               real(f(1,i)) - aimag(f(1,i)))
      if (nxhh.gt.0) f(nxhh+1,i) = 2.0*conjg(f(nxhh+1,i))
! bit-reverse array elements in x
      do 90 j = 1, nxh
      j1 = (mixup(j) - 1)/nrxb + 1
      if (j.lt.j1) then
         t = f(j1,i)
         f(j1,i) = f(j,i)
         f(j,i) = t
      endif
   90 continue
! then transform in x
      do 120 m = 1, indx1
      ns = 2**(m - 1)
      ns2 = ns + ns
      km = nxhh/ns
      kmr = km*nrx
      do 110 k = 1, km
      k1 = ns2*(k - 1)
      k2 = k1 + ns
      do 100 j = 1, ns
      j1 = j + k1
      j2 = j + k2
      s = conjg(sct(1+kmr*(j-1)))
      t = s*f(j2,i)
      f(j2,i) = f(j1,i) - t
      f(j1,i) = f(j1,i) + t
  100 continue
  110 continue
  120 continue
  130 continue
!$OMP END PARALLEL DO
      return
      end
!-----------------------------------------------------------------------
!> @brief Performs the y part of a two dimensional real to complex fast fourier
!> transform and its inverse, for a subset of x, using complex arithmetic, with
!> OpenMP, for data which is distributed in blocks
!>
!> @param[in,out] g second field array (see the routine description)
!> @param[in] isign transform direction: -1 = real space to Fourier space, +1 =
!>        Fourier space to real space
!> @param[in] mixup array of bit reversed addresses
!> @param[in] sct sine/cosine table
!> @param nxi number of grid points in x, nx (a power of two)
!> @param nyi number of grid points in y, ny (a power of two)
!> @param[in] kstrt starting data block number
!> @param[in] kxpi initial x index used
!> @param[in] kxpp number of x indices used
!> @param[in] nyv first dimension of g
!> @param[in] kxp number of x indices per block; number of data values per block
!>        in x
!> @param[in] nxhyd first dimension of mixup, must be \>= max(nx/2, ny)
!> @param[in] nxyhd one half of maximum of (nx,ny)
!>
!> @author Viktor k. decyk, ucla
      subroutine PPFFT2RMXY(g,isign,mixup,sct,nxi,nyi,kstrt,kxpi,kxpp,  &
     &nyv,kxp,nxhyd,nxyhd)
! this subroutine performs the y part of a two dimensional real to
! complex fast fourier transform and its inverse, for a subset of x,
! using complex arithmetic, with OpenMP,
! for data which is distributed in blocks
! for isign = (-1,1), input: all, output: g
! for isign = -1, approximate flop count: N*(5*log2(N) + 10)/nvp
! for isign = 1,  approximate flop count: N*(5*log2(N) + 8)/nvp
! where N = (nx/2)*ny, and nvp = number of procs
! nxi/nyi = length in x/y direction, nx and ny (powers of two)
! if isign = -1, an inverse fourier transform is performed
! g(m,n) = sum(g(k,j)*exp(-sqrt(-1)*2pi*m*k/ny))
! if isign = 1, a forward fourier transform is performed
! g(k,j) = sum(g(m,n)*exp(sqrt(-1)*2pi*m*k/ny))
! kstrt = starting data block number
! kxp = number of x indices per block
! kxpi = initial x index used
! kxpp = number of x indices used
! nyv = first dimension of g
! kxp = number of data values per block in x
! mixup = array of bit reversed addresses
! sct = sine/cosine table
! nxhyd = maximum of (nx/2,ny)
! nxyhd = one half of maximum of (nx,ny)
! the real data is stored in a complex array of length nx/2, ny
! with the odd/even x points stored in the real/imaginary parts.
! in complex notation, fourier coefficients are stored as follows:
! g(k,j) = mode jj-1,k-1, where jj = j + kxp*(kstrt - 1)
! 1 <= jj <= nx/2 and 1 <= k <= ny, except for
! g(k,1) = mode nx/2,k-1, where ny/2+2 <= k <= ny, and
! imaginary part of g(1,1) = real part of mode nx/2,0 and
! imaginary part of g(ny/2+1,1) = real part of mode nx/2,ny/2
! on node kstrt=0
! written by viktor k. decyk, ucla
! parallel, RISC optimized version
      implicit none
      integer isign, nxi, nyi, kstrt, kxpi, kxpp, nyv, kxp
      integer nxhyd, nxyhd, mixup
      complex g, sct
      dimension g(nyv,kxp)
      dimension mixup(nxhyd), sct(nxyhd)
! local data
      integer LOG2EXACT
      integer indx, indy, indx1, indx1y, nx, nxh, ny, nyh, ny2
      integer nxy, nxhy, ks, kxpt, j, k, nry
      integer i, m, ns, ns2, km, kmr, k1, k2, j1, j2, nryb
      complex s, t
      indx = LOG2EXACT(nxi,'nx')
      indy = LOG2EXACT(nyi,'ny')
      indx1 = indx - 1
      indx1y = max0(indx1,indy)
      nx = 2**indx
      nxh = nx/2
      ny = 2**indy
      nyh = ny/2
      ny2 = ny + 2
      nxy = max0(nx,ny)
      nxhy = 2**indx1y
      ks = kstrt - 1
      kxpt = kxpi + kxpp - 1
      if (kstrt.gt.nxh) return
      if (isign.gt.0) go to 70
! inverse fourier transform
      nryb = nxhy/ny
      nry = nxy/ny
!$OMP PARALLEL DO
!$OMP& PRIVATE(i,j,k,m,ns,ns2,km,kmr,k1,k2,j1,j2,s,t)
      do 50 i = kxpi, kxpt
! bit-reverse array elements in y
      do 10 k = 1, ny
      k1 = (mixup(k) - 1)/nryb + 1
      if (k.lt.k1) then
         t = g(k1,i)
         g(k1,i) = g(k,i)
         g(k,i) = t
      endif
   10 continue
! then transform in y
      do 40 m = 1, indy
      ns = 2**(m - 1)
      ns2 = ns + ns
      km = nyh/ns
      kmr = km*nry
      do 30 k = 1, km
      k1 = ns2*(k - 1)
      k2 = k1 + ns
      do 20 j = 1, ns
      j1 = j + k1
      j2 = j + k2
      s = sct(1+kmr*(j-1))
      t = s*g(j2,i)
      g(j2,i) = g(j1,i) - t
      g(j1,i) = g(j1,i) + t
   20 continue
   30 continue
   40 continue
   50 continue
!$OMP END PARALLEL DO
! unscramble modes kx = 0, nx/2
      if ((ks.eq.0).and.(kxpi.eq.1)) then
         do 60 k = 2, nyh
         s = g(ny2-k,1)
         g(ny2-k,1) = 0.5*cmplx(aimag(g(k,1) + s),real(g(k,1) - s))
         g(k,1) = 0.5*cmplx(real(g(k,1) + s),aimag(g(k,1) - s))
   60    continue
      endif
      return
! forward fourier transform
   70 nryb = nxhy/ny
      nry = nxy/ny
! scramble modes kx = 0, nx/2
      if ((ks.eq.0).and.(kxpi.eq.1)) then
         do 80 k = 2, nyh
         s = cmplx(aimag(g(ny2-k,1)),real(g(ny2-k,1)))
         g(ny2-k,1) = conjg(g(k,1) - s)
         g(k,1) = g(k,1) + s
   80    continue
      endif
!$OMP PARALLEL DO
!$OMP& PRIVATE(i,j,k,m,ns,ns2,km,kmr,k1,k2,j1,j2,s,t)
      do 130 i = kxpi, kxpt
! bit-reverse array elements in y
      do 90 k = 1, ny
      k1 = (mixup(k) - 1)/nryb + 1
      if (k.lt.k1) then
         t = g(k1,i)
         g(k1,i) = g(k,i)
         g(k,i) = t
      endif
   90 continue
! then transform in y
      do 120 m = 1, indy
      ns = 2**(m - 1)
      ns2 = ns + ns
      km = nyh/ns
      kmr = km*nry
      do 110 k = 1, km
      k1 = ns2*(k - 1)
      k2 = k1 + ns
      do 100 j = 1, ns
      j1 = j + k1
      j2 = j + k2
      s = conjg(sct(1+kmr*(j-1)))
      t = s*g(j2,i)
      g(j2,i) = g(j1,i) - t
      g(j1,i) = g(j1,i) + t
  100 continue
  110 continue
  120 continue
  130 continue
!$OMP END PARALLEL DO
      return
      end
!-----------------------------------------------------------------------
!> @brief Performs the x part of 2 two dimensional real to complex fast fourier
!> transforms and their inverses, for a subset of y, using complex arithmetic,
!> with OpenMP, for data which is distributed in blocks
!>
!> @param[in,out] f field array (see the routine description for its layout)
!> @param[in] isign transform direction: -1 = real space to Fourier space, +1 =
!>        Fourier space to real space
!> @param[in] mixup array of bit reversed addresses
!> @param[in] sct sine/cosine table
!> @param nxi number of grid points in x, nx (a power of two)
!> @param nyi number of grid points in y, ny (a power of two)
!> @param[in] kstrt starting data block number
!> @param[in] kypi initial y index used
!> @param[in] kypp number of y indices used
!> @param[in] nxvh first dimension of f
!> @param[in] kypd second dimension of f
!> @param[in] nxhyd first dimension of mixup, must be \>= max(nx/2, ny)
!> @param[in] nxyhd one half of maximum of (nx,ny)
!>
!> @author Viktor k. decyk, ucla
      subroutine PPFFT2RM2XX(f,isign,mixup,sct,nxi,nyi,kstrt,kypi,kypp  &
     &,nxvh,kypd,nxhyd,nxyhd)
! this subroutine performs the x part of 2 two dimensional real to
! complex fast fourier transforms and their inverses, for a subset of y,
! using complex arithmetic, with OpenMP,
! for data which is distributed in blocks
! for isign = (-1,1), input: all, output: f
! for isign = -1, approximate flop count: N*(5*log2(N) + 10)/nvp
! for isign = 1,  approximate flop count: N*(5*log2(N) + 8)/nvp
! where N = (nx/2)*ny, and nvp = number of procs
! nxi/nyi = length in x/y direction, nx and ny (powers of two)
! if isign = -1, an inverse fourier transform is performed
! f(1:2,n,m) = (1/nx*ny)*sum(f(1:2,j,k)*exp(-sqrt(-1)*2pi*n*j/nx)
! if isign = 1, a forward fourier transform is performed
! f(1:2,j,k) = sum(f(1:2,n,m)*exp(sqrt(-1)*2pi*n*j/nx)*
! kstrt = starting data block number
! kypi = initial y index used
! kypp = number of y indices used
! nxvh = first dimension of f
! kypd = second dimension of f
! mixup = array of bit reversed addresses
! sct = sine/cosine table
! nxhyd = maximum of (nx/2,ny)
! nxyhd = one half of maximum of (nx,ny)
! the real data is stored in a complex array of length nx/2, ny
! with the odd/even x points stored in the real/imaginary parts.
! in complex notation, fourier coefficients are stored as follows:
! f(1:2,j,k) = mode j-1,kk-1, where kk = k + kyp*(kstrt - 1)
! 1 <= j <= nx/2 and 1 <= kk <= ny, except for
! f(1:2,1,k) = mode nx/2,kk-1, where ny/2+2 <= kk <= ny, and
! imaginary part of f(1:2,1,1) = real part of mode nx/2,0
! on mode kstrt=0
! imaginary part of f(1:2,1,1) = real part of mode nx/2,ny/2
! on mode kstrt=(ny/2)/kyp
! written by viktor k. decyk, ucla
! parallel, RISC optimized version
      implicit none
      integer isign, nxi, nyi, kstrt, nxvh, kypi, kypp, kypd
      integer nxhyd, nxyhd, mixup
      complex f, sct
      dimension f(2,nxvh,kypd)
      dimension mixup(nxhyd), sct(nxyhd)
! local data
      integer LOG2EXACT
      integer indx, indy, indx1, indx1y, nx, nxh, nxhh, nxh2, ny
      integer nxy, nxhy, kypt, j, k, nrx
      integer i, m, ns, ns2, km, kmr, k1, k2, j1, j2, nrxb
      real ani, at1
      complex s, t, t1, t2
      indx = LOG2EXACT(nxi,'nx')
      indy = LOG2EXACT(nyi,'ny')
      indx1 = indx - 1
      indx1y = max0(indx1,indy)
      nx = 2**indx
      nxh = nx/2
      nxhh = nx/4
      nxh2 = nxh + 2
      ny = 2**indy
      nxy = max0(nx,ny)
      nxhy = 2**indx1y
      kypt = kypi + kypp - 1
      if (kstrt.gt.ny) return
      if (isign.gt.0) go to 100
! inverse fourier transform
      ani = 0.5/(real(nx)*real(ny))
      nrxb = nxhy/nxh
      nrx = nxy/nxh
!$OMP PARALLEL DO
!$OMP& PRIVATE(i,j,k,m,ns,ns2,km,kmr,k1,k2,j1,j2,at1,s,t,t1,t2)
      do 90 i = kypi, kypt
! swap complex components
      do 10 j = 1, nxh
      at1 = aimag(f(1,j,i))
      f(1,j,i) = cmplx(real(f(1,j,i)),real(f(2,j,i)))
      f(2,j,i) = cmplx(at1,aimag(f(2,j,i)))
   10 continue
! bit-reverse array elements in x
      do 20 j = 1, nxh
      j1 = (mixup(j) - 1)/nrxb + 1
      if (j.lt.j1) then
         t1 = f(1,j1,i)
         t2 = f(2,j1,i)
         f(1,j1,i) = f(1,j,i)
         f(2,j1,i) = f(2,j,i)
         f(1,j,i) = t1
         f(2,j,i) = t2
      endif
   20 continue
! then transform in x
      do 50 m = 1, indx1
      ns = 2**(m - 1)
      ns2 = ns + ns
      km = nxhh/ns
      kmr = km*nrx
      do 40 k = 1, km
      k1 = ns2*(k - 1)
      k2 = k1 + ns
      do 30 j = 1, ns
      j1 = j + k1
      j2 = j + k2
      s = sct(1+kmr*(j-1))
      t1 = s*f(1,j2,i)
      t2 = s*f(2,j2,i)
      f(1,j2,i) = f(1,j1,i) - t1
      f(2,j2,i) = f(2,j1,i) - t2
      f(1,j1,i) = f(1,j1,i) + t1
      f(2,j1,i) = f(2,j1,i) + t2
   30 continue
   40 continue
   50 continue
! unscramble coefficients and normalize
      kmr = nxy/nx
      do 70 j = 2, nxhh
      t1 = cmplx(aimag(sct(1+kmr*(j-1))),-real(sct(1+kmr*(j-1))))
      do 60 k = 1, 2
      t = conjg(f(k,nxh2-j,i))
      s = f(k,j,i) + t
      t = (f(k,j,i) - t)*t1
      f(k,j,i) = ani*(s + t)
      f(k,nxh2-j,i) = ani*conjg(s - t)
   60 continue
   70 continue
      do 80 k = 1, 2
      f(k,1,i) = 2.0*ani*cmplx(real(f(k,1,i)) + aimag(f(k,1,i)),        &
     &                         real(f(k,1,i)) - aimag(f(k,1,i)))
      if (nxhh.gt.0) f(k,nxhh+1,i) = 2.0*ani*conjg(f(k,nxhh+1,i))
   80 continue
   90 continue
!$OMP END PARALLEL DO
      return
! forward fourier transform
  100 nrxb = nxhy/nxh
      nrx = nxy/nxh
!$OMP PARALLEL DO
!$OMP& PRIVATE(i,j,k,m,ns,ns2,km,kmr,k1,k2,j1,j2,at1,s,t,t1,t2)
      do 190 i = kypi, kypt
! scramble coefficients
      kmr = nxy/nx
      do 120 j = 2, nxhh
      t1 = cmplx(aimag(sct(1+kmr*(j-1))),real(sct(1+kmr*(j-1))))
      do 110 k = 1, 2
      t = conjg(f(k,nxh2-j,i))
      s = f(k,j,i) + t
      t = (f(k,j,i) - t)*t1
      f(k,j,i) = s + t
      f(k,nxh2-j,i) = conjg(s - t)
  110 continue
  120 continue
      do 130 k = 1, 2
      f(k,1,i) = cmplx(real(f(k,1,i)) + aimag(f(k,1,i)),                &
     &                 real(f(k,1,i)) - aimag(f(k,1,i)))
      if (nxhh.gt.0) f(k,nxhh+1,i) = 2.0*conjg(f(k,nxhh+1,i))
  130 continue
! bit-reverse array elements in x
      do 140 j = 1, nxh
      j1 = (mixup(j) - 1)/nrxb + 1
      if (j.lt.j1) then
         t1 = f(1,j1,i)
         t2 = f(2,j1,i)
         f(1,j1,i) = f(1,j,i)
         f(2,j1,i) = f(2,j,i)
         f(1,j,i) = t1
         f(2,j,i) = t2
      endif
  140 continue
! then transform in x
      do 170 m = 1, indx1
      ns = 2**(m - 1)
      ns2 = ns + ns
      km = nxhh/ns
      kmr = km*nrx
      do 160 k = 1, km
      k1 = ns2*(k - 1)
      k2 = k1 + ns
      do 150 j = 1, ns
      j1 = j + k1
      j2 = j + k2
      s = conjg(sct(1+kmr*(j-1)))
      t1 = s*f(1,j2,i)
      t2 = s*f(2,j2,i)
      f(1,j2,i) = f(1,j1,i) - t1
      f(2,j2,i) = f(2,j1,i) - t2
      f(1,j1,i) = f(1,j1,i) + t1
      f(2,j1,i) = f(2,j1,i) + t2
  150 continue
  160 continue
  170 continue
! swap complex components
      do 180 j = 1, nxh
      at1 = aimag(f(1,j,i))
      f(1,j,i) = cmplx(real(f(1,j,i)),real(f(2,j,i)))
      f(2,j,i) = cmplx(at1,aimag(f(2,j,i)))
  180 continue
  190 continue
!$OMP END PARALLEL DO
      return
      end
!-----------------------------------------------------------------------
!> @brief Performs the y part of 2 two dimensional real to complex fast fourier
!> transforms and their inverses, for a subset of x, using complex arithmetic,
!> with OpenMP, for data which is distributed in blocks
!>
!> @param[in,out] g second field array (see the routine description)
!> @param[in] isign transform direction: -1 = real space to Fourier space, +1 =
!>        Fourier space to real space
!> @param[in] mixup array of bit reversed addresses
!> @param[in] sct sine/cosine table
!> @param nxi number of grid points in x, nx (a power of two)
!> @param nyi number of grid points in y, ny (a power of two)
!> @param[in] kstrt starting data block number
!> @param[in] kxpi initial x index used
!> @param[in] kxpp number of x indices used
!> @param[in] nyv first dimension of g
!> @param[in] kxp number of data values per block in x
!> @param[in] nxhyd first dimension of mixup, must be \>= max(nx/2, ny)
!> @param[in] nxyhd one half of maximum of (nx,ny)
!>
!> @author Viktor k. decyk, ucla
      subroutine PPFFT2RM2XY(g,isign,mixup,sct,nxi,nyi,kstrt,kxpi,kxpp  &
     &,nyv,kxp,nxhyd,nxyhd)
! this subroutine performs the y part of 2 two dimensional real to
! complex fast fourier transforms and their inverses, for a subset of x,
! using complex arithmetic, with OpenMP,
! for data which is distributed in blocks
! for isign = (-1,1), input: all, output: g
! for isign = -1, approximate flop count: N*(5*log2(N) + 10)/nvp
! for isign = 1,  approximate flop count: N*(5*log2(N) + 8)/nvp
! where N = (nx/2)*ny, and nvp = number of procs
! nxi/nyi = length in x/y direction, nx and ny (powers of two)
! if isign = -1, an inverse fourier transform is performed
! g(1:2,m,n) = sum(g(1:2,k,j)*exp(-sqrt(-1)*2pi*m*k/ny))
! if isign = 1, a forward fourier transform is performed
! g(1:2,k,j) = sum(g(1:2,m,n)*exp(sqrt(-1)*2pi*m*k/ny))
! kstrt = starting data block number
! kxpi = initial x index used
! kxpp = number of x indices used
! nyv = first dimension of g
! kxp = number of data values per block in x
! mixup = array of bit reversed addresses
! sct = sine/cosine table
! nxhyd = maximum of (nx/2,ny)
! nxyhd = one half of maximum of (nx,ny)
! the real data is stored in a complex array of length nx/2, ny
! with the odd/even x points stored in the real/imaginary parts.
! in complex notation, fourier coefficients are stored as follows:
! g(1:2,k,j) = mode jj-1,k-1, where jj = j + kxp*(kstrt - 1)
! 1 <= jj <= nx/2 and 1 <= k <= ny, except for
! g(1:2,k,1) = mode nx/2,k-1, where ny/2+2 <= k <= ny, and
! imaginary part of g(1:2,1,1) = real part of mode nx/2,0 and
! imaginary part of g(1:2,ny/2+1,1) = real part of mode nx/2,ny/2
! on node kstrt=0
! written by viktor k. decyk, ucla
! parallel, RISC optimized version
      implicit none
      integer isign, nxi, nyi, kstrt, kxpi, kxpp, nyv, kxp
      integer nxhyd, nxyhd, mixup
      complex g, sct
      dimension g(2,nyv,kxp)
      dimension mixup(nxhyd), sct(nxyhd)
! local data
      integer LOG2EXACT
      integer indx, indy, indx1, indx1y, nx, nxh, ny, nyh, ny2
      integer nxy, nxhy, ks, kxpt, j, k, nry
      integer i, m, ns, ns2, km, kmr, k1, k2, j1, j2, nryb
      complex s, t1, t2
      indx = LOG2EXACT(nxi,'nx')
      indy = LOG2EXACT(nyi,'ny')
      indx1 = indx - 1
      indx1y = max0(indx1,indy)
      nx = 2**indx
      nxh = nx/2
      ny = 2**indy
      nyh = ny/2
      ny2 = ny + 2
      nxy = max0(nx,ny)
      nxhy = 2**indx1y
      ks = kstrt - 1
      kxpt = kxpi + kxpp - 1
      if (kstrt.gt.nxh) return
      if (isign.gt.0) go to 80
! inverse fourier transform
      nryb = nxhy/ny
      nry = nxy/ny
!$OMP PARALLEL DO
!$OMP& PRIVATE(i,j,k,m,ns,ns2,km,kmr,k1,k2,j1,j2,s,t1,t2)
      do 50 i = kxpi, kxpt
! bit-reverse array elements in y
      do 10 k = 1, ny
      k1 = (mixup(k) - 1)/nryb + 1
      if (k.lt.k1) then
         t1 = g(1,k1,i)
         t2 = g(2,k1,i)
         g(1,k1,i) = g(1,k,i)
         g(2,k1,i) = g(2,k,i)
         g(1,k,i) = t1
         g(2,k,i) = t2
      endif
   10 continue
! then transform in y
      do 40 m = 1, indy
      ns = 2**(m - 1)
      ns2 = ns + ns
      km = nyh/ns
      kmr = km*nry
      do 30 k = 1, km
      k1 = ns2*(k - 1)
      k2 = k1 + ns
      do 20 j = 1, ns
      j1 = j + k1
      j2 = j + k2
      s = sct(1+kmr*(j-1))
      t1 = s*g(1,j2,i)
      t2 = s*g(2,j2,i)
      g(1,j2,i) = g(1,j1,i) - t1
      g(2,j2,i) = g(2,j1,i) - t2
      g(1,j1,i) = g(1,j1,i) + t1
      g(2,j1,i) = g(2,j1,i) + t2
   20 continue
   30 continue
   40 continue
   50 continue
!$OMP END PARALLEL DO
! unscramble modes kx = 0, nx/2
      if ((ks.eq.0).and.(kxpi.eq.1)) then
         do 70 k = 2, nyh
         do 60 j = 1, 2
         s = g(j,ny2-k,1)
         g(j,ny2-k,1) = 0.5*cmplx(aimag(g(j,k,1) + s),                  &
     &                            real(g(j,k,1) - s))
         g(j,k,1) = 0.5*cmplx(real(g(j,k,1) + s),aimag(g(j,k,1) - s))
   60    continue
   70    continue
      endif
      return
! forward fourier transform
   80 nryb = nxhy/ny
      nry = nxy/ny
! scramble modes kx = 0, nx/2
      if ((ks.eq.0).and.(kxpi.eq.1)) then
         do 100 k = 2, nyh
         do 90 j = 1, 2
         s = cmplx(aimag(g(j,ny2-k,1)),real(g(j,ny2-k,1)))
         g(j,ny2-k,1) = conjg(g(j,k,1) - s)
         g(j,k,1) = g(j,k,1) + s
   90    continue
  100    continue
      endif
!$OMP PARALLEL DO
!$OMP& PRIVATE(i,j,k,m,ns,ns2,km,kmr,k1,k2,j1,j2,s,t1,t2)
      do 150 i = kxpi, kxpt
! bit-reverse array elements in y
      do 110 k = 1, ny
      k1 = (mixup(k) - 1)/nryb + 1
      if (k.lt.k1) then
         t1 = g(1,k1,i)
         t2 = g(2,k1,i)
         g(1,k1,i) = g(1,k,i)
         g(2,k1,i) = g(2,k,i)
         g(1,k,i) = t1
         g(2,k,i) = t2
      endif
  110 continue
! then transform in y
      do 140 m = 1, indy
      ns = 2**(m - 1)
      ns2 = ns + ns
      km = nyh/ns
      kmr = km*nry
      do 130 k = 1, km
      k1 = ns2*(k - 1)
      k2 = k1 + ns
      do 120 j = 1, ns
      j1 = j + k1
      j2 = j + k2
      s = conjg(sct(1+kmr*(j-1)))
      t1 = s*g(1,j2,i)
      t2 = s*g(2,j2,i)
      g(1,j2,i) = g(1,j1,i) - t1
      g(2,j2,i) = g(2,j1,i) - t2
      g(1,j1,i) = g(1,j1,i) + t1
      g(2,j1,i) = g(2,j1,i) + t2
  120 continue
  130 continue
  140 continue
  150 continue
!$OMP END PARALLEL DO
      return
      end
!-----------------------------------------------------------------------
!> @brief Performs the x part of 3 two dimensional real to complex fast fourier
!> transforms and their inverses, for a subset of y, using complex arithmetic,
!> with OpenMP, for data which is distributed in blocks
!>
!> @param[in,out] f field array (see the routine description for its layout)
!> @param[in] isign transform direction: -1 = real space to Fourier space, +1 =
!>        Fourier space to real space
!> @param[in] mixup array of bit reversed addresses
!> @param[in] sct sine/cosine table
!> @param nxi number of grid points in x, nx (a power of two)
!> @param nyi number of grid points in y, ny (a power of two)
!> @param[in] kstrt starting data block number
!> @param[in] kypi initial y index used
!> @param[in] kypp number of y indices used
!> @param[in] nxvh first dimension of f
!> @param[in] kypd second dimension of f
!> @param[in] nxhyd first dimension of mixup, must be \>= max(nx/2, ny)
!> @param[in] nxyhd one half of maximum of (nx,ny)
!>
!> @author Viktor k. decyk, ucla
      subroutine PPFFT2RM3XX(f,isign,mixup,sct,nxi,nyi,kstrt,kypi,kypp  &
     &,nxvh,kypd,nxhyd,nxyhd)
! this subroutine performs the x part of 3 two dimensional real to
! complex fast fourier transforms and their inverses, for a subset of y,
! using complex arithmetic, with OpenMP,
! for data which is distributed in blocks
! for isign = (-1,1), input: all, output: f
! for isign = -1, approximate flop count: N*(5*log2(N) + 10)/nvp
! for isign = 1,  approximate flop count: N*(5*log2(N) + 8)/nvp
! where N = (nx/2)*ny, and nvp = number of procs
! nxi/nyi = length in x/y direction, nx and ny (powers of two)
! if isign = -1, an inverse fourier transform is performed
! f(1:3,n,m) = (1/nx*ny)*sum(f(1:3,j,k)*exp(-sqrt(-1)*2pi*n*j/nx)
! if isign = 1, a forward fourier transform is performed
! f(1:3,j,k) = sum(f(1:3,n,m)*exp(sqrt(-1)*2pi*n*j/nx)*
! kstrt = starting data block number
! kypi = initial y index used
! kypp = number of y indices used
! nxvh = first dimension of f
! kypd = second dimension of f
! mixup = array of bit reversed addresses
! sct = sine/cosine table
! nxhyd = maximum of (nx/2,ny)
! nxyhd = one half of maximum of (nx,ny)
! the real data is stored in a complex array of length nx/2, ny
! with the odd/even x points stored in the real/imaginary parts.
! in complex notation, fourier coefficients are stored as follows:
! f(1:3,j,k) = mode j-1,kk-1, where kk = k + kyp*(kstrt - 1)
! 1 <= j <= nx/2 and 1 <= kk <= ny, except for
! f(1:3,1,k) = mode nx/2,kk-1, where ny/2+2 <= kk <= ny, and
! imaginary part of f(1:3,1,1) = real part of mode nx/2,0
! on mode kstrt=0
! imaginary part of f(1:3,1,1) = real part of mode nx/2,ny/2
! on mode kstrt=(ny/2)/kyp
! written by viktor k. decyk, ucla
! parallel, RISC optimized version
      implicit none
      integer isign, mixup, nxi, nyi, kstrt, nxvh, kypi, kypp
      integer kypd, nxhyd, nxyhd
      complex f, sct
      dimension f(3,nxvh,kypd)
      dimension mixup(nxhyd), sct(nxyhd)
! local data
      integer LOG2EXACT
      integer indx, indy, indx1, indx1y, nx, nxh, nxhh, nxh2, ny
      integer nxy, nxhy, kypt, j, k, nrx
      integer i, m, ns, ns2, km, kmr, k1, k2, j1, j2, nrxb
      real ani, at1, at2
      complex s, t, t1, t2, t3
      indx = LOG2EXACT(nxi,'nx')
      indy = LOG2EXACT(nyi,'ny')
      indx1 = indx - 1
      indx1y = max0(indx1,indy)
      nx = 2**indx
      nxh = nx/2
      nxhh = nx/4
      nxh2 = nxh + 2
      ny = 2**indy
      nxy = max0(nx,ny)
      nxhy = 2**indx1y
      kypt = kypi + kypp - 1
      if (kstrt.gt.ny) return
      if (isign.gt.0) go to 100
! inverse fourier transform
      ani = 0.5/(real(nx)*real(ny))
      nrxb = nxhy/nxh
      nrx = nxy/nxh
!$OMP PARALLEL DO
!$OMP& PRIVATE(i,j,k,m,ns,ns2,km,kmr,k1,k2,j1,j2,at1,at2,s,t,t1,t2,t3)
      do 90 i = kypi, kypt
! swap complex components
      do 10 j = 1, nxh
      at1 = real(f(3,j,i))
      f(3,j,i) = cmplx(real(f(2,j,i)),aimag(f(3,j,i)))
      at2 = aimag(f(2,j,i))
      f(2,j,i) = cmplx(aimag(f(1,j,i)),at1)
      f(1,j,i) = cmplx(real(f(1,j,i)),at2)
   10 continue
! bit-reverse array elements in x
      do 20 j = 1, nxh
      j1 = (mixup(j) - 1)/nrxb + 1
      if (j.lt.j1) then
         t1 = f(1,j1,i)
         t2 = f(2,j1,i)
         t3 = f(3,j1,i)
         f(1,j1,i) = f(1,j,i)
         f(2,j1,i) = f(2,j,i)
         f(3,j1,i) = f(3,j,i)
         f(1,j,i) = t1
         f(2,j,i) = t2
         f(3,j,i) = t3
      endif
   20 continue
! then transform in x
      do 50 m = 1, indx1
      ns = 2**(m - 1)
      ns2 = ns + ns
      km = nxhh/ns
      kmr = km*nrx
      do 40 k = 1, km
      k1 = ns2*(k - 1)
      k2 = k1 + ns
      do 30 j = 1, ns
      j1 = j + k1
      j2 = j + k2
      s = sct(1+kmr*(j-1))
      t1 = s*f(1,j2,i)
      t2 = s*f(2,j2,i)
      t3 = s*f(3,j2,i)
      f(1,j2,i) = f(1,j1,i) - t1
      f(2,j2,i) = f(2,j1,i) - t2
      f(3,j2,i) = f(3,j1,i) - t3
      f(1,j1,i) = f(1,j1,i) + t1
      f(2,j1,i) = f(2,j1,i) + t2
      f(3,j1,i) = f(3,j1,i) + t3
   30 continue
   40 continue
   50 continue
! unscramble coefficients and normalize
      kmr = nxy/nx
      do 70 j = 2, nxhh
      t1 = cmplx(aimag(sct(1+kmr*(j-1))),-real(sct(1+kmr*(j-1))))
      do 60 k = 1, 3
      t = conjg(f(k,nxh2-j,i))
      s = f(k,j,i) + t
      t = (f(k,j,i) - t)*t1
      f(k,j,i) = ani*(s + t)
      f(k,nxh2-j,i) = ani*conjg(s - t)
   60 continue
   70 continue
      do 80 k = 1, 3
      f(k,1,i) = 2.0*ani*cmplx(real(f(k,1,i)) + aimag(f(k,1,i)),        &
     &                         real(f(k,1,i)) - aimag(f(k,1,i)))
      if (nxhh.gt.0) f(k,nxhh+1,i) = 2.0*ani*conjg(f(k,nxhh+1,i))
   80 continue
   90 continue
!$OMP END PARALLEL DO
      return
! forward fourier transform
  100 nrxb = nxhy/nxh
      nrx = nxy/nxh
!$OMP PARALLEL DO
!$OMP& PRIVATE(i,j,k,m,ns,ns2,km,kmr,k1,k2,j1,j2,at1,at2,s,t,t1,t2,t3)
      do 190 i = kypi, kypt
! scramble coefficients
      kmr = nxy/nx
      do 120 j = 2, nxhh
      t1 = cmplx(aimag(sct(1+kmr*(j-1))),real(sct(1+kmr*(j-1))))
      do 110 k = 1, 3
      t = conjg(f(k,nxh2-j,i))
      s = f(k,j,i) + t
      t = (f(k,j,i) - t)*t1
      f(k,j,i) = s + t
      f(k,nxh2-j,i) = conjg(s - t)
  110 continue
  120 continue
      do 130 k = 1, 3
      f(k,1,i) = cmplx(real(f(k,1,i)) + aimag(f(k,1,i)),                &
     &                 real(f(k,1,i)) -aimag(f(k,1,i)))
      if (nxhh.gt.0) f(k,nxhh+1,i) = 2.0*conjg(f(k,nxhh+1,i))
  130 continue
! bit-reverse array elements in x
      do 140 j = 1, nxh
      j1 = (mixup(j) - 1)/nrxb + 1
      if (j.lt.j1) then
         t1 = f(1,j1,i)
         t2 = f(2,j1,i)
         t3 = f(3,j1,i)
         f(1,j1,i) = f(1,j,i)
         f(2,j1,i) = f(2,j,i)
         f(3,j1,i) = f(3,j,i)
         f(1,j,i) = t1
         f(2,j,i) = t2
         f(3,j,i) = t3
      endif
  140 continue
! then transform in x
      do 170 m = 1, indx1
      ns = 2**(m - 1)
      ns2 = ns + ns
      km = nxhh/ns
      kmr = km*nrx
      do 160 k = 1, km
      k1 = ns2*(k - 1)
      k2 = k1 + ns
      do 150 j = 1, ns
      j1 = j + k1
      j2 = j + k2
      s = conjg(sct(1+kmr*(j-1)))
      t1 = s*f(1,j2,i)
      t2 = s*f(2,j2,i)
      t3 = s*f(3,j2,i)
      f(1,j2,i) = f(1,j1,i) - t1
      f(2,j2,i) = f(2,j1,i) - t2
      f(3,j2,i) = f(3,j1,i) - t3
      f(1,j1,i) = f(1,j1,i) + t1
      f(2,j1,i) = f(2,j1,i) + t2
      f(3,j1,i) = f(3,j1,i) + t3
  150 continue
  160 continue
  170 continue
! swap complex components
      do 180 j = 1, nxh
      at1 = real(f(3,j,i))
      f(3,j,i) = cmplx(aimag(f(2,j,i)),aimag(f(3,j,i)))
      at2 = real(f(2,j,i))
      f(2,j,i) = cmplx(at1,aimag(f(1,j,i)))
      f(1,j,i) = cmplx(real(f(1,j,i)),at2)
  180 continue
  190 continue
!$OMP END PARALLEL DO
      return
      end
!-----------------------------------------------------------------------
!> @brief Performs the y part of 3 two dimensional real to complex fast fourier
!> transforms and their inverses, for a subset of x, using complex arithmetic,
!> with OpenMP, for data which is distributed in blocks
!>
!> @param[in,out] g second field array (see the routine description)
!> @param[in] isign transform direction: -1 = real space to Fourier space, +1 =
!>        Fourier space to real space
!> @param[in] mixup array of bit reversed addresses
!> @param[in] sct sine/cosine table
!> @param nxi number of grid points in x, nx (a power of two)
!> @param nyi number of grid points in y, ny (a power of two)
!> @param[in] kstrt starting data block number
!> @param[in] kxpi initial x index used
!> @param[in] kxpp number of x indices used
!> @param[in] nyv first dimension of g
!> @param[in] kxp number of data values per block in x
!> @param[in] nxhyd first dimension of mixup, must be \>= max(nx/2, ny)
!> @param[in] nxyhd one half of maximum of (nx,ny)
!>
!> @author Viktor k. decyk, ucla
      subroutine PPFFT2RM3XY(g,isign,mixup,sct,nxi,nyi,kstrt,kxpi,kxpp  &
     &,nyv,kxp,nxhyd,nxyhd)
! this subroutine performs the y part of 3 two dimensional real to
! complex fast fourier transforms and their inverses, for a subset of x,
! using complex arithmetic, with OpenMP,
! for data which is distributed in blocks
! for isign = (-1,1), input: all, output: g
! for isign = -1, approximate flop count: N*(5*log2(N) + 10)/nvp
! for isign = 1,  approximate flop count: N*(5*log2(N) + 8)/nvp
! where N = (nx/2)*ny, and nvp = number of procs
! nxi/nyi = length in x/y direction, nx and ny (powers of two)
! if isign = -1, an inverse fourier transform is performed
! g(1:3,m,n) = sum(g(1:3,k,j)*exp(-sqrt(-1)*2pi*m*k/ny))
! if isign = 1, a forward fourier transform is performed
! g(1:3,k,j) = sum(g(1:3,m,n)*exp(sqrt(-1)*2pi*m*k/ny))
! kstrt = starting data block number
! kxpi = initial x index used
! kxpp = number of x indices used
! nyv = first dimension of g
! kxp = number of data values per block in x
! mixup = array of bit reversed addresses
! sct = sine/cosine table
! nxhyd = maximum of (nx/2,ny)
! nxyhd = one half of maximum of (nx,ny)
! the real data is stored in a complex array of length nx/2, ny
! with the odd/even x points stored in the real/imaginary parts.
! in complex notation, fourier coefficients are stored as follows:
! g(1:3,k,j) = mode jj-1,k-1, where jj = j + kxp*(kstrt - 1)
! 1 <= jj <= nx/2 and 1 <= k <= ny, except for
! g(1:3,k,1) = mode nx/2,k-1, where ny/2+2 <= k <= ny, and
! imaginary part of g(1:3,1,1) = real part of mode nx/2,0 and
! imaginary part of g(1:3,ny/2+1,1) = real part of mode nx/2,ny/2
! on node kstrt=0
! written by viktor k. decyk, ucla
! parallel, RISC optimized version
      implicit none
      integer isign, mixup, nxi, nyi, kstrt, kxpi, kxpp, nyv
      integer kxp, nxhyd, nxyhd
      complex g, sct
      dimension g(3,nyv,kxp)
      dimension mixup(nxhyd), sct(nxyhd)
! local data
      integer LOG2EXACT
      integer indx, indy, indx1, indx1y, nx, nxh, ny, nyh, ny2
      integer nxy, nxhy, ks, kxpt, j, k, nry
      integer i, m, ns, ns2, km, kmr, k1, k2, j1, j2, nryb
      complex s, t1, t2, t3
      indx = LOG2EXACT(nxi,'nx')
      indy = LOG2EXACT(nyi,'ny')
      indx1 = indx - 1
      indx1y = max0(indx1,indy)
      nx = 2**indx
      nxh = nx/2
      ny = 2**indy
      nyh = ny/2
      ny2 = ny + 2
      nxy = max0(nx,ny)
      nxhy = 2**indx1y
      ks = kstrt - 1
      kxpt = kxpi + kxpp - 1
      if (kstrt.gt.nxh) return
      if (isign.gt.0) go to 80
! inverse fourier transform
      nryb = nxhy/ny
      nry = nxy/ny
!$OMP PARALLEL DO
!$OMP& PRIVATE(i,j,k,m,ns,ns2,km,kmr,k1,k2,j1,j2,s,t1,t2,t3)
      do 50 i = kxpi, kxpt
! bit-reverse array elements in y
      do 10 k = 1, ny
      k1 = (mixup(k) - 1)/nryb + 1
      if (k.lt.k1) then
         t1 = g(1,k1,i)
         t2 = g(2,k1,i)
         t3 = g(3,k1,i)
         g(1,k1,i) = g(1,k,i)
         g(2,k1,i) = g(2,k,i)
         g(3,k1,i) = g(3,k,i)
         g(1,k,i) = t1
         g(2,k,i) = t2
         g(3,k,i) = t3
      endif
   10 continue
! then transform in y
      do 40 m = 1, indy
      ns = 2**(m - 1)
      ns2 = ns + ns
      km = nyh/ns
      kmr = km*nry
      do 30 k = 1, km
      k1 = ns2*(k - 1)
      k2 = k1 + ns
      do 20 j = 1, ns
      j1 = j + k1
      j2 = j + k2
      s = sct(1+kmr*(j-1))
      t1 = s*g(1,j2,i)
      t2 = s*g(2,j2,i)
      t3 = s*g(3,j2,i)
      g(1,j2,i) = g(1,j1,i) - t1
      g(2,j2,i) = g(2,j1,i) - t2
      g(3,j2,i) = g(3,j1,i) - t3
      g(1,j1,i) = g(1,j1,i) + t1
      g(2,j1,i) = g(2,j1,i) + t2
      g(3,j1,i) = g(3,j1,i) + t3
   20 continue
   30 continue
   40 continue
   50 continue
!$OMP END PARALLEL DO
! unscramble modes kx = 0, nx/2
      if ((ks.eq.0).and.(kxpi.eq.1)) then
         do 70 k = 2, nyh
         do 60 j = 1, 3
         s = g(j,ny2-k,1)
         g(j,ny2-k,1) = 0.5*cmplx(aimag(g(j,k,1) + s),                  &
     &                            real(g(j,k,1) - s))
         g(j,k,1) = 0.5*cmplx(real(g(j,k,1) + s),aimag(g(j,k,1) - s))
   60    continue
   70    continue
      endif
      return
! forward fourier transform
   80 nryb = nxhy/ny
      nry = nxy/ny
! scramble modes kx = 0, nx/2
      if ((ks.eq.0).and.(kxpi.eq.1)) then
         do 100 k = 2, nyh
         do 90 j = 1, 3
         s = cmplx(aimag(g(j,ny2-k,1)),real(g(j,ny2-k,1)))
         g(j,ny2-k,1) = conjg(g(j,k,1) - s)
         g(j,k,1) = g(j,k,1) + s
   90    continue
  100    continue
      endif
!$OMP PARALLEL DO
!$OMP& PRIVATE(i,j,k,m,ns,ns2,km,kmr,k1,k2,j1,j2,s,t1,t2,t3)
      do 150 i = kxpi, kxpt
! bit-reverse array elements in y
      do 110 k = 1, ny
      k1 = (mixup(k) - 1)/nryb + 1
      if (k.lt.k1) then
         t1 = g(1,k1,i)
         t2 = g(2,k1,i)
         t3 = g(3,k1,i)
         g(1,k1,i) = g(1,k,i)
         g(2,k1,i) = g(2,k,i)
         g(3,k1,i) = g(3,k,i)
         g(1,k,i) = t1
         g(2,k,i) = t2
         g(3,k,i) = t3
      endif
  110 continue
! then transform in y
      do 140 m = 1, indy
      ns = 2**(m - 1)
      ns2 = ns + ns
      km = nyh/ns
      kmr = km*nry
      do 130 k = 1, km
      k1 = ns2*(k - 1)
      k2 = k1 + ns
      do 120 j = 1, ns
      j1 = j + k1
      j2 = j + k2
      s = conjg(sct(1+kmr*(j-1)))
      t1 = s*g(1,j2,i)
      t2 = s*g(2,j2,i)
      t3 = s*g(3,j2,i)
      g(1,j2,i) = g(1,j1,i) - t1
      g(2,j2,i) = g(2,j1,i) - t2
      g(3,j2,i) = g(3,j1,i) - t3
      g(1,j1,i) = g(1,j1,i) + t1
      g(2,j1,i) = g(2,j1,i) + t2
      g(3,j1,i) = g(3,j1,i) + t3
  120 continue
  130 continue
  140 continue
  150 continue
!$OMP END PARALLEL DO
      return
      end
!-----------------------------------------------------------------------
!> @brief Performs the x part of N two dimensional real to complex fast fourier
!> transforms and their inverses, for a subset of y, using complex arithmetic,
!> where N = ndim, with OpenMP, for data which is distributed in blocks
!>
!> @param[in,out] f field array (see the routine description for its layout)
!> @param[in] ss scratch array
!> @param[in] isign transform direction: -1 = real space to Fourier space, +1 =
!>        Fourier space to real space
!> @param[in] mixup array of bit reversed addresses
!> @param[in] sct sine/cosine table
!> @param nxi number of grid points in x, nx (a power of two)
!> @param nyi number of grid points in y, ny (a power of two)
!> @param[in] kstrt starting data block number
!> @param[in] kypi initial y index used
!> @param[in] kypp number of y indices used
!> @param[in] nxvh second dimension of f
!> @param[in] kypd third dimension of f
!> @param[in] ndim leading dimension of arrays f and g
!> @param[in] nxhyd first dimension of mixup, must be \>= max(nx/2, ny)
!> @param[in] nxyhd one half of maximum of (nx,ny)
!>
!> @author Viktor k. decyk, ucla
      subroutine PPFFT2RMNXX(f,ss,isign,mixup,sct,nxi,nyi,kstrt,kypi,   &
     &kypp,nxvh,kypd,ndim,nxhyd,nxyhd)
! this subroutine performs the x part of N two dimensional real to
! complex fast fourier transforms and their inverses, for a subset of y,
! using complex arithmetic, where N = ndim, with OpenMP,
! for data which is distributed in blocks
! for isign = (-1,1), input: all, output: f
! for isign = -1, approximate flop count: M*(5*log2(M) + 10)/nvp
! for isign = 1,  approximate flop count: M*(5*log2(M) + 8)/nvp
! where M = (nx/2)*ny, and nvp = number of procs
! nxi/nyi = length in x/y direction, nx and ny (powers of two)
! if isign = -1, an inverse fourier transform is performed
! f(1:N,n,m) = (1/nx*ny)*sum(f(1:N,j,k)*exp(-sqrt(-1)*2pi*n*j/nx)
! if isign = 1, a forward fourier transform is performed
! f(1:N,j,k) = sum(f(1:N,n,m)*exp(sqrt(-1)*2pi*n*j/nx)*
! kstrt = starting data block number
! kypi = initial y index used
! kypp = number of y indices used
! nxvh = second dimension of f
! kypd = third dimension of f
! ndim = leading dimension of arrays f and g
! ss = scratch array
! mixup = array of bit reversed addresses
! sct = sine/cosine table
! nxhyd = maximum of (nx/2,ny)
! nxyhd = one half of maximum of (nx,ny)
! the real data is stored in a complex array of length nx/2, ny
! with the odd/even x points stored in the real/imaginary parts.
! in complex notation, fourier coefficients are stored as follows:
! f(1:N,j,k) = mode j-1,kk-1, where kk = k + kyp*(kstrt - 1)
! 1 <= j <= nx/2 and 1 <= kk <= ny, except for
! f(1:N,1,k) = mode nx/2,kk-1, where ny/2+2 <= kk <= ny, and
! imaginary part of f(1:N,1,1) = real part of mode nx/2,0
! on mode kstrt=0
! imaginary part of f(1:N,1,1) = real part of mode nx/2,ny/2
! on mode kstrt=(ny/2)/kyp
! written by viktor k. decyk, ucla
! parallel, RISC optimized version
      implicit none
      integer isign, mixup, nxi, nyi, kstrt, nxvh, kypi, kypp
      integer kypd, ndim, nxhyd, nxyhd
      complex f, ss, sct
      dimension f(ndim,nxvh,kypd), ss(ndim*nxvh,kypd)
      dimension mixup(nxhyd), sct(nxyhd)
! local data
      integer LOG2EXACT
      integer indx, indy, indx1, indx1y, nx, nxh, nxhh, nxh2, ny
      integer nxy, nxhy, kypt, j, k, nrx
      integer i, m, ns, ns2, km, kmr, k1, k2, j1, j2, jj, nrxb
      real ani
      complex s, t, t1
      indx = LOG2EXACT(nxi,'nx')
      indy = LOG2EXACT(nyi,'ny')
      indx1 = indx - 1
      indx1y = max0(indx1,indy)
      nx = 2**indx
      nxh = nx/2
      nxhh = nx/4
      nxh2 = nxh + 2
      ny = 2**indy
      nxy = max0(nx,ny)
      nxhy = 2**indx1y
      kypt = kypi + kypp - 1
      if (kstrt.gt.ny) return
      if (isign.gt.0) go to 110
! inverse fourier transform
      ani = 0.5/(real(nx)*real(ny))
      nrxb = nxhy/nxh
      nrx = nxy/nxh
! swap complex components
      call MPPSWAPC2N(f,ss,isign,nxh,kypi,kypt,nxvh,kypd,ndim)
!$OMP PARALLEL DO
!$OMP& PRIVATE(i,j,k,m,ns,ns2,km,kmr,k1,k2,jj,j1,j2,s,t,t1)
      do 100 i = kypi, kypt
! bit-reverse array elements in x
      do 20 j = 1, nxh
      j1 = (mixup(j) - 1)/nrxb + 1
      if (j.lt.j1) then
         do 10 jj = 1, ndim
         t1 = f(jj,j1,i)
         f(jj,j1,i) = f(jj,j,i)
         f(jj,j,i) = t1
   10    continue
      endif
   20 continue
! then transform in x
      do 60 m = 1, indx1
      ns = 2**(m - 1)
      ns2 = ns + ns
      km = nxhh/ns
      kmr = km*nrx
      do 50 k = 1, km
      k1 = ns2*(k - 1)
      k2 = k1 + ns
      do 40 j = 1, ns
      j1 = j + k1
      j2 = j + k2
      s = sct(1+kmr*(j-1))
      do 30 jj = 1, ndim
      t1 = s*f(jj,j2,i)
      f(jj,j2,i) = f(jj,j1,i) - t1
      f(jj,j1,i) = f(jj,j1,i) + t1
   30 continue
   40 continue
   50 continue
   60 continue
! unscramble coefficients and normalize
      kmr = nxy/nx
      do 80 j = 2, nxhh
      t1 = cmplx(aimag(sct(1+kmr*(j-1))),-real(sct(1+kmr*(j-1))))
      do 70 k = 1, ndim
      t = conjg(f(k,nxh2-j,i))
      s = f(k,j,i) + t
      t = (f(k,j,i) - t)*t1
      f(k,j,i) = ani*(s + t)
      f(k,nxh2-j,i) = ani*conjg(s - t)
   70 continue
   80 continue
      do 90 k = 1, ndim
      f(k,1,i) = 2.0*ani*cmplx(real(f(k,1,i)) + aimag(f(k,1,i)),        &
     &                         real(f(k,1,i)) - aimag(f(k,1,i)))
      if (nxhh.gt.0) f(k,nxhh+1,i) = 2.0*ani*conjg(f(k,nxhh+1,i))
   90 continue
  100 continue
!$OMP END PARALLEL DO
      return
! forward fourier transform
  110 nrxb = nxhy/nxh
      nrx = nxy/nxh
!$OMP PARALLEL DO
!$OMP& PRIVATE(i,j,k,m,ns,ns2,km,kmr,k1,k2,jj,j1,j2,s,t,t1)
      do 210 i = kypi, kypt
! scramble coefficients
      kmr = nxy/nx
      do 130 j = 2, nxhh
      t1 = cmplx(aimag(sct(1+kmr*(j-1))),real(sct(1+kmr*(j-1))))
      do 120 k = 1, ndim
      t = conjg(f(k,nxh2-j,i))
      s = f(k,j,i) + t
      t = (f(k,j,i) - t)*t1
      f(k,j,i) = s + t
      f(k,nxh2-j,i) = conjg(s - t)
  120 continue
  130 continue
      do 140 k = 1, ndim
      f(k,1,i) = cmplx(real(f(k,1,i)) + aimag(f(k,1,i)),                &
     &                 real(f(k,1,i)) -aimag(f(k,1,i)))
      if (nxhh.gt.0) f(k,nxhh+1,i) = 2.0*conjg(f(k,nxhh+1,i))
  140 continue
! bit-reverse array elements in x
      do 160 j = 1, nxh
      j1 = (mixup(j) - 1)/nrxb + 1
      if (j.lt.j1) then
         do 150 jj = 1, ndim
         t1 = f(jj,j1,i)
         f(jj,j1,i) = f(jj,j,i)
         f(jj,j,i) = t1
  150    continue
      endif
  160 continue
! then transform in x
      do 200 m = 1, indx1
      ns = 2**(m - 1)
      ns2 = ns + ns
      km = nxhh/ns
      kmr = km*nrx
      do 190 k = 1, km
      k1 = ns2*(k - 1)
      k2 = k1 + ns
      do 180 j = 1, ns
      j1 = j + k1
      j2 = j + k2
      s = conjg(sct(1+kmr*(j-1)))
      do 170 jj = 1, ndim
      t1 = s*f(jj,j2,i)
      f(jj,j2,i) = f(jj,j1,i) - t1
      f(jj,j1,i) = f(jj,j1,i) + t1
  170 continue
  180 continue
  190 continue
  200 continue
  210 continue
!$OMP END PARALLEL DO
! swap complex components
      call MPPSWAPC2N(f,ss,isign,nxh,kypi,kypt,nxvh,kypd,ndim)
      return
      end
!-----------------------------------------------------------------------
!> @brief Performs the y part of N two dimensional real to complex fast fourier
!> transforms and their inverses, for a subset of x, using complex arithmetic,
!> where N = ndim, with OpenMP, for data which is distributed in blocks
!>
!> @param[in,out] g second field array (see the routine description)
!> @param[in] isign transform direction: -1 = real space to Fourier space, +1 =
!>        Fourier space to real space
!> @param[in] mixup array of bit reversed addresses
!> @param[in] sct sine/cosine table
!> @param nxi number of grid points in x, nx (a power of two)
!> @param nyi number of grid points in y, ny (a power of two)
!> @param[in] kstrt starting data block number
!> @param[in] kxpi initial x index used
!> @param[in] kxpp number of x indices used
!> @param[in] nyv second dimension of g
!> @param[in] kxp number of data values per block in x
!> @param[in] ndim leading dimension of arrays f and g
!> @param[in] nxhyd first dimension of mixup, must be \>= max(nx/2, ny)
!> @param[in] nxyhd one half of maximum of (nx,ny)
!>
!> @author Viktor k. decyk, ucla
      subroutine PPFFT2RMNXY(g,isign,mixup,sct,nxi,nyi,kstrt,kxpi,kxpp  &
     &,nyv,kxp,ndim,nxhyd,nxyhd)
! this subroutine performs the y part of N two dimensional real to
! complex fast fourier transforms and their inverses, for a subset of x,
! using complex arithmetic, where N = ndim, with OpenMP,
! for data which is distributed in blocks
! for isign = (-1,1), input: all, output: g
! for isign = -1, approximate flop count: M*(5*log2(M) + 10)/nvp
! for isign = 1,  approximate flop count: M*(5*log2(M) + 8)/nvp
! where M = (nx/2)*ny, and nvp = number of procs
! nxi/nyi = length in x/y direction, nx and ny (powers of two)
! if isign = -1, an inverse fourier transform is performed
! g(1:N,m,n) = sum(g(1:N,k,j)*exp(-sqrt(-1)*2pi*m*k/ny))
! if isign = 1, a forward fourier transform is performed
! g(1:N,k,j) = sum(g(1:N,m,n)*exp(sqrt(-1)*2pi*m*k/ny))
! kstrt = starting data block number
! kxpi = initial x index used
! kxpp = number of x indices used
! nyv = second dimension of g
! kxp = number of data values per block in x
! ndim = leading dimension of arrays f and g
! mixup = array of bit reversed addresses
! sct = sine/cosine table
! nxhyd = maximum of (nx/2,ny)
! nxyhd = one half of maximum of (nx,ny)
! the real data is stored in a complex array of length nx/2, ny
! with the odd/even x points stored in the real/imaginary parts.
! in complex notation, fourier coefficients are stored as follows:
! g(1:N,k,j) = mode jj-1,k-1, where jj = j + kxp*(kstrt - 1)
! 1 <= jj <= nx/2 and 1 <= k <= ny, except for
! g(1:N,k,1) = mode nx/2,k-1, where ny/2+2 <= k <= ny, and
! imaginary part of g(1:N,1,1) = real part of mode nx/2,0 and
! imaginary part of g(1:N,ny/2+1,1) = real part of mode nx/2,ny/2
! on node kstrt=0
! written by viktor k. decyk, ucla
! parallel, RISC optimized version
      implicit none
      integer isign, mixup, nxi, nyi, kstrt, kxpi, kxpp, nyv
      integer kxp, ndim, nxhyd, nxyhd
      complex g, sct
      dimension g(ndim,nyv,kxp)
      dimension mixup(nxhyd), sct(nxyhd)
! local data
      integer LOG2EXACT
      integer indx, indy, indx1, indx1y, nx, nxh, ny, nyh, ny2
      integer nxy, nxhy, ks, kxpt, j, k, nry
      integer i, m, ns, ns2, km, kmr, k1, k2, j1, j2, jj, nryb
      complex s, t1
      indx = LOG2EXACT(nxi,'nx')
      indy = LOG2EXACT(nyi,'ny')
      indx1 = indx - 1
      indx1y = max0(indx1,indy)
      nx = 2**indx
      nxh = nx/2
      ny = 2**indy
      nyh = ny/2
      ny2 = ny + 2
      nxy = max0(nx,ny)
      nxhy = 2**indx1y
      ks = kstrt - 1
      kxpt = kxpi + kxpp - 1
      if (kstrt.gt.nxh) return
      if (isign.gt.0) go to 100
! inverse fourier transform
      nryb = nxhy/ny
      nry = nxy/ny
!$OMP PARALLEL DO
!$OMP& PRIVATE(i,j,k,m,ns,ns2,km,kmr,k1,k2,jj,j1,j2,s,t1)
      do 70 i = kxpi, kxpt
! bit-reverse array elements in y
      do 20 k = 1, ny
      k1 = (mixup(k) - 1)/nryb + 1
      if (k.lt.k1) then
         do 10 jj = 1, ndim
         t1 = g(jj,k1,i)
         g(jj,k1,i) = g(jj,k,i)
         g(jj,k,i) = t1
   10    continue
      endif
   20 continue
! then transform in y
      do 60 m = 1, indy
      ns = 2**(m - 1)
      ns2 = ns + ns
      km = nyh/ns
      kmr = km*nry
      do 50 k = 1, km
      k1 = ns2*(k - 1)
      k2 = k1 + ns
      do 40 j = 1, ns
      j1 = j + k1
      j2 = j + k2
      s = sct(1+kmr*(j-1))
      do 30 jj = 1, ndim
      t1 = s*g(jj,j2,i)
      g(jj,j2,i) = g(jj,j1,i) - t1
      g(jj,j1,i) = g(jj,j1,i) + t1
   30 continue
   40 continue
   50 continue
   60 continue
   70 continue
!$OMP END PARALLEL DO
! unscramble modes kx = 0, nx/2
      if ((ks.eq.0).and.(kxpi.eq.1)) then
         do 90 k = 2, nyh
         do 80 j = 1, ndim
         s = g(j,ny2-k,1)
         g(j,ny2-k,1) = 0.5*cmplx(aimag(g(j,k,1) + s),                  &
     &                            real(g(j,k,1) - s))
         g(j,k,1) = 0.5*cmplx(real(g(j,k,1) + s),aimag(g(j,k,1) - s))
   80    continue
   90    continue
      endif
      return
! forward fourier transform
  100 nryb = nxhy/ny
      nry = nxy/ny
! scramble modes kx = 0, nx/2
      if ((ks.eq.0).and.(kxpi.eq.1)) then
         do 120 k = 2, nyh
         do 110 j = 1, ndim
         s = cmplx(aimag(g(j,ny2-k,1)),real(g(j,ny2-k,1)))
         g(j,ny2-k,1) = conjg(g(j,k,1) - s)
         g(j,k,1) = g(j,k,1) + s
  110    continue
  120    continue
      endif
!$OMP PARALLEL DO
!$OMP& PRIVATE(i,j,k,m,ns,ns2,km,kmr,k1,k2,jj,j1,j2,s,t1)
      do 190 i = kxpi, kxpt
! bit-reverse array elements in y
      do 140 k = 1, ny
      k1 = (mixup(k) - 1)/nryb + 1
      if (k.lt.k1) then
         do 130 jj = 1, ndim
         t1 = g(jj,k1,i)
         g(jj,k1,i) = g(jj,k,i)
         g(jj,k,i) = t1
  130    continue
      endif
  140 continue
! then transform in y
      do 180 m = 1, indy
      ns = 2**(m - 1)
      ns2 = ns + ns
      km = nyh/ns
      kmr = km*nry
      do 170 k = 1, km
      k1 = ns2*(k - 1)
      k2 = k1 + ns
      do 160 j = 1, ns
      j1 = j + k1
      j2 = j + k2
      s = conjg(sct(1+kmr*(j-1)))
      do 150 jj = 1, ndim
      t1 = s*g(jj,j2,i)
      g(jj,j2,i) = g(jj,j1,i) - t1
      g(jj,j1,i) = g(jj,j1,i) + t1
  150 continue
  160 continue
  170 continue
  180 continue
  190 continue
!$OMP END PARALLEL DO
      return
      end
!-----------------------------------------------------------------------
!> @brief Swaps components for multiple ffts Be careful, a trick is used here : f
!> is complex in the main file but real in this subroutine
!>
!> @param f input array
!> @param s scratch array
!> @param isign transform direction: -1 = real space to Fourier space, +1 =
!>        Fourier space to real space
!> @param nxh complex dimension in x direction
!> @param kypi initial y index used
!> @param kypt final y index used
!> @param nxvh half of the second dimension of f
!> @param kypd third dimension of f
!> @param ndim leading dimension of array f
      subroutine MPPSWAPC2N(f,s,isign,nxh,kypi,kypt,nxvh,kypd,ndim)
! this subroutine swaps components for multiple ffts
! Be careful, a trick is used here : f is complex in the main file
!                                    but real in this subroutine
! f = input  array
! s = scratch array
! isign = (-1,1) = swap (real-to-complex,complex-to-real)
! nxh = complex dimension in x direction
! kypi/kypt = initial/final y index used
! nxvh = half of the second dimension of f
! kypd = third dimension of f
! ndim = leading dimension of array f
      implicit none
      integer isign, nxh, kypi, kypt, nxvh, kypd, ndim
      real f, s
      dimension f(ndim,2*nxvh,kypd), s(2*ndim*nxvh,kypd)
! local data
      integer i, j, k, ioff
! swap complex components
! real to complex
      if (isign.lt.0) then
!$OMP PARALLEL DO PRIVATE(i,j,k,ioff)
         do 60 k = kypi, kypt
         do 20 j = 1, nxh
         ioff = 2*ndim*(j - 1)
         do 10 i = 1, ndim
         s(2*i+ioff-1,k) = f(i,2*j-1,k)
         s(2*i+ioff,k) = f(i,2*j,k)
   10    continue
   20    continue
         do 50 j = 1, nxh
         ioff = 2*ndim*(j - 1)
         do 30 i = 1, ndim
         f(i,2*j-1,k) = s(i+ioff,k)
   30    continue
         ioff = ioff + ndim
         do 40 i = 1, ndim
         f(i,2*j,k) = s(i+ioff,k)
   40    continue
   50    continue
   60    continue
!$OMP END PARALLEL DO
      else if (isign.gt.0) then
! complex to real
!$OMP PARALLEL DO PRIVATE(i,j,k,ioff)
         do 120 k = kypi, kypt
         do 90 j = 1, nxh
         ioff = 2*ndim*(j - 1)
         do 70 i = 1, ndim
         s(i+ioff,k) = f(i,2*j-1,k)
   70    continue
         ioff = ioff + ndim
         do 80 i = 1, ndim
         s(i+ioff,k) = f(i,2*j,k)
   80    continue
   90    continue
         do 110 j = 1, nxh
         ioff = 2*ndim*(j - 1)
         do 100 i = 1, ndim
         f(i,2*j-1,k) = s(2*i+ioff-1,k)
         f(i,2*j,k) = s(2*i+ioff,k)
  100    continue
  110    continue
  120    continue
!$OMP END PARALLEL DO
      endif
      return
      end
