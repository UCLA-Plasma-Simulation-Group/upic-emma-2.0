!> @file modmpespush2.f90
!> @brief Electrostatic pieces of upic-es: particle loader, leap-frog push,
!> external driver field and the mode diagnostic.

!-----------------------------------------------------------------------
!> @brief Electrostatic (ES) routines used by the upic-es programs.
!>
!> @details Units of upic-es: length in grid cells along x (dx = 1, the
!> cell size in y, dy, may differ from 1), time in 1/omega_pe of the
!> box-averaged electron density, velocity in dx*omega_pe, electric field
!> in m*omega_pe**2*dx/e.  Electrons have charge -1 and mass 1.
!>
!> Particle layout as in the rest of UPIC-EMMA:
!> ppart(1:5,n,k) = x, y, vx, vy, vz of particle n in tile k, positions in
!> the units above.  Field arrays fxy(3,nxe,nypmx) hold E_x, E_y, E_z on
!> the grid (E_z is not used by the ES push).
      module modmpespush2
      use libmpinit2_h
      use libprofile_h
      implicit none
      private
      public :: es_distr, mpespushf2, es_driver_add, es_mode, es_moments
      integer, parameter, public :: es_nmoments = 9
!
      contains
!
!-----------------------------------------------------------------------
      !> @brief Loads particles with the density profiles of the deck and a
      !> Maxwellian velocity distribution with drift (non-relativistic).
      !>
      !> @details Positions: npx positions along x from getdensity1d(densx)
      !> times npy positions along y from getdensity1d(densy) (a quiet,
      !> tensor-product start, as the EM loader).  Velocities: vt*ranorm()
      !> per component; the mean thermal velocity of the whole set is removed
      !> and the drift (vdx,vdy,vdz) is added.  With cstream = .true. the
      !> drift alternates sign on a checkerboard of the npx*npy positions,
      !> so that half of the particles drift with +vd and half with -vd.
      !> Random numbers are drawn for every particle on every rank, so the
      !> load does not depend on the number of MPI ranks.
      !>
      !> @param[in,out] part particle array part(5,npmax); filled from npp+1
      !> @param[in] edges edges(1:2) = lower and upper y boundary of this
      !>        partition
      !> @param[in,out] npp number of particles in part (updated)
      !> @param[in] vtx,vty,vtz thermal velocities
      !> @param[in] vdx,vdy,vdz drift velocities
      !> @param[in] npx,npy number of particles along x and y in the box
      !> @param[in] nx,ny number of cells
      !> @param[in] dx,dy cell sizes
      !> @param[in] densx,densy density expressions in x1 and x2
      !> @param[in] cstream counter-streaming drift (see details)
      !> @param[out] ierr number of particles that did not fit in part
      !> @param[in] tempx optional expression in x1: the thermal velocities are
      !>        multiplied by sqrt(tempx(x)) (none if blank)
      subroutine es_distr(part,edges,npp,vtx,vty,vtz,vdx,vdy,vdz,npx,npy,&
     &nx,ny,dx,dy,densx,densy,cstream,ierr,tempx)
      use m_rvm
      real, dimension(:,:), intent(inout) :: part
      real, dimension(:), intent(in) :: edges
      integer, intent(inout) :: npp
      real, intent(in) :: vtx, vty, vtz, vdx, vdy, vdz, dx, dy
      integer, intent(in) :: npx, npy, nx, ny
      character(len=*), intent(in) :: densx, densy
      logical, intent(in) :: cstream
      integer, intent(out) :: ierr
      character(len=*), intent(in), optional :: tempx
! local data
      type(t_parser) :: tprs
      real, dimension(:), allocatable :: tfx
      integer :: j, k, nps, npt, npmax
      real :: xt, yt, vxt, vyt, vzt, sg
      double precision, dimension(:), allocatable :: xpd, ypd
      logical, dimension(:), allocatable :: flip
      double precision, dimension(4) :: sum4, work4
      ierr = 0
      npmax = size(part,2)
      nps = npp + 1
      allocate(xpd(npx),ypd(npy),flip(npmax))
      call getdensity1d(densx,'x1',0.0d0,dble(dx),nx,npx,32,xpd)
      call getdensity1d(densy,'x2',0.0d0,dble(dy),ny,npy,32,ypd)
      allocate(tfx(npx))
      tfx = 1.
      if (present(tempx)) then
         if (len_trim(tempx) > 0) then
            call setup(tprs,tempx,(/'x1'/),j)
            do j = 1, npx
               tfx(j) = sqrt(max(0.,real(eval(tprs,(/xpd(j)/)))))
            enddo
         endif
      endif
      do k = 1, npy
         yt = real(ypd(k))
         do j = 1, npx
            xt = real(xpd(j))
            vxt = tfx(j)*vtx*ranorm()
            vyt = tfx(j)*vty*ranorm()
            vzt = tfx(j)*vtz*ranorm()
            if ((yt >= edges(1)) .and. (yt < edges(2))) then
               npt = npp + 1
               if (npt <= npmax) then
                  part(1,npt) = xt
                  part(2,npt) = yt
                  part(3,npt) = vxt
                  part(4,npt) = vyt
                  part(5,npt) = vzt
                  flip(npt) = cstream .and. (mod(j+k,2) /= 0)
                  npp = npt
               else
                  ierr = ierr + 1
               endif
            endif
         enddo
      enddo
      deallocate(xpd,ypd)
! remove the mean thermal velocity of the whole set
      sum4 = 0.0d0
      do j = nps, npp
         sum4(1) = sum4(1) + part(3,j)
         sum4(2) = sum4(2) + part(4,j)
         sum4(3) = sum4(3) + part(5,j)
      enddo
      sum4(4) = dble(npp - nps + 1)
      call PPDSUM(sum4,work4,4)
      if (sum4(4) > 0.0d0) sum4(1:3) = sum4(1:3)/sum4(4)
! add the drift, with the opposite sign on the flipped half
      do j = nps, npp
         sg = 1.0
         if (flip(j)) sg = -1.0
         part(3,j) = part(3,j) - real(sum4(1)) + sg*vdx
         part(4,j) = part(4,j) - real(sum4(2)) + sg*vdy
         part(5,j) = part(5,j) - real(sum4(3)) + sg*vdz
      enddo
      deallocate(flip)
      end subroutine es_distr
!
!-----------------------------------------------------------------------
      !> @brief Electrostatic leap-frog push with periodic boundaries; also
      !> lists the particles that leave their tile (for ompmove2).
      !>
      !> @details vx(t+dt/2) = vx(t-dt/2) + qbm*Ex(x(t),y(t))*dt, the same for
      !> vy; vz is not changed (no force along z).  x(t+dt) = x(t) +
      !> vx(t+dt/2)*dt, y likewise.  Fields are interpolated linearly from
      !> fxy(1:2,:,:).  The kinetic energy (mass factored out) at time t is
      !> ek = sum(0.125*((vx(t+dt/2)+vx(t-dt/2))**2 + (vy(t+dt/2)+vy(t-dt/2))**2)
      !>    + 0.5*vz**2), added to ek.
      !> Leaving particles are recorded as in PPGBPPUSHF23L: ncl(i,k) counts
      !> the particles of tile k going in direction i, ihole the locations and
      !> directions; irc > 0 on return if ihole overflowed.
      subroutine mpespushf2(ppart,fxy,kpic,ncl,ihole,noff,nyp,qbm,dt,ek, &
     &tpush,nx,ny,mx,my,mx1,x,y,delta,irc)
      integer, intent(in) :: noff, nyp, nx, ny, mx, my, mx1
      real, intent(in) :: qbm, dt
      real, intent(inout) :: ek, tpush
      real, dimension(:,:,:), intent(inout) :: ppart
      real, dimension(:,:,:), intent(in) :: fxy
      integer, dimension(:), intent(in) :: kpic
      integer, dimension(:,:), intent(inout) :: ncl
      integer, dimension(:,:,:), intent(inout) :: ihole
      real, dimension(:), intent(in) :: x, y, delta
      integer, intent(inout) :: irc
! local data
      integer :: mxyp1, ntmax, k, j, nppp, noffp, moffp, mnoff, nn, mm
      integer :: ih, nh
      real :: qtm, dxp, dyp, amx, amy, fx, fy, vx, vy, xx, yy
      real :: anx, any, edgelx, edgerx, edgely, edgery, ddx, ddy
      double precision :: sum1, sum2
      integer, dimension(4) :: itime
      double precision :: dtime
      call dtimer(dtime,itime,-1)
      mxyp1 = size(kpic,1); ntmax = size(ihole,2) - 1
      qtm = qbm*dt
      ddx = delta(1); ddy = delta(2)
      anx = x(nx+1); any = y(ny+1)
      sum2 = 0.0d0
!$OMP PARALLEL DO                                                       &
!$OMP& PRIVATE(k,j,nppp,noffp,moffp,mnoff,nn,mm,ih,nh,dxp,dyp,amx,amy,&
!$OMP& fx,fy,vx,vy,xx,yy,edgelx,edgerx,edgely,edgery,sum1)              &
!$OMP& REDUCTION(+:sum2)
      do k = 1, mxyp1
         noffp = (k - 1)/mx1
         moffp = my*noffp
         noffp = mx*(k - mx1*noffp - 1)
         nppp = kpic(k)
         nn = min(mx,nx-noffp)
         mm = min(my,nyp-moffp)
         edgelx = x(noffp+1)
         edgerx = x(noffp+nn+1)
         edgely = y(noff+moffp+1)
         edgery = y(noff+moffp+mm+1)
         ih = 0
         nh = 0
         mnoff = moffp + noff
         ncl(:,k) = 0
         sum1 = 0.0d0
         do j = 1, nppp
            xx = ppart(1,j,k)
            yy = ppart(2,j,k)
! global grid point to the left/below (1-based) and weights
            nn = 1 + floor(xx/ddx)
            mm = 1 + floor(yy/ddy)
            dxp = (xx - x(nn))/ddx
            dyp = (yy - y(mm))/ddy
            mm = mm - noff
            amx = 1.0 - dxp
            amy = 1.0 - dyp
            fx = amy*(amx*fxy(1,nn,mm) + dxp*fxy(1,nn+1,mm))             &
     &         + dyp*(amx*fxy(1,nn,mm+1) + dxp*fxy(1,nn+1,mm+1))
            fy = amy*(amx*fxy(2,nn,mm) + dxp*fxy(2,nn+1,mm))             &
     &         + dyp*(amx*fxy(2,nn,mm+1) + dxp*fxy(2,nn+1,mm+1))
! new velocity
            vx = ppart(3,j,k) + qtm*fx
            vy = ppart(4,j,k) + qtm*fy
! time-centred kinetic energy
            sum1 = sum1 + 0.25d0*(dble(vx + ppart(3,j,k))**2             &
     &           + dble(vy + ppart(4,j,k))**2) + dble(ppart(5,j,k))**2
            ppart(3,j,k) = vx
            ppart(4,j,k) = vy
! new position
            xx = xx + vx*dt
            yy = yy + vy*dt
! particles leaving the tile, periodic boundaries (as PPGBPPUSHF23L)
            mm = 0
            if (xx >= edgerx) then
               if (xx >= anx) xx = xx - anx
               mm = 2
            else if (xx < edgelx) then
               if (xx < 0.0) then
                  xx = xx + anx
                  if (xx < anx) then
                     mm = 1
                  else
                     xx = 0.0
                  endif
               else
                  mm = 1
               endif
            endif
            if (yy >= edgery) then
               if (yy >= any) yy = yy - any
               mm = mm + 6
            else if (yy < edgely) then
               if (yy < 0.0) then
                  yy = yy + any
                  if (yy < any) then
                     mm = mm + 3
                  else
                     yy = 0.0
                  endif
               else
                  mm = mm + 3
               endif
            endif
            ppart(1,j,k) = xx
            ppart(2,j,k) = yy
            if (mm > 0) then
               ncl(mm,k) = ncl(mm,k) + 1
               ih = ih + 1
               if (ih <= ntmax) then
                  ihole(1,ih+1,k) = j
                  ihole(2,ih+1,k) = mm
               else
                  nh = 1
               endif
            endif
         enddo
         sum2 = sum2 + sum1
         if (nh > 0) then
!$OMP CRITICAL
            irc = max(irc,ih)
!$OMP END CRITICAL
            ih = -ih
         endif
         ihole(1,1,k) = ih
      enddo
!$OMP END PARALLEL DO
      ek = ek + real(0.5d0*sum2)
      call dtimer(dtime,itime,1)
      tpush = tpush + real(dtime)
      end subroutine mpespushf2
!
!-----------------------------------------------------------------------
      !> @brief Adds the driver field to E_x on the grid, guard cells
      !> included:
      !> E_x += e0*g(y)*sin(k*x - omega0*t), g(y) = exp(-((y - yc)/w0)**2)
      !> (g = 1 when w0 <= 0).
      !>
      !> @details cwt = cos(omega0*t) and swt = sin(omega0*t) are given (worked
      !> out in double precision by the caller), so that the phase keeps its
      !> accuracy at late times in single precision:
      !> sin(k x - omega0 t) = sin(k x)*cwt - cos(k x)*swt.
      !> @param[in,out] fxy field fxy(3,nxe,nypmx)
      !> @param[in] nx number of cells in x
      !> @param[in] nyp number of rows in this partition
      !> @param[in] noff global index of the first row of this partition (0-based)
      !> @param[in] delta cell sizes
      !> @param[in] e0 amplitude
      !> @param[in] ak wavenumber 2 pi modes/(nx dx)
      !> @param[in] cwt,swt cos and sin of omega0*t
      !> @param[in] yc,w0 centre and 1/e half-width of the transverse profile
      subroutine es_driver_add(fxy,nx,nyp,noff,delta,e0,ak,cwt,swt,yc,w0)
      real, dimension(:,:,:), intent(inout) :: fxy
      integer, intent(in) :: nx, nyp, noff
      real, dimension(2), intent(in) :: delta
      real, intent(in) :: e0, ak, cwt, swt, yc, w0
      integer :: i, j
      real :: g, ph
!$OMP PARALLEL DO PRIVATE(i,j,g,ph)
      do j = 1, nyp + 1
         g = 1.0
         if (w0 > 0.0) g = exp(-((real(noff+j-1)*delta(2) - yc)/w0)**2)
         do i = 1, nx + 1
            ph = ak*real(i-1)*delta(1)
            fxy(1,i,j) = fxy(1,i,j) + e0*g*(sin(ph)*cwt - cos(ph)*swt)
         enddo
      enddo
!$OMP END PARALLEL DO
      end subroutine es_driver_add
!
!-----------------------------------------------------------------------
      !> @brief Fourier coefficient of mode (kx = 2 pi m/(nx dx), ky = 0) of a
      !> field in Fourier space, or 0 on ranks that do not hold it.
      !>
      !> @details f(nye,kxp) is the field after the forward FFT (scaled by
      !> 1/(nx ny)); a real field A*cos(k x + phi) has coefficient
      !> (A/2)*exp(i phi).  Valid for 0 < m < nx/2.
      function es_mode(f,m,kxp,kstrt)
      complex, dimension(:,:), intent(in) :: f
      integer, intent(in) :: m, kxp, kstrt
      complex :: es_mode
      integer :: j
      es_mode = (0.0,0.0)
      j = m - kxp*(kstrt - 1) + 1
      if ((m > 0) .and. (j >= 1) .and. (j <= kxp)) es_mode = f(1,j)
      end function es_mode
!
!-----------------------------------------------------------------------
      !> @brief Adds the velocity moments of the particles to h, by cell in x
      !> (summed over y).
      !> @details h(i,1:9) += sums of 1, vx, vy, vz, vx**2, v**2, vx*vy, vx*vz,
      !> vx*v**2.  The heat flux in the rest frame of the cell is
      !> q = 0.5*n*(<vx v^2> - <vx><v^2> - 2<v>.<vx v> + 2<vx><v>^2).
      subroutine es_moments(h,ppart,kpic,nx,mx,mx1,dx)
      double precision, dimension(:,:), intent(inout) :: h
      real, dimension(:,:,:), intent(in) :: ppart
      integer, dimension(:), intent(in) :: kpic
      integer, intent(in) :: nx, mx, mx1
      real, intent(in) :: dx
      integer :: j, k, i, i0, n
      real :: vx, vy, vz, v2
      double precision, dimension(es_nmoments,mx) :: s
!$OMP PARALLEL DO PRIVATE(j,k,i,i0,n,vx,vy,vz,v2,s)
      do k = 1, size(kpic)
         i0 = mx*mod(k-1,mx1)
         n = min(mx,nx-i0)
         s = 0.d0
         do j = 1, kpic(k)
            i = max(1,min(n,int(ppart(1,j,k)/dx) - i0 + 1))
            vx = ppart(3,j,k); vy = ppart(4,j,k); vz = ppart(5,j,k)
            v2 = vx*vx + vy*vy + vz*vz
            s(:,i) = s(:,i) + (/ 1., vx, vy, vz, vx*vx, v2, vx*vy, vx*vz,&
     &vx*v2 /)
         enddo
!$OMP CRITICAL
         do i = 1, n
            h(i0+i,:) = h(i0+i,:) + s(:,i)
         enddo
!$OMP END CRITICAL
      enddo
!$OMP END PARALLEL DO
      end subroutine
!
      end module modmpespush2
