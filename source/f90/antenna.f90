!> @file antenna.f90
!> @brief Laser antenna (module antenna): launches a plane-wave laser pulse from a current sheet.

!> @brief Laser antenna: adds a current sheet that radiates a plane-wave laser
!> pulse.
!>
!> @details LaunchLaser is called every time step by the main program while
!> laserpulse is .true.; it adds the antenna current to the total current cutot
!> before the field solve.  Only the plane-wave antenna (shape = 0) is
!> implemented; the Gaussian antenna is commented out.
module antenna
!
	implicit none
	!> rise (and fall) time of a flat-topped envelope (\#t_rise); 0 = sin^2 pulse
	real, public :: laser_trise = 0.
	contains
!
	!> @brief Temporal envelope of the antenna at time t.
	!> @details With laser_trise <= 0: sin^2(pi*(t - tlaunch)/FWHMt) for
	!> tlaunch < t < tlaunch + FWHMt.  With laser_trise > 0 (flat top): rises as
	!> sin^2(pi*s/(2*laser_trise)) over laser_trise, stays at 1, and falls the
	!> same way during the last laser_trise of the total duration FWHMt
	!> (s = t - tlaunch).
	real function laser_envelope(t,tlaunch,FWHMt)
		real, intent(in) :: t, tlaunch, FWHMt
		real :: s, tr
		laser_envelope = 0.0
		s = t - tlaunch
		if ((s <= 0.0) .or. (s >= FWHMt)) return
		tr = min(laser_trise,0.5*FWHMt)
		if (tr <= 0.0) then
			laser_envelope = sin(3.1415926*s/FWHMt)**2
		else if (s < tr) then
			laser_envelope = sin(0.5*3.1415926*s/tr)**2
		else if (s > FWHMt - tr) then
			laser_envelope = sin(0.5*3.1415926*(FWHMt - s)/tr)**2
		else
			laser_envelope = 1.0
		end if
	end function laser_envelope
!
	!> @brief Adds the laser antenna source for the current time step.
	!>
	!> @details Dispatches on shape: 0 calls LaunchPlaneAntenna_fst for a plane wave,
	!> 1 for a Gaussian beam (propdir 1) focused at (xfocal, yfocal) with intensity
	!> FWHM FWHMs there (see GaussBeamAtAntenna); other values launch nothing.  The main
	!> program passes the total current density cutot as fxyze, so the antenna is a
	!> current source.
	!>
	!> @param[in,out] fxyze array to which the antenna source is added (the main
	!>        program passes the total current density cutot)
	!> @param[in,out] bxyze magnetic field array (only guard cells are touched)
	!> @param[in,out] wl laser energy diagnostic (reset to 0 at the end of the pulse)
	!> @param[in] x x(i) = (i-1)*delta(1), position of grid point i in x (size nx+2)
	!> @param[in] yp yp(j) = y(j+noff), y position of local grid point j of this
	!>        partition
	!> @param[in] affp normalization constant of the field solvers
	!> @param[in] delta delta(1), delta(2) = cell size in x and y
	!> @param[in] ci reciprocal of the speed of light, 1/c
	!> @param[in] dt time step
	!> @param[in] phtime physical time
	!> @param[in] L_PML thickness of the PML layers (length units)
	!> @param[in] theta angle of incidence (not used by the plane-wave antenna)
	!> @param[in] polardir polarization parameter, -1 \<= polardir \< 1 (0 = linear,
	!>        E along z for propdir = 1)
	!> @param[in] tlaunch time at which the antenna is switched on
	!> @param[in] FWHMt total duration of the sin^2 temporal envelope of the antenna
	!> @param[in] FWHMs intensity FWHM of the Gaussian beam at focus (shape 1)
	!> @param[in] xfocal x position of the focus (waist) of the Gaussian beam
	!> @param[in] yfocal y position of the focus (beam axis) of the Gaussian beam
	!> @param[in] omega0 laser angular frequency
	!> @param[in] a0 normalized peak vector potential of the laser
	!> @param[in] BCx field boundary condition in x: 1 = periodic, 0 = absorbing
	!>        (PML)
	!> @param[in] BCy field boundary condition in y: 1 = periodic, 0 = absorbing
	!>        (PML)
	!> @param[in] nx number of grid points (cells) in x
	!> @param[in] nyp number of primary (complete) grid points in y in this particle
	!>        partition
	!> @param[in] nxe first dimension of real-space arrays, nx + 2 (includes guard
	!>        cells)
	!> @param[in] nypmx maximum size of the particle partition in y, including guard
	!>        cells
	!> @param[in] ntime current time step number (not used)
	!> @param[in] propdir propagation direction of the laser: 1 = x, 2 = y
	!> @param[in] shape laser transverse shape: 0 = plane wave, 1 = Gaussian beam
	!>        (propdir 1)
	!> @param[in,out] laserpulse set to .false. once phtime \>= tlaunch + 2*FWHMt
	subroutine LaunchLaser(fxyze,bxyze,wl,x,yp,affp,delta,ci,dt,phtime,L_PML,theta,polardir,tlaunch,FWHMt,&
	                      FWHMs,xfocal,yfocal,omega0,a0,BCx,BCy,nx,nyp,nxe,nypmx,ntime,propdir,shape,laserpulse)
		implicit none
		integer,intent(in)                          :: BCx, BCy, nx, nyp, nxe, nypmx
		integer, intent(in)                         :: ntime, propdir, shape
		real, intent(in)                            :: theta, polardir
		real, intent(in)                            :: tlaunch, FWHMt
		real, intent(in)                            :: FWHMs, xfocal, yfocal
		real, intent(in)                            :: omega0, a0
		real, intent(in)                            :: affp,ci, dt, phtime, L_PML
		real, dimension(nxe), intent(in)            :: x
		real, dimension(nypmx), intent(in)          :: yp
		real, dimension(2), intent(in)              :: delta
		real, dimension(3,nxe,nypmx), intent(inout) :: fxyze, bxyze
		real, intent(inout)                         :: wl
		logical, intent(inout)                      :: laserpulse
! locals
		integer                      :: ntlas, ifant
		integer                      :: antlength
!
		!ntlas = 1
		!ifant = ntime - ntlas*(ntime/ntlas) ! use antenna every ntlas steps
		!if (ifant == 0) then
			if ((shape == 0) .or. (shape == 1)) then 
! plane antenna (shape 0) or Gaussian beam (shape 1, propdir 1)
				call LaunchPlaneAntenna_fst(fxyze,bxyze,wl,x,yp,affp,delta,polardir,tlaunch,&
				                        FWHMt,omega0,a0,ci,dt,phtime,L_PML,&
				                        ntime,propdir,BCx,BCy,nx,nyp,nxe,nypmx,laserpulse,&
				                        shape,FWHMs,xfocal,yfocal)
			else 
! Gaussian antenna
				! call LaunchGaussianAntenna(fxyze,bxyze,x,yp,delta,polardir,tlaunch,&
! 				                           FWHMt,omega0,a0,ci,dt,phtime,L_PML,&
! 				                           ntime,propdir,BCx,BCy,nxe,nypmx)
			endif
		!endif
	end subroutine LaunchLaser
!
	!> @brief Older plane-wave antenna that imposes the laser fields over one
	!> wavelength (not used).
	!>
	!> @details Writes E and B of a plane wave with a cos^2 envelope in the region x1
	!> \<= x \<= x2 (one laser wavelength next to the PML, or next to the box edge
	!> when periodic) and zeroes them elsewhere; also accumulates the laser energy
	!> wl.  Negative polardir stops the run.
	!>
	!> @param[in,out] fxyze electric field in real space with guard cells
	!>        (overwritten)
	!> @param[in,out] bxyze magnetic field in real space with guard cells
	!>        (overwritten)
	!> @param[in,out] wl laser energy in the antenna region
	!> @param[in] x x(i) = (i-1)*delta(1), position of grid point i in x (size nx+2)
	!> @param[in] yp yp(j) = y(j+noff), y position of local grid point j of this
	!>        partition
	!> @param[in] affp normalization constant of the field solvers
	!> @param[in] delta delta(1), delta(2) = cell size in x and y
	!> @param[in] polardir polarization parameter, -1 \<= polardir \< 1 (0 = linear,
	!>        E along z for propdir = 1)
	!> @param[in] tlaunch time at which the antenna is switched on
	!> @param[in] FWHMt total duration of the sin^2 temporal envelope of the antenna
	!> @param[in] omega0 laser angular frequency
	!> @param[in] a0 normalized peak vector potential of the laser
	!> @param[in] ci reciprocal of the speed of light, 1/c
	!> @param[in] dt time step
	!> @param[in] phtime physical time
	!> @param[in] L_PML thickness of the PML layers (length units)
	!> @param[in] ntime current time step number (not used)
	!> @param[in] propdir propagation direction of the laser: 1 = x, 2 = y
	!> @param[in] BCx field boundary condition in x: 1 = periodic, 0 = absorbing
	!>        (PML)
	!> @param[in] BCy field boundary condition in y: 1 = periodic, 0 = absorbing
	!>        (PML)
	!> @param[in] nx number of grid points (cells) in x
	!> @param[in] nyp number of primary (complete) grid points in y in this particle
	!>        partition
	!> @param[in] nxe first dimension of real-space arrays, nx + 2 (includes guard
	!>        cells)
	!> @param[in] nypmx maximum size of the particle partition in y, including guard
	!>        cells
	!> @param[in,out] laserpulse set to .false. once phtime \>= tlaunch + 2*FWHMt
	subroutine LaunchPlaneAntenna(fxyze,bxyze,wl,x,yp,affp,delta,polardir,tlaunch,&
				                  FWHMt,omega0,a0,ci,dt,phtime,L_PML,&
				                  ntime,propdir,BCx,BCy,nx,nyp,nxe,nypmx,laserpulse)
		implicit none
		integer,intent(in)                          :: BCx, BCy, nx, nyp, nxe, nypmx
		integer, intent(in)                         :: ntime, propdir
		real, intent(in)                            :: polardir
		real, intent(in)                            :: tlaunch, FWHMt
		real, intent(in)                            :: omega0, a0
		real, intent(in)                            :: affp, ci, dt, phtime, L_PML
		real, dimension(nxe), intent(in)            :: x
		real, dimension(nypmx), intent(in)          :: yp
		real, dimension(2), intent(in)              :: delta
		real, dimension(3,nxe,nypmx), intent(inout) :: fxyze, bxyze
		real, intent(inout)                         :: wl
		logical, intent(inout)                      :: laserpulse
! locals
		integer  :: ii, jj, dim, dim1, dim2, dim3, Npt
		logical  :: antenna
		real     :: a, pi, Ft, xi, x0, x1, x2, omega, k, phi0, phi, k0, alpha, beta, anorm, fl1, bl1, fl2, bl2
!
	    k0 = omega0 * ci
	    omega = sin(omega0*dt)/dt
		k = omega * ci
		pi = 3.14159265359
		anorm = 0.5 *delta(1) * delta(2) / affp
		if (propdir == 1) then
			if ((BCx == 0) .or. (BCx == 2)) then
				x1 = L_PML
				x2 = L_PML + (2.*pi/k0)
! 				x2 = real(nx)*delta(1)
			else
! 			    x1 = delta(1)
! 				x2 = delta(1) + 2.*pi/k0
! 				x1 =   delta(1)
! 				x2 = 2*delta(1)
				x1 = floor(2.*pi/(k0*delta(1)))*delta(1)
				x2 = x1 + floor(2.*pi/(k0*delta(1)))*delta(1)
				Npt = 1 + floor((x2-x1)/delta(1))
				a = a0 / Npt
			end if
			dim1 = 2
			dim2 = 3
			dim3 = 1
		else if (propdir == 2) then
			if (BCy == 0) then
				x1 = L_PML
				x2 = L_PML + (2.*pi/k0)
! 				x2 = real(nx)*delta(1)
			else
			    x1 = delta(2)
				x2 = delta(2) + 2.*pi/k0
			end if
			dim1 = 3
			dim2 = 1
			dim3 = 2
		end if
		wl = 0.
		!$OMP  PARALLEL DO PRIVATE(ii,jj,antenna,xi,phi0,Ft,phi,alpha,beta) &
		!$OMP& REDUCTION(+:wl)
		do ii = 1,nx
			do jj = 1,nyp
				if (propdir == 1) then
					antenna = ( x(ii)  >= x1) .and. ( x(ii)  <= x2)
					xi = x(ii)
				else if (propdir == 2) then
					antenna = (yp(jj)  >= x1) .and. (yp(jj)  <= x2)
					xi = yp(jj)
				else
					antenna = .false.
				end if
				if (antenna) then
					phi0 = 0.5*pi*((phtime-tlaunch)-((xi-x1)*ci)-FWHMt)/FWHMt
					Ft  = cos(phi0) ** 2.
! 					Ft = exp(-4.*log(2.)*(((phtime-tlaunch)-((xi-x1)*ci)-2.5*FWHMt)/FWHMt)**2.)
!                     Ft = 1.
! 					phi = omega0 * phtime - k0 * xi
					phi = omega0*(phtime-tlaunch) - (k0*(xi-x1))
					alpha = sqrt(     abs(polardir) )
					beta  = sqrt(1. - abs(polardir) )
					if (polardir >= 0.) then
						fxyze(dim1,ii,jj) =   a0 * omega0 * alpha * sin(phi) * Ft 
						fxyze(dim2,ii,jj) = - a0 * omega0 * beta  * cos(phi) * Ft
						fxyze(dim3,ii,jj) =   0.
						bxyze(dim1,ii,jj) =   a0 * omega0 * beta  * cos(phi) * Ft
						bxyze(dim2,ii,jj) =   a0 * omega0 * alpha * sin(phi) * Ft
						bxyze(dim3,ii,jj) =   0.
					else
						print*,'not yet supported'
						stop
! 						fxyze(dim1,ii,jj) =   a0 * omega0 * alpha * sin(phi) * Ft 
! 						bxyze(dim2,ii,jj) = - a0 * omega0 * beta  * cos(phi) * Ft
					endif
						wl = wl + anorm * (  (fxyze(dim1,ii,jj)**2.) & 
						                   + (fxyze(dim2,ii,jj)**2.) & 
						                   + (bxyze(dim1,ii,jj)**2.) & 
						                   + (bxyze(dim2,ii,jj)**2.)  )
				else
					fxyze(dim1,ii,jj) = 0.
					fxyze(dim2,ii,jj) = 0.
					fxyze(dim3,ii,jj) = 0.
					bxyze(dim1,ii,jj) = 0.
					bxyze(dim2,ii,jj) = 0.
					bxyze(dim3,ii,jj) = 0.
				end if
			end do
		end do
		!$OMP END PARALLEL DO
		!$OMP PARALLEL DO PRIVATE(jj)
		do jj = 1,nyp,1
			do dim=1,3,1
				fxyze(dim,nx+1,jj) = fxyze(dim,1,jj)
				bxyze(dim,nx+1,jj) = bxyze(dim,1,jj)
				fxyze(dim,nx+2,jj) = fxyze(dim,1,jj)
				bxyze(dim,nx+2,jj) = bxyze(dim,1,jj)
			end do
		end do
		!$OMP END PARALLEL DO
		if (phtime >= (tlaunch + 2.*FWHMt)) then
			laserpulse = .false.
			wl = 0.
		endif
	end subroutine LaunchPlaneAntenna


	!> @brief Plane-wave antenna: adds a sheet of oscillating current one cell thick.
	!>
	!> @details For propdir = 1 the current is added at grid index ix =
	!> L_PML/delta(1) + 5 when BCx = 0 (just
	!> inside the PML) or ix = 2 when periodic, for every y:
	!>   J(dim1) += env*A*sqrt(|polardir|)*sin(omega0*(t - tlaunch)),
	!>   J(dim2) += env*A*sqrt(1 - |polardir|)*sin(omega0*(t - tlaunch)),
	!> with A = 2*a0*omega0/(delta(1)*affp),
	!> with (dim1, dim2) = (y, z) and the envelope env = sin^2(pi*(t - tlaunch)/FWHMt) for
	!> tlaunch \< t \< tlaunch + FWHMt.  The sheet radiates in both directions.
	!> propdir = 2 is not
	!> finished (it uses an undefined phase).
	!>
	!> @param[in,out] fxyze current density to which the antenna current is added
	!>        (cutot in the main program)
	!> @param[in,out] bxyze magnetic field array (only guard cells are copied)
	!> @param[in,out] wl laser energy diagnostic (reset to 0 at the end of the pulse)
	!> @param[in] x x(i) = (i-1)*delta(1), position of grid point i in x (size nx+2)
	!> @param[in] yp yp(j) = y(j+noff), y position of local grid point j of this
	!>        partition
	!> @param[in] affp normalization constant of the field solvers
	!> @param[in] delta delta(1), delta(2) = cell size in x and y
	!> @param[in] polardir polarization parameter, -1 \<= polardir \< 1 (0 = linear,
	!>        E along z for propdir = 1)
	!> @param[in] tlaunch time at which the antenna is switched on
	!> @param[in] FWHMt total duration of the sin^2 temporal envelope of the antenna
	!> @param[in] omega0 laser angular frequency
	!> @param[in] a0 normalized peak vector potential of the laser
	!> @param[in] ci reciprocal of the speed of light, 1/c
	!> @param[in] dt time step
	!> @param[in] phtime physical time
	!> @param[in] L_PML thickness of the PML layers (length units)
	!> @param[in] ntime current time step number (not used)
	!> @param[in] propdir propagation direction of the laser: 1 = x, 2 = y
	!> @param[in] BCx field boundary condition in x: 1 = periodic, 0 = absorbing
	!>        (PML)
	!> @param[in] BCy field boundary condition in y: 1 = periodic, 0 = absorbing
	!>        (PML)
	!> @param[in] nx number of grid points (cells) in x
	!> @param[in] nyp number of primary (complete) grid points in y in this particle
	!>        partition
	!> @param[in] nxe first dimension of real-space arrays, nx + 2 (includes guard
	!>        cells)
	!> @param[in] nypmx maximum size of the particle partition in y, including guard
	!>        cells
	!> @param[in,out] laserpulse set to .false. once phtime \>= tlaunch + 2*FWHMt
	!> @param[in] shape optional: 1 = Gaussian beam (propdir 1), otherwise plane wave
	!> @param[in] FWHMs optional: intensity FWHM of the Gaussian beam at focus
	!> @param[in] xfocal optional: x position of the focus of the Gaussian beam
	!> @param[in] yfocal optional: y position of the focus (beam axis)
	!>
	!> @note The current amplitude is 2*a0*omega0/(delta(1)*affp): the field solver
	!> multiplies the current by affp and a sheet one cell thick radiates
	!> E = J*delta(1)/2 each way, so the launched wave has E0 = a0*omega0 (times the
	!> particle smoothing factor).  env is 0 outside the launch window.
	!>
	!> @warning Both components use sin(phase), so polardir = +-0.5 does not give
	!> circular polarization.
	subroutine LaunchPlaneAntenna_fst(fxyze,bxyze,wl,x,yp,affp,delta,polardir,tlaunch,&
				                  FWHMt,omega0,a0,ci,dt,phtime,L_PML,&
				                  ntime,propdir,BCx,BCy,nx,nyp,nxe,nypmx,laserpulse,&
				                  shape,FWHMs,xfocal,yfocal)
		implicit none
		integer, intent(in), optional               :: shape
		real, intent(in), optional                  :: FWHMs, xfocal, yfocal
		integer,intent(in)                          :: BCx, BCy, nx, nyp, nxe, nypmx
		integer, intent(in)                         :: ntime, propdir
		real, intent(in)                            :: polardir
		real, intent(in)                            :: tlaunch, FWHMt
		real, intent(in)                            :: omega0, a0
		real, intent(in)                            :: affp, ci, dt, phtime, L_PML
		real, dimension(nxe), intent(in)            :: x
		real, dimension(nypmx), intent(in)          :: yp
		real, dimension(2), intent(in)              :: delta
		real, dimension(3,nxe,nypmx), intent(inout) :: fxyze, bxyze
		real, intent(inout)                         :: wl
		logical, intent(inout)                      :: laserpulse
! locals
		integer  :: ii, jj, dim, dim1, dim2, dim3, Npt
		logical  :: antenna
		real     :: a, pi, Ft, xi, x0, x1, x2, omega, k, phi0, phi, k0, alpha, beta, anorm, fl1, bl1, fl2, bl2
		integer  :: ix, iy
		real     :: phase, cos_phase,sin_phase
                real     :: env
		logical  :: gauss
		real     :: gamp, gw, gkc, ggouy, yy, gsin
!
	    k0 = omega0 * ci
	    omega = sin(omega0*dt)/dt
		k = omega * ci
		pi = 3.14159265359
		anorm = 0.5 *delta(1) * delta(2) / affp
		
		alpha = sqrt(     abs(polardir) )
		beta  = sqrt(1. - abs(polardir) )
        phase = omega0*(phtime-tlaunch)
        env = laser_envelope(phtime,tlaunch,FWHMt)
        cos_phase = cos(phase)
        sin_phase = sin(phase)
		if (propdir == 1) then
			if ((BCx == 0) .or. (BCx == 2)) then
				ix = L_PML/delta(1)+5
				
			else
                                ix = 2
			end if
			dim1 = 2
			dim2 = 3
			dim3 = 1
		    a = 2.0 * a0 * omega0 / (delta(1) * affp)
		    gauss = .false.
		    if (present(shape)) gauss = (shape == 1)
		    if (gauss) then
! Gaussian beam: amplitude and phase of each row at the antenna, which
! is at x = (ix-1)*delta(1), a distance x - xfocal from the focus
		    	call GaussBeamAtAntenna(omega0*ci,FWHMs,real(ix-1)*delta(1)-xfocal,&
		    	                        gamp,gw,gkc,ggouy)
		    	do jj = 1,nyp
		    		yy = yp(jj) - yfocal
		    		gsin = gamp * exp(-(yy/gw)**2) * sin(phase - gkc*yy*yy + ggouy)
		    		fxyze(dim1,ix,jj) = fxyze(dim1,ix,jj) + env * a * alpha * gsin
		    		fxyze(dim2,ix,jj) = fxyze(dim2,ix,jj) + env * a * beta  * gsin
		    	end do
		    else
		    do jj = 1,nyp
		    	fxyze(dim1,ix,jj) =    fxyze(dim1,ix,jj) + env * a * alpha * sin_phase
			fxyze(dim2,ix,jj) =    fxyze(dim2,ix,jj) + env * a * beta  * sin_phase 
			! fxyze(dim3,ii,jj) =   0.
		    end do
		    end if
		else if (propdir == 2) then
			if (BCy == 0) then
				
				iy=L_PML/delta(2)+1
! 				x2 = real(nx)*delta(1)
			else
				iy = 2
			     
			end if
			dim1 = 3
			dim2 = 1
			dim3 = 2
			do ii=1,nx
			    fxyze(dim1,ii,iy) =    a0 * omega0 * alpha * sin(phi) 
				fxyze(dim2,ii,iy) =    a0 * omega0 * beta  * sin(phi)
			end do
		end if

		do jj = 1,nyp,1
			do dim=1,3,1
				fxyze(dim,nx+1,jj) = fxyze(dim,1,jj)
				bxyze(dim,nx+1,jj) = bxyze(dim,1,jj)
				fxyze(dim,nx+2,jj) = fxyze(dim,1,jj)
				bxyze(dim,nx+2,jj) = bxyze(dim,1,jj)
			end do
		end do

		if (phtime >= (tlaunch + 2.*FWHMt)) then
			laserpulse = .false.
			wl = 0.
		endif
	end subroutine LaunchPlaneAntenna_fst
!
! 	subroutine LaunchGaussianAntenna(fxyze,bxyze,lasxstart,lasxend,lask,lase0, &
! 	                                &inorder,ci,laspol,ntime,dt,launchlas,rayl,&
! 	                                &gamma,lasw0,lasfocus,antlength)
! 		implicit none
! 		real, dimension(:,:,:,:), pointer :: fxyze,bxyze
! 		real :: ci, lask, lase0, dt,rayl,gamma,lasw0
! 		integer :: laspol, lasxstart,lasxend, lasfocus,antlength
! 		integer :: inorder, ntime, launchlas,LINEAR
! ! local data
! 		integer :: xstart,xend,ystart,yend, ant_length,xoffset,yoffset
! 		real :: laserk,omegaenv,a0,beta,xx,xx2,yy,y0,wz,curv,RL,ttovci
! 		integer :: ii, jj, yboxsize,s1,s2,s3
! 		real :: per_env, lon_env, tt, xfocus,xcenter, yj
! 		real :: pi = 3.1415926536
! ! common block for parallel processing
! 		integer nproc, lgrp, lstat, mreal, mint, mcplx, mdouble, lworld
! 		parameter(lstat=10)
! 		common /PPARMS/ nproc, lgrp, mreal, mint, mcplx, mdouble,      &
! 		&lworld
! ! locals
! 		integer istatus, nvp, idproc, np, ioff, id, nrec0, i, j, k, l
! 		integer ierr
! 		dimension istatus(lstat)
! 		call MPI_COMM_RANK(lworld,idproc,ierr)
! 		call MPI_COMM_SIZE(lworld,nvp,ierr)
! 
! 		s1 = size(fxyze,1); s2 = size(fxyze,2); s3 = size(fxyze,3);
! 
! 		yend = s3 - 2; ystart = 2; yboxsize = s3-3
! 		xoffset = 1; yoffset = 1
! 		if (inorder==LINEAR) then
! 			yend = s3 - 1; ystart = 1; yboxsize = s3-1
! 			xoffset = 0; yoffset = 0
! 		endif
! 		if (nvp == 1) then
! 			y0 = yboxsize/2 + 0.5
! 		else
! 			y0 = nvp/2*yboxsize + 0.5
! 		endif
! 		if (idproc == 1) then
! 			print *, ' - Launching Gaussian Antenna.'
! 		endif
! 
! 		tt = real(ntime) * dt; ant_length = antlength
! 		beta = sqrt(1.0 - 1.0/gamma/gamma)
! 		ttovci = tt/ci; 
! 		! for ntime == 0, length of antenna is ant_length
! 		! for ntime > 0, length of antenna is ant_length/2
! 		if (ntime == 0) then
! 			if (ttovci - int(ttovci) > 0.999) then
! 				xend = lasxend+xoffset - ( int(ttovci)+1 )
! 			else 
! 				xend = lasxend+xoffset - int(ttovci)
! 			endif
! 			xstart = xend - ant_length
! 		else
! 			if (ttovci - int(ttovci) > 0.999) then
! 				xend = lasxend+xoffset - ( int(ttovci)+1 ) - ant_length/2
! 			else 
! 				xend = lasxend+xoffset - int(ttovci) - ant_length/2
! 			endif
! 			xstart = xend - ant_length/2
! 		endif
! 		xcenter = real(lasxstart+lasxend) * 0.5 + xoffset + ttovci
! 		laserk = lask; omegaenv = pi / real(lasxend-lasxstart); a0 = lase0; RL = rayl
! 		xfocus = real(lasfocus+xoffset) - ttovci * beta
! !
! 		do ii = xstart,xend
! 			do jj = ystart, yend
! 				xx = real(ii)-xfocus; xx2 = real(ii)-xcenter
! ! yj is the y-coordinate in global coordinate without guard cell
! 				yj = real(idproc) * real(yboxsize) + real(jj - yoffset)
! 				yy = (y0 - yj)
! 				wz = lasw0 * sqrt(1+xx*xx/RL/RL); 
! 				if ( abs(real(ii)-xfocus) .le. 0.00001) then
! 					curv = 0.0
! 				else
! 					curv = 0.5 * yy*yy/ (xx+RL*RL/xx) * (1+beta)
! 				endif
! 				lon_env = cos(omegaenv*xx2) ** 2
! 				per_env = sqrt(lasw0/wz)*exp(-yy*yy/wz/wz) * &
! 				& cos(laserk*xx2+laserk*curv-atan(xx/RL))
! 				if (laspol == 2) then ! e2 polarized
! 					fxyze(2,ii,jj,1) = a0 * per_env * lon_env
! 					bxyze(3,ii,jj,1) = ci * a0 * per_env * lon_env
! 				else if (laspol == 3) then ! e3 polarized
! 					fxyze(3,ii,jj,1) = a0 * per_env * lon_env
! 					bxyze(2,ii,jj,1) = -ci * a0 * per_env * lon_env
! 				endif
! 			enddo
! 		enddo
! 		if ((xcenter-real(xstart))*2 .ge. real(lasxend-lasxstart)) then
! 			launchlas = 0 ! stop using antenna
! 		endif
! 	end subroutine LaunchGaussianAntenna
	
	!> @brief Parameters of a 2D Gaussian beam at the antenna (paraxial).
	!> @details The beam has its waist at x = xfocal, y = yfocal, with an
	!> intensity FWHM there of FWHMs, so the field 1/e half width is
	!> w0 = FWHMs/sqrt(2 ln 2) and the Rayleigh length zR = k0 w0**2/2.  At a
	!> distance z = x_antenna - xfocal (negative: the focus is downstream)
	!> the antenna drives row y with amplitude
	!> amp*exp(-((y-yfocal)/w)**2) and phase omega0*t - kc*(y-yfocal)**2 + gouy,
	!> where w = w0*sqrt(1+(z/zR)**2), amp = sqrt(w0/w) (2D), kc = k0/(2R),
	!> R = z*(1+(zR/z)**2) (kc = 0 at the waist) and gouy = atan(z/zR)/2.
	!> @param[in] k0 vacuum wave number, omega0/c
	!> @param[in] FWHMs intensity FWHM of the spot at focus
	!> @param[in] z antenna position minus focal position
	!> @param[out] amp amplitude factor sqrt(w0/w)
	!> @param[out] w field 1/e half width at the antenna
	!> @param[out] kc curvature coefficient k0/(2R)
	!> @param[out] gouy Gouy phase, atan(z/zR)/2
	subroutine GaussBeamAtAntenna(k0,FWHMs,z,amp,w,kc,gouy)
		implicit none
		real, intent(in)  :: k0, FWHMs, z
		real, intent(out) :: amp, w, kc, gouy
		real :: w0, zr
		w0 = FWHMs/sqrt(2.*log(2.))
		zr = 0.5*k0*w0*w0
		w = w0*sqrt(1. + (z/zr)**2)
		amp = sqrt(w0/w)
		if (z == 0.) then
			kc = 0.
		else
			kc = 0.5*k0/(z*(1. + (zr/z)**2))
		end if
		gouy = 0.5*atan(z/zr)
	end subroutine GaussBeamAtAntenna

end module
