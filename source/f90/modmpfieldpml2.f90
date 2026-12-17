!> @file modmpfieldpml2.f90
!> @brief Perfectly Matched Layer (PML) absorbing boundaries for the electromagnetic fields (module modmpfieldpml2).

!> @brief Perfectly Matched Layer (PML) absorbing boundaries for the
!> electromagnetic fields.
!>
!> @details When BCx = 0 and/or BCy = 0 the fields are advanced with split
!> components (Berenger 1996): E = (Exy, Eyx, Ezx + Ezy) and B = (Bxy, Byx, Bzx +
!> Bzy).  The update is done in Fourier space (libmpfieldpml2.f); the absorption
!> in the layers is applied in real space, where the conductivity sigma(x) =
!> sigma_m*(|x - x_I|/L_PML)**n_cond_PML is non-zero.  Two time integrations are
!> available (PML_scheme = 0: Yee-like, 1: implicit).  The module also accounts
!> for the energy in the layers and the energy absorbed by them.
!>
!> With BCx = 2 the field solve stays periodic and oneway_setup/oneway_apply
!> add a one-way (characteristic) absorbing layer of width L_PML at each x
!> wall instead: see oneway_apply.
module modmpfieldpml2
! 
	use libmpfieldpml2_h
    use ompplib2
    use modmpfield2, only: mpcuperp2
      
	implicit none
	public  :: setup_pml
	public  :: mpmaxwel2pml_init, mpmaxwel2pml
	public  :: oneway_setup, oneway_apply
	private :: mpmaxwel2pml_yee, mpmaxwel2pml_implicit
	private :: mpmaxwelb2pml, mpmaxwele2pml
	contains
!
	!> @brief Allocates the Perfectly Matched Layer (PML) elctromagnetic field arrays
	!> vpmlx_exyz / vpml_bxyz and conductivity sigma
	!>
	!> @param[out] sigma PML conductivity: sigma(1,i,j) = sigma_x(x(i)), sigma(2,i,j)
	!>        = sigma_y(yp(j))
	!> @param[out] vpml_exyz split PML electric field in Fourier space: (1) = Exy,
	!>        (2) = Eyx, (3) = Ezx, (4) = Ezy
	!> @param[out] vpml_bxyz split PML magnetic field in Fourier space: (1) = Bxy,
	!>        (2) = Byx, (3) = Bzx, (4) = Bzy
	!> @param[in] FDTD Maxwell solver: 0 = spectral (pseudo-spectral), N \> 0 =
	!>        emulate an N-th order finite-difference (Yee) scheme
	!> @param[out] vpml_exyz_corr special Fourier modes of the split PML electric
	!>        field, vpml_exyz_corr(1:4,1:4)
	!> @param[out] vpml_bxyz_corr special Fourier modes of the split PML magnetic
	!>        field, vpml_bxyz_corr(1:4,1:4)
	!> @param[in,out] ax half-width of the Gaussian particle shape in x (smoothing
	!>        length)
	!> @param[in,out] ay half-width of the Gaussian particle shape in y (smoothing
	!>        length)
	!> @param[in,out] dt time step
	!> @param[in] x x(i) = (i-1)*delta(1), position of grid point i in x (size nx+2)
	!> @param[in] yp yp(j) = y(j+noff), y position of local grid point j of this
	!>        partition
	!> @param[in] delta delta(1), delta(2) = cell size in x and y
	!> @param[in] L_PML thickness of the PML layers (length units)
	!> @param[in] n_cond_PML exponent n of the PML conductivity profile sigma(x) =
	!>        sigma_m*(|x - x_I|/L_PML)**n
	!> @param[in] ci reciprocal of the speed of light, 1/c
	!> @param[in] nx number of grid points (cells) in x
	!> @param[in] ny number of grid points (cells) in y
	!> @param[in] nxe first dimension of real-space arrays, nx + 2 (includes guard
	!>        cells)
	!> @param[in] nye first dimension of Fourier-space field arrays, ny + 2
	!> @param[in] BCx field boundary condition in x: 1 = periodic, 0 = absorbing
	!>        (PML)
	!> @param[in] BCy field boundary condition in y: 1 = periodic, 0 = absorbing
	!>        (PML)
	!> @param[in] nyp number of primary (complete) grid points in y in this particle
	!>        partition
	!> @param[in] nypmx maximum size of the particle partition in y, including guard
	!>        cells
	!> @param[in] kxp number of complex grid points in x in each Fourier-space
	!>        partition, (nx/2 - 1)/nvp + 1
	!> @param[in] nvp number of MPI processes
	!> @param[in] kstrt starting data block number, i.e. MPI rank + 1
	subroutine setup_pml(sigma,vpml_exyz,vpml_bxyz,FDTD,vpml_exyz_corr,vpml_bxyz_corr,&
	  	                 ax,ay,dt,x,yp,delta,L_PML,n_cond_PML,ci,&
	                     nx,ny,nxe,nye,BCx,BCy,nyp,nypmx,kxp,nvp,kstrt)
! This subroutine allocates the Perfectly Matched Layer (PML) elctromagnetic  
! field arrays vpmlx_exyz / vpml_bxyz and conductivity sigma
		implicit none
! input :  _ BCx (BCy) = 0 if PML along x (y)
!          _ L_PML = PML layer thickness
!          _ n_cond_PML = real n such that the PMLelectrical and magnetic conductivity reads :
!            sigma(x) = sigma_m * (|x-x_I|/L_PML)^n where x_I is the position of the 
!            interface between the PML and the effective sim. box
!          _ nvp   = number of MPI node used in the simulation
!          _ kstrt = index of the MPI node from 1 to nvp
!          _ nx = physical x size of the simulation box partition
!          _ ny = physical y size of the simulation box
!          _ nxe = nx + 2 = x size of the simulation box counting guard cells
!          _ nyp = physical y size of the simulation box partition
!          _ nypmx = nyp + 2 = y size of the simulation box partition counting guard cells
!          _ ci = inverse speed of light
!          _ delta(1), delta(2) = cell size along x , cell size along y
!          _ x(i) and yp(j) = y(joff+j) are the values of space grid points positions
		integer, intent(in)                                 :: nx, ny, nxe, nye
		integer, intent(in)                                 :: Bcx, Bcy, FDTD
		integer, intent(in)                                 :: kxp, nyp, nypmx
		integer, intent(in)                                 :: nvp, kstrt
		real, intent(in)                                    :: L_PML
		real, intent(in)                                    :: n_cond_PML
		real, intent(in)                                    :: ci
		real, dimension(2), intent(in)                      :: delta
		real, dimension(nxe), intent(in)                    :: x
        real, dimension(nypmx), intent(in)                  :: yp
! output : _ sigma PML conductivity array : sigma(1,i,j) = sigma_x(x(i))
!                                           sigma(2,i,j) = sigma_y(y(j))
!          _ allocate the PML E / B field arrays vpml_exyz and vpml_bxyz in the Fourier space
!            exemple : vpml_exyz(1,:,:) = Exy(:,:),
!                      vpml_exyz(2,:,:) = Eyx(:,:),
!                      vpml_exyz(2,:,:) = Ezx(:,:) and
!                      vpml_exyz(2,:,:) = Ezy(:,:).
		real, intent(inout)                                 :: ax,ay,dt
		real, dimension(:,:,:), allocatable, intent(out)    :: sigma
		complex, dimension(:,:,:), allocatable, intent(out) :: vpml_exyz, vpml_bxyz
		complex, dimension(:,:), allocatable, intent(out)   :: vpml_exyz_corr, vpml_bxyz_corr
! local variables
		real               :: sigma_m
!         
! Find the optimal maximum value of the PML magnetic and electric conductivity
! according to Computational electrodynamics, the FDTD method, A. Taflove and 
! S C Hagness, Eq. (7.62) and (7.66)
		sigma_m = 0.8 * real(n_cond_PML + 1) / ci
! More general formula for getting R=10^-15 in theory at normal incidence
		!sigma_m = 15.*log(10.)*real(n_cond_PML + 1) / (2.*ci*L_PML)
! Resolve the damping time of the PML: sigma_m*dt <= 1 (the damping is
! applied implicitly, f/(1 + sigma dt), so this is for accuracy, not
! stability).  This was dt = min(dt,dt/sigma_m), which mixes units and cut
! dt by sigma_m (3.6 for n_cond_PML = 3.5) in every run with a PML.
		dt = min(dt,1./sigma_m)
! Setup PML conductivity
        allocate(sigma(2,nxe,nypmx))
        call setup_sigma(sigma,ax,ay,dt,x,yp,delta,sigma_m,L_PML,n_cond_PML,&
	                     nx,ny,nxe,nyp,nypmx,BCx,BCy,FDTD,nvp,kstrt)
! Allocate PML EM fields
        allocate(vpml_exyz(4,nye,kxp),vpml_bxyz(4,nye,kxp))
        allocate(vpml_exyz_corr(4,4),vpml_bxyz_corr(4,4))
!
    end subroutine setup_pml
	
	!> @brief Smooth filter used by the alternative (filter_new) PML conductivity
	!> profile.
	!>
	!> @details Returns 1 - exp(-ln2*(2*(x - xm)/(L_PML/2))**(2*n_cond_PML)), centred
	!> at the middle xm of the lower (side = 0) or upper (side = 1) PML layer.
	!>
	!> @param[in] n_cond_PML exponent n of the PML conductivity profile sigma(x) =
	!>        sigma_m*(|x - x_I|/L_PML)**n
	!> @param[in] L_PML thickness of the PML layers (length units)
	!> @param[in] side 0 = lower layer, 1 = upper layer
	!> @param[in] x0 lower edge of the box
	!> @param[in] x1 inner edge of the lower layer
	!> @param[in] x2 inner edge of the upper layer
	!> @param[in] x3 upper edge of the box
	!> @param[in] x position at which the filter is evaluated
	!>
	!> @return filter value between 0 and 1
	elemental function filter(n_cond_PML,L_PML,side,x0,x1,x2,x3,x)
		implicit none
		integer, intent(in) :: side
		real, intent(in)    :: n_cond_PML, L_PML, x0, x1, x2, x3, x
		real                :: filter
! locals 
		real :: pi, dx, xm
!
		pi = 3.14159265359
		dx = L_PML/2.
		if (side == 0) then
! 			filter = sin(0.5*pi*(x-x0)/x1)
!			filter = 1. - exp(-(4.**n_cond_PML)*log(2.)*(     x/dx)**(2.*n_cond_PML))
			xm = 0.5*L_PML
			filter = 1. - exp(-log(2.)*(2.*(x-xm)/dx)**(2.*n_cond_PML))
		else if (side == 1) then
! 			filter = cos(0.5*pi*(x-x2)/x1)
! 			filter = 1. - exp(-(4.**n_cond_PML)*log(2.)*((x-x3)/dx)**(2.*n_cond_PML))
			xm = x3 - (0.5*L_PML)
			filter = 1. - exp(-log(2.)*(2.*(x-xm)/dx)**(2.*n_cond_PML))
		end if
	end function filter
	
	!> @brief Setup the PNL conductivity sigma in the real space
	!>
	!> @param[out] sigma PML conductivity: sigma(1,i,j) = sigma_x(x(i)), sigma(2,i,j)
	!>        = sigma_y(yp(j))
	!> @param[in] ax half-width of the Gaussian particle shape in x (smoothing
	!>        length)
	!> @param[in] ay half-width of the Gaussian particle shape in y (smoothing
	!>        length)
	!> @param[in] dt time step
	!> @param[in] x x(i) = (i-1)*delta(1), position of grid point i in x (size nx+2)
	!> @param[in] yp yp(j) = y(j+noff), y position of local grid point j of this
	!>        partition
	!> @param[in] delta delta(1), delta(2) = cell size in x and y
	!> @param[in] sigma_m maximum PML conductivity
	!> @param[in] L_PML thickness of the PML layers (length units)
	!> @param[in] n_cond_PML exponent n of the PML conductivity profile sigma(x) =
	!>        sigma_m*(|x - x_I|/L_PML)**n
	!> @param[in] nx number of grid points (cells) in x
	!> @param[in] ny number of grid points (cells) in y
	!> @param[in] nxe first dimension of real-space arrays, nx + 2 (includes guard
	!>        cells)
	!> @param[in] nyp number of primary (complete) grid points in y in this particle
	!>        partition
	!> @param[in] nypmx maximum size of the particle partition in y, including guard
	!>        cells
	!> @param[in] BCx field boundary condition in x: 1 = periodic, 0 = absorbing
	!>        (PML)
	!> @param[in] BCy field boundary condition in y: 1 = periodic, 0 = absorbing
	!>        (PML)
	!> @param[in] FDTD Maxwell solver: 0 = spectral (pseudo-spectral), N \> 0 =
	!>        emulate an N-th order finite-difference (Yee) scheme
	!> @param[in] nvp number of MPI processes
	!> @param[in] kstrt starting data block number, i.e. MPI rank + 1
	subroutine setup_sigma(sigma,ax,ay,dt,x,yp,delta,sigma_m,L_PML,n_cond_PML,&
	                       nx,ny,nxe,nyp,nypmx,BCx,BCy,FDTD,nvp,kstrt)
! this subroutine setup the PNL conductivity sigma in the real space
! sigma(1,i,j) = sigma_x(x(i)) and sigma(2,i,j) = sigma_y(y(j))
		implicit none
! inputs
		integer, intent(in)                :: nx, ny, nxe, nyp, nypmx
		integer, intent(in)                :: BCx, BCy, FDTD, nvp, kstrt
		real, intent(in)                   :: ax, ay, dt, sigma_m, L_PML, n_cond_PML
		real, dimension(nxe), intent(in)   :: x
		real, dimension(nypmx), intent(in) :: yp
		real, dimension(2), intent(in)     :: delta
!outputs
        real, dimension(2,nxe,nypmx), intent(out) :: sigma
!locals
		integer                      :: i, j, dim, filtre, filter_new, polynomial, ii, jj
		real                         :: x0, y0, x1, x2, x3, y1, y2, y3
		real                         :: tguard, S0, norm, pi, bx, by, ft
		real, dimension(2,nxe,nypmx) :: sigma_s
!
		sigma  = 0.
		x0 = 0.
		y0 = 0.
        x1 = L_PML
        y1 = L_PML
        x3 = real(nx)*delta(1)
        y3 = real(ny)*delta(2)
        x2 = x3 - L_PML
        y2 = y3 - L_PML
        filter_new = 0
        polynomial = 1
        filtre     = polynomial
        select case (filtre)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case (0)
! Case PML along x only
		if ((BCx == 0) .and. (BCy ==1)) then
			!$OMP PARALLEL DO PRIVATE(i,j,ft)
			do j=1,nyp,1
				do i=1,nx,1
					if      ( (x(i) .le. x1) .and. (x(i) .ne. x0) ) then
						ft = filter(n_cond_PML,L_PML,0,x0,x1,x2,x3,x(i))
						sigma(1,i,j) = ( 1. - ft ) / ( dt * ft )
					else if ( (x(i) .ge. x2) .and. (x(i) .ne. x3) ) then
						ft = filter(n_cond_PML,L_PML,1,x0,x1,x2,x3,x(i))
						sigma(1,i,j) = ( 1. - ft ) / ( dt * ft )
					else
						sigma(1,i,j) = 0.
					end if
				end do
			end do
			!$END OMP PARALLEL DO
		end if
! Case PML along y only
		if ((BCx == 1) .and. (BCy ==0)) then
			!$OMP PARALLEL DO PRIVATE(i,j,ft)
			do j=1,nyp,1
				do i=1,nx,1
					if      ( (yp(j) .le. y1) .and. (yp(j) .ne. y0) ) then
						ft = filter(n_cond_PML,L_PML,0,y0,y1,y2,y3,yp(j))
						sigma(2,i,j) = ( 1. - ft ) / ( dt * ft )
					else if ( (yp(j) .ge. y2) .and. (yp(j) .ne. y3) ) then
						ft = filter(n_cond_PML,L_PML,1,y0,y1,y2,y3,yp(j))
						sigma(2,i,j) = ( 1. - ft ) / ( dt * ft )
					else
						sigma(2,i,j) = 0.
					end if
				end do
			end do
			!$END OMP PARALLEL DO
		end if
! Case PML along x and y
		if ((BCx == 0) .and. (BCy ==0)) then
			!$OMP PARALLEL DO PRIVATE(i,j,ft)
			do j=1,nyp,1
				do i=1,nx+1,1
! 					if      ( (x(i) .le. x1) .and. (x(i) .ne. x0) ) then
					if      ( (x(i) .le. x3/2.) ) then
						ft = filter(n_cond_PML,L_PML,0,x0,x1,x2,x3,x(i))
						sigma(1,i,j)     = ( 1. - ft ) / ( dt * ft )
! 						if      ( (yp(j) .le. y1) .and. (yp(j) .ne. y0) )then
						if      ( (yp(j) .le. y3/2.) )then
							ft = filter(n_cond_PML,L_PML,0,y0,y1,y2,y3,yp(j))
							sigma(2,i,j) = ( 1. - ft ) / ( dt * ft )
! 						else if ( (yp(j) .ge. y2) .and. (yp(j) .ne. y3) )then
						else if ( (yp(j) .gt. y3/2.) )then
							ft = filter(n_cond_PML,L_PML,1,y0,y1,y2,y3,yp(j))
							sigma(2,i,j) = ( 1. - ft ) / ( dt * ft )
						end if
! 					else if ( (x(i) .ge. x2) .and. (x(i) .ne. x3) ) then
					else if ( ( x(i) .gt. x3/2.) ) then
						ft = filter(n_cond_PML,L_PML,1,x0,x1,x2,x3,x(i))
						sigma(1,i,j)     = ( 1. - ft ) / ( dt * ft )
! 						if      ( (yp(j) .le. y1) .and. (yp(j) .ne. y0) )then
						if      ( (yp(j) .le. y3/2.) )then
							ft = filter(n_cond_PML,L_PML,0,y0,y1,y2,y3,yp(j))
							sigma(2,i,j) = ( 1. - ft ) / ( dt * ft )
! 						else if ( (yp(j) .ge. y2) .and. (yp(j) .ne. y3) )then
						else if ( (yp(j) .gt. y3/2.) )then
							ft = filter(n_cond_PML,L_PML,1,y0,y1,y2,y3,yp(j))
							sigma(2,i,j) = ( 1. - ft ) / ( dt * ft )
						end if
					else
! 						if      ( (yp(j) .le. y1) .and. (yp(j) .ne. y0) )then
						if      ( (yp(j) .le. y3/2.) )then
							ft = filter(n_cond_PML,L_PML,0,y0,y1,y2,y3,yp(j))
							sigma(2,i,j) = ( 1. - ft ) / ( dt * ft )
! 						else if ( (yp(j) .ge. y2) .and. (yp(j) .ne. y3) )then
						else if ( (yp(j) .gt. y3/2.) )then
							ft = filter(n_cond_PML,L_PML,1,y0,y1,y2,y3,yp(j))
							sigma(2,i,j) = ( 1. - ft ) / ( dt * ft )
						end if
					end if
				end do
			end do
			!$END OMP PARALLEL DO
		end if
		!$OMP PARALLEL DO PRIVATE(i)
		do i=1,nx,1
			if (kstrt == 1  ) sigma(2,i,1  ) = sigma(2,i,2    )
			if (kstrt == nvp) sigma(2,i,nyp) = sigma(2,i,nyp-1)
		end do
		!$OMP END PARALLEL DO
		!$OMP PARALLEL DO PRIVATE(j)
		do j=1,nyp,1
			sigma(1,1 ,j) = sigma(1,2   ,j)
			sigma(1,nx,j) = sigma(1,nx-1,j)
		end do
		!$OMP END PARALLEL DO
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case (1)
! Case PML along x only
		if ((BCx == 0) .and. (BCy ==1)) then
			!$OMP PARALLEL DO PRIVATE(i,j)
			do j=1,nyp,1
				do i=1,nx,1
					if (x(i) .le. x1) then
						sigma(1,i,j) = sigma_m * (((x1-x(i))/L_PML)**n_cond_PML)
					else if (x(i) .ge. x2) then
						sigma(1,i,j) = sigma_m * (((x(i)-x2)/L_PML)**n_cond_PML)
					else
						sigma(1,i,j) = 0.
					end if
				end do
			end do
			!$END OMP PARALLEL DO
		end if
! Case PML along y only
		if ((BCx == 1) .and. (BCy ==0)) then
			!$OMP PARALLEL DO PRIVATE(i,j)
			do j=1,nyp,1
				do i=1,nx,1
					if (yp(j) .le. y1) then
						sigma(2,i,j) = sigma_m * (((y1-yp(j))/L_PML)**n_cond_PML)
					else if (yp(j) .ge. y2) then
						sigma(2,i,j) = sigma_m * (((yp(j)-y2)/L_PML)**n_cond_PML)
					else
						sigma(2,i,j) = 0.
					end if
				end do
			end do
			!$END OMP PARALLEL DO
		end if
! Case PML along x and y
		if ((BCx == 0) .and. (BCy ==0)) then
			!$OMP PARALLEL DO PRIVATE(i,j)
			do j=1,nyp,1
				do i=1,nx+1,1
					if (x(i) .le. x1) then
						sigma(1,i,j) = sigma_m * (((x1-x(i))/L_PML)**n_cond_PML)
						if (yp(j) .le. y1) then
							sigma(2,i,j) = sigma_m * (((y1-yp(j))/L_PML)**n_cond_PML)
						else if (yp(j) .ge. y2) then
							sigma(2,i,j) = sigma_m * (((yp(j)-y2)/L_PML)**n_cond_PML)
						end if
					else if (x(i) .ge. x2) then
						sigma(1,i,j) = sigma_m * (((x(i)-x2)/L_PML)**n_cond_PML)
						if (yp(j) .le. y1) then
							sigma(2,i,j) = sigma_m * (((y1-yp(j))/L_PML)**n_cond_PML)
						else if (yp(j) .ge. y2) then
							sigma(2,i,j) = sigma_m * (((yp(j)-y2)/L_PML)**n_cond_PML)
						end if
					else
						if (yp(j) .le. y1) then
							sigma(2,i,j) = sigma_m * (((y1-yp(j))/L_PML)**n_cond_PML)
						else if (yp(j) .ge. y2) then
							sigma(2,i,j) = sigma_m * (((yp(j)-y2)/L_PML)**n_cond_PML)
						end if
					end if
				end do
			end do
			!$END OMP PARALLEL DO
		end if
        end select
        ! Filtering
!         pi = 3.14159265359
!         bx = .912871
!         by = .912871
!         norm =        ((2.*pi)**(-0.5)) / bx
!         norm = norm * ((2.*pi)**(-0.5)) / by
!         do dim=1,2,1
! 			do j=1,nyp,1
! 				do i=1,nx,1
! 						sigma_s(dim,i,j) = 0.
! 						do jj=1,nyp,1
! 							do ii=1,nx,1
! 								S0 = norm * exp(-0.5 * ( (( x(ii)- x(i))/bx)**2. ) )
! 								S0 = S0   * exp(-0.5 * ( ((yp(jj)-yp(j))/by)**2. ) )
! 		! 						print*,'S0=',S0
! 								sigma_s(dim,i,j) = sigma_s(dim,i,j) +  ( sigma(dim,ii,j) * S0 * delta(1) * delta(2) )
! 		! 						print*,'sigma_s',sigma_s
! 							end do
! 						end do
! 						sigma(dim,i,j) = sigma_s(dim,i,j)
! 				end do
! 			end do
!         end do
        do j=1,nyp,1
			do dim = 1,2,1
				sigma(dim,nx+1,j) = sigma(dim,1,j)
				sigma(dim,nx+2,j) = sigma(dim,1,j)
			end do
		end do
        call wmpncguard2(sigma,nyp,tguard,nx,kstrt,nvp)
	end subroutine setup_sigma
    
    !> @brief Copy the initial Darwin electromagnetic fields at t = 0 in the PML
    !> field arrays
    !>
    !> @param[out] vpml_exyz split PML electric field in Fourier space: (1) = Exy,
    !>        (2) = Eyx, (3) = Ezx, (4) = Ezy
    !> @param[out] vpml_bxyz split PML magnetic field in Fourier space: (1) = Bxy,
    !>        (2) = Byx, (3) = Bzx, (4) = Bzy
    !> @param[out] vpml_exyz_corr special Fourier modes of the split PML electric
    !>        field, vpml_exyz_corr(1:4,1:4)
    !> @param[out] vpml_bxyz_corr special Fourier modes of the split PML magnetic
    !>        field, vpml_bxyz_corr(1:4,1:4)
    !> @param[in] exyz transverse electric field in Fourier space, exyz(1:3,nye,kxp)
    !> @param[in] bxyz magnetic field in Fourier space, bxyz(1:3,nye,kxp)
    !> @param[in] nye first dimension of Fourier-space field arrays, ny + 2
    !> @param[in] kxp number of complex grid points in x in each Fourier-space
    !>        partition, (nx/2 - 1)/nvp + 1
    !> @param[in] nyh ny/2 (at least 1)
    subroutine mpmaxwel2pml_init(vpml_exyz,vpml_bxyz,vpml_exyz_corr,vpml_bxyz_corr,&
                                 exyz,bxyz,nye,kxp,nyh)
! This subroutine copy the initial Darwin electromagnetic fields at t = 0 in the 
! PML field arrays
		implicit none
! input
		integer, intent(in)                        :: nye, kxp, nyh
		complex, dimension(3,nye,kxp), intent(in)  :: exyz, bxyz
! output 
		complex, dimension(4,nye,kxp), intent(out) :: vpml_exyz, vpml_bxyz
		complex, dimension(4,4), intent(out)       :: vpml_exyz_corr, vpml_bxyz_corr
! locals
		integer :: q, p, q1, dim
!
		!$OMP PARALLEL DO PRIVATE(q,p)
		do p =1,kxp,1
			do q=1,nye,1
				! Exy / Bxy component
				vpml_exyz(1,q,p) =     exyz(1,q,p)
				vpml_bxyz(1,q,p) =     bxyz(1,q,p)
				! Eyx / Byx component
				vpml_exyz(2,q,p) =     exyz(2,q,p)
				vpml_bxyz(2,q,p) =     bxyz(2,q,p)
				! Ezx / Bzx component
				vpml_exyz(3,q,p) = 0.5*exyz(3,q,p)
				vpml_bxyz(3,q,p) = 0.5*bxyz(3,q,p)
				! Ezy / Bzy component
				vpml_exyz(4,q,p) = 0.5*exyz(3,q,p)
				vpml_bxyz(4,q,p) = 0.5*bxyz(3,q,p)
			end do
		end do
		!$OMP END PARALLEL DO
		q1 = nyh + 1
		do dim = 1,4,1
			! mode (kx,ky) = (0,0) :
			vpml_exyz_corr(1,dim) = cmplx(real(vpml_exyz(dim,1,1)),0.0)
			vpml_bxyz_corr(1,dim) = cmplx(real(vpml_bxyz(dim,1,1)),0.0)
			! mode (kx,ky) = (pi/delta_x,0) :
			vpml_exyz_corr(2,dim) = cmplx(aimag(vpml_exyz(dim,1,1)),0.0)
			vpml_bxyz_corr(2,dim) = cmplx(aimag(vpml_bxyz(dim,1,1)),0.0)
			! mode (kx,ky) = (0,pi/delta_y) :
			vpml_exyz_corr(3,dim) = cmplx(real(vpml_exyz(dim,q1,1)),0.0)
			vpml_bxyz_corr(3,dim) = cmplx(real(vpml_bxyz(dim,q1,1)),0.0)
			! mode (kx,ky) = (pi/delta_x,pi/delta_y) :
			vpml_exyz_corr(4,dim) = cmplx(aimag(vpml_exyz(dim,q1,1)),0.0)
			vpml_bxyz_corr(4,dim) = cmplx(aimag(vpml_bxyz(dim,q1,1)),0.0)
		end do
    end subroutine mpmaxwel2pml_init
    
    !> @brief Advances the electromagnetic fields by one time step with PML absorbing
    !> layers.
    !>
    !> @details Calls mpmaxwel2pml_implicit (pml_scheme = 1) or mpmaxwel2pml_yee
    !> (otherwise).  On return exyz and bxyz hold the recombined fields of the whole
    !> box (physical region and layers).
    !>
    !> @param[in] pml_scheme PML time integration: 0 = Yee-like scheme, 1 = fully
    !>        implicit scheme
    !> @param[in] ndim number of field components (3)
    !> @param[in] nx number of grid points (cells) in x
    !> @param[in] nxe first dimension of real-space arrays, nx + 2 (includes guard
    !>        cells)
    !> @param[in] ny number of grid points (cells) in y
    !> @param[in] nye first dimension of Fourier-space field arrays, ny + 2
    !> @param[in] nyp number of primary (complete) grid points in y in this particle
    !>        partition
    !> @param[in] nypmx maximum size of the particle partition in y, including guard
    !>        cells
    !> @param[in] nxhy max(nx/2, ny), size of the bit-reverse table mixup
    !> @param[in] nxyh max(nx, ny)/2, size of the sine/cosine table sct
    !> @param[in] nyh ny/2 (at least 1)
    !> @param[in] kxp number of complex grid points in x in each Fourier-space
    !>        partition, (nx/2 - 1)/nvp + 1
    !> @param[in] kyp number of grid points in y in each uniform field partition, (ny
    !>        - 1)/nvp + 1
    !> @param[in] nvp number of MPI processes
    !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
    !> @param[in] noff lowermost global grid point (in y) of this particle partition
    !> @param[in] BCx field boundary condition in x: 1 = periodic, 0 = absorbing
    !>        (PML)
    !> @param[in] BCy field boundary condition in y: 1 = periodic, 0 = absorbing
    !>        (PML)
    !> @param[in] L_PML thickness of the PML layers (length units)
    !> @param[in] ax half-width of the Gaussian particle shape in x (smoothing
    !>        length)
    !> @param[in] ay half-width of the Gaussian particle shape in y (smoothing
    !>        length)
    !> @param[in] affp normalization constant of the field solvers (cell area /
    !>        (macro particles per cell * den_me))
    !> @param[in] ci reciprocal of the speed of light, 1/c
    !> @param[in] dt time step
    !> @param[in] kx kx(i) = 2*pi*(i-1)/(nx*delta(1)), wavenumbers in x
    !> @param[in] ky ky(j) = 2*pi*(j-1)/(ny*delta(2)), wavenumbers in y
    !> @param[in] x x(i) = (i-1)*delta(1), position of grid point i in x (size nx+2)
    !> @param[in] yp yp(j) = y(j+noff), y position of local grid point j of this
    !>        partition
    !> @param[in] delta delta(1), delta(2) = cell size in x and y
    !> @param[in] sigma PML conductivity: sigma(1,i,j) = sigma_x(x(i)), sigma(2,i,j)
    !>        = sigma_y(yp(j))
    !> @param[in] ffc form factor array: real part = potential Green's function g(k),
    !>        imaginary part = particle shape factor s(k)
    !> @param[in] cut current density in Fourier space
    !> @param[in,out] nterf number of shifts required by the field manager (0 =
    !>        search)
    !> @param[in,out] ierr error flag (0 = no error)
    !> @param[in,out] mixup bit-reversed address table for the FFT
    !> @param[in,out] wm magnetic field energy
    !> @param[in,out] wf transverse electric field energy
    !> @param[in,out] tfield accumulated time spent in the field solver
    !> @param[in,out] tfmov accumulated time spent moving fields between partitions
    !> @param[in,out] tguard accumulated time spent in guard-cell operations
    !> @param[in,out] tfft tfft(1) = accumulated FFT time, tfft(2) = accumulated
    !>        transpose time
    !> @param[in,out] vpml_exyz split PML electric field in Fourier space: (1) = Exy,
    !>        (2) = Eyx, (3) = Ezx, (4) = Ezy
    !> @param[in,out] vpml_bxyz split PML magnetic field in Fourier space: (1) = Bxy,
    !>        (2) = Byx, (3) = Bzx, (4) = Bzy
    !> @param[in] FDTD Maxwell solver: 0 = spectral (pseudo-spectral), N \> 0 =
    !>        emulate an N-th order finite-difference (Yee) scheme
    !> @param[in,out] vpml_exyz_corr special Fourier modes of the split PML electric
    !>        field, vpml_exyz_corr(1:4,1:4)
    !> @param[in,out] vpml_bxyz_corr special Fourier modes of the split PML magnetic
    !>        field, vpml_bxyz_corr(1:4,1:4)
    !> @param[in,out] sct sine/cosine table for the FFT
    !> @param[in,out] exyz transverse electric field in Fourier space,
    !>        exyz(1:3,nye,kxp)
    !> @param[in,out] bxyz magnetic field in Fourier space, bxyz(1:3,nye,kxp)
    !> @param[in] wescx time-integrated field energy escaping through the PML
    !>        interfaces normal to x (\> 0 activates the PML along x)
    !> @param[in] wescy time-integrated field energy escaping through the PML
    !>        interfaces normal to y (\> 0 activates the PML along y)
    !> @param[in,out] wfppml transverse electric field energy in the PML layers (this
    !>        MPI process)
    !> @param[in,out] wmppml magnetic field energy in the PML layers (this MPI
    !>        process)
    !> @param[in,out] wfpdump time-integrated electric energy absorbed in the PML
    !>        layers (this MPI process)
    !> @param[in,out] wmpdump time-integrated magnetic energy absorbed in the PML
    !>        layers (this MPI process)
    subroutine mpmaxwel2pml(pml_scheme,ndim,nx,nxe,ny,nye,nyp,nypmx,nxhy,nxyh,nyh,kxp,kyp,&
	                        nvp,kstrt,noff,BCx,BCy,L_PML,ax,ay,affp,ci,dt,kx,ky,x,yp,delta,sigma,&
	                        ffc,cut,nterf,ierr,mixup,wm,wf,tfield,tfmov,tguard,&
	                        tfft,vpml_exyz,vpml_bxyz,FDTD,vpml_exyz_corr,vpml_bxyz_corr,&
	  	                    sct,exyz,bxyz,wescx,wescy,wfppml,wmppml,wfpdump,wmpdump)
	    implicit none
! input :
	    integer, intent(in) 				     		:: pml_scheme, ndim
	    integer, intent(in)			    	     		:: nx, nxe
	    integer, intent(in) 				     		:: ny, nye, nyp, nypmx 
	    integer, intent(in) 				     		:: nxhy, nxyh, nyh
	    integer, intent(in) 				     		:: kxp, kyp
	    integer, intent(in) 				     		:: nvp, kstrt, noff
	    integer, intent(in)                      		:: BCx, BCy, FDTD
	    real, intent(in)                         		:: L_PML, ax, ay, affp, ci, dt   
	    real, dimension(nxe), intent(in)           		:: kx
	    real, dimension(nye), intent(in)           		:: ky
	    real, dimension(nxe), intent(in)                :: x
        real, dimension(nypmx), intent(in)              :: yp
	    real, dimension(2), intent(in)           		:: delta
	    real, dimension(2,nxe,nypmx), intent(in) 		:: sigma
        complex, dimension(nyh,kxp), intent(in)         :: ffc
        complex, dimension(ndim,nye,kxp), intent(in)    :: cut
! in/output
		integer, intent(inout)                          :: nterf, ierr 
		integer, dimension(nxhy), intent(inout)         :: mixup
		complex, dimension(nxyh), intent(inout)         :: sct
		real, intent(inout)                             :: wm, wf 
        real, intent(inout)                             :: tfield, tfmov, tguard
	    real, dimension(2), intent(inout)               :: tfft
	    complex, dimension(4,nye,kxp), intent(inout)    :: vpml_exyz, vpml_bxyz 
	    complex, dimension(4,4), intent(inout)          :: vpml_exyz_corr, vpml_bxyz_corr 
	    complex, dimension(ndim,nye,kxp), intent(inout) :: exyz, bxyz
	    real, intent(in)                                :: wescx,wescy
	    real, intent(inout)                             :: wfppml, wmppml
	    real, intent(inout)                             :: wfpdump, wmpdump
! locals
		integer, parameter :: fully_implicit = 1
!
    	if (pml_scheme == fully_implicit) then
    		call mpmaxwel2pml_implicit(ndim,nx,nxe,ny,nye,nyp,nypmx,nxhy,nxyh,nyh,kxp,kyp,&
	                                   nvp,kstrt,noff,BCx,BCy,L_PML,ax,ay,affp,ci,dt,kx,ky,x,yp,delta,sigma,&
	                                   ffc,cut,nterf,ierr,mixup,wm,wf,tfield,tfmov,tguard,&
	                                   tfft,vpml_exyz,vpml_bxyz,FDTD,vpml_exyz_corr,vpml_bxyz_corr,&
	                                   sct,exyz,bxyz,wescx,wescy,wfppml,wmppml,wfpdump,wmpdump)
    	else
    		call mpmaxwel2pml_yee(ndim,nx,nxe,ny,nye,nyp,nypmx,nxhy,nxyh,nyh,kxp,kyp,&
	                              nvp,kstrt,noff,BCx,BCy,L_PML,ax,ay,affp,ci,dt,kx,ky,x,yp,delta,sigma,&
	                              ffc,cut,nterf,ierr,mixup,wm,wf,tfield,tfmov,tguard,&
	                              tfft,vpml_exyz,vpml_bxyz,FDTD,vpml_exyz_corr,vpml_bxyz_corr,&
	                              sct,exyz,bxyz,wescx,wescy,wfppml,wmppml,wfpdump,wmpdump)
    	end if
    end subroutine mpmaxwel2pml
    
    !> @brief PML field update, implicit absorption scheme.
    !>
    !> @details Advances the split PML fields in Fourier space (B by a half step, E
    !> by a full step, B by a half step), transforming them to real space after each
    !> stage to apply the absorption (mpdumppml_*) and to update the energy in the
    !> layers (update_energy), then rebuilds exyz and bxyz with mpupdatefields.
    !>
    !> @param[in] ndim number of field components (3)
    !> @param[in] nx number of grid points (cells) in x
    !> @param[in] nxe first dimension of real-space arrays, nx + 2 (includes guard
    !>        cells)
    !> @param[in] ny number of grid points (cells) in y
    !> @param[in] nye first dimension of Fourier-space field arrays, ny + 2
    !> @param[in] nyp number of primary (complete) grid points in y in this particle
    !>        partition
    !> @param[in] nypmx maximum size of the particle partition in y, including guard
    !>        cells
    !> @param[in] nxhy max(nx/2, ny), size of the bit-reverse table mixup
    !> @param[in] nxyh max(nx, ny)/2, size of the sine/cosine table sct
    !> @param[in] nyh ny/2 (at least 1)
    !> @param[in] kxp number of complex grid points in x in each Fourier-space
    !>        partition, (nx/2 - 1)/nvp + 1
    !> @param[in] kyp number of grid points in y in each uniform field partition, (ny
    !>        - 1)/nvp + 1
    !> @param[in] nvp number of MPI processes
    !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
    !> @param[in] noff lowermost global grid point (in y) of this particle partition
    !> @param[in] BCx field boundary condition in x: 1 = periodic, 0 = absorbing
    !>        (PML)
    !> @param[in] BCy field boundary condition in y: 1 = periodic, 0 = absorbing
    !>        (PML)
    !> @param[in] L_PML thickness of the PML layers (length units)
    !> @param[in] ax half-width of the Gaussian particle shape in x (smoothing
    !>        length)
    !> @param[in] ay half-width of the Gaussian particle shape in y (smoothing
    !>        length)
    !> @param[in] affp normalization constant of the field solvers (cell area /
    !>        (macro particles per cell * den_me))
    !> @param[in] ci reciprocal of the speed of light, 1/c
    !> @param[in] dt time step
    !> @param[in] kx kx(i) = 2*pi*(i-1)/(nx*delta(1)), wavenumbers in x
    !> @param[in] ky ky(j) = 2*pi*(j-1)/(ny*delta(2)), wavenumbers in y
    !> @param[in] x x(i) = (i-1)*delta(1), position of grid point i in x (size nx+2)
    !> @param[in] yp yp(j) = y(j+noff), y position of local grid point j of this
    !>        partition
    !> @param[in] delta delta(1), delta(2) = cell size in x and y
    !> @param[in] sigma PML conductivity: sigma(1,i,j) = sigma_x(x(i)), sigma(2,i,j)
    !>        = sigma_y(yp(j))
    !> @param[in] ffc form factor array: real part = potential Green's function g(k),
    !>        imaginary part = particle shape factor s(k)
    !> @param[in] cut current density in Fourier space
    !> @param[in,out] nterf number of shifts required by the field manager (0 =
    !>        search)
    !> @param[in,out] ierr error flag (0 = no error)
    !> @param[in,out] mixup bit-reversed address table for the FFT
    !> @param[in,out] wm magnetic field energy
    !> @param[in,out] wf transverse electric field energy
    !> @param[in,out] tfield accumulated time spent in the field solver
    !> @param[in,out] tfmov accumulated time spent moving fields between partitions
    !> @param[in,out] tguard accumulated time spent in guard-cell operations
    !> @param[in,out] tfft tfft(1) = accumulated FFT time, tfft(2) = accumulated
    !>        transpose time
    !> @param[in,out] vpml_exyz split PML electric field in Fourier space: (1) = Exy,
    !>        (2) = Eyx, (3) = Ezx, (4) = Ezy
    !> @param[in,out] vpml_bxyz split PML magnetic field in Fourier space: (1) = Bxy,
    !>        (2) = Byx, (3) = Bzx, (4) = Bzy
    !> @param[in] FDTD Maxwell solver: 0 = spectral (pseudo-spectral), N \> 0 =
    !>        emulate an N-th order finite-difference (Yee) scheme
    !> @param[in,out] vpml_exyz_corr special Fourier modes of the split PML electric
    !>        field, vpml_exyz_corr(1:4,1:4)
    !> @param[in,out] vpml_bxyz_corr special Fourier modes of the split PML magnetic
    !>        field, vpml_bxyz_corr(1:4,1:4)
    !> @param[in,out] sct sine/cosine table for the FFT
    !> @param[in,out] exyz transverse electric field in Fourier space,
    !>        exyz(1:3,nye,kxp)
    !> @param[in,out] bxyz magnetic field in Fourier space, bxyz(1:3,nye,kxp)
    !> @param[in] wescx time-integrated field energy escaping through the PML
    !>        interfaces normal to x (\> 0 activates the PML along x)
    !> @param[in] wescy time-integrated field energy escaping through the PML
    !>        interfaces normal to y (\> 0 activates the PML along y)
    !> @param[in,out] wfppml transverse electric field energy in the PML layers (this
    !>        MPI process)
    !> @param[in,out] wmppml magnetic field energy in the PML layers (this MPI
    !>        process)
    !> @param[in,out] wfpdump time-integrated electric energy absorbed in the PML
    !>        layers (this MPI process)
    !> @param[in,out] wmpdump time-integrated magnetic energy absorbed in the PML
    !>        layers (this MPI process)
    subroutine mpmaxwel2pml_implicit(ndim,nx,nxe,ny,nye,nyp,nypmx,nxhy,nxyh,nyh,kxp,kyp,&
	                                 nvp,kstrt,noff,BCx,BCy,L_PML,ax,ay,affp,ci,dt,kx,ky,x,yp,delta,sigma,&
	                                 ffc,cut,nterf,ierr,mixup,wm,wf,tfield,tfmov,tguard,&
	                                 tfft,vpml_exyz,vpml_bxyz,FDTD,vpml_exyz_corr,vpml_bxyz_corr,&
	                                 sct,exyz,bxyz,wescx,wescy,wfppml,wmppml,wfpdump,wmpdump)
	    implicit none
! input :
	    integer, intent(in) 				     		:: ndim
	    integer, intent(in)			    	     		:: nx, nxe
	    integer, intent(in) 				     		:: ny, nye, nyp, nypmx 
	    integer, intent(in) 				     		:: nxhy, nxyh, nyh
	    integer, intent(in) 				     		:: kxp, kyp
	    integer, intent(in) 				     		:: nvp, kstrt, noff
	    integer, intent(in)                      		:: BCx, BCy, FDTD
	    real, intent(in)                         		:: L_PML, ax, ay, affp, ci, dt   
	    real, dimension(nxe), intent(in)           		:: kx
	    real, dimension(nye), intent(in)           		:: ky
	    real, dimension(nxe), intent(in)                :: x
        real, dimension(nypmx), intent(in)              :: yp
	    real, dimension(2), intent(in)           		:: delta
	    real, dimension(2,nxe,nypmx), intent(in) 		:: sigma
        complex, dimension(nyh,kxp), intent(in)         :: ffc
        complex, dimension(ndim,nye,kxp), intent(in)    :: cut
! in/output
		integer, intent(inout)                          :: nterf, ierr 
		integer, dimension(nxhy), intent(inout)         :: mixup
		complex, dimension(nxyh), intent(inout)         :: sct
		real, intent(inout)                             :: wm, wf 
        real, intent(inout)                             :: tfield, tfmov, tguard
	    real, dimension(2), intent(inout)               :: tfft
	    complex, dimension(4,nye,kxp), intent(inout)    :: vpml_exyz, vpml_bxyz
	    complex, dimension(4,4), intent(inout)          :: vpml_exyz_corr, vpml_bxyz_corr 
	    complex, dimension(ndim,nye,kxp), intent(inout) :: exyz, bxyz
	    real, intent(in)                         		:: wescx,wescy
	    real, intent(inout)                             :: wfppml, wmppml
	    real, intent(inout)                             :: wfpdump, wmpdump 
! locals
		integer                                         :: isign
        real, dimension(4,nxe,nypmx)                    :: vpml_exyze, vpml_bxyze
        complex, dimension(4,nye,kxp)                   :: vpml_bxyz_np1
        real, dimension(4,nxe,nypmx)                    :: vpml_bxyze_np1
!
		! Update the PML B field from n to n+1/2'
		call mpmaxwelb2pml(vpml_exyz,vpml_bxyz,FDTD,vpml_exyz_corr,vpml_bxyz_corr,&
		                   cut,ffc,affp,ci,dt,wm,tfield,nx,ny,&
						   kstrt,kx,ky,ax,ay)
		! Transform the PML B field at n+1/2 to real space'
		isign = 1
		call wmpfft2rn(vpml_bxyze,vpml_bxyz,noff,nyp,isign,mixup,sct,tfft,tfmov,nx,&
					   ny,kstrt,nvp,kyp,nterf,ierr)
		call wmpncguard2(vpml_bxyze,nyp,tguard,nx,kstrt,nvp)
		! Dump the B-field at n+1/2
		if ((wescx > 0.) .or. (wescy > 0.)) then
			call mpdumppml_implicit(vpml_bxyze,wescx,wescy,sigma,dt,nx,nxe,nyp,nypmx,BCx,BCy,kstrt,nvp,tguard)
		end if
		! Transform the PML B-field at n+1/2 fields back to Fourier space'
		isign = -1
		call wmpfft2rn(vpml_bxyze,vpml_bxyz,noff,nyp,isign,mixup,sct,tfft,tfmov,nx,&
					   ny,kstrt,nvp,kyp,nterf,ierr)
		! Update the PML E field from n to n+1'
		call mpmaxwele2pml(vpml_exyz,vpml_bxyz,FDTD,vpml_exyz_corr,vpml_bxyz_corr,&
		                   cut,ffc,affp,ci,dt,wf,tfield,nx,ny,&
						   kstrt,kx,ky,ax,ay)
		! Transform the PML E field at n+1 to real space'
		isign = 1
		call wmpfft2rn(vpml_exyze,vpml_exyz,noff,nyp,isign,mixup,sct,tfft,tfmov,nx,&
					   ny,kstrt,nvp,kyp,nterf,ierr)
		call wmpncguard2(vpml_exyze,nyp,tguard,nx,kstrt,nvp)
		! Dump the E field at n+1
		if ((wescx > 0.) .or. (wescy > 0.)) then
			call mpdumppml_implicit(vpml_exyze,wescx,wescy,sigma,dt,nx,nxe,nyp,nypmx,BCx,BCy,kstrt,nvp,tguard)
		end if
		! Update the dumped electric energy wfpdump between n and n+1 and
		!        the instantaneous electric energy wfppml at n+1 in the PML layers 
		call update_energy(sigma,x,yp,vpml_exyze,BCx,BCy,L_PML,dt,delta,affp,ci,&
		                   wescx,wescy,wfppml,wfpdump,nx,ny,nyp,nxe,nypmx)
		! Transform the PML E field at n+1 back to Fourier space'
		isign = -1
		call wmpfft2rn(vpml_exyze,vpml_exyz,noff,nyp,isign,mixup,sct,tfft,tfmov,nx,&
					   ny,kstrt,nvp,kyp,nterf,ierr)
		! Update the PML B field from n+1/2 to n+1'
		call mpmaxwelb2pml(vpml_exyz,vpml_bxyz,FDTD,vpml_exyz_corr,vpml_bxyz_corr,&
		                   cut,ffc,affp,ci,dt,wm,tfield,nx,ny,&
						   kstrt,kx,ky,ax,ay)
		! Copy the B field at n+1
		call mpcopypml(vpml_bxyz,vpml_bxyz_np1,4,nye,kxp)
		! Transform the PML B field at n+1 to real space'
		isign = 1
		call wmpfft2rn(vpml_bxyze_np1,vpml_bxyz_np1,noff,nyp,isign,mixup,sct,tfft,tfmov,nx,&
					   ny,kstrt,nvp,kyp,nterf,ierr)
		call wmpncguard2(vpml_bxyze_np1,nyp,tguard,nx,kstrt,nvp)
		! Dump the B field at n+1
		if ((wescx > 0.) .or. (wescy > 0.)) then
			call mpdumppml_implicit(vpml_bxyze_np1,wescx,wescy,sigma,dt,nx,nxe,nyp,nypmx,BCx,BCy,kstrt,nvp,tguard)
		end if
		! Update the dumped magnetic energy wmpdump between n and n+1 and
		!        the instantaneous magnetic energy wmppml at n+1 in the PML layers 
		call update_energy(sigma,x,yp,vpml_bxyze_np1,BCx,BCy,L_PML,dt,delta,affp,ci,&
		                   wescx,wescy,wmppml,wmpdump,nx,ny,nyp,nxe,nypmx)
		! Transform the PML B field at n+1 back to Fourier space'
		isign = -1
		call wmpfft2rn(vpml_bxyze_np1,vpml_bxyz_np1,noff,nyp,isign,mixup,sct,tfft,tfmov,nx,&
					   ny,kstrt,nvp,kyp,nterf,ierr)
		! Update the box E and B fields from the PML E and B fields
		call mpupdatefields(exyz,bxyz,vpml_exyz,vpml_bxyz_np1,ny,nye,kxp,kstrt)
    end subroutine mpmaxwel2pml_implicit
    
    !> @brief PML field update, Yee-like absorption scheme.
    !>
    !> @details Advances the split PML fields in Fourier space (B by a half step, E
    !> by a full step, B by a half step), transforming them to real space after each
    !> stage to apply the absorption (mpdumppml_*) and to update the energy in the
    !> layers (update_energy), then rebuilds exyz and bxyz with mpupdatefields.
    !>
    !> @param[in] ndim number of field components (3)
    !> @param[in] nx number of grid points (cells) in x
    !> @param[in] nxe first dimension of real-space arrays, nx + 2 (includes guard
    !>        cells)
    !> @param[in] ny number of grid points (cells) in y
    !> @param[in] nye first dimension of Fourier-space field arrays, ny + 2
    !> @param[in] nyp number of primary (complete) grid points in y in this particle
    !>        partition
    !> @param[in] nypmx maximum size of the particle partition in y, including guard
    !>        cells
    !> @param[in] nxhy max(nx/2, ny), size of the bit-reverse table mixup
    !> @param[in] nxyh max(nx, ny)/2, size of the sine/cosine table sct
    !> @param[in] nyh ny/2 (at least 1)
    !> @param[in] kxp number of complex grid points in x in each Fourier-space
    !>        partition, (nx/2 - 1)/nvp + 1
    !> @param[in] kyp number of grid points in y in each uniform field partition, (ny
    !>        - 1)/nvp + 1
    !> @param[in] nvp number of MPI processes
    !> @param[in] kstrt starting data block number, i.e. MPI rank + 1
    !> @param[in] noff lowermost global grid point (in y) of this particle partition
    !> @param[in] BCx field boundary condition in x: 1 = periodic, 0 = absorbing
    !>        (PML)
    !> @param[in] BCy field boundary condition in y: 1 = periodic, 0 = absorbing
    !>        (PML)
    !> @param[in] L_PML thickness of the PML layers (length units)
    !> @param[in] ax half-width of the Gaussian particle shape in x (smoothing
    !>        length)
    !> @param[in] ay half-width of the Gaussian particle shape in y (smoothing
    !>        length)
    !> @param[in] affp normalization constant of the field solvers (cell area /
    !>        (macro particles per cell * den_me))
    !> @param[in] ci reciprocal of the speed of light, 1/c
    !> @param[in] dt time step
    !> @param[in] kx kx(i) = 2*pi*(i-1)/(nx*delta(1)), wavenumbers in x
    !> @param[in] ky ky(j) = 2*pi*(j-1)/(ny*delta(2)), wavenumbers in y
    !> @param[in] x x(i) = (i-1)*delta(1), position of grid point i in x (size nx+2)
    !> @param[in] yp yp(j) = y(j+noff), y position of local grid point j of this
    !>        partition
    !> @param[in] delta delta(1), delta(2) = cell size in x and y
    !> @param[in] sigma PML conductivity: sigma(1,i,j) = sigma_x(x(i)), sigma(2,i,j)
    !>        = sigma_y(yp(j))
    !> @param[in] ffc form factor array: real part = potential Green's function g(k),
    !>        imaginary part = particle shape factor s(k)
    !> @param[in] cut current density in Fourier space
    !> @param[in,out] nterf number of shifts required by the field manager (0 =
    !>        search)
    !> @param[in,out] ierr error flag (0 = no error)
    !> @param[in,out] mixup bit-reversed address table for the FFT
    !> @param[in,out] wm magnetic field energy
    !> @param[in,out] wf transverse electric field energy
    !> @param[in,out] tfield accumulated time spent in the field solver
    !> @param[in,out] tfmov accumulated time spent moving fields between partitions
    !> @param[in,out] tguard accumulated time spent in guard-cell operations
    !> @param[in,out] tfft tfft(1) = accumulated FFT time, tfft(2) = accumulated
    !>        transpose time
    !> @param[in,out] vpml_exyz split PML electric field in Fourier space: (1) = Exy,
    !>        (2) = Eyx, (3) = Ezx, (4) = Ezy
    !> @param[in,out] vpml_bxyz split PML magnetic field in Fourier space: (1) = Bxy,
    !>        (2) = Byx, (3) = Bzx, (4) = Bzy
    !> @param[in] FDTD Maxwell solver: 0 = spectral (pseudo-spectral), N \> 0 =
    !>        emulate an N-th order finite-difference (Yee) scheme
    !> @param[in,out] vpml_exyz_corr special Fourier modes of the split PML electric
    !>        field, vpml_exyz_corr(1:4,1:4)
    !> @param[in,out] vpml_bxyz_corr special Fourier modes of the split PML magnetic
    !>        field, vpml_bxyz_corr(1:4,1:4)
    !> @param[in,out] sct sine/cosine table for the FFT
    !> @param[in,out] exyz transverse electric field in Fourier space,
    !>        exyz(1:3,nye,kxp)
    !> @param[in,out] bxyz magnetic field in Fourier space, bxyz(1:3,nye,kxp)
    !> @param[in] wescx time-integrated field energy escaping through the PML
    !>        interfaces normal to x (\> 0 activates the PML along x)
    !> @param[in] wescy time-integrated field energy escaping through the PML
    !>        interfaces normal to y (\> 0 activates the PML along y)
    !> @param[in,out] wfppml transverse electric field energy in the PML layers (this
    !>        MPI process)
    !> @param[in,out] wmppml magnetic field energy in the PML layers (this MPI
    !>        process)
    !> @param[in,out] wfpdump time-integrated electric energy absorbed in the PML
    !>        layers (this MPI process)
    !> @param[in,out] wmpdump time-integrated magnetic energy absorbed in the PML
    !>        layers (this MPI process)
    subroutine mpmaxwel2pml_yee(ndim,nx,nxe,ny,nye,nyp,nypmx,nxhy,nxyh,nyh,kxp,kyp,&
	                            nvp,kstrt,noff,BCx,BCy,L_PML,ax,ay,affp,ci,dt,kx,ky,x,yp,delta,sigma,&
	                            ffc,cut,nterf,ierr,mixup,wm,wf,tfield,tfmov,tguard,&
	                            tfft,vpml_exyz,vpml_bxyz,FDTD,vpml_exyz_corr,vpml_bxyz_corr,&
	                            sct,exyz,bxyz,wescx,wescy,wfppml,wmppml,wfpdump,wmpdump)
	    implicit none
! input :
	    integer, intent(in) 				     		:: ndim
	    integer, intent(in)			    	     		:: nx, nxe
	    integer, intent(in) 				     		:: ny, nye, nyp, nypmx 
	    integer, intent(in) 				     		:: nxhy, nxyh, nyh
	    integer, intent(in) 				     		:: kxp, kyp
	    integer, intent(in) 				     		:: nvp, kstrt, noff
	    integer, intent(in)                      		:: BCx, BCy, FDTD
	    real, intent(in)                         		:: L_PML, ax, ay, affp, ci, dt   
	    real, dimension(nxe), intent(in)           		:: kx
	    real, dimension(nye), intent(in)           		:: ky
	    real, dimension(nxe), intent(in)                :: x
        real, dimension(nypmx), intent(in)              :: yp
	    real, dimension(2), intent(in)           		:: delta
	    real, dimension(2,nxe,nypmx), intent(in) 		:: sigma
        complex, dimension(nyh,kxp), intent(in)         :: ffc
        complex, dimension(ndim,nye,kxp), intent(in)    :: cut
! in/output
		integer, intent(inout)                          :: nterf, ierr 
		integer, dimension(nxhy), intent(inout)         :: mixup
		complex, dimension(nxyh), intent(inout)         :: sct
		real, intent(inout)                             :: wm, wf 
        real, intent(inout)                             :: tfield, tfmov, tguard
	    real, dimension(2), intent(inout)               :: tfft
	    complex, dimension(4,nye,kxp), intent(inout)    :: vpml_exyz, vpml_bxyz
	    complex, dimension(4,4), intent(inout)          :: vpml_exyz_corr, vpml_bxyz_corr
	    complex, dimension(ndim,nye,kxp), intent(inout) :: exyz, bxyz
	    real, intent(in)                         		:: wescx,wescy
	    real, intent(inout)                             :: wfppml, wmppml
	    real, intent(inout)                             :: wfpdump, wmpdump 
! locals
		integer                                         :: isign
        real, dimension(4,nxe,nypmx)                    :: vpml_exyze, vpml_bxyze
        complex, dimension(4,nye,kxp)                   :: vpml_bxyz_np1
        real, dimension(4,nxe,nypmx)                    :: vpml_bxyze_np1
!
		! Update the PML B field from n to n+1/2'
		call mpmaxwelb2pml(vpml_exyz,vpml_bxyz,FDTD,vpml_exyz_corr,vpml_bxyz_corr,&
		                   cut,ffc,affp,ci,dt,wm,tfield,nx,ny,&
						   kstrt,kx,ky,ax,ay)
		! Transform the PML B field at n+1/2 and the E field at n to real space'
		isign = 1
		call wmpfft2rn(vpml_bxyze,vpml_bxyz,noff,nyp,isign,mixup,sct,tfft,tfmov,nx,&
					   ny,kstrt,nvp,kyp,nterf,ierr)
		call wmpncguard2(vpml_bxyze,nyp,tguard,nx,kstrt,nvp)
		call wmpfft2rn(vpml_exyze,vpml_exyz,noff,nyp,isign,mixup,sct,tfft,tfmov,nx,&
					   ny,kstrt,nvp,kyp,nterf,ierr)
		call wmpncguard2(vpml_exyze,nyp,tguard,nx,kstrt,nvp)
		! Dump the B-field at n+1/2
		if ((wescx > 0.) .or. (wescy > 0.)) then
			call mpdumppml_yee(vpml_bxyze,vpml_exyze,wescx,wescy,sigma,dt,nx,nxe,nyp,nypmx,BCx,BCy,kstrt,nvp,tguard)
		end if
		! Transform the PML fields to Fourier space'
		isign = -1
		call wmpfft2rn(vpml_bxyze,vpml_bxyz,noff,nyp,isign,mixup,sct,tfft,tfmov,nx,&
					   ny,kstrt,nvp,kyp,nterf,ierr)
		call wmpfft2rn(vpml_exyze,vpml_exyz,noff,nyp,isign,mixup,sct,tfft,tfmov,nx,&
					   ny,kstrt,nvp,kyp,nterf,ierr)
		! Update the PML E field from n to n+1'
		call mpmaxwele2pml(vpml_exyz,vpml_bxyz,FDTD,vpml_exyz_corr,vpml_bxyz_corr,&
		                   cut,ffc,affp,ci,dt,wf,tfield,nx,ny,&
						   kstrt,kx,ky,ax,ay)
		! Transform the PML E field at n+1 and the B field at n+1/2 to real space'
		isign = 1
		call wmpfft2rn(vpml_bxyze,vpml_bxyz,noff,nyp,isign,mixup,sct,tfft,tfmov,nx,&
					   ny,kstrt,nvp,kyp,nterf,ierr)
		call wmpncguard2(vpml_bxyze,nyp,tguard,nx,kstrt,nvp)
		call wmpfft2rn(vpml_exyze,vpml_exyz,noff,nyp,isign,mixup,sct,tfft,tfmov,nx,&
					   ny,kstrt,nvp,kyp,nterf,ierr)
		call wmpncguard2(vpml_exyze,nyp,tguard,nx,kstrt,nvp)
		! Dump the E field at n+1
		if ((wescx > 0.) .or. (wescy > 0.)) then
			call mpdumppml_yee(vpml_exyze,vpml_bxyze,wescx,wescy,sigma,dt,nx,nxe,nyp,nypmx,BCx,BCy,kstrt,nvp,tguard)
		end if
		! Update the dumped electric energy wfpdump between n and n+1 and
		!        the instantaneous electric energy wfppml at n+1 in the PML layers 
		call update_energy(sigma,x,yp,vpml_exyze,BCx,BCy,L_PML,dt,delta,affp,ci,&
		                   wescx,wescy,wfppml,wfpdump,nx,ny,nyp,nxe,nypmx)
		! Transform the PML fields to Fourier space'
		isign = -1
		call wmpfft2rn(vpml_bxyze,vpml_bxyz,noff,nyp,isign,mixup,sct,tfft,tfmov,nx,&
					   ny,kstrt,nvp,kyp,nterf,ierr)
		call wmpfft2rn(vpml_exyze,vpml_exyz,noff,nyp,isign,mixup,sct,tfft,tfmov,nx,&
					   ny,kstrt,nvp,kyp,nterf,ierr)
		! Update the PML B field from n+1/2 to n+1'
		call mpmaxwelb2pml(vpml_exyz,vpml_bxyz,FDTD,vpml_exyz_corr,vpml_bxyz_corr,&
		                   cut,ffc,affp,ci,dt,wm,tfield,nx,ny,&
						   kstrt,kx,ky,ax,ay)
		! Copy the B field at n+1
		call mpcopypml(vpml_bxyz,vpml_bxyz_np1,4,nye,kxp)
		! Transform the PML B field at n+1 to real space'
		isign = 1
		call wmpfft2rn(vpml_bxyze_np1,vpml_bxyz_np1,noff,nyp,isign,mixup,sct,tfft,tfmov,nx,&
					   ny,kstrt,nvp,kyp,nterf,ierr)
		call wmpncguard2(vpml_bxyze_np1,nyp,tguard,nx,kstrt,nvp)
		! Dump the B field at n+1
		if ((wescx > 0.) .or. (wescy > 0.)) then
			call mpdumppml_yee2(vpml_bxyze_np1,wescx,wescy,sigma,dt,nx,nxe,nyp,nypmx,BCx,BCy,kstrt,nvp,tguard)
		end if
		! Update the dumped magnetic energy wmpdump between n and n+1 and
		!        the instantaneous magnetic energy wmppml at n+1 in the PML layers
		call update_energy(sigma,x,yp,vpml_bxyze_np1,BCx,BCy,L_PML,dt,delta,affp,ci,&
		                   wescx,wescy,wmppml,wmpdump,nx,ny,nyp,nxe,nypmx)
		! Transform the PML B field at n+1 to Fourier space'
		isign = -1
		call wmpfft2rn(vpml_bxyze_np1,vpml_bxyz_np1,noff,nyp,isign,mixup,sct,tfft,tfmov,nx,&
					   ny,kstrt,nvp,kyp,nterf,ierr)
		! Update the box E and B fields
		call mpupdatefields(exyz,bxyz,vpml_exyz,vpml_bxyz_np1,ny,nye,kxp,kstrt)
    end subroutine mpmaxwel2pml_yee

	!> @brief Applies the PML absorption to a split field in real space (implicit
	!> scheme).
	!>
	!> @details Divides the components that are damped in x (Eyx, Ezx) by 1 +
	!> sigma_x*dt when wescx \> 0, and those damped in y (Exy, Ezy) by 1 + sigma_y*dt
	!> when wescy \> 0, then refreshes the guard cells.
	!>
	!> @param[in,out] f split field in real space, f(1:4,nxe,nypmx)
	!> @param[in] wescx time-integrated field energy escaping through the PML
	!>        interfaces normal to x (\> 0 activates the PML along x)
	!> @param[in] wescy time-integrated field energy escaping through the PML
	!>        interfaces normal to y (\> 0 activates the PML along y)
	!> @param[in] sigma PML conductivity: sigma(1,i,j) = sigma_x(x(i)), sigma(2,i,j)
	!>        = sigma_y(yp(j))
	!> @param[in] dt time step
	!> @param[in] nx number of grid points (cells) in x
	!> @param[in] nxe first dimension of real-space arrays, nx + 2 (includes guard
	!>        cells)
	!> @param[in] nyp number of primary (complete) grid points in y in this particle
	!>        partition
	!> @param[in] nypmx maximum size of the particle partition in y, including guard
	!>        cells
	!> @param[in] BCx field boundary condition in x: 1 = periodic, 0 = absorbing
	!>        (PML)
	!> @param[in] BCy field boundary condition in y: 1 = periodic, 0 = absorbing
	!>        (PML)
	!> @param[in] kstrt starting data block number, i.e. MPI rank + 1
	!> @param[in] nvp number of MPI processes
	!> @param[in,out] tguard accumulated time spent in guard-cell operations
	subroutine mpdumppml_implicit(f,wescx,wescy,sigma,dt,nx,nxe,nyp,nypmx,BCx,BCy,kstrt,nvp,tguard)
		implicit none
! inputs
		integer, intent(in)                      :: nx,nxe,nyp,nypmx
		integer, intent(in)                      :: BCx,BCy,kstrt,nvp
		real, intent(in)                         :: wescx,wescy
		real, dimension(2,nxe,nypmx), intent(in) :: sigma
		real, intent(in)                         :: dt
		real, intent(inout)                      :: tguard
! outputs
		real, dimension(4,nxe,nypmx), intent(inout) :: f
! locals
		integer :: i, j, dim
		!$OMP PARALLEL DO PRIVATE(i,j)
		do j=1,nyp,1
			do i = 1,nx,1
				if (wescx > 0.) then
					! yx components
					f(2,i,j) = f(2,i,j) / (1. + (sigma(1,i,j)*dt))
					! zx components
					f(3,i,j) = f(3,i,j) / (1. + (sigma(1,i,j)*dt))
				end if
				if (wescy > 0.) then
					! xy components
					f(1,i,j) = f(1,i,j) / (1. + (sigma(2,i,j)*dt))
					! zy components
					f(4,i,j) = f(4,i,j) / (1. + (sigma(2,i,j)*dt))
				end if
			end do
		end do
		!$OMP END PARALLEL DO
		!$OMP PARALLEL DO PRIVATE(dim,j)
		do j=1,nyp,1
			do dim = 1,4,1
				f(dim,nx+1,j) = f(dim,1,j)
				f(dim,nx+2,j) = f(dim,1,j)
			end do
		end do
		!$OMP END PARALLEL DO
        call wmpncguard2(f,nyp,tguard,nx,kstrt,nvp)
	end subroutine mpdumppml_implicit

	!> @brief Applies the PML absorption to a split field in real space (Yee-like
	!> scheme, uses a second field).
	!>
	!> @param[in,out] f split field to damp, f(1:4,nxe,nypmx)
	!> @param[in,out] g other split field used in the update
	!> @param[in] wescx time-integrated field energy escaping through the PML
	!>        interfaces normal to x (\> 0 activates the PML along x)
	!> @param[in] wescy time-integrated field energy escaping through the PML
	!>        interfaces normal to y (\> 0 activates the PML along y)
	!> @param[in] sigma PML conductivity: sigma(1,i,j) = sigma_x(x(i)), sigma(2,i,j)
	!>        = sigma_y(yp(j))
	!> @param[in] dt time step
	!> @param[in] nx number of grid points (cells) in x
	!> @param[in] nxe first dimension of real-space arrays, nx + 2 (includes guard
	!>        cells)
	!> @param[in] nyp number of primary (complete) grid points in y in this particle
	!>        partition
	!> @param[in] nypmx maximum size of the particle partition in y, including guard
	!>        cells
	!> @param[in] BCx field boundary condition in x: 1 = periodic, 0 = absorbing
	!>        (PML)
	!> @param[in] BCy field boundary condition in y: 1 = periodic, 0 = absorbing
	!>        (PML)
	!> @param[in] kstrt starting data block number, i.e. MPI rank + 1
	!> @param[in] nvp number of MPI processes
	!> @param[in,out] tguard accumulated time spent in guard-cell operations
	subroutine mpdumppml_yee(f,g,wescx,wescy,sigma,dt,nx,nxe,nyp,nypmx,BCx,BCy,kstrt,nvp,tguard)
		implicit none
! inputs
		integer, intent(in)                      :: nx,nxe,nyp,nypmx,BCx,BCy,kstrt,nvp
		real, intent(in)                         :: wescx,wescy
		real, dimension(2,nxe,nypmx), intent(in) :: sigma
		real, intent(in)                         :: dt
		real, intent(inout)                      :: tguard
! outputs
		real, dimension(4,nxe,nypmx), intent(inout) :: f, g
! locals
		integer :: i, j, dim
    	!$OMP PARALLEL DO PRIVATE(i,j)
		do j=1,nyp,1
			do i = 1,nx,1
				if (wescx > 0.) then
					! yx components
					f(2,i,j) = f(2,i,j) / (1. + 0.5 * (sigma(1,i,j)*dt))
					g(2,i,j) = g(2,i,j) * (1. - 0.5 * (sigma(1,i,j)*dt))
					! zx components
					f(3,i,j) = f(3,i,j) / (1. + 0.5 * (sigma(1,i,j)*dt))
					g(3,i,j) = g(3,i,j) * (1. - 0.5 * (sigma(1,i,j)*dt))
				end if
				if (wescy > 0.) then
					! xy components
					f(1,i,j) = f(1,i,j) / (1. + 0.5 * (sigma(2,i,j)*dt))
					g(1,i,j) = g(1,i,j) * (1. - 0.5 * (sigma(2,i,j)*dt))
					! zy components
					f(4,i,j) = f(4,i,j) / (1. + 0.5 * (sigma(2,i,j)*dt))
					g(4,i,j) = g(4,i,j) * (1. - 0.5 * (sigma(2,i,j)*dt))
				end if
			end do
		end do
		!$OMP END PARALLEL DO
		!$OMP PARALLEL DO PRIVATE(dim,j)
		do j=1,nyp,1
			do dim = 1,4,1
				f(dim,nx+1,j) = f(dim,1,j)
				f(dim,nx+2,j) = f(dim,1,j)
				g(dim,nx+1,j) = g(dim,1,j)
				g(dim,nx+2,j) = g(dim,1,j)
			end do
		end do
		!$OMP END PARALLEL DO
        call wmpncguard2(f,nyp,tguard,nx,kstrt,nvp)
        call wmpncguard2(g,nyp,tguard,nx,kstrt,nvp)
	end subroutine mpdumppml_yee

	!> @brief Applies the PML absorption to the magnetic field at step n+1 (Yee-like
	!> scheme).
	!>
	!> @param[in,out] f split field to damp, f(1:4,nxe,nypmx)
	!> @param[in] wescx time-integrated field energy escaping through the PML
	!>        interfaces normal to x (\> 0 activates the PML along x)
	!> @param[in] wescy time-integrated field energy escaping through the PML
	!>        interfaces normal to y (\> 0 activates the PML along y)
	!> @param[in] sigma PML conductivity: sigma(1,i,j) = sigma_x(x(i)), sigma(2,i,j)
	!>        = sigma_y(yp(j))
	!> @param[in] dt time step
	!> @param[in] nx number of grid points (cells) in x
	!> @param[in] nxe first dimension of real-space arrays, nx + 2 (includes guard
	!>        cells)
	!> @param[in] nyp number of primary (complete) grid points in y in this particle
	!>        partition
	!> @param[in] nypmx maximum size of the particle partition in y, including guard
	!>        cells
	!> @param[in] BCx field boundary condition in x: 1 = periodic, 0 = absorbing
	!>        (PML)
	!> @param[in] BCy field boundary condition in y: 1 = periodic, 0 = absorbing
	!>        (PML)
	!> @param[in] kstrt starting data block number, i.e. MPI rank + 1
	!> @param[in] nvp number of MPI processes
	!> @param[in,out] tguard accumulated time spent in guard-cell operations
	subroutine mpdumppml_yee2(f,wescx,wescy,sigma,dt,nx,nxe,nyp,nypmx,BCx,BCy,kstrt,nvp,tguard)
		implicit none
! inputs
		integer, intent(in)                      :: nx,nxe,nyp,nypmx,BCx,BCy,kstrt,nvp
		real, intent(in)                         :: wescx,wescy
		real, dimension(2,nxe,nypmx), intent(in) :: sigma
		real, intent(in)                         :: dt
		real, intent(inout)                      :: tguard
! outputs
		real, dimension(4,nxe,nypmx), intent(inout) :: f
! locals
		integer :: i, j, dim
		!$OMP PARALLEL DO PRIVATE(i,j)
		do j=1,nyp,1
			do i = 1,nx,1
				if (wescx > 0.) then
					! yx components
					f(2,i,j) = f(2,i,j) / (1. + 0.5 * (sigma(1,i,j)*dt))
					! zx components
					f(3,i,j) = f(3,i,j) / (1. + 0.5 * (sigma(1,i,j)*dt))
				end if
				if (wescy > 0.) then
					! xy components
					f(1,i,j) = f(1,i,j) / (1. + 0.5 * (sigma(2,i,j)*dt))
					! zy components
					f(4,i,j) = f(4,i,j) / (1. + 0.5 * (sigma(2,i,j)*dt))
				end if
			end do
		end do
		!$OMP END PARALLEL DO
		!$OMP PARALLEL DO PRIVATE(dim,j)
		do j=1,nyp,1
			do dim = 1,4,1
				f(dim,nx+1,j) = f(dim,1,j)
				f(dim,nx+2,j) = f(dim,1,j)
			end do
		end do
		!$OMP END PARALLEL DO
        call wmpncguard2(f,nyp,tguard,nx,kstrt,nvp)
	end subroutine mpdumppml_yee2

	!> @brief Updates the field energy in the PML layers and the energy absorbed
	!> there.
	!>
	!> @param[in] sigma PML conductivity: sigma(1,i,j) = sigma_x(x(i)), sigma(2,i,j)
	!>        = sigma_y(yp(j))
	!> @param[in] x x(i) = (i-1)*delta(1), position of grid point i in x (size nx+2)
	!> @param[in] yp yp(j) = y(j+noff), y position of local grid point j of this
	!>        partition
	!> @param[in] vpml_fxyz split PML field in real space
	!> @param[in] BCx field boundary condition in x: 1 = periodic, 0 = absorbing
	!>        (PML)
	!> @param[in] BCy field boundary condition in y: 1 = periodic, 0 = absorbing
	!>        (PML)
	!> @param[in] L_PML thickness of the PML layers (length units)
	!> @param[in] dt time step
	!> @param[in] delta delta(1), delta(2) = cell size in x and y
	!> @param[in] affp normalization constant of the field solvers (cell area /
	!>        (macro particles per cell * den_me))
	!> @param[in] ci reciprocal of the speed of light, 1/c
	!> @param[in] wescx time-integrated field energy escaping through the PML
	!>        interfaces normal to x (\> 0 activates the PML along x)
	!> @param[in] wescy time-integrated field energy escaping through the PML
	!>        interfaces normal to y (\> 0 activates the PML along y)
	!> @param[in,out] wpml field energy in the layers at the new time (this process)
	!> @param[in,out] wdump time-integrated field energy absorbed in the layers (this
	!>        process)
	!> @param[in] nx number of grid points (cells) in x
	!> @param[in] ny number of grid points (cells) in y
	!> @param[in] nyp number of primary (complete) grid points in y in this particle
	!>        partition
	!> @param[in] nxe first dimension of real-space arrays, nx + 2 (includes guard
	!>        cells)
	!> @param[in] nypmx maximum size of the particle partition in y, including guard
	!>        cells
	subroutine update_energy(sigma,x,yp,vpml_fxyz,BCx,BCy,L_PML,dt,delta,affp,ci,&
		                     wescx,wescy,wpml,wdump,nx,ny,nyp,nxe,nypmx)
    	implicit none
! input
		integer, intent(in)                             :: BCx, BCy, nx, ny, nyp, nxe, nypmx
		real, intent(in)                                :: wescx,wescy
		real, dimension(2,nxe,nypmx), intent(in) 		:: sigma
    	real, dimension(4,nxe,nypmx), intent(in)        :: vpml_fxyz
    	real, intent(in)                                :: L_PML, dt, affp, ci
    	real, dimension(nxe), intent(in)                :: x
        real, dimension(nypmx), intent(in)              :: yp
    	real, dimension(2), intent(in)                  :: delta
! in/output
		real, intent(inout)                             :: wpml,wdump
! locals
		integer :: i,j
		real    :: anorm, anorm2, x1, x2, y1, y2
		logical :: inside_pml_layers
!
		x1 = L_PML
		x2 = real(nx)*delta(1)-L_PML
		y1 = L_PML
		y2 = real(ny)*delta(2)-L_PML
		anorm  = dt * delta(1) * delta(2)
		anorm2 = 0.5 *delta(1) * delta(2) / affp
		wpml = 0.
		!$OMP PARALLEL DO PRIVATE(i,j) REDUCTION(+:wdump,wpml)
		do j=1,nyp,1
			do i=1,nx,1
				if (wescx > 0.) then
					! y component : Fy = Fyx + 0.
					wdump = wdump + ( anorm * ( (sigma(1,i,j)*vpml_fxyz(2,i,j)) ) &
									 * ( vpml_fxyz(2,i,j) + 0.              ) )
					! z component : Fz = Fzx + Fzy
					wdump = wdump + ( anorm * ( (sigma(1,i,j)*vpml_fxyz(3,i,j)) ) &
									 * ( vpml_fxyz(3,i,j) + vpml_fxyz(4,i,j)) )
				end if
				if (wescy > 0.) then
					! x component : Fx = Fxy + 0.
					wdump = wdump + ( anorm * ( (sigma(2,i,j)*vpml_fxyz(1,i,j)) ) &
									 * ( vpml_fxyz(1,i,j) + 0.              ) )
					! z component : Fz = Fzx + Fzy
					wdump = wdump + ( anorm * ( (sigma(2,i,j)*vpml_fxyz(4,i,j)) ) &
									 * ( vpml_fxyz(3,i,j) + vpml_fxyz(4,i,j)) )
				end if
				if      ((BCx == 0) .and. (BCy == 1)) then
					inside_pml_layers = ( (x(i)  .le. x1) .or. (x(i)  .ge. x2) )
				else if ((BCx == 1) .and. (BCy == 0)) then
					inside_pml_layers = ( (yp(j) .le. y1) .or. (yp(j) .ge. y2) )
				else if ((BCx == 0) .and. (BCy == 0)) then
					inside_pml_layers = ( (x(i)  .le. x1) .or. (x(i)  .ge. x2) )
					if (inside_pml_layers .eqv. .false.) then
				    	inside_pml_layers = (yp(j) .le. y1) .or. (yp(j) .ge. y2)
				    end if
				end if
				if (inside_pml_layers) then
					wpml = wpml + ( anorm2 * (  ((vpml_fxyz(1,i,j)+0.              )**2.)&
					                          + ((vpml_fxyz(2,i,j)+0.              )**2.)& 
					                          + ((vpml_fxyz(3,i,j)+vpml_fxyz(4,i,j))**2.)&
					                         ) )	
				end if
			end do
		end do
		!$OMP END PARALLEL DO
    end subroutine

    !> @brief Copies a split PML field array (used to keep B at step n+1).
    !>
    !> @param[in] vpml_bxyz array to copy
    !> @param[out] vpml_bxyz_np1 copy
    !> @param[in] ndim number of split components (4)
    !> @param[in] nye first dimension of Fourier-space field arrays, ny + 2
    !> @param[in] kxp number of complex grid points in x in each Fourier-space
    !>        partition, (nx/2 - 1)/nvp + 1
    subroutine mpcopypml(vpml_bxyz,vpml_bxyz_np1,ndim,nye,kxp)
		implicit none
! input
		integer, intent(in) 			              :: ndim, nye, kxp
		complex, dimension(ndim,nye,kxp), intent(in)  :: vpml_bxyz
! output
		complex, dimension(ndim,nye,kxp), intent(out) :: vpml_bxyz_np1
! local
        integer                       :: p, q, dim
!        
        !$OMP PARALLEL DO PRIVATE(p,q,dim)
        do p=1,kxp,1
	        do q=1,nye,1
        		do dim=1,ndim,1
        			vpml_bxyz_np1(dim,q,p) = vpml_bxyz(dim,q,p)
        		end do
        	end do
        end do
	    !$OMP END PARALLEL DO
	end subroutine mpcopypml

	!> @brief Rebuilds the box fields from the split PML fields.
	!>
	!> @details Ex = Exy, Ey = Eyx, Ez = Ezx + Ezy and Bx = Bxy, By = Byx, Bz = Bzx +
	!> Bzy, in Fourier space.
	!>
	!> @param[out] exyz transverse electric field in Fourier space, exyz(1:3,nye,kxp)
	!> @param[out] bxyz magnetic field in Fourier space, bxyz(1:3,nye,kxp)
	!> @param[in,out] vpml_exyz split PML electric field in Fourier space: (1) = Exy,
	!>        (2) = Eyx, (3) = Ezx, (4) = Ezy
	!> @param[in,out] vpml_bxyz split PML magnetic field in Fourier space: (1) = Bxy,
	!>        (2) = Byx, (3) = Bzx, (4) = Bzy
	!> @param[in] ny number of grid points (cells) in y
	!> @param[in] nye first dimension of Fourier-space field arrays, ny + 2
	!> @param[in] kxp number of complex grid points in x in each Fourier-space
	!>        partition, (nx/2 - 1)/nvp + 1
	!> @param[in] kstrt starting data block number, i.e. MPI rank + 1
	subroutine mpupdatefields(exyz,bxyz,vpml_exyz,vpml_bxyz,ny,nye,kxp,kstrt)
		implicit none
! input
		integer, intent(in)                          :: ny, nye, kxp, kstrt
		complex, dimension(4,nye,kxp), intent(inout) :: vpml_exyz, vpml_bxyz
! output
		complex, dimension(3,nye,kxp), intent(out)   :: exyz, bxyz
! local
		integer :: j, k
!
        !$OMP PARALLEL DO PRIVATE(j,k)
        do k=1,nye,1
        	do j=1,kxp,1
        	    ! Ex = Exy
        		exyz(1,k,j) = vpml_exyz(1,k,j)
        		! Ey = Eyx
				exyz(2,k,j) = vpml_exyz(2,k,j)
				! Ez = Ezx + Ezy
				exyz(3,k,j) = vpml_exyz(3,k,j) + vpml_exyz(4,k,j)
				! Bx = Bxy
				bxyz(1,k,j) = vpml_bxyz(1,k,j)
				! By = Byx
				bxyz(2,k,j) = vpml_bxyz(2,k,j)
				! Bz = Bzx + Bzy
				bxyz(3,k,j) = vpml_bxyz(3,k,j) + vpml_bxyz(4,k,j)
        	end do
        end do
        !$OMP END PARALLEL DO
	end subroutine mpupdatefields
	
	!> @brief Solves 2d maxwell's equation in fourier space for transverse magnetic
	!> field for a half time step
	!>
	!> @param[in,out] exy transverse electric field in Fourier space, exy(1:3,ky,kx)
	!> @param[in,out] bxy magnetic field, bxy(1:3,...) = x, y, z components
	!> @param[in] FDTD Maxwell solver: 0 = spectral (pseudo-spectral), N \> 0 =
	!>        emulate an N-th order finite-difference (Yee) scheme
	!> @param[in,out] exy_corr Fourier modes (kx,ky) = (0,0), (pi/dx,0), (0,pi/dy),
	!>        (pi/dx,pi/dy) of the transverse electric field, stored separately:
	!>        exy_corr(1:4,1:3)
	!> @param[in,out] bxy_corr Fourier modes (kx,ky) = (0,0), (pi/dx,0), (0,pi/dy),
	!>        (pi/dx,pi/dy) of the magnetic field, stored separately: bxy_corr(1:4,1:3)
	!> @param[in] cu current density, cu(1:3,...) = x, y, z components
	!> @param[in] ffc form factor array: real part = potential Green's function g(k),
	!>        imaginary part = particle shape factor s(k)
	!> @param[in] affp normalization constant of the field solvers (cell area /
	!>        (macro particles per cell * den_me))
	!> @param[in] ci reciprocal of the speed of light, 1/c
	!> @param[in] dt time step
	!> @param[in,out] wm magnetic field energy
	!> @param[in,out] tfield accumulated time spent in the field solver
	!> @param[in] nx number of grid points (cells) in x
	!> @param[in] ny number of grid points (cells) in y
	!> @param[in] kstrt starting data block number, i.e. MPI rank + 1
	!> @param[in] kx kx(i) = 2*pi*(i-1)/(nx*delta(1)), wavenumbers in x
	!> @param[in] ky ky(j) = 2*pi*(j-1)/(ny*delta(2)), wavenumbers in y
	!> @param[in] ax half-width of the Gaussian particle shape in x (smoothing
	!>        length)
	!> @param[in] ay half-width of the Gaussian particle shape in y (smoothing
	!>        length)
	subroutine mpmaxwelb2pml(exy,bxy,FDTD,exy_corr,bxy_corr,&
	                         cu,ffc,affp,ci,dt,wm,tfield,nx,ny,&
     					     kstrt,kx,ky,ax,ay)
		! solves 2d maxwell's equation in fourier space for
		! transverse magnetic field for a half time step
      	implicit none
      	integer, intent(in)                      :: nx, ny, kstrt, FDTD
      	real, intent(in)                         :: affp, ci, dt, ax, ay
     	real, intent(inout)                      :: wm, tfield
      	complex, dimension(:,:,:), intent(in)    :: cu
      	complex, dimension(:,:), intent(in)      :: ffc
      	complex, dimension(:,:,:), intent(inout) :: exy, bxy
      	complex, dimension(:,:), intent(inout)   :: exy_corr, bxy_corr
      	real, dimension(:), intent(in) :: kx, ky
		! local data
      	integer :: nyv, kxp, nyhd
      	integer, dimension(4) :: itime
      	double precision :: dtime
		! extract dimensions
      	nyv = size(cu,2); kxp = size(cu,3)
      	nyhd = size(ffc,1)
		! initialize timer
      	call dtimer(dtime,itime,-1)
		! call low level procedure
		if (FDTD > 0) then
      		call MPPMAXWELB2YEEPML(exy,bxy,exy_corr,bxy_corr,&
	          	  	               cu,ffc,affp,ci,dt,wm,nx,ny,kstrt,nyv,&
     	       	                   kxp,nyhd,kx,ky,ax,ay)
     	else if (FDTD == 0) then
     		call MPPMAXWELB2SPECTRALPML(exy,bxy,&
	                                    cu,ffc,affp,ci,dt,wm,nx,ny,kstrt,nyv,&
     	                                kxp,nyhd,kx,ky,ax,ay)
     	else
     		print*,'FDTD < 0 NOT SUPPORTED'
     		stop
     	end if
		! record time
      	call dtimer(dtime,itime,1)
		tfield = tfield + real(dtime)
	end subroutine
	
	!> @brief Solves 2d maxwell's equation in fourier space for transverse magnetic
	!> field for a half time step
	!>
	!> @param[in,out] exy transverse electric field in Fourier space, exy(1:3,ky,kx)
	!> @param[in,out] bxy magnetic field, bxy(1:3,...) = x, y, z components
	!> @param[in] FDTD Maxwell solver: 0 = spectral (pseudo-spectral), N \> 0 =
	!>        emulate an N-th order finite-difference (Yee) scheme
	!> @param[in,out] exy_corr Fourier modes (kx,ky) = (0,0), (pi/dx,0), (0,pi/dy),
	!>        (pi/dx,pi/dy) of the transverse electric field, stored separately:
	!>        exy_corr(1:4,1:3)
	!> @param[in,out] bxy_corr Fourier modes (kx,ky) = (0,0), (pi/dx,0), (0,pi/dy),
	!>        (pi/dx,pi/dy) of the magnetic field, stored separately: bxy_corr(1:4,1:3)
	!> @param[in] cu current density, cu(1:3,...) = x, y, z components
	!> @param[in] ffc form factor array: real part = potential Green's function g(k),
	!>        imaginary part = particle shape factor s(k)
	!> @param[in] affp normalization constant of the field solvers (cell area /
	!>        (macro particles per cell * den_me))
	!> @param[in] ci reciprocal of the speed of light, 1/c
	!> @param[in] dt time step
	!> @param[in,out] wf transverse electric field energy
	!> @param[in,out] tfield accumulated time spent in the field solver
	!> @param[in] nx number of grid points (cells) in x
	!> @param[in] ny number of grid points (cells) in y
	!> @param[in] kstrt starting data block number, i.e. MPI rank + 1
	!> @param[in] kx kx(i) = 2*pi*(i-1)/(nx*delta(1)), wavenumbers in x
	!> @param[in] ky ky(j) = 2*pi*(j-1)/(ny*delta(2)), wavenumbers in y
	!> @param[in] ax half-width of the Gaussian particle shape in x (smoothing
	!>        length)
	!> @param[in] ay half-width of the Gaussian particle shape in y (smoothing
	!>        length)
	subroutine mpmaxwele2pml(exy,bxy,FDTD,exy_corr,bxy_corr,&
	                         cu,ffc,affp,ci,dt,wf,tfield,nx,ny,&
     					     kstrt,kx,ky,ax,ay)
		! solves 2d maxwell's equation in fourier space for
		! transverse magnetic field for a half time step
      	implicit none
      	integer, intent(in)                      :: nx, ny, kstrt, FDTD
      	real, intent(in)                         :: affp, ci, dt, ax, ay
     	real, intent(inout)                      :: wf, tfield
      	complex, dimension(:,:,:), intent(in)    :: cu
      	complex, dimension(:,:), intent(in)      :: ffc
      	complex, dimension(:,:,:), intent(inout) :: exy, bxy
      	complex, dimension(:,:), intent(inout)   :: exy_corr, bxy_corr
      	real, dimension(:), intent(in)           :: kx, ky
		! local data
      	integer :: nyv, kxp, nyhd
      	integer, dimension(4) :: itime
      	double precision :: dtime
		! extract dimensions
      	nyv = size(cu,2); kxp = size(cu,3)
      	nyhd = size(ffc,1)
		! initialize timer
      	call dtimer(dtime,itime,-1)
		! call low level procedure
		if (FDTD > 0) then
      		call MPPMAXWELE2YEEPML(exy,bxy,exy_corr,bxy_corr,&
	                      	    cu,ffc,affp,ci,dt,wf,nx,ny,kstrt,nyv,&
     	                    	kxp,nyhd,kx,ky,ax,ay)
     	else if (FDTD == 0) then
     		call MPPMAXWELE2SPECTRALPML(exy,bxy,&
	                                    cu,ffc,affp,ci,dt,wf,nx,ny,kstrt,nyv,&
     	                                kxp,nyhd,kx,ky,ax,ay)
     	else
     		print*,'FDTD < 0 NOT SUPPORTED'
     		stop
     	end if
		! record time
      	call dtimer(dtime,itime,1)
		tfield = tfield + real(dtime)
	end subroutine

	!> @brief Damping factors of the one-way absorbing boundary in x (BCx = 2)
	!>
	!> @details In a layer of width L_PML at each x wall, the part of the
	!> transverse field that travels INTO the box from the periodic seam is
	!> damped each step by exp(-sigma(x)*dt): the right-going part in the
	!> layer at x = 0 and the left-going part in the layer at x = Lx.  A wave
	!> that leaves the box through one wall crosses the seam and is absorbed
	!> in the other layer; waves leaving the box pass their own wall's layer
	!> untouched.  sigma(x) = sigma_m*(d/L_PML)**2, d = depth into the layer
	!> from its inner edge, with sigma_m = 120 c/L_PML, so the incoming part
	!> is reduced by exp(-40) across the layer.
	!>
	!> @param[out] owx owx(1,i): factor on the right-going part, owx(2,i): on
	!>        the left-going part, at x(i)
	!> @param[in] x x(i) = (i-1)*delta(1)
	!> @param[in] dt time step
	!> @param[in] ci reciprocal of the velocity of light
	!> @param[in] L_PML width of the absorbing layers (length units)
	!> @param[in] nx number of grid points in x
	!> @param[in] delta cell sizes
	subroutine oneway_setup(owx,x,dt,ci,L_PML,nx,delta)
		implicit none
		integer, intent(in)                            :: nx
		real, intent(in)                               :: dt, ci, L_PML
		real, dimension(:), intent(in)                 :: x
		real, dimension(2), intent(in)                 :: delta
		real, dimension(:,:), allocatable, intent(out) :: owx
		integer :: i
		real    :: smax, xr
!
		allocate(owx(2,nx))
		smax = 120./(ci*L_PML)
		xr = real(nx)*delta(1) - L_PML
		do i = 1, nx
			owx(1,i) = 1.
			owx(2,i) = 1.
			if (x(i) < L_PML) owx(1,i) = exp(-smax*((L_PML - x(i))/L_PML)**2*dt)
			if (x(i) > xr)    owx(2,i) = exp(-smax*((x(i) - xr)/L_PML)**2*dt)
		end do
	end subroutine oneway_setup
!
	!> @brief One-way (characteristic) absorbing boundary in x (BCx = 2)
	!>
	!> @details Called after the periodic Maxwell solve, when E and B are at
	!> the same time.  In vacuum the transverse fields split into right- and
	!> left-going parts that propagate independently: for (Ey, Bz),
	!> R = (Ey + c Bz)/2 and L = (Ey - c Bz)/2; for (Ez, By), R = (Ez - c By)/2
	!> and L = (Ez + c By)/2.  Damping only the incoming part therefore
	!> reflects nothing at normal incidence (the first-order one-way wave
	!> equation); at angle theta the reflection is about
	!> (1 - cos theta)/(1 + cos theta).  The layers must be in vacuum.  The
	!> change is made in real space, made transverse in Fourier space and
	!> added to exyz and bxyz: four extra vector FFTs per step.
	!>
	!> @param[in,out] exyz, bxyz transverse E and B in Fourier space
	!> @param[in] owx damping factors from oneway_setup
	subroutine oneway_apply(exyz,bxyz,owx,ci,FDTD,kx,ky,tfield,ndim,nx,ny,nxe,nypmx,nyp,noff,&
	                        kyp,kstrt,nvp,mixup,sct,tfft,tfmov,nterf,ierr)
		implicit none
		integer, intent(in)                             :: ndim, nx, ny, nxe, nypmx, nyp, noff
		integer, intent(in)                             :: kyp, kstrt, nvp, FDTD
		integer, intent(inout)                          :: nterf, ierr
		real, intent(in)                                :: ci
		real, intent(inout)                             :: tfield, tfmov
		real, dimension(2), intent(inout)               :: tfft
		real, dimension(:), intent(in)                  :: kx, ky
		real, dimension(:,:), intent(in)                :: owx
		integer, dimension(:), intent(in)               :: mixup
		complex, dimension(:), intent(in)               :: sct
		complex, dimension(:,:,:), intent(inout)        :: exyz, bxyz
		complex, dimension(:,:,:), allocatable, save    :: ct
		real, dimension(:,:,:), allocatable, save       :: er, br
		integer :: i, j
		real    :: c, g1, g2, r, l, dr, dl, dey, dez, dcby, dcbz
!
		if (.not. allocated(ct)) then
			allocate(ct(size(exyz,1),size(exyz,2),size(exyz,3)))
			allocate(er(ndim,nxe,nypmx),br(ndim,nxe,nypmx))
		end if
		c = 1./ci
! transverse E and B in real space
		ct = exyz
		call wmpfft2rn(er,ct,noff,nyp,1,mixup,sct,tfft,tfmov,nx,ny,kstrt,nvp,kyp,nterf,ierr)
		ct = bxyz
		call wmpfft2rn(br,ct,noff,nyp,1,mixup,sct,tfft,tfmov,nx,ny,kstrt,nvp,kyp,nterf,ierr)
! change of E and B in the layers (zero elsewhere)
		!$OMP PARALLEL DO PRIVATE(i,j,g1,g2,r,l,dr,dl,dey,dez,dcby,dcbz)
		do j = 1, nypmx
			do i = 1, nxe
				dey = 0.; dez = 0.; dcby = 0.; dcbz = 0.
				if ((i <= nx) .and. (j <= nyp)) then
					g1 = owx(1,i)
					g2 = owx(2,i)
					if ((g1 < 1.) .or. (g2 < 1.)) then
! (Ey, Bz): Ey = R + L, c Bz = R - L
						r = 0.5*(er(2,i,j) + c*br(3,i,j))
						l = 0.5*(er(2,i,j) - c*br(3,i,j))
						dr = (g1 - 1.)*r
						dl = (g2 - 1.)*l
						dey  = dr + dl
						dcbz = dr - dl
! (Ez, By): Ez = R + L, c By = L - R
						r = 0.5*(er(3,i,j) - c*br(2,i,j))
						l = 0.5*(er(3,i,j) + c*br(2,i,j))
						dr = (g1 - 1.)*r
						dl = (g2 - 1.)*l
						dez  = dr + dl
						dcby = dl - dr
					end if
				end if
				er(1,i,j) = 0.
				er(2,i,j) = dey
				er(3,i,j) = dez
				br(1,i,j) = 0.
				br(2,i,j) = ci*dcby
				br(3,i,j) = ci*dcbz
			end do
		end do
		!$OMP END PARALLEL DO
! back to Fourier space, keep the transverse part, add
		call wmpfft2rn(er,ct,noff,nyp,-1,mixup,sct,tfft,tfmov,nx,ny,kstrt,nvp,kyp,nterf,ierr)
		call mpcuperp2(ct,FDTD,tfield,nx,ny,kstrt,kx,ky)
! the solver keeps the uniform (k = 0) fields at zero: so does the change
		if (kstrt == 1) ct(:,1,1) = cmplx(0.,0.)
		exyz = exyz + ct
		call wmpfft2rn(br,ct,noff,nyp,-1,mixup,sct,tfft,tfmov,nx,ny,kstrt,nvp,kyp,nterf,ierr)
		call mpcuperp2(ct,FDTD,tfield,nx,ny,kstrt,kx,ky)
		if (kstrt == 1) ct(:,1,1) = cmplx(0.,0.)
		bxyz = bxyz + ct
	end subroutine oneway_apply
end module
