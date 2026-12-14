! hand-written kernels (gpufield2_hand.cu)
         subroutine cgpu_mpfilter2(cu,ndim,filter_k,kx,ky,nx,ny,kstrt,  &
     &nyv,kxp) bind(C,name='cgpu_mpfilter2')
         import :: c_ptr, c_int, c_double
         type(c_ptr), value :: cu, kx, ky
         integer(c_int), value :: ndim, nx, ny, kstrt, nyv, kxp
         real(c_double), value :: filter_k
         end subroutine
!
         subroutine cgpu_ppbaddext2(bxy,nyp,omx,omy,omz,nx,nxe,nypmx)   &
     &bind(C,name='cgpu_ppbaddext2')
         import :: c_ptr, c_int, c_double
         type(c_ptr), value :: bxy
         integer(c_int), value :: nyp, nx, nxe, nypmx
         real(c_double), value :: omx, omy, omz
         end subroutine
!
