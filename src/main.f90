! -
!
! SPDX-FileCopyrightText: Pedro Costa and the CaNS contributors
! SPDX-License-Identifier: MIT
!
! -
!
!        CCCCCCCCCCCCC                    NNNNNNNN        NNNNNNNN    SSSSSSSSSSSSSSS
!     CCC::::::::::::C                    N:::::::N       N::::::N  SS:::::::::::::::S
!   CC:::::::::::::::C                    N::::::::N      N::::::N S:::::SSSSSS::::::S
!  C:::::CCCCCCCC::::C                    N:::::::::N     N::::::N S:::::S     SSSSSSS
! C:::::C       CCCCCC   aaaaaaaaaaaaa    N::::::::::N    N::::::N S:::::S
!C:::::C                 a::::::::::::a   N:::::::::::N   N::::::N S:::::S
!C:::::C                 aaaaaaaaa:::::a  N:::::::N::::N  N::::::N  S::::SSSS
!C:::::C                          a::::a  N::::::N N::::N N::::::N   SS::::::SSSSS
!C:::::C                   aaaaaaa:::::a  N::::::N  N::::N:::::::N     SSS::::::::SS
!C:::::C                 aa::::::::::::a  N::::::N   N:::::::::::N        SSSSSS::::S
!C:::::C                a::::aaaa::::::a  N::::::N    N::::::::::N             S:::::S
! C:::::C       CCCCCC a::::a    a:::::a  N::::::N     N:::::::::N             S:::::S
!  C:::::CCCCCCCC::::C a::::a    a:::::a  N::::::N      N::::::::N SSSSSSS     S:::::S
!   CC:::::::::::::::C a:::::aaaa::::::a  N::::::N       N:::::::N S::::::SSSSSS:::::S
!     CCC::::::::::::C  a::::::::::aa:::a N::::::N        N::::::N S:::::::::::::::SS
!        CCCCCCCCCCCCC   aaaaaaaaaa  aaaa NNNNNNNN         NNNNNNN  SSSSSSSSSSSSSSS
!-------------------------------------------------------------------------------------
! CaNS -- Canonical Navier-Stokes Solver
!-------------------------------------------------------------------------------------
program cans
  use, intrinsic :: iso_fortran_env, only: compiler_version,compiler_options
  use, intrinsic :: iso_c_binding  , only: C_PTR
  use, intrinsic :: ieee_arithmetic, only: is_nan => ieee_is_nan
  use mpi
  use decomp_2d
  use mod_bound          , only: HALO_NONE,HALO_UPPER,HALO_BOTH,boundp,bounduvw,updt_rhs_b
  use mod_chkdiv         , only: chkdiv
  use mod_chkdt          , only: chkdt
  use mod_common_mpi     , only: myid,ierr,dinfo_dtdma
  use mod_correc         , only: correc
  use mod_fft            , only: fftini,fftend
  use mod_fillps         , only: fillps
  use mod_initflow       , only: initflow,initscal
  use mod_initgrid       , only: initgrid,save_grid
  use mod_initmpi        , only: initmpi
  use mod_initsolver     , only: initsolver
  use mod_load           , only: load_one
  use mod_mom            , only: cmpt_wallshear
  use mod_rk             , only: rk,rk_scal,bulk_forcing_wall_shear
  use mod_output         , only: is_output_due, &
                                 out0d,gen_alias,out1d,out1d_chan,out2d,out3d,write_log_output,write_visu_2d,write_visu_3d
  use mod_param          , only: ng,l, &
                                 gtype,gr, &
                                 is_gridpoint_natural_channel, &
                                 cfl,dtmax,dt_f, &
                                 visc,alpha_max, &
                                 inivel,is_wallturb, &
                                 nstep,time_max,tw_max,stop_type, &
                                 restart,is_overwrite_save,nsaves_max, &
                                 icheck,iout0d,iout1d,iout2d,iout3d,isave, &
                                 tout0d,tout1d,tout2d,tout3d,tsave, &
                                 cbcvel,bcvel,cbcpre,bcpre, &
                                 is_forced,bforce,velf, &
                                 is_bulk_forcing_wall_shear, &
                                 gacc,nscal,beta, &
                                 dims, &
                                 nb,is_bound, &
                                 rkcoeff,small, &
                                 datadir,io_ext, &
                                 read_input, &
                                 is_debug,is_debug_poisson, &
                                 is_timing, &
                                 impdiff_mode,impdiff_explicit,impdiff_z,impdiff_yz,impdiff_xyz, &
                                 is_poisson_dtdma,is_poisson_fft, &
                                 is_mask_divergence_check, &
                                 nh_v,nh_p,nh_s,nh_g
  use mod_sanity         , only: test_sanity_input,test_sanity_grid,test_sanity_solver
  use mod_scal           , only: scalar,initialize_scalars,bulk_forcing_s
  use mod_solve_helmholtz, only: solve_helmholtz,rhs_bound
#if !(defined(_OPENACC) || defined(_OPENMP))
  use mod_solver         , only: solver
#else
  use mod_solver_gpu     , only: solver => solver_gpu
  use mod_workspaces     , only: init_wspace_arrays,set_cufft_wspace,cudecomp_finalize
  use mod_common_cudecomp, only: istream_acc_queue_1,ap_z_dtdma
#endif
  use mod_updatep        , only: updatep
  use mod_posix          , only: rename_file,read_link
  use mod_utils          , only: bulk_mean
#if defined(_OPENACC) || defined(_OPENMP)
  use mod_utils          , only: device_memory_footprint
#endif
  use mod_types
  use omp_lib
  implicit none
  integer , dimension(3) :: lo,hi,n,n_x_fft,n_y_fft,lo_z,hi_z,n_z
  real(rp), target, allocatable, dimension(:,:,:) :: u,v,w,p,pp
  real(rp), allocatable, dimension(:,:,:) :: dudtrko,dvdtrko,dwdtrko
  real(rp), dimension(0:1,3,3) :: tau,tauo
  real(rp), dimension(3) :: f
#if !(defined(_OPENACC) || defined(_OPENMP)) || defined(_USE_HIP)
  type(C_PTR), dimension(2,2) :: arrplanp
#else
  integer    , dimension(2,2) :: arrplanp
#endif
  real(rp), allocatable, dimension(:) :: lambdaxp_g,lambdayp_g
  real(rp), allocatable, dimension(:,:) :: lambdaxyp
  real(rp), allocatable, dimension(:,:) :: eigvecxp_fwd,eigvecxp_bwd,eigvecyp_fwd,eigvecyp_bwd
  real(rp), allocatable, dimension(:) :: ap,bp,cp
  integer , dimension(3) :: n_z_d
  real(rp), allocatable, dimension(:,:,:) :: ap_d,cp_d
  logical :: is_dtdma_update_p
  real(rp), dimension(2) :: normfftp
  type(rhs_bound) :: rhsbp
  real(rp) :: alpha
#if !(defined(_OPENACC) || defined(_OPENMP)) || defined(_USE_HIP)
  type(C_PTR), dimension(2,2) :: arrplanu,arrplanv,arrplanw
#else
  integer    , dimension(2,2) :: arrplanu,arrplanv,arrplanw
#endif
  real(rp), allocatable, dimension(:) :: lambdaxu_g,lambdayu_g,lambdaxv_g,lambdayv_g,lambdaxw_g,lambdayw_g
  real(rp), allocatable, dimension(:,:) :: lambdaxyu,lambdaxyv,lambdaxyw
  real(rp), allocatable, dimension(:,:) :: eigvecxu_fwd,eigvecxu_bwd,eigvecyu_fwd,eigvecyu_bwd, &
                                           eigvecxv_fwd,eigvecxv_bwd,eigvecyv_fwd,eigvecyv_bwd, &
                                           eigvecxw_fwd,eigvecxw_bwd,eigvecyw_fwd,eigvecyw_bwd
  real(rp), allocatable, dimension(:) :: au,av,aw,bu,bv,bw,cu,cv,cw
  real(rp), dimension(2) :: normfftu,normfftv,normfftw
  type(rhs_bound) :: rhsbu,rhsbv,rhsbw
  !
  real(rp) :: dt,dti,dt_cfl,time,time_start,dtrk,dtrki,divtot,divmax
  integer :: irk,istep,iunit
  real(rp), allocatable, dimension(:) :: dxc  ,dxf  ,xc  ,xf  ,dxci  ,dxfi, &
                                         dxc_g,dxf_g,xc_g,xf_g,dxci_g,dxfi_g, &
                                         dyc  ,dyf  ,yc  ,yf  ,dyci  ,dyfi, &
                                         dyc_g,dyf_g,yc_g,yf_g,dyci_g,dyfi_g, &
                                         dzc  ,dzf  ,zc  ,zf  ,dzci  ,dzfi, &
                                         dzc_g,dzf_g,zc_g,zf_g,dzci_g,dzfi_g
  logical, dimension(3) :: is_periodic
  real(rp) :: meanvelu,meanvelv,meanvelw
  real(rp), dimension(3) :: dpdl
  logical , dimension(3) :: is_forced_rk
  integer , dimension(2) :: halos_correc
  !
  type(scalar), target, allocatable, dimension(:) :: scalars
  type(scalar), pointer :: s
  real(rp) :: meanscal
  real(rp), allocatable, dimension(:) :: fs
  integer :: iscal,is
  !
  !real(rp), allocatable, dimension(:) :: var
  real(rp), dimension(42) :: var
  !
  real(rp) :: dt12,dt12av,dt12min,dt12max
  real(dp) :: twi,tw
  !
  integer  :: savecounter
  character(len=7  ) :: fldnum
  character(len=3  ) :: scalnum
  character(len=4  ) :: chkptnum
  character(len=100) :: filename
  character(len=256) :: fname_save
  logical :: is_save_tmp,is_saved,is_written
  integer :: istat
  type :: arr_ptr
    real(rp), pointer, contiguous , dimension(:,:,:) :: arr
  end type arr_ptr
  type(arr_ptr)    , allocatable, dimension(:) ::   io_vars
  integer          , allocatable, dimension(:,:) ::    nh_io
  character(len=10), allocatable, dimension(:) :: c_io_vars
  integer :: q,qq,k
  logical :: is_done,kill
  !
  call MPI_INIT(ierr)
  call MPI_COMM_RANK(MPI_COMM_WORLD,myid,ierr)
  !
  ! read parameter file
  !
  call read_input(myid)
  !
  ! initialize MPI/OpenMP
  !
  call initmpi(ng,dims,is_poisson_fft,cbcpre,nh_g,lo,hi,n,n_x_fft,n_y_fft,lo_z,hi_z,n_z,nb,is_bound)
  twi = MPI_WTIME()
  savecounter = 0
  !
  ! allocate variables
  !
  allocate(u( 1-nh_v:n(1)+nh_v,1-nh_v:n(2)+nh_v,1-nh_v:n(3)+nh_v), &
           v( 1-nh_v:n(1)+nh_v,1-nh_v:n(2)+nh_v,1-nh_v:n(3)+nh_v), &
           w( 1-nh_v:n(1)+nh_v,1-nh_v:n(2)+nh_v,1-nh_v:n(3)+nh_v), &
           p( 1-nh_p:n(1)+nh_p,1-nh_p:n(2)+nh_p,1-nh_p:n(3)+nh_p), &
           pp(1-nh_p:n(1)+nh_p,1-nh_p:n(2)+nh_p,1-nh_p:n(3)+nh_p))
  allocate(dudtrko(n(1),n(2),n(3)), &
           dvdtrko(n(1),n(2),n(3)), &
           dwdtrko(n(1),n(2),n(3)))
  allocate(lambdaxp_g(ng(1)),lambdayp_g(ng(2)),lambdaxyp(n_z(1),n_z(2)))
  allocate(eigvecxp_fwd(ng(1),ng(1)),eigvecxp_bwd(ng(1),ng(1)), &
           eigvecyp_fwd(ng(2),ng(2)),eigvecyp_bwd(ng(2),ng(2)))
  allocate(ap(n_z(3)),bp(n_z(3)),cp(n_z(3)))
  if(is_poisson_dtdma) then
#if defined(_OPENACC) || defined(_OPENMP)
    n_z_d(:) = ap_z_dtdma%shape(:)
#else
    n_z_d(:) = dinfo_dtdma%zsz(:)
#endif
    allocate(ap_d(n_z_d(1),n_z_d(2),n_z_d(3)), &
             cp_d(n_z_d(1),n_z_d(2),n_z_d(3)))
  end if
  allocate(dxc( 1-nh_g:n(1)+nh_g),dxf( 1-nh_g:n(1)+nh_g), &
           xc(  1-nh_g:n(1)+nh_g),xf(  1-nh_g:n(1)+nh_g), &
           dxci(1-nh_g:n(1)+nh_g),dxfi(1-nh_g:n(1)+nh_g), &
           dyc( 1-nh_g:n(2)+nh_g),dyf( 1-nh_g:n(2)+nh_g), &
           yc(  1-nh_g:n(2)+nh_g),yf(  1-nh_g:n(2)+nh_g), &
           dyci(1-nh_g:n(2)+nh_g),dyfi(1-nh_g:n(2)+nh_g), &
           dzc( 1-nh_g:n(3)+nh_g), &
           dzf( 1-nh_g:n(3)+nh_g), &
           zc(  1-nh_g:n(3)+nh_g), &
           zf(  1-nh_g:n(3)+nh_g), &
           dzci(1-nh_g:n(3)+nh_g), &
           dzfi(1-nh_g:n(3)+nh_g))
  allocate(dxc_g( 1-nh_g:ng(1)+nh_g),dxf_g( 1-nh_g:ng(1)+nh_g), &
           xc_g(  1-nh_g:ng(1)+nh_g),xf_g(  1-nh_g:ng(1)+nh_g), &
           dxci_g(1-nh_g:ng(1)+nh_g),dxfi_g(1-nh_g:ng(1)+nh_g), &
           dyc_g( 1-nh_g:ng(2)+nh_g),dyf_g( 1-nh_g:ng(2)+nh_g), &
           yc_g(  1-nh_g:ng(2)+nh_g),yf_g(  1-nh_g:ng(2)+nh_g), &
           dyci_g(1-nh_g:ng(2)+nh_g),dyfi_g(1-nh_g:ng(2)+nh_g), &
           dzc_g( 1-nh_g:ng(3)+nh_g), &
           dzf_g( 1-nh_g:ng(3)+nh_g), &
           zc_g(  1-nh_g:ng(3)+nh_g), &
           zf_g(  1-nh_g:ng(3)+nh_g), &
           dzci_g(1-nh_g:ng(3)+nh_g), &
           dzfi_g(1-nh_g:ng(3)+nh_g))
  allocate(rhsbp%x(n(2),n(3),0:1), &
           rhsbp%y(n(1),n(3),0:1), &
           rhsbp%z(n(1),n(2),0:1))
  if(impdiff_mode /= impdiff_explicit) then
    allocate(lambdaxu_g(ng(1)),lambdayu_g(ng(2)), &
             lambdaxv_g(ng(1)),lambdayv_g(ng(2)), &
             lambdaxw_g(ng(1)),lambdayw_g(ng(2)))
    allocate(lambdaxyu(n_z(1),n_z(2)), &
             lambdaxyv(n_z(1),n_z(2)), &
             lambdaxyw(n_z(1),n_z(2)))
    allocate(eigvecxu_fwd(ng(1),ng(1)),eigvecxu_bwd(ng(1),ng(1)), &
             eigvecyu_fwd(ng(2),ng(2)),eigvecyu_bwd(ng(2),ng(2)), &
             eigvecxv_fwd(ng(1),ng(1)),eigvecxv_bwd(ng(1),ng(1)), &
             eigvecyv_fwd(ng(2),ng(2)),eigvecyv_bwd(ng(2),ng(2)), &
             eigvecxw_fwd(ng(1),ng(1)),eigvecxw_bwd(ng(1),ng(1)), &
             eigvecyw_fwd(ng(2),ng(2)),eigvecyw_bwd(ng(2),ng(2)))
    allocate(au(n_z(3)),bu(n_z(3)),cu(n_z(3)), &
             av(n_z(3)),bv(n_z(3)),cv(n_z(3)), &
             aw(n_z(3)),bw(n_z(3)),cw(n_z(3)))
    allocate(rhsbu%x(n(2),n(3),0:1), &
             rhsbu%y(n(1),n(3),0:1), &
             rhsbu%z(n(1),n(2),0:1), &
             rhsbv%x(n(2),n(3),0:1), &
             rhsbv%y(n(1),n(3),0:1), &
             rhsbv%z(n(1),n(2),0:1), &
             rhsbw%x(n(2),n(3),0:1), &
             rhsbw%y(n(1),n(3),0:1), &
             rhsbw%z(n(1),n(2),0:1))
  end if
  !
  allocate(scalars(nscal))
  call initialize_scalars(scalars,nscal,ng,n,nh_s,n_z)
  allocate(fs(nscal))
  !$acc enter data copyin(scalars(:))
  !
  if(is_debug) then
    if(myid == 0) print*, '*** CaNS build information ***'
    if(myid == 0) print*, 'Compiler version: ', compiler_version()
    if(myid == 0) print*, 'Compiler options: ', compiler_options()
    block
      character(len=MPI_MAX_LIBRARY_VERSION_STRING) :: mpi_version
      integer :: ilen
      call MPI_GET_LIBRARY_VERSION(mpi_version,ilen,ierr)
      if(myid == 0) print*, 'MPI version: ', trim(mpi_version)
    end block
    if(myid == 0) print*, ''
  end if
  if(myid == 0) print*, '*******************************'
  if(myid == 0) print*, '*** Beginning of simulation ***'
  if(myid == 0) print*, '*******************************'
  if(myid == 0) print*, ''
  is_periodic(:) = cbcpre(0,:)//cbcpre(1,:) == 'PP'
  call initgrid(gtype(1),ng(1),nh_g,gr(1),l(1),dxc_g,dxf_g,xc_g,xf_g,is_periodic(1),is_gridpoint_natural_channel(1))
  call initgrid(gtype(2),ng(2),nh_g,gr(2),l(2),dyc_g,dyf_g,yc_g,yf_g,is_periodic(2),is_gridpoint_natural_channel(2))
  call initgrid(gtype(3),ng(3),nh_g,gr(3),l(3),dzc_g,dzf_g,zc_g,zf_g,is_periodic(3),is_gridpoint_natural_channel(3))
  if(myid == 0) then
    open(newunit=iunit,file=trim(datadir)//'geometry.out',status='replace')
    write(iunit,'(*(1x,i0))') ng(1),ng(2),ng(3)
    write(iunit,'(*(1x,es24.16e3))') l(1),l(2),l(3)
    close(iunit)
    call save_grid(datadir,'grid_x',ng(1),nh_g,xc_g,xf_g,dxc_g,dxf_g)
    call save_grid(datadir,'grid_y',ng(2),nh_g,yc_g,yf_g,dyc_g,dyf_g)
    call save_grid(datadir,'grid_z',ng(3),nh_g,zc_g,zf_g,dzc_g,dzf_g)
  end if
  !$acc        enter data copyin(lo,hi,n) async
  !$omp target enter data map(to:lo,hi,n)
  !$acc        enter data copyin(bforce,l) async
  !$omp target enter data map(to:bforce,l)
  !$acc        enter data copyin(gacc) async
  !$omp target enter data map(to:gacc)
  !$acc        enter data copyin(xc_g,xf_g,dxc_g,dxf_g) async
  !$omp target enter data map(to:xc_g,xf_g,dxc_g,dxf_g)
  !$acc        enter data create(   xc,xf,dxc,dxf,dxci,dxfi,dxci_g,dxfi_g) async
  !$omp target enter data map(alloc:xc,xf,dxc,dxf,dxci,dxfi,dxci_g,dxfi_g)
  !$acc        enter data copyin(yc_g,yf_g,dyc_g,dyf_g) async
  !$omp target enter data map(to:yc_g,yf_g,dyc_g,dyf_g)
  !$acc        enter data create(   yc,yf,dyc,dyf,dyci,dyfi,dyci_g,dyfi_g) async
  !$omp target enter data map(alloc:yc,yf,dyc,dyf,dyci,dyfi,dyci_g,dyfi_g)
  !$acc        enter data copyin(zc_g,zf_g,dzc_g,dzf_g) async
  !$omp target enter data map(to:zc_g,zf_g,dzc_g,dzf_g)
  !$acc        enter data create(   zc,zf,dzc,dzf,dzci,dzfi,dzci_g,dzfi_g) async
  !$omp target enter data map(alloc:zc,zf,dzc,dzf,dzci,dzfi,dzci_g,dzfi_g)
  !
  !$acc parallel     loop default(present) private(q) async
  !$omp target teams loop                  private(q)
  do qq=lo(1)-nh_g,hi(1)+nh_g
    q = qq-(lo(1)-1)
    xc( q) = xc_g(qq)
    xf( q) = xf_g(qq)
    dxc(q) = dxc_g(qq)
    dxf(q) = dxf_g(qq)
    dxci(q) = dxc(q)**(-1)
    dxfi(q) = dxf(q)**(-1)
  end do
  !$acc parallel     loop default(present) private(q) async
  !$omp target teams loop                  private(q)
  do qq=lo(2)-nh_g,hi(2)+nh_g
    q = qq-(lo(2)-1)
    yc( q) = yc_g(qq)
    yf( q) = yf_g(qq)
    dyc(q) = dyc_g(qq)
    dyf(q) = dyf_g(qq)
    dyci(q) = dyc(q)**(-1)
    dyfi(q) = dyf(q)**(-1)
  end do
  !$acc parallel     loop default(present) private(q) async
  !$omp target teams loop                  private(q)
  do qq=lo(3)-nh_g,hi(3)+nh_g
    q = qq-(lo(3)-1)
    zc( q) = zc_g(qq)
    zf( q) = zf_g(qq)
    dzc(q) = dzc_g(qq)
    dzf(q) = dzf_g(qq)
    dzci(q) = dzc(q)**(-1)
    dzfi(q) = dzf(q)**(-1)
  end do
  !$acc        data copy(  ng) async
  !$omp target data map(to:ng)
  !$acc parallel     loop default(present) async
  !$omp target teams loop
  do q=1-nh_g,ng(1)+nh_g
    dxci_g(q) = dxc_g(q)**(-1)
    dxfi_g(q) = dxf_g(q)**(-1)
  end do
  !$acc parallel     loop default(present) async
  !$omp target teams loop
  do q=1-nh_g,ng(2)+nh_g
    dyci_g(q) = dyc_g(q)**(-1)
    dyfi_g(q) = dyf_g(q)**(-1)
  end do
  !$acc parallel     loop default(present) async
  !$omp target teams loop
  do k=1-nh_g,ng(3)+nh_g
    dzci_g(k) = dzc_g(k)**(-1)
    dzfi_g(k) = dzf_g(k)**(-1)
  end do
  !$omp end target data
  !$acc end        data
  !$acc update self(       xc,xf,dxc,dxf,dxci,dxfi) async
  !$omp target update from(xc,xf,dxc,dxf,dxci,dxfi)
  !$acc        exit data copyout( xc_g,xf_g,dxc_g,dxf_g,dxci_g,dxfi_g) async ! not needed on the device
  !$omp target exit data map(from:xc_g,xf_g,dxc_g,dxf_g,dxci_g,dxfi_g)
  !$acc update self(       yc,yf,dyc,dyf,dyci,dyfi) async
  !$omp target update from(yc,yf,dyc,dyf,dyci,dyfi)
  !$acc        exit data copyout( yc_g,yf_g,dyc_g,dyf_g,dyci_g,dyfi_g) async ! not needed on the device
  !$omp target exit data map(from:yc_g,yf_g,dyc_g,dyf_g,dyci_g,dyfi_g)
  !$acc update self(       zc,zf,dzc,dzf,dzci,dzfi) async
  !$omp target update from(zc,zf,dzc,dzf,dzci,dzfi)
  !$acc        exit data copyout( zc_g,zf_g,dzc_g,dzf_g,dzci_g,dzfi_g) async ! not needed on the device
  !$omp target exit data map(from:zc_g,zf_g,dzc_g,dzf_g,dzci_g,dzfi_g)
  !$acc wait
  !
  ! test input files before proceeding with the calculation
  !
  call test_sanity_input(ng,dims,stop_type,cbcvel,cbcpre,bcvel,bcpre,is_forced)
  call test_sanity_grid(is_poisson_fft,nh_g,dxf,dyf)
  !
  ! initialize Poisson solver
  !
  call initsolver(is_poisson_fft,ng,nh_g,n_x_fft,n_y_fft,lo_z,hi_z,dxci_g,dxfi_g,dyci_g,dyfi_g,dzci_g,dzfi_g, &
                  cbcpre,bcpre(:,:),lambdaxp_g,lambdayp_g,lambdaxyp,eigvecxp_fwd,eigvecxp_bwd,eigvecyp_fwd,eigvecyp_bwd, &
                  ['c','c','c'],ap,bp,cp,arrplanp,normfftp,rhsbp%x,rhsbp%y,rhsbp%z)
  deallocate(lambdaxp_g,lambdayp_g)
  !$acc        enter data copyin(lambdaxyp,eigvecxp_fwd,eigvecxp_bwd,eigvecyp_fwd,eigvecyp_bwd,ap,bp,cp) async
  !$omp target enter data map(to:lambdaxyp,eigvecxp_fwd,eigvecxp_bwd,eigvecyp_fwd,eigvecyp_bwd,ap,bp,cp)
  !$acc        enter data copyin(rhsbp,rhsbp%x,rhsbp%y,rhsbp%z) async
  !$omp target enter data map(to:rhsbp,rhsbp%x,rhsbp%y,rhsbp%z)
  if(is_poisson_dtdma) then
    !$acc        enter data create(   ap_d,cp_d) async
    !$omp target enter data map(alloc:ap_d,cp_d)
  end if
  !$acc wait
  if(impdiff_mode /= impdiff_explicit) then
    call initsolver(is_poisson_fft,ng,nh_g,n_x_fft,n_y_fft,lo_z,hi_z,dxci_g,dxfi_g,dyci_g,dyfi_g,dzci_g,dzfi_g, &
                    cbcvel(:,:,1),bcvel(:,:,1), &
                    lambdaxu_g,lambdayu_g,lambdaxyu,eigvecxu_fwd,eigvecxu_bwd,eigvecyu_fwd,eigvecyu_bwd, &
                    ['f','c','c'],au,bu,cu,arrplanu,normfftu,rhsbu%x,rhsbu%y,rhsbu%z)
    call initsolver(is_poisson_fft,ng,nh_g,n_x_fft,n_y_fft,lo_z,hi_z,dxci_g,dxfi_g,dyci_g,dyfi_g,dzci_g,dzfi_g, &
                    cbcvel(:,:,2),bcvel(:,:,2), &
                    lambdaxv_g,lambdayv_g,lambdaxyv,eigvecxv_fwd,eigvecxv_bwd,eigvecyv_fwd,eigvecyv_bwd, &
                    ['c','f','c'],av,bv,cv,arrplanv,normfftv,rhsbv%x,rhsbv%y,rhsbv%z)
    call initsolver(is_poisson_fft,ng,nh_g,n_x_fft,n_y_fft,lo_z,hi_z,dxci_g,dxfi_g,dyci_g,dyfi_g,dzci_g,dzfi_g, &
                    cbcvel(:,:,3),bcvel(:,:,3), &
                    lambdaxw_g,lambdayw_g,lambdaxyw,eigvecxw_fwd,eigvecxw_bwd,eigvecyw_fwd,eigvecyw_bwd, &
                    ['c','c','f'],aw,bw,cw,arrplanw,normfftw,rhsbw%x,rhsbw%y,rhsbw%z)
    do iscal=1,nscal
      s => scalars(iscal)
      call initsolver(is_poisson_fft,ng,nh_g,n_x_fft,n_y_fft,lo_z,hi_z,dxci_g,dxfi_g,dyci_g,dyfi_g,dzci_g,dzfi_g, &
                      s%cbc,s%bc,s%lambdax_g,s%lambday_g,s%lambdaxy,s%eigvecx_fwd,s%eigvecx_bwd,s%eigvecy_fwd,s%eigvecy_bwd, &
                      ['c','c','c'],s%a,s%b,s%c,s%arrplan,s%normfft,s%rhsb%x,s%rhsb%y,s%rhsb%z)
    end do
    if(impdiff_mode == impdiff_z .or. impdiff_mode == impdiff_yz) then
      deallocate(lambdaxu_g,lambdaxv_g,lambdaxw_g)
      deallocate(lambdaxyu,lambdaxyv,lambdaxyw)
      deallocate(eigvecxu_fwd,eigvecxu_bwd,eigvecxv_fwd,eigvecxv_bwd,eigvecxw_fwd,eigvecxw_bwd)
      call fftend(arrplanu,1)
      call fftend(arrplanv,1)
      call fftend(arrplanw,1)
      deallocate(rhsbu%x,rhsbv%x,rhsbw%x)
      do iscal=1,nscal
        s => scalars(iscal)
        deallocate(s%lambdax_g)
        deallocate(s%rhsb%x)
        deallocate(s%lambdaxy)
        deallocate(s%eigvecx_fwd,s%eigvecx_bwd)
        call fftend(s%arrplan,1)
      end do
    end if
    if(impdiff_mode == impdiff_z) then
      deallocate(lambdayu_g,lambdayv_g,lambdayw_g)
      deallocate(eigvecyu_fwd,eigvecyu_bwd,eigvecyv_fwd,eigvecyv_bwd,eigvecyw_fwd,eigvecyw_bwd)
      call fftend(arrplanu,2)
      call fftend(arrplanv,2)
      call fftend(arrplanw,2)
      deallocate(rhsbu%y,rhsbv%y,rhsbw%y)
      do iscal=1,nscal
        s => scalars(iscal)
        deallocate(s%lambday_g)
        deallocate(s%rhsb%y)
        deallocate(s%eigvecy_fwd,s%eigvecy_bwd)
        call fftend(s%arrplan,2)
      end do
    else if(impdiff_mode == impdiff_xyz) then
      deallocate(lambdaxu_g,lambdayu_g,lambdaxv_g,lambdayv_g,lambdaxw_g,lambdayw_g)
      do iscal=1,nscal
        s => scalars(iscal)
        deallocate(s%lambdax_g,s%lambday_g)
      end do
    end if
    !$acc        enter data copyin(lambdaxyu,lambdayu_g,eigvecxu_fwd,eigvecxu_bwd,eigvecyu_fwd,eigvecyu_bwd,au,bu,cu) async
    !$omp target enter data map(to:lambdaxyu,lambdayu_g,eigvecxu_fwd,eigvecxu_bwd,eigvecyu_fwd,eigvecyu_bwd,au,bu,cu)
    !$acc        enter data copyin(lambdaxyv,lambdayv_g,eigvecxv_fwd,eigvecxv_bwd,eigvecyv_fwd,eigvecyv_bwd,av,bv,cv) async
    !$omp target enter data map(to:lambdaxyv,lambdayv_g,eigvecxv_fwd,eigvecxv_bwd,eigvecyv_fwd,eigvecyv_bwd,av,bv,cv)
    !$acc        enter data copyin(lambdaxyw,lambdayw_g,eigvecxw_fwd,eigvecxw_bwd,eigvecyw_fwd,eigvecyw_bwd,aw,bw,cw) async
    !$omp target enter data map(to:lambdaxyw,lambdayw_g,eigvecxw_fwd,eigvecxw_bwd,eigvecyw_fwd,eigvecyw_bwd,aw,bw,cw)
    !$acc        enter data copyin(rhsbu,rhsbu%x,rhsbu%y,rhsbu%z) async
    !$omp target enter data map(to:rhsbu,rhsbu%x,rhsbu%y,rhsbu%z)
    !$acc        enter data copyin(rhsbv,rhsbv%x,rhsbv%y,rhsbv%z) async
    !$omp target enter data map(to:rhsbv,rhsbv%x,rhsbv%y,rhsbv%z)
    !$acc        enter data copyin(rhsbw,rhsbw%x,rhsbw%y,rhsbw%z) async
    !$omp target enter data map(to:rhsbw,rhsbw%x,rhsbw%y,rhsbw%z)
    do iscal=1,nscal
      s => scalars(iscal)
      !$acc        enter data copyin(s%lambdaxy,s%lambday_g,s%eigvecx_fwd,s%eigvecx_bwd,s%eigvecy_fwd,s%eigvecy_bwd,s%a,s%b,s%c) async
      !$omp target enter data map(to:s%lambdaxy,s%lambday_g,s%eigvecx_fwd,s%eigvecx_bwd,s%eigvecy_fwd,s%eigvecy_bwd,s%a,s%b,s%c)
      !$acc        enter data copyin(s%rhsb,s%rhsb%x,s%rhsb%y,s%rhsb%z) async
      !$omp target enter data map(to:s%rhsb,s%rhsb%x,s%rhsb%y,s%rhsb%z)
    end do
    !$acc wait
  end if
#if defined(_OPENACC) || defined(_OPENMP)
  !
  ! determine workspace sizes and allocate the memory
  !
  call init_wspace_arrays()
  call set_cufft_wspace(pack(arrplanp,.true.),istream_acc_queue_1)
  if(impdiff_mode == impdiff_yz .or. impdiff_mode == impdiff_xyz) then
    call set_cufft_wspace(pack(arrplanu,.true.),istream_acc_queue_1)
    call set_cufft_wspace(pack(arrplanv,.true.),istream_acc_queue_1)
    call set_cufft_wspace(pack(arrplanw,.true.),istream_acc_queue_1)
    do iscal=1,nscal
      call set_cufft_wspace(pack(scalars(iscal)%arrplan,.true.),istream_acc_queue_1)
    end do
  end if
  if(myid == 0) print*,'*** Device memory footprint (Gb): ', &
                  device_memory_footprint(n,nh_v,nh_p,nh_s,nh_g,n_z,nscal)/(1._sp*1024**3), ' ***'
#endif
  if(is_debug_poisson) then
    call test_sanity_solver(ng,lo,hi,n,nh_v,nh_p,nh_g,n_x_fft,n_y_fft,lo_z,hi_z,n_z,is_poisson_fft,l, &
                            dxc,dxf,dyc,dyf,dzc,dzf,dxci,dxfi,dyci,dyfi,dzci,dzfi,dxci_g,dxfi_g,dyci_g,dyfi_g,dzci_g,dzfi_g, &
                            nb,is_bound,cbcvel,cbcpre,bcvel,bcpre)
  end if
  !
  allocate(io_vars(4+nscal),c_io_vars(4+nscal),nh_io(3,4+nscal)) ! u,v,w,p,scalars
  nh_io(:,1:3) = nh_v; nh_io(:,4) = nh_p; nh_io(:,5:) = nh_s
  io_vars(1)%arr => u; c_io_vars(1) = 'u'
  io_vars(2)%arr => v; c_io_vars(2) = 'v'
  io_vars(3)%arr => w; c_io_vars(3) = 'w'
  io_vars(4)%arr => p; c_io_vars(4) = 'p'
  do iscal=1,nscal
    write(scalnum,'(i3.3)') iscal
    io_vars(4+iscal)%arr => scalars(iscal)%val; c_io_vars(4+iscal) = 's_'//scalnum
  end do
  !
  is_dtdma_update_p = .true.
  !
  u(:,:,:)  = 0.
  v(:,:,:)  = 0.
  w(:,:,:)  = 0.
  p(:,:,:)  = 0.
  pp(:,:,:) = 0.
  do iscal=1,nscal
    scalars(iscal)%val(:,:,:) = 0.
  end do
  if(.not.restart) then
    istep = 0
    time = 0.
    call initflow(inivel,cbcvel,bcvel,ng,lo,nh_v,nh_p,nh_g,l,xc,xf,yc,yf,zc,zf,dxc,dxf,dyc,dyf,dzc,dzf, &
                  visc,is_forced,velf,bforce,is_wallturb,u,v,w,p)
    do iscal=1,nscal
      s => scalars(iscal)
      call initscal(s%ini,s%bc,ng,lo,nh_s,nh_g,l,xc,xf,yc,yf,zc,zf,dxc,dxf,dyc,dyf,dzc,dzf,s%alpha,s%is_forced,s%scalf,s%val)
    end do
    if(myid == 0) print*, '*** Initial condition successfully set ***'
  else
    do is=1,4+nscal
      call load_one('r',trim(datadir)//'fld_'//trim(c_io_vars(is))//trim(io_ext), &
                    MPI_COMM_WORLD,ng,nh_io(:,is),nh_g,lo,hi,io_vars(is)%arr,trim(c_io_vars(is)),time,istep, &
                    is_check_time=is > 1)
    end do
    if(myid == 0) print*, '*** Checkpoint loaded at time = ', time, 'time step = ', istep, '. ***'
    if(is_overwrite_save.and.nsaves_max > 0) then
      if(myid == 0) then
        istat = read_link(trim(datadir)//'fld_'//trim(c_io_vars(1))//trim(io_ext),fname_save)
        if(istat == 0) read(fname_save(5:8),'(i4)',iostat=istat) savecounter
        if(istat /= 0) savecounter = 0
      end if
      call MPI_BCAST(savecounter,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    end if
  end if
  !$acc        enter data copyin(u,v,w,p,pp,dudtrko,dvdtrko,dwdtrko)
  !$omp target enter data map(to:u,v,w,p,pp,dudtrko,dvdtrko,dwdtrko)
  call bounduvw(cbcvel,n,nh_v,nh_g,bcvel,nb,is_bound,dxc,dxf,dyc,dyf,dzc,dzf,u,v,w,restart)
  call boundp(cbcpre,n,nh_p,nh_g,bcpre,nb,is_bound,dxc,dyc,dzc,p,1)
  do iscal=1,nscal
    s => scalars(iscal)
    !$acc        enter data copyin(s%val,s%dsdtrko) async(1)
    !$omp target enter data map(to:s%val,s%dsdtrko)
    call boundp(s%cbc,n,nh_s,nh_g,s%bc,nb,is_bound,dxc,dyc,dzc,s%val)
  end do
  !$acc wait
  !
  ! post-process and write initial condition
  !
  write(fldnum,'(i7.7)') istep
  !$acc wait ! not needed but to prevent possible future issues
  !$acc        update self(u,v,w,p)
  !$omp target update from(u,v,w,p)
  do iscal=1,nscal
    !$acc        update self(scalars(iscal)%val)
    !$omp target update from(scalars(iscal)%val)
  end do
  if(is_output_due(istep,iout1d,tout1d,time,time,restart)) then
    include 'out1d.h90'
  end if
  if(is_output_due(istep,iout2d,tout2d,time,time,restart)) then
    include 'out2d.h90'
  end if
  if(is_output_due(istep,iout3d,tout3d,time,time,restart)) then
    include 'out3d.h90'
  end if
  !
  call chkdt(n,nh_v,nh_g,dxci,dxfi,dyci,dyfi,dzci,dzfi,visc,alpha_max,u,v,w,dt_cfl)
  dt = merge(dt_f,min(cfl*dt_cfl,dtmax),dt_f > 0.)
  if(myid == 0) print*, 'dt_cfl = ', dt_cfl, 'dt = ', dt
  dti = 1./dt
  kill = .false.
  is_forced_rk(:) = is_forced(:).and..not.is_bulk_forcing_wall_shear
  halos_correc(:) = merge(HALO_BOTH,[HALO_UPPER,HALO_NONE],nh_v > nh_p)
  tau(:,:,:) = 0.
  !
  ! main loop
  !
  if(myid == 0) print*, '*** Calculation loop starts now ***'
  is_done = .false.
  do while(.not.is_done)
    if(is_timing) then
      !$acc wait(1)
      dt12 = MPI_WTIME()
    end if
    istep = istep + 1
    time_start = time
    time = time + dt
    if(myid == 0) print*, 'Time step #', istep, 'Time = ', time
    dpdl(:)     = 0.
    fs(1:nscal) = 0.
    do irk=1,3
      dtrk = sum(rkcoeff(:,irk))*dt
      dtrki = dtrk**(-1)
      do iscal=1,nscal
        s => scalars(iscal)
        call rk_scal(rkcoeff(:,irk),n,nh_v,nh_s,nh_g,l,dxci,dxfi,dyci,dyfi,dzci,dzfi,dxf,dyf,dzf,s%alpha,dt,is_bound,u,v,w, &
                     s%is_forced,s%scalf,s%source,s%fluxo,s%dsdtrko,s%val,s%f)
        call bulk_forcing_s(n,nh_s,s%is_forced,s%f,s%val)
        fs(iscal) = fs(iscal) + s%f
        if(impdiff_mode /= impdiff_explicit) then
          call solve_helmholtz(n,nh_s,ng,hi,is_poisson_fft,s%arrplan,s%normfft,-0.5*s%alpha*dtrk, &
                               s%lambday_g,s%lambdaxy,s%eigvecx_fwd,s%eigvecx_bwd,s%eigvecy_fwd,s%eigvecy_bwd, &
                               s%a,s%b,s%c,s%rhsb%x,s%rhsb%y,s%rhsb%z,is_bound,s%cbc,['c','c','c'],s%val)
        end if
        call boundp(s%cbc,n,nh_s,nh_g,s%bc,nb,is_bound,dxc,dyc,dzc,s%val)
      end do
      if(is_bulk_forcing_wall_shear) then
        tauo(:,:,:) = tau(:,:,:)
        call cmpt_wallshear(n,nh_v,nh_g,is_forced,is_bound,l,dxci,dxfi,dyci,dyfi,dzci,dzfi,visc,u,v,w, &
                            tau(:,:,1),tau(:,:,2),tau(:,:,3))
      end if
      call rk(rkcoeff(:,irk),n,nh_v,nh_p,nh_g,l,dxci,dxfi,dyci,dyfi,dzci,dzfi,dxc,dxf,dyc,dyf,dzc,dzf,dt,visc,p, &
              is_forced_rk,velf,bforce,gacc,beta,scalars,dudtrko,dvdtrko,dwdtrko,u,v,w,f)
      if(impdiff_mode /= impdiff_explicit) then
        alpha = -.5*visc*dtrk
        call solve_helmholtz(n,nh_v,ng,hi,is_poisson_fft,arrplanu,normfftu,alpha, &
                             lambdayu_g,lambdaxyu,eigvecxu_fwd,eigvecxu_bwd,eigvecyu_fwd,eigvecyu_bwd, &
                             au,bu,cu,rhsbu%x,rhsbu%y,rhsbu%z,is_bound,cbcvel(:,:,1),['f','c','c'],u)
        call solve_helmholtz(n,nh_v,ng,hi,is_poisson_fft,arrplanv,normfftv,alpha, &
                             lambdayv_g,lambdaxyv,eigvecxv_fwd,eigvecxv_bwd,eigvecyv_fwd,eigvecyv_bwd, &
                             av,bv,cv,rhsbv%x,rhsbv%y,rhsbv%z,is_bound,cbcvel(:,:,2),['c','f','c'],v)
        call solve_helmholtz(n,nh_v,ng,hi,is_poisson_fft,arrplanw,normfftw,alpha, &
                             lambdayw_g,lambdaxyw,eigvecxw_fwd,eigvecxw_bwd,eigvecyw_fwd,eigvecyw_bwd, &
                             aw,bw,cw,rhsbw%x,rhsbw%y,rhsbw%z,is_bound,cbcvel(:,:,3),['c','c','f'],w)
      end if
      if(is_bulk_forcing_wall_shear) then
        call bulk_forcing_wall_shear(irk,rkcoeff(:,irk),dt,n,nh_v,nh_g,ng,lo,l,dxci,dxfi,dyci,dyfi,dzci,dzfi, &
                                     dxc,dxf,dyc,dyf,dzc,dzf,dxci_g,dxfi_g,dyci_g,dyfi_g,dzci_g,dzfi_g, &
                                     visc,is_bound,is_forced,velf,bforce,tau,tauo,u,v,w,f)
      end if
      dpdl(:) = dpdl(:) + f(:)
      call bounduvw(cbcvel,n,nh_v,nh_g,bcvel,nb,is_bound,dxc,dxf,dyc,dyf,dzc,dzf,u,v,w,.false.,-1)
      call fillps(n,nh_v,nh_p,nh_g,dxfi,dyfi,dzfi,dtrki,u,v,w,pp)
      call updt_rhs_b(['c','c','c'],cbcpre,n,nh_p,is_bound,rhsbp%x,rhsbp%y,rhsbp%z,pp)
      call solver(n,nh_p,ng,is_poisson_fft,arrplanp,product(normfftp(:)), &
                  lambdaxyp,eigvecxp_fwd,eigvecxp_bwd,eigvecyp_fwd,eigvecyp_bwd, &
                  ap,bp,cp,cbcpre,['c','c','c'],all(cbcpre(:,:) /= 'D'),pp, &
                  is_dtdma_update_p,ap_d,cp_d,impdiff_mode == impdiff_explicit)
      call boundp(cbcpre,n,nh_p,nh_g,bcpre,nb,is_bound,dxc,dyc,dzc,pp)
      call correc(n,nh_v,nh_p,nh_g,dxci,dyci,dzci,dtrk,pp,u,v,w)
      call bounduvw(cbcvel,n,nh_v,nh_g,bcvel,nb,is_bound,dxc,dxf,dyc,dyf,dzc,dzf,u,v,w,.true.,halos_correc(1),halos_correc(2))
      call updatep(n,nh_p,nh_g,dxci,dxfi,dyci,dyfi,dzci,dzfi,alpha,pp,p)
      call boundp(cbcpre,n,nh_p,nh_g,bcpre,nb,is_bound,dxc,dyc,dzc,p,1)
    end do
    dpdl(:)     = -dpdl(:)*dti
    fs(1:nscal) = fs(1:nscal)*dti
    !
    ! check simulation stopping criteria
    !
    if(stop_type(1)) then ! maximum number of time steps reached
      if(istep >= nstep   ) is_done = is_done.or..true.
    end if
    if(stop_type(2)) then ! maximum simulation time reached
      if(time  >= time_max) is_done = is_done.or..true.
    end if
    if(stop_type(3)) then ! maximum wall-clock time reached
      tw = (MPI_WTIME()-twi)/3600.
      call MPI_ALLREDUCE(MPI_IN_PLACE,tw,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
      if(tw    >= tw_max  ) is_done = is_done.or..true.
    end if
    if(icheck > 0.and.mod(istep,max(icheck,1)) == 0) then
      if(myid == 0) print*, 'Checking stability and divergence...'
      call chkdt(n,nh_v,nh_g,dxci,dxfi,dyci,dyfi,dzci,dzfi,visc,alpha_max,u,v,w,dt_cfl)
      dt = merge(dt_f,min(cfl*dt_cfl,dtmax),dt_f > 0.)
      if(myid == 0) print*, 'dt_cfl = ', dt_cfl, 'dt = ', dt
      dti = 1./dt
      call chkdiv(lo,hi,nh_v,nh_g,l,dxfi,dyfi,dzfi,u,v,w,divtot,divmax)
      if(myid == 0) print*, 'Velocity divergence norms: Mean = ', divtot, '| Maximum = ', divmax
      if((divmax > small.and..not.is_mask_divergence_check).or.is_nan(divtot)) then
        if(myid == 0) print*, 'ERROR: maximum divergence is too large.'
        if(myid == 0) print*, 'Aborting...'
        is_done = .true.
        kill = .true.
      end if
    end if
    !
    ! output routines below
    !
    if(is_output_due(istep,iout0d,tout0d,time_start,time)) then
      !allocate(var(4))
      var(1) = 1.*istep
      var(2) = dt
      var(3) = time
      call out0d(trim(datadir)//'time.out',3,var)
      !
      if(any(abs(bforce(:)) > 0.).or.any(abs(dpdl(:)) > 0.)) then
        meanvelu = 0.
        meanvelv = 0.
        meanvelw = 0.
        if(abs(bforce(1)) > 0..or.abs(dpdl(1)) > 0.) then
          call bulk_mean(n,nh_v,nh_g,l,dxc,dyf,dzf,u,meanvelu)
        end if
        if(abs(bforce(2)) > 0..or.abs(dpdl(2)) > 0.) then
          call bulk_mean(n,nh_v,nh_g,l,dxf,dyc,dzf,v,meanvelv)
        end if
        if(abs(bforce(3)) > 0..or.abs(dpdl(3)) > 0.) then
          call bulk_mean(n,nh_v,nh_g,l,dxf,dyf,dzc,w,meanvelw)
        end if
        var(1)   = time
        var(2:4) = bforce(1:3)
        var(5:7) = dpdl(1:3)
        var(8:10) = [meanvelu,meanvelv,meanvelw]
        call out0d(trim(datadir)//'forcing.out',10,var)
      end if
      !
      do iscal=1,nscal
        s => scalars(iscal)
        write(scalnum,'(i3.3)') iscal
        if(s%is_forced.or.abs(s%source) > 0.) then
          meanscal = 0.
          call bulk_mean(n,nh_s,nh_g,l,dxf,dyf,dzf,s%val,meanscal)
          if(.not.s%is_forced) fs(:) = s%source
          var(1:3) = [time,fs(iscal),meanscal]
          call out0d(trim(datadir)//'forcing_s_'//scalnum//'.out',3,var)
        end if
      end do
    end if
    write(fldnum,'(i7.7)') istep
    if(is_output_due(istep,iout1d,tout1d,time_start,time)) then
      !$acc wait
      !$acc        update self(u,v,w,p)
      !$omp target update from(u,v,w,p)
      do iscal=1,nscal
        !$acc        update self(scalars(iscal)%val)
        !$omp target update from(scalars(iscal)%val)
      end do
      include 'out1d.h90'
    end if
    if(is_output_due(istep,iout2d,tout2d,time_start,time)) then
      !$acc wait
      !$acc        update self(u,v,w,p)
      !$omp target update from(u,v,w,p)
      do iscal=1,nscal
        !$acc        update self(scalars(iscal)%val)
        !$omp target update from(scalars(iscal)%val)
      end do
      include 'out2d.h90'
    end if
    if(is_output_due(istep,iout3d,tout3d,time_start,time)) then
      !$acc wait
      !$acc        update self(u,v,w,p)
      !$omp target update from(u,v,w,p)
      do iscal=1,nscal
        !$acc        update self(scalars(iscal)%val)
        !$omp target update from(scalars(iscal)%val)
      end do
      include 'out3d.h90'
    end if
    if((isave > 0.or.tsave > 0.).and.(.not.kill).and.(is_output_due(istep,isave,tsave,time_start,time).or.is_done)) then
      if(is_overwrite_save.and.nsaves_max <= 0) then
        filename = 'fld'
      else
        filename = 'fld_'//fldnum
        if(is_overwrite_save) then
          if(savecounter >= nsaves_max) savecounter = 0
          savecounter = savecounter + 1
          write(chkptnum,'(i4.4)') savecounter
          filename = 'fld_'//chkptnum
        end if
      end if
      !$acc wait
      !$acc        update self(u,v,w,p)
      !$omp target update from(u,v,w,p)
      do iscal=1,nscal
        !$acc        update self(scalars(iscal)%val)
        !$omp target update from(scalars(iscal)%val)
      end do
      is_save_tmp = trim(io_ext) /= '.bp'
      is_saved = .true.
      do is=1,4+nscal
        fname_save = trim(datadir)//trim(filename)//'_'//trim(c_io_vars(is))//trim(io_ext)
        if(is_save_tmp) fname_save = trim(datadir)//'fld_'//trim(c_io_vars(is))//'.tmp'//trim(io_ext)
        select case(trim(c_io_vars(is)))
        case('u')
          call load_one('w',trim(fname_save), &
                        MPI_COMM_WORLD,ng,nh_io(:,is),nh_g,lo,hi,io_vars(is)%arr,trim(c_io_vars(is)),time,istep, &
                        xf_g,yc_g,zc_g,is_written=is_written)
        case('v')
          call load_one('w',trim(fname_save), &
                        MPI_COMM_WORLD,ng,nh_io(:,is),nh_g,lo,hi,io_vars(is)%arr,trim(c_io_vars(is)),time,istep, &
                        xc_g,yf_g,zc_g,is_written=is_written)
        case('w')
          call load_one('w',trim(fname_save), &
                        MPI_COMM_WORLD,ng,nh_io(:,is),nh_g,lo,hi,io_vars(is)%arr,trim(c_io_vars(is)),time,istep, &
                        xc_g,yc_g,zf_g,is_written=is_written)
        case default
          call load_one('w',trim(fname_save), &
                        MPI_COMM_WORLD,ng,nh_io(:,is),nh_g,lo,hi,io_vars(is)%arr,trim(c_io_vars(is)),time,istep, &
                        xc_g,yc_g,zc_g,is_written=is_written)
        end select
        is_saved = is_saved.and.is_written
      end do
      !
      ! an incomplete checkpoint does not replace the previous one, and its slot is used again by the next one
      !
      if(.not.is_saved.and.is_overwrite_save.and.nsaves_max > 0) savecounter = savecounter - 1
      if(is_saved.and.is_save_tmp) then
        call MPI_BARRIER(MPI_COMM_WORLD,ierr)
        if(myid == 0) then
          do is=1,4+nscal
            istat = rename_file(trim(datadir)//'fld_'//trim(c_io_vars(is))//'.tmp'//trim(io_ext), &
                                trim(datadir)//trim(filename)//'_'//trim(c_io_vars(is))//trim(io_ext))
            if(istat /= 0) print*, 'WARNING: could not rename the temporary checkpoint file of ', trim(c_io_vars(is)), '.'
          end do
        end if
      end if
      if(is_saved.and.(.not.is_overwrite_save.or.nsaves_max > 0)) then
        !
        ! fld_*.<ext> -> last checkpoint file (symbolic link)
        !
        do is=1,4+nscal
          call gen_alias(myid,trim(datadir),trim(filename)//'_'//trim(c_io_vars(is))//trim(io_ext), &
                         'fld_'//trim(c_io_vars(is))//trim(io_ext))
        end do
      end if
      if(is_saved.and.is_overwrite_save.and.nsaves_max > 0) then
        var(1) = 1.*istep
        var(2) = time
        var(3) = 1.*savecounter
        call out0d(trim(datadir)//'log_checkpoints.out',3,var)
      end if
      if(is_saved) then
        if(myid == 0) print*, '*** Checkpoint saved at time = ', time, 'time step = ', istep, '. ***'
      else
        if(myid == 0) print*, '*** WARNING: checkpoint not saved at time = ', time, 'time step = ', istep, &
                              ': files not written completely, previous checkpoint kept. ***'
      end if
    end if
    if(is_timing) then
      !$acc wait(1)
      dt12 = MPI_WTIME()-dt12
      call MPI_ALLREDUCE(dt12,dt12av ,1,MPI_REAL_RP,MPI_SUM,MPI_COMM_WORLD,ierr)
      call MPI_ALLREDUCE(dt12,dt12min,1,MPI_REAL_RP,MPI_MIN,MPI_COMM_WORLD,ierr)
      call MPI_ALLREDUCE(dt12,dt12max,1,MPI_REAL_RP,MPI_MAX,MPI_COMM_WORLD,ierr)
      if(myid == 0) print*, 'Average, minimum & maximum elapsed time: '
      if(myid == 0) print*, dt12av/(1.*product(dims)),dt12min,dt12max
    end if
  end do
  !
  ! clear ffts
  !
  call fftend(arrplanp)
  if(     impdiff_mode == impdiff_yz) then
    call fftend(arrplanu,2)
    call fftend(arrplanv,2)
    call fftend(arrplanw,2)
  else if(impdiff_mode == impdiff_xyz) then
    call fftend(arrplanu)
    call fftend(arrplanv)
    call fftend(arrplanw)
  end if
  if(myid == 0.and.(.not.kill)) print*, '*** Fim ***'
  call decomp_2d_finalize
#if defined(_OPENACC) || defined(_OPENMP)
  call cudecomp_finalize
#endif
  call MPI_FINALIZE(ierr)
  if(kill) error stop
end program cans
