! -
!
! SPDX-FileCopyrightText: Pedro Costa and the CaNS contributors
! SPDX-License-Identifier: MIT
!
! -
module mod_solve_helmholtz
  use, intrinsic :: iso_c_binding, only: C_PTR
  use mod_types
  use mod_bound, only: updt_rhs_b
  use mod_param, only: impdiff_mode,impdiff_z,impdiff_yz,impdiff_xyz
#if !(defined(_OPENACC) || defined(_OPENMP))
  use mod_solver    , only: solver
  use mod_solver    , only: solver_gaussel_z
  use mod_solver    , only: solver_gaussel_yz
#else
  use mod_solver_gpu, only: solver => solver_gpu
  use mod_solver_gpu, only: solver_gaussel_z => solver_gaussel_z_gpu
  use mod_solver_gpu, only: solver_gaussel_yz => solver_gaussel_yz_gpu
#endif
  implicit none
  private
  type rhs_bound
    real(rp), allocatable, dimension(:,:,:) :: x
    real(rp), allocatable, dimension(:,:,:) :: y
    real(rp), allocatable, dimension(:,:,:) :: z
  end type rhs_bound
  public solve_helmholtz,rhs_bound
  contains
  subroutine solve_helmholtz(n,nh,ng,hi,is_fft,arrplan,normfft,alpha,lambday,lambdaxy, &
                             eigvecx_fwd,eigvecx_bwd,eigvecy_fwd,eigvecy_bwd, &
                             a,b,c,rhsbx,rhsby,rhsbz,is_bound,cbc,c_or_f,p)
    !
    ! this is a wrapper subroutine to solve 1D/3D helmholtz problems: p/alpha + lap(p) = rhs
    !
    integer ,    intent(in   ), dimension(3)                :: n,ng,hi
    integer ,    intent(in   )                              :: nh
    logical ,    intent(in   ), dimension(2)                :: is_fft
#if !(defined(_OPENACC) || defined(_OPENMP)) || defined(_USE_HIP)
    type(C_PTR), intent(in   ), dimension(2,2),    optional :: arrplan
#else
    integer    , intent(in   ), dimension(2,2),    optional :: arrplan
#endif
    real(rp),    intent(in   ), dimension(2),      optional :: normfft
    real(rp),    intent(in   )                              :: alpha
    real(rp),    intent(in   ), dimension(:),      optional :: lambday
    real(rp),    intent(in   ), dimension(:,:),    optional :: lambdaxy,eigvecx_fwd,eigvecx_bwd,eigvecy_fwd,eigvecy_bwd
    real(rp),    intent(in   ), dimension(:)                :: a,b,c
    real(rp),    intent(in   ), dimension(:,:,0:), optional :: rhsbx,rhsby,rhsbz
    logical ,    intent(in   ), dimension(2,3)              :: is_bound
    character(len=1), intent(in), dimension(0:1,3)          :: cbc
    character(len=1), intent(in), dimension(3)              :: c_or_f
    real(rp),    intent(inout), dimension(:,:,:)            :: p
    real(rp), allocatable, dimension(:), save :: bb
    real(rp) :: alphai
    integer :: k
    !
    logical, save :: is_first = .true.
    !
    ! initialization
    !
    if(is_first) then ! leverage save attribute to allocate these arrays on the device only once
      is_first = .false.
      allocate(bb,mold=b)
      !$acc        enter data create(   bb) async(1)
      !$omp target enter data map(alloc:bb)
    end if
    !
    alphai = alpha**(-1)
    !$acc parallel     loop default(present) async(1)
    !$omp target teams loop
    do k=1,size(b)
      bb(k) = b(k) + alphai
    end do
    !
    select case(impdiff_mode)
    case(impdiff_z)
      call updt_rhs_b(c_or_f,cbc,n,nh,is_bound,rhsbz=rhsbz,p=p,alpha=alpha)
      call solver_gaussel_z(n,nh,ng,hi,a,bb,c,cbc(:,3),c_or_f,alphai,p)
    case(impdiff_yz)
      call updt_rhs_b(c_or_f,cbc,n,nh,is_bound,rhsby=rhsby,rhsbz=rhsbz,p=p,alpha=alpha)
      call solver_gaussel_yz(n,nh,ng,is_fft,arrplan,normfft(2)*alphai, &
                             lambday,eigvecy_fwd,eigvecy_bwd,a,bb,c,cbc,c_or_f,p)
    case(impdiff_xyz)
      call updt_rhs_b(c_or_f,cbc,n,nh,is_bound,rhsbx,rhsby,rhsbz,p,alpha)
      call solver(n,nh,ng,is_fft,arrplan,product(normfft(:))*alphai, &
                  lambdaxy,eigvecx_fwd,eigvecx_bwd,eigvecy_fwd,eigvecy_bwd, &
                  a,bb,c,cbc,c_or_f,.false.,p)
    end select
  end subroutine solve_helmholtz
end module mod_solve_helmholtz
