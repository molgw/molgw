!=========================================================================
! This file is part of MOLGW.
! Author: Fabien Bruneval
!
! This module contains
! the method to calculate the 2-, 3-, and 4-center Coulomb integrals
!
!=========================================================================
#include "molgw.h"
module m_eri_calculate
  use m_definitions
  use m_mpi
  use m_scalapack
  use m_memory
  use m_warning
  use m_basis_set
  use m_timing
  use m_cart_to_pure
  use m_inputparam, only: scalapack_block_min, incore_, eri3_nbatch, eri3_genuine_, eri3_filter_tolerance
  use m_eri
  use m_libint_tools


  implicit none

  real(dp), protected, allocatable :: eri_2center(:, :)
  ! Factor W of the pseudo-inverse of the 2-center integrals for genuine RI: (P|Q)^-1 = W * W**T
  ! rows are the local auxiliary functions, columns the kept eigenvectors
  real(dp), protected, allocatable :: eri_2center_inv_factor(:, :)
  real(dp), protected, allocatable :: eri_2center_sqrtinv(:, :)
  real(dp), protected, allocatable :: eri_2center_sqrt(:, :)

  real(dp), protected, allocatable :: eri_2center_lr(:, :)
  real(dp), protected, allocatable :: eri_2center_inv_lr(:, :)
  real(dp), protected, allocatable :: eri_2center_sqrtinv_lr(:, :)

  integer, protected              :: desc_2center(NDEL)
  integer, protected              :: desc_2center_sqrtinv(NDEL)
  integer, protected              :: desc_2center_sqrtinv_lr(NDEL)


contains


!=========================================================================
! Release the 2-center Coulomb integrals and their inverse square-root
!=========================================================================
subroutine destroy_eri_2center()
  !=====

  if(ALLOCATED(eri_2center)) then
    call clean_deallocate('2-center integrals', eri_2center)
  end if
  if(ALLOCATED(eri_2center_sqrtinv)) then
    call clean_deallocate('2-center integrals inverse square-root', eri_2center_sqrtinv)
  end if

end subroutine destroy_eri_2center


!=========================================================================
subroutine destroy_eri_3center()
  !=====

  if(ALLOCATED(eri_2center)) then
    call clean_deallocate('2-center integrals', eri_2center)
  end if
  if(ALLOCATED(eri_2center_inv_factor)) then
    call clean_deallocate('2-center integrals inverse factor', eri_2center_inv_factor)
  end if
  if(ALLOCATED(eri_2center_sqrtinv)) then
    call clean_deallocate('2-center integrals inverse square-root', eri_2center_sqrtinv)
  end if
  if(ALLOCATED(eri_2center_sqrt)) then
    call clean_deallocate('2-center integrals square-root', eri_2center_sqrt)
  end if
  if(ALLOCATED(eri_2center_lr)) then
    call clean_deallocate('LR 2-center integrals', eri_2center_lr)
  end if
  if(ALLOCATED(eri_2center_inv_lr)) then
    call clean_deallocate('LR 2-center integrals inverse', eri_2center_inv_lr)
  end if
  if(ALLOCATED(eri_2center_sqrtinv_lr)) then
    call clean_deallocate('LR 2-center integrals inverse square-root', eri_2center_sqrtinv_lr)
  end if
  call destroy_eri_3center_lowerlevel()

end subroutine destroy_eri_3center


!=========================================================================
subroutine calculate_eri(print_eri_, basis, rcut)
  logical, intent(in)            :: print_eri_
  type(basis_set), intent(inout) :: basis
  real(dp), intent(in)           :: rcut
  !=====
  integer(int8)                 :: iint
  !=====

  call timer_eri_4center%start()

  if( incore_ ) then
    ! From now on, the array index for 4-center Coulomb integrals can be greater than 2^32.
    write(stdout, '(/,a,i16)') ' Number of integrals to be stored: ', nint_4center

    if( rcut < 1.0e-12_dp ) then
      call clean_allocate('4-center integrals', eri_4center, nint_4center)
      ! First touch to reduce NUMA effects using memory affinity
      ! since the integrals will be used with SCHEDULE(static,1) latter on
      !$OMP PARALLEL DO SCHEDULE(static,1)
      do iint=1, nint_4center
        eri_4center(iint) = 0.0_dp
      end do
      !$OMP END PARALLEL DO
    else
      call clean_allocate('4-center LR integrals', eri_4center_lr, nint_4center)
      ! First touch to reduce NUMA effects using memory affinity
      ! since the integrals will be used with SCHEDULE(static,1) latter on
      !$OMP PARALLEL DO SCHEDULE(static,1)
      do iint=1, nint_4center
        eri_4center_lr(iint) = 0.0_dp
      end do
      !$OMP END PARALLEL DO
    end if

    if( .NOT. read_eri(rcut) ) then
      call calculate_eri_4center(basis, rcut)
      if( print_eri_ ) then
        call dump_out_eri(rcut)
      end if
    end if

  else
    write(stdout, '(/,1x,a)') 'Out of core option: no 4-center integrals ever stored'
  end if

  call timer_eri_4center%stop()

end subroutine calculate_eri


!=========================================================================
subroutine calculate_eri_4center(basis, rcut)
  type(basis_set), intent(inout) :: basis
  real(dp), intent(in)           :: rcut
  !=====
  logical                      :: is_longrange
  integer                      :: ishell, jshell, kshell, lshell
  integer                      :: ijshellpair, klshellpair
  integer                      :: n1c, n2c, n3c, n4c
  integer                      :: ni, nj, nk, nl
  integer                      :: ami, amj, amk, aml
  integer                      :: ibf, jbf, kbf, lbf
  real(dp), allocatable         :: integrals(:, :, :, :)
  integer(int8)                :: iint
  !=====
  ! variables used to call C
  real(C_DOUBLE)               :: rcut_libint
  integer(C_INT)               :: ng1, ng2, ng3, ng4
  integer(C_INT)               :: am1, am2, am3, am4
  real(C_DOUBLE)               :: x01(3), x02(3), x03(3), x04(3)
  real(C_DOUBLE), allocatable   :: coeff1(:), coeff2(:), coeff3(:), coeff4(:)
  real(C_DOUBLE), allocatable   :: alpha1(:), alpha2(:), alpha3(:), alpha4(:)
  real(C_DOUBLE), allocatable   :: int_shell(:)
  integer(C_INT)               :: cint_info
  integer(C_INT)               :: shls(4)
  !=====

  is_longrange = (rcut > 1.0e-12_dp)
  rcut_libint = rcut
#if defined(HAVE_LIBCINT)
  if( .NOT. is_longrange ) then
    write(stdout, '(/,a)') ' Calculate and store the 4-center Coulomb integrals (LIBCINT)'
    call set_erf_screening_length_libcint(basis, 0.0_dp)
  else
    write(stdout, '(/,a)') ' Calculate and store the LR 4-center Coulomb integrals (LIBCINT)'
    call set_erf_screening_length_libcint(basis, rcut)
  end if
#else
  if( .NOT. is_longrange ) then
    write(stdout, '(/,a)') ' Calculate and store the 4-center Coulomb integrals (LIBINT)'
  else
    write(stdout, '(/,a)') ' Calculate and store the LR 4-center Coulomb integrals (LIBINT)'
  end if
#endif


  ! ymbyun 2018/05/21
  ! NOTE: Worker threads use a very large private variable (i.e. integrals), so OMP_STACKSIZE should be set appropriately at run time.
  !$OMP PARALLEL
  !$OMP DO PRIVATE(ishell, jshell, kshell, lshell,  ijshellpair, klshellpair,  n1c, n2c, n3c, n4c,  &
  !$OMP &          ni, nj, nk, nl, ami, amj, amk, aml, &
  !$OMP &          ibf, jbf, kbf, lbf,  integrals, ng1, ng2, ng3, ng4, am1, am2, am3, am4,  x01, x02, x03, x04, &
  !$OMP &          coeff1, coeff2, coeff3, coeff4, &
  !$OMP &          alpha1, alpha2, alpha3, alpha4, cint_info, shls, int_shell)
  do klshellpair=1, nshellpair
    kshell = index_shellpair(1, klshellpair)
    lshell = index_shellpair(2, klshellpair)

    !
    ! The angular momenta are already ordered so that libint is pleased
    ! 1) amk+aml >= ami+amj
    ! 2) amk>=aml
    ! 3) ami>=amj
    amk = basis%shell(kshell)%am
    aml = basis%shell(lshell)%am


    do ijshellpair=1, nshellpair
      ishell = index_shellpair(1, ijshellpair)
      jshell = index_shellpair(2, ijshellpair)

      ami = basis%shell(ishell)%am
      amj = basis%shell(jshell)%am
      if( amk+aml < ami+amj ) cycle

      ni = number_basis_function_am( basis%gaussian_type , ami )
      nj = number_basis_function_am( basis%gaussian_type , amj )
      nk = number_basis_function_am( basis%gaussian_type , amk )
      nl = number_basis_function_am( basis%gaussian_type , aml )


      am1 = basis%shell(ishell)%am
      am2 = basis%shell(jshell)%am
      am3 = basis%shell(kshell)%am
      am4 = basis%shell(lshell)%am
      n1c = number_basis_function_am( 'CART' ,  ami )
      n2c = number_basis_function_am( 'CART' ,  amj )
      n3c = number_basis_function_am( 'CART' ,  amk )
      n4c = number_basis_function_am( 'CART' ,  aml )
      ng1 = basis%shell(ishell)%ng
      ng2 = basis%shell(jshell)%ng
      ng3 = basis%shell(kshell)%ng
      ng4 = basis%shell(lshell)%ng
      allocate(alpha1(ng1), alpha2(ng2), alpha3(ng3), alpha4(ng4))
      alpha1(:) = basis%shell(ishell)%alpha(:)
      alpha2(:) = basis%shell(jshell)%alpha(:)
      alpha3(:) = basis%shell(kshell)%alpha(:)
      alpha4(:) = basis%shell(lshell)%alpha(:)
      x01(:) = basis%shell(ishell)%x0(:)
      x02(:) = basis%shell(jshell)%x0(:)
      x03(:) = basis%shell(kshell)%x0(:)
      x04(:) = basis%shell(lshell)%x0(:)
      allocate(coeff1(basis%shell(ishell)%ng))
      allocate(coeff2(basis%shell(jshell)%ng))
      allocate(coeff3(basis%shell(kshell)%ng))
      allocate(coeff4(basis%shell(lshell)%ng))
      coeff1(:)=basis%shell(ishell)%coeff(:)
      coeff2(:)=basis%shell(jshell)%coeff(:)
      coeff3(:)=basis%shell(kshell)%coeff(:)
      coeff4(:)=basis%shell(lshell)%coeff(:)

      allocate(int_shell(n1c*n2c*n3c*n4c))

#if defined(HAVE_LIBCINT)
      shls(1) = lshell-1  ! C convention starts with 0
      shls(2) = kshell-1  ! C convention starts with 0
      shls(3) = jshell-1  ! C convention starts with 0
      shls(4) = ishell-1  ! C convention starts with 0

      cint_info = cint2e_cart(int_shell, shls, basis%LIBCINT_atm, basis%LIBCINT_natm, &
                             basis%LIBCINT_bas, basis%LIBCINT_nbas, basis%LIBCINT_env, LIBCINT_opt)

#else
      call libint_4center(am1, ng1, x01, alpha1, coeff1, &
                         am2, ng2, x02, alpha2, coeff2, &
                         am3, ng3, x03, alpha3, coeff3, &
                         am4, ng4, x04, alpha4, coeff4, &
                         rcut_libint, int_shell)
#endif

      call transform_libint_to_molgw(basis%gaussian_type, ami, amj, amk, aml, int_shell, integrals)

      if( .NOT. is_longrange ) then
        do lbf=1, nl
          do kbf=1, nk
            do jbf=1, nj
              do ibf=1, ni
                eri_4center( index_eri(basis%shell(ishell)%istart+ibf-1, &
                                      basis%shell(jshell)%istart+jbf-1, &
                                      basis%shell(kshell)%istart+kbf-1, &
                                      basis%shell(lshell)%istart+lbf-1) ) = integrals(ibf, jbf, kbf, lbf)
              end do
            end do
          end do
        end do
      else
        do lbf=1, nl
          do kbf=1, nk
            do jbf=1, nj
              do ibf=1, ni
                eri_4center_lr( index_eri(basis%shell(ishell)%istart+ibf-1, &
                                         basis%shell(jshell)%istart+jbf-1, &
                                         basis%shell(kshell)%istart+kbf-1, &
                                         basis%shell(lshell)%istart+lbf-1) ) = integrals(ibf, jbf, kbf, lbf)
              end do
            end do
          end do
        end do
      end if


      deallocate(integrals)
      deallocate(int_shell)
      deallocate(alpha1, alpha2, alpha3, alpha4)
      deallocate(coeff1)
      deallocate(coeff2)
      deallocate(coeff3)
      deallocate(coeff4)


    end do
  end do
  !$OMP END DO
  !$OMP END PARALLEL

  if( .NOT. is_longrange ) then
    write(stdout, '(a,/)') ' All 4-center ERI have been calculated'
  else
    write(stdout, '(a,/)') ' All LR 4-center ERI have been calculated'
  end if


end subroutine calculate_eri_4center


!=========================================================================
subroutine calculate_eri_4center_shell(basis, rcut, ijshellpair, klshellpair, &
                                       shellABCD)
  type(basis_set), intent(inout)    :: basis
  real(dp), intent(in)              :: rcut
  integer, intent(in)               :: ijshellpair, klshellpair
  real(dp), allocatable, intent(out) :: shellABCD(:, :, :, :)
  !=====
  logical                      :: is_longrange
  integer                      :: ishell, jshell, kshell, lshell
  integer                      :: n1c, n2c, n3c, n4c
  integer                      :: ni, nj, nk, nl
  integer                      :: ami, amj, amk, aml
  !=====
  ! variables used to call C
  real(C_DOUBLE)               :: rcut_libint
  integer(C_INT)               :: ng1, ng2, ng3, ng4
  integer(C_INT)               :: am1, am2, am3, am4
  real(C_DOUBLE)               :: x01(3), x02(3), x03(3), x04(3)
  real(C_DOUBLE), allocatable   :: coeff1(:), coeff2(:), coeff3(:), coeff4(:)
  real(C_DOUBLE), allocatable   :: alpha1(:), alpha2(:), alpha3(:), alpha4(:)
  real(C_DOUBLE), allocatable   :: shell_libint(:)
  integer(C_INT)               :: cint_info
  integer(C_INT)               :: shls(4)
  !=====

  is_longrange = (rcut > 1.0e-12_dp)

#if defined(HAVE_LIBCINT)
  call set_erf_screening_length_libcint(basis, rcut)
#else
  rcut_libint = rcut
#endif


  kshell = index_shellpair(1, klshellpair)
  lshell = index_shellpair(2, klshellpair)

  !
  ! The angular momenta are already ordered so that libint is pleased
  ! 1) amk+aml >= ami+amj
  ! 2) amk>=aml
  ! 3) ami>=amj
  amk = basis%shell(kshell)%am
  aml = basis%shell(lshell)%am


  ishell = index_shellpair(1, ijshellpair)
  jshell = index_shellpair(2, ijshellpair)

  ami = basis%shell(ishell)%am
  amj = basis%shell(jshell)%am
  if( amk+aml < ami+amj ) call die('calculate_4center_shell: wrong ordering')

  ni = number_basis_function_am( basis%gaussian_type , ami )
  nj = number_basis_function_am( basis%gaussian_type , amj )
  nk = number_basis_function_am( basis%gaussian_type , amk )
  nl = number_basis_function_am( basis%gaussian_type , aml )


  am1 = basis%shell(ishell)%am
  am2 = basis%shell(jshell)%am
  am3 = basis%shell(kshell)%am
  am4 = basis%shell(lshell)%am
  n1c = number_basis_function_am( 'CART' ,  ami )
  n2c = number_basis_function_am( 'CART' ,  amj )
  n3c = number_basis_function_am( 'CART' ,  amk )
  n4c = number_basis_function_am( 'CART' ,  aml )
  ng1 = basis%shell(ishell)%ng
  ng2 = basis%shell(jshell)%ng
  ng3 = basis%shell(kshell)%ng
  ng4 = basis%shell(lshell)%ng
  allocate(alpha1(ng1), alpha2(ng2), alpha3(ng3), alpha4(ng4))
  alpha1(:) = basis%shell(ishell)%alpha(:)
  alpha2(:) = basis%shell(jshell)%alpha(:)
  alpha3(:) = basis%shell(kshell)%alpha(:)
  alpha4(:) = basis%shell(lshell)%alpha(:)
  x01(:) = basis%shell(ishell)%x0(:)
  x02(:) = basis%shell(jshell)%x0(:)
  x03(:) = basis%shell(kshell)%x0(:)
  x04(:) = basis%shell(lshell)%x0(:)
  allocate(coeff1(basis%shell(ishell)%ng))
  allocate(coeff2(basis%shell(jshell)%ng))
  allocate(coeff3(basis%shell(kshell)%ng))
  allocate(coeff4(basis%shell(lshell)%ng))
  coeff1(:)=basis%shell(ishell)%coeff(:)
  coeff2(:)=basis%shell(jshell)%coeff(:)
  coeff3(:)=basis%shell(kshell)%coeff(:)
  coeff4(:)=basis%shell(lshell)%coeff(:)

  allocate(shell_libint(n1c*n2c*n3c*n4c))

#if defined(HAVE_LIBCINT)
  shls(1) = lshell-1  ! C convention starts with 0
  shls(2) = kshell-1  ! C convention starts with 0
  shls(3) = jshell-1  ! C convention starts with 0
  shls(4) = ishell-1  ! C convention starts with 0

  cint_info = cint2e_cart(shell_libint, shls, basis%LIBCINT_atm, basis%LIBCINT_natm, &
                         basis%LIBCINT_bas, basis%LIBCINT_nbas, basis%LIBCINT_env, LIBCINT_opt)

#else
  call libint_4center(am1, ng1, x01, alpha1, coeff1, &
                     am2, ng2, x02, alpha2, coeff2, &
                     am3, ng3, x03, alpha3, coeff3, &
                     am4, ng4, x04, alpha4, coeff4, &
                     rcut_libint, &
                     shell_libint)
#endif

  call transform_libint_to_molgw(basis%gaussian_type, ami, amj, amk, aml, shell_libint, shellABCD)


  deallocate(shell_libint)
  deallocate(alpha1, alpha2, alpha3, alpha4)
  deallocate(coeff1)
  deallocate(coeff2)
  deallocate(coeff3)
  deallocate(coeff4)



end subroutine calculate_eri_4center_shell


!=========================================================================
subroutine calculate_eri_4center_shell_grad(basis, rcut, ijshellpair, klshellpair, &
                                            shell_gradA, shell_gradB, shell_gradC, shell_gradD)
  type(basis_set), intent(inout) :: basis
  real(dp), intent(in)           :: rcut
  integer, intent(in)            :: ijshellpair, klshellpair
  real(dp), intent(out)          :: shell_gradA(:, :, :, :, :)
  real(dp), intent(out)          :: shell_gradB(:, :, :, :, :)
  real(dp), intent(out)          :: shell_gradC(:, :, :, :, :)
  real(dp), intent(out)          :: shell_gradD(:, :, :, :, :)
  !=====
  logical                      :: is_longrange
  integer                      :: ishell, jshell, kshell, lshell
  integer                      :: n1c, n2c, n3c, n4c
  integer                      :: ni, nj, nk, nl
  integer                      :: ami, amj, amk, aml
  real(dp), allocatable         :: grad_tmp(:, :, :, :)
  !=====
  ! variables used to call C
  real(C_DOUBLE)               :: rcut_libint
  integer(C_INT)               :: ng1, ng2, ng3, ng4
  integer(C_INT)               :: am1, am2, am3, am4
  real(C_DOUBLE)               :: x01(3), x02(3), x03(3), x04(3)
  real(C_DOUBLE), allocatable   :: coeff1(:), coeff2(:), coeff3(:), coeff4(:)
  real(C_DOUBLE), allocatable   :: alpha1(:), alpha2(:), alpha3(:), alpha4(:)
  real(C_DOUBLE), allocatable   :: gradAx(:)
  real(C_DOUBLE), allocatable   :: gradAy(:)
  real(C_DOUBLE), allocatable   :: gradAz(:)
  real(C_DOUBLE), allocatable   :: gradBx(:)
  real(C_DOUBLE), allocatable   :: gradBy(:)
  real(C_DOUBLE), allocatable   :: gradBz(:)
  real(C_DOUBLE), allocatable   :: gradCx(:)
  real(C_DOUBLE), allocatable   :: gradCy(:)
  real(C_DOUBLE), allocatable   :: gradCz(:)
  real(C_DOUBLE), allocatable   :: gradDx(:)
  real(C_DOUBLE), allocatable   :: gradDy(:)
  real(C_DOUBLE), allocatable   :: gradDz(:)
  integer(C_INT)               :: cint_info
  integer(C_INT)               :: shls(4)
  real(C_DOUBLE), allocatable   :: ip1(:, :)
  !=====

  is_longrange = (rcut > 1.0e-12_dp)
#if defined(HAVE_LIBCINT)
  call set_erf_screening_length_libcint(basis, rcut)
#else
  rcut_libint = rcut
#endif



  kshell = index_shellpair(1, klshellpair)
  lshell = index_shellpair(2, klshellpair)

  !
  ! The angular momenta are already ordered so that libint is pleased
  ! 1) amk+aml >= ami+amj
  ! 2) amk>=aml
  ! 3) ami>=amj
  amk = basis%shell(kshell)%am
  aml = basis%shell(lshell)%am


  ishell = index_shellpair(1, ijshellpair)
  jshell = index_shellpair(2, ijshellpair)

  ami = basis%shell(ishell)%am
  amj = basis%shell(jshell)%am
  if( amk+aml < ami+amj ) call die('calculate_4center_shell_grad: wrong ordering')

  ni = number_basis_function_am( basis%gaussian_type , ami )
  nj = number_basis_function_am( basis%gaussian_type , amj )
  nk = number_basis_function_am( basis%gaussian_type , amk )
  nl = number_basis_function_am( basis%gaussian_type , aml )


  am1 = basis%shell(ishell)%am
  am2 = basis%shell(jshell)%am
  am3 = basis%shell(kshell)%am
  am4 = basis%shell(lshell)%am
  n1c = number_basis_function_am( 'CART' ,  ami )
  n2c = number_basis_function_am( 'CART' ,  amj )
  n3c = number_basis_function_am( 'CART' ,  amk )
  n4c = number_basis_function_am( 'CART' ,  aml )
  ng1 = basis%shell(ishell)%ng
  ng2 = basis%shell(jshell)%ng
  ng3 = basis%shell(kshell)%ng
  ng4 = basis%shell(lshell)%ng
  allocate(alpha1(ng1), alpha2(ng2), alpha3(ng3), alpha4(ng4))
  alpha1(:) = basis%shell(ishell)%alpha(:)
  alpha2(:) = basis%shell(jshell)%alpha(:)
  alpha3(:) = basis%shell(kshell)%alpha(:)
  alpha4(:) = basis%shell(lshell)%alpha(:)
  x01(:) = basis%shell(ishell)%x0(:)
  x02(:) = basis%shell(jshell)%x0(:)
  x03(:) = basis%shell(kshell)%x0(:)
  x04(:) = basis%shell(lshell)%x0(:)
  allocate(coeff1(basis%shell(ishell)%ng))
  allocate(coeff2(basis%shell(jshell)%ng))
  allocate(coeff3(basis%shell(kshell)%ng))
  allocate(coeff4(basis%shell(lshell)%ng))
  coeff1(:)=basis%shell(ishell)%coeff(:)
  coeff2(:)=basis%shell(jshell)%coeff(:)
  coeff3(:)=basis%shell(kshell)%coeff(:)
  coeff4(:)=basis%shell(lshell)%coeff(:)

  allocate(gradAx(n1c*n2c*n3c*n4c))
  allocate(gradAy(n1c*n2c*n3c*n4c))
  allocate(gradAz(n1c*n2c*n3c*n4c))
  allocate(gradBx(n1c*n2c*n3c*n4c))
  allocate(gradBy(n1c*n2c*n3c*n4c))
  allocate(gradBz(n1c*n2c*n3c*n4c))
  allocate(gradCx(n1c*n2c*n3c*n4c))
  allocate(gradCy(n1c*n2c*n3c*n4c))
  allocate(gradCz(n1c*n2c*n3c*n4c))
  allocate(gradDx(n1c*n2c*n3c*n4c))
  allocate(gradDy(n1c*n2c*n3c*n4c))
  allocate(gradDz(n1c*n2c*n3c*n4c))

#if defined(HAVE_LIBCINT)
  ! LIBCINT ip1 returns ( \nabla_r a b | c d ) = - d/dR_a ( a b | c d ), a being the first shell in shls
  ! Output is reordered into LIBINT ordering (l fastest, i slowest) with RESHAPE ORDER=
  allocate(ip1(n1c*n2c*n3c*n4c, 3))

  ! d/dR_A (ij|kl)
  shls(:) = [ ishell-1, jshell-1, kshell-1, lshell-1 ]
  cint_info = cint2e_ip1_cart(ip1, shls, basis%LIBCINT_atm, basis%LIBCINT_natm, &
                              basis%LIBCINT_bas, basis%LIBCINT_nbas, basis%LIBCINT_env, C_NULL_PTR)
  gradAx(:) = -RESHAPE( RESHAPE(ip1(:, 1), [n4c, n3c, n2c, n1c], ORDER=[4, 3, 2, 1]), [n1c*n2c*n3c*n4c] )
  gradAy(:) = -RESHAPE( RESHAPE(ip1(:, 2), [n4c, n3c, n2c, n1c], ORDER=[4, 3, 2, 1]), [n1c*n2c*n3c*n4c] )
  gradAz(:) = -RESHAPE( RESHAPE(ip1(:, 3), [n4c, n3c, n2c, n1c], ORDER=[4, 3, 2, 1]), [n1c*n2c*n3c*n4c] )

  ! d/dR_B (ij|kl) = d/dR_B (ji|kl)
  shls(:) = [ jshell-1, ishell-1, kshell-1, lshell-1 ]
  cint_info = cint2e_ip1_cart(ip1, shls, basis%LIBCINT_atm, basis%LIBCINT_natm, &
                              basis%LIBCINT_bas, basis%LIBCINT_nbas, basis%LIBCINT_env, C_NULL_PTR)
  gradBx(:) = -RESHAPE( RESHAPE(ip1(:, 1), [n4c, n3c, n2c, n1c], ORDER=[3, 4, 2, 1]), [n1c*n2c*n3c*n4c] )
  gradBy(:) = -RESHAPE( RESHAPE(ip1(:, 2), [n4c, n3c, n2c, n1c], ORDER=[3, 4, 2, 1]), [n1c*n2c*n3c*n4c] )
  gradBz(:) = -RESHAPE( RESHAPE(ip1(:, 3), [n4c, n3c, n2c, n1c], ORDER=[3, 4, 2, 1]), [n1c*n2c*n3c*n4c] )

  ! d/dR_C (ij|kl) = d/dR_C (kl|ij)
  shls(:) = [ kshell-1, lshell-1, ishell-1, jshell-1 ]
  cint_info = cint2e_ip1_cart(ip1, shls, basis%LIBCINT_atm, basis%LIBCINT_natm, &
                              basis%LIBCINT_bas, basis%LIBCINT_nbas, basis%LIBCINT_env, C_NULL_PTR)
  gradCx(:) = -RESHAPE( RESHAPE(ip1(:, 1), [n4c, n3c, n2c, n1c], ORDER=[2, 1, 4, 3]), [n1c*n2c*n3c*n4c] )
  gradCy(:) = -RESHAPE( RESHAPE(ip1(:, 2), [n4c, n3c, n2c, n1c], ORDER=[2, 1, 4, 3]), [n1c*n2c*n3c*n4c] )
  gradCz(:) = -RESHAPE( RESHAPE(ip1(:, 3), [n4c, n3c, n2c, n1c], ORDER=[2, 1, 4, 3]), [n1c*n2c*n3c*n4c] )

  ! Translational invariance: d/dR_D = - d/dR_A - d/dR_B - d/dR_C
  gradDx(:) = -gradAx(:) - gradBx(:) - gradCx(:)
  gradDy(:) = -gradAy(:) - gradBy(:) - gradCy(:)
  gradDz(:) = -gradAz(:) - gradBz(:) - gradCz(:)

  deallocate(ip1)
#elif (LIBINT2_DERIV_ERI_ORDER > 0)
  call libint_4center_grad(am1, ng1, x01, alpha1, coeff1, &
                          am2, ng2, x02, alpha2, coeff2, &
                          am3, ng3, x03, alpha3, coeff3, &
                          am4, ng4, x04, alpha4, coeff4, &
                          rcut_libint, &
                          gradAx, gradAy, gradAz, &
                          gradBx, gradBy, gradBz, &
                          gradCx, gradCy, gradCz, &
                          gradDx, gradDy, gradDz)
#endif

  call transform_libint_to_molgw(basis%gaussian_type, ami, amj, amk, aml, gradAx, grad_tmp)
  shell_gradA(:, :, :, :, 1) = grad_tmp(:, :, :, :)
  call transform_libint_to_molgw(basis%gaussian_type, ami, amj, amk, aml, gradAy, grad_tmp)
  shell_gradA(:, :, :, :, 2) = grad_tmp(:, :, :, :)
  call transform_libint_to_molgw(basis%gaussian_type, ami, amj, amk, aml, gradAz, grad_tmp)
  shell_gradA(:, :, :, :, 3) = grad_tmp(:, :, :, :)
  call transform_libint_to_molgw(basis%gaussian_type, ami, amj, amk, aml, gradBx, grad_tmp)
  shell_gradB(:, :, :, :, 1) = grad_tmp(:, :, :, :)
  call transform_libint_to_molgw(basis%gaussian_type, ami, amj, amk, aml, gradBy, grad_tmp)
  shell_gradB(:, :, :, :, 2) = grad_tmp(:, :, :, :)
  call transform_libint_to_molgw(basis%gaussian_type, ami, amj, amk, aml, gradBz, grad_tmp)
  shell_gradB(:, :, :, :, 3) = grad_tmp(:, :, :, :)
  call transform_libint_to_molgw(basis%gaussian_type, ami, amj, amk, aml, gradCx, grad_tmp)
  shell_gradC(:, :, :, :, 1) = grad_tmp(:, :, :, :)
  call transform_libint_to_molgw(basis%gaussian_type, ami, amj, amk, aml, gradCy, grad_tmp)
  shell_gradC(:, :, :, :, 2) = grad_tmp(:, :, :, :)
  call transform_libint_to_molgw(basis%gaussian_type, ami, amj, amk, aml, gradCz, grad_tmp)
  shell_gradC(:, :, :, :, 3) = grad_tmp(:, :, :, :)
  call transform_libint_to_molgw(basis%gaussian_type, ami, amj, amk, aml, gradDx, grad_tmp)
  shell_gradD(:, :, :, :, 1) = grad_tmp(:, :, :, :)
  call transform_libint_to_molgw(basis%gaussian_type, ami, amj, amk, aml, gradDy, grad_tmp)
  shell_gradD(:, :, :, :, 2) = grad_tmp(:, :, :, :)
  call transform_libint_to_molgw(basis%gaussian_type, ami, amj, amk, aml, gradDz, grad_tmp)
  shell_gradD(:, :, :, :, 3) = grad_tmp(:, :, :, :)


  deallocate(grad_tmp)
  deallocate(gradAx)
  deallocate(gradAy)
  deallocate(gradAz)
  deallocate(gradBx)
  deallocate(gradBy)
  deallocate(gradBz)
  deallocate(gradCx)
  deallocate(gradCy)
  deallocate(gradCz)
  deallocate(gradDx)
  deallocate(gradDy)
  deallocate(gradDz)
  deallocate(alpha1, alpha2, alpha3, alpha4)
  deallocate(coeff1)
  deallocate(coeff2)
  deallocate(coeff3)
  deallocate(coeff4)



end subroutine calculate_eri_4center_shell_grad


!=========================================================================
subroutine calculate_eri_ri(basis, auxil_basis, rcut, keep_sqrtinv)

  type(basis_set), intent(inout) :: basis, auxil_basis
  real(dp), intent(in)           :: rcut
  logical, intent(in), optional  :: keep_sqrtinv   ! keep (P|1/r12|Q)^{-1/2} for later use (Kerker preconditioning)
  !=====
  integer                      :: ishell, iauxil_shell
  logical                      :: recalculation
  logical, allocatable          :: mask(:), mask_auxil(:)
  !=====

  !
  ! If already allocataed, assume this is a recalculation of TDDFT
  ! Only recalculate those integrals for projectile/target coupling
  !
  ! only implemented when eri3_genuine is 'yes'
  !
  recalculation = ALLOCATED(eri_2center) .AND. ALLOCATED(eri_3center) .AND. eri3_genuine_
  if( recalculation ) then
    allocate(mask(basis%nshell))
    allocate(mask_auxil(auxil_basis%nshell))

    do ishell = 1, basis%nshell
      mask(ishell) = ANY( ABS(basis%shell(ishell)%v0) > 1.0e-6_dp )
    end do
    do iauxil_shell = 1, auxil_basis%nshell
      mask_auxil(iauxil_shell) = ANY( ABS(auxil_basis%shell(iauxil_shell)%v0) > 1.0e-6_dp )
    end do
    !mask(:)       = ( basis%shell(:)%icenter       == MAXVAL(basis%shell(:)%icenter) )
    !mask_auxil(:) = ( auxil_basis%shell(:)%icenter == MAXVAL(auxil_basis%shell(:)%icenter) )
  end if


  !
  ! 2-center integrals neeeded for RI on the Coulomb metric
  !
  if( TIMING_current_stage == TIMING_POSTSCF ) then
    call timer_tddft_eri_2center%start()
  else
    call timer_eri_2center%start()
  end if

  if( recalculation ) then
    call calculate_integrals_eri_2center_scalapack(auxil_basis, rcut, mask_auxil)
  else
    call calculate_integrals_eri_2center_scalapack(auxil_basis, rcut)
  end if

  if( eri3_genuine_ ) then
    call calculate_inverse_eri_2center_scalapack(auxil_basis, rcut)
  else
    call calculate_inverse_sqrt_eri_2center_scalapack(auxil_basis, rcut)
  end if

  if( TIMING_current_stage == TIMING_POSTSCF ) then
    call timer_tddft_eri_2center%stop()
  else
    call timer_eri_2center%stop()
  end if


  !
  ! 3-center integrals neeeded for RI on the Coulomb metric
  !
  if( TIMING_current_stage == TIMING_POSTSCF ) then
    call timer_tddft_eri_3center%start()
  else
    call timer_eri_3center%start()
  end if

  if( eri3_genuine_ ) then
    if( recalculation ) then
      call calculate_integrals_eri_3center_scalapack(basis, auxil_basis, rcut, mask, mask_auxil)
    else
      call calculate_integrals_eri_3center_scalapack(basis, auxil_basis, rcut)
    end if
  else
    call calculate_eri_3center_scalapack(basis, auxil_basis, rcut, keep_sqrtinv)
  end if

  if( TIMING_current_stage == TIMING_POSTSCF ) then
    call timer_tddft_eri_3center%stop()
  else
    call timer_eri_3center%stop()
  end if


  if( ALLOCATED(mask) )       deallocate(mask)
  if( ALLOCATED(mask_auxil) ) deallocate(mask_auxil)


end subroutine calculate_eri_ri


!=========================================================================
subroutine calculate_integrals_eri_2center_scalapack(auxil_basis, rcut, mask_auxil, eri_2center_out, timed)
  type(basis_set), intent(inout) :: auxil_basis
  real(dp), intent(in)           :: rcut
  logical, intent(in), optional   :: mask_auxil(:)
  ! When present, the integrals are returned in eri_2center_out and eri_2center is left untouched
  real(dp), allocatable, intent(inout), optional :: eri_2center_out(:, :)
  ! When .FALSE., the 2-center integral timers are left to the caller
  logical, intent(in), optional   :: timed
  !=====
  logical                      :: timed_
  real(dp), allocatable         :: v2c(:, :)
  logical                      :: is_longrange
  integer                      :: ishell, kshell
  integer                      :: n1c, n3c
  integer                      :: ni, nk
  integer                      :: ami, amk
  integer                      :: ibf, kbf
  integer                      :: agt, info
  real(dp), allocatable         :: integrals(:, :)
  integer                      :: mlocal, nlocal
  integer                      :: iglobal, ilocal
  integer                      :: kglobal, klocal
  logical                      :: do_shell, recalculation
  !=====
  ! variables used to call C
  real(C_DOUBLE)               :: rcut_libint
  integer(C_INT)               :: am1, am3
  integer(C_INT)               :: ng1, ng3
  real(C_DOUBLE), allocatable   :: alpha1(:), alpha3(:)
  real(C_DOUBLE)               :: x01(3), x03(3)
  real(C_DOUBLE), allocatable   :: coeff1(:), coeff3(:)
  real(C_DOUBLE), allocatable   :: int_shell(:)
  integer(C_INT) :: cint_info
  integer(C_INT) :: shls(2)
  !=====

  timed_ = .TRUE.
  if( PRESENT(timed) ) timed_ = timed

  if( timed_ ) then
    if( TIMING_current_stage == TIMING_POSTSCF ) then
      call timer_tddft_eri_2center_ints%start()
    else
      call timer_eri_2center_ints%start()
    end if
  end if


  is_longrange = (rcut > 1.0e-12_dp)
  rcut_libint = rcut
  agt = get_gaussian_type_tag(auxil_basis%gaussian_type)
  recalculation = ALLOCATED(eri_2center) .AND. PRESENT(mask_auxil)
  if( PRESENT(eri_2center_out) .AND. PRESENT(mask_auxil) ) &
    call die('calculate_integrals_eri_2center_scalapack: no recalculation with eri_2center_out')

  if( .NOT. is_longrange ) then
#if defined(HAVE_SCALAPACK)
#if defined(HAVE_LIBCINT)
    write(stdout, '(a,i4,a,i4)') ' 2-center integrals distributed using a SCALAPACK grid (LIBCINT): ', &
                               nprow_3center, ' x ', npcol_3center
    call set_erf_screening_length_libcint(auxil_basis, 0.0_dp)
#else
    write(stdout, '(a,i4,a,i4)') ' 2-center integrals distributed using a SCALAPACK grid (LIBINT): ', &
                               nprow_3center, ' x ', npcol_3center
#endif
#else
#if defined(HAVE_LIBCINT)
    write(stdout, '(a)') ' 2-center integrals (LIBCINT)'
    call set_erf_screening_length_libcint(auxil_basis, 0.0_dp)
#else
    write(stdout, '(a)') ' 2-center integrals (LIBINT)'
#endif
#endif
  else
#if defined(HAVE_SCALAPACK)
#if defined(HAVE_LIBCINT)
    write(stdout, '(a,i4,a,i4)') ' 2-center integrals distributed using a SCALAPACK grid (LIBCINT): ', &
                               nprow_3center, ' x ', npcol_3center
    call set_erf_screening_length_libcint(auxil_basis, rcut)
#else
    write(stdout, '(a,i4,a,i4)') ' 2-center LR integrals distributed using a SCALAPACK grid (LIBINT): ', &
                               nprow_3center, ' x ', npcol_3center
#endif
#else
#if defined(HAVE_LIBCINT)
    write(stdout, '(a)') ' 2-center integrals (LIBCINT)'
    call set_erf_screening_length_libcint(auxil_basis, rcut)
#else
    write(stdout, '(a)') ' 2-center LR integrals (LIBINT)'
#endif
#endif
  end if


  call set_auxil_block_size(auxil_basis%nbf/(npcol_eri3_ao*2))

  if( cntxt_3center > 0 ) then

    ! Set mlocal => auxil_basis%nbf
    ! Set nlocal => auxil_basis%nbf
    mlocal = NUMROC(auxil_basis%nbf, MB_3center, iprow_3center, first_row, nprow_3center)
    nlocal = NUMROC(auxil_basis%nbf, NB_3center, ipcol_3center, first_col, npcol_3center)
    call DESCINIT(desc_2center, auxil_basis%nbf, auxil_basis%nbf, MB_3center, NB_3center, &
                 first_row, first_col, cntxt_3center, MAX(1, mlocal), info)


    !
    ! Possibility to recalculate a few integrals only
    if( PRESENT(eri_2center_out) ) then
      if( ALLOCATED(eri_2center_out) ) call clean_deallocate('2-center integrals (output)', eri_2center_out)
      call clean_allocate('2-center integrals (output)', v2c, mlocal, nlocal)
      v2c(:, :) = 0.0_dp
    else if( .NOT. recalculation ) then
      ! Just in case it is already allocated but no optional mask_auxil is given
      call clean_deallocate('2-center integrals', eri_2center)
      call clean_allocate('2-center integrals', v2c, mlocal, nlocal)
      v2c(:, :) = 0.0_dp
    else
      write(stdout, '(3x,a,i6,a,i6)') '=> This is a recalculation for auxiliary basis shell: ', &
                                    COUNT(mask_auxil(:)), ' / ', auxil_basis%nshell
      if( SIZE(eri_2center, DIM=1) /= mlocal .OR. SIZE(eri_2center, DIM=2) /= nlocal ) then
        call die('calculate_integrals_eri_2center_scalapack: recalculation but wrong dimensions of eri_2center')
      end if
      call move_alloc(eri_2center, v2c)
    end if


    !$OMP PARALLEL PRIVATE(amk, nk, do_shell, kglobal, ami, ni, iglobal, &
    !$OMP&                 am1, am3, n1c, n3c, int_shell, ng1, ng3, alpha1, alpha3, x01, x03, coeff1, coeff3, &
    !$OMP&                 klocal, ilocal, shls, info, cint_info, integrals)
    !$OMP DO
    do kshell=1, auxil_basis%nshell
      amk = auxil_basis%shell(kshell)%am
      nk  = number_basis_function_am( auxil_basis%gaussian_type , amk )

      ! Check if this shell is actually needed for the local matrix
      do_shell = .FALSE.
      do kbf=1, nk
        kglobal = auxil_basis%shell(kshell)%istart + kbf - 1
        do_shell = do_shell .OR. ( ipcol_3center == INDXG2P(kglobal, NB_3center, 0, first_col, npcol_3center) )
      end do

      if( .NOT. do_shell ) cycle

      !
      ! Only the lower part of the 2-center integrals is calculated
      do ishell=kshell, auxil_basis%nshell
        ami = auxil_basis%shell(ishell)%am
        ni = number_basis_function_am( auxil_basis%gaussian_type , ami )

        !
        ! Order the angular momenta so that libint is pleased
        !     am3 >= am1
        !if( amk < ami ) cycle
        ! Commented because LIBINT does not impose this any more

        ! Check if this shell is actually needed for the local matrix
        do_shell = .FALSE.
        do ibf=1, ni
          iglobal = auxil_basis%shell(ishell)%istart + ibf - 1
          do_shell = do_shell .OR. ( iprow_3center == INDXG2P(iglobal, MB_3center, 0, first_row, nprow_3center) )
        end do

        if( .NOT. do_shell ) cycle

        !
        ! Skip REcalculation if both shells are "moving" or if both shells are "still"
        !
        if( recalculation ) then
          if( mask_auxil(ishell) .EQV. mask_auxil(kshell) ) cycle
        end if

        n1c = number_basis_function_am( 'CART' ,  ami )
        n3c = number_basis_function_am( 'CART' ,  amk )
        allocate( int_shell( n1c*n3c ) )

#if defined(HAVE_LIBCINT)
        shls(1) = kshell-1  ! C convention starts with 0
        shls(2) = ishell-1  ! C convention starts with 0

        if( auxil_basis%gaussian_type == 'CART' ) then
          cint_info = cint2c2e_cart(int_shell, shls, auxil_basis%LIBCINT_atm, auxil_basis%LIBCINT_natm, &
                                   auxil_basis%LIBCINT_bas, auxil_basis%LIBCINT_nbas, auxil_basis%LIBCINT_env, LIBCINT_opt)
        else
          cint_info = cint2c2e_sph(int_shell, shls, auxil_basis%LIBCINT_atm, auxil_basis%LIBCINT_natm, &
                                  auxil_basis%LIBCINT_bas, auxil_basis%LIBCINT_nbas, auxil_basis%LIBCINT_env, LIBCINT_opt)
        end if
        call transform_libcint_to_molgw(auxil_basis%gaussian_type, ami, amk, int_shell, integrals)

#else

        am1 = auxil_basis%shell(ishell)%am
        am3 = auxil_basis%shell(kshell)%am
        ng1 = auxil_basis%shell(ishell)%ng
        ng3 = auxil_basis%shell(kshell)%ng
        allocate(alpha1(ng1), alpha3(ng3))
        alpha1(:) = auxil_basis%shell(ishell)%alpha(:)
        alpha3(:) = auxil_basis%shell(kshell)%alpha(:)
        x01(:) = auxil_basis%shell(ishell)%x0(:)
        x03(:) = auxil_basis%shell(kshell)%x0(:)
        allocate(coeff1(auxil_basis%shell(ishell)%ng))
        allocate(coeff3(auxil_basis%shell(kshell)%ng))
        coeff1(:)=auxil_basis%shell(ishell)%coeff(:) * cart_to_pure_norm(0, agt)%matrix(1, 1)
        coeff3(:)=auxil_basis%shell(kshell)%coeff(:) * cart_to_pure_norm(0, agt)%matrix(1, 1)

        call libint_2center(am1, ng1, x01, alpha1, coeff1, &
                            am3, ng3, x03, alpha3, coeff3, &
                            rcut_libint, int_shell)

        deallocate(alpha1, alpha3)
        deallocate(coeff1, coeff3)

        call transform_libint_to_molgw(auxil_basis%gaussian_type, ami, amk, int_shell, integrals)
#endif

        deallocate(int_shell)


        do kbf=1, nk
          kglobal = auxil_basis%shell(kshell)%istart + kbf - 1

          if( ipcol_3center == INDXG2P(kglobal, NB_3center, 0, first_col, npcol_3center) ) then
            klocal = INDXG2L(kglobal, NB_3center, 0, first_col, npcol_3center)
          else
            cycle
          end if

          do ibf=1, ni
            iglobal = auxil_basis%shell(ishell)%istart + ibf - 1

            if( iprow_3center == INDXG2P(iglobal, MB_3center, 0, first_row, nprow_3center) ) then
              ilocal = INDXG2L(iglobal, MB_3center, 0, first_row, nprow_3center)
            else
              cycle
            end if


            v2c(ilocal, klocal) = integrals(ibf, kbf)

          end do
        end do

        deallocate(integrals)

      end do   ! ishell
    end do   ! kshell
    !$OMP END DO
    !$OMP END PARALLEL

    if( PRESENT(eri_2center_out) ) then
      call move_alloc(v2c, eri_2center_out)
    else
      call move_alloc(v2c, eri_2center)
    end if

  end if


  if( timed_ ) then
    if( TIMING_current_stage == TIMING_POSTSCF ) then
      call timer_tddft_eri_2center_ints%stop()
    else
      call timer_eri_2center_ints%stop()
    end if
  end if

end subroutine calculate_integrals_eri_2center_scalapack


!=========================================================================
subroutine calculate_inverse_eri_2center_scalapack(auxil_basis, rcut)
  type(basis_set), intent(inout) :: auxil_basis
  real(dp), intent(in)           :: rcut
  !=====
  logical                      :: is_longrange
  integer                      :: ishell, kshell
  real(dp), allocatable         :: eri_2center_tmp(:, :)
  real(dp), allocatable         :: eri_2center_eigvec(:, :)
  real(dp)                     :: eigval(auxil_basis%nbf)
  integer                      :: mlocal, nlocal
  integer                      :: jglobal, nauxil_neglect, nauxil_kept
  integer                      :: mlocal_rows, info
  integer                      :: desc_eigvec_rows(NDEL)
  !=====

  if( TIMING_current_stage == TIMING_POSTSCF ) then
    call timer_tddft_eri_2center_invert%start()
  else
    call timer_eri_2center_invert%start()
  end if

  is_longrange = (rcut > 1.0e-12_dp)

  if( eri3_genuine_ .AND. is_longrange ) then
    call die('calculate_inverse_eri_2center_scalapack: eri3_genuine is not yet compatible' // &
             'with range-separated hybrids')
  end if
  ! The inverse factor is gathered over all the ranks
  if( poorman%nproc > 1 ) call die('calculate_inverse_eri_2center_scalapack: eri3_genuine not coded with poorman parallelization')
  if( world%nproc > auxil_basis%nbf ) &
    call die('calculate_inverse_eri_2center_scalapack: eri3_genuine requires no more MPI ranks than auxiliary basis functions')

  if( .NOT. is_longrange ) then
#if defined(HAVE_SCALAPACK)
    write(stdout, '(a,i4,a,i4)') ' 2-center integrals inversion using a SCALAPACK grid (LIBINT): ', &
                               nprow_3center, ' x ', npcol_3center
#else
    write(stdout, '(a)') ' 2-center integrals inversion (LIBINT)'
#endif
  else
#if defined(HAVE_SCALAPACK)
    write(stdout, '(a,i4,a,i4)') ' 2-center LR integrals inversion using a SCALAPACK grid (LIBINT): ', &
                               nprow_3center, ' x ', npcol_3center
#else
    write(stdout, '(a)') ' 2-center LR integrals inversion (LIBINT)'
#endif
  end if


  if( cntxt_3center > 0 ) then

    mlocal = SIZE(eri_2center, DIM=1)
    nlocal = SIZE(eri_2center, DIM=2)

    if( .NOT. is_longrange ) then
      nauxil_global = auxil_basis%nbf
      ! Only call if it is not a recalculation
      if( .NOT. ALLOCATED(ibf_auxil_g) ) call distribute_auxil_basis(nauxil_global)
    else
      ! Deallocate first in case of a recalculation
      call clean_deallocate('2-center LR integrals inverse', eri_2center_inv_lr)
      call clean_allocate('2-center LR integrals inverse', eri_2center_inv_lr, mlocal, nlocal)
      eri_2center_inv_lr(:, :) = eri_2center(:, :)
      nauxil_global_lr = auxil_basis%nbf
      call distribute_auxil_basis_lr(nauxil_global_lr)
    end if

    !
    ! Factor of the pseudo-inverse of the 2-center integrals: (P|Q)^-1 = W * W**T
    ! with W = V * lambda**-1/2 restricted to the eigenvalues lambda > eri3_filter_tolerance
    ! W is applied on the fly: the noise amplification is in 1/sqrt(lambda) as in the non-genuine case
    !
    call clean_allocate('2-center integrals eigenvectors', eri_2center_tmp, mlocal, nlocal)
    eri_2center_tmp(:, :) = eri_2center(:, :)
    ! The diagonalization only considers the lower triangle
#if defined(HAVE_SCALAPACK)
    call diagonalize_sca(' ', eri_2center_tmp, desc_2center, eigval)
#else
    call diagonalize_scalapack(' ', scalapack_block_min, eri_2center_tmp, eigval)
#endif
    ! Eigenvalues are sorted in ascending order
    nauxil_neglect = COUNT( eigval(:) <= eri3_filter_tolerance )
    nauxil_kept    = auxil_basis%nbf - nauxil_neglect

    ! Deallocate first in case of a recalculation
    call clean_deallocate('2-center integrals inverse factor', eri_2center_inv_factor)
    call clean_allocate('2-center integrals inverse factor', eri_2center_inv_factor, nauxil_local, nauxil_kept)

#if defined(HAVE_SCALAPACK)
    ! Redistribute V on the nproc x 1 grid so that each rank holds the rows of its local auxiliary functions
    ! (same block size and same process ordering as the auxiliary distribution of the 3-center integrals)
    mlocal_rows = NUMROC(auxil_basis%nbf, MB_eri3_mo, iprow_eri3_mo, first_row, nprow_eri3_mo)
    if( mlocal_rows /= nauxil_local ) &
      call die('calculate_inverse_eri_2center_scalapack: inconsistent distribution of the auxiliary basis')
    do jglobal=1, nauxil_local
      if( INDXL2G(jglobal, MB_eri3_mo, iprow_eri3_mo, first_row, nprow_eri3_mo) /= ibf_auxil_g(jglobal) ) &
        call die('calculate_inverse_eri_2center_scalapack: inconsistent ordering of the auxiliary basis')
    end do
    call DESCINIT(desc_eigvec_rows, auxil_basis%nbf, auxil_basis%nbf, MB_eri3_mo, auxil_basis%nbf, &
                  first_row, first_col, cntxt_eri3_mo, MAX(1, mlocal_rows), info)
    call clean_allocate('2-center integrals eigenvectors (rows)', eri_2center_eigvec, MAX(1, mlocal_rows), auxil_basis%nbf)
    call PDGEMR2D(auxil_basis%nbf, auxil_basis%nbf, eri_2center_tmp, 1, 1, desc_2center, &
                  eri_2center_eigvec, 1, 1, desc_eigvec_rows, cntxt_3center)
    call clean_deallocate('2-center integrals eigenvectors', eri_2center_tmp)
    do jglobal=1, nauxil_kept
      eri_2center_inv_factor(:, jglobal) = eri_2center_eigvec(1:nauxil_local, nauxil_neglect + jglobal) &
                                             / SQRT( eigval(nauxil_neglect + jglobal) )
    end do
    call clean_deallocate('2-center integrals eigenvectors (rows)', eri_2center_eigvec)
#else
    ! Without SCALAPACK, all the auxiliary functions are local
    do jglobal=1, nauxil_kept
      eri_2center_inv_factor(:, jglobal) = eri_2center_tmp(ibf_auxil_g(:), nauxil_neglect + jglobal) &
                                             / SQRT( eigval(nauxil_neglect + jglobal) )
    end do
    call clean_deallocate('2-center integrals eigenvectors', eri_2center_tmp)
#endif

    write(stdout, '(1x,a,es16.6)') 'Lowest eigenvalue: ', MINVAL(eigval(:))
    write(stdout, '(1x,a,i6)')     'Some have been eliminated due to too large overlap ', nauxil_neglect
    write(stdout, '(1x,a,es16.6)') 'because their eigenvalue was lower than:', eri3_filter_tolerance

  end if


  write(stdout, '(/,1x,a)')      'All 2-center integrals have been calculated, inverted and stored'

  if( TIMING_current_stage == TIMING_POSTSCF ) then
    call timer_tddft_eri_2center_invert%stop()
  else
    call timer_eri_2center_invert%stop()
  end if

end subroutine calculate_inverse_eri_2center_scalapack


!=========================================================================
subroutine calculate_inverse_sqrt_eri_2center_scalapack(auxil_basis, rcut)
  type(basis_set), intent(inout) :: auxil_basis
  real(dp), intent(in)           :: rcut
  !=====
  logical                      :: is_longrange
  integer                      :: ishell, kshell
  integer                      :: info
  integer                      :: nauxil_neglect, nauxil_kept
  real(dp)                     :: invsqrt_j, sqrt_j
  real(dp)                     :: eigval(auxil_basis%nbf)
  real(dp), allocatable         :: eri_2center_eigvec(:, :)
  integer                      :: mlocal, nlocal
  integer                      :: iglobal, jglobal, ilocal, jlocal
  integer                      :: kglobal, klocal
  integer                      :: ibf_auxil, jbf_auxil
  logical                      :: store_eri_2center_sqrt
  !=====

  call timer_eri_2center_inverse_sqrt%start()

  is_longrange = (rcut > 1.0e-12_dp)


  if( .NOT. is_longrange ) then
#if defined(HAVE_SCALAPACK)
    write(stdout, '(a,i4,a,i4)') ' 2-center integrals inverse square-root using a SCALAPACK grid: ', &
                               nprow_3center, ' x ', npcol_3center
#else
    write(stdout, '(a)') ' 2-center integrals inverse square-root'
#endif
  else
#if defined(HAVE_SCALAPACK)
    write(stdout, '(a,i4,a,i4)') ' 2-center LR integrals inverse square-root using a SCALAPACK grid: ', &
                               nprow_3center, ' x ', npcol_3center
#else
    write(stdout, '(a)') ' 2-center LR integrals inverse square-root'
#endif
  end if


  if( cntxt_3center > 0 ) then

    mlocal = SIZE(eri_2center, DIM=1)
    nlocal = SIZE(eri_2center, DIM=2)

    !
    ! Diagonalize the 2-center integral matrix
    !
#if defined(HAVE_SCALAPACK)

    call clean_allocate('2-center integrals eigenvectors', eri_2center_eigvec, mlocal, nlocal)

    ! No need to symmetrize since the diago only considers the lower triangle of eri_2center
    call diagonalize_sca(' ', eri_2center, desc_2center, eigval, eri_2center_eigvec, desc_2center)
    call clean_deallocate('2-center integrals', eri_2center)

#else

    !
    ! No need to symmetrize since the diago only considers the lower trinagle of eri_2center
    call diagonalize_scalapack(' ', scalapack_block_min, eri_2center,eigval)
    call move_alloc(eri_2center, eri_2center_eigvec)

#endif

    !
    ! Skip the too small eigenvalues if not genuine
    !
    nauxil_kept = COUNT( eigval(:) > eri3_filter_tolerance )

  else
    nauxil_kept    = 0
  end if
  call poorman%max(nauxil_kept)
  nauxil_neglect = auxil_basis%nbf - nauxil_kept


  if( .NOT. is_longrange ) then
    nauxil_global = nauxil_kept
    ! Prepare the distribution of the 3-center integrals
    ! nauxil_local variable is now set up
    call distribute_auxil_basis(nauxil_global)

    if( cntxt_3center > 0 ) then
      !
      ! This is the final descriptor for the 2-center integrals in the eigvec basis
      ! Set mlocal distributes auxil_basis%nbf
      ! Set nlocal distributes nauxil_kept <= auxil_basis%nbf
      mlocal = NUMROC(auxil_basis%nbf, MB_3center, iprow_3center, first_row, nprow_3center)
      nlocal = NUMROC(nauxil_kept    , NB_3center, ipcol_3center, first_col, npcol_3center)
      call DESCINIT(desc_2center_sqrtinv, auxil_basis%nbf, nauxil_kept, MB_3center, NB_3center, &
                     first_row, first_col, cntxt_3center, MAX(1, mlocal), info)
    end if
  else
    nauxil_global_lr = nauxil_kept
    ! Prepare the distribution of the 3-center integrals
    ! nauxil_local_lr variable is now set up
    call distribute_auxil_basis_lr(nauxil_global_lr)

    if( cntxt_3center > 0 ) then
      !
      ! This is the final descriptor for the LR 2-center integrals in the eigvec basis
      ! Set mlocal distributes auxil_basis%nbf
      ! Set nlocal distributes nauxil_kept <= auxil_basis%nbf
      mlocal = NUMROC(auxil_basis%nbf, MB_3center, iprow_3center, first_row, nprow_3center)
      nlocal = NUMROC(nauxil_kept    , NB_3center, ipcol_3center, first_col, npcol_3center)
      call DESCINIT(desc_2center_sqrtinv_lr, auxil_basis%nbf, nauxil_kept, MB_3center, NB_3center, &
                     first_row, first_col, cntxt_3center, MAX(1, mlocal), info)
    end if
  end if


  !
  ! Rotated 3-center integrals will need eri_2center_sqrtinv := (P|1/r12|Q)^{-1/2}
  !

  if( cntxt_3center < 0 ) then
    call timer_eri_2center_inverse_sqrt%stop()
    return
  end if


#if defined(HAVE_SCALAPACK)

  if( .NOT. is_longrange ) then

    if( ALLOCATED(eri_2center_sqrtinv) ) call clean_deallocate('2-center integrals inverse square-root', eri_2center_sqrtinv)
    call clean_allocate('2-center integrals inverse square-root', eri_2center_sqrtinv, mlocal, nlocal)

    ! First copy a block of eri_2center_eigvec(:,nauxil_neglect+1:) in eri_2center_sqrtinv(:,:)
    call PDGEMR2D(auxil_basis%nbf, nauxil_global, eri_2center_eigvec, 1, nauxil_neglect+1, desc_2center, &
                                                eri_2center_sqrtinv, 1, 1, desc_2center_sqrtinv, cntxt_3center)

    ! Then rescale eri_2center_sqrtinv(:,j) = eri_2center_sqrtinv(:,j) / SQRT(eigval(j))
    do jglobal=1, nauxil_global
      invsqrt_j = 1.0_dp / SQRT( eigval(jglobal+nauxil_neglect) )
      call PDSCAL(auxil_basis%nbf, invsqrt_j, eri_2center_sqrtinv, 1, jglobal, desc_2center_sqrtinv, 1)
    end do

  else

    call clean_allocate('LR 2-center integrals inverse square-root', eri_2center_sqrtinv_lr, mlocal, nlocal)

    ! First copy a block of eri_2center_eigvec(:,nauxil_neglect+1:) in eri_2center_sqrtinv_lr(:,:)
    call PDGEMR2D(auxil_basis%nbf, nauxil_global_lr, eri_2center_eigvec, 1, nauxil_neglect+1, desc_2center, &
                                                   eri_2center_sqrtinv_lr, 1, 1, desc_2center_sqrtinv_lr, cntxt_3center)

    ! Then rescale eri_2center_sqrtinv_lr(:,j) = eri_2center_sqrtinv_lr(:,j) / SQRT(eigval(j))
    do jglobal=1, nauxil_global_lr
      invsqrt_j = 1.0_dp / SQRT( eigval(jglobal+nauxil_neglect) )
      call PDSCAL(auxil_basis%nbf, invsqrt_j, eri_2center_sqrtinv_lr, 1, jglobal, desc_2center_sqrtinv_lr, 1)
    end do

  end if


#else

  if( .NOT. is_longrange ) then
    if( ALLOCATED(eri_2center_sqrtinv) ) call clean_deallocate('2-center integrals inverse square-root', eri_2center_sqrtinv)
    call clean_allocate('2-center integrals inverse square-root', eri_2center_sqrtinv, mlocal, nlocal)
    do jglobal=1, nauxil_global
      invsqrt_j = 1.0_dp / SQRT( eigval(jglobal+nauxil_neglect) )
      eri_2center_sqrtinv(:, jglobal) = eri_2center_eigvec(:, jglobal+nauxil_neglect) * invsqrt_j
    end do
  else
    call clean_allocate('LR 2-center integrals inverse square-root', eri_2center_sqrtinv_lr, mlocal, nlocal)
    do jglobal=1, nauxil_global_lr
      invsqrt_j = 1.0_dp / SQRT( eigval(jglobal+nauxil_neglect) )
      eri_2center_sqrtinv_lr(:, jglobal) = eri_2center_eigvec(:, jglobal+nauxil_neglect) * invsqrt_j
    end do
  end if

#endif

  !
  ! Experimental part that stores eri_2center_sqrt only if file manual_eri2sqrt exists
  !
  inquire(file='manual_eri2sqrt', exist=store_eri_2center_sqrt)
  if( store_eri_2center_sqrt ) then
    write(stdout, *) 'Experimental: (P|1/sqrt(r12)|I)^{1/2} is calculated and stored'
    !
    ! eri_2center_sqrt(auxil_basis%nbf,nauxil_global) can be distributed
    ! It uses the same descriptor as eri_2center_sqrtinv
    call clean_allocate('2-center integrals square-root', eri_2center_sqrt, mlocal, nlocal)
#if defined(HAVE_SCALAPACK)
    ! First copy a block of eri_2center_eigvec(:,nauxil_neglect+1:) in eri_2center_sqrt(:,:)
    call PDGEMR2D(auxil_basis%nbf, nauxil_global, eri_2center_eigvec, 1, nauxil_neglect+1, desc_2center, &
                                                eri_2center_sqrt, 1, 1, desc_2center_sqrtinv, cntxt_3center)

    ! Then rescale eri_2center_sqrtinv(:,j) = eri_2center_sqrtinv(:,j) / SQRT(eigval(j))
    do jglobal=1, nauxil_global
      sqrt_j = SQRT( eigval(jglobal+nauxil_neglect) )
      call PDSCAL(auxil_basis%nbf, sqrt_j, eri_2center_sqrt, 1, jglobal, desc_2center_sqrtinv, 1)
    end do
#else
    do jglobal=1, nauxil_global
      sqrt_j = SQRT( eigval(jglobal+nauxil_neglect) )
      eri_2center_sqrt(:, jglobal) = eri_2center_eigvec(:, jglobal+nauxil_neglect) * sqrt_j
    end do
#endif
  end if



  write(stdout, '(/,1x,a)')      'All 2-center integrals have been calculated, diagonalized and stored'
  write(stdout, '(1x,a,es16.6)') 'Lowest eigenvalue: ', MINVAL(eigval(:))
  write(stdout, '(1x,a,i6)')     'Some have been eliminated due to too large overlap ', nauxil_neglect
  write(stdout, '(1x,a,es16.6)') 'because their eigenvalue was lower than:', eri3_filter_tolerance

  call clean_deallocate('2-center integrals eigenvectors', eri_2center_eigvec)
  call clean_deallocate('2-center integrals', eri_2center)

  call timer_eri_2center_inverse_sqrt%stop()

end subroutine calculate_inverse_sqrt_eri_2center_scalapack


!=========================================================================
subroutine calculate_integrals_eri_3center_scalapack(basis, auxil_basis, rcut, mask, mask_auxil)
  type(basis_set), intent(inout) :: basis
  type(basis_set), intent(inout) :: auxil_basis
  real(dp), intent(in)           :: rcut
  logical, intent(in), optional   :: mask(:), mask_auxil(:)
  !=====
  logical                      :: is_longrange
  integer                      :: agt
  integer                      :: ishell, kshell, lshell
  integer                      :: klshellpair
  integer                      :: n1c, n3c, n4c
  integer                      :: ni, nk, nl
  integer                      :: ami, amk, aml
  integer                      :: ibf, jbf, kbf, lbf
  integer                      :: info
  real(dp), allocatable         :: integrals(:, :, :)
  integer                      :: klpair_global
  integer                      :: mlocal, nlocal
  integer                      :: iglobal, ilocal, jlocal
  integer                      :: desc_3tmp(NDEL)
  integer                      :: nauxil_kept
  logical                      :: do_shell, recalculation
  integer(kind=int8)           :: libint_calls
  integer                      :: ipair
  real(dp)                     :: factor
  !=====
  ! variables used to call C
  real(C_DOUBLE)               :: rcut_libint
  integer(C_INT)               :: am1, am3, am4
  integer(C_INT)               :: ng1, ng3, ng4
  real(C_DOUBLE), allocatable   :: alpha1(:), alpha3(:), alpha4(:)
  real(C_DOUBLE)               :: x01(3), x03(3), x04(3)
  real(C_DOUBLE), allocatable   :: coeff1(:), coeff3(:), coeff4(:)
  real(C_DOUBLE), allocatable   :: int_shell(:)
  integer(C_INT)               :: cint_info
  integer(C_INT)               :: shls(3)
  !=====

  is_longrange = (rcut > 1.0e-12_dp)
  rcut_libint = rcut
  agt = get_gaussian_type_tag(auxil_basis%gaussian_type)
  recalculation = ALLOCATED(eri_3center) .AND. PRESENT(mask) .AND. PRESENT(mask_auxil)
  if( recalculation ) then
    if( SIZE(mask) /= basis%nshell .OR. SIZE(mask_auxil) /= auxil_basis%nshell ) &
       call die('calculate_integrals_eri_3center_scalapack: dimension problem in the masks')
  end if


  if( .NOT. is_longrange ) then
    nauxil_kept = nauxil_global
  else
    nauxil_kept = nauxil_global_lr
  end if

  if( .NOT. is_longrange ) then
#if defined(HAVE_LIBCINT)
    write(stdout, '(/,a)')    ' Calculate and store all the 3-center Electron Repulsion Integrals (LIBCINT 3center)'
    call set_erf_screening_length_libcint(basis, 0.0_dp)
#else
    write(stdout, '(/,a)')    ' Calculate and store all the 3-center Electron Repulsion Integrals (LIBINT 3center)'
#endif
  else
    call die('calculate_integrals_eri_3center_scalapack: eri3_genuine is not compatible with range-separated hybrid')
  end if
#if defined(HAVE_SCALAPACK)
  write(stdout, '(a,i4,a,i4)') ' 3-center integrals distributed using a SCALAPACK grid: ', nprow_3center, ' x ', npcol_3center
#endif


  !
  ! Allocate the 3-center integral array
  ! * Full Range or Long-Range
  !
  if( .NOT. is_longrange ) then
    if( cntxt_3center > 0 ) then
      mlocal = NUMROC(npair         , MB_3center, iprow_3center, first_row, nprow_3center)
      nlocal = NUMROC(nauxil_global, NB_3center, ipcol_3center, first_col, npcol_3center)
      call DESCINIT(desc_eri3, npair, nauxil_global, MB_3center, NB_3center, first_row, first_col, &
                    cntxt_3center, MAX(1, mlocal), info)
    else
      mlocal = 0
      nlocal = 0
    end if
    call poorman%max(mlocal)
    call poorman%max(nlocal)
    !
    ! Possibility to recalculate a few integrals only
    if( .NOT. recalculation ) then
      ! Just in case it is already allocated but mask or mask_auxil is missing
      call clean_deallocate('3-center integrals SCALAPACK', eri_3center)
      call clean_allocate('3-center integrals SCALAPACK', eri_3center, mlocal, nlocal)
    else
      write(stdout, '(1x,a,i6,a,i6)') '=> This is a recalculation for basis shells: ', &
                                      COUNT(mask(:)),      ' / ', basis%nshell
      write(stdout, '(1x,a,i6,a,i6)') '                 and auxiliary basis shells: ', &
                                      COUNT(mask_auxil(:)), ' / ', auxil_basis%nshell
      if( SIZE(eri_3center, DIM=1) /= mlocal .OR. SIZE(eri_3center, DIM=2) /= nlocal ) then
        call die('calculate_integrals_eri_3center_scalapack: recalculation but wrong dimensions of eri_3center')
      end if
    end if
  else
    if( cntxt_3center > 0 ) then
      mlocal = NUMROC(npair            , MB_3center, iprow_3center, first_row, nprow_3center)
      nlocal = NUMROC(nauxil_global_lr, NB_3center, ipcol_3center, first_col, npcol_3center)
      call DESCINIT(desc_eri3_lr, npair, nauxil_global_lr, MB_3center, NB_3center, first_row, first_col, &
                    cntxt_3center, MAX(1, mlocal), info)
    else
      mlocal = 0
      nlocal = 0
    end if
    call poorman%max(mlocal)
    call poorman%max(nlocal)
    call clean_allocate('LR 3-center integrals SCALAPACK', eri_3center_lr, mlocal, nlocal)
  end if


  !
  ! Loop over batches starts here
  !
  libint_calls = 0

  if( .NOT. recalculation ) then
    call timer_eri_3center_ints%start()
  else
    call timer_tddft_eri_3center_ints%start()
  end if

  !
  ! Skip section for procs that do not participate to the distribution (ortho paral)
  if( cntxt_3center > 0 ) then

    !
    !  Allocate the temporary 3-center integral array
    !
    ! Set mlocal => npair
    ! Set nlocal => auxil_basis%nbf
    mlocal = NUMROC(npair          , MB_3center, iprow_3center, first_row, nprow_3center)
    nlocal = NUMROC(auxil_basis%nbf, NB_3center, ipcol_3center, first_col, npcol_3center)
    call DESCINIT(desc_3tmp, npair, auxil_basis%nbf, MB_3center, NB_3center, first_row, first_col, &
                  cntxt_3center, MAX(1, mlocal), info)


    !$OMP PARALLEL PRIVATE(ami, ni, do_shell, iglobal, am1, n1c, ng1, alpha1, coeff1, x01, &
    !$OMP&                 kshell, lshell, amk, aml, nk, nl, am3, am4, n3c, n4c, ng3, ng4, alpha3, alpha4,  &
    !$OMP&                 coeff3, coeff4, x03, x04, cint_info, shls, &
    !$OMP&                 int_shell, integrals, klpair_global, ilocal, jlocal, factor)
    !$OMP DO REDUCTION(+:libint_calls)
    do ishell=1, auxil_basis%nshell

      ami = auxil_basis%shell(ishell)%am
      ni = number_basis_function_am( auxil_basis%gaussian_type , ami )

      ! Check if this shell is actually needed for the local matrix
      do_shell = .FALSE.
      do ibf=1, ni
        iglobal = auxil_basis%shell(ishell)%istart + ibf - 1
        do_shell = do_shell .OR. ( ipcol_3center == INDXG2P(iglobal, NB_3center, 0, first_col, npcol_3center) )
      end do
      if( .NOT. do_shell ) cycle

      am1 = ami
      n1c = number_basis_function_am( 'CART' ,  ami )
      ng1 = auxil_basis%shell(ishell)%ng
      allocate(alpha1(ng1))
      allocate(coeff1(ng1))
      alpha1(:) = auxil_basis%shell(ishell)%alpha(:)
      coeff1(:) = auxil_basis%shell(ishell)%coeff(:) * cart_to_pure_norm(0, agt)%matrix(1, 1)
      x01(:) = auxil_basis%shell(ishell)%x0(:)



      do klshellpair=1, nshellpair
        kshell = index_shellpair(1, klshellpair)
        lshell = index_shellpair(2, klshellpair)

        amk = basis%shell(kshell)%am
        aml = basis%shell(lshell)%am
        nk = number_basis_function_am( basis%gaussian_type , amk )
        nl = number_basis_function_am( basis%gaussian_type , aml )


        ! Check if this shell is actually needed for the local matrix
        do_shell = .FALSE.
        do lbf=1, nl
          do kbf=1, nk
            klpair_global = index_pair(basis%shell(kshell)%istart+kbf-1, basis%shell(lshell)%istart+lbf-1)

            do_shell = do_shell .OR. ( iprow_3center == INDXG2P(klpair_global, MB_3center, 0, first_row, nprow_3center) )
          end do
        end do

        if( .NOT. do_shell ) cycle

        !
        ! Skip REcalculation if all the 3 shells are "moving" or if all the 3 shells are "still"
        !
        if( recalculation ) then
          if( ( mask_auxil(ishell) .EQV. mask(kshell) ) &
              .AND. ( mask_auxil(ishell) .EQV. mask(lshell) ) ) cycle
        end if


        libint_calls = libint_calls + 1

        n3c = number_basis_function_am( 'CART' ,  amk )
        n4c = number_basis_function_am( 'CART' ,  aml )
        allocate(int_shell(n1c*n3c*n4c)) ! it may be too large for spherical gaussian

#if defined(HAVE_LIBCINT)
        shls(1) = lshell-1                              ! C convention starts with 0
        shls(2) = kshell-1                              ! C convention starts with 0
        shls(3) = basis%LIBCINT_offset + ishell-1  ! C convention starts with 0

        if( basis%gaussian_type == 'CART' ) then
          cint_info = cint3c2e_cart(int_shell, shls, basis%LIBCINT_atm, basis%LIBCINT_natm, &
                                   basis%LIBCINT_bas, basis%LIBCINT_nbas, basis%LIBCINT_env, LIBCINT_opt)
        else
          cint_info = cint3c2e_sph(int_shell, shls, basis%LIBCINT_atm, basis%LIBCINT_natm, &
                                  basis%LIBCINT_bas, basis%LIBCINT_nbas, basis%LIBCINT_env, LIBCINT_opt)
        end if
        call transform_libcint_to_molgw(auxil_basis%gaussian_type, ami, basis%gaussian_type, amk, aml, int_shell, integrals)

#else
        am3 = amk
        am4 = aml
        ng3 = basis%shell(kshell)%ng
        ng4 = basis%shell(lshell)%ng
        allocate(alpha3(ng3), alpha4(ng4))
        allocate(coeff3(ng3), coeff4(ng4))
        alpha3(:) = basis%shell(kshell)%alpha(:)
        alpha4(:) = basis%shell(lshell)%alpha(:)
        coeff3(:) = basis%shell(kshell)%coeff(:)
        coeff4(:) = basis%shell(lshell)%coeff(:)
        x03(:) = basis%shell(kshell)%x0(:)
        x04(:) = basis%shell(lshell)%x0(:)

        call libint_3center(am1, ng1, x01, alpha1, coeff1, &
                           am3, ng3, x03, alpha3, coeff3, &
                           am4, ng4, x04, alpha4, coeff4, &
                           rcut_libint, int_shell)

        deallocate(alpha3, alpha4)
        deallocate(coeff3, coeff4)
        call transform_libint_to_molgw(auxil_basis%gaussian_type, ami, basis%gaussian_type, amk, aml, int_shell, integrals)
#endif


        do lbf=1, nl
          do kbf=1, nk
            klpair_global = index_pair(basis%shell(kshell)%istart+kbf-1, basis%shell(lshell)%istart+lbf-1)

            if( iprow_3center /= INDXG2P(klpair_global, MB_3center, 0, first_row, nprow_3center) ) cycle
            ilocal = INDXG2L(klpair_global, MB_3center, 0, first_row, nprow_3center)

            ! By convention, eri_3center contains 1/2 (alpha beta | P ) when alpha = beta
            factor = MERGE( 0.5_dp, 1.0_dp, index_basis(1, klpair_global) == index_basis(2, klpair_global) )

            do ibf=1, ni
              iglobal = auxil_basis%shell(ishell)%istart+ibf-1
              if( ipcol_3center /= INDXG2P(iglobal, NB_3center, 0, first_col, npcol_3center) ) cycle
              jlocal = INDXG2L(iglobal, NB_3center, 0, first_col, npcol_3center)

              eri_3center(ilocal, jlocal) = integrals(ibf, kbf, lbf) * factor

            end do
          end do
        end do

        deallocate(integrals)
        deallocate(int_shell)



      end do ! klshellpair

      deallocate(alpha1, coeff1)

    end do ! ishell
    !$OMP END DO
    !$OMP END PARALLEL



    write(stdout, '(1x,a,i20)')      'Number of calls to libint of this proc: ', libint_calls
    call world%sum(libint_calls)
    write(stdout, '(1x,a,7x,i20)')   'Total number of calls to libint: ', libint_calls
    write(stdout, '(1x,a,f8.2)')  'Redundant calls due to parallelization and batches (%): ', &
                                ( REAL(libint_calls, dp) / ( REAL(nshellpair, dp)*REAL(auxil_basis%nshell, dp) ) - 1.0_dp ) &
                                * 100.0_dp

  end if

  if( .NOT. is_longrange ) then
    if( cntxt_3center < 0 ) then
      eri_3center(:, :) = 0.0_dp
    end if
    call poorman%sum(eri_3center)
    write(stdout, '(/,1x,a,/)') 'All 3-center integrals have been calculated and stored'
  else
    if( cntxt_3center < 0 ) then
      eri_3center_lr(:, :) = 0.0_dp
    end if
    call poorman%sum(eri_3center_lr)
    write(stdout, '(/,1x,a,/)') 'All LR 3-center integrals have been calculated and stored'
  end if


  if( .NOT. recalculation ) then
    call timer_eri_3center_ints%stop()
  else
    call timer_tddft_eri_3center_ints%stop()
  end if


end subroutine calculate_integrals_eri_3center_scalapack


!=========================================================================
subroutine calculate_eri_3center_scalapack(basis, auxil_basis, rcut, keep_sqrtinv)
  type(basis_set), intent(inout) :: basis
  type(basis_set), intent(inout) :: auxil_basis
  real(dp), intent(in)          :: rcut
  logical, intent(in), optional  :: keep_sqrtinv
  !=====
  logical                      :: is_longrange
  integer                      :: agt
  integer                      :: ishell, kshell, lshell
  integer                      :: klshellpair
  integer                      :: n1c, n3c, n4c
  integer                      :: ni, nk, nl
  integer                      :: ami, amk, aml
  integer                      :: ibf, jbf, kbf, lbf
  integer                      :: info
  real(dp), allocatable         :: integrals(:, :, :)
  real(dp), allocatable         :: eri_3center_tmp(:, :)
  integer                      :: klpair_global
  integer                      :: mlocal, nlocal
  integer                      :: iglobal, ilocal, jlocal
  integer                      :: desc_3tmp(NDEL)
  integer                      :: nauxil_kept
  logical                      :: do_shell
  integer(kind=int8)           :: libint_calls
  integer                      :: ibatch, ipair_first, ipair_last, mpair
  integer                      :: ipair
  real(dp)                     :: factor
  !=====
  ! variables used to call C
  real(C_DOUBLE)               :: rcut_libint
  integer(C_INT)               :: am1, am3, am4
  integer(C_INT)               :: ng1, ng3, ng4
  real(C_DOUBLE), allocatable   :: alpha1(:), alpha3(:), alpha4(:)
  real(C_DOUBLE)               :: x01(3), x03(3), x04(3)
  real(C_DOUBLE), allocatable   :: coeff1(:), coeff3(:), coeff4(:)
  real(C_DOUBLE), allocatable   :: int_shell(:)
  integer(C_INT)               :: cint_info
  integer(C_INT)               :: shls(3)
  !=====

  is_longrange = (rcut > 1.0e-12_dp)
  rcut_libint = rcut
  agt = get_gaussian_type_tag(auxil_basis%gaussian_type)

  if( eri3_genuine_) call die('calculate_eri_3center_scalapack: eri3_genuine should not happen here')

  if( .NOT. is_longrange ) then
    nauxil_kept = nauxil_global
  else
    nauxil_kept = nauxil_global_lr
  end if

  if( .NOT. is_longrange ) then
#if defined(HAVE_LIBCINT)
    write(stdout, '(/,a)')    ' Calculate and store all the 3-center Electron Repulsion Integrals (LIBCINT 3center)'
    call set_erf_screening_length_libcint(basis, 0.0_dp)
#else
    write(stdout, '(/,a)')    ' Calculate and store all the 3-center Electron Repulsion Integrals (LIBINT 3center)'
#endif
  else
#if defined(HAVE_LIBCINT)
    write(stdout, '(/,a)')    ' Calculate and store all the LR 3-center Electron Repulsion Integrals (LIBCINT 3center)'
    call set_erf_screening_length_libcint(basis, rcut)
#else
    write(stdout, '(/,a)')    ' Calculate and store all the LR 3-center Electron Repulsion Integrals (LIBINT 3center)'
#endif
  end if

#if defined(HAVE_SCALAPACK)
  write(stdout, '(a,i4,a,i4)') ' 3-center integrals distributed using a SCALAPACK grid: ', nprow_3center, ' x ', npcol_3center
#endif

  !
  !  Set batch here
  if( eri3_nbatch > 1 ) then
    write(stdout, '(1x,a,i4,/)') 'Use several batches to reduce the memory peak: ', eri3_nbatch
  end if


  !
  ! Allocate the final 3-center integral array
  ! * Full Range or Long-Range
  !
  if( .NOT. is_longrange ) then
    if( cntxt_3center > 0 ) then
      mlocal = NUMROC(npair        , MB_3center, iprow_3center, first_row, nprow_3center)
      nlocal = NUMROC(nauxil_global, NB_3center, ipcol_3center, first_col, npcol_3center)
      call DESCINIT(desc_eri3, npair, nauxil_global, MB_3center, NB_3center, first_row, first_col, &
                    cntxt_3center, MAX(1, mlocal), info)
    else
      mlocal = 0
      nlocal = 0
    end if
    call poorman%max(mlocal)
    call poorman%max(nlocal)
    call clean_allocate('3-center integrals SCALAPACK', eri_3center, mlocal, nlocal)
  else
    if( cntxt_3center > 0 ) then
      mlocal = NUMROC(npair           , MB_3center, iprow_3center, first_row, nprow_3center)
      nlocal = NUMROC(nauxil_global_lr, NB_3center, ipcol_3center, first_col, npcol_3center)
      call DESCINIT(desc_eri3_lr, npair, nauxil_global_lr, MB_3center, NB_3center, first_row, first_col, &
                    cntxt_3center, MAX(1, mlocal), info)
    else
      mlocal = 0
      nlocal = 0
    end if
    call poorman%max(mlocal)
    call poorman%max(nlocal)
    call clean_allocate('LR 3-center integrals SCALAPACK', eri_3center_lr, mlocal, nlocal)
  end if


  !
  ! Loop over batches starts here
  !
  libint_calls = 0
  ipair_first = 0
  ipair_last  = 0
  do ibatch=1, eri3_nbatch
    mpair = CEILING( REAL(npair, dp) / REAL(eri3_nbatch, dp) )
    ipair_first = ipair_last + 1
    ipair_last  = MIN(ipair_first + mpair - 1, npair)
    ! Fix mpair in case the last batch is smaller than naively calculated
    mpair = ipair_last - ipair_first + 1
    if( eri3_nbatch > 1 ) then
      write(stdout, *) 'Batch:', ibatch, ' / ',eri3_nbatch
      write(stdout, *) 'Basis function pairs in this batch: ', mpair
    end if

    !
    ! First part: calls to LIBINT
    !
    call timer_eri_3center_ints%start()

    !
    ! Skip section for procs that do not participate to the distribution (ortho paral)
    if( cntxt_3center > 0 ) then

      !
      !  Allocate the temporary 3-center integral array
      !
      ! Set mlocal => mpair
      ! Set nlocal => auxil_basis%nbf
      mlocal = NUMROC(mpair          , MB_3center, iprow_3center, first_row, nprow_3center)
      nlocal = NUMROC(auxil_basis%nbf, NB_3center, ipcol_3center, first_col, npcol_3center)
      call DESCINIT(desc_3tmp, mpair, auxil_basis%nbf, MB_3center, NB_3center, first_row, first_col, &
                    cntxt_3center, MAX(1, mlocal), info)

      call clean_allocate('TMP 3-center integrals', eri_3center_tmp, mlocal, nlocal)

      !$OMP PARALLEL PRIVATE(ami, ni, do_shell, iglobal, am1, n1c, ng1, alpha1, coeff1, x01,  &
      !$OMP&                 kshell, lshell, amk, aml, nk, nl, am3, am4, n3c, n4c, ng3, ng4, alpha3, alpha4,  &
      !$OMP&                 coeff3, coeff4, x03, x04, shls, cint_info, &
      !$OMP&                 int_shell, integrals, klpair_global, ilocal, jlocal, factor)
      !$OMP DO REDUCTION(+:libint_calls)
      do ishell=1, auxil_basis%nshell

        ami = auxil_basis%shell(ishell)%am
        ni = number_basis_function_am( auxil_basis%gaussian_type , ami )

        ! Check if this shell is actually needed for the local matrix
        do_shell = .FALSE.
        do ibf=1, ni
          iglobal = auxil_basis%shell(ishell)%istart + ibf - 1
          do_shell = do_shell .OR. ( ipcol_3center == INDXG2P(iglobal, NB_3center, 0, first_col, npcol_3center) )
        end do

        if( .NOT. do_shell ) cycle

        am1 = ami
        n1c = number_basis_function_am( 'CART' ,  ami )
        ng1 = auxil_basis%shell(ishell)%ng
        allocate(alpha1(ng1))
        allocate(coeff1(ng1))
        alpha1(:) = auxil_basis%shell(ishell)%alpha(:)
        coeff1(:) = auxil_basis%shell(ishell)%coeff(:) * cart_to_pure_norm(0, agt)%matrix(1, 1)
        x01(:) = auxil_basis%shell(ishell)%x0(:)

        do klshellpair=1, nshellpair
          kshell = index_shellpair(1, klshellpair)
          lshell = index_shellpair(2, klshellpair)

          amk = basis%shell(kshell)%am
          aml = basis%shell(lshell)%am
          nk = number_basis_function_am( basis%gaussian_type , amk )
          nl = number_basis_function_am( basis%gaussian_type , aml )


          ! Check if this shell is actually needed for the local matrix
          do_shell = .FALSE.
          do lbf=1, nl
            do kbf=1, nk
              klpair_global = index_pair(basis%shell(kshell)%istart+kbf-1, basis%shell(lshell)%istart+lbf-1)

              ! Check if not present in the batch then skip it
              if( klpair_global < ipair_first .OR. klpair_global > ipair_last ) cycle

              ! Shift origin due to batches
              klpair_global = klpair_global - ipair_first + 1
              do_shell = do_shell .OR. ( iprow_3center == INDXG2P(klpair_global, MB_3center, 0, first_row, nprow_3center) )
            end do
          end do

          if( .NOT. do_shell ) cycle


          libint_calls = libint_calls + 1

          n3c = number_basis_function_am( 'CART' ,  amk )
          n4c = number_basis_function_am( 'CART' ,  aml )
          allocate(int_shell(n1c*n3c*n4c))

#if defined(HAVE_LIBCINT)
          shls(1) = lshell-1                              ! C convention starts with 0
          shls(2) = kshell-1                              ! C convention starts with 0
          shls(3) = basis%LIBCINT_offset + ishell-1  ! C convention starts with 0

          if( basis%gaussian_type == 'CART' ) then
            cint_info = cint3c2e_cart(int_shell, shls, basis%LIBCINT_atm, basis%LIBCINT_natm, &
                                     basis%LIBCINT_bas, basis%LIBCINT_nbas, basis%LIBCINT_env, LIBCINT_opt)
          else
            cint_info = cint3c2e_sph(int_shell, shls, basis%LIBCINT_atm, basis%LIBCINT_natm, &
                                    basis%LIBCINT_bas, basis%LIBCINT_nbas, basis%LIBCINT_env, LIBCINT_opt)
          end if
          call transform_libcint_to_molgw(auxil_basis%gaussian_type, ami, basis%gaussian_type, amk, aml, int_shell, integrals)

#else
          am3 = amk
          am4 = aml
          ng3 = basis%shell(kshell)%ng
          ng4 = basis%shell(lshell)%ng
          allocate(alpha3(ng3), alpha4(ng4))
          allocate(coeff3(ng3), coeff4(ng4))
          alpha3(:) = basis%shell(kshell)%alpha(:)
          alpha4(:) = basis%shell(lshell)%alpha(:)
          coeff3(:) = basis%shell(kshell)%coeff(:)
          coeff4(:) = basis%shell(lshell)%coeff(:)
          x03(:) = basis%shell(kshell)%x0(:)
          x04(:) = basis%shell(lshell)%x0(:)

          call libint_3center(am1, ng1, x01, alpha1, coeff1, &
                             am3, ng3, x03, alpha3, coeff3, &
                             am4, ng4, x04, alpha4, coeff4, &
                             rcut_libint, int_shell)

          deallocate(alpha3, alpha4)
          deallocate(coeff3, coeff4)
          call transform_libint_to_molgw(auxil_basis%gaussian_type, ami, basis%gaussian_type, amk, aml, int_shell, integrals)
#endif


          do lbf=1, nl
            do kbf=1, nk
              klpair_global = index_pair(basis%shell(kshell)%istart+kbf-1, basis%shell(lshell)%istart+lbf-1)
              ! Safe guard in case this shell goes beyond the range of the batch
              if( klpair_global < ipair_first .OR. klpair_global > ipair_last ) cycle

              ! By convention, eri_3center contains 1/2 (alpha beta | P ) when alpha = beta
              factor = MERGE( 0.5_dp, 1.0_dp, index_basis(1, klpair_global) == index_basis(2, klpair_global) )

              ! Shift origin due to batches
              klpair_global = klpair_global - ipair_first + 1
              if( iprow_3center /= INDXG2P(klpair_global, MB_3center, 0, first_row, nprow_3center) ) cycle
              ilocal = INDXG2L(klpair_global, MB_3center, 0, first_row, nprow_3center)


              do ibf=1, ni
                iglobal = auxil_basis%shell(ishell)%istart+ibf-1
                if( ipcol_3center /= INDXG2P(iglobal, NB_3center, 0, first_col, npcol_3center) ) cycle
                jlocal = INDXG2L(iglobal, NB_3center, 0, first_col, npcol_3center)

                eri_3center_tmp(ilocal, jlocal) = integrals(ibf, kbf, lbf) * factor

              end do
            end do
          end do


          deallocate(int_shell)
          deallocate(integrals)

        end do ! klshellpair
        deallocate(alpha1, coeff1)

      end do ! ishell
      !$OMP END DO
      !$OMP END PARALLEL

    end if


    call timer_eri_3center_ints%stop()

    !
    ! Second part: perform  \sum_Q (\alpha\beta|Q) (Q|P)^{-1/2}
    !
    call timer_eri_3center_matmul%start()

    if( cntxt_3center > 0 ) then
      if( .NOT. is_longrange ) then
#if defined(HAVE_SCALAPACK)
        call PDGEMM('N', 'N', mpair, nauxil_kept,auxil_basis%nbf, &
                   1.0_dp, eri_3center_tmp, 1, 1, desc_3tmp,      &
                          eri_2center_sqrtinv, 1, 1, desc_2center_sqrtinv,   &
                   0.0_dp, eri_3center    , ipair_first, 1, desc_eri3)
#else
        call DGEMM('N', 'N', mpair, nauxil_kept,auxil_basis%nbf, &
                  1.0_dp, eri_3center_tmp, mpair,   &
                         eri_2center_sqrtinv, auxil_basis%nbf,       &
                  0.0_dp, eri_3center(ipair_first, 1), npair)
#endif
      else
#if defined(HAVE_SCALAPACK)
        call PDGEMM('N', 'N', mpair, nauxil_kept,auxil_basis%nbf, &
                   1.0_dp, eri_3center_tmp, 1, 1, desc_3tmp,      &
                          eri_2center_sqrtinv_lr, 1, 1, desc_2center_sqrtinv_lr,   &
                   0.0_dp, eri_3center_lr , ipair_first, 1, desc_eri3_lr)
#else
        call DGEMM('N', 'N', mpair, nauxil_kept, auxil_basis%nbf,  &
                  1.0_dp, eri_3center_tmp, mpair,              &
                         eri_2center_sqrtinv_lr, auxil_basis%nbf,     &
                  0.0_dp, eri_3center_lr(ipair_first, 1), npair)
#endif
      end if
    end if

    call timer_eri_3center_matmul%stop()

    call clean_deallocate('TMP 3-center integrals', eri_3center_tmp)


    !
    ! Loop over batches ends here
    !
  end do


  write(stdout, '(1x,a,i20)')      'Number of calls to libint of this proc: ', libint_calls
  call world%sum(libint_calls)
  write(stdout, '(1x,a,7x,i20)')   'Total number of calls to libint: ', libint_calls
  write(stdout, '(1x,a,f8.2)')  'Redundant calls due to parallelization and batches (%): ', &
                                 ( REAL(libint_calls, dp) / ( REAL(nshellpair, dp) * REAL(auxil_basis%nshell, dp) ) &
                                                               - 1.0_dp ) * 100.0_dp


  if( .NOT. is_longrange ) then
    call clean_deallocate('2-center integrals', eri_2center)
    ! When requested (Kerker preconditioning), (P|1/r12|Q)^{-1/2} is released later by destroy_eri_2center
    if( .NOT. PRESENT(keep_sqrtinv) ) then
      call clean_deallocate('2-center integrals inverse square-root', eri_2center_sqrtinv)
    else if( .NOT. keep_sqrtinv ) then
      call clean_deallocate('2-center integrals inverse square-root', eri_2center_sqrtinv)
    end if
    if( cntxt_3center < 0 ) then
      eri_3center(:, :) = 0.0_dp
    end if
    call poorman%sum(eri_3center)
    write(stdout, '(/,1x,a,/)') 'All 3-center integrals have been calculated and stored'

  else
    call clean_deallocate('LR 2-center integrals', eri_2center_lr)
    call clean_deallocate('LR 2-center integrals inverse square-root', eri_2center_sqrtinv_lr)
    if( cntxt_3center < 0 ) then
      eri_3center_lr(:, :) = 0.0_dp
    end if
    call poorman%sum(eri_3center_lr)
    write(stdout, '(/,1x,a,/)') 'All LR 3-center integrals have been calculated and stored'

  end if



end subroutine calculate_eri_3center_scalapack


!=========================================================================
! Calculate the dense 3-center overlap integrals
!    (alpha beta | P) = \int phi_alpha(r) phi_beta(r) chi_P(r) dr
! where alpha, beta run over the orbital basis and P runs over the auxiliary basis.
subroutine calculate_overlap_3center(basis, auxil_basis, overlap_3center)
  type(basis_set), intent(in) :: basis
  type(basis_set), intent(in) :: auxil_basis
  real(dp), intent(out)       :: overlap_3center(:, :, :)
  !=====
  integer                     :: ishell, jshell, kshell
  integer                     :: li, lj, lk
  integer                     :: ni, nj, nk
  integer                     :: ibf1, ibf2, jbf1, jbf2, kbf1, kbf2
  integer                     :: iloc, jloc, kloc
  real(dp), allocatable        :: matrix(:, :, :)
  !=====
  ! variables used to call C
  integer(C_INT)               :: amI, amJ, amK
  integer(C_INT)               :: contrdepthI, contrdepthJ, contrdepthK
  real(C_DOUBLE)               :: xI(3), xJ(3), xK(3)
  real(C_DOUBLE), allocatable   :: alphaI(:), alphaJ(:), alphaK(:)
  real(C_DOUBLE), allocatable   :: cI(:), cJ(:), cK(:)
  real(C_DOUBLE), allocatable   :: array_cart(:)
  !=====

#if !defined(HAVE_LIBCINT)
  call die('calculate_overlap_3center: only implemented with LIBCINT')
#else

  write(stdout, '(/,1x,a)') 'Calculate the dense 3-center overlap integrals (alpha beta | P)'

  do kshell=1, auxil_basis%nshell
    lk   = auxil_basis%shell(kshell)%am
    nk   = number_basis_function_am(auxil_basis%gaussian_type, lk)
    kbf1 = auxil_basis%shell(kshell)%istart
    kbf2 = auxil_basis%shell(kshell)%iend
    call set_libint_shell(auxil_basis%shell(kshell), amK, contrdepthK, xK, alphaK, cK)

    do jshell=1, basis%nshell
      lj   = basis%shell(jshell)%am
      nj   = number_basis_function_am(basis%gaussian_type, lj)
      jbf1 = basis%shell(jshell)%istart
      jbf2 = basis%shell(jshell)%iend
      call set_libint_shell(basis%shell(jshell), amJ, contrdepthJ, xJ, alphaJ, cJ)

      do ishell=1, basis%nshell
        li   = basis%shell(ishell)%am
        ni   = number_basis_function_am(basis%gaussian_type, li)
        ibf1 = basis%shell(ishell)%istart
        ibf2 = basis%shell(ishell)%iend
        call set_libint_shell(basis%shell(ishell), amI, contrdepthI, xI, alphaI, cI)

        allocate(array_cart( number_basis_function_am('CART', li) &
                            * number_basis_function_am('CART', lj) &
                            * number_basis_function_am('CART', lk) ))

        ! Argument order chosen so that the fastest-varying shell in the output
        ! (the 3rd group) is lj, the middle one is li, the slowest is lk,
        ! matching the layout expected by transform_libint_to_molgw_3d below.
        call libcint_overlap_3center(amK, contrdepthK, xK, alphaK, cK, &
                                     amI, contrdepthI, xI, alphaI, cI, &
                                     amJ, contrdepthJ, xJ, alphaJ, cJ, &
                                     array_cart)

        call transform_libint_to_molgw(auxil_basis%gaussian_type, lk, basis%gaussian_type, li, lj, &
                                       array_cart, matrix)

        do jloc=1, nj
          do iloc=1, ni
            do kloc=1, nk
              overlap_3center(ibf1+iloc-1, jbf1+jloc-1, kbf1+kloc-1) = matrix(kloc, iloc, jloc)
            end do
          end do
        end do

        deallocate(array_cart, matrix)
        deallocate(alphaI, cI)
      end do
      deallocate(alphaJ, cJ)
    end do
    deallocate(alphaK, cK)
  end do

  write(stdout, '(1x,a,/)') 'All 3-center overlap integrals have been calculated'

#endif

end subroutine calculate_overlap_3center


!=========================================================================
subroutine calculate_eri_approximate_hartree(basis, x0_rho, coeff_rho, alpha_rho, vhrho)
  type(basis_set), intent(in) :: basis
  real(dp), intent(in)        :: x0_rho(3)
  real(dp), intent(in)        :: coeff_rho(:), alpha_rho(:)
  real(dp), intent(inout)     :: vhrho(:, :)
  !=====
  integer                      :: kshell, lshell
  integer                      :: klshellpair
  integer                      :: n3c, n4c
  integer                      :: nk, nl
  integer                      :: amk, aml
  integer                      :: ibf, jbf, kbf, lbf
  real(dp), allocatable         :: integrals(:, :, :)
  !=====
  ! variables used to call C
  integer(C_INT)               :: am1, am3, am4
  integer(C_INT)               :: ng1, ng3, ng4
  real(C_DOUBLE), allocatable   :: alpha1(:), alpha3(:), alpha4(:)
  real(C_DOUBLE)               :: x01(3), x03(3), x04(3)
  real(C_DOUBLE), allocatable   :: coeff1(:), coeff3(:), coeff4(:)
  real(C_DOUBLE), allocatable   :: int_shell(:)
  !=====


  vhrho(:, :) = 0.0_dp

  do klshellpair=1, nshellpair
    kshell = index_shellpair(1, klshellpair)
    lshell = index_shellpair(2, klshellpair)

    amk = basis%shell(kshell)%am
    aml = basis%shell(lshell)%am

    nk = number_basis_function_am( basis%gaussian_type , amk )
    nl = number_basis_function_am( basis%gaussian_type , aml )

    am1 = 0
    am3 = amk
    am4 = aml
    n3c = number_basis_function_am( 'CART' ,  amk )
    n4c = number_basis_function_am( 'CART' ,  aml )
    allocate( int_shell(n3c*n4c) )

    ng1 = SIZE(coeff_rho)
    ng3 = basis%shell(kshell)%ng
    ng4 = basis%shell(lshell)%ng
    allocate(alpha1(ng1), alpha3(ng3), alpha4(ng4))
    allocate(coeff1(ng1), coeff3(ng3), coeff4(ng4))
    alpha1(:) = alpha_rho(:)
    alpha3(:) = basis%shell(kshell)%alpha(:)
    alpha4(:) = basis%shell(lshell)%alpha(:)
    coeff1(:) = coeff_rho(:) / 2.0_dp**1.25_dp / pi**0.75_dp * alpha_rho(:)**1.5_dp * cart_to_pure_norm(0, PUREG)%matrix(1, 1)
    coeff3(:) = basis%shell(kshell)%coeff(:)
    coeff4(:) = basis%shell(lshell)%coeff(:)
    x01(:) = x0_rho(:)
    x03(:) = basis%shell(kshell)%x0(:)
    x04(:) = basis%shell(lshell)%x0(:)


#if defined(HAVE_LIBCINT)
    call libcint_3center(am1, ng1, x01, alpha1, coeff1, &
                        am3, ng3, x03, alpha3, coeff3, &
                        am4, ng4, x04, alpha4, coeff4, &
                        0.0_C_DOUBLE, int_shell)
#else
    call libint_3center(am1, ng1, x01, alpha1, coeff1, &
                       am3, ng3, x03, alpha3, coeff3, &
                       am4, ng4, x04, alpha4, coeff4, &
                       0.0_C_DOUBLE, int_shell)
#endif
    call transform_libint_to_molgw(basis%gaussian_type, 0, basis%gaussian_type, amk, aml, int_shell, integrals)


    do lbf=1, nl
      do kbf=1, nk
        ibf = basis%shell(kshell)%istart+kbf-1
        jbf = basis%shell(lshell)%istart+lbf-1
        if( kshell == lshell ) then ! To avoid double-counting
          vhrho(ibf, jbf) = integrals(1, kbf, lbf)
          vhrho(jbf, ibf) = integrals(1, kbf, lbf)
        else
          vhrho(ibf, jbf) = integrals(1, kbf, lbf)
          vhrho(jbf, ibf) = integrals(1, kbf, lbf)
        end if
      end do
    end do



    deallocate(integrals)
    deallocate(int_shell)
    deallocate(alpha1, alpha3, alpha4)
    deallocate(coeff1, coeff3, coeff4)

  end do


end subroutine calculate_eri_approximate_hartree


!=========================================================================
end module m_eri_calculate
