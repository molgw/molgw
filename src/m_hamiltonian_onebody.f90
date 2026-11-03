!=========================================================================
! This file is part of MOLGW.
! Authors: Fabien Bruneval, Ivan Maliyov
!
! This module contains
! the methods to evaluate the Kohn-Sham Hamiltonian
! with no distribution of the memory
!
!=========================================================================
#include "molgw.h"
#if !defined(NO_LIBINT)
#include<libint2/libint2_params.h>
#endif

module m_hamiltonian_onebody
  use m_definitions
  use m_timing
  use m_mpi
  use m_scalapack
  use m_warning
  use m_memory
  use m_cart_to_pure
  use m_inputparam, only: nspin, spin_fact, scalapack_block_min
  use m_basis_set
  use m_libint_tools
  use m_libcint_tools
  use m_io
  use m_atoms
  use m_dft_grid
  use m_ecp



  implicit none

contains


!=========================================================================
! Calculate ( \alpha | \beta )
!
subroutine setup_overlap_finite(basis, s_matrix)
  type(basis_set), intent(in) :: basis
  real(dp), intent(out)       :: s_matrix(:, :)
  !=====
  integer              :: ishell, jshell
  integer              :: ibf1, ibf2, jbf1, jbf2
  integer              :: ni, nj, ni_cart, nj_cart, li, lj
  character(len=100)   :: title
  real(dp), allocatable :: matrix(:, :)

  real(C_DOUBLE), allocatable :: array_cart(:)
  integer(C_INT)              :: amA, contrdepthA
  real(C_DOUBLE)              :: A(3)
  real(C_DOUBLE), allocatable :: alphaA(:)
  real(C_DOUBLE), allocatable :: cA(:)
  integer(C_INT)              :: amB, contrdepthB
  real(C_DOUBLE)              :: B(3)
  real(C_DOUBLE), allocatable :: alphaB(:)
  real(C_DOUBLE), allocatable :: cB(:)
  !=====
  integer :: i_cart, j_cart, ij
  integer :: ibf_cart, jbf_cart
#if defined(HAVE_LIBCINT)
  integer(C_INT) :: info
  integer(C_INT) :: shls(2)
#endif
  !=====

  if( TIMING_current_stage /= TIMING_POSTSCF ) call timer_overlap%start()
#if defined(HAVE_LIBCINT)
  write(stdout, '(/,a)') ' Setup overlap matrix S (LIBCINT)'
#elif defined(LIBINT2_SUPPORT_ONEBODY)
  write(stdout, '(/,a)') ' Setup overlap matrix S (LIBINT)'
#else
  write(stdout, '(/,a)') ' Setup overlap matrix S (internal)'
#endif

  do jshell=1, basis%nshell
    lj      = basis%shell(jshell)%am
    nj_cart = number_basis_function_am('CART', lj)
    nj      = number_basis_function_am(basis%gaussian_type, lj)
    jbf1    = basis%shell(jshell)%istart
    jbf2    = basis%shell(jshell)%iend

    call set_libint_shell(basis%shell(jshell), amB, contrdepthB, B, alphaB, cB)

    do ishell=jshell, basis%nshell
      li      = basis%shell(ishell)%am
      ni_cart = number_basis_function_am('CART', li)
      ni      = number_basis_function_am(basis%gaussian_type, li)
      ibf1    = basis%shell(ishell)%istart
      ibf2    = basis%shell(ishell)%iend

      call set_libint_shell(basis%shell(ishell), amA, contrdepthA, A, alphaA, cA)


      allocate(array_cart(ni_cart * nj_cart))  ! it may be too large for spherical gaussian

#if defined(HAVE_LIBCINT)

      shls(1) = jshell-1  ! C convention starts with 0
      shls(2) = ishell-1  ! C convention starts with 0

      if( basis%gaussian_type == 'CART' ) then
        info = cint1e_ovlp_cart(array_cart, shls, basis%LIBCINT_atm, basis%LIBCINT_natm, &
                                basis%LIBCINT_bas, basis%LIBCINT_nbas, basis%LIBCINT_env)
      else
        info = cint1e_ovlp_sph(array_cart, shls, basis%LIBCINT_atm, basis%LIBCINT_natm, &
                              basis%LIBCINT_bas, basis%LIBCINT_nbas, basis%LIBCINT_env)
      end if
      call transform_libcint_to_molgw(basis%gaussian_type, li, lj, array_cart, matrix)

#elif defined(LIBINT2_SUPPORT_ONEBODY)
      call libint_overlap(amA, contrdepthA, A, alphaA, cA, &
                          amB, contrdepthB, B, alphaB, cB, &
                          array_cart)

      call transform_libint_to_molgw(basis%gaussian_type, li, lj, array_cart, matrix)
#else
      ij = 0
      do i_cart=1, ni_cart
        do j_cart=1, nj_cart
          ij = ij + 1
          ibf_cart = basis%shell(ishell)%istart_cart + i_cart - 1
          jbf_cart = basis%shell(jshell)%istart_cart + j_cart - 1
          call overlap_basis_function(basis%bfc(ibf_cart), basis%bfc(jbf_cart), array_cart(ij))
        end do
      end do
      call transform_molgw_to_molgw(basis%gaussian_type, li, lj, array_cart, matrix)
#endif

      deallocate(alphaA, cA)

      s_matrix(ibf1:ibf2, jbf1:jbf2) = matrix(:, :)
      s_matrix(jbf1:jbf2, ibf1:ibf2) = TRANSPOSE(matrix(:, :))

      deallocate(array_cart, matrix)

    end do
    deallocate(alphaB, cB)
  end do

  title='=== Overlap matrix S ==='
  call dump_out_matrix(.FALSE., title, s_matrix)


  if( TIMING_current_stage /= TIMING_POSTSCF ) call timer_overlap%stop()


end subroutine setup_overlap_finite


!=========================================================================
! Calculate ( \alpha | \beta ) when \alpha and \beta belong to 2 different basis sets
!
subroutine setup_overlap_mixedbasis(basis1, basis2, s_matrix)
  type(basis_set), intent(in) :: basis1, basis2
  real(dp), intent(out)       :: s_matrix(basis1%nbf, basis2%nbf)
  !=====
  integer               :: ishell, jshell
  integer               :: ibf1, ibf2, jbf1, jbf2
  integer               :: ni, nj, ni_cart, nj_cart, li, lj
  real(dp), allocatable :: matrix(:, :)

  real(C_DOUBLE), allocatable :: array_cart(:)
  integer(C_INT)             :: amA, contrdepthA
  real(C_DOUBLE)             :: A(3)
  real(C_DOUBLE), allocatable :: alphaA(:)
  real(C_DOUBLE), allocatable :: cA(:)
  integer(C_INT)             :: amB, contrdepthB
  real(C_DOUBLE)             :: B(3)
  real(C_DOUBLE), allocatable :: alphaB(:)
  real(C_DOUBLE), allocatable :: cB(:)
  !=====
  integer :: i_cart, j_cart, ij
  integer :: ibf_cart, jbf_cart
  !=====

  if( TIMING_current_stage /= TIMING_POSTSCF ) call timer_overlap%start()
#if defined(HAVE_LIBCINT)
  write(stdout, '(/,a)') ' Setup mixed overlap matrix S (LIBCINT)'
#elif defined(LIBINT2_SUPPORT_ONEBODY)
  write(stdout, '(/,a)') ' Setup mixed overlap matrix S (LIBINT)'
#else
  write(stdout, '(/,a)') ' Setup mixed overlap matrix S (internal)'
#endif

  if( basis1%gaussian_type /= basis2%gaussian_type ) call die('setup_overlap_mixedbasis_libint: case not implemented')

  do jshell=1, basis2%nshell
    lj      = basis2%shell(jshell)%am
    nj_cart = number_basis_function_am('CART', lj)
    nj      = number_basis_function_am(basis2%gaussian_type, lj)
    jbf1    = basis2%shell(jshell)%istart
    jbf2    = basis2%shell(jshell)%iend

    call set_libint_shell(basis2%shell(jshell), amB, contrdepthB, B, alphaB, cB)

    do ishell=1, basis1%nshell
      li      = basis1%shell(ishell)%am
      ni_cart = number_basis_function_am('CART', li)
      ni      = number_basis_function_am(basis1%gaussian_type, li)
      ibf1    = basis1%shell(ishell)%istart
      ibf2    = basis1%shell(ishell)%iend

      call set_libint_shell(basis1%shell(ishell), amA, contrdepthA, A, alphaA, cA)


      allocate(array_cart(ni_cart * nj_cart))

#if defined(HAVE_LIBCINT)
      call libcint_overlap(basis1%gaussian_type,  &
                           amA, contrdepthA, A, alphaA, cA, &
                           amB, contrdepthB, B, alphaB, cB, &
                           array_cart)

      call transform_libcint_to_molgw(basis1%gaussian_type, li, lj, array_cart, matrix)

#elif defined(LIBINT2_SUPPORT_ONEBODY)
      call libint_overlap(amA, contrdepthA, A, alphaA, cA, &
                          amB, contrdepthB, B, alphaB, cB, &
                          array_cart)

      call transform_libint_to_molgw(basis1%gaussian_type, li, lj, array_cart, matrix)
#else
      ij = 0
      do i_cart=1, ni_cart
        do j_cart=1, nj_cart
          ij = ij + 1
          ibf_cart = basis1%shell(ishell)%istart_cart + i_cart - 1
          jbf_cart = basis2%shell(jshell)%istart_cart + j_cart - 1
          call overlap_basis_function(basis1%bfc(ibf_cart), basis2%bfc(jbf_cart), array_cart(ij))
        end do
      end do
      call transform_molgw_to_molgw(basis1%gaussian_type, li, lj, array_cart, matrix)
#endif

      deallocate(alphaA, cA)


      s_matrix(ibf1:ibf2, jbf1:jbf2) = matrix(:, :)

      deallocate(array_cart, matrix)

    end do
    deallocate(alphaB, cB)
  end do


  if( TIMING_current_stage /= TIMING_POSTSCF ) call timer_overlap%stop()


end subroutine setup_overlap_mixedbasis


!=========================================================================
subroutine recalc_overlap(basis_t, basis_p, s_matrix)
  type(basis_set), intent(in) :: basis_t, basis_p
  real(dp), intent(inout)       :: s_matrix(:, :)
  !=====
  integer              :: ibf1, ibf2, jbf1, jbf2
  character(len=100)   :: title
  real(dp), allocatable :: matrix_tp(:, :)
  !=====

  ! If there is no targer, all the basis functions are moving together
  ! and there is nothing to do
  if(basis_t%nshell==0) return

  ibf1    = basis_t%shell(1)%istart
  ibf2    = basis_t%shell(basis_t%nshell)%iend

  jbf1    = basis_p%shell(1)%istart + basis_t%nbf
  jbf2    = basis_p%shell(basis_p%nshell)%iend + basis_t%nbf

  allocate( matrix_tp(basis_t%nbf, basis_p%nbf) )

  call setup_overlap_mixedbasis(basis_t, basis_p, matrix_tp)

  s_matrix(ibf1:ibf2, jbf1:jbf2) = matrix_tp(:, :)
  s_matrix(jbf1:jbf2, ibf1:ibf2) = TRANSPOSE(matrix_tp(:, :))

  deallocate( matrix_tp )


  title='=== Overlap matrix S (Recalc) ==='
  call dump_out_matrix(.FALSE., title, s_matrix)


end subroutine recalc_overlap


!=========================================================================
! Calculate ( \nabla_{R_\alpha} \alpha | \beta )             <-> LIBINT integral
!                 = - ( \nabla_r \alpha | \beta )
!                 =   ( \alpha | \nabla_r \beta )            <-> LIBCINT integral
!
subroutine setup_overlap_grad(basis, s_matrix_grad)
  type(basis_set), intent(in) :: basis
  real(dp), intent(out)       :: s_matrix_grad(basis%nbf, basis%nbf, 3)
  !=====
  integer              :: ishell, jshell
  integer              :: ibf1, ibf2, jbf1, jbf2
  integer              :: ni, nj, ni_cart, nj_cart, li, lj
  character(len=100)   :: title
  real(dp), allocatable :: matrix(:, :)

  real(C_DOUBLE), allocatable        :: array_cart_gradx(:)
  real(C_DOUBLE), allocatable        :: array_cart_grady(:)
  real(C_DOUBLE), allocatable        :: array_cart_gradz(:)
  integer(C_INT)                    :: amA, contrdepthA
  real(C_DOUBLE)                    :: A(3)
  real(C_DOUBLE), allocatable        :: alphaA(:)
  real(C_DOUBLE), allocatable        :: cA(:)
  integer(C_INT)                    :: amB, contrdepthB
  real(C_DOUBLE)                    :: B(3)
  real(C_DOUBLE), allocatable        :: alphaB(:)
  real(C_DOUBLE), allocatable        :: cB(:)
#if defined(HAVE_LIBCINT)
  integer                           :: idir
  real(C_DOUBLE), allocatable        :: array_cart(:, :)
  integer(C_INT) :: info
  integer(C_INT) :: shls(2)
#endif
  !=====

  if( TIMING_current_stage /= TIMING_POSTSCF ) call timer_overlap%start()
#if defined(HAVE_LIBCINT)
  write(stdout, '(/,a)') ' Setup gradient overlap matrix S (LIBCINT)'
#elif (LIBINT2_DERIV_ONEBODY_ORDER > 0)
  write(stdout, '(/,a)') ' Setup gradient of the overlap matrix S (LIBINT)'
#else
  call die('setup_overlap_grad: overlap gradient not implemented without LIBINT or LIBCINT one-body gradient terms')
#endif

  do jshell=1, basis%nshell
    lj      = basis%shell(jshell)%am
    nj_cart = number_basis_function_am('CART', lj)
    nj      = number_basis_function_am(basis%gaussian_type, lj)
    jbf1    = basis%shell(jshell)%istart
    jbf2    = basis%shell(jshell)%iend

    call set_libint_shell(basis%shell(jshell), amB, contrdepthB, B, alphaB, cB)

    do ishell=1, basis%nshell
      li      = basis%shell(ishell)%am
      ni_cart = number_basis_function_am('CART', li)
      ni      = number_basis_function_am(basis%gaussian_type, li)
      ibf1    = basis%shell(ishell)%istart
      ibf2    = basis%shell(ishell)%iend



#if defined(HAVE_LIBCINT)
      allocate(array_cart(ni_cart*nj_cart, 3))
      shls(1) = jshell-1  ! C convention starts with 0
      shls(2) = ishell-1  ! C convention starts with 0

      info = cint1e_ipovlp_cart(array_cart, shls, basis%LIBCINT_atm, basis%LIBCINT_natm, &
                                basis%LIBCINT_bas, basis%LIBCINT_nbas, basis%LIBCINT_env)
      do idir=1, 3
        call transform_libint_to_molgw(basis%gaussian_type, li, lj, array_cart(:, idir), matrix)
        s_matrix_grad(ibf1:ibf2, jbf1:jbf2, idir) = matrix(:, :)
      end do
      deallocate(matrix)

      deallocate(array_cart)

#elif (LIBINT2_DERIV_ONEBODY_ORDER > 0)
      call set_libint_shell(basis%shell(ishell), amA, contrdepthA, A, alphaA, cA)

      allocate(array_cart_gradx(ni_cart*nj_cart))
      allocate(array_cart_grady(ni_cart*nj_cart))
      allocate(array_cart_gradz(ni_cart*nj_cart))
      call libint_overlap_grad(amA, contrdepthA, A, alphaA, cA, &
                               amB, contrdepthB, B, alphaB, cB, &
                               array_cart_gradx, array_cart_grady, array_cart_gradz)


      ! X
      call transform_libint_to_molgw(basis%gaussian_type, li, lj, array_cart_gradx, matrix)
      s_matrix_grad(ibf1:ibf2, jbf1:jbf2, 1) = matrix(:, :)
      ! Y
      call transform_libint_to_molgw(basis%gaussian_type, li, lj, array_cart_grady, matrix)
      s_matrix_grad(ibf1:ibf2, jbf1:jbf2, 2) = matrix(:, :)
      ! Z
      call transform_libint_to_molgw(basis%gaussian_type, li, lj, array_cart_gradz, matrix)
      s_matrix_grad(ibf1:ibf2, jbf1:jbf2, 3) = matrix(:, :)


      deallocate(array_cart_gradx)
      deallocate(array_cart_grady)
      deallocate(array_cart_gradz)
      deallocate(matrix)
      deallocate(alphaA, cA)
#endif

    end do
    deallocate(alphaB, cB)
  end do

  title='=== Overlap grad matrix X ==='
  call dump_out_matrix(.FALSE., title, s_matrix_grad(:, :, 1))
  title='=== Overlap grad matrix Y ==='
  call dump_out_matrix(.FALSE., title, s_matrix_grad(:, :, 2))
  title='=== Overlap grad matrix Z ==='
  call dump_out_matrix(.FALSE., title, s_matrix_grad(:, :, 3))

  if( TIMING_current_stage /= TIMING_POSTSCF ) call timer_overlap%stop()


end subroutine setup_overlap_grad


!=========================================================================
! Calculate ( \nabla_{R_A} \alpha | \nabla_{R_B} \beta )
!                 = ( \nabla_r \alpha | \nabla_r \beta )            <-> LIBCINT integral
!
subroutine setup_overlap_hessian(basis, s_matrix_hess)
  type(basis_set), intent(in) :: basis
  real(dp), intent(out)       :: s_matrix_hess(basis%nbf, basis%nbf, 3, 3)
  !=====
  integer              :: ishell, jshell
  integer              :: ibf1, ibf2, jbf1, jbf2
  integer              :: ni, nj, ni_cart, nj_cart, li, lj
  character(len=100)   :: title
  real(dp), allocatable :: matrix(:, :)
#if defined(HAVE_LIBCINT)
  integer                           :: idir, jdir
  real(C_DOUBLE), allocatable        :: array_cart(:, :, :)
  integer(C_INT) :: info
  integer(C_INT) :: shls(2)
#endif
  !=====

  if( TIMING_current_stage /= TIMING_POSTSCF ) call timer_overlap%start()
#if defined(HAVE_LIBCINT)
  write(stdout, '(/,a)') ' Setup hessian of the overlap matrix (LIBCINT)'
#else
  call die('setup_overlap_hess: overlap hessian not implemented without LIBCINT')
#endif

  do jshell=1, basis%nshell
    lj      = basis%shell(jshell)%am
    nj_cart = number_basis_function_am('CART', lj)
    nj      = number_basis_function_am(basis%gaussian_type, lj)
    jbf1    = basis%shell(jshell)%istart
    jbf2    = basis%shell(jshell)%iend

    do ishell=1, basis%nshell
      li      = basis%shell(ishell)%am
      ni_cart = number_basis_function_am('CART', li)
      ni      = number_basis_function_am(basis%gaussian_type, li)
      ibf1    = basis%shell(ishell)%istart
      ibf2    = basis%shell(ishell)%iend



#if defined(HAVE_LIBCINT)
      allocate(array_cart(ni_cart*nj_cart, 3, 3))
      shls(1) = jshell-1  ! C convention starts with 0
      shls(2) = ishell-1  ! C convention starts with 0
      info = cint1e_ipovlpip_cart(array_cart, shls, basis%LIBCINT_atm, basis%LIBCINT_natm, &
                                  basis%LIBCINT_bas, basis%LIBCINT_nbas, basis%LIBCINT_env)
      do idir=1, 3
        do jdir=1, 3
          call transform_libint_to_molgw(basis%gaussian_type, li, lj, array_cart(:, idir, jdir), matrix)
          s_matrix_hess(ibf1:ibf2, jbf1:jbf2, idir, jdir) = matrix(:, :)
        end do
      end do
      deallocate(matrix)

      deallocate(array_cart)
#endif

    end do
  end do

  title='=== Overlap hessian matrix YX ==='
  call dump_out_matrix(.FALSE., title, s_matrix_hess(:, :, 2, 1))
  title='=== Overlap hessian matrix XY ==='
  call dump_out_matrix(.FALSE., title, s_matrix_hess(:, :, 1, 2))
  title='=== Overlap hessian matrix XZ ==='
  call dump_out_matrix(.FALSE., title, s_matrix_hess(:, :, 1, 3))
  title='=== Overlap hessian matrix ZX ==='
  call dump_out_matrix(.FALSE., title, s_matrix_hess(:, :, 3, 1))
  title='=== Overlap hessian matrix YZ ==='
  call dump_out_matrix(.FALSE., title, s_matrix_hess(:, :, 2, 3))
  title='=== Overlap hessian matrix ZY ==='
  call dump_out_matrix(.FALSE., title, s_matrix_hess(:, :, 3, 2))
  title='=== Overlap hessian matrix XX ==='
  call dump_out_matrix(.FALSE., title, s_matrix_hess(:, :, 1, 1))
  title='=== Overlap hessian matrix YY ==='
  call dump_out_matrix(.FALSE., title, s_matrix_hess(:, :, 2, 2))
  title='=== Overlap hessian matrix ZZ ==='
  call dump_out_matrix(.FALSE., title, s_matrix_hess(:, :, 3, 3))

  if( TIMING_current_stage /= TIMING_POSTSCF ) call timer_overlap%stop()


end subroutine setup_overlap_hessian


!=========================================================================
subroutine recalc_overlap_grad(basis_t, basis_p, s_matrix_grad)
  type(basis_set), intent(in)   :: basis_t, basis_p
  real(dp), intent(out)         :: s_matrix_grad(:, :, :)
  !=====
  integer              :: ishell, jshell
  integer              :: ibf1, ibf2, jbf1, jbf2
  integer              :: ni, nj, ni_cart, nj_cart, li, lj
  character(len=100)   :: title
  real(dp), allocatable :: matrix_tp(:, :)

  real(C_DOUBLE), allocatable        :: array_cart_gradx(:)
  real(C_DOUBLE), allocatable        :: array_cart_grady(:)
  real(C_DOUBLE), allocatable        :: array_cart_gradz(:)
  integer(C_INT)                    :: amA, contrdepthA
  real(C_DOUBLE)                    :: A(3)
  real(C_DOUBLE), allocatable        :: alphaA(:)
  real(C_DOUBLE), allocatable        :: cA(:)
  integer(C_INT)                    :: amB, contrdepthB
  real(C_DOUBLE)                    :: B(3)
  real(C_DOUBLE), allocatable        :: alphaB(:)
  real(C_DOUBLE), allocatable        :: cB(:)
#if defined(HAVE_LIBCINT)
  integer                           :: idir
  real(C_DOUBLE), allocatable        :: array_cart(:, :)
  integer(C_INT) :: info
  integer(C_INT) :: shls(2)
#endif
  !=====

  !! We only need to calculate < grad P | T > here since we'll transpose
  !! S_grad to get D => only < T | grad P > needs recalc in D

  call timer_overlap_grad%start()
#if defined(HAVE_LIBCINT)
  write(stdout, '(/,1x,a)') 'Recalculate gradient of the overlap matrix S (LIBCINT)'
#elif (LIBINT2_DERIV_ONEBODY_ORDER > 0)
  write(stdout, '(/,1x,a)') 'Recalculate gradient of the overlap matrix S (LIBINT)'
#else
  call die('recalc_overlap_grad: missing LIBINT or LIBCINT one-body gradient terms')
#endif

  s_matrix_grad(:, :, :) = 0.0_dp

  do jshell = 1, basis_t%nshell
    lj      = basis_t%shell(jshell)%am
    nj_cart = number_basis_function_am('CART', lj)
    nj      = number_basis_function_am(basis_t%gaussian_type, lj)
    jbf1    = basis_t%shell(jshell)%istart
    jbf2    = basis_t%shell(jshell)%iend

    call set_libint_shell(basis_t%shell(jshell), amB, contrdepthB, B, alphaB, cB)

    do ishell = 1, basis_p%nshell
      li      = basis_p%shell(ishell)%am
      ni_cart = number_basis_function_am('CART', li)
      ni      = number_basis_function_am(basis_p%gaussian_type, li)
      ibf1    = basis_p%shell(ishell)%istart + basis_t%nbf
      ibf2    = basis_p%shell(ishell)%iend + basis_t%nbf

#if defined(HAVE_LIBCINT)
      allocate(array_cart(ni_cart*nj_cart, 3))
      shls(1) = jshell-1  ! C convention starts with 0
      shls(2) = ishell-1+basis_t%nshell  ! C convention starts with 0
      info = cint1e_ipovlp_cart(array_cart, shls, basis_t%LIBCINT_atm, basis_t%LIBCINT_natm, &
                                basis_t%LIBCINT_bas, basis_t%LIBCINT_nbas, basis_t%LIBCINT_env)
      do idir=1, 3
        call transform_libint_to_molgw(basis_t%gaussian_type, li, lj, array_cart(:, idir), matrix_tp)
        s_matrix_grad(ibf1:ibf2, jbf1:jbf2, idir) = matrix_tp(:, :)
      end do
      deallocate(matrix_tp)

      deallocate(array_cart)

#elif (LIBINT2_DERIV_ONEBODY_ORDER > 0)

      call set_libint_shell(basis_p%shell(ishell), amA, contrdepthA, A, alphaA, cA)

      allocate(array_cart_gradx(ni_cart*nj_cart))
      allocate(array_cart_grady(ni_cart*nj_cart))
      allocate(array_cart_gradz(ni_cart*nj_cart))
      call libint_overlap_grad(amA, contrdepthA, A, alphaA, cA, &
                               amB, contrdepthB, B, alphaB, cB, &
                               array_cart_gradx, array_cart_grady, array_cart_gradz)

      deallocate(alphaA, cA)

      ! X
      call transform_libint_to_molgw(basis_t%gaussian_type, li, lj, array_cart_gradx, matrix_tp)
      s_matrix_grad(ibf1:ibf2, jbf1:jbf2, 1) = matrix_tp(:, :)

      ! Y
      call transform_libint_to_molgw(basis_t%gaussian_type, li, lj, array_cart_grady, matrix_tp)
      s_matrix_grad(ibf1:ibf2, jbf1:jbf2, 2) = matrix_tp(:, :)

      ! Z
      call transform_libint_to_molgw(basis_t%gaussian_type, li, lj, array_cart_gradz, matrix_tp)
      s_matrix_grad(ibf1:ibf2, jbf1:jbf2, 3) = matrix_tp(:, :)


      deallocate(array_cart_gradx)
      deallocate(array_cart_grady)
      deallocate(array_cart_gradz)
      deallocate(matrix_tp)
#endif

    end do
    deallocate(alphaB, cB)
  end do

  title='=== Overlap grad matrix S_X ==='
  call dump_out_matrix(.FALSE., title, s_matrix_grad(:, :, 1))
  title='=== Overlap grad matrix S_Y ==='
  call dump_out_matrix(.FALSE., title, s_matrix_grad(:, :, 2))
  title='=== Overlap grad matrix S_Z ==='
  call dump_out_matrix(.FALSE., title, s_matrix_grad(:, :, 3))

  call timer_overlap_grad%stop()


end subroutine recalc_overlap_grad


!=========================================================================
! Calculate  ( \alpha | p**2 / 2 | \beta )
!
subroutine setup_kinetic_finite(basis, hamiltonian_kinetic, timing)
  type(basis_set), intent(in) :: basis
  real(dp), intent(out)       :: hamiltonian_kinetic(:, :)
  integer, intent(in), optional  :: timing
  !=====
  integer              :: ishell, jshell
  integer              :: ibf1, ibf2, jbf1, jbf2
  integer              :: ni, nj, ni_cart, nj_cart, li, lj
  character(len=100)   :: title
  real(dp), allocatable :: matrix(:, :)

  real(C_DOUBLE), allocatable :: array_cart(:)
  integer(C_INT)             :: amA, contrdepthA
  real(C_DOUBLE)             :: A(3)
  real(C_DOUBLE), allocatable :: alphaA(:)
  real(C_DOUBLE), allocatable :: cA(:)
  integer(C_INT)             :: amB, contrdepthB
  real(C_DOUBLE)             :: B(3)
  real(C_DOUBLE), allocatable :: alphaB(:)
  real(C_DOUBLE), allocatable :: cB(:)
  !=====
  integer :: i_cart, j_cart, ij
  integer :: ibf_cart, jbf_cart
#if defined(HAVE_LIBCINT)
  integer(C_INT) :: info
  integer(C_INT) :: shls(2)
#endif
  !=====

  if( TIMING_current_stage /= TIMING_POSTSCF ) call timer_hamiltonian_kin%start()
#if defined(HAVE_LIBCINT)
  write(stdout, '(/,a)') ' Setup kinetic part of the Hamiltonian (LIBCINT)'
#elif defined(LIBINT2_SUPPORT_ONEBODY)
  write(stdout, '(/,a)') ' Setup kinetic part of the Hamiltonian (LIBINT)'
#else
  write(stdout, '(/,a)') ' Setup kinetic part of the Hamiltonian (internal)'
#endif

  do jshell=1, basis%nshell
    lj      = basis%shell(jshell)%am
    nj_cart = number_basis_function_am('CART', lj)
    nj      = number_basis_function_am(basis%gaussian_type, lj)
    jbf1    = basis%shell(jshell)%istart
    jbf2    = basis%shell(jshell)%iend

    call set_libint_shell(basis%shell(jshell), amB, contrdepthB, B, alphaB, cB)

    do ishell=jshell, basis%nshell
      li      = basis%shell(ishell)%am
      ni_cart = number_basis_function_am('CART', li)
      ni      = number_basis_function_am(basis%gaussian_type, li)
      ibf1    = basis%shell(ishell)%istart
      ibf2    = basis%shell(ishell)%iend

      call set_libint_shell(basis%shell(ishell), amA, contrdepthA, A, alphaA, cA)


      allocate(array_cart(ni_cart * nj_cart))


#if defined(HAVE_LIBCINT)
      shls(1) = jshell-1  ! C convention starts with 0
      shls(2) = ishell-1  ! C convention starts with 0
      info = cint1e_kin_cart(array_cart, shls, basis%LIBCINT_atm, basis%LIBCINT_natm, &
                             basis%LIBCINT_bas, basis%LIBCINT_nbas, basis%LIBCINT_env)

      call transform_libint_to_molgw(basis%gaussian_type, li, lj, array_cart, matrix)

#elif defined(LIBINT2_SUPPORT_ONEBODY)
      call libint_kinetic(amA, contrdepthA, A, alphaA, cA, &
                          amB, contrdepthB, B, alphaB, cB, &
                          array_cart)
      call transform_libint_to_molgw(basis%gaussian_type, li, lj, array_cart, matrix)
#else
      ij = 0
      do i_cart=1, ni_cart
        do j_cart=1, nj_cart
          ij = ij + 1
          ibf_cart = basis%shell(ishell)%istart_cart + i_cart - 1
          jbf_cart = basis%shell(jshell)%istart_cart + j_cart - 1
          call kinetic_basis_function(basis%bfc(ibf_cart), basis%bfc(jbf_cart), array_cart(ij))
        end do
      end do
      call transform_molgw_to_molgw(basis%gaussian_type, li, lj, array_cart, matrix)
#endif
      deallocate(alphaA, cA)


      hamiltonian_kinetic(ibf1:ibf2, jbf1:jbf2) = matrix(:, :)
      hamiltonian_kinetic(jbf1:jbf2, ibf1:ibf2) = TRANSPOSE(matrix(:, :))


      deallocate(array_cart, matrix)

    end do
    deallocate(alphaB, cB)
  end do

  title='===  Kinetic energy contribution ==='
  call dump_out_matrix(.FALSE., title, hamiltonian_kinetic)

  if( TIMING_current_stage /= TIMING_POSTSCF ) call timer_hamiltonian_kin%stop()

end subroutine setup_kinetic_finite


!=========================================================================
subroutine recalc_kinetic(basis_t, basis_p, hamiltonian_kinetic)

  type(basis_set), intent(in) :: basis_t, basis_p
  real(dp), intent(inout)     :: hamiltonian_kinetic(:, :)
  !=====
  integer              :: ishell, jshell
  integer              :: ibf1, ibf2, jbf1, jbf2
  integer              :: ni, nj, ni_cart, nj_cart, li, lj
  character(len=100)   :: title
  real(dp), allocatable :: matrix_tp(:, :)

  real(C_DOUBLE), allocatable :: array_cart(:)
  integer(C_INT)             :: amA, contrdepthA
  real(C_DOUBLE)             :: A(3)
  real(C_DOUBLE), allocatable :: alphaA(:)
  real(C_DOUBLE), allocatable :: cA(:)
  integer(C_INT)             :: amB, contrdepthB
  real(C_DOUBLE)             :: B(3)
  real(C_DOUBLE), allocatable :: alphaB(:)
  real(C_DOUBLE), allocatable :: cB(:)
  !=====
  integer :: i_cart, j_cart, ij
  integer :: ibf_cart, jbf_cart
  !=====

  if( TIMING_current_stage == TIMING_POSTSCF ) then
    call timer_tddft_kin%start()
  else
    call timer_hamiltonian_kin%start()
  end if
#if defined(HAVE_LIBCINT)
  write(stdout, '(/,1x,a)') 'Recalculate kinetic part of the Hamiltonian (LIBCINT)'
#elif defined(LIBINT2_SUPPORT_ONEBODY)
  write(stdout, '(/,1x,a)') 'Recalculate kinetic part of the Hamiltonian (LIBINT)'
#else
  write(stdout, '(/,1x,a)') 'Recalculate kinetic part of the Hamiltonian (internal)'
#endif


  do jshell=1, basis_p%nshell
    lj      = basis_p%shell(jshell)%am
    nj_cart = number_basis_function_am('CART', lj)
    nj      = number_basis_function_am(basis_p%gaussian_type, lj)
    jbf1    = basis_p%shell(jshell)%istart + basis_t%nbf
    jbf2    = basis_p%shell(jshell)%iend + basis_t%nbf

    call set_libint_shell(basis_p%shell(jshell), amB, contrdepthB, B, alphaB, cB)

    do ishell=1, basis_t%nshell
      li      = basis_t%shell(ishell)%am
      ni_cart = number_basis_function_am('CART', li)
      ni      = number_basis_function_am(basis_t%gaussian_type, li)
      ibf1    = basis_t%shell(ishell)%istart
      ibf2    = basis_t%shell(ishell)%iend

      call set_libint_shell(basis_t%shell(ishell), amA, contrdepthA, A, alphaA, cA)


      allocate(array_cart(ni_cart*nj_cart))
#if defined(HAVE_LIBCINT)
      call libcint_kinetic(amA, contrdepthA, A, alphaA, cA, &
                         amB, contrdepthB, B, alphaB, cB, &
                         array_cart)
      call transform_libint_to_molgw(basis_t%gaussian_type, li, lj, array_cart, matrix_tp)

#elif defined(LIBINT2_SUPPORT_ONEBODY)
      call libint_kinetic(amA, contrdepthA, A, alphaA, cA, &
                          amB, contrdepthB, B, alphaB, cB, &
                          array_cart)
      call transform_libint_to_molgw(basis_t%gaussian_type, li, lj, array_cart, matrix_tp)
#else
      ij = 0
      do i_cart=1, ni_cart
        do j_cart=1, nj_cart
          ij = ij + 1
          ibf_cart = basis_t%shell(ishell)%istart_cart + i_cart - 1
          jbf_cart = basis_p%shell(jshell)%istart_cart + j_cart - 1 + basis_t%nbf_cart
          call kinetic_basis_function(basis_t%bfc(ibf_cart), basis_p%bfc(jbf_cart), array_cart(ij))
        end do
      end do
      call transform_molgw_to_molgw(basis_t%gaussian_type, li, lj, array_cart, matrix_tp)
#endif
      deallocate(alphaA, cA)



      hamiltonian_kinetic(ibf1:ibf2, jbf1:jbf2) = matrix_tp(:, :)
      hamiltonian_kinetic(jbf1:jbf2, ibf1:ibf2) = TRANSPOSE(matrix_tp(:, :))


      deallocate(array_cart, matrix_tp)

    end do
    deallocate(alphaB, cB)
  end do

  title='===  Kinetic energy contribution (Recalc) ==='
  call dump_out_matrix(.FALSE., title, hamiltonian_kinetic)

  if( TIMING_current_stage == TIMING_POSTSCF ) then
    call timer_tddft_kin%stop()
  else
    call timer_hamiltonian_kin%stop()
  end if

end subroutine recalc_kinetic


!=========================================================================
! calculate  ( \nabla_{R_\alpha} \alpha | p**2 /2 | \beta)
subroutine setup_kinetic_grad(basis, hamiltonian_kinetic_grad)
  type(basis_set), intent(in) :: basis
  real(dp), intent(out)       :: hamiltonian_kinetic_grad(basis%nbf, basis%nbf, 3)
  !=====
  integer              :: ishell, jshell
  integer              :: ibf1, ibf2, jbf1, jbf2
  integer              :: ni, nj, ni_cart, nj_cart, li, lj
  character(len=100)   :: title
  real(dp), allocatable :: matrix(:, :)

  real(C_DOUBLE), allocatable        :: array_cart_gradx(:)
  real(C_DOUBLE), allocatable        :: array_cart_grady(:)
  real(C_DOUBLE), allocatable        :: array_cart_gradz(:)
  integer(C_INT)                    :: amA, contrdepthA
  real(C_DOUBLE)                    :: A(3)
  real(C_DOUBLE), allocatable        :: alphaA(:)
  real(C_DOUBLE), allocatable        :: cA(:)
  integer(C_INT)                    :: amB, contrdepthB
  real(C_DOUBLE)                    :: B(3)
  real(C_DOUBLE), allocatable        :: alphaB(:)
  real(C_DOUBLE), allocatable        :: cB(:)
#if defined(HAVE_LIBCINT)
  integer        :: idir
  integer(C_INT) :: info
  integer(C_INT) :: shls(2)
  real(C_DOUBLE), allocatable        :: array_cart(:, :)
#endif
  !=====

  call timer_grad_kin%start()
#if defined(HAVE_LIBCINT)
  write(stdout, '(/,a)') ' Setup gradient of the kinetic part of the Hamiltonian (LIBCINT)'
#elif (LIBINT2_DERIV_ONEBODY_ORDER > 0)
  write(stdout, '(/,a)') ' Setup gradient of the kinetic part of the Hamiltonian (LIBINT)'
#else
  call die('setup_kinetic_grad: kinetic gradient not implemented without LIBINT or LIBCINT one-body gradient terms')
#endif

  do jshell=1, basis%nshell
    lj      = basis%shell(jshell)%am
    nj_cart = number_basis_function_am('CART', lj)
    nj      = number_basis_function_am(basis%gaussian_type, lj)
    jbf1    = basis%shell(jshell)%istart
    jbf2    = basis%shell(jshell)%iend

    call set_libint_shell(basis%shell(jshell), amB, contrdepthB, B, alphaB, cB)

    do ishell=1, basis%nshell
      li      = basis%shell(ishell)%am
      ni_cart = number_basis_function_am('CART', li)
      ni      = number_basis_function_am(basis%gaussian_type, li)
      ibf1    = basis%shell(ishell)%istart
      ibf2    = basis%shell(ishell)%iend

      call set_libint_shell(basis%shell(ishell), amA, contrdepthA, A, alphaA, cA)


      allocate(array_cart_gradx(ni_cart*nj_cart))
      allocate(array_cart_grady(ni_cart*nj_cart))
      allocate(array_cart_gradz(ni_cart*nj_cart))

#if defined(HAVE_LIBCINT)
      allocate(array_cart(ni_cart*nj_cart, 3))
      shls(1) = jshell-1  ! C convention starts with 0
      shls(2) = ishell-1  ! C convention starts with 0

      ! returns
      ! < \nabla_r \phi_\beta | p**2 / 2 | \phi_\alpha >
      info = cint1e_ipkin_cart(array_cart, shls, basis%LIBCINT_atm, basis%LIBCINT_natm, &
                               basis%LIBCINT_bas, basis%LIBCINT_nbas, basis%LIBCINT_env)
      do idir=1, 3
        call transform_libint_to_molgw(basis%gaussian_type, li, lj, array_cart(:, idir), matrix)
        hamiltonian_kinetic_grad(ibf1:ibf2, jbf1:jbf2, idir) = matrix(:, :)
      end do

      deallocate(array_cart)

#elif LIBINT2_DERIV_ONEBODY_ORDER > 0
      call libint_kinetic_grad(amA, contrdepthA, A, alphaA, cA, &
                               amB, contrdepthB, B, alphaB, cB, &
                               array_cart_gradx, array_cart_grady, array_cart_gradz)

      ! X
      call transform_libint_to_molgw(basis%gaussian_type, li, lj, array_cart_gradx, matrix)
      hamiltonian_kinetic_grad(ibf1:ibf2, jbf1:jbf2, 1) = matrix(:, :)

      ! Y
      call transform_libint_to_molgw(basis%gaussian_type, li, lj, array_cart_grady, matrix)
      hamiltonian_kinetic_grad(ibf1:ibf2, jbf1:jbf2, 2) = matrix(:, :)

      ! Z
      call transform_libint_to_molgw(basis%gaussian_type, li, lj, array_cart_gradz, matrix)
      hamiltonian_kinetic_grad(ibf1:ibf2, jbf1:jbf2, 3) = matrix(:, :)
#else
      call die('kinetic operator gradient not implemented without LIBINT one-body terms or LIBCINT')
#endif
      deallocate(alphaA, cA)
      deallocate(array_cart_gradx)
      deallocate(array_cart_grady)
      deallocate(array_cart_gradz)
      deallocate(matrix)

    end do
    deallocate(alphaB, cB)
  end do

  title='===  Kinetic energy contribution (LIBINT) X ==='
  call dump_out_matrix(.FALSE., title, hamiltonian_kinetic_grad(:, :, 1))
  title='===  Kinetic energy contribution (LIBINT) Y ==='
  call dump_out_matrix(.FALSE., title, hamiltonian_kinetic_grad(:, :, 2))
  title='===  Kinetic energy contribution (LIBINT) Z ==='
  call dump_out_matrix(.FALSE., title, hamiltonian_kinetic_grad(:, :, 3))

  call timer_grad_kin%stop()

end subroutine setup_kinetic_grad


!=========================================================================
! Calculate \sum_C ( \alpha | -Z_C / |r - R_C| | \beta )
!
subroutine setup_nucleus(basis, hamiltonian_nucleus, atom_list)
  type(basis_set), intent(in)  :: basis
  real(dp), intent(out)        :: hamiltonian_nucleus(basis%nbf, basis%nbf)
  integer, intent(in), optional :: atom_list(:)
  !=====
  integer              :: ishell, jshell
  integer              :: ibf1, ibf2, jbf1, jbf2
  integer              :: ni, nj, ni_cart, nj_cart, li, lj
  integer              :: icenter
  real(dp), allocatable :: matrix(:, :)
  real(C_DOUBLE), allocatable        :: array_cart(:)
  real(C_DOUBLE), allocatable        :: array_cart_C(:)
  integer(C_INT)                    :: amA, contrdepthA
  real(C_DOUBLE)                    :: A(3)
  real(C_DOUBLE), allocatable        :: alphaA(:)
  real(C_DOUBLE), allocatable        :: cA(:)
  integer(C_INT)                    :: amB, contrdepthB
  real(C_DOUBLE)                    :: B(3)
  real(C_DOUBLE), allocatable        :: alphaB(:)
  real(C_DOUBLE), allocatable        :: cB(:)
  real(C_DOUBLE)                    :: C(3)
  integer  :: i_cart, j_cart, ij
  integer  :: ibf_cart, jbf_cart
  real(dp) :: nucleus
  integer(C_INT) :: info
  integer(C_INT) :: shls(2)
  real(C_DOUBLE), allocatable :: env_local(:)
  !=====

  if( TIMING_current_stage == TIMING_POSTSCF ) then
    call timer_tddft_hamiltonian_nuc%start()
  else
    call timer_hamiltonian_nuc%start()
  end if

#if defined(HAVE_LIBCINT)
  write(stdout, '(/,a)') ' Setup nucleus-electron part of the Hamiltonian (LIBCINT)'
#elif defined(LIBINT2_SUPPORT_ONEBODY)
  write(stdout, '(/,a)') ' Setup nucleus-electron part of the Hamiltonian (LIBINT)'
#else
  write(stdout, '(/,a)') ' Setup nucleus-electron part of the Hamiltonian (internal)'
#endif

  if( PRESENT(atom_list) ) then
    write(stdout, '(1x,a,i5,a)') 'Only calculate the contribution from ', SIZE(atom_list), ' nucleus/nuclei'
  end if

  hamiltonian_nucleus(:, :) = 0.0_dp

  do jshell=1, basis%nshell
    lj      = basis%shell(jshell)%am
    nj_cart = number_basis_function_am('CART', lj)
    nj      = number_basis_function_am(basis%gaussian_type, lj)
    jbf1    = basis%shell(jshell)%istart
    jbf2    = basis%shell(jshell)%iend

    if( MODULO(jshell-1, world%nproc) /= world%rank ) cycle

    call set_libint_shell(basis%shell(jshell), amB, contrdepthB, B, alphaB, cB)

    !$OMP PARALLEL PRIVATE(li, ni_cart, ni, ibf1, ibf2, amA, contrdepthA, A, alphaA, cA, array_cart, array_cart_C, C, matrix, &
    !$OMP&                 ij, ibf_cart, jbf_cart, info, shls, env_local, nucleus)

#if defined(HAVE_LIBCINT)
    allocate(env_local, SOURCE=basis%LIBCINT_env)
#endif

    !$OMP DO
    do ishell=jshell, basis%nshell
      li      = basis%shell(ishell)%am
      ni_cart = number_basis_function_am('CART', li)
      ni      = number_basis_function_am(basis%gaussian_type, li)
      ibf1    = basis%shell(ishell)%istart
      ibf2    = basis%shell(ishell)%iend

      call set_libint_shell(basis%shell(ishell), amA, contrdepthA, A, alphaA, cA)


      allocate(array_cart(ni_cart*nj_cart))
      allocate(array_cart_C(ni_cart*nj_cart))
      array_cart(:) = 0.0_dp

      do icenter=1, ncenter_nuclei
        ! Skip the contribution if icenter is not contained in the list
        if( PRESENT(atom_list) ) then
          if( ALL(atom_list(:) /= icenter ) ) cycle
        end if

        C(:) = xatom(:, icenter)
#if defined(HAVE_LIBCINT)
        call set_rinv_origin_libcint(xatom(:, icenter), env_local)
        shls(1) = jshell-1  ! C convention starts with 0
        shls(2) = ishell-1  ! C convention starts with 0
        info = cint1e_rinv_cart(array_cart_C, shls, basis%LIBCINT_atm, basis%LIBCINT_natm, &
                                basis%LIBCINT_bas, basis%LIBCINT_nbas, env_local)

        array_cart(:) = array_cart(:) - zvalence(icenter) * array_cart_C(:)

#elif defined(LIBINT2_SUPPORT_ONEBODY)
        call libint_elecpot(amA, contrdepthA, A, alphaA, cA, &
                            amB, contrdepthB, B, alphaB, cB, &
                            C, array_cart_C)

        array_cart(:) = array_cart(:) - zvalence(icenter) * array_cart_C(:)
#else
        ij = 0
        do i_cart=1, ni_cart
          do j_cart=1, nj_cart
            ij = ij + 1
            ibf_cart = basis%shell(ishell)%istart_cart + i_cart - 1
            jbf_cart = basis%shell(jshell)%istart_cart + j_cart - 1
            call nucleus_basis_function(basis%bfc(ibf_cart), basis%bfc(jbf_cart), zvalence(icenter), xatom(:, icenter), nucleus)
            array_cart(ij) = array_cart(ij) + nucleus
          end do
        end do
#endif

      end do
      deallocate(alphaA, cA)

#if defined(LIBINT2_SUPPORT_ONEBODY) || defined(HAVE_LIBCINT)
      call transform_libint_to_molgw(basis%gaussian_type, li, lj, array_cart, matrix)
#else
      call transform_molgw_to_molgw(basis%gaussian_type, li, lj, array_cart, matrix)
#endif

      hamiltonian_nucleus(ibf1:ibf2, jbf1:jbf2) = matrix(:, :)
      hamiltonian_nucleus(jbf1:jbf2, ibf1:ibf2) = TRANSPOSE(matrix(:, :))


      deallocate(array_cart, array_cart_C, matrix)

    end do
    !$OMP END DO
    if( ALLOCATED(env_local) ) deallocate(env_local)
    !$OMP END PARALLEL
    deallocate(alphaB, cB)
  end do

  !
  ! Reduce operation
  call world%sum(hamiltonian_nucleus)

  call dump_out_matrix(.FALSE., '===  Nucleus potential contribution ===', hamiltonian_nucleus)

  if( TIMING_current_stage == TIMING_POSTSCF ) then
    call timer_tddft_hamiltonian_nuc%stop()
  else
    call timer_hamiltonian_nuc%stop()
  end if

end subroutine setup_nucleus


!================================================================================
! Calculate  1/2 ( \alpha | w**2 r**2 | \beta ) and add it to hamiltonian_nucleus
!
subroutine setup_para_conf(basis, hamiltonian_nucleus)
  type(basis_set), intent(in)  :: basis
  real(dp), intent(inout)      :: hamiltonian_nucleus(basis%nbf, basis%nbf)
  !=====
  real(dp), allocatable        :: quad_ao(:, :, :, :)
  !=====


#if defined(HAVE_LIBCINT)
  write(stdout, '(/,a)') ' Adding a parabolic confinement to the nucleus-electron part of the Hamiltonian (LIBCINT)'
#elif defined(LIBINT2_SUPPORT_ONEBODY)
  write(stdout, '(/,a)') ' Adding a parabolic confinement to the nucleus-electron part of the Hamiltonian (LIBINT)'
#else
  write(stdout, '(/,a)') ' Adding a parabolic confinement to the nucleus-electron part of the Hamiltonian (internal)'
#endif

  if(TRIM(harmonium)=='yes') then

     write(stdout, '(/,a)') ' Replacing the -Z/r potential by 1/2 w**2 r**2 (i.e. Harmonium atom)'
     hamiltonian_nucleus(:, :) = 0.0e0

  end if

  call setup_quadrupole_ao(basis, quad_ao)

  hamiltonian_nucleus(:, :) = hamiltonian_nucleus(:, :)         &
     & + 0.5e0*(rwconfinement*rwconfinement)*quad_ao(:, :, 1, 1) &
     & + 0.5e0*(rwconfinement*rwconfinement)*quad_ao(:, :, 2, 2) &
     & + 0.5e0*(rwconfinement*rwconfinement)*quad_ao(:, :, 3, 3)

  deallocate(quad_ao)

  !
  ! Reduce operation
  call world%sum(hamiltonian_nucleus)

  call dump_out_matrix(.FALSE., '===  Parabolic confinement contribution ===', hamiltonian_nucleus)


end subroutine setup_para_conf


!=========================================================================
subroutine recalc_nucleus(basis_t, basis_p, hamiltonian_nucleus)
  use m_atoms
  type(basis_set), intent(in)  :: basis_t, basis_p
  real(dp), intent(inout)        :: hamiltonian_nucleus(:, :)
  !=====
  integer              :: ishell, jshell
  integer              :: ibf1, ibf2, jbf1, jbf2
  integer              :: ni, nj, ni_cart, nj_cart, li, lj
  integer              :: iatom
  real(dp), allocatable :: matrix(:, :)
  real(C_DOUBLE), allocatable        :: array_cart(:)
  real(C_DOUBLE), allocatable        :: array_cart_C(:)
  integer(C_INT)                    :: amA, contrdepthA
  real(C_DOUBLE)                    :: A(3)
  real(C_DOUBLE), allocatable        :: alphaA(:)
  real(C_DOUBLE), allocatable        :: cA(:)
  integer(C_INT)                    :: amB, contrdepthB
  real(C_DOUBLE)                    :: B(3)
  real(C_DOUBLE), allocatable        :: alphaB(:)
  real(C_DOUBLE), allocatable        :: cB(:)
  real(C_DOUBLE)                    :: C(3)
  integer  :: i_cart, j_cart, ij
  integer  :: ibf_cart, jbf_cart
  real(dp) :: nucleus
  !=====

  call timer_tddft_hamiltonian_nuc%start()

#if defined(HAVE_LIBCINT)
  write(stdout, '(/,1x,a)') 'Recalculate nucleus-electron part of the Hamiltonian (LIBCINT)'
#elif defined(LIBINT2_SUPPORT_ONEBODY)
  write(stdout, '(/,1x,a)') 'Recalculate nucleus-electron part of the Hamiltonian (LIBINT)'
#else
  write(stdout, '(/,1x,a)') 'Recalculate nucleus-electron part of the Hamiltonian (internal)'
#endif

  hamiltonian_nucleus( :, basis_t%nbf+1: ) = 0.0_dp ! coin haut droit
  hamiltonian_nucleus( basis_t%nbf+1:, 1:basis_t%nbf ) = 0.0_dp ! coin bas gauche

  do jshell = 1, basis_p%nshell
    lj      = basis_p%shell(jshell)%am
    nj_cart = number_basis_function_am('CART', lj)
    nj      = number_basis_function_am(basis_p%gaussian_type, lj)
    jbf1    = basis_p%shell(jshell)%istart + basis_t%nbf
    jbf2    = basis_p%shell(jshell)%iend + basis_t%nbf

    if( MODULO(jshell-1, world%nproc) /= world%rank ) cycle

    call set_libint_shell(basis_p%shell(jshell), amB, contrdepthB, B, alphaB, cB)

    !$OMP PARALLEL PRIVATE(li, ni_cart, ni, ibf1, ibf2, amA, contrdepthA, A, alphaA, cA, array_cart, array_cart_C, C, matrix, &
    !$OMP&                 ij, ibf_cart, jbf_cart, nucleus)
    !$OMP DO

    !! The first loop calculates <T|1/R_T|P>
    do ishell = 1, basis_t%nshell
      li      = basis_t%shell(ishell)%am
      ni_cart = number_basis_function_am('CART', li)
      ni      = number_basis_function_am(basis_t%gaussian_type, li)
      ibf1    = basis_t%shell(ishell)%istart
      ibf2    = basis_t%shell(ishell)%iend

      call set_libint_shell(basis_t%shell(ishell), amA, contrdepthA, A, alphaA, cA)


      allocate(array_cart(ni_cart*nj_cart))
      allocate(array_cart_C(ni_cart*nj_cart))
      array_cart(:) = 0.0_dp

      do iatom = 1, natom
        ! Skip the contribution if iatom is projectile
        C(:) = xatom(:, iatom)

#if defined(HAVE_LIBCINT)
        call libcint_elecpot(amA, contrdepthA, A, alphaA, cA, &
                             amB, contrdepthB, B, alphaB, cB, &
                             C, array_cart_C)
        array_cart(:) = array_cart(:) - zvalence(iatom) * array_cart_C(:)
#elif defined(LIBINT2_SUPPORT_ONEBODY)
        call libint_elecpot(amA, contrdepthA, A, alphaA, cA, &
                            amB, contrdepthB, B, alphaB, cB, &
                            C, array_cart_C)
        array_cart(:) = array_cart(:) - zvalence(iatom) * array_cart_C(:)
#else
        ij = 0
        do i_cart=1, ni_cart
          do j_cart=1, nj_cart
            ij = ij + 1
            ibf_cart = basis_t%shell(ishell)%istart_cart + i_cart - 1
            jbf_cart = basis_p%shell(jshell)%istart_cart + j_cart - 1 + basis_t%nbf_cart
            call nucleus_basis_function(basis_t%bfc(ibf_cart), basis_p%bfc(jbf_cart), zvalence(iatom), xatom(:, iatom), nucleus)
            array_cart(ij) = array_cart(ij) + nucleus
          end do
        end do
#endif

      end do
      deallocate(alphaA, cA)

#if defined(LIBINT2_SUPPORT_ONEBODY) || defined(HAVE_LIBCINT)
      call transform_libint_to_molgw(basis_t%gaussian_type, li, lj, array_cart, matrix)
#else
      call transform_molgw_to_molgw(basis_t%gaussian_type, li, lj, array_cart, matrix)
#endif

      hamiltonian_nucleus(ibf1:ibf2, jbf1:jbf2) = matrix(:, :)

      deallocate(array_cart, array_cart_C, matrix)

    end do
    !$OMP END DO
    !$OMP END PARALLEL

    !! The second loop calculates <P|1/R_T|P>
    do ishell = jshell, basis_p%nshell
      li      = basis_p%shell(ishell)%am
      ni_cart = number_basis_function_am('CART', li)
      ni      = number_basis_function_am(basis_p%gaussian_type, li)
      ibf1    = basis_p%shell(ishell)%istart + basis_t%nbf
      ibf2    = basis_p%shell(ishell)%iend + basis_t%nbf

      call set_libint_shell(basis_p%shell(ishell), amA, contrdepthA, A, alphaA, cA)


      allocate(array_cart(ni_cart*nj_cart))
      allocate(array_cart_C(ni_cart*nj_cart))
      array_cart(:) = 0.0_dp

      do iatom = 1, natom
        ! Skip the contribution if iatom is projectile
        C(:) = xatom(:, iatom)

#if defined(HAVE_LIBCINT)
        call libcint_elecpot(amA, contrdepthA, A, alphaA, cA, &
                             amB, contrdepthB, B, alphaB, cB, &
                             C, array_cart_C)
        array_cart(:) = array_cart(:) - zvalence(iatom) * array_cart_C(:)
#elif defined(LIBINT2_SUPPORT_ONEBODY)
        call libint_elecpot(amA, contrdepthA, A, alphaA, cA, &
                            amB, contrdepthB, B, alphaB, cB, &
                            C, array_cart_C)
        array_cart(:) = array_cart(:) - zvalence(iatom) * array_cart_C(:)
#else
        ij = 0
        do i_cart=1, ni_cart
          do j_cart=1, nj_cart
            ij = ij + 1
            ibf_cart = basis_p%shell(ishell)%istart_cart + i_cart - 1 + basis_t%nbf_cart
            jbf_cart = basis_p%shell(jshell)%istart_cart + j_cart - 1 + basis_t%nbf_cart
            call nucleus_basis_function(basis_p%bfc(ibf_cart), basis_p%bfc(jbf_cart), zvalence(iatom), xatom(:, iatom), nucleus)
            array_cart(ij) = array_cart(ij) + nucleus
          end do
        end do
#endif
      end do
      deallocate(alphaA, cA)

#if defined(LIBINT2_SUPPORT_ONEBODY) || defined(HAVE_LIBCINT)
      call transform_libint_to_molgw(basis_p%gaussian_type, li, lj, array_cart, matrix)
#else
      call transform_molgw_to_molgw(basis_p%gaussian_type, li, lj, array_cart, matrix)
#endif

      hamiltonian_nucleus(ibf1:ibf2, jbf1:jbf2) = matrix(:, :)
      hamiltonian_nucleus(jbf1:jbf2, ibf1:ibf2) = TRANSPOSE(matrix(:, :))

      deallocate(array_cart, array_cart_C, matrix)

    end do

    deallocate(alphaB, cB)
  end do

  !
  ! Reduce operation
  call world%sum(hamiltonian_nucleus( :, basis_t%nbf+1: ))
  hamiltonian_nucleus( basis_t%nbf+1:, : ) = TRANSPOSE( hamiltonian_nucleus( :, basis_t%nbf+1: ) )

  call dump_out_matrix(.FALSE., '===  Nucleus potential contribution (Recalc) ===', hamiltonian_nucleus)

  call timer_tddft_hamiltonian_nuc%stop()

end subroutine recalc_nucleus


!=========================================================================
! calculate \nabla_{R_C} (                   \alpha | \sum_C -Z_C/|r-R_C| | \beta)  -> index= 1:ncenter_nuclei
!       and              ( \nabla_{R_\alpha} \alpha | \sum_C -Z_C/|r-R_C| | \beta)  -> index= ncenter_nuclei+1
!
subroutine setup_nucleus_grad(basis, hamiltonian_nucleus_grad, atom_list, verbose)
  type(basis_set), intent(in) :: basis
  real(dp), intent(out)       :: hamiltonian_nucleus_grad(:, :, :, :)
  integer, intent(in), optional :: atom_list(:)
  logical, intent(in), optional :: verbose
  !=====
  logical              :: verbose_
  integer              :: ishell, jshell
  integer              :: ibf1, ibf2, jbf1, jbf2
  integer              :: natom_local
  integer              :: ni, nj, ni_cart, nj_cart, li, lj
  integer              :: icenter
  character(len=100)   :: title
  character(len=10)    :: ctmp
  real(dp), allocatable :: matrixA(:, :), matrixB(:, :)
  real(C_DOUBLE), allocatable        :: array_cart_gradA(:, :), array_cart_gradB(:, :)
  integer(C_INT)                    :: amA, contrdepthA, amB, contrdepthB
  real(C_DOUBLE)                    :: A(3), B(3), C(3)
  real(C_DOUBLE), allocatable        :: alphaA(:), cA(:), alphaB(:), cB(:)
#if defined(HAVE_LIBCINT)
  integer                           :: idir
#endif
  !=====

  if( PRESENT(verbose) ) then
    verbose_ = verbose
  else
    verbose_ = .FALSE.
  end if

  call timer_grad_nuc%start()

#if defined(HAVE_LIBCINT)
  write(stdout, '(/,a)') ' Setup nucleus-electron part of the Hamiltonian gradient (LIBCINT)'
#else
  call die("setup_nucleus_grad: only implemented when linking with LIBCINT")
#endif
  if( PRESENT(atom_list) ) then
    write(stdout, '(1x,a,i5,a)') 'Only calculate the contribution from ', SIZE(atom_list), ' nucleus/nuclei'
  end if

  if( world%nproc > 1 ) then
    natom_local = 0
    do icenter=1, ncenter_nuclei
      if( world%rank /= MODULO(icenter - 1, world%nproc) ) cycle
      natom_local = natom_local + 1
    end do
    write(stdout, '(a)')         '   Parallelizing over atoms'
    write(stdout, '(a,i5,a,i5)') '   this proc treats ', natom_local, ' over ', ncenter_nuclei
  end if


  hamiltonian_nucleus_grad(:, :, :, :) = 0.0_dp
  do jshell=1, basis%nshell
    lj      = basis%shell(jshell)%am
    nj_cart = number_basis_function_am('CART', lj)
    nj      = number_basis_function_am(basis%gaussian_type, lj)
    jbf1    = basis%shell(jshell)%istart
    jbf2    = basis%shell(jshell)%iend

    call set_libint_shell(basis%shell(jshell), amB, contrdepthB, B, alphaB, cB)

    do ishell=1, basis%nshell
      li      = basis%shell(ishell)%am
      ni_cart = number_basis_function_am('CART', li)
      ni      = number_basis_function_am(basis%gaussian_type, li)
      ibf1    = basis%shell(ishell)%istart
      ibf2    = basis%shell(ishell)%iend

      call set_libint_shell(basis%shell(ishell), amA, contrdepthA, A, alphaA, cA)

      allocate(array_cart_gradA(ni_cart*nj_cart, 3))
      allocate(array_cart_gradB(ni_cart*nj_cart, 3))


      do icenter=1, ncenter_nuclei
        if( PRESENT(atom_list) ) then
          if( ALL(atom_list(:) /= icenter ) ) cycle
        end if
        if( world%rank /= MODULO(icenter - 1, world%nproc) ) cycle


        C(:) = xatom(:, icenter)

#if defined(HAVE_LIBCINT)

        ! returns = -( \nabla_R_\beta \beta | 1 / |r-R_C| | \alpha )
        call libcint_elecpot_grad(amA, contrdepthA, A, alphaA, cA, &
                                  amB, contrdepthB, B, alphaB, cB, &
                                  C, array_cart_gradB)
        ! Get ( \nabla_R_\beta \beta | -Z_C / |r-R_C| | \alpha )
        array_cart_gradB(:, :) = -array_cart_gradB(:, :) * (-zvalence(icenter))


        ! returns = -( \nabla_R_\alpha | 1 / |r-R_C| | \beta )
        call libcint_elecpot_grad(amB, contrdepthB, B, alphaB, cB, &
                                  amA, contrdepthA, A, alphaA, cA, &
                                  C, array_cart_gradA)
        ! Get ( \nabla_R_\alpha | -Z_C / |r-R_C| | \beta )
        array_cart_gradA(:, :) = -array_cart_gradA(:, :) * (-zvalence(icenter))

        do idir=1, 3
          call transform_libint_to_molgw(basis%gaussian_type, lj, li, array_cart_gradA(:, idir), matrixA)
          call transform_libint_to_molgw(basis%gaussian_type, li, lj, array_cart_gradB(:, idir), matrixB)

          ! Store hnuc( C ) =
          !   ( \alpha | \nabla_{R_C} -Z_C / |r-R_C| | \beta )
          !
          !    thanks to translational invariance, we have:
          !    ( \nabla_{R_\alpha} \alpha | -Z_C / |r-R_C| | \beta )
          !          + ( \alpha | \nabla_{R_C} -Z_C / |r-R_C| | \beta )
          !             + ( \alpha | -Z_C / |r-R_C| | \nabla_{R_\beta} \beta )  = 0
          !  Hence,
          !   ( \alpha | \nabla_{R_C} -Z_C / |r-R_C| | \beta ) = - ( \nabla_{R_\alpha} \alpha | -Z_C / |r-R_C| | \beta )
          !                                                      - ( \nabla_{R_\beta}  \beta  | -Z_C / |r-R_C| | \alpha )


          hamiltonian_nucleus_grad(ibf1:ibf2, jbf1:jbf2, icenter  , idir) =  -TRANSPOSE(matrixA(:, :)) - matrixB(:, :)

          ! Store hnuc_grad( ncenter_nuclei+1 ) =
          !   ( \nabla_R_\alpha | \sum_C -Z_C / |r-R_C| | \beta )
          hamiltonian_nucleus_grad(ibf1:ibf2, jbf1:jbf2, ncenter_nuclei+1, idir) = &
                   hamiltonian_nucleus_grad(ibf1:ibf2, jbf1:jbf2, ncenter_nuclei+1, idir) + TRANSPOSE(matrixA(:, :))
        end do

#endif
      end do
      deallocate(alphaA, cA)


      deallocate(array_cart_gradA)
      deallocate(array_cart_gradB)
      if( ALLOCATED(matrixA) ) deallocate(matrixA)
      if( ALLOCATED(matrixB) ) deallocate(matrixB)

    end do
    deallocate(alphaB, cB)

  end do

  !
  ! Reduce operation
  call world%sum(hamiltonian_nucleus_grad)

  do icenter=1, ncenter_nuclei+1
    write(ctmp, '(i03)') icenter
    title='===  Nucleus potential contribution (LIBINT) d/dRCX=== ' // ctmp
    call dump_out_matrix(verbose_, title, hamiltonian_nucleus_grad(:, :, icenter, 1))
    title='===  Nucleus potential contribution (LIBINT) d/dRCY=== ' // ctmp
    call dump_out_matrix(verbose_, title, hamiltonian_nucleus_grad(:, :, icenter, 2))
    title='===  Nucleus potential contribution (LIBINT) d/dRCZ=== ' // ctmp
    call dump_out_matrix(verbose_, title, hamiltonian_nucleus_grad(:, :, icenter, 3))
  end do


  call timer_grad_nuc%stop()

end subroutine setup_nucleus_grad


!=========================================================================
! Calculate  ( \alpha | r x p | \beta )
!
subroutine setup_rxp_ao(basis, rxp_ao)
  type(basis_set), intent(in)         :: basis
  real(dp), allocatable, intent(out)   :: rxp_ao(:, :, :)
  !=====
  integer              :: ishell, jshell
  integer              :: ibf1, ibf2, jbf1, jbf2
  integer              :: li, lj, ni_cart, nj_cart
  integer              :: idir
#if defined(HAVE_LIBCINT)
  integer(C_INT) :: info
  integer(C_INT) :: shls(2)
  real(C_DOUBLE), allocatable :: array_cart(:, :)
  real(dp), allocatable :: matrix(:, :)
#endif
  !=====

#if defined(HAVE_LIBCINT)
  write(stdout, '(/,a)') ' Setup r x p matrix (LIBCINT)'
#else
  call die('setup_rxp_ao: r x p calculations requires LIBCINT')
#endif

  allocate(rxp_ao(basis%nbf, basis%nbf, 3))


  do jshell=1, basis%nshell
    lj        = basis%shell(jshell)%am
    nj_cart   = number_basis_function_am('CART', lj)
    jbf1      = basis%shell(jshell)%istart
    jbf2      = basis%shell(jshell)%iend

    do ishell=1, basis%nshell
      li        = basis%shell(ishell)%am
      ni_cart   = number_basis_function_am('CART', li)
      ibf1      = basis%shell(ishell)%istart
      ibf2      = basis%shell(ishell)%iend

#if defined(HAVE_LIBCINT)
      allocate(array_cart(ni_cart*nj_cart, 3))
      shls(1) = jshell-1  ! C convention starts with 0
      shls(2) = ishell-1  ! C convention starts with 0
      info = cint1e_cg_irxp_cart(array_cart, shls, basis%LIBCINT_atm, basis%LIBCINT_natm, &
                                 basis%LIBCINT_bas, basis%LIBCINT_nbas, basis%LIBCINT_env)

      do idir=1, 3
        call transform_libint_to_molgw(basis%gaussian_type, li, lj, array_cart(:, idir), matrix)
        rxp_ao(ibf1:ibf2, jbf1:jbf2, idir) = matrix(:, :)
      end do
      deallocate(matrix)

      deallocate(array_cart)
#endif

    end do
  end do

  call dump_out_matrix(.FALSE., '===  r x p matrix X ===', rxp_ao(:, :, 1))
  call dump_out_matrix(.FALSE., '===  r x p matrix Y ===', rxp_ao(:, :, 2))
  call dump_out_matrix(.FALSE., '===  r x p matrix Z ===', rxp_ao(:, :, 3))


end subroutine setup_rxp_ao


!=========================================================================
! Calculate  GIAO ( \alpha | r x p | \beta )
! gauge-independent atomic orbital
subroutine setup_giao_rxp_ao(basis, giao_rxp_ao)
  type(basis_set), intent(in)         :: basis
  real(dp), allocatable, intent(out)   :: giao_rxp_ao(:, :, :)
  !=====
  integer              :: ishell, jshell
  integer              :: ibf1, ibf2, jbf1, jbf2
  integer              :: li, lj, ni_cart, nj_cart
  integer              :: idir
#if defined(HAVE_LIBCINT)
  integer(C_INT) :: info
  integer(C_INT) :: shls(2)
  real(C_DOUBLE), allocatable :: array_cart(:, :)
  real(dp), allocatable :: matrix(:, :)
#endif
  !=====

#if defined(HAVE_LIBCINT)
  write(stdout, '(/,a)') ' Setup GIAO r x p matrix (LIBCINT)'
#else
  call die('setup_giao_rxp_ao: r x p calculations requires LIBCINT')
#endif

  allocate(giao_rxp_ao(basis%nbf, basis%nbf, 3))


  do jshell=1, basis%nshell
    lj        = basis%shell(jshell)%am
    nj_cart   = number_basis_function_am('CART', lj)
    jbf1      = basis%shell(jshell)%istart
    jbf2      = basis%shell(jshell)%iend

    do ishell=1, basis%nshell
      li        = basis%shell(ishell)%am
      ni_cart   = number_basis_function_am('CART', li)
      ibf1      = basis%shell(ishell)%istart
      ibf2      = basis%shell(ishell)%iend

#if defined(HAVE_LIBCINT)
      allocate(array_cart(ni_cart*nj_cart, 3))
      shls(1) = jshell-1  ! C convention starts with 0
      shls(2) = ishell-1  ! C convention starts with 0
      info = cint1e_giao_irjxp_cart(array_cart, shls, basis%LIBCINT_atm, basis%LIBCINT_natm, &
                                    basis%LIBCINT_bas, basis%LIBCINT_nbas, basis%LIBCINT_env)

      do idir=1, 3
        call transform_libint_to_molgw(basis%gaussian_type, li, lj, array_cart(:, idir), matrix)
        giao_rxp_ao(ibf1:ibf2, jbf1:jbf2, idir) = matrix(:, :)
      end do
      deallocate(matrix)

      deallocate(array_cart)
#endif

    end do
  end do

  call dump_out_matrix(.FALSE., '===  GIAO r x p matrix X ===', giao_rxp_ao(:, :, 1))
  call dump_out_matrix(.FALSE., '===  GIAO r x p matrix Y ===', giao_rxp_ao(:, :, 2))
  call dump_out_matrix(.FALSE., '===  GIAO r x p matrix Z ===', giao_rxp_ao(:, :, 3))


end subroutine setup_giao_rxp_ao


!=========================================================================
! Calculate the Hamiltonian and the energy contributions induced by an external electric field
subroutine setup_electric_field(basis, eext, hext)
  type(basis_set), intent(in)       :: basis
  real(dp), intent(out)             :: eext
  real(dp), optional, intent(inout) :: hext(:, :)
  !=====
  integer               :: icenter
  real(dp)              :: efield(3)
  real(dp), allocatable :: dipole_ao(:, :, :)
  !=====

  efield(1) = electric_field_x
  efield(2) = electric_field_y
  efield(3) = electric_field_z

  ! If no electric field, exit immediately
  if( ALL(ABS(efield(:)) < 1.0e-6_dp) ) then
    eext = 0.0_dp
    return
  end if

  !
  ! Electronic part of the external static electric field
  !
  if( PRESENT(hext) ) then
    call setup_dipole_ao(basis, dipole_ao)

    hext(:, :) = hext(:, :) + efield(1) * dipole_ao(:, :, 1) &
                            + efield(2) * dipole_ao(:, :, 2) &
                            + efield(3) * dipole_ao(:, :, 3)

    deallocate(dipole_ao)
  end if

  !
  ! Nuclear part of the external static electric field
  !
  eext = 0.0_dp
  do icenter=1, ncenter_nuclei
    eext = eext - zvalence(icenter) * SUM( xatom(:, icenter) * efield(:) )
  end do

end subroutine setup_electric_field


!=========================================================================
! Calculate  ( \alpha | r | \beta )
!
subroutine setup_dipole_ao(basis, dipole_ao)
  type(basis_set), intent(in)         :: basis
  real(dp), allocatable, intent(out)   :: dipole_ao(:, :, :)
  !=====
  integer              :: gt
  integer              :: ishell, jshell
  integer              :: ibf1, ibf2, jbf1, jbf2, ibf1_cart, jbf1_cart
  integer              :: li, lj, ni_cart, nj_cart, i_cart, j_cart
  integer              :: idir
  real(dp), allocatable :: dipole_cart(:, :, :)
#if defined(HAVE_LIBCINT)
  integer(C_INT) :: info
  integer(C_INT) :: shls(2)
  real(C_DOUBLE), allocatable :: array_cart(:, :)
  real(dp), allocatable :: matrix(:, :)
#endif
  !=====

#if defined(HAVE_LIBCINT)
  write(stdout, '(/,a)') ' Setup dipole matrix (LIBCINT)'
#else
  write(stdout, '(/,a)') ' Setup dipole matrix (internal)'
#endif
  gt = get_gaussian_type_tag(basis%gaussian_type)

  allocate(dipole_ao(basis%nbf, basis%nbf, 3))


  do jshell=1, basis%nshell
    lj        = basis%shell(jshell)%am
    nj_cart   = number_basis_function_am('CART', lj)
    jbf1      = basis%shell(jshell)%istart
    jbf1_cart = basis%shell(jshell)%istart_cart
    jbf2      = basis%shell(jshell)%iend

    do ishell=1, basis%nshell
      li        = basis%shell(ishell)%am
      ni_cart   = number_basis_function_am('CART', li)
      ibf1      = basis%shell(ishell)%istart
      ibf1_cart = basis%shell(ishell)%istart_cart
      ibf2      = basis%shell(ishell)%iend


#if defined(HAVE_LIBCINT)
      allocate(array_cart(ni_cart*nj_cart, 3))
      shls(1) = jshell-1  ! C convention starts with 0
      shls(2) = ishell-1  ! C convention starts with 0
      info = cint1e_r_cart(array_cart, shls, basis%LIBCINT_atm, basis%LIBCINT_natm, &
                           basis%LIBCINT_bas, basis%LIBCINT_nbas, basis%LIBCINT_env)

      do idir=1, 3
        call transform_libint_to_molgw(basis%gaussian_type, li, lj, array_cart(:, idir), matrix)
        dipole_ao(ibf1:ibf2, jbf1:jbf2, idir) = matrix(:, :)
        !dipole_ao(jbf1:jbf2,ibf1:ibf2,idir) = TRANSPOSE(matrix(:,:))
      end do
      deallocate(matrix)

      deallocate(array_cart)
#else
      allocate(dipole_cart(3, ni_cart, nj_cart))

      do i_cart=1, ni_cart
        do j_cart=1, nj_cart
          call basis_function_dipole(basis%bfc(ibf1_cart+i_cart-1), basis%bfc(jbf1_cart+j_cart-1), dipole_cart(:, i_cart, j_cart))
        end do
      end do

      do idir=1, 3
        dipole_ao(ibf1:ibf2, jbf1:jbf2, idir) = MATMUL( TRANSPOSE( cart_to_pure(li, gt)%matrix(:, :) ) , &
              MATMUL(  dipole_cart(idir, :, :) , cart_to_pure(lj, gt)%matrix(:, :) ) )
      end do

      deallocate(dipole_cart)
#endif

    end do
  end do

  call dump_out_matrix(.FALSE., '===  Dipole AO X ===', dipole_ao(:, :, 1))
  call dump_out_matrix(.FALSE., '===  Dipole AO Y ===', dipole_ao(:, :, 2))
  call dump_out_matrix(.FALSE., '===  Dipole AO Z ===', dipole_ao(:, :, 3))


end subroutine setup_dipole_ao


!=========================================================================
! Calculate  ( \alpha | \nabla_r | \beta )
!
subroutine setup_nabla_ao(basis, nabla_ao)
  type(basis_set), intent(in)         :: basis
  real(dp), allocatable, intent(out)   :: nabla_ao(:, :, :)
  !=====
  integer              :: ishell, jshell
  integer              :: ibf1, ibf2, jbf1, jbf2, ibf1_cart, jbf1_cart
  integer              :: li, lj, ni_cart, nj_cart, i_cart, j_cart
  integer              :: idir
  real(dp), allocatable :: nabla_cart(:, :, :)
#if defined(HAVE_LIBCINT)
  integer(C_INT) :: info
  integer(C_INT) :: shls(2)
  real(C_DOUBLE), allocatable :: array_cart(:, :)
  real(dp), allocatable :: matrix(:, :)
#endif
  !=====

#if defined(HAVE_LIBCINT)
  write(stdout, '(/,a)') ' Setup nabla matrix (LIBCINT)'
#else
  call die("setup_nabla_ao: Setup nabla matrix is only available with LIBCINT")
#endif

  allocate(nabla_ao(basis%nbf, basis%nbf, 3))


  do jshell=1, basis%nshell
    lj        = basis%shell(jshell)%am
    nj_cart   = number_basis_function_am('CART', lj)
    jbf1      = basis%shell(jshell)%istart
    jbf1_cart = basis%shell(jshell)%istart_cart
    jbf2      = basis%shell(jshell)%iend

    do ishell=1, basis%nshell
      li        = basis%shell(ishell)%am
      ni_cart   = number_basis_function_am('CART', li)
      ibf1      = basis%shell(ishell)%istart
      ibf1_cart = basis%shell(ishell)%istart_cart
      ibf2      = basis%shell(ishell)%iend


#if defined(HAVE_LIBCINT)
      allocate(array_cart(ni_cart*nj_cart, 3))
      shls(1) = jshell-1  ! C convention starts with 0
      shls(2) = ishell-1  ! C convention starts with 0
      info = cint1e_ovlpip_cart(array_cart, shls, basis%LIBCINT_atm, basis%LIBCINT_natm, &
                           basis%LIBCINT_bas, basis%LIBCINT_nbas, basis%LIBCINT_env)

      do idir=1, 3
        call transform_libint_to_molgw(basis%gaussian_type, li, lj, array_cart(:, idir), matrix)
        nabla_ao(ibf1:ibf2, jbf1:jbf2, idir) = matrix(:, :)
      end do
      deallocate(matrix)

      deallocate(array_cart)
#else

      !! TODO
      nabla_ao(ibf1:ibf2, jbf1:jbf2, :) = zero

#endif

    end do
  end do

  call dump_out_matrix(.FALSE., '===  Partial AO X ===', nabla_ao(:, :, 1))
  call dump_out_matrix(.FALSE., '===  Partial AO Y ===', nabla_ao(:, :, 2))
  call dump_out_matrix(.FALSE., '===  Partial AO Z ===', nabla_ao(:, :, 3))


end subroutine setup_nabla_ao


!=========================================================================
! < sigma.p i | V_nuc | sigma.p j > for a CARTESIAN basis, with V_nuc = - sum_C Z_C / |r-C|
! Components 1:3 are the real vector of the spin-orbit part, component 4 is the scalar part pV.p
! (libcint ordering, to be combined as W_4 + i s sigma.W_(1:3) with the sign s fixed by the caller)
subroutine setup_spnucsp_cart(basis, spnucsp_ao)
  type(basis_set), intent(in)         :: basis
  real(dp), allocatable, intent(out)  :: spnucsp_ao(:, :, :)
  !=====
  integer              :: ishell, jshell
  integer              :: ibf1, ibf2, jbf1, jbf2
  integer              :: li, lj, ni_cart, nj_cart, ii, jj, icomp, icenter
  real(dp)             :: norm_ij
#if defined(HAVE_LIBCINT)
  integer(C_INT)       :: info
  integer(C_INT)       :: shls(2)
  real(C_DOUBLE), allocatable :: array_cart(:), array_cart_C(:)
  real(C_DOUBLE), allocatable :: env_local(:)
#endif
  !=====

#if defined(HAVE_LIBCINT)
  write(stdout, '(/,a)') ' Setup sigma.p V sigma.p matrices (LIBCINT)'
  if( basis%gaussian_type /= 'CART' ) call die('setup_spnucsp_cart: only for cartesian gaussians')

  allocate(spnucsp_ao(basis%nbf, basis%nbf, 4))
  spnucsp_ao(:, :, :) = 0.0_dp

  allocate(env_local, SOURCE=basis%LIBCINT_env)
  do jshell=1, basis%nshell
    lj      = basis%shell(jshell)%am
    nj_cart = number_basis_function_am('CART', lj)
    jbf1    = basis%shell(jshell)%istart
    jbf2    = basis%shell(jshell)%iend
    do ishell=1, basis%nshell
      li      = basis%shell(ishell)%am
      ni_cart = number_basis_function_am('CART', li)
      ibf1    = basis%shell(ishell)%istart
      ibf2    = basis%shell(ishell)%iend

      allocate(array_cart(ni_cart*nj_cart*4), array_cart_C(ni_cart*nj_cart*4))
      array_cart(:) = 0.0_dp
      do icenter=1, ncenter_nuclei
        call set_rinv_origin_libcint(xatom(:, icenter), env_local)
        shls(1) = ishell-1  ! C convention starts with 0: bra
        shls(2) = jshell-1  ! ket
        info = cint1e_sprinvsp_cart(array_cart_C, shls, basis%LIBCINT_atm, basis%LIBCINT_natm, &
                                    basis%LIBCINT_bas, basis%LIBCINT_nbas, env_local)
        array_cart(:) = array_cart(:) - zvalence(icenter) * array_cart_C(:)
      end do

      ! libcint order: (i, j, component) with i the fastest index
      do icomp=1, 4
        do jj=1, nj_cart
          do ii=1, ni_cart
            norm_ij = cart_to_pure_norm(li, CARTG)%matrix(ii, ii) * cart_to_pure_norm(lj, CARTG)%matrix(jj, jj)
            spnucsp_ao(ibf1+ii-1, jbf1+jj-1, icomp) = array_cart(ii + ni_cart*(jj-1) + ni_cart*nj_cart*(icomp-1)) * norm_ij
          end do
        end do
      end do
      deallocate(array_cart, array_cart_C)
    end do
  end do
  deallocate(env_local)
#else
  call die("setup_spnucsp_cart: only available with LIBCINT")
#endif

end subroutine setup_spnucsp_cart


!=========================================================================
subroutine calculate_gos_ao_mb(basis, gos_ao)
  type(basis_set), intent(in)          :: basis
  complex(dp), allocatable, intent(out) :: gos_ao(:, :)
  !=====
  integer              :: gt
  integer              :: ishell, jshell
  integer              :: ibf1, ibf2, jbf1, jbf2, ibf1_cart, jbf1_cart
  integer              :: li, lj, ni_cart, nj_cart, i_cart, j_cart
  real(dp)             :: qvec(3)
  complex(dp), allocatable :: gos_cart(:, :)
  !=====

  gt = get_gaussian_type_tag(basis%gaussian_type)

  allocate(gos_ao(basis%nbf, basis%nbf))

  !$OMP PARALLEL PRIVATE(li, lj, ni_cart, nj_cart, ibf1, ibf1_cart, ibf2, jbf1, jbf1_cart, jbf2, gos_cart)
  !$OMP DO
  do jshell=1, basis%nshell
    lj        = basis%shell(jshell)%am
    nj_cart   = number_basis_function_am('CART', lj)
    jbf1      = basis%shell(jshell)%istart
    jbf1_cart = basis%shell(jshell)%istart_cart
    jbf2      = basis%shell(jshell)%iend

    do ishell=1, basis%nshell
      li        = basis%shell(ishell)%am
      ni_cart   = number_basis_function_am('CART', li)
      ibf1      = basis%shell(ishell)%istart
      ibf1_cart = basis%shell(ishell)%istart_cart
      ibf2      = basis%shell(ishell)%iend

      allocate(gos_cart(ni_cart, nj_cart))

      do i_cart=1, ni_cart
        do j_cart=1, nj_cart
          qvec(:) = basis%bfc(jbf1_cart+j_cart-1)%v0(:)
          call basis_function_gos(basis%bfc(ibf1_cart+i_cart-1), basis%bfc(jbf1_cart+j_cart-1), qvec, gos_cart(i_cart, j_cart))
        end do
      end do

      gos_ao(ibf1:ibf2, jbf1:jbf2) = MATMUL( TRANSPOSE( cart_to_pure(li, gt)%matrix(:, :) ) , &
              MATMUL(  gos_cart(:, :) , cart_to_pure(lj, gt)%matrix(:, :) ) )

      deallocate(gos_cart)

    end do
  end do
  !$OMP END DO
  !$OMP END PARALLEL


end subroutine calculate_gos_ao_mb


!=========================================================================
! Calculate  ( \alpha | x*y | \beta ) tensor
!
subroutine setup_quadrupole_ao(basis, quadrupole_ao)
  type(basis_set), intent(in)         :: basis
  real(dp), allocatable, intent(out)   :: quadrupole_ao(:, :, :, :)
  !=====
  integer              :: gt
  integer              :: ishell, jshell
  integer              :: ibf1, ibf2, jbf1, jbf2, ibf1_cart, jbf1_cart
  integer              :: li, lj, ni_cart, nj_cart, i_cart, j_cart
  integer              :: idir, jdir, ijdir
  real(dp), allocatable :: quadrupole_cart(:, :, :, :)
#if defined(HAVE_LIBCINT)
  integer(C_INT) :: info
  integer(C_INT) :: shls(2)
  real(C_DOUBLE), allocatable :: array_cart(:, :)
  real(dp), allocatable :: matrix(:, :)
#endif
  !=====

#if defined(HAVE_LIBCINT)
  write(stdout, '(/,a)') ' Setup quadrupole matrix (LIBCINT)'
#else
  write(stdout, '(/,a)') ' Setup quadrupole matrix (internal)'
#endif
  gt = get_gaussian_type_tag(basis%gaussian_type)

  allocate(quadrupole_ao(basis%nbf, basis%nbf, 3, 3))


  do jshell=1, basis%nshell
    lj        = basis%shell(jshell)%am
    nj_cart   = number_basis_function_am('CART', lj)
    jbf1      = basis%shell(jshell)%istart
    jbf1_cart = basis%shell(jshell)%istart_cart
    jbf2      = basis%shell(jshell)%iend

    do ishell=1, basis%nshell
      li        = basis%shell(ishell)%am
      ni_cart   = number_basis_function_am('CART', li)
      ibf1      = basis%shell(ishell)%istart
      ibf1_cart = basis%shell(ishell)%istart_cart
      ibf2      = basis%shell(ishell)%iend


#if defined(HAVE_LIBCINT)
      allocate(array_cart(ni_cart*nj_cart, 9))
      shls(1) = jshell-1  ! C convention starts with 0
      shls(2) = ishell-1  ! C convention starts with 0
      info = cint1e_rr_cart(array_cart, shls, basis%LIBCINT_atm, basis%LIBCINT_natm, &
                            basis%LIBCINT_bas, basis%LIBCINT_nbas, basis%LIBCINT_env)

      ijdir=0
      do jdir=1, 3
        do idir=1, 3
          ijdir=ijdir+1
          call transform_libint_to_molgw(basis%gaussian_type, li, lj, array_cart(:, ijdir), matrix)
          quadrupole_ao(ibf1:ibf2, jbf1:jbf2, idir, jdir) = matrix(:, :)
          !quadrupole_ao(jbf1:jbf2,ibf1:ibf2,idir,jdir) = TRANSPOSE(matrix(:,:))
        end do
      end do
      deallocate(matrix)

      deallocate(array_cart)
#else
      allocate(quadrupole_cart(ni_cart, nj_cart, 3, 3))

      do i_cart=1, ni_cart
        do j_cart=1, nj_cart
          call basis_function_quadrupole(basis%bfc(ibf1_cart+i_cart-1), basis%bfc(jbf1_cart+j_cart-1), &
                                         quadrupole_cart(i_cart, j_cart, :, :))
        end do
      end do

      do jdir=1, 3
        do idir=1, 3
          quadrupole_ao(ibf1:ibf2, jbf1:jbf2, idir, jdir) = MATMUL( TRANSPOSE( cart_to_pure(li, gt)%matrix(:, :) ) , &
                MATMUL(  quadrupole_cart(:, :, idir, jdir) , cart_to_pure(lj, gt)%matrix(:, :) ) )
        end do
      end do
      deallocate(quadrupole_cart)
#endif


    end do
  end do

  call dump_out_matrix(.FALSE., '===  Quadrupole AO XX ===', quadrupole_ao(:, :, 1, 1))

end subroutine setup_quadrupole_ao


!=========================================================================
! Calculate  ( \alpha | e^{i q.r} | \beta )
!
subroutine setup_gos_ao(basis, qvec, gos_ao)
  type(basis_set), intent(in)          :: basis
  real(dp), intent(in)                 :: qvec(3)
  complex(dp), allocatable, intent(out) :: gos_ao(:, :)
  !=====
  integer              :: gt
  integer              :: ishell, jshell
  integer              :: ibf1, ibf2, jbf1, jbf2, ibf1_cart, jbf1_cart
  integer              :: li, lj, ni_cart, nj_cart, i_cart, j_cart
  complex(dp), allocatable :: gos_cart(:, :)
  !=====

  gt = get_gaussian_type_tag(basis%gaussian_type)

  allocate(gos_ao(basis%nbf, basis%nbf))

  !$OMP PARALLEL PRIVATE(li, lj, ni_cart, nj_cart, ibf1, ibf1_cart, ibf2, jbf1, jbf1_cart, jbf2, gos_cart)
  !$OMP DO
  do jshell=1, basis%nshell
    lj        = basis%shell(jshell)%am
    nj_cart   = number_basis_function_am('CART', lj)
    jbf1      = basis%shell(jshell)%istart
    jbf1_cart = basis%shell(jshell)%istart_cart
    jbf2      = basis%shell(jshell)%iend

    do ishell=1, basis%nshell
      li        = basis%shell(ishell)%am
      ni_cart   = number_basis_function_am('CART', li)
      ibf1      = basis%shell(ishell)%istart
      ibf1_cart = basis%shell(ishell)%istart_cart
      ibf2      = basis%shell(ishell)%iend


      allocate(gos_cart(ni_cart, nj_cart))

      do i_cart=1, ni_cart
        do j_cart=1, nj_cart
          call basis_function_gos(basis%bfc(ibf1_cart+i_cart-1), basis%bfc(jbf1_cart+j_cart-1), qvec, gos_cart(i_cart, j_cart))
        end do
      end do

      gos_ao(ibf1:ibf2, jbf1:jbf2) = MATMUL( TRANSPOSE( cart_to_pure(li, gt)%matrix(:, :) ) , &
              MATMUL(  gos_cart(:, :) , cart_to_pure(lj, gt)%matrix(:, :) ) )

      deallocate(gos_cart)

    end do
  end do
  !$OMP END DO
  !$OMP END PARALLEL


end subroutine setup_gos_ao


!=========================================================================
! Calculate ( \alpha | V_ecp - Z/r | \beta )
!
subroutine setup_nucleus_ecp(basis, hamiltonian_nucleus, atom_list)
  type(basis_set), intent(in) :: basis
  real(dp), intent(inout)     :: hamiltonian_nucleus(:, :)
  integer, intent(in), optional :: atom_list(:)
  !=====
  !=====

  ! Check if there are some ECP
  if( nelement_ecp == 0 ) return

  write(stdout, '(1x,a)') 'Setup pseudopotential (ECP) part'

  call timer_ecp%start()

  select case(ecp(1)%ecp_format)
  case(ECP_GTH)
    if( PRESENT(atom_list) ) then
      call setup_nucleus_gth_analytic(basis, hamiltonian_nucleus, atom_list)
    else
      call setup_nucleus_gth_analytic(basis, hamiltonian_nucleus)
    end if
  case default
    if( PRESENT(atom_list) ) then
      call setup_nucleus_ecp_quadrature(basis, hamiltonian_nucleus, atom_list)
    else
      call setup_nucleus_ecp_quadrature(basis, hamiltonian_nucleus)
    end if
  end select

  call dump_out_matrix(.FALSE., '=== ECP Nucleus potential contribution ===', hamiltonian_nucleus)


  call timer_ecp%stop()

end subroutine setup_nucleus_ecp


!=========================================================================
! Calculate ( \alpha | V_ecp - Z/r | \beta ) with a real space quadrature
!
subroutine setup_nucleus_ecp_quadrature(basis, hamiltonian_nucleus, atom_list)
  type(basis_set), intent(in) :: basis
  real(dp), intent(inout)     :: hamiltonian_nucleus(:, :)
  integer, intent(in), optional :: atom_list(:)
  !=====
  complex(dp), allocatable :: hamiltonian_cmplx(:, :)
  !=====

  allocate(hamiltonian_cmplx(basis%nbf, basis%nbf))
  hamiltonian_cmplx(:, :) = (0.0_dp, 0.0_dp)
  call setup_nucleus_ecp_quadrature_cmplx(basis, hamiltonian_cmplx, atom_list=atom_list)
  hamiltonian_nucleus(:, :) = hamiltonian_nucleus(:, :) + REAL(hamiltonian_cmplx(:, :), dp)
  deallocate(hamiltonian_cmplx)

end subroutine setup_nucleus_ecp_quadrature


!=========================================================================
! Calculate ( \alpha | V_ecp - Z/r | \beta ) for moving nuclei:
! the non-local projectors carry the electron translation factor exp(i v.r)
! (traveling pseudopotentials, Stengel, Royo, Artacho PRL 136, 196401 (2026))
!
subroutine setup_nucleus_ecp_etf(basis, hamiltonian_cmplx, atom_list)
  type(basis_set), intent(in) :: basis
  complex(dp), intent(inout)  :: hamiltonian_cmplx(:, :)
  integer, intent(in)         :: atom_list(:)
  !=====
  !=====

  if( nelement_ecp == 0 ) return

  if( ANY(ecp(:)%ecp_format == ECP_GTH) ) then
    call die('setup_nucleus_ecp_etf: electron translation factor not implemented for GTH pseudopotentials')
  end if

  write(stdout, '(1x,a)') 'Setup pseudopotential (ECP) part with electron translation factor'

  call timer_ecp%start()
  call setup_nucleus_ecp_quadrature_cmplx(basis, hamiltonian_cmplx, atom_list=atom_list, etf=.TRUE.)
  call timer_ecp%stop()

end subroutine setup_nucleus_ecp_etf


!=========================================================================
! Calculate ( \alpha | V_ecp - Z/r | \beta ) with a real space quadrature
! and add it to a complex matrix.
! When etf is true, the non-local projectors of atom icenter are multiplied by exp(i v.(r-R))
! with v = vel_nuclei(:, icenter)
!
subroutine setup_nucleus_ecp_quadrature_cmplx(basis, hamiltonian_cmplx, atom_list, etf)
  type(basis_set), intent(in)   :: basis
  complex(dp), intent(inout)    :: hamiltonian_cmplx(:, :)
  integer, intent(in), optional :: atom_list(:)
  logical, intent(in), optional :: etf
  !=====
  integer              :: ibf, jbf
  integer              :: icenter
  integer              :: iecp
  integer              :: iproj, nproj
  integer              :: mm
  real(dp)             :: rr(3)
  real(dp)             :: basis_function_r(basis%nbf)
  complex(dp)          :: basis_function_phase(basis%nbf)
  complex(dp)          :: phase
  logical              :: etf_
  integer              :: iradial
  integer              :: i1, n1
  real(dp)             :: xtmp, phi, cos_theta
  real(dp)             :: wxa(nradial_ecp), xa(nradial_ecp)
  real(dp)             :: w1(nangular_ecp), x1(nangular_ecp), y1(nangular_ecp), z1(nangular_ecp)
  complex(dp), allocatable :: int_fixed_r(:, :)
  real(dp), external    :: real_spherical_harmonics
  integer              :: necp, ie
  logical              :: element_has_ecp
  real(dp), allocatable :: vr(:), ur(:)
  complex(dp), allocatable :: kb(:, :)
  complex(dp), allocatable :: hamiltonian_ecp(:, :)
  complex(dp), allocatable :: hamiltonian_kb(:, :)
  !=====

  etf_ = .FALSE.
  if( PRESENT(etf) ) etf_ = etf

  allocate(hamiltonian_ecp(basis%nbf, basis%nbf))
  hamiltonian_ecp(:, :) = (0.0_dp, 0.0_dp)

  write(stdout, *) 'setup_nucleus_ecp_quadrature'

  n1 = nangular_ecp
  select case(nangular_ecp)
  case(6)
    call ld0006(x1, y1, z1, w1, n1)
  case(14)
    call ld0014(x1, y1, z1, w1, n1)
  case(26)
    call ld0026(x1, y1, z1, w1, n1)
  case(38)
    call ld0038(x1, y1, z1, w1, n1)
  case(50)
    call ld0050(x1, y1, z1, w1, n1)
  case(74)
    call ld0074(x1, y1, z1, w1, n1)
  case(86)
    call ld0086(x1, y1, z1, w1, n1)
  case(110)
    call ld0110(x1, y1, z1, w1, n1)
  case(146)
    call ld0146(x1, y1, z1, w1, n1)
  case(170)
    call ld0170(x1, y1, z1, w1, n1)
  case(230)
    call ld0230(x1, y1, z1, w1, n1)
  case(302)
    call ld0302(x1, y1, z1, w1, n1)
  case(434)
    call ld0434(x1, y1, z1, w1, n1)
  case default
    write(stdout, *) 'grid points: ', nangular_ecp
    call die('setup_nucleus_ecp_quadrature: Lebedev grid is not available')
  end select

  if( PRESENT(atom_list) ) then
    write(stdout, '(1x,a,i5,a)') 'Only calculate the contribution from ', SIZE(atom_list), ' nucleus/nuclei'
  end if

  if( ANY(ecp(:)%ecp_format==ECP_PSP6) .OR. ANY(ecp(:)%ecp_format==ECP_PSP8) ) then
    if( .NOT. allocated(hamiltonian_kb) ) then
      allocate(hamiltonian_kb(basis%nbf, basis%nbf))
      hamiltonian_kb(:, :) = (0.0_dp, 0.0_dp)
    end if
  end if

  do icenter=1, ncenter_nuclei
    ! Skip the contribution if icenter is not contained in the list
    if( PRESENT(atom_list) ) then
      if( ALL(atom_list(:) /= icenter ) ) cycle
    end if
    element_has_ecp = .FALSE.
    do ie=1, nelement_ecp
      if( ABS( element_ecp(ie) - zatom(icenter) ) < 1.0e-5_dp ) then
        element_has_ecp = .TRUE.
        exit
      end if
    end do

    if( .NOT. element_has_ecp ) cycle

    necp = ecp(ie)%necp


    select case(ecp(ie)%ecp_format)
    case(ECP_PSP6, ECP_PSP8)
      do iradial=1, nradial_ecp
        xa(iradial)  = ecp(ie)%rad(iradial)
        if(iradial == 1) then
          wxa(iradial) = ecp(ie)%rad(iradial+1)-ecp(ie)%rad(iradial)
        else
          wxa(iradial) = 0.5_dp * ( ecp(ie)%rad(iradial+1)-ecp(ie)%rad(iradial-1) )
        end if
      end do
    case default
      do iradial=1, nradial_ecp
        xtmp = ( iradial - 0.5_dp ) / REAL(nradial_ecp, dp)
        xa(iradial)   = -5.0_dp * log( 1.0_dp - xtmp**3)
        wxa(iradial)  = 3.0_dp * 5.0_dp * xtmp**2 / ( 1.0_dp - xtmp**3 ) / REAL(nradial_ecp, dp)
      end do
    end select

    nproj = 0
    do iecp=1, necp
      if( ecp(ie)%lk(iecp) /= -1 ) then   ! -1 encodes a local component
        nproj = nproj + number_basis_function_am('PURE', ecp(ie)%lk(iecp))
      end if
    end do
    select case(ecp(ie)%ecp_format)
    case(ECP_PSP6)
      allocate(vr(necp), ur(necp))
      allocate(kb(basis%nbf, nproj))
      kb(:, :) = (0.0_dp, 0.0_dp)
    case(ECP_PSP8)
      allocate(vr(necp))
      allocate(kb(basis%nbf, nproj))
      kb(:, :) = (0.0_dp, 0.0_dp)
    case(ECP_NWCHEM)
      allocate(int_fixed_r(basis%nbf, nproj))
    end select


    do iradial=1, nradial_ecp
      if( MODULO(iradial-1, world%nproc) /= world%rank ) cycle

      ! avoid x=0, divergence in the local component and 0 weight anyway
      if( ABS(xa(iradial)) < 1.0e-10_dp ) cycle

      select case(ecp(ie)%ecp_format)
      case(ECP_PSP6, ECP_PSP8)
        vr(:) = ecp(ie)%vpspll(iradial, :)
        if( ALLOCATED(ur) ) then
          ur(:) = ecp(ie)%wfll(iradial, :)
        end if
        ! remove the Coulomb part for the local part: it is treated in the regular routine setup_nucleus
        do iecp=1, necp
          if( ecp(ie)%lk(iecp) == -1 ) then   ! -1 encodes a local component
            vr(iecp) = vr(iecp) + zvalence(icenter) /  xa(iradial)
          end if
        end do
      end select

      if( ALLOCATED(int_fixed_r) ) int_fixed_r(:, :) = (0.0_dp, 0.0_dp)
      do i1=1, nangular_ecp
        rr(1) = xa(iradial) * x1(i1) + xatom(1, icenter)
        rr(2) = xa(iradial) * y1(i1) + xatom(2, icenter)
        rr(3) = xa(iradial) * z1(i1) + xatom(3, icenter)
        call calculate_basis_functions_r(basis, rr, basis_function_r)

        ! projectors | p > are replaced by exp(i v.(r-R)) | p >
        if( etf_ ) then
          phase = EXP( -im * DOT_PRODUCT(vel_nuclei(:, icenter), rr(:) - xatom(:, icenter)) )
        else
          phase = (1.0_dp, 0.0_dp)
        end if
        basis_function_phase(:) = basis_function_r(:) * phase

        cos_theta = z1(i1)
        phi       = ATAN2(y1(i1), x1(i1))

        iproj = 0
        do iecp=1, necp

          !
          ! Treat the local potential:
          !
          if( ecp(ie)%lk(iecp) == -1 ) then
            select case(ecp(ie)%ecp_format)
            case(ECP_NWCHEM)
              do jbf=1, basis%nbf
                do ibf=1, basis%nbf
                  hamiltonian_ecp(ibf, jbf) = hamiltonian_ecp(ibf, jbf)  &
                      + basis_function_r(ibf) * basis_function_r(jbf) * w1(i1) * 4.0_dp * pi  &
                         * wxa(iradial) * xa(iradial)**2  &
                         * ecp(ie)%dk(iecp) * EXP( -ecp(ie)%zetak(iecp) * xa(iradial)**2 ) * xa(iradial)**(ecp(ie)%nk(iecp)-2)
                end do
              end do
            case(ECP_PSP6, ECP_PSP8)
              do jbf=1, basis%nbf
                do ibf=1, basis%nbf
                  hamiltonian_ecp(ibf, jbf) = hamiltonian_ecp(ibf, jbf)  &
                      + basis_function_r(ibf) * basis_function_r(jbf) * w1(i1) * 4.0_dp * pi  &
                         * wxa(iradial) * xa(iradial)**2  &
                         * vr(iecp)
                end do
              end do
            end select

          else
            !
            ! non local case
            !
            select case(ecp(ie)%ecp_format)
            case(ECP_NWCHEM)
              do mm=-ecp(ie)%lk(iecp), ecp(ie)%lk(iecp)
                iproj = iproj + 1
                int_fixed_r(:, iproj) = int_fixed_r(:, iproj) + basis_function_phase(:) &
                                          * real_spherical_harmonics(ecp(ie)%lk(iecp), mm, cos_theta, phi) &
                                             * w1(i1) * 4.0_dp * pi
              end do
            case(ECP_PSP6)
              do mm=-ecp(ie)%lk(iecp), ecp(ie)%lk(iecp)
                iproj = iproj + 1
                kb(:, iproj) = kb(:, iproj) + basis_function_phase(:) &
                                  * real_spherical_harmonics(ecp(ie)%lk(iecp), mm, cos_theta, phi) &
                                     * w1(i1) * 4.0_dp * pi *  wxa(iradial) * xa(iradial) &
                                         * vr(iecp) * ur(iecp)
              end do
            case(ECP_PSP8)
              do mm=-ecp(ie)%lk(iecp), ecp(ie)%lk(iecp)
                iproj = iproj + 1
                kb(:, iproj) = kb(:, iproj) + basis_function_phase(:) &
                                  * real_spherical_harmonics(ecp(ie)%lk(iecp), mm, cos_theta, phi) &
                                     * w1(i1) * 4.0_dp * pi *  wxa(iradial) * xa(iradial) &
                                         * vr(iecp)
              end do
            end select
          end if

        end do ! iecp
      end do ! (theta, phi) points

      ! non-local ECP contribution
      if( ecp(ie)%ecp_format == ECP_NWCHEM ) then
        iproj = 0
        do iecp=1, necp
          if( ecp(ie)%lk(iecp) /= -1 ) then
            do mm=-ecp(ie)%lk(iecp), ecp(ie)%lk(iecp)
              iproj = iproj + 1
              do jbf=1, basis%nbf
                do ibf=1, basis%nbf
                  hamiltonian_ecp(ibf, jbf) = hamiltonian_ecp(ibf, jbf)  &
                      + CONJG(int_fixed_r(ibf, iproj)) * int_fixed_r(jbf, iproj) * wxa(iradial) * xa(iradial)**2  &
                         * ecp(ie)%dk(iecp) * EXP( -ecp(ie)%zetak(iecp) * xa(iradial)**2 ) * xa(iradial)**(ecp(ie)%nk(iecp)-2)
                end do
              end do
            end do
          end if
        end do
      end if

    end do  ! iradial


    ! non-local numerical grid contribution
    select case(ecp(ie)%ecp_format)
    case(ECP_PSP6, ECP_PSP8)
      hamiltonian_kb(:, :) = (0.0_dp, 0.0_dp)
      call world%sum(kb)
      iproj = 0
      do iecp=1, necp
        if( ecp(ie)%lk(iecp) /= -1 ) then
          do mm=-ecp(ie)%lk(iecp), ecp(ie)%lk(iecp)
            iproj = iproj + 1
            ! One should use ZHERK below instead
            do jbf=1, basis%nbf
              do ibf=1, basis%nbf
                hamiltonian_kb(ibf, jbf) =  hamiltonian_kb(ibf, jbf)  &
                    + CONJG(kb(ibf, iproj)) * kb(jbf, iproj) * ecp(ie)%ekb(iecp)
              end do
            end do
          end do
        end if
      end do
    end select


    if( ALLOCATED(kb) ) deallocate(kb)
    if( ALLOCATED(int_fixed_r) ) deallocate(int_fixed_r)
    if( ALLOCATED(ur) ) deallocate(ur)
    if( ALLOCATED(vr) ) deallocate(vr)

  end do ! icenter

  call world%sum(hamiltonian_ecp)

  hamiltonian_ecp = 0.5_dp * (hamiltonian_ecp + CONJG(TRANSPOSE(hamiltonian_ecp)))
  if (allocated(hamiltonian_kb)) then
    hamiltonian_kb = 0.5_dp * (hamiltonian_kb + CONJG(TRANSPOSE(hamiltonian_kb)))
  end if

  hamiltonian_cmplx(:, :) = hamiltonian_cmplx(:, :) + hamiltonian_ecp(:, :)
  deallocate(hamiltonian_ecp)
  if( ALLOCATED(hamiltonian_kb) ) then
    hamiltonian_cmplx(:, :) = hamiltonian_cmplx(:, :) + hamiltonian_kb(:, :)
    deallocate(hamiltonian_kb)
  end if

end subroutine setup_nucleus_ecp_quadrature_cmplx


!=========================================================================
! Calculate ( \alpha | V_ecp - Z/r | \beta ) with an analytic formula for GTH pseudos
!
subroutine setup_nucleus_gth_analytic(basis, hamiltonian_nucleus, atom_list)
  type(basis_set), intent(in) :: basis
  real(dp), intent(inout)     :: hamiltonian_nucleus(:, :)
  integer, intent(in), optional :: atom_list(:)
  !=====
  real(dp), allocatable :: h_ecp_local(:, :)
  real(dp), allocatable :: h_ecp_nonlocal(:, :)
  !=====


#if defined(HAVE_LIBCINT)
  write(stdout, '(/,a)') ' Setup nucleus-electron part of the Hamiltonian (GTH pseudo) (LIBCINT)'
#else
  call die('setup_nucleus_gth_analytic: GTH pseudo potentials need LIBCINT')
#endif


  allocate(h_ecp_local, MOLD=hamiltonian_nucleus)
  allocate(h_ecp_nonlocal, MOLD=hamiltonian_nucleus)

  !
  ! First, the local part
  !
  if( PRESENT(atom_list) ) then
    call setup_nucleus_gth_local(basis, h_ecp_local, atom_list)
  else
    call setup_nucleus_gth_local(basis, h_ecp_local)
  end if

  !
  ! Second, the non-local part
  !
  if( PRESENT(atom_list) ) then
    call setup_nucleus_gth_nonlocal(basis, h_ecp_nonlocal, atom_list)
  else
    call setup_nucleus_gth_nonlocal(basis, h_ecp_nonlocal)
  end if

  call dump_out_matrix(.FALSE., '=== ECP Nucleus potential nonlocal contribution ===', h_ecp_nonlocal)
  call dump_out_matrix(.FALSE., '=== ECP Nucleus potential local contribution ===', h_ecp_local)

  hamiltonian_nucleus(:, :) = hamiltonian_nucleus(:, :) + h_ecp_local(:, :) + h_ecp_nonlocal(:, :)


end subroutine setup_nucleus_gth_analytic


!=========================================================================
! Local part of the GTH pseudopotentials
! NB: we need to remove the bare Coulomb potential, since it is added in the regular nucleus part
!
subroutine setup_nucleus_gth_local(basis, h_ecp, atom_list)

  type(basis_set), intent(in) :: basis
  real(dp), intent(out)       :: h_ecp(:, :)
  integer, intent(in), optional :: atom_list(:)
  !=====
  integer              :: ishell, jshell
  integer              :: ibf1, ibf2, jbf1, jbf2
  integer              :: ni, nj, ni_cart, nj_cart, nk_cart, li, lj, il, ibf, jbf, ijpl
  integer              :: icenter
  real(dp), allocatable :: matrix(:, :)
  real(C_DOUBLE), allocatable        :: array_cart(:)
  real(C_DOUBLE), allocatable        :: array_cart_C(:)
  real(C_DOUBLE), allocatable        :: array_cart_Ctmp(:, :)
  integer(C_INT)             :: amA, contrdepthA
  real(C_DOUBLE)             :: A(3)
  real(C_DOUBLE), allocatable :: alphaA(:)
  real(C_DOUBLE), allocatable :: cA(:)
  integer(C_INT)             :: amB, contrdepthB
  real(C_DOUBLE)             :: B(3)
  real(C_DOUBLE), allocatable :: alphaB(:)
  real(C_DOUBLE), allocatable :: cB(:)
  integer(C_INT)             :: amC, contrdepthC
  real(C_DOUBLE)             :: C(3)
  real(C_DOUBLE), allocatable :: alphaC(:)
  real(C_DOUBLE), allocatable :: cC(:)
  integer(C_INT) :: info, ipl, jpl
  integer(C_INT) :: shls(2)
  real(C_DOUBLE), allocatable :: env_local_erf(:)
  real(C_DOUBLE), allocatable :: env_local(:)
  real(dp)             :: alphapp
  logical              :: element_has_ecp
  integer, parameter :: LIBCINT_PTR_RINV_ZETA = 7
  integer :: ie, iloc
  real(dp), allocatable :: h_tmp(:, :)
  !=====

  allocate(h_tmp, MOLD=h_ecp)

#if defined(HAVE_LIBCINT)
  write(stdout, '(/,a)') ' Setup nucleus-electron part of the Hamiltonian (LIBCINT)'
#else
  call die('setup_nucleus_gth_analytic: GTH pseudo potentials need LIBCINT')
#endif

  if( PRESENT(atom_list) ) then
    write(stdout, '(1x,a,i5,a)') 'Only calculate the contribution from ', SIZE(atom_list), ' nucleus/nuclei'
  end if

  h_ecp(:, :) = 0.0_dp

  do icenter=1, ncenter_nuclei
    ! Skip the contribution if icenter is not contained in the list
    if( PRESENT(atom_list) ) then
      if( ALL(atom_list(:) /= icenter ) ) cycle
    end if

    ! MPI parallelization over ECP centers
    if( MODULO(icenter - 1, world%nproc) /= world%rank ) cycle

    element_has_ecp = .FALSE.
    do ie=1, nelement_ecp
      if( ABS( element_ecp(ie) - zatom(icenter) ) < 1.0e-5_dp ) then
        element_has_ecp = .TRUE.
        exit
      end if
    end do
    if( .NOT. element_has_ecp ) cycle

    C(:) = xatom(:, icenter)

    h_tmp(:, :) = 0.0_dp

    allocate(env_local, SOURCE=basis%LIBCINT_env)
    allocate(env_local_erf, SOURCE=basis%LIBCINT_env)
    call set_rinv_origin_libcint(xatom(:, icenter), env_local)
    call set_rinv_origin_libcint(xatom(:, icenter), env_local_erf)
    alphapp = 1.0_dp / SQRT(2.0_dp) / ecp(ie)%gth_rpploc
    ! LIBCINT needs the square since the input is the Gaussian distribution exponent
    env_local_erf(LIBCINT_PTR_RINV_ZETA+1) =  alphapp**2
    env_local(LIBCINT_PTR_RINV_ZETA+1)     =  0.0_dp

    do jshell=1, basis%nshell
      lj      = basis%shell(jshell)%am
      nj_cart = number_basis_function_am('CART', lj)
      nj      = number_basis_function_am(basis%gaussian_type, lj)
      jbf1    = basis%shell(jshell)%istart
      jbf2    = basis%shell(jshell)%iend


      call set_libint_shell(basis%shell(jshell), amB, contrdepthB, B, alphaB, cB)

      do ishell=jshell, basis%nshell
        li      = basis%shell(ishell)%am
        ni_cart = number_basis_function_am('CART', li)
        ni      = number_basis_function_am(basis%gaussian_type, li)
        ibf1    = basis%shell(ishell)%istart
        ibf2    = basis%shell(ishell)%iend

        call set_libint_shell(basis%shell(ishell), amA, contrdepthA, A, alphaA, cA)

        allocate(array_cart(ni_cart * nj_cart))
        allocate(array_cart_C(ni_cart * nj_cart))
        array_cart(:) = 0.0_dp


#if defined(HAVE_LIBCINT)
        shls(1) = jshell-1  ! C convention starts with 0
        shls(2) = ishell-1  ! C convention starts with 0
        ! add erf potential
        info = cint1e_rinv_cart(array_cart_C, shls, basis%LIBCINT_atm, basis%LIBCINT_natm, &
                                basis%LIBCINT_bas, basis%LIBCINT_nbas, env_local_erf)
        array_cart(:) = array_cart(:) - zvalence(icenter) * array_cart_C(:)

        ! remove full Coulomb potential
        info = cint1e_rinv_cart(array_cart_C, shls, basis%LIBCINT_atm, basis%LIBCINT_natm, &
                                basis%LIBCINT_bas, basis%LIBCINT_nbas, env_local)
        array_cart(:) = array_cart(:) + zvalence(icenter) * array_cart_C(:)

        deallocate(array_cart_C)

        do iloc=1, ecp(ie)%gth_nloc
          nk_cart = number_basis_function_am('CART', 2*iloc-2)
          allocate(array_cart_C(ni_cart * nj_cart * nk_cart))
          allocate(array_cart_Ctmp(nk_cart, ni_cart * nj_cart))
          amC = 2*iloc - 2
          contrdepthC = 1
          allocate(cC(contrdepthC), alphaC(contrdepthC))
          cC(1) = ecp(ie)%gth_cipp(iloc) / ecp(ie)%gth_rpploc**amC
          alphaC(1) = alphapp**2

          call libcint_overlap_3center(amA, contrdepthA, A, alphaA, cA, &
                             amB, contrdepthB, B, alphaB, cB, &
                             amC, contrdepthC, C, alphaC, cC, &
                             array_cart_C)
          array_cart_Ctmp(:, :) = RESHAPE( array_cart_C(:) , [nk_cart, ni_cart*nj_cart])
          select case(amc)
          case(0)
            array_cart(:) = array_cart(:) + array_cart_Ctmp(1, :)
          case(2) ! r**2 = x**2 + y**2 + z**2
            array_cart(:) = array_cart(:) + array_cart_Ctmp(1, :)
            array_cart(:) = array_cart(:) + array_cart_Ctmp(4, :)
            array_cart(:) = array_cart(:) + array_cart_Ctmp(6, :)
          case(4) ! r**4 = x**4 + y**4 + z**4 + 2 x**2 * y**2 + 2 * x**2 * z**2 + 2 y**2 * z**2
            array_cart(:) = array_cart(:) + array_cart_Ctmp( 1, :)
            array_cart(:) = array_cart(:) + array_cart_Ctmp(11, :)
            array_cart(:) = array_cart(:) + array_cart_Ctmp(15, :)
            array_cart(:) = array_cart(:) + array_cart_Ctmp( 4, :) * 2.0_dp
            array_cart(:) = array_cart(:) + array_cart_Ctmp( 6, :) * 2.0_dp
            array_cart(:) = array_cart(:) + array_cart_Ctmp(13, :) * 2.0_dp
          case(6)  ! r**6 = too long to write
            array_cart(:) = array_cart(:) + array_cart_Ctmp( 1, :)
            array_cart(:) = array_cart(:) + array_cart_Ctmp(22, :)
            array_cart(:) = array_cart(:) + array_cart_Ctmp(28, :)
            array_cart(:) = array_cart(:) + array_cart_Ctmp(13, :) * 6.0_dp
            array_cart(:) = array_cart(:) + array_cart_Ctmp( 4, :) * 3.0_dp
            array_cart(:) = array_cart(:) + array_cart_Ctmp( 6, :) * 3.0_dp
            array_cart(:) = array_cart(:) + array_cart_Ctmp(11, :) * 3.0_dp
            array_cart(:) = array_cart(:) + array_cart_Ctmp(15, :) * 3.0_dp
            array_cart(:) = array_cart(:) + array_cart_Ctmp(24, :) * 3.0_dp
            array_cart(:) = array_cart(:) + array_cart_Ctmp(26, :) * 3.0_dp
          end select
          deallocate(cC, alphaC)
          deallocate(array_cart_C)
          deallocate(array_cart_Ctmp)
        end do

#endif


        call transform_libint_to_molgw(basis%gaussian_type, li, lj, array_cart, matrix)

        h_tmp(ibf1:ibf2, jbf1:jbf2) = matrix(:, :)
        h_tmp(jbf1:jbf2, ibf1:ibf2) = TRANSPOSE(matrix(:, :))
        deallocate(array_cart, matrix)
      end do ! ishell

    end do !jshell

    deallocate(env_local)
    deallocate(env_local_erf)

    h_ecp(:, :) = h_ecp(:, :) + h_tmp(:, :)

  end do ! icenter

  call world%sum(h_ecp)

  deallocate(h_tmp)

end subroutine setup_nucleus_gth_local


!=========================================================================
! Non-local part of the GTH pseudopotentials
!
subroutine setup_nucleus_gth_nonlocal(basis, h_ecp, atom_list)

  type(basis_set), intent(in) :: basis
  real(dp), intent(out)       :: h_ecp(:, :)
  integer, intent(in), optional :: atom_list(:)
  !=====
  integer :: icenter, ie, il, li, lj, jbf, jbf1, jbf2, ibf, ijpl
  integer :: ni, ni_cart, nj, nj_cart, jshell
  logical :: element_has_ecp
  real(dp), allocatable :: h_tmp(:, :)
  real(dp), allocatable :: matrix(:, :)
  real(dp), allocatable :: proj_i(:, :, :)

  real(C_DOUBLE), allocatable :: array_cart(:)
  real(C_DOUBLE), allocatable :: array_cart_C(:)
  integer(C_INT)              :: amB, contrdepthB
  real(C_DOUBLE)              :: B(3)
  real(C_DOUBLE), allocatable :: alphaB(:)
  real(C_DOUBLE), allocatable :: cB(:)
  integer(C_INT)              :: amC, contrdepthC
  real(C_DOUBLE)              :: C(3)
  real(C_DOUBLE), allocatable :: alphaC(:)
  real(C_DOUBLE), allocatable :: cC(:)
  integer(C_INT) :: info, ipl, jpl
  integer(C_INT) :: shls(2)
  !=====


!TODO FBFB clean up this mess
#if 0
  block
    !FBFB
    integer, parameter :: nang = 302
    integer, parameter :: nrad = 8000
    real(dp) :: x1(nang)
    real(dp) :: y1(nang)
    real(dp) :: z1(nang)
    real(dp) :: w1(nang)
    integer :: n1, ir, iang
    real(dp) :: rr(nrad), r(3), rB, rC
    real(dp) :: gth_rl, dr, integral, proj, bfr(3), rtmp, alpha
    real(dp) :: integralx, integraly, integralz

    dr = 0.0025d0
    n1 = nang
    call ld0302(x1, y1, z1, w1, n1)
    write(*,*) 'W1 norm', SUM(w1)
    do ir=1, nrad
      rr(ir) = ir * dr
    end do

    ! Projector definition
    C = [0.0d0, 0.0d0, 0.0d0]
    li = 1
    ipl = 2
    gth_rl = 0.2d0

    amC = li
    if( amC > 0 ) call die('not coded')
    contrdepthC = 1
    allocate(cC(contrdepthC), alphaC(contrdepthC))
    alphaC(1) = 1.0_dp / ( 2.0_dp * gth_rl**2 )
    cC(1) = SQRT( 2.0_dp / GAMMA(li + (4.0_dp * ipl - 1.0_dp) / 2.0_dp) ) &
                  / gth_rl**( li + (4.0_dp * ipl - 1.0_dp) /2.0_dp )
    write(*,*) 'projector normalization factor', cC(1)

    integral = 0.0d0
    do ir=1, nrad
      do iang=1, nang
        proj = cC(1) * rr(ir)**(li+2*(ipl-1)) * EXP( -0.5d0 * rr(ir)**2 / gth_rl**2)
        integral = integral + w1(iang) * dr * rr(ir)**2 * proj**2
      end do
    end do
    write(*,*) 'Projector normalization:'
    write(*,*) 'li, ipl, gth_rl, should be 1.00 ?'
    write(*,*) li, ipl, gth_rl, integral

    !
    ! basis function definition
    !

    !
    ! get shell: jshell
    !
    !jshell = 1 ! s orbital on atom 1
    !jshell = 2 ! p orbital on atom 1
    !jshell = 3 ! s orbital on atom 2
    jshell = 4 ! p orbital on atom 2

    call set_libint_shell(basis%shell(jshell), amB, contrdepthB, B, alphaB, cB)
    lj = amB
    write(*,*) 'FBFB get shell', amB, contrdepthB
    write(*,*) 'FBFB get shell', B(:), alphaB(:), cB(:)


    write(*,*) 'basis function: position, angmom, alpha', B(:), lj, alphaB(1)
    integralx = 0.0d0
    integraly = 0.0d0
    integralz = 0.0d0
    do ir=1, nrad
      do iang=1, nang
        r(1) = rr(ir) * x1(iang)
        r(2) = rr(ir) * y1(iang)
        r(3) = rr(ir) * z1(iang)
        rB = NORM2(r(:) - B(:))
        bfr(:) = cB(1) * (r(:) - B(:))**lj * EXP( -alphaB(1) * rB**2 )
        integralx = integralx + w1(iang) * dr * rr(ir)**2 * bfr(1)**2 * 4.0d0 * pi
        integraly = integraly + w1(iang) * dr * rr(ir)**2 * bfr(2)**2 * 4.0d0 * pi
        integralz = integralz + w1(iang) * dr * rr(ir)**2 * bfr(3)**2 * 4.0d0 * pi
      end do
    end do
    write(*,*) 'Px, Py, Pz normalization'
    write(*,*) lj, B(:), alphaB(:), integralx
    write(*,*) lj, B(:), alphaB(:), integraly
    write(*,*) lj, B(:), alphaB(:), integralz


    !==============================
    write(*,*) '===== projector application on basis function'
    write(*,*) 'basis function: position, angmom, alpha', B(:), lj, alphaB(:)
    write(*,*) 'projector function: position, angmom, gth_rl, ipl', C(:), li, ipl, gth_rl
    integralx = 0.0d0
    integraly = 0.0d0
    integralz = 0.0d0
    do ir=1, nrad
      do iang=1, nang
        r(1) = rr(ir) * x1(iang)
        r(2) = rr(ir) * y1(iang)
        r(3) = rr(ir) * z1(iang)
        rB = NORM2(r(:) - B(:))
        rC = NORM2(r(:) - C(:))
        proj   = cC(1) * rC**(li+2*(ipl-1)) * EXP( -0.5d0 * rC**2 / gth_rl**2)
        bfr(:) = cB(1) * (r(:)-B(:))**lj * EXP( -alphaB(1) * rB**2 )
        integralx = integralx + w1(iang) * dr * rr(ir)**2 * bfr(1) * proj * 4.0d0 * pi / SQRT(4.0d0 * pi)
        integraly = integraly + w1(iang) * dr * rr(ir)**2 * bfr(2) * proj * 4.0d0 * pi / SQRT(4.0d0 * pi)
        integralz = integralz + w1(iang) * dr * rr(ir)**2 * bfr(3) * proj * 4.0d0 * pi / SQRT(4.0d0 * pi)
      end do
    end do
    write(*,*) '========================================'
    write(*,*) lj, B(:), alphaB(:), integralx
    write(*,*) lj, B(:), alphaB(:), integraly
    write(*,*) lj, B(:), alphaB(:), integralz
    write(*,*) '========================================'

    write(*,*) 'analytic'
    ni_cart = number_basis_function_am('CART', li)
    nj_cart = number_basis_function_am('CART', lj)
    allocate(array_cart_C(ni_cart * nj_cart))
    allocate(array_cart(ni_cart * nj_cart))
    call libcint_gth_projector(amB, contrdepthB, B, alphaB, cB, &
                               amC, contrdepthC, C, alphaC, cC, &
                               ipl, array_cart_C)
    array_cart(:) = array_cart_C(:)
    call transform_libint_to_molgw_gth_projector(basis%gaussian_type, li, lj, array_cart, matrix)

    write(*,*) 'analytic', array_cart_C(:)
    write(*,*) 'analytic after transform', matrix(:)

    deallocate(cC, alphaC)
    deallocate(cB, alphaB)
    deallocate(array_cart)
    deallocate(array_cart_C)
    deallocate(matrix)

    stop "ENOUGH"
  end block
#endif

  allocate(h_tmp, MOLD=h_ecp)
  h_ecp(:, :) = 0.0_dp

  do icenter=1, ncenter_nuclei
    ! MPI parallelization over ECP centers
    if( MODULO(icenter - 1, world%nproc) /= world%rank ) cycle
    ! Skip the contribution if icenter is not contained in the list
    if( PRESENT(atom_list) ) then
      if( ALL(atom_list(:) /= icenter ) ) cycle
    end if

    element_has_ecp = .FALSE.
    do ie=1, nelement_ecp
      if( ABS( element_ecp(ie) - zatom(icenter) ) < 1.0e-5_dp ) then
        element_has_ecp = .TRUE.
        exit
      end if
    end do
    if( .NOT. element_has_ecp ) cycle

    C(:) = xatom(:, icenter)

    h_tmp(:, :) = 0.0_dp

    do il=1, ecp(ie)%gth_nl
      li      = il - 1
      ni      = number_basis_function_am('PURE', li)
      ni_cart = number_basis_function_am('CART', li)
      allocate(proj_i(basis%nbf, ni, ecp(ie)%gth_npl(il)))

      do ipl=1, ecp(ie)%gth_npl(il)

        amC = li
        contrdepthC = 1
        allocate(cC(contrdepthC), alphaC(contrdepthC))
        alphaC(1) = 1.0_dp / ( 2.0_dp * ecp(ie)%gth_rl(il)**2 )
        ! Normalization factor from HGH PRB 58, 3641 (1998)
        cC(1) = SQRT( 2.0_dp / GAMMA(li + (4.0_dp * ipl - 1.0_dp) / 2.0_dp) ) &
                  / ecp(ie)%gth_rl(il)**( li + (4.0_dp * ipl - 1.0_dp) /2.0_dp )

        do jshell=1, basis%nshell
          lj      = basis%shell(jshell)%am
          nj_cart = number_basis_function_am('CART', lj)
          nj      = number_basis_function_am(basis%gaussian_type, lj)
          jbf1    = basis%shell(jshell)%istart
          jbf2    = basis%shell(jshell)%iend

          call set_libint_shell(basis%shell(jshell), amB, contrdepthB, B, alphaB, cB)



          allocate(array_cart(ni_cart * nj_cart))
          allocate(array_cart_C(ni_cart * nj_cart))

#if defined(HAVE_LIBCINT)
          call libcint_gth_projector(amB, contrdepthB, B, alphaB, cB, &
                                     amC, contrdepthC, C, alphaC, cC, &
                                     ipl, array_cart_C)

          array_cart(:) = array_cart_C(:)
#endif
          call transform_libcint_to_molgw_gth_projector(basis%gaussian_type, li, lj, array_cart, matrix)


          proj_i(jbf1:jbf2, :, ipl) = matrix(:, :)

          deallocate(array_cart, array_cart_C, matrix)
        end do ! jshell

        deallocate(cC, alphaC)
      end do ! ipl

      ijpl = 0
      do ipl=1, ecp(ie)%gth_npl(il)
        do jpl=ipl, ecp(ie)%gth_npl(il)
          ijpl = ijpl + 1
          if( ipl == jpl ) then
            call DSYRK('L', 'N', basis%nbf, ni, ecp(ie)%gth_hijl(ijpl, il), proj_i(:, :, ipl), basis%nbf, &
                       1.0_dp, h_tmp, basis%nbf)
          else
            call DSYR2K('L', 'N', basis%nbf, ni, ecp(ie)%gth_hijl(ijpl, il), proj_i(:, :, ipl), basis%nbf, &
                        proj_i(:, :, jpl), basis%nbf, 1.0_dp, h_tmp, basis%nbf)
          end if
        end do
      end do

      deallocate(proj_i)

    end do ! il

    call matrix_lower_to_full(h_tmp)

    h_ecp(:, :) = h_ecp(:, :) + h_tmp(:, :)

  end do ! icenter

  call world%sum(h_ecp)

  deallocate(h_tmp)

end subroutine setup_nucleus_gth_nonlocal


!=========================================================================
! Calculate ( \alpha | V_ecp - Z/r | \beta )
!
subroutine recalc_nucleus_ecp(basis, basis_t, basis_p, hamiltonian_nucleus, atom_list)
  type(basis_set), intent(in) :: basis, basis_t, basis_p
  real(dp), intent(inout)     :: hamiltonian_nucleus(basis%nbf, basis%nbf)
  integer, intent(in), optional :: atom_list(:)
  !=====
  !=====

  ! Check if there are some ECP
  if( nelement_ecp == 0 ) return


  call timer_ecp%start()

  select case(ecp(1)%ecp_format)
  case(ECP_GTH)
    call recalc_nucleus_ecp_analytic(basis, basis_t, basis_p, hamiltonian_nucleus)
  case default
    call recalc_nucleus_ecp_quadrature(basis, basis_t, basis_p, hamiltonian_nucleus)
  end select

  call dump_out_matrix(.FALSE., '=== ECP Nucleus potential contribution ===', hamiltonian_nucleus)


  call timer_ecp%stop()

end subroutine recalc_nucleus_ecp

!=========================================================================
! Calculate ( \alpha | V_ecp - Z/r | \beta ) with a real space quadrature
!
subroutine recalc_nucleus_ecp_quadrature(basis, basis_t, basis_p, hamiltonian_nucleus)
  type(basis_set), intent(in) :: basis, basis_t, basis_p
  real(dp), intent(inout)     :: hamiltonian_nucleus(basis%nbf, basis%nbf)
  !=====
  integer              :: ibf, jbf
  integer              :: icenter
  integer              :: iecp
  integer              :: iproj, nproj, iproj_TT
  integer              :: mm
  real(dp)             :: rr(3)
  real(dp)             :: basis_function_r(basis%nbf)
  integer              :: iradial
  integer              :: i1, n1
  real(dp)             :: xtmp, phi, cos_theta
  real(dp)             :: wxa(nradial_ecp), xa(nradial_ecp)
  real(dp)             :: w1(nangular_ecp), x1(nangular_ecp), y1(nangular_ecp), z1(nangular_ecp)
  real(dp), allocatable :: int_fixed_r(:, :)
  real(dp), external    :: real_spherical_harmonics
  integer              :: necp, ie
  logical              :: element_has_ecp
  real(dp), allocatable :: vr(:), ur(:)
  real(dp), allocatable :: kb(:, :)
  real(dp)             :: hamiltonian_ecp(basis%nbf, basis%nbf)
  real(dp), allocatable :: hamiltonian_kb(:, :)
  !=====

  hamiltonian_ecp(:, :) = 0.0_dp

  n1 = nangular_ecp
  select case(nangular_ecp)
  case(6)
    call ld0006(x1, y1, z1, w1, n1)
  case(14)
    call ld0014(x1, y1, z1, w1, n1)
  case(26)
    call ld0026(x1, y1, z1, w1, n1)
  case(38)
    call ld0038(x1, y1, z1, w1, n1)
  case(50)
    call ld0050(x1, y1, z1, w1, n1)
  case(74)
    call ld0074(x1, y1, z1, w1, n1)
  case(86)
    call ld0086(x1, y1, z1, w1, n1)
  case(110)
    call ld0110(x1, y1, z1, w1, n1)
  case(146)
    call ld0146(x1, y1, z1, w1, n1)
  case(170)
    call ld0170(x1, y1, z1, w1, n1)
  case(230)
    call ld0230(x1, y1, z1, w1, n1)
  case(302)
    call ld0302(x1, y1, z1, w1, n1)
  case(434)
    call ld0434(x1, y1, z1, w1, n1)
  case default
    write(stdout, *) 'grid points: ', nangular_ecp
    call die('setup_nucleus_ecp_quadrature: Lebedev grid is not available')
  end select

  if( ANY(ecp(:)%ecp_format==ECP_PSP6) .OR. ANY(ecp(:)%ecp_format==ECP_PSP8) ) then
    if( .NOT. allocated(hamiltonian_kb) ) then
      allocate(hamiltonian_kb(basis%nbf, basis%nbf))
      hamiltonian_kb(:, :) = 0.0_dp
    end if
  end if

  do icenter=1, natom
    element_has_ecp = .FALSE.
    do ie=1, nelement_ecp
      if( ABS( element_ecp(ie) - zatom(icenter) ) < 1.0e-5_dp ) then
        element_has_ecp = .TRUE.
        exit
      end if
    end do

    if( .NOT. element_has_ecp ) cycle

    necp = ecp(ie)%necp


    select case(ecp(ie)%ecp_format)
    case(ECP_PSP6, ECP_PSP8)
      do iradial=1, nradial_ecp
        xa(iradial)  = ecp(ie)%rad(iradial)
        if(iradial == 1) then
          wxa(iradial) = ecp(ie)%rad(iradial+1)-ecp(ie)%rad(iradial)
        else
          wxa(iradial) = 0.5_dp * ( ecp(ie)%rad(iradial+1)-ecp(ie)%rad(iradial-1) )
        end if
      end do
    case default
      do iradial=1, nradial_ecp
        xtmp = ( iradial - 0.5_dp ) / REAL(nradial_ecp, dp)
        xa(iradial)   = -5.0_dp * log( 1.0_dp - xtmp**3)
        wxa(iradial)  = 3.0_dp * 5.0_dp * xtmp**2 / ( 1.0_dp - xtmp**3 ) / REAL(nradial_ecp, dp)
      end do
    end select

    nproj = 0
    do iecp=1, necp
      if( ecp(ie)%lk(iecp) /= -1 ) then   ! -1 encodes a local component
        nproj = nproj + number_basis_function_am('PURE', ecp(ie)%lk(iecp))
      end if
    end do
    select case(ecp(ie)%ecp_format)
    case(ECP_PSP6)
      allocate(vr(necp), ur(necp))
      allocate(kb(basis%nbf, nproj))
      kb(:, :) = 0.0_dp
    case(ECP_PSP8)
      allocate(vr(necp))
      allocate(kb(basis%nbf, nproj))
      kb(:, :) = 0.0_dp
    case(ECP_NWCHEM)
      allocate(int_fixed_r(basis%nbf, nproj))
    end select


    do iradial=1, nradial_ecp
      if( MODULO(iradial-1, world%nproc) /= world%rank ) cycle

      ! avoid x=0, divergence in the local component and 0 weight anyway
      if( ABS(xa(iradial)) < 1.0e-10_dp ) cycle

      select case(ecp(ie)%ecp_format)
      case(ECP_PSP6, ECP_PSP8)
        vr(:) = ecp(ie)%vpspll(iradial, :)
        if( ALLOCATED(ur) ) then
          ur(:) = ecp(ie)%wfll(iradial, :)
        end if
        ! remove the Coulomb part for the local part: it is treated in the regular routine setup_nucleus
        do iecp=1, necp
          if( ecp(ie)%lk(iecp) == -1 ) then   ! -1 encodes a local component
            vr(iecp) = vr(iecp) + zvalence(icenter) /  xa(iradial)
          end if
        end do
      end select

      if( ALLOCATED(int_fixed_r) ) int_fixed_r(:, :) = 0.0_dp
      do i1=1, nangular_ecp
        rr(1) = xa(iradial) * x1(i1) + xatom(1, icenter)
        rr(2) = xa(iradial) * y1(i1) + xatom(2, icenter)
        rr(3) = xa(iradial) * z1(i1) + xatom(3, icenter)
        call calculate_basis_functions_r(basis, rr, basis_function_r)

        cos_theta = z1(i1)
        phi       = ATAN2(y1(i1), x1(i1))

        iproj = 0
        iproj_TT = 0
        do iecp=1, necp

          !
          ! Treat the local potential:
          !
          if( ecp(ie)%lk(iecp) == -1 ) then
            select case(ecp(ie)%ecp_format)
            case(ECP_NWCHEM)
              ! <P|1/R|P> contribution
              call DSYR('L', basis_p%nbf, w1(i1) * 4.0_dp * pi * wxa(iradial) * xa(iradial)**2 * ecp(ie)%dk(iecp) &
                         * EXP( -ecp(ie)%zetak(iecp) * xa(iradial)**2 ) * xa(iradial)**(ecp(ie)%nk(iecp)-2), &
                         basis_function_r(basis_t%nbf+1:basis%nbf), 1, &
                         hamiltonian_ecp(basis_t%nbf+1:basis%nbf, basis_t%nbf+1:basis%nbf), basis_t%nbf+1)
              ! <T|1/R|P> contribution
              call DGER(basis_t%nbf, basis_p%nbf, w1(i1) * 4.0_dp * pi * wxa(iradial) * xa(iradial)**2 * ecp(ie)%dk(iecp) &
                         * EXP( -ecp(ie)%zetak(iecp) * xa(iradial)**2 ) * xa(iradial)**(ecp(ie)%nk(iecp)-2), &
                         basis_function_r(1:basis_t%nbf), 1, basis_function_r(basis_t%nbf+1:basis%nbf), 1, &
                         hamiltonian_ecp(1:basis_t%nbf, basis_t%nbf+1:basis%nbf), basis_t%nbf)
            case(ECP_PSP6, ECP_PSP8)
              ! <P|1/R|P> contribution
              call DSYR('L', basis_p%nbf, w1(i1) * 4.0_dp * pi * wxa(iradial) * xa(iradial)**2 * vr(iecp), &
                         basis_function_r(basis_t%nbf+1:basis%nbf), 1, &
                         hamiltonian_ecp(basis_t%nbf+1:basis%nbf, basis_t%nbf+1:basis%nbf), basis_t%nbf+1)
              ! <T|1/R|P> contribution
              call DGER(basis_t%nbf, basis_p%nbf, w1(i1) * 4.0_dp * pi * wxa(iradial) * xa(iradial)**2 * vr(iecp), &
                         basis_function_r(1:basis_t%nbf), 1, basis_function_r(basis_t%nbf+1:basis%nbf), 1, &
                         hamiltonian_ecp(1:basis_t%nbf, basis_t%nbf+1:basis%nbf), basis_t%nbf)
            end select
          else
            !
            ! non local case
            !
            select case(ecp(ie)%ecp_format)
            case(ECP_NWCHEM)
              do mm=-ecp(ie)%lk(iecp), ecp(ie)%lk(iecp)
                iproj = iproj + 1
                ! <P|1/R|P> and <T|1/R|P> contribution
                int_fixed_r(basis_t%nbf+1:, iproj) = int_fixed_r(basis_t%nbf+1:, iproj) + basis_function_r(basis_t%nbf+1:) &
                                          * real_spherical_harmonics(ecp(ie)%lk(iecp), mm, cos_theta, phi) &
                                             * w1(i1) * 4.0_dp * pi
                ! <T|1/R|P> contribution
                int_fixed_r(:basis_t%nbf, iproj) = int_fixed_r(:basis_t%nbf, iproj) + basis_function_r(:basis_t%nbf) &
                                          * real_spherical_harmonics(ecp(ie)%lk(iecp), mm, cos_theta, phi) &
                                             * w1(i1) * 4.0_dp * pi
              end do
            case(ECP_PSP6)
              do mm=-ecp(ie)%lk(iecp), ecp(ie)%lk(iecp)
                iproj = iproj + 1
                ! <P|1/R|P> and <T|1/R|P> contribution
                kb(basis_t%nbf+1:, iproj) = kb(basis_t%nbf+1:, iproj) + basis_function_r(basis_t%nbf+1:) &
                                  * real_spherical_harmonics(ecp(ie)%lk(iecp), mm, cos_theta, phi) &
                                     * w1(i1) * 4.0_dp * pi *  wxa(iradial) * xa(iradial) &
                                         * vr(iecp) * ur(iecp)
                ! <T|1/R|P> contribution
                kb(:basis_t%nbf, iproj) = kb(:basis_t%nbf, iproj) + basis_function_r(:basis_t%nbf) &
                                  * real_spherical_harmonics(ecp(ie)%lk(iecp), mm, cos_theta, phi) &
                                     * w1(i1) * 4.0_dp * pi *  wxa(iradial) * xa(iradial) &
                                         * vr(iecp) * ur(iecp)
              end do
            case(ECP_PSP8)
              do mm=-ecp(ie)%lk(iecp), ecp(ie)%lk(iecp)
                iproj = iproj + 1
                ! <P|1/R|P> and <T|1/R|P> contribution
                kb(basis_t%nbf+1:, iproj) = kb(basis_t%nbf+1:, iproj) + basis_function_r(basis_t%nbf+1:) &
                                  * real_spherical_harmonics(ecp(ie)%lk(iecp), mm, cos_theta, phi) &
                                     * w1(i1) * 4.0_dp * pi *  wxa(iradial) * xa(iradial) &
                                         * vr(iecp)
                ! <T|1/R|P> contribution
                kb(:basis_t%nbf, iproj) = kb(:basis_t%nbf, iproj) + basis_function_r(:basis_t%nbf) &
                                  * real_spherical_harmonics(ecp(ie)%lk(iecp), mm, cos_theta, phi) &
                                     * w1(i1) * 4.0_dp * pi *  wxa(iradial) * xa(iradial) &
                                         * vr(iecp)
              end do
            end select
          end if

        end do ! iecp
      end do ! (theta, phi) points

      ! non-local ECP contribution
      if( ecp(ie)%ecp_format == ECP_NWCHEM ) then
        iproj = 0
        do iecp=1, necp
          if( ecp(ie)%lk(iecp) /= -1 ) then
            do mm=-ecp(ie)%lk(iecp), ecp(ie)%lk(iecp)
              iproj = iproj + 1
              ! <P|1/R|P> contribution
              call DSYR('L', basis_p%nbf, wxa(iradial) * xa(iradial)**2 * ecp(ie)%dk(iecp) &
                         * EXP( -ecp(ie)%zetak(iecp) *xa(iradial)**2 ) * xa(iradial)**(ecp(ie)%nk(iecp)-2), &
                         int_fixed_r(basis_t%nbf+1:basis%nbf, iproj), 1, &
                         hamiltonian_ecp(basis_t%nbf+1:basis%nbf, basis_t%nbf+1:basis%nbf), basis_p%nbf)

              ! <T|1/R|P> contribution
              call DGER(basis_t%nbf, basis_p%nbf, wxa(iradial) * xa(iradial)**2 * ecp(ie)%dk(iecp) &
                         * EXP( -ecp(ie)%zetak(iecp) *xa(iradial)**2 ) * xa(iradial)**(ecp(ie)%nk(iecp)-2), &
                         int_fixed_r(1:basis_t%nbf, iproj), 1, int_fixed_r(basis_t%nbf+1, iproj), 1, &
                         hamiltonian_ecp(1:basis_t%nbf, basis_t%nbf+1:basis%nbf), basis_t%nbf)
            end do
          end if
        end do
      end if
    end do  ! iradial


    ! non-local numerical grid contribution
    select case(ecp(ie)%ecp_format)
    case(ECP_PSP6, ECP_PSP8)
      call world%sum(kb)
      iproj = 0
      do iecp=1, necp
        if( ecp(ie)%lk(iecp) /= -1 ) then
          do mm=-ecp(ie)%lk(iecp), ecp(ie)%lk(iecp)
            iproj = iproj + 1
            ! <P|1/R|P> contribution
            call DSYRK('L', 'N', basis_p%nbf, 1, ecp(ie)%ekb(iecp), kb(basis_t%nbf+1:, iproj), basis_p%nbf, &
                        1.0_dp, hamiltonian_kb(basis_t%nbf+1:, basis_t%nbf+1:), basis_p%nbf)
            ! <T|1/R|P> contribution
            call DGEMM('N', 'T', basis_t%nbf, basis_p%nbf, 1, ecp(ie)%ekb(iecp), kb(:basis_t%nbf, iproj), basis_t%nbf, &
                       kb(basis_t%nbf+1:,iproj), basis_p%nbf, 1.0_dp, hamiltonian_kb(:basis_t%nbf, basis_t%nbf+1:), basis_t%nbf)
          end do
        end if
      end do
    end select

    ! symmetrizing the <P|1/R|P> contribution
    if( ALLOCATED(hamiltonian_kb) ) then
      do jbf = basis_t%nbf+1, basis%nbf
         do ibf = jbf+1, basis%nbf
            hamiltonian_ecp(jbf, ibf) = hamiltonian_ecp(ibf, jbf)
            hamiltonian_kb(jbf, ibf)  = hamiltonian_kb(ibf, jbf)
         end do
      end do
    else
      do jbf = basis_t%nbf+1, basis%nbf
         do ibf = jbf+1, basis%nbf
            hamiltonian_ecp(jbf, ibf) = hamiltonian_ecp(ibf, jbf)
         end do
      end do
    end if

    ! symmetrizing the <T|1/R|P> contribution
    if( ALLOCATED(hamiltonian_kb) ) then
      do jbf = basis_t%nbf+1, basis%nbf
         do ibf = 1, basis_t%nbf
            hamiltonian_ecp(jbf, ibf) = hamiltonian_ecp(ibf, jbf)
            hamiltonian_kb(jbf, ibf)  = hamiltonian_kb(ibf, jbf)
         end do
      end do
    else
      do jbf = basis_t%nbf+1, basis%nbf
         do ibf = 1, basis_t%nbf
            hamiltonian_ecp(jbf, ibf) = hamiltonian_ecp(ibf, jbf)
         end do
      end do
    end if

    if( ALLOCATED(kb) ) deallocate(kb)
    if( ALLOCATED(int_fixed_r) ) deallocate(int_fixed_r)
    if( ALLOCATED(ur) ) deallocate(ur)
    if( ALLOCATED(vr) ) deallocate(vr)

  end do ! icenter

  call world%sum(hamiltonian_ecp)

  hamiltonian_nucleus(:, :) = hamiltonian_nucleus(:, :) + hamiltonian_ecp(:, :)
  if( ALLOCATED(hamiltonian_kb) ) then
    hamiltonian_nucleus(:, :) = hamiltonian_nucleus(:, :) + hamiltonian_kb(:, :)
    deallocate(hamiltonian_kb)
  end if

end subroutine recalc_nucleus_ecp_quadrature


!=========================================================================
! Calculate ( \alpha | V_ecp - Z/r | \beta ) with an analytic formula for GTH pseudos
!
subroutine recalc_nucleus_ecp_analytic(basis, basis_t, basis_p, hamiltonian_nucleus)
  type(basis_set), intent(in) :: basis, basis_t, basis_p
  real(dp), intent(inout)     :: hamiltonian_nucleus(basis%nbf, basis%nbf)
  !=====
  integer              :: ishell, jshell, iglobal, jglobal
  integer              :: ibf1, ibf2, jbf1, jbf2
  integer              :: ni, nj, ni_cart, nj_cart, nk_cart, li, lj, il, ibf, jbf, ijpl
  integer              :: niA, njB, niA_cart, njB_cart, liA, ljB
  integer              :: icenter
  real(dp), allocatable :: matrix(:, :)
  real(C_DOUBLE), allocatable        :: array_cart(:)
  real(C_DOUBLE), allocatable        :: array_cart_C(:)
  real(C_DOUBLE), allocatable        :: array_cart_Ctmp(:, :)
  integer(C_INT)             :: amA, contrdepthA
  real(C_DOUBLE)             :: A(3)
  real(C_DOUBLE), allocatable :: alphaA(:)
  real(C_DOUBLE), allocatable :: cA(:)
  integer(C_INT)             :: amB, contrdepthB
  real(C_DOUBLE)             :: B(3)
  real(C_DOUBLE), allocatable :: alphaB(:)
  real(C_DOUBLE), allocatable :: cB(:)
  integer(C_INT)             :: amC, contrdepthC
  real(C_DOUBLE)             :: C(3)
  real(C_DOUBLE), allocatable :: alphaC(:)
  real(C_DOUBLE), allocatable :: cC(:)
  integer(C_INT) :: info, ipl, jpl
  integer(C_INT) :: shls(2)
  real(C_DOUBLE), allocatable :: env_local_erf(:)
  real(C_DOUBLE), allocatable :: env_local(:)
  real(dp)             :: alphapp
  real(dp)             :: hamiltonian_ecp(basis%nbf, basis%nbf)
  real(dp)             :: hamiltonian_tmp(basis%nbf, basis%nbf)
  logical              :: element_has_ecp
  integer, parameter :: LIBCINT_PTR_RINV_ZETA = 7
  integer :: ie, iloc
  real(dp), allocatable :: proj_i(:, :, :)
  real(dp), allocatable :: proj_i_A(:, :, :)
  real(dp), allocatable :: proj_i_B(:, :, :)
  !=====


#if defined(HAVE_LIBCINT)
  write(stdout, '(/,a)') ' Setup nucleus-electron part of the Hamiltonian (LIBCINT)'
#else
  call die('recalc_nucleus_ecp_analytic: GTH pseudo potentials need LIBCINT')
#endif

  hamiltonian_ecp(:, :) = 0.0_dp

  do icenter=1, natom
    ! MPI parallelization over ECP centers
    if( MODULO(icenter-1, world%nproc) /= world%rank ) cycle

    element_has_ecp = .FALSE.
    do ie=1, nelement_ecp
      if( ABS( element_ecp(ie) - zatom(icenter) ) < 1.0e-5_dp ) then
        element_has_ecp = .TRUE.
        exit
      end if
    end do
    if( .NOT. element_has_ecp ) cycle

    C(:) = xatom(:, icenter)
    hamiltonian_tmp(:, :) = 0.0_dp

!================================================================
    !! We firstly calculate the <T|1/R|P> contribution


    !
    ! First, the local part
    !
    allocate(env_local, SOURCE=basis%LIBCINT_env)
    allocate(env_local_erf, SOURCE=basis%LIBCINT_env)
    call set_rinv_origin_libcint(xatom(:, icenter), env_local)
    call set_rinv_origin_libcint(xatom(:, icenter), env_local_erf)
    alphapp = 1.0_dp / SQRT(2.0_dp) / ecp(ie)%gth_rpploc

    env_local_erf(LIBCINT_PTR_RINV_ZETA+1) =  alphapp**2
    env_local(LIBCINT_PTR_RINV_ZETA+1) =  0.0_dp

    hamiltonian_nucleus( :, basis_t%nbf+1: ) = 0.0_dp
    hamiltonian_nucleus( basis_t%nbf+1:, 1:basis_t%nbf ) = 0.0_dp


    do jshell=1, basis_p%nshell
      lj      = basis_p%shell(jshell)%am
      nj_cart = number_basis_function_am('CART', lj)
      nj      = number_basis_function_am(basis_p%gaussian_type, lj)
      jbf1    = basis_p%shell(jshell)%istart + basis_t%nbf
      jbf2    = basis_p%shell(jshell)%iend + basis_t%nbf

      jglobal = basis_t%nshell + jshell

      if( MODULO(jshell-1, world%nproc) /= world%rank ) cycle

      call set_libint_shell(basis_p%shell(jshell), amB, contrdepthB, B, alphaB, cB)


      do ishell=1, basis_t%nshell
        li      = basis_t%shell(ishell)%am
        ni_cart = number_basis_function_am('CART', li)
        ni      = number_basis_function_am(basis_t%gaussian_type, li)
        ibf1    = basis_t%shell(ishell)%istart
        ibf2    = basis_t%shell(ishell)%iend

        ! Equivalent de jblobal
        iglobal = ishell

        call set_libint_shell(basis_t%shell(ishell), amA, contrdepthA, A, alphaA, cA)

        allocate(array_cart(ni_cart*nj_cart))
        allocate(array_cart_C(ni_cart*nj_cart))
        array_cart(:) = 0.0_dp

#if defined(HAVE_LIBCINT)
        shls(1) = iglobal-1 ! C convention starts with 0
        shls(2) = jglobal-1 ! C convention starts with 0

        ! add erf potential
        info = cint1e_rinv_cart(array_cart_C, shls, basis%LIBCINT_atm, basis%LIBCINT_natm, &
                                basis%LIBCINT_bas, basis%LIBCINT_nbas, env_local_erf)
        array_cart(:) = array_cart(:) - zvalence(icenter) * array_cart_C(:)

        ! remove full Coulomb potential
        info = cint1e_rinv_cart(array_cart_C, shls, basis%LIBCINT_atm, basis%LIBCINT_natm, &
                                basis%LIBCINT_bas, basis%LIBCINT_nbas, env_local)
        array_cart(:) = array_cart(:) + zvalence(icenter) * array_cart_C(:)

        deallocate(array_cart_C)

        do iloc=1, ecp(ie)%gth_nloc
          nk_cart = number_basis_function_am('CART', 2*iloc-2)
          allocate(array_cart_C(ni_cart*nj_cart*nk_cart))
          allocate(array_cart_Ctmp(nk_cart, ni_cart*nj_cart))
          amC = 2*iloc - 2
          contrdepthC = 1
          allocate(cC(contrdepthC), alphaC(contrdepthC))
          cC(1) = ecp(ie)%gth_cipp(iloc) / ecp(ie)%gth_rpploc**amC
          alphaC(1) = alphapp**2

          call libcint_overlap_3center(amA, contrdepthA, A, alphaA, cA, &
                             amB, contrdepthB, B, alphaB, cB, &
                             amC, contrdepthC, C, alphaC, cC, &
                             array_cart_C)

          array_cart_Ctmp(:, :) = RESHAPE( array_cart_C(:) , [nk_cart, ni_cart*nj_cart])
          select case(amc)
          case(0)
            array_cart(:) = array_cart(:) + array_cart_Ctmp(1, :)
          case(2) ! r**2 = x**2 + y**2 + z**2
            array_cart(:) = array_cart(:) + array_cart_Ctmp(1, :)
            array_cart(:) = array_cart(:) + array_cart_Ctmp(4, :)
            array_cart(:) = array_cart(:) + array_cart_Ctmp(6, :)
          case(4) ! r**4 = x**4 + y**4 + z**4 + 2 x**2 * y**2 + 2 * x**2 * z**2 + 2 y**2 * z**2
            array_cart(:) = array_cart(:) + array_cart_Ctmp( 1, :)
            array_cart(:) = array_cart(:) + array_cart_Ctmp(11, :)
            array_cart(:) = array_cart(:) + array_cart_Ctmp(15, :)
            array_cart(:) = array_cart(:) + array_cart_Ctmp( 4, :) * 2.0_dp
            array_cart(:) = array_cart(:) + array_cart_Ctmp( 6, :) * 2.0_dp
            array_cart(:) = array_cart(:) + array_cart_Ctmp(13, :) * 2.0_dp
          case(6)  ! r**6 = too long to write
            array_cart(:) = array_cart(:) + array_cart_Ctmp( 1, :)
            array_cart(:) = array_cart(:) + array_cart_Ctmp(22, :)
            array_cart(:) = array_cart(:) + array_cart_Ctmp(28, :)
            array_cart(:) = array_cart(:) + array_cart_Ctmp(13, :) * 6.0_dp
            array_cart(:) = array_cart(:) + array_cart_Ctmp( 4, :) * 3.0_dp
            array_cart(:) = array_cart(:) + array_cart_Ctmp( 6, :) * 3.0_dp
            array_cart(:) = array_cart(:) + array_cart_Ctmp(11, :) * 3.0_dp
            array_cart(:) = array_cart(:) + array_cart_Ctmp(15, :) * 3.0_dp
            array_cart(:) = array_cart(:) + array_cart_Ctmp(24, :) * 3.0_dp
            array_cart(:) = array_cart(:) + array_cart_Ctmp(26, :) * 3.0_dp
          end select
          deallocate(cC, alphaC)
          deallocate(array_cart_C)
          deallocate(array_cart_Ctmp)
        end do

#endif

        call transform_libint_to_molgw(basis%gaussian_type, li, lj, array_cart, matrix)

        hamiltonian_tmp(ibf1:ibf2, jbf1:jbf2) = matrix(:, :)
        hamiltonian_tmp(jbf1:jbf2, ibf1:ibf2) = TRANSPOSE(matrix(:, :))
        deallocate(array_cart, matrix)
      end do ! ishell = jshell,basis_t%nshell


    end do !jshell = 1,basis_p%nshell

    deallocate(env_local)
    deallocate(env_local_erf)

    hamiltonian_ecp(:, :) = hamiltonian_ecp(:, :) + hamiltonian_tmp(:, :)


    !
    ! Second, the non-local part
    !
    hamiltonian_tmp(:, :) = 0.0_dp

    do il=1, ecp(ie)%gth_nl
      li      = il -1
      ni      = number_basis_function_am('PURE', li)
      ni_cart = number_basis_function_am('CART', li)
      allocate(proj_i_A(basis_t%nbf, ni, ecp(ie)%gth_npl(il)))
      allocate(proj_i_B(basis_p%nbf, ni, ecp(ie)%gth_npl(il)))

      do ipl=1, ecp(ie)%gth_npl(il)

        amC = li
        contrdepthC = 1
        allocate(cC(contrdepthC), alphaC(contrdepthC))
        alphaC(1) = 1.0_dp / ( 2.0_dp * ecp(ie)%gth_rl(il)**2 )
        ! Normalization factor from HGH PRB 58, 3641 (1998)
        cC(1) = SQRT( 2.0_dp / GAMMA(li+(4.0_dp*ipl-1.0_dp)/2.0_dp) ) / ecp(ie)%gth_rl(il)**(li+(4.0_dp*ipl-1.0_dp)/2.0_dp)

        do jshell=1, basis_p%nshell ! loop for B
          ljB      = basis_p%shell(jshell)%am
          njB_cart = number_basis_function_am('CART', ljB)
          njB      = number_basis_function_am(basis_p%gaussian_type, ljB)
          jbf1     = basis_p%shell(jshell)%istart + basis_t%nbf
          jbf2     = basis_p%shell(jshell)%iend + basis_t%nbf

          call set_libint_shell(basis_p%shell(jshell), amB, contrdepthB, B, alphaB, cB)

          allocate(array_cart(ni_cart*njB_cart))
          allocate(array_cart_C(ni_cart*njB_cart))

#if defined(HAVE_LIBCINT)
          call libcint_gth_projector(amB, contrdepthB, B, alphaB, cB, &
                                     amC, contrdepthC, C, alphaC, cC, &
                                     ipl, array_cart_C)
          array_cart(:) = array_cart_C(:)
#endif

          call transform_libcint_to_molgw_gth_projector(basis_p%gaussian_type, ljB, li, array_cart, matrix)

          proj_i_B(jbf1 - basis_t%nbf:jbf2 - basis_t%nbf, :, ipl) = matrix(:, :)
          deallocate(array_cart, array_cart_C)
        end do ! end loop for B

        do ishell=1, basis_t%nshell ! loop for A
          liA      = basis_t%shell(ishell)%am
          niA_cart = number_basis_function_am('CART', liA)
          niA      = number_basis_function_am(basis_t%gaussian_type, liA)
          ibf1     = basis_t%shell(ishell)%istart
          ibf2     = basis_t%shell(ishell)%iend

          call set_libint_shell(basis_t%shell(ishell), amA, contrdepthA, A, alphaA, cA)

          allocate(array_cart(niA_cart*ni_cart))
          allocate(array_cart_C(niA_cart*ni_cart))

#if defined(HAVE_LIBCINT)

          call libcint_gth_projector(amA, contrdepthA, A, alphaA, cA, &
                                     amC, contrdepthC, C, alphaC, cC, &
                                     ipl, array_cart_C)
          array_cart(:) = array_cart_C(:)
#endif
  
          call transform_libcint_to_molgw_gth_projector(basis_t%gaussian_type, liA, li, array_cart, matrix)

          proj_i_A(ibf1:ibf2, :, ipl) = matrix(:, :)

          deallocate(array_cart, array_cart_C)
        end do ! end loop for A


       deallocate(array_cart, array_cart_C, matrix)

      deallocate(cC, alphaC)

      end do ! ipl


      do ipl = 1, ecp(ie)%gth_npl(il)
        call DGEMM('N', 'T', basis_t%nbf, basis_p%nbf, ni, ecp(ie)%gth_hijl(ipl, il), &
                    proj_i_A(:, :, ipl), basis_t%nbf, proj_i_B(:, :, ipl), basis_p%nbf, &
                    1.0_dp, hamiltonian_tmp(1:basis_t%nbf, basis_t%nbf+1:basis_t%nbf+basis_p%nbf), basis_t%nbf)
      end do

      deallocate(proj_i)

    end do ! il


    ! Symmetrize lower to full
    do jbf=1, basis_t%nbf
      do ibf=basis_t%nbf + 1, basis%nbf
        hamiltonian_tmp(jbf, ibf) = hamiltonian_tmp(ibf, jbf)
      end do
    end do

    hamiltonian_ecp(:, :) = hamiltonian_ecp(:, :) + hamiltonian_tmp(:, :)


!================================================================
    !! We secondly calculate the <P|1/R|P> contribution


    !
    ! First, the local part
    !
    C(:) = xatom(:, icenter)
    hamiltonian_tmp(:, :) = 0.0_dp


    allocate(env_local, SOURCE=basis%LIBCINT_env)
    allocate(env_local_erf, SOURCE=basis%LIBCINT_env)
    call set_rinv_origin_libcint(xatom(:, icenter), env_local)
    call set_rinv_origin_libcint(xatom(:, icenter), env_local_erf)
    alphapp = 1.0_dp / SQRT(2.0_dp) / ecp(ie)%gth_rpploc
    ! LIBCINT needs the square since the input is the Gaussian distribution exponent
    env_local_erf(LIBCINT_PTR_RINV_ZETA+1) =  alphapp**2
    env_local(LIBCINT_PTR_RINV_ZETA+1) =  0.0_dp

    do jshell=1, basis_p%nshell
      lj      = basis_p%shell(jshell)%am
      nj_cart = number_basis_function_am('CART', lj)
      nj      = number_basis_function_am(basis_p%gaussian_type, lj)
      jbf1    = basis_p%shell(jshell)%istart + basis_t%nbf
      jbf2    = basis_p%shell(jshell)%iend + basis_t%nbf

      jglobal = basis_t%nshell + jshell

      call set_libint_shell(basis_p%shell(jshell), amB, contrdepthB, B, alphaB, cB)

      do ishell=jshell, basis_p%nshell
        li      = basis_p%shell(ishell)%am
        ni_cart = number_basis_function_am('CART', li)
        ni      = number_basis_function_am(basis_p%gaussian_type, li)
        ibf1    = basis_p%shell(ishell)%istart + basis_t%nbf
        ibf2    = basis_p%shell(ishell)%iend + basis_t%nbf

        iglobal = basis_t%nshell + ishell

        call set_libint_shell(basis_p%shell(ishell), amA, contrdepthA, A, alphaA, cA)

        allocate(array_cart(ni_cart*nj_cart))
        allocate(array_cart_C(ni_cart*nj_cart))
        array_cart(:) = 0.0_dp


#if defined(HAVE_LIBCINT)
        shls(1) = iglobal-1  ! C convention starts with 0
        shls(2) = jglobal-1  ! C convention starts with 0
        ! add erf potential
        info = cint1e_rinv_cart(array_cart_C, shls, basis%LIBCINT_atm, basis%LIBCINT_natm, &
                                basis%LIBCINT_bas, basis%LIBCINT_nbas, env_local_erf)
        array_cart(:) = array_cart(:) - zvalence(icenter) * array_cart_C(:)

        ! remove full Coulomb potential
        info = cint1e_rinv_cart(array_cart_C, shls, basis%LIBCINT_atm, basis%LIBCINT_natm, &
                                basis%LIBCINT_bas, basis%LIBCINT_nbas, env_local)
        array_cart(:) = array_cart(:) + zvalence(icenter) * array_cart_C(:)

        deallocate(array_cart_C)

        do iloc=1, ecp(ie)%gth_nloc
          nk_cart = number_basis_function_am('CART', 2*iloc-2)
          allocate(array_cart_C(ni_cart*nj_cart*nk_cart))
          allocate(array_cart_Ctmp(nk_cart, ni_cart*nj_cart))
          amC = 2*iloc - 2
          contrdepthC = 1
          allocate(cC(contrdepthC), alphaC(contrdepthC))
          cC(1) = ecp(ie)%gth_cipp(iloc) / ecp(ie)%gth_rpploc**amC
          alphaC(1) = alphapp**2

          call libcint_overlap_3center(amA, contrdepthA, A, alphaA, cA, &
                             amB, contrdepthB, B, alphaB, cB, &
                             amC, contrdepthC, C, alphaC, cC, &
                             array_cart_C)
          array_cart_Ctmp(:, :) = RESHAPE( array_cart_C(:) , [nk_cart, ni_cart*nj_cart])
          select case(amc)
          case(0)
            array_cart(:) = array_cart(:) + array_cart_Ctmp(1, :)
          case(2) ! r**2 = x**2 + y**2 + z**2
            array_cart(:) = array_cart(:) + array_cart_Ctmp(1, :)
            array_cart(:) = array_cart(:) + array_cart_Ctmp(4, :)
            array_cart(:) = array_cart(:) + array_cart_Ctmp(6, :)
          case(4) ! r**4 = x**4 + y**4 + z**4 + 2 x**2 * y**2 + 2 * x**2 * z**2 + 2 y**2 * z**2
            array_cart(:) = array_cart(:) + array_cart_Ctmp( 1, :)
            array_cart(:) = array_cart(:) + array_cart_Ctmp(11, :)
            array_cart(:) = array_cart(:) + array_cart_Ctmp(15, :)
            array_cart(:) = array_cart(:) + array_cart_Ctmp( 4, :) * 2.0_dp
            array_cart(:) = array_cart(:) + array_cart_Ctmp( 6, :) * 2.0_dp
            array_cart(:) = array_cart(:) + array_cart_Ctmp(13, :) * 2.0_dp
          case(6)  ! r**6 = too long to write
            array_cart(:) = array_cart(:) + array_cart_Ctmp( 1, :)
            array_cart(:) = array_cart(:) + array_cart_Ctmp(22, :)
            array_cart(:) = array_cart(:) + array_cart_Ctmp(28, :)
            array_cart(:) = array_cart(:) + array_cart_Ctmp(13, :) * 6.0_dp
            array_cart(:) = array_cart(:) + array_cart_Ctmp( 4, :) * 3.0_dp
            array_cart(:) = array_cart(:) + array_cart_Ctmp( 6, :) * 3.0_dp
            array_cart(:) = array_cart(:) + array_cart_Ctmp(11, :) * 3.0_dp
            array_cart(:) = array_cart(:) + array_cart_Ctmp(15, :) * 3.0_dp
            array_cart(:) = array_cart(:) + array_cart_Ctmp(24, :) * 3.0_dp
            array_cart(:) = array_cart(:) + array_cart_Ctmp(26, :) * 3.0_dp
          end select
          deallocate(cC, alphaC)
          deallocate(array_cart_C)
          deallocate(array_cart_Ctmp)
        end do

#endif


        call transform_libint_to_molgw(basis%gaussian_type, li, lj, array_cart, matrix)

        hamiltonian_tmp(ibf1:ibf2, jbf1:jbf2) = matrix(:, :)
        hamiltonian_tmp(jbf1:jbf2, ibf1:ibf2) = TRANSPOSE(matrix(:, :))
        deallocate(array_cart, matrix)
      end do ! ishell



    end do !jshell

    deallocate(env_local)
    deallocate(env_local_erf)

    hamiltonian_ecp(:, :) = hamiltonian_ecp(:, :) + hamiltonian_tmp(:, :)


    !
    ! Second, the non-local part
    !
    hamiltonian_tmp(:, :) = 0.0_dp

    do il=1, ecp(ie)%gth_nl
      li      = il -1
      ni      = number_basis_function_am('PURE', li)
      ni_cart = number_basis_function_am('CART', li)
      allocate(proj_i_A(basis_t%nbf, ni, ecp(ie)%gth_npl(il)))
      allocate(proj_i_B(basis_p%nbf, ni, ecp(ie)%gth_npl(il)))

      do ipl=1, ecp(ie)%gth_npl(il)

        amC = li
        contrdepthC = 1
        allocate(cC(contrdepthC), alphaC(contrdepthC))
        alphaC(1) = 1.0_dp / ( 2.0_dp * ecp(ie)%gth_rl(il)**2 )
        ! Normalization factor from HGH PRB 58, 3641 (1998)
        cC(1) = SQRT( 2.0_dp / GAMMA(li+(4.0_dp*ipl-1.0_dp)/2.0_dp) ) / ecp(ie)%gth_rl(il)**(li+(4.0_dp*ipl-1.0_dp)/2.0_dp)

        do jshell=1, basis_p%nshell ! loop for B
          ljB      = basis_p%shell(jshell)%am
          njB_cart = number_basis_function_am('CART', ljB)
          njB      = number_basis_function_am(basis_p%gaussian_type, ljB)
          jbf1     = basis_p%shell(jshell)%istart + basis_t%nbf
          jbf2     = basis_p%shell(jshell)%iend + basis_t%nbf

          call set_libint_shell(basis_p%shell(jshell), amB, contrdepthB, B, alphaB, cB)

          allocate(array_cart(ni_cart*njB_cart))
          allocate(array_cart_C(ni_cart*njB_cart))

#if defined(HAVE_LIBCINT)
          call libcint_gth_projector(amB, contrdepthB, B, alphaB, cB, &
                                     amC, contrdepthC, C, alphaC, cC, &
                                     ipl, array_cart_C)
          array_cart(:) = array_cart_C(:)
#endif

          call transform_libcint_to_molgw_gth_projector(basis_p%gaussian_type, ljB, li, array_cart, matrix)

          proj_i_B(jbf1 - basis_t%nbf:jbf2 - basis_t%nbf, :, ipl) = matrix(:, :)

          deallocate(array_cart, array_cart_C)
        end do ! end loop for B

        do ishell=1, basis_p%nshell ! loop for A
          liA      = basis_p%shell(ishell)%am
          niA_cart = number_basis_function_am('CART', liA)
          niA      = number_basis_function_am(basis_p%gaussian_type, liA)
          ibf1     = basis_p%shell(ishell)%istart + basis_t%nbf
          ibf2     = basis_p%shell(ishell)%iend + basis_t%nbf

          call set_libint_shell(basis_p%shell(ishell), amA, contrdepthA, A, alphaA, cA)

          allocate(array_cart(niA_cart*ni_cart))
          allocate(array_cart_C(niA_cart*ni_cart))

#if defined(HAVE_LIBCINT)

          call libcint_gth_projector(amA, contrdepthA, A, alphaA, cA, &
                                     amC, contrdepthC, C, alphaC, cC, &
                                     ipl, array_cart_C)
          array_cart(:) = array_cart_C(:)
#endif

          call transform_libcint_to_molgw_gth_projector(basis_t%gaussian_type, liA, li, array_cart, matrix)

          proj_i_A(ibf1:ibf2, :, ipl) = matrix(:, :)

          deallocate(array_cart, array_cart_C)
        end do ! end loop for A


       deallocate(array_cart, array_cart_C, matrix)

      deallocate(cC, alphaC)

      end do ! ipl
      do ipl = 1, ecp(ie)%gth_npl(il)
        call DGEMM('N', 'T', basis_t%nbf, basis_p%nbf, ni, ecp(ie)%gth_hijl(ipl, il), &
                    proj_i_A(:, :, ipl), basis_t%nbf, proj_i_B(:, :, ipl), basis_p%nbf, &
                    1.0_dp, hamiltonian_tmp(1:basis_t%nbf, basis_t%nbf+1:basis_t%nbf+basis_p%nbf), basis_t%nbf)
      end do

      deallocate(proj_i)

    end do ! il

    ! Symmetrize lower to full
    do jbf=1, basis%nbf
      do ibf=jbf+1, basis%nbf
        hamiltonian_tmp(jbf, ibf) = hamiltonian_tmp(ibf, jbf)
      end do
    end do

    hamiltonian_ecp(:, :) = hamiltonian_ecp(:, :) + hamiltonian_tmp(:, :)
  end do !center


  !
  ! Reduce operation
  call world%sum(hamiltonian_ecp)

  call dump_out_matrix(.FALSE., '=== ECP Nucleus potential contribution ===', hamiltonian_ecp)

  hamiltonian_nucleus(:, :) = hamiltonian_nucleus(:, :) + hamiltonian_ecp(:, :)


end subroutine recalc_nucleus_ecp_analytic


!=========================================================================
! Calculate alpha \sum_I |phi_I> <phi_I|
! where phi_I are orthogonalized projectors
! Warning: Hard-coded for Germanium
!
subroutine setup_pbe_plus_alpha(basis, h_pbea)
  type(basis_set), intent(in)  :: basis
  real(dp), intent(out)        :: h_pbea(:, :)
  !=====
  integer, parameter           :: Z_Ge = 32, Z_H = 1
  type(basis_set)              :: proj
  integer, parameter :: lmax_h  = 0
  integer, parameter :: lmax_ge = 2
  integer, parameter :: ng = 3

  ! STO-3G orbital for H
  real(dp), parameter :: alpha_h(ng, lmax_h + 1) = &
   RESHAPE( [0.3425250914e+01, 0.6239137298e+00, 0.1688554040e+00], [ng, lmax_h+1] )
  real(dp), parameter :: coeff_h(ng, lmax_h + 1) = &
   RESHAPE( [0.1543289673e+00, 0.5353281423e+00, 0.4446345422e+00], [ng, lmax_h+1])
  real(dp), parameter :: alpha_ge(ng, lmax_ge + 1) = &
   RESHAPE( [ 1.80, 1.60, 1.40, 0.12321487, 0.41049002, 1.0, 1.18726471, 4.14752914, 1.0], [ng, lmax_ge + 1] )
  real(dp), parameter :: coeff_ge(ng, lmax_ge + 1) = &
   RESHAPE( [58.43768366, -123.83961231, 66.53001345, 0.17327672, 0.23096316, 0.0, 1.60392155, -0.04369226, 0.0], [ng, lmax_ge + 1])

  real(dp), allocatable :: overlap_proj(:, :), matrix_tmp(:, :), overlap_invsqrt(:, :)
  real(dp), allocatable :: projectors(:, :), projectors_ortho(:, :)
  real(dp), allocatable :: eigenvalue(:)
  real(dp), allocatable :: alpha(:, :), coeff(:, :)
  integer :: jbf, jbf_cart, ishell, icenter, il, iproj
  logical, parameter :: normalized = .TRUE.
  logical, parameter :: orthogonalization = .TRUE.
  integer :: nx, ny, nz, index_in_shell, mm, lmax
  !=====

  call issue_warning('PBE+alpha is hard-coded for Germanium')


  ! Create a fake basis set that contains the projectors
  if( gaussian_type /= 'PURE' ) then
    call die('setup_pbe_plus_alpha: gaussian_type must be pure')
  end if

  proj%nbf           = 0
  proj%nbf_cart      = 0
  proj%nshell        = 0
  proj%gaussian_type = gaussian_type

  !
  ! Loop over basis centers that are Germanium
  !
  do icenter=1, ncenter_basis
    select case(zbasis(icenter))
    case(Z_Ge)
      do il=0, lmax_ge  ! Hard-coded to s, p, d
        proj%nbf_cart = proj%nbf_cart + number_basis_function_am('CART'            , il)
        proj%nbf      = proj%nbf      + number_basis_function_am(proj%gaussian_type, il)
        proj%nshell   = proj%nshell   + 1
      end do
    case(Z_H)
      ! only 1s for H
      proj%nbf_cart = proj%nbf_cart + 1
      proj%nbf      = proj%nbf      + 1
      proj%nshell   = proj%nshell   + 1
    end select
  end do

  allocate(proj%bfc(proj%nbf_cart))
  allocate(proj%bff(proj%nbf))
  allocate(proj%shell(proj%nshell))

  jbf         = 0
  jbf_cart    = 0
  ishell      = 0
  do icenter=1, ncenter_basis
    select case(zbasis(icenter))
    case(Z_Ge)
      lmax = lmax_ge
      allocate(alpha(ng, lmax + 1), coeff(ng, lmax + 1))
      alpha(:, :) = alpha_ge(:, :)
      coeff(:, :) = coeff_ge(:, :)
    case(Z_H)
      lmax = lmax_h
      allocate(alpha(ng, lmax + 1), coeff(ng, lmax + 1))
      alpha(:, :) = alpha_h(:, :)
      coeff(:, :) = coeff_h(:, :)
    end select

    select case(zbasis(icenter))
    case(Z_Ge, Z_H)
      do il=0, lmax
        ishell = ishell + 1

        proj%shell(ishell)%am      = il
        proj%shell(ishell)%icenter = icenter
        proj%shell(ishell)%x0(:)   = xbasis(:, icenter)
        proj%shell(ishell)%v0(:)   = vel_basis(:, icenter)
        proj%shell(ishell)%ng      = ng
        allocate(proj%shell(ishell)%alpha(ng))
        allocate(proj%shell(ishell)%coeff(ng))
        proj%shell(ishell)%istart      = jbf + 1
        proj%shell(ishell)%iend        = jbf + number_basis_function_am(gaussian_type, il)
        proj%shell(ishell)%istart_cart = jbf_cart + 1
        proj%shell(ishell)%iend_cart   = jbf_cart + number_basis_function_am('CART', il)

        proj%shell(ishell)%alpha(:) = alpha(:, il + 1)
        proj%shell(ishell)%coeff(:) = coeff(:, il + 1)



        !
        ! Basis function setup
        !

        !
        ! Ordering of Libint as explained in Kenny et al. J. Comput Chem. 29, 562 (2008).
        !
        nx = il
        ny = 0
        nz = 0
        index_in_shell = 0
        do
          ! Add the new basis function
          jbf_cart = jbf_cart + 1
          index_in_shell = index_in_shell + 1
          call init_basis_function(normalized, ng, nx, ny, nz, icenter, proj%shell(ishell)%x0, proj%shell(ishell)%v0, &
                                   proj%shell(ishell)%alpha, proj%shell(ishell)%coeff, ishell, &
                                   index_in_shell, proj%bfc(jbf_cart))
          if(proj%gaussian_type == 'CART') then
            jbf = jbf + 1
            call init_basis_function(normalized, ng, nx, ny, nz, icenter, proj%shell(ishell)%x0, proj%shell(ishell)%v0, &
                                     proj%shell(ishell)%alpha, proj%shell(ishell)%coeff, ishell, &
                                     index_in_shell, proj%bff(jbf))
          end if

          ! Break the loop when nz is equal to l
          if( nz == il ) exit

          if( nz < il - nx ) then
            ny = ny - 1
            nz = nz + 1
          else
            nx = nx - 1
            ny = il - nx
            nz = 0
          end if

        end do

        index_in_shell = 0
        if(proj%gaussian_type == 'PURE') then
          do mm=-il, il
            jbf = jbf + 1
            index_in_shell = index_in_shell + 1
            call init_basis_function_pure(normalized, ng, il, mm, icenter, proj%shell(ishell)%x0, proj%shell(ishell)%v0, &
                  proj%shell(ishell)%alpha, proj%shell(ishell)%coeff, ishell, &
                  index_in_shell, proj%bff(jbf))
          end do
        end if

        !
        ! Include here the normalization part that does not depend on (nx, ny, nz)
        proj%shell(ishell)%coeff(:) = proj%bfc(jbf_cart-number_basis_function_am(gaussian_type, il)+1)%coeff(:) &
                 * ( 2.0_dp / pi )**0.75_dp * 2.0_dp**il * proj%shell(ishell)%alpha(:)**( 0.25_dp * ( 2.0_dp*il + 3.0_dp ) )

      end do
      deallocate(alpha, coeff)
    end select
  end do


  write(stdout, '(1x,a,i4)') 'Number of projectors: ', proj%nbf

  call init_libcint(proj)

  do ishell=1, proj%nshell
    write(stdout, *) ishell, proj%shell(ishell)%x0(:), proj%shell(ishell)%am
  end do

  allocate(overlap_proj(proj%nbf, proj%nbf))
  call setup_overlap_finite(proj, overlap_proj)

  call dump_out_matrix(.TRUE., 'overlap projectors', overlap_proj, fmt='f6.3')

  ! Orthogonalize the projectors using the S^{-1/2}
  ! First calculate S^{-1/2}
  allocate(eigenvalue(proj%nbf))
  call diagonalize(scf_diago_flavor, overlap_proj, eigenvalue)
  allocate(matrix_tmp, MOLD=overlap_proj)
  allocate(overlap_invsqrt, MOLD=overlap_proj)
  do iproj=1, proj%nbf
    matrix_tmp(:, iproj) = overlap_proj(:, iproj) / SQRT(eigenvalue(iproj))
  end do
  call DGEMM('N', 'T', proj%nbf, proj%nbf, proj%nbf, &
             blas_dp_one, matrix_tmp, proj%nbf, &
                          overlap_proj, proj%nbf, &
             blas_dp_zero, overlap_invsqrt, proj%nbf)

  allocate(projectors(basis%nbf, proj%nbf))
  allocate(projectors_ortho(basis%nbf, proj%nbf))
  call setup_overlap_mixedbasis(basis, proj, projectors)

  ! Second projectors_ortho = projectors * S^{-1/2}
  if( orthogonalization ) then
    call DGEMM('N', 'N', basis%nbf, proj%nbf, proj%nbf, &
               blas_dp_one, projectors, basis%nbf, &
                            overlap_invsqrt, proj%nbf, &
               blas_dp_zero, projectors_ortho, basis%nbf)
  else
    projectors_ortho(:, :) = projectors(:, :)
  end if

  h_pbea(:, :) = 0.0_dp
  do iproj=1, proj%nbf
    ! Only s projectors are applied
    if( proj%bff(iproj)%am == 0 ) then
      call DSYR('L', basis%nbf, pbe_plus_alpha, projectors_ortho(:, iproj), 1, h_pbea(:, :), basis%nbf)
    end if
  end do
  call matrix_lower_to_full(h_pbea)

  write(stdout, '(1x,a,f8.4)')     'Maximum element (eV): ', MAXVAL(h_pbea) * Ha_eV
  write(stdout, '(1x,a,i4,1x,i4)') 'Maximum element location: ', MAXLOC(h_pbea)

  call dump_out_matrix(.TRUE., 'PBE + alpha correction', h_pbea, fmt='f6.3')

  call destroy_libcint(proj)


end subroutine setup_pbe_plus_alpha


end module m_hamiltonian_onebody
!=========================================================================
