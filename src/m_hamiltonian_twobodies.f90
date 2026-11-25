!=========================================================================
! This file is part of MOLGW.
! Author: Fabien Bruneval
!
! This module contains
! the methods to evaluate the Kohn-Sham Hamiltonian
!
!=========================================================================
#include "molgw.h"
module m_hamiltonian_twobodies
  use m_definitions
  use m_timing
  use m_mpi
  use m_scalapack
  use m_warning
  use m_memory
  use m_cart_to_pure
  use m_inputparam
  use m_basis_set
  use m_eri_calculate
  use m_eri_ao_mo
  use m_density_tools
  use m_dft_grid
  use m_libxc_tools
  use m_io
  use m_hamiltonian_tools, only: diagonalize_hamiltonian_scalapack, setup_density_matrix


  implicit none

contains


!=========================================================================
subroutine setup_hartree(p_matrix, hartree_ao, ehartree)
  real(dp), intent(in)  :: p_matrix(:, :, :)
  real(dp), intent(out) :: hartree_ao(:, :)
  real(dp), intent(out) :: ehartree
  !=====
  integer              :: nbf
  integer              :: ibf, jbf, kbf, lbf
  integer(kind=int8)   :: iint
  integer              :: index_ij, index_kl, stride
  real(dp)             :: fact_ij, fact_kl
  !=====

  call timer_hartree%start()
  nbf = SIZE(hartree_ao, DIM=1)

  write(stdout, *) 'Calculate Hartree term using the 8 permutation symmetries'
  hartree_ao(:, :) = 0.0_dp
  !$OMP PARALLEL PRIVATE(index_ij, index_kl, ibf, jbf, kbf, lbf, stride, fact_ij, fact_kl)

#if defined(_OPENMP)
  stride = OMP_GET_NUM_THREADS()
  index_ij = OMP_GET_THREAD_NUM() - stride + 1
#else
  stride = 1
  index_ij = 0
#endif
  index_kl = 1

  ! SCHEDULE(static, 1) should not be modified
  ! else a race competition will occur when performing index_ij = index_ij + stride
  !$OMP DO REDUCTION(+:hartree_ao) SCHEDULE(static, 1)
  do iint=1, nint_4center
    index_ij = index_ij + stride
    do while( index_ij > npair )
      index_kl = index_kl + 1
      index_ij = index_kl + index_ij - npair - 1
    end do

    ibf = index_basis(1, index_ij)
    jbf = index_basis(2, index_ij)
    kbf = index_basis(1, index_kl)
    lbf = index_basis(2, index_kl)

    if( kbf /= lbf ) then
      fact_kl = 2.0_dp
    else
      fact_kl = 1.0_dp
    end if
    if( ibf /= jbf ) then
      fact_ij = 2.0_dp
    else
      fact_ij = 1.0_dp
    end if

    hartree_ao(ibf, jbf) = hartree_ao(ibf, jbf) &
                + eri_4center(iint) * SUM( p_matrix(kbf, lbf, :) ) * fact_kl
    if( ibf /= jbf ) then
      hartree_ao(jbf, ibf) = hartree_ao(jbf, ibf) &
                  + eri_4center(iint) * SUM( p_matrix(kbf, lbf, :) ) * fact_kl
    end if
    if( index_ij /= index_kl ) then
      hartree_ao(kbf, lbf) = hartree_ao(kbf, lbf) &
                 + eri_4center(iint) * SUM( p_matrix(ibf, jbf, :) ) * fact_ij
      if( kbf /= lbf ) then
        hartree_ao(lbf, kbf) = hartree_ao(lbf, kbf) &
                    + eri_4center(iint) * SUM( p_matrix(ibf, jbf, :) ) * fact_ij
      end if
    end if

  end do
  !$OMP END DO

  !$OMP WORKSHARE
  ehartree = 0.5_dp * SUM( hartree_ao(:, :) * SUM( p_matrix(:, :, :), DIM=3) )
  !$OMP END WORKSHARE
  !$OMP END PARALLEL


  call timer_hartree%stop()

end subroutine setup_hartree


!=========================================================================
subroutine setup_hartree_oneshell(basis, p_matrix, hartree_ao, ehartree)
  type(basis_set), intent(inout) :: basis
  real(dp), intent(in)           :: p_matrix(:, :, :)
  real(dp), intent(out)          :: hartree_ao(:, :)
  real(dp), intent(out)          :: ehartree
  !=====
  real(dp), parameter      :: TOL_DENSITY_MATRIX=1.0e-7_dp
  integer                 :: ijshellpair, klshellpair
  integer                 :: ibf, jbf, kbf, lbf
  integer                 :: ishell, jshell, kshell, lshell
  integer                 :: ni, nj, nk, nl
  real(dp)                :: fact
  real(dp), allocatable    :: shell_ijkl(:, :, :, :)
  logical, allocatable     :: skip_shellpair(:)
  real(dp)                :: cost(nshellpair)
  real(dp)                :: cost2(nshellpair)
  real(dp)                :: load(world%nproc)
  integer                 :: shellpair_cpu(nshellpair)
  logical                 :: mask(nshellpair)
  !=====


  call timer_hartree%start()

  write(stdout, *) 'Calculate Hartree term with out-of-core integrals'

  !
  ! Phenomenological formula to evaluate the CPU time for each shell pair
  do klshellpair=1, nshellpair
    kshell = index_shellpair(1, klshellpair)
    lshell = index_shellpair(2, klshellpair)
    nk = number_basis_function_am('CART', basis%shell(kshell)%am )
    nl = number_basis_function_am('CART', basis%shell(lshell)%am )
    cost(klshellpair) =   5.0e-6_dp * ( nk * nl )**1.6   &
                       + 9.0e-4_dp * ( basis%shell(kshell)%ng * basis%shell(lshell)%ng )
  end do
  do klshellpair=1, nshellpair
    cost2(klshellpair) = SUM(cost(1:klshellpair)) * cost(klshellpair)
  end do

  !
  ! Distribute workload among CPUs
  mask(:) = .TRUE.
  load(:) = 0.0_dp
  do klshellpair=1, nshellpair
    ijshellpair = MAXLOC(cost2(:), MASK=mask(:), DIM=1)
    mask(ijshellpair) = .FALSE.
    shellpair_cpu(ijshellpair) = MINLOC(load(:), DIM=1)
    load(shellpair_cpu(ijshellpair)) = load(shellpair_cpu(ijshellpair)) +  cost2(ijshellpair)
  end do

  !
  ! Filter out the low density matrix shells
  !
  allocate(skip_shellpair(nshellpair))
  skip_shellpair(:) = .TRUE.
  do ijshellpair=1, nshellpair
    ishell = index_shellpair(1, ijshellpair)
    jshell = index_shellpair(2, ijshellpair)
    do jbf=basis%shell(jshell)%istart, basis%shell(jshell)%iend
      do ibf=basis%shell(ishell)%istart, basis%shell(ishell)%iend
        if( ANY( ABS(p_matrix(ibf, jbf, :) / spin_fact) > TOL_DENSITY_MATRIX ) ) then
          skip_shellpair(ijshellpair) = .FALSE.
        end if
      end do
    end do
  end do
  write(stdout, '(1x,a,i6,a,i6)') 'Shell pair skipped due to low density matrix screening:', &
                                COUNT( skip_shellpair(:) ), ' / ', nshellpair


  hartree_ao(:, :) = 0.0_dp
  do klshellpair=1, nshellpair
    kshell = index_shellpair(1, klshellpair)
    lshell = index_shellpair(2, klshellpair)
    nk = number_basis_function_am( basis%gaussian_type , basis%shell(kshell)%am )
    nl = number_basis_function_am( basis%gaussian_type , basis%shell(lshell)%am )

    !if( MODULO(klshellpair, world%nproc) /= world%rank ) cycle
    if( shellpair_cpu(klshellpair) - 1 /= world%rank ) cycle

    if( skip_shellpair(klshellpair) ) cycle

    do ijshellpair=1, klshellpair
      ishell = index_shellpair(1, ijshellpair)
      jshell = index_shellpair(2, ijshellpair)
      ni = number_basis_function_am( basis%gaussian_type , basis%shell(ishell)%am )
      nj = number_basis_function_am( basis%gaussian_type , basis%shell(jshell)%am )

      ! I don't know if it is a good idea
      if( skip_shellpair(ijshellpair) ) cycle


      ! Libint ordering is enforced by the shell pair ordering
      call calculate_eri_4center_shell(basis, 0.0_dp, ijshellpair, klshellpair, shell_ijkl)

      fact = 0.50_dp
      if( ishell /= jshell ) fact = fact * 2.0_dp
      if( kshell /= lshell ) fact = fact * 2.0_dp


      do lbf=basis%shell(lshell)%istart, basis%shell(lshell)%iend
        do kbf=basis%shell(kshell)%istart, basis%shell(kshell)%iend
          do jbf=basis%shell(jshell)%istart, basis%shell(jshell)%iend
            do ibf=basis%shell(ishell)%istart, basis%shell(ishell)%iend

              hartree_ao(ibf, jbf) = hartree_ao(ibf, jbf)  &
                                   + SUM(p_matrix(kbf, lbf, :)) * fact                       &
                                      * shell_ijkl(ibf-basis%shell(ishell)%istart+1,       &
                                                   jbf-basis%shell(jshell)%istart+1,       &
                                                   kbf-basis%shell(kshell)%istart+1,       &
                                                   lbf-basis%shell(lshell)%istart+1)
            end do
          end do
        end do
      end do

      if( ijshellpair /= klshellpair ) then
        do lbf=basis%shell(lshell)%istart, basis%shell(lshell)%iend
          do kbf=basis%shell(kshell)%istart, basis%shell(kshell)%iend
            do jbf=basis%shell(jshell)%istart, basis%shell(jshell)%iend
              do ibf=basis%shell(ishell)%istart, basis%shell(ishell)%iend

                hartree_ao(kbf, lbf) = hartree_ao(kbf, lbf)  &
                                     + SUM(p_matrix(ibf, jbf, :)) * fact                       &
                                        * shell_ijkl(ibf-basis%shell(ishell)%istart+1,       &
                                                     jbf-basis%shell(jshell)%istart+1,       &
                                                     kbf-basis%shell(kshell)%istart+1,       &
                                                     lbf-basis%shell(lshell)%istart+1)
              end do
            end do
          end do
        end do
      end if

      deallocate(shell_ijkl)

    end do
  end do


  deallocate(skip_shellpair)


  hartree_ao(:, :) = hartree_ao(:, :) + TRANSPOSE( hartree_ao(:, :) )

  call world%sum(hartree_ao)

  call dump_out_matrix(.FALSE., '=== Hartree contribution ===', hartree_ao)

  ehartree = 0.5_dp*SUM(hartree_ao(:, :)*p_matrix(:, :, 1))
  if( nspin == 2 ) then
    ehartree = ehartree + 0.5_dp*SUM(hartree_ao(:, :)*p_matrix(:, :, 2))
  end if

  call timer_hartree%stop()

end subroutine setup_hartree_oneshell


!=========================================================================
subroutine setup_hartree_ri(p_matrix, hartree_ao, ehartree)
  class(*), intent(in)  :: p_matrix(:, :, :)
  real(dp), intent(out) :: hartree_ao(:, :)
  real(dp), intent(out) :: ehartree
  !=====
  integer              :: nbf
  integer              :: ibf, kbf, lbf
  integer              :: ipair
  real(dp), allocatable :: x_vector(:)
  type(timer), pointer  :: timer_xxdft_hartree
  real(dp), allocatable :: pmat(:)
  !=====

  nbf = SIZE(hartree_ao(:, :), DIM=1)

  select type(p_matrix)
  type is(real(dp))
    timer_xxdft_hartree => timer_hartree
  type is(complex(dp))
    timer_xxdft_hartree => timer_tddft_hartree
  class default
    call die("setup_hartree_ri: p_matrix is neither real nor complex")
  end select

  call timer_xxdft_hartree%start()

  if(.not.calc_type%is_noft) write(stdout, *) 'Calculate Hartree term with Resolution-of-Identity'


  hartree_ao(:, :) = 0.0_dp

  allocate(pmat(npair))
  allocate(x_vector(nauxil_local))

  select type(p_matrix)
  type is(real(dp))
    do ipair=1, npair
      kbf = index_basis(1, ipair)
      lbf = index_basis(2, ipair)
      pmat(ipair) = SUM(p_matrix(kbf, lbf, :)) * 2.0_dp
    end do
  type is(complex(dp))
    do ipair=1, npair
      kbf = index_basis(1, ipair)
      lbf = index_basis(2, ipair)
      ! As all pairs contribute twice for (k, l) and (l, k) and as P is hermitian,
      ! only the real part survives
      pmat(ipair) = SUM(p_matrix(kbf, lbf, :)%re) * 2.0_dp
    end do
  end select

  ! X_P = \sum_{\alpha \beta} P_{\alpha \beta} * ( \alpha \beta | P )
  call DGEMV('T', npair, nauxil_local, 1.0d0, eri_3center, npair, pmat, 1, 0.0d0, x_vector, 1)
  ! v_H_{alpha beta} = \sum_P ( alpha beta | P ) * X_P
  call DGEMV('N', npair, nauxil_local, 1.0d0, eri_3center, npair, x_vector, 1, 0.0d0, pmat, 1)

  !$OMP PARALLEL PRIVATE(kbf, lbf)
  !$OMP DO
  do ipair=1, npair
    kbf = index_basis(1, ipair)
    lbf = index_basis(2, ipair)
    hartree_ao(kbf, lbf) = pmat(ipair)
    hartree_ao(lbf, kbf) = pmat(ipair)
  end do
  !$OMP END DO
  !$OMP END PARALLEL

  ! Do not forget that the eri_3center(ibf, ibf | P ) included a factor 0.50
  do ibf=1, nbf
    hartree_ao(ibf, ibf) = hartree_ao(ibf, ibf) * 2.0_dp
  end do
  deallocate(x_vector, pmat)

  !
  ! Sum up the different contribution from different procs
  call world%sum(hartree_ao)
  hartree_ao(:, :) = hartree_ao(:, :) / REAL(poorman%nproc, dp)

  call dump_out_matrix(.FALSE., '=== Hartree contribution ===', hartree_ao)

  select type(p_matrix)
  type is(real(dp))
    ehartree = 0.5_dp * SUM( hartree_ao(:, :) * SUM(p_matrix(:, :, :), DIM=3) )
  type is(complex(dp))
    ehartree = 0.5_dp * SUM( hartree_ao(:, :) * SUM(REAL(p_matrix(:, :, :), dp), DIM=3) )
  end select


  call timer_xxdft_hartree%stop()

end subroutine setup_hartree_ri


!=========================================================================
! calculate_density_auxilbasis
!
! Find the coefficients of the density expansion in the auxiliary basis
! rho(r) = \sum_I  \phi_I(r) R_I
!
! From the resolution-of-the-identity on the Coulomb metric
! R_I = \sum_J \sum_{\alpha\beta}  P_{\alpha\beta} (\alpha\beta | 1/r12 | J ) ( I | 1/r12 | J )^{-1}
!
!=========================================================================
subroutine calculate_density_auxilbasis(p_matrix, rho_coeff)

  class(*), intent(in)              :: p_matrix(:, :, :)
  real(dp), allocatable, intent(out) :: rho_coeff(:, :)
  !=====
  integer              :: kbf, lbf
  integer              :: ipair, ispin
  real(dp), allocatable :: x_vector(:), y_vector(:), r_vector(:)
  type(timer), pointer  :: timer_xxdft_rhoauxil
  real(dp), allocatable :: pmat(:)
  integer              :: nauxil_kept
  !=====

  select type(p_matrix)
  type is(real(dp))
    timer_xxdft_rhoauxil => timer_rhoauxil
  type is(complex(dp))
    timer_xxdft_rhoauxil => timer_tddft_rhoauxil
  class default
    call die("calculate_density_auxilbasis: p_matrix is neither real nor complex")
  end select

  call timer_xxdft_rhoauxil%start()

  write(stdout, *) 'Calculate Hartree term with Resolution-of-Identity'

  allocate(rho_coeff(nauxil_global, nspin))
  rho_coeff(:, :) = 0.0_dp

  nauxil_kept = SIZE(eri_2center_inv_factor, DIM=2)
  allocate(pmat(npair))
  allocate(x_vector(nauxil_local), r_vector(nauxil_local))
  allocate(y_vector(nauxil_kept))

  do ispin=1, nspin

    select type(p_matrix)
    type is(real(dp))
      do ipair=1, npair
        kbf = index_basis(1, ipair)
        lbf = index_basis(2, ipair)
        pmat(ipair) = p_matrix(kbf, lbf, ispin) * 2.0_dp
      end do
    type is(complex(dp))
      do ipair=1, npair
        kbf = index_basis(1, ipair)
        lbf = index_basis(2, ipair)
        ! As all pairs contribute twice for (k, l) and (l, k) and as P is hermitian,
        ! only the real part survives
        pmat(ipair) = p_matrix(kbf, lbf, ispin)%re * 2.0_dp
      end do
    end select

    ! X_J = \sum_{\alpha \beta} P_{\alpha \beta} * ( \alpha \beta | J )
    call DGEMV('T', npair, nauxil_local, 1.0d0, eri_3center, npair, pmat, 1, 0.0d0, x_vector, 1)

    ! R_I = \sum_J ( I | 1/r12 | J )^{-1} * X_J  with ( I | 1/r12 | J )^{-1} = W * W**T
    ! y_k = \sum_J W_Jk * X_J
    call DGEMV('T', nauxil_local, nauxil_kept, 1.0d0, eri_2center_inv_factor, MAX(1, nauxil_local), &
               x_vector, 1, 0.0d0, y_vector, 1)
    call world%sum(y_vector)
    ! R_I = \sum_k W_Ik * y_k
    call DGEMV('N', nauxil_local, nauxil_kept, 1.0d0, eri_2center_inv_factor, MAX(1, nauxil_local), &
               y_vector, 1, 0.0d0, r_vector, 1)
    rho_coeff(ibf_auxil_g(:), ispin) = r_vector(:)

  end do

  call world%sum(rho_coeff)

  deallocate(x_vector, y_vector, r_vector, pmat)

  call timer_xxdft_rhoauxil%stop()


end subroutine calculate_density_auxilbasis


!=========================================================================
subroutine setup_hartree_genuine_ri(p_matrix, rho_coeff, hartree_ao, ehartree)
  class(*), intent(in)  :: p_matrix(:, :, :)
  real(dp), intent(in)  :: rho_coeff(:, :)
  real(dp), intent(out) :: hartree_ao(:, :)
  real(dp), intent(out) :: ehartree
  !=====
  integer              :: nbf
  integer              :: ibf, kbf, lbf
  integer              :: ipair, iauxil_local, iauxil_global
  type(timer), pointer  :: timer_xxdft_hartree
  real(dp), allocatable :: vh(:)
  real(dp), allocatable :: rho_coeff_local_nospin(:)
  !=====

  if( poorman%nproc > 1 ) call die('setup_hartree_genuine_ri: poorman-parallelization not coded')

  nbf = SIZE(hartree_ao(:, :), DIM=1)

  select type(p_matrix)
  type is(real(dp))
    timer_xxdft_hartree => timer_hartree
  type is(complex(dp))
    timer_xxdft_hartree => timer_tddft_hartree
  class default
    call die("setup_hartree_ri: p_matrix is neither real nor complex")
  end select

  call timer_xxdft_hartree%start()

  write(stdout, *) 'Calculate Hartree term with Resolution-of-Identity-expanded density'

  hartree_ao(:, :) = 0.0_dp

  allocate(vh(npair))
  allocate(rho_coeff_local_nospin(nauxil_local))

  do iauxil_local=1, nauxil_local
    iauxil_global = ibf_auxil_g(iauxil_local)
    rho_coeff_local_nospin(iauxil_local) = SUM(rho_coeff(iauxil_global, :))
  end do

  ! vH_\alpha\beta = \sum_I ( \alpha \beta | 1/r12 | I ) * R_I
  call DGEMV('N', npair, nauxil_local, 1.0d0, eri_3center, npair, rho_coeff_local_nospin, 1, 0.0d0, vh, 1)

  !$OMP PARALLEL PRIVATE(kbf, lbf)
  !$OMP DO
  do ipair=1, npair
    kbf = index_basis(1, ipair)
    lbf = index_basis(2, ipair)
    hartree_ao(kbf, lbf) = vh(ipair)
    hartree_ao(lbf, kbf) = vh(ipair)
  end do
  !$OMP END DO
  !$OMP END PARALLEL

  ! Do not forget that the eri_3center(ibf, ibf | P ) included a factor 0.50
  do ibf=1, nbf
    hartree_ao(ibf, ibf) = hartree_ao(ibf, ibf) * 2.0_dp
  end do
  deallocate(rho_coeff_local_nospin, vh)

  !
  ! Sum up the different contribution from different procs
  call world%sum(hartree_ao)

  call dump_out_matrix(.FALSE., '=== Hartree contribution ===', hartree_ao)

  select type(p_matrix)
  type is(real(dp))
    ehartree = 0.5_dp * SUM( hartree_ao(:, :) * SUM(p_matrix(:, :, :), DIM=3) )
  type is(complex(dp))
    ehartree = 0.5_dp * SUM( hartree_ao(:, :) * SUM(REAL(p_matrix(:, :, :), dp), DIM=3) )
  end select


  call timer_xxdft_hartree%stop()


end subroutine setup_hartree_genuine_ri


!=========================================================================
subroutine setup_exchange(p_matrix, exchange_ao, eexchange)
  real(dp), intent(in)  :: p_matrix(:, :, :)
  real(dp), intent(out) :: exchange_ao(:, :, :)
  real(dp), intent(out) :: eexchange
  !=====
  integer              :: ibf, jbf, kbf, lbf
  integer(kind=int8)   :: iint
  integer              :: index_ik, index_lj, stride
  !=====

  call timer_exchange%start()

  write(stdout, *) 'Calculate Exchange term using the 8 permutation symmetries'
  exchange_ao(:, :, :) = 0.0_dp
  !$OMP PARALLEL PRIVATE(index_ik, index_lj, ibf, jbf,  kbf, lbf, stride)

#if defined(_OPENMP)
  stride = OMP_GET_NUM_THREADS()
  index_ik = OMP_GET_THREAD_NUM() - stride + 1
#else
  stride = 1
  index_ik = 0
#endif
  index_lj = 1

  ! SCHEDULE(static, 1) should not be modified
  ! else a race competition will occur when performing index_ik = index_ik + stride
  !$OMP DO REDUCTION(+:exchange_ao) SCHEDULE(static, 1)
  do iint=1, nint_4center
    index_ik = index_ik + stride
    do while( index_ik > npair )
      index_lj = index_lj + 1
      index_ik = index_lj + index_ik - npair - 1
    end do

    ibf = index_basis(1, index_ik)
    kbf = index_basis(2, index_ik)
    lbf = index_basis(1, index_lj)
    jbf = index_basis(2, index_lj)


    exchange_ao(ibf, jbf, :) = exchange_ao(ibf, jbf, :) &
                  - eri_4center(iint) * p_matrix(kbf, lbf, :) / spin_fact
    if( ibf /= kbf ) then
      exchange_ao(kbf, jbf, :) = exchange_ao(kbf, jbf, :) &
                    - eri_4center(iint) * p_matrix(ibf, lbf, :) / spin_fact
      if( lbf /= jbf ) then
        exchange_ao(kbf, lbf, :) = exchange_ao(kbf, lbf, :) &
                      - eri_4center(iint) * p_matrix(ibf, jbf, :) / spin_fact
      end if
    end if
    if( lbf /= jbf ) then
      exchange_ao(ibf, lbf, :) = exchange_ao(ibf, lbf, :) &
                    - eri_4center(iint) * p_matrix(kbf, jbf, :) / spin_fact
    end if

    if( index_ik /= index_lj ) then
      exchange_ao(lbf, kbf, :) = exchange_ao(lbf, kbf, :) &
                    - eri_4center(iint) * p_matrix(jbf, ibf, :) / spin_fact
      if( ibf /= kbf ) then
        exchange_ao(lbf, ibf, :) = exchange_ao(lbf, ibf, :) &
                      - eri_4center(iint) * p_matrix(jbf, kbf, :) / spin_fact
        if( lbf /= jbf ) then
          exchange_ao(jbf, ibf, :) = exchange_ao(jbf, ibf, :) &
                        - eri_4center(iint) * p_matrix(lbf, kbf, :) / spin_fact
        end if
      end if
      if( lbf /= jbf ) then
        exchange_ao(jbf, kbf, :) = exchange_ao(jbf, kbf, :) &
                      - eri_4center(iint) * p_matrix(lbf, ibf, :) / spin_fact
      end if
    end if

  end do
  !$OMP END DO

  !$OMP WORKSHARE
  eexchange = 0.5_dp * SUM( exchange_ao(:, :, :) * p_matrix(:, :, :) )
  !$OMP END WORKSHARE
  !$OMP END PARALLEL

  call timer_exchange%stop()

end subroutine setup_exchange


!=========================================================================
subroutine setup_exchange_longrange(p_matrix, exchange_ao, eexchange)
  real(dp), intent(in)  :: p_matrix(:, :, :)
  real(dp), intent(out) :: exchange_ao(:, :, :)
  real(dp), intent(out) :: eexchange
  !=====
  integer              :: ibf, jbf, kbf, lbf
  integer(kind=int8)   :: iint
  integer              :: index_ik, index_lj, stride
  !=====

  call timer_exchange%start()

  write(stdout, *) 'Calculate LR-Exchange term using the 8 permutation symmetries'
  exchange_ao(:, :, :) = 0.0_dp
  !$OMP PARALLEL PRIVATE(index_ik, index_lj, ibf, jbf, kbf, lbf, stride)

#if defined(_OPENMP)
  stride = OMP_GET_NUM_THREADS()
  index_ik = OMP_GET_THREAD_NUM() - stride + 1
#else
  stride = 1
  index_ik = 0
#endif
  index_lj = 1

  ! SCHEDULE(static, 1) should not be modified
  ! else a race competition will occur when performing index_ik = index_ik + stride
  !$OMP DO REDUCTION(+:exchange_ao) SCHEDULE(static, 1)
  do iint=1, nint_4center
    index_ik = index_ik + stride
    do while( index_ik > npair )
      index_lj = index_lj + 1
      index_ik = index_lj + index_ik - npair - 1
    end do

    ibf = index_basis(1, index_ik)
    kbf = index_basis(2, index_ik)
    lbf = index_basis(1, index_lj)
    jbf = index_basis(2, index_lj)


    exchange_ao(ibf, jbf, :) = exchange_ao(ibf, jbf, :) &
                  - eri_4center_lr(iint) * p_matrix(kbf, lbf, :) / spin_fact
    if( ibf /= kbf ) then
      exchange_ao(kbf, jbf, :) = exchange_ao(kbf, jbf, :) &
                    - eri_4center_lr(iint) * p_matrix(ibf, lbf, :) / spin_fact
      if( lbf /= jbf ) then
        exchange_ao(kbf, lbf, :) = exchange_ao(kbf, lbf, :) &
                      - eri_4center_lr(iint) * p_matrix(ibf, jbf, :) / spin_fact
      end if
    end if
    if( lbf /= jbf ) then
      exchange_ao(ibf, lbf, :) = exchange_ao(ibf, lbf, :) &
                    - eri_4center_lr(iint) * p_matrix(kbf, jbf, :) / spin_fact
    end if

    if( index_ik /= index_lj ) then
      exchange_ao(lbf, kbf, :) = exchange_ao(lbf, kbf, :) &
                    - eri_4center_lr(iint) * p_matrix(jbf, ibf, :) / spin_fact
      if( ibf /= kbf ) then
        exchange_ao(lbf, ibf, :) = exchange_ao(lbf, ibf, :) &
                      - eri_4center_lr(iint) * p_matrix(jbf, kbf, :) / spin_fact
        if( lbf /= jbf ) then
          exchange_ao(jbf, ibf, :) = exchange_ao(jbf, ibf, :) &
                        - eri_4center_lr(iint) * p_matrix(lbf, kbf, :) / spin_fact
        end if
      end if
      if( lbf /= jbf ) then
        exchange_ao(jbf, kbf, :) = exchange_ao(jbf, kbf, :) &
                      - eri_4center_lr(iint) * p_matrix(lbf, ibf, :) / spin_fact
      end if
    end if

  end do
  !$OMP END DO

  !$OMP WORKSHARE
  eexchange = 0.5_dp * SUM( exchange_ao(:, :, :) * p_matrix(:, :, :) )
  !$OMP END WORKSHARE
  !$OMP END PARALLEL

  call timer_exchange%stop()

end subroutine setup_exchange_longrange


!=========================================================================
! Prepare c_t(istate, ibf) = SQRT( |f_istate| / spin_fact ) * C(ibf, istate) for the exchange
! so that P = C * f * C**T = c_t(1:npos, :)**T * c_t(1:npos, :) - c_t(npos+1:, :)**T * c_t(npos+1:, :)
! (within a factor spin_fact)
!
! Retained states:
!   all the states up to nocc, the highest occupied state
!   + all the states with a significantly negative occupation (e.g. correlated natural occupations)
!
subroutine get_sqrt_occupation_c_matrix(nocc, occupation, c_matrix, npos, c_t)
  integer, intent(in)                :: nocc
  real(dp), intent(in)               :: occupation(:)
  real(dp), intent(in)               :: c_matrix(:, :)
  integer, intent(out)               :: npos
  real(dp), allocatable, intent(out) :: c_t(:, :)
  !=====
  integer              :: nbf, nstate, nneg
  integer              :: istate, ibf, jstate
  integer, allocatable :: index_state(:)
  !=====

  nbf    = SIZE(c_matrix, DIM=1)
  nstate = SIZE(occupation(:))

  allocate(index_state(nstate))
  npos = 0
  do istate=1, nocc
    if( occupation(istate) >= 0.0_dp ) then
      npos = npos + 1
      index_state(npos) = istate
    end if
  end do
  nneg = 0
  do istate=1, nstate
    if( occupation(istate) < 0.0_dp .AND. ( istate <= nocc .OR. occupation(istate) <= -completely_empty ) ) then
      nneg = nneg + 1
      index_state(npos+nneg) = istate
    end if
  end do

  allocate(c_t(npos+nneg, nbf))
  !$OMP PARALLEL DO PRIVATE(jstate)
  do ibf=1, nbf
    do jstate=1, npos+nneg
      c_t(jstate, ibf) = c_matrix(ibf, index_state(jstate)) * SQRT( ABS(occupation(index_state(jstate))) / spin_fact )
    end do
  end do
  !$OMP END PARALLEL DO

  deallocate(index_state)

end subroutine get_sqrt_occupation_c_matrix


!=========================================================================
subroutine setup_exchange_ri(occupation, c_matrix, p_matrix, exchange_ao, eexchange)
  real(dp), intent(in)  :: occupation(:, :)
  real(dp), intent(in)  :: c_matrix(:, :, :)
  real(dp), intent(in)  :: p_matrix(:, :, :)
  real(dp), intent(out) :: exchange_ao(:, :, :)
  real(dp), intent(out) :: eexchange
  !=====
  integer              :: nbf, nstate
  integer              :: ibf, jbf, ispin
  integer              :: nocc, npos, nstate_x
  real(dp), allocatable :: tmp(:, :), c_t(:, :)
  real(dp), allocatable :: bmat(:, :)
  integer              :: ipair, iauxil
  !=====

  call timer_exchange%start()

  write(stdout, *) 'Calculate Exchange term with Resolution-of-Identity'

  exchange_ao(:, :, :) = 0.0_dp

  ! Find highest occupied state
  nocc = get_number_occupied_states(occupation)

  nbf    = SIZE(exchange_ao, DIM=1)
  nstate = SIZE(occupation(:, :), DIM=1)
  allocate(bmat(nbf, nbf))

  do ispin=1, nspin

    ! c_t = SQRT(|f|) * C**T with the positive occupations first (1:npos) and the negative ones last
    call get_sqrt_occupation_c_matrix(nocc, occupation(:, ispin), c_matrix(:, :, ispin), npos, c_t)
    nstate_x = SIZE(c_t, DIM=1)
    allocate(tmp(nstate_x, nbf))

    do iauxil=1, nauxil_local
      if( MODULO( iauxil - 1 , poorman%nproc ) /= poorman%rank ) cycle
      ! Unpack ( \alpha \beta | P ) into a symmetric matrix (diagonal pairs include a factor 0.5)
      bmat(:, :) = 0.0_dp
      !$OMP PARALLEL DO PRIVATE(ibf, jbf)
      do ipair=1, npair
        ibf = index_basis(1, ipair)
        jbf = index_basis(2, ipair)
        bmat(ibf, jbf) = bmat(ibf, jbf) + eri_3center(ipair, iauxil)
        bmat(jbf, ibf) = bmat(jbf, ibf) + eri_3center(ipair, iauxil)
      end do
      !$OMP END PARALLEL DO
      ! tmp_{i \beta} = \sum_\alpha c_t_{i \alpha} * ( \alpha \beta | P )
      call DGEMM('N', 'N', nstate_x, nbf, nbf, 1.0_dp, c_t, nstate_x, bmat, nbf, 0.0_dp, tmp, nstate_x)

      ! Former coding without BLAS:
      ! tmp(:, :) = 0.0_dp
      ! !$OMP PARALLEL PRIVATE(ibf, jbf)
      ! !$OMP DO REDUCTION(+:tmp)
      ! do ipair=1, npair
      !   ibf = index_basis(1, ipair)
      !   jbf = index_basis(2, ipair)
      !   tmp(:, ibf) = tmp(:, ibf) + c_t(:, jbf) * eri_3center(ipair, iauxil)
      !   tmp(:, jbf) = tmp(:, jbf) + c_t(:, ibf) * eri_3center(ipair, iauxil)
      ! end do
      ! !$OMP END DO
      ! !$OMP END PARALLEL
      ! exchange_ao(:, :, ispin) = exchange_ao(:, :, ispin) &
      !                    - MATMUL( TRANSPOSE(tmp(:, :)) , tmp(:, :) ) / spin_fact
      ! C = A^T * A + C
      call DSYRK('L', 'T', nbf, npos, -1.0_dp, tmp(1, 1), nstate_x, 1.0_dp, exchange_ao(1, 1, ispin), nbf)
      ! Negative occupations contribute with the opposite sign
      if( nstate_x > npos ) &
        call DSYRK('L', 'T', nbf, nstate_x - npos, 1.0_dp, tmp(npos+1, 1), nstate_x, 1.0_dp, exchange_ao(1, 1, ispin), nbf)

    end do

    deallocate(c_t)
    deallocate(tmp)
  end do
  deallocate(bmat)


  !
  ! Need to symmetrize exchange_ao
  do ispin=1, nspin
    do ibf=1, nbf
      do jbf=ibf+1, nbf
        exchange_ao(ibf, jbf, ispin) = exchange_ao(jbf, ibf, ispin)
      end do
    end do
  end do
  call world%sum(exchange_ao)

  eexchange = 0.5_dp * SUM( exchange_ao(:, :, :) * p_matrix(:, :, :) )

  call timer_exchange%stop()

end subroutine setup_exchange_ri


!=========================================================================
subroutine setup_exchange_longrange_ri(occupation, c_matrix, p_matrix, exchange_ao, eexchange)
  real(dp), intent(in)  :: occupation(:, :)
  real(dp), intent(in)  :: c_matrix(:, :, :)
  real(dp), intent(in)  :: p_matrix(:, :, :)
  real(dp), intent(out) :: exchange_ao(:, :, :)
  real(dp), intent(out) :: eexchange
  !=====
  integer              :: nbf, nstate
  integer              :: ibf, jbf, ispin
  integer              :: nocc, npos, nstate_x
  real(dp), allocatable :: tmp(:, :), c_t(:, :)
  real(dp), allocatable :: bmat(:, :)
  integer              :: ipair, iauxil
  !=====

  call timer_exchange%start()

  write(stdout, *) 'Calculate LR Exchange term with Resolution-of-Identity'

  exchange_ao(:, :, :) = 0.0_dp

  ! Find highest occupied state
  nocc = get_number_occupied_states(occupation)

  nbf    = SIZE(exchange_ao, DIM=1)
  nstate = SIZE(occupation(:, :), DIM=1)
  allocate(bmat(nbf, nbf))

  do ispin=1, nspin

    ! c_t = SQRT(|f|) * C**T with the positive occupations first (1:npos) and the negative ones last
    call get_sqrt_occupation_c_matrix(nocc, occupation(:, ispin), c_matrix(:, :, ispin), npos, c_t)
    nstate_x = SIZE(c_t, DIM=1)
    allocate(tmp(nstate_x, nbf))

    do iauxil=1, nauxil_local_lr
      if( MODULO( iauxil - 1 , poorman%nproc ) /= poorman%rank ) cycle
      ! Unpack ( \alpha \beta | P ) into a symmetric matrix (diagonal pairs include a factor 0.5)
      bmat(:, :) = 0.0_dp
      !$OMP PARALLEL DO PRIVATE(ibf, jbf)
      do ipair=1, npair
        ibf = index_basis(1, ipair)
        jbf = index_basis(2, ipair)
        bmat(ibf, jbf) = bmat(ibf, jbf) + eri_3center_lr(ipair, iauxil)
        bmat(jbf, ibf) = bmat(jbf, ibf) + eri_3center_lr(ipair, iauxil)
      end do
      !$OMP END PARALLEL DO
      ! tmp_{i \beta} = \sum_\alpha c_t_{i \alpha} * ( \alpha \beta | P )
      call DGEMM('N', 'N', nstate_x, nbf, nbf, 1.0_dp, c_t, nstate_x, bmat, nbf, 0.0_dp, tmp, nstate_x)

      ! Former coding without BLAS:
      ! tmp(:, :) = 0.0_dp
      ! !$OMP PARALLEL PRIVATE(ibf, jbf)
      ! !$OMP DO REDUCTION(+:tmp)
      ! do ipair=1, npair
      !   ibf = index_basis(1, ipair)
      !   jbf = index_basis(2, ipair)
      !   tmp(:, ibf) = tmp(:, ibf) + c_t(:, jbf) * eri_3center_lr(ipair, iauxil)
      !   tmp(:, jbf) = tmp(:, jbf) + c_t(:, ibf) * eri_3center_lr(ipair, iauxil)
      ! end do
      ! !$OMP END DO
      ! !$OMP END PARALLEL
      ! exchange_ao(:,:,ispin) = exchange_ao(:,:,ispin) &
      !                    - MATMUL( TRANSPOSE(tmp(:,:)) , tmp(:,:) ) / spin_fact
      ! C = A^T * A + C
      call DSYRK('L', 'T', nbf, npos, -1.0_dp, tmp(1, 1), nstate_x, 1.0_dp, exchange_ao(1, 1, ispin), nbf)
      ! Negative occupations contribute with the opposite sign
      if( nstate_x > npos ) &
        call DSYRK('L', 'T', nbf, nstate_x - npos, 1.0_dp, tmp(npos+1, 1), nstate_x, 1.0_dp, exchange_ao(1, 1, ispin), nbf)

    end do

    deallocate(c_t)
    deallocate(tmp)
  end do
  deallocate(bmat)


  !
  ! Need to symmetrize exchange_ao
  do ispin=1, nspin
    do ibf=1, nbf
      do jbf=ibf+1, nbf
        exchange_ao(ibf, jbf, ispin) = exchange_ao(jbf, ibf, ispin)
      end do
    end do
  end do
  call world%sum(exchange_ao)

  eexchange = 0.5_dp * SUM( exchange_ao(:, :, :) * p_matrix(:, :, :) )

  call timer_exchange%stop()

end subroutine setup_exchange_longrange_ri


!=========================================================================
subroutine setup_exchange_ri_cmplx(occupation, c_matrix, p_matrix, exchange_ao, eexchange)
  real(dp), intent(in)     :: occupation(:, :)
  complex(dp), intent(in)  :: c_matrix(:, :, :)
  complex(dp), intent(in)  :: p_matrix(:, :, :)
  complex(dp), intent(out) :: exchange_ao(:, :, :)
  real(dp), intent(out)    :: eexchange
  !=====
  integer                 :: nbf, nstate
  integer                 :: nocc
  integer                 :: ibf, jbf, ispin
  complex(dp), allocatable :: tmp_cmplx(:, :), c_t_cmplx(:, :)
  real(dp), allocatable    :: bmat(:, :), c_t_re(:, :), c_t_im(:, :), tmp_re(:, :), tmp_im(:, :)
  integer                 :: ipair, iauxil
  !=====

  call timer_tddft_exchange%start()

  write(stdout, *) 'Calculate Complex Exchange term with Resolution-of-Identity'

  exchange_ao(:, :, :) = (0.0_dp, 0.0_dp)

  ! Find highest occupied state
  nocc = get_number_occupied_states(occupation)

  nbf    = SIZE(exchange_ao, DIM=1)
  nstate = SIZE(occupation(:, :), DIM=1)

  allocate(tmp_cmplx(nocc, nbf))
  allocate(c_t_cmplx(nocc, nbf))
  allocate(bmat(nbf, nbf))
  allocate(c_t_re(nocc, nbf), c_t_im(nocc, nbf), tmp_re(nocc, nbf), tmp_im(nocc, nbf))

  do ispin=1, nspin

    !$OMP PARALLEL DO
    do ibf=1, nbf
      c_t_cmplx(:, ibf) = CONJG( c_matrix(ibf, 1:nocc, ispin) ) * SQRT( occupation(1:nocc, ispin) / spin_fact )
    end do
    !$OMP END PARALLEL DO
    c_t_re(:, :) = REAL(c_t_cmplx(:, :), dp)
    c_t_im(:, :) = AIMAG(c_t_cmplx(:, :))

    do iauxil=1, nauxil_local
      if( MODULO( iauxil - 1 , poorman%nproc ) /= poorman%rank ) cycle
      ! Unpack ( \alpha \beta | P ) into a symmetric matrix (diagonal pairs include a factor 0.5)
      bmat(:, :) = 0.0_dp
      !$OMP PARALLEL DO PRIVATE(ibf, jbf)
      do ipair=1, npair
        ibf = index_basis(1, ipair)
        jbf = index_basis(2, ipair)
        bmat(ibf, jbf) = bmat(ibf, jbf) + eri_3center(ipair, iauxil)
        bmat(jbf, ibf) = bmat(jbf, ibf) + eri_3center(ipair, iauxil)
      end do
      !$OMP END PARALLEL DO
      ! tmp_{i \beta} = \sum_\alpha c_t_{i \alpha} * ( \alpha \beta | P ) for the real and imaginary parts of c_t
      call DGEMM('N', 'N', nocc, nbf, nbf, 1.0_dp, c_t_re, nocc, bmat, nbf, 0.0_dp, tmp_re, nocc)
      call DGEMM('N', 'N', nocc, nbf, nbf, 1.0_dp, c_t_im, nocc, bmat, nbf, 0.0_dp, tmp_im, nocc)
      tmp_cmplx(:, :) = CMPLX(tmp_re(:, :), tmp_im(:, :), dp)

      ! Former coding without BLAS:
      ! tmp_cmplx(:, :) = (0.0_dp, 0.0_dp)
      ! !$OMP PARALLEL PRIVATE(ibf, jbf)
      ! !$OMP DO REDUCTION(+:tmp_cmplx)
      ! do ipair=1, npair
      !   ibf = index_basis(1, ipair)
      !   jbf = index_basis(2, ipair)
      !   tmp_cmplx(:, ibf) = tmp_cmplx(:, ibf) + c_t_cmplx(:, jbf) * eri_3center(ipair, iauxil)
      !   tmp_cmplx(:, jbf) = tmp_cmplx(:, jbf) + c_t_cmplx(:, ibf) * eri_3center(ipair, iauxil)
      ! end do
      ! !$OMP END DO
      ! !$OMP END PARALLEL
      ! exchange_ao(:,:,ispin) = exchange_ao(:,:,ispin) &
      !                    - MATMUL( CONJG(TRANSPOSE(tmp(:,:))) , tmp(:,:) ) / spin_fact
      ! C = A^H * A + C
      call ZHERK('L', 'C', nbf, nocc, -1.0_dp, tmp_cmplx, nocc, 1.0_dp, exchange_ao(1,1,ispin),nbf)

    end do
  end do

  deallocate(c_t_cmplx)
  deallocate(tmp_cmplx)
  deallocate(bmat, c_t_re, c_t_im, tmp_re, tmp_im)


  !
  ! Need to hermitianize exchange_ao
  do ispin=1, nspin
    do ibf=1, nbf
      do jbf=ibf+1, nbf
        exchange_ao(ibf, jbf, ispin) = CONJG( exchange_ao(jbf, ibf, ispin) )
      end do
    end do
  end do
  call world%sum(exchange_ao)

  eexchange = 0.5_dp * REAL( SUM( exchange_ao(:, :, :) * CONJG( p_matrix(:, :, :) ) ) , dp)

  call timer_tddft_exchange%stop()

end subroutine setup_exchange_ri_cmplx

!=========================================================================
subroutine setup_exchange_ri_x2c_1(occupation, c_matrix, exchange_ao)
  real(dp), intent(in)     :: occupation(:, :)
  complex(dp), intent(in)  :: c_matrix(:, :, :)
  complex(dp), intent(out) :: exchange_ao(:, :, :)
  !=====
  integer                 :: nbf, nstate
  integer                 :: nocc
  integer                 :: ibf, jbf, ispin
  complex(dp), allocatable :: tmp_cmplx(:, :), c_t_cmplx(:, :)
  real(dp), allocatable    :: bmat(:, :), c_t_re(:, :), c_t_im(:, :), tmp_re(:, :), tmp_im(:, :)
  integer                 :: ipair, iauxil
  !=====

  call timer_tddft_exchange%start()

  write(stdout, *) 'Calculate X2C Exchange term with Resolution-of-Identity'

  exchange_ao(:, :, :) = (0.0_dp, 0.0_dp)

  ! Find highest occupied state
  nocc = get_number_occupied_states(occupation)

  nbf    = SIZE(exchange_ao, DIM=1)
  nstate = SIZE(occupation(:, :), DIM=1)

  allocate(tmp_cmplx(nocc, nbf))
  allocate(c_t_cmplx(nocc, nbf))
  allocate(bmat(nbf, nbf))
  allocate(c_t_re(nocc, nbf), c_t_im(nocc, nbf), tmp_re(nocc, nbf), tmp_im(nocc, nbf))

  do ispin=1, nspin

    !$OMP PARALLEL DO
    do ibf=1, nbf
      c_t_cmplx(:, ibf) = CONJG( c_matrix(ibf, 1:nocc, ispin) ) * SQRT( occupation(1:nocc, ispin) / spin_fact )
    end do
    !$OMP END PARALLEL DO
    c_t_re(:, :) = REAL(c_t_cmplx(:, :), dp)
    c_t_im(:, :) = AIMAG(c_t_cmplx(:, :))

    do iauxil=1, nauxil_local
      if( MODULO( iauxil - 1 , poorman%nproc ) /= poorman%rank ) cycle
      ! Unpack ( \alpha \beta | P ) into a symmetric matrix (diagonal pairs include a factor 0.5)
      bmat(:, :) = 0.0_dp
      !$OMP PARALLEL DO PRIVATE(ibf, jbf)
      do ipair=1, npair
        ibf = index_basis(1, ipair)
        jbf = index_basis(2, ipair)
        bmat(ibf, jbf) = bmat(ibf, jbf) + eri_3center(ipair, iauxil)
        bmat(jbf, ibf) = bmat(jbf, ibf) + eri_3center(ipair, iauxil)
      end do
      !$OMP END PARALLEL DO
      ! tmp_{i \beta} = \sum_\alpha c_t_{i \alpha} * ( \alpha \beta | P ) for the real and imaginary parts of c_t
      call DGEMM('N', 'N', nocc, nbf, nbf, 1.0_dp, c_t_re, nocc, bmat, nbf, 0.0_dp, tmp_re, nocc)
      call DGEMM('N', 'N', nocc, nbf, nbf, 1.0_dp, c_t_im, nocc, bmat, nbf, 0.0_dp, tmp_im, nocc)
      tmp_cmplx(:, :) = CMPLX(tmp_re(:, :), tmp_im(:, :), dp)

      ! Former coding without BLAS:
      ! tmp_cmplx(:, :) = (0.0_dp, 0.0_dp)
      ! !$OMP PARALLEL PRIVATE(ibf, jbf)
      ! !$OMP DO REDUCTION(+:tmp_cmplx)
      ! do ipair=1, npair
      !   ibf = index_basis(1, ipair)
      !   jbf = index_basis(2, ipair)
      !   tmp_cmplx(:, ibf) = tmp_cmplx(:, ibf) + c_t_cmplx(:, jbf) * eri_3center(ipair, iauxil)
      !   tmp_cmplx(:, jbf) = tmp_cmplx(:, jbf) + c_t_cmplx(:, ibf) * eri_3center(ipair, iauxil)
      ! end do
      ! !$OMP END DO
      ! !$OMP END PARALLEL
      ! exchange_ao(:,:,ispin) = exchange_ao(:,:,ispin) &
      !                    - MATMUL( CONJG(TRANSPOSE(tmp(:,:))) , tmp(:,:) ) / spin_fact
      ! C = A^H * A + C
      call ZHERK('L', 'C', nbf, nocc, -1.0_dp, tmp_cmplx, nocc, 1.0_dp, exchange_ao(1,1,ispin),nbf)

    end do
  end do

  deallocate(c_t_cmplx)
  deallocate(tmp_cmplx)
  deallocate(bmat, c_t_re, c_t_im, tmp_re, tmp_im)


  !
  ! Need to hermitianize exchange_ao
  do ispin=1, nspin
    do ibf=1, nbf
      do jbf=ibf+1, nbf
        exchange_ao(ibf, jbf, ispin) = CONJG( exchange_ao(jbf, ibf, ispin) )
      end do
    end do
  end do
  call world%sum(exchange_ao)

  call timer_tddft_exchange%stop()

end subroutine setup_exchange_ri_x2c_1

!=========================================================================
subroutine setup_exchange_ri_x2c_2(occupation, c_matrix, exchange_ao)
  real(dp), intent(in)     :: occupation(:, :)
  complex(dp), intent(in)  :: c_matrix(:, :, :)
  complex(dp), intent(out) :: exchange_ao(:, :, :)
  !=====
  integer                 :: nbf, nstate
  integer                 :: nocc
  integer                 :: ibf, jbf, ispin, jspin
  complex(dp), allocatable :: tmp_cmplx1(:, :), c_t_cmplx1(:, :)
  complex(dp), allocatable :: tmp_cmplx2(:, :), c_t_cmplx2(:, :)
  real(dp), allocatable    :: bmat(:, :), tmp_re(:, :), tmp_im(:, :)
  complex(dp), allocatable :: exchange_tmp(:, :)
  real(dp), allocatable    :: c_t_re1(:, :), c_t_im1(:, :), c_t_re2(:, :), c_t_im2(:, :)
  integer                 :: ipair, iauxil
  !=====

  call timer_tddft_exchange%start()

  exchange_ao(:, :, :) = (0.0_dp, 0.0_dp)

  ! Find highest occupied state
  nocc = get_number_occupied_states(occupation)

  nbf    = SIZE(exchange_ao, DIM=1)
  nstate = SIZE(occupation(:, :), DIM=1)

  allocate(tmp_cmplx1(nocc, nbf))
  allocate(c_t_cmplx1(nocc, nbf))
  allocate(tmp_cmplx2(nocc, nbf))
  allocate(c_t_cmplx2(nocc, nbf))
  allocate(bmat(nbf, nbf), tmp_re(nocc, nbf), tmp_im(nocc, nbf), exchange_tmp(nbf, nbf))
  allocate(c_t_re1(nocc, nbf), c_t_im1(nocc, nbf), c_t_re2(nocc, nbf), c_t_im2(nocc, nbf))

  do ispin=1, nspin

    jspin=nspin-(ispin-1)

    !$OMP PARALLEL DO
    do ibf=1, nbf
      c_t_cmplx1(:, ibf) = CONJG( c_matrix(ibf, 1:nocc, ispin) ) * SQRT( occupation(1:nocc, ispin) / spin_fact )
      c_t_cmplx2(:, ibf) = CONJG( c_matrix(ibf, 1:nocc, jspin) ) * SQRT( occupation(1:nocc, jspin) / spin_fact )
    end do
    !$OMP END PARALLEL DO
    c_t_re1(:, :) = REAL(c_t_cmplx1(:, :), dp)
    c_t_im1(:, :) = AIMAG(c_t_cmplx1(:, :))
    c_t_re2(:, :) = REAL(c_t_cmplx2(:, :), dp)
    c_t_im2(:, :) = AIMAG(c_t_cmplx2(:, :))

    exchange_tmp(:, :) = (0.0_dp, 0.0_dp)
    do iauxil=1, nauxil_local
      if( MODULO( iauxil - 1 , poorman%nproc ) /= poorman%rank ) cycle
      ! Unpack ( \alpha \beta | P ) into a symmetric matrix (diagonal pairs include a factor 0.5)
      bmat(:, :) = 0.0_dp
      !$OMP PARALLEL DO PRIVATE(ibf, jbf)
      do ipair=1, npair
        ibf = index_basis(1, ipair)
        jbf = index_basis(2, ipair)
        bmat(ibf, jbf) = bmat(ibf, jbf) + eri_3center(ipair, iauxil)
        bmat(jbf, ibf) = bmat(jbf, ibf) + eri_3center(ipair, iauxil)
      end do
      !$OMP END PARALLEL DO
      ! tmp_{i \beta} = \sum_\alpha c_t_{i \alpha} * ( \alpha \beta | P ) for the real and imaginary parts of c_t
      call DGEMM('N', 'N', nocc, nbf, nbf, 1.0_dp, c_t_re1, nocc, bmat, nbf, 0.0_dp, tmp_re, nocc)
      call DGEMM('N', 'N', nocc, nbf, nbf, 1.0_dp, c_t_im1, nocc, bmat, nbf, 0.0_dp, tmp_im, nocc)
      tmp_cmplx1(:, :) = CMPLX(tmp_re(:, :), tmp_im(:, :), dp)
      call DGEMM('N', 'N', nocc, nbf, nbf, 1.0_dp, c_t_re2, nocc, bmat, nbf, 0.0_dp, tmp_re, nocc)
      call DGEMM('N', 'N', nocc, nbf, nbf, 1.0_dp, c_t_im2, nocc, bmat, nbf, 0.0_dp, tmp_im, nocc)
      tmp_cmplx2(:, :) = CMPLX(tmp_re(:, :), tmp_im(:, :), dp)
      ! Sigma_x = Sigma_x - tmp1**H * tmp2
      call ZGEMM('C', 'N', nbf, nbf, nocc, (-1.0_dp, 0.0_dp), tmp_cmplx1, nocc, tmp_cmplx2, nocc, &
                 (1.0_dp, 0.0_dp), exchange_tmp, nbf)

      ! Former coding without BLAS:
      ! tmp_cmplx1(:, :) = (0.0_dp, 0.0_dp)
      ! tmp_cmplx2(:, :) = (0.0_dp, 0.0_dp)
      ! !$OMP PARALLEL PRIVATE(ibf, jbf)
      ! !$OMP DO REDUCTION(+:tmp_cmplx1, tmp_cmplx2)
      ! do ipair=1, npair
      !   ibf = index_basis(1, ipair)
      !   jbf = index_basis(2, ipair)
      !   tmp_cmplx1(:, ibf) = tmp_cmplx1(:, ibf) + c_t_cmplx1(:, jbf) * eri_3center(ipair, iauxil)
      !   tmp_cmplx1(:, jbf) = tmp_cmplx1(:, jbf) + c_t_cmplx1(:, ibf) * eri_3center(ipair, iauxil)
      !   tmp_cmplx2(:, ibf) = tmp_cmplx2(:, ibf) + c_t_cmplx2(:, jbf) * eri_3center(ipair, iauxil)
      !   tmp_cmplx2(:, jbf) = tmp_cmplx2(:, jbf) + c_t_cmplx2(:, ibf) * eri_3center(ipair, iauxil)
      ! end do
      ! !$OMP END DO
      ! !$OMP END PARALLEL
      ! exchange_ao(:, :, ispin) = exchange_ao(:, :, ispin) &
      !                    - MATMUL( CONJG(TRANSPOSE(tmp_cmplx1(:, :))) , tmp_cmplx2(:, :) )

    end do
    exchange_ao(:, :, ispin) = exchange_ao(:, :, ispin) + exchange_tmp(:, :)
  end do

  deallocate(c_t_cmplx1)
  deallocate(tmp_cmplx1)
  deallocate(c_t_cmplx2)
  deallocate(tmp_cmplx2)
  deallocate(bmat, tmp_re, tmp_im, c_t_re1, c_t_im1, c_t_re2, c_t_im2, exchange_tmp)


  call world%sum(exchange_ao)

  call timer_tddft_exchange%stop()

end subroutine setup_exchange_ri_x2c_2


!=========================================================================
subroutine setup_exchange_longrange_ri_cmplx(occupation, c_matrix, p_matrix, exchange_ao, eexchange)
  real(dp), intent(in)     :: occupation(:, :)
  complex(dp), intent(in)  :: c_matrix(:, :, :)
  complex(dp), intent(in)  :: p_matrix(:, :, :)
  complex(dp), intent(out) :: exchange_ao(:, :, :)
  real(dp), intent(out)    :: eexchange
  !=====
  integer                 :: nbf, nstate
  integer                 :: nocc
  integer                 :: ibf, jbf, ispin
  complex(dp), allocatable :: tmp_cmplx(:, :), c_t_cmplx(:, :)
  real(dp), allocatable    :: bmat(:, :), c_t_re(:, :), c_t_im(:, :), tmp_re(:, :), tmp_im(:, :)
  integer                 :: ipair, iauxil
  !=====

  call timer_tddft_exchange%start()

  write(stdout, *) 'Calculate Complex LR Exchange term with Resolution-of-Identity'

  exchange_ao(:, :, :) = (0.0_dp, 0.0_dp)

  ! Find highest occupied state
  nocc = get_number_occupied_states(occupation)

  nbf    = SIZE(exchange_ao, DIM=1)
  nstate = SIZE(occupation(:, :), DIM=1)

  allocate(tmp_cmplx(nocc, nbf))
  allocate(c_t_cmplx(nocc, nbf))
  allocate(bmat(nbf, nbf))
  allocate(c_t_re(nocc, nbf), c_t_im(nocc, nbf), tmp_re(nocc, nbf), tmp_im(nocc, nbf))

  do ispin=1, nspin

    !$OMP PARALLEL DO
    do ibf=1, nbf
      c_t_cmplx(:, ibf) = CONJG( c_matrix(ibf, 1:nocc, ispin) ) * SQRT( occupation(1:nocc, ispin) / spin_fact )
    end do
    !$OMP END PARALLEL DO
    c_t_re(:, :) = REAL(c_t_cmplx(:, :), dp)
    c_t_im(:, :) = AIMAG(c_t_cmplx(:, :))

    do iauxil=1, nauxil_local_lr
      if( MODULO( iauxil - 1 , poorman%nproc ) /= poorman%rank ) cycle
      ! Unpack ( \alpha \beta | P ) into a symmetric matrix (diagonal pairs include a factor 0.5)
      bmat(:, :) = 0.0_dp
      !$OMP PARALLEL DO PRIVATE(ibf, jbf)
      do ipair=1, npair
        ibf = index_basis(1, ipair)
        jbf = index_basis(2, ipair)
        bmat(ibf, jbf) = bmat(ibf, jbf) + eri_3center_lr(ipair, iauxil)
        bmat(jbf, ibf) = bmat(jbf, ibf) + eri_3center_lr(ipair, iauxil)
      end do
      !$OMP END PARALLEL DO
      ! tmp_{i \beta} = \sum_\alpha c_t_{i \alpha} * ( \alpha \beta | P ) for the real and imaginary parts of c_t
      call DGEMM('N', 'N', nocc, nbf, nbf, 1.0_dp, c_t_re, nocc, bmat, nbf, 0.0_dp, tmp_re, nocc)
      call DGEMM('N', 'N', nocc, nbf, nbf, 1.0_dp, c_t_im, nocc, bmat, nbf, 0.0_dp, tmp_im, nocc)
      tmp_cmplx(:, :) = CMPLX(tmp_re(:, :), tmp_im(:, :), dp)

      ! Former coding without BLAS:
      ! tmp_cmplx(:, :) = (0.0_dp, 0.0_dp)
      ! !$OMP PARALLEL PRIVATE(ibf, jbf)
      ! !$OMP DO REDUCTION(+:tmp_cmplx)
      ! do ipair=1, npair
      !   ibf = index_basis(1, ipair)
      !   jbf = index_basis(2, ipair)
      !   tmp_cmplx(:, ibf) = tmp_cmplx(:, ibf) + c_t_cmplx(:, jbf) * eri_3center_lr(ipair, iauxil)
      !   tmp_cmplx(:, jbf) = tmp_cmplx(:, jbf) + c_t_cmplx(:, ibf) * eri_3center_lr(ipair, iauxil)
      ! end do
      ! !$OMP END DO
      ! !$OMP END PARALLEL
      ! exchange_ao(:,:,ispin) = exchange_ao(:,:,ispin) &
      !                    - MATMUL( CONJG(TRANSPOSE(tmp(:,:))) , tmp(:,:) ) / spin_fact
      ! C = A^H * A + C
      call ZHERK('L', 'C', nbf, nocc, -1.0_dp, tmp_cmplx, nocc, 1.0_dp, exchange_ao(1,1,ispin),nbf)

    end do
  end do

  deallocate(c_t_cmplx)
  deallocate(tmp_cmplx)
  deallocate(bmat, c_t_re, c_t_im, tmp_re, tmp_im)


  !
  ! Need to hermitianize exchange_ao
  do ispin=1, nspin
    do ibf=1, nbf
      do jbf=ibf+1, nbf
        exchange_ao(ibf, jbf, ispin) = CONJG( exchange_ao(jbf, ibf, ispin) )
      end do
    end do
  end do
  call world%sum(exchange_ao)

  eexchange = 0.5_dp * REAL( SUM( exchange_ao(:, :, :) * CONJG( p_matrix(:, :, :) ) ) , dp)

  call timer_tddft_exchange%stop()

end subroutine setup_exchange_longrange_ri_cmplx

!=========================================================================
subroutine setup_lr_exchange_ri_x2c_1(occupation, c_matrix, exchange_ao)
  real(dp), intent(in)     :: occupation(:, :)
  complex(dp), intent(in)  :: c_matrix(:, :, :)
  complex(dp), intent(out) :: exchange_ao(:, :, :)
  !=====
  integer                 :: nbf, nstate
  integer                 :: nocc
  integer                 :: ibf, jbf, ispin
  complex(dp), allocatable :: tmp_cmplx(:, :), c_t_cmplx(:, :)
  integer                 :: ipair, iauxil
  !=====

  call timer_tddft_exchange%start()

  write(stdout, *) 'Calculate X2C LR Exchange term with Resolution-of-Identity'

  exchange_ao(:, :, :) = (0.0_dp, 0.0_dp)

  ! Find highest occupied state
  nocc = get_number_occupied_states(occupation)

  nbf    = SIZE(exchange_ao, DIM=1)
  nstate = SIZE(occupation(:, :), DIM=1)

  allocate(tmp_cmplx(nocc, nbf))
  allocate(c_t_cmplx(nocc, nbf))

  do ispin=1, nspin

    !$OMP PARALLEL DO
    do ibf=1, nbf
      c_t_cmplx(:, ibf) = CONJG( c_matrix(ibf, 1:nocc, ispin) ) * SQRT( occupation(1:nocc, ispin) / spin_fact )
    end do
    !$OMP END PARALLEL DO

    do iauxil=1, nauxil_local_lr
      if( MODULO( iauxil - 1 , poorman%nproc ) /= poorman%rank ) cycle
      tmp_cmplx(:, :) = (0.0_dp, 0.0_dp)
      !$OMP PARALLEL PRIVATE(ibf, jbf)
      !$OMP DO REDUCTION(+:tmp_cmplx)
      do ipair=1, npair
        ibf = index_basis(1, ipair)
        jbf = index_basis(2, ipair)
        tmp_cmplx(:, ibf) = tmp_cmplx(:, ibf) + c_t_cmplx(:, jbf) * eri_3center_lr(ipair, iauxil)
        tmp_cmplx(:, jbf) = tmp_cmplx(:, jbf) + c_t_cmplx(:, ibf) * eri_3center_lr(ipair, iauxil)
      end do
      !$OMP END DO
      !$OMP END PARALLEL
      ! exchange_ao(:,:,ispin) = exchange_ao(:,:,ispin) &
      !                    - MATMUL( CONJG(TRANSPOSE(tmp(:,:))) , tmp(:,:) ) / spin_fact
      ! C = A^H * A + C
      call ZHERK('L', 'C', nbf, nocc, -1.0_dp, tmp_cmplx, nocc, 1.0_dp, exchange_ao(1,1,ispin),nbf)

    end do
  end do

  deallocate(c_t_cmplx)
  deallocate(tmp_cmplx)


  !
  ! Need to hermitianize exchange_ao
  do ispin=1, nspin
    do ibf=1, nbf
      do jbf=ibf+1, nbf
        exchange_ao(ibf, jbf, ispin) = CONJG( exchange_ao(jbf, ibf, ispin) )
      end do
    end do
  end do
  call world%sum(exchange_ao)

  call timer_tddft_exchange%stop()

end subroutine setup_lr_exchange_ri_x2c_1

!=========================================================================
subroutine setup_lr_exchange_ri_x2c_2(occupation, c_matrix, exchange_ao)
  real(dp), intent(in)     :: occupation(:, :)
  complex(dp), intent(in)  :: c_matrix(:, :, :)
  complex(dp), intent(out) :: exchange_ao(:, :, :)
  !=====
  integer                 :: nbf, nstate
  integer                 :: nocc
  integer                 :: ibf, jbf, ispin, jspin
  complex(dp), allocatable :: tmp_cmplx1(:, :), c_t_cmplx1(:, :)
  complex(dp), allocatable :: tmp_cmplx2(:, :), c_t_cmplx2(:, :)
  integer                 :: ipair, iauxil
  !=====

  call timer_tddft_exchange%start()

  exchange_ao(:, :, :) = (0.0_dp, 0.0_dp)

  ! Find highest occupied state
  nocc = get_number_occupied_states(occupation)

  nbf    = SIZE(exchange_ao, DIM=1)
  nstate = SIZE(occupation(:, :), DIM=1)

  allocate(tmp_cmplx1(nocc, nbf))
  allocate(c_t_cmplx1(nocc, nbf))
  allocate(tmp_cmplx2(nocc, nbf))
  allocate(c_t_cmplx2(nocc, nbf))

  do ispin=1, nspin

    jspin=nspin-(ispin-1)

    !$OMP PARALLEL DO
    do ibf=1, nbf
      c_t_cmplx1(:, ibf) = CONJG( c_matrix(ibf, 1:nocc, ispin) ) * SQRT( occupation(1:nocc, ispin) / spin_fact )
      c_t_cmplx2(:, ibf) = CONJG( c_matrix(ibf, 1:nocc, jspin) ) * SQRT( occupation(1:nocc, jspin) / spin_fact )
    end do
    !$OMP END PARALLEL DO

    do iauxil=1, nauxil_local_lr
      if( MODULO( iauxil - 1 , poorman%nproc ) /= poorman%rank ) cycle
      tmp_cmplx1(:, :) = (0.0_dp, 0.0_dp)
      tmp_cmplx2(:, :) = (0.0_dp, 0.0_dp)
      !$OMP PARALLEL PRIVATE(ibf, jbf)
      !$OMP DO REDUCTION(+:tmp_cmplx1, tmp_cmplx2)
      do ipair=1, npair
        ibf = index_basis(1, ipair)
        jbf = index_basis(2, ipair)
        tmp_cmplx1(:, ibf) = tmp_cmplx1(:, ibf) + c_t_cmplx1(:, jbf) * eri_3center_lr(ipair, iauxil)
        tmp_cmplx1(:, jbf) = tmp_cmplx1(:, jbf) + c_t_cmplx1(:, ibf) * eri_3center_lr(ipair, iauxil)
        tmp_cmplx2(:, ibf) = tmp_cmplx2(:, ibf) + c_t_cmplx2(:, jbf) * eri_3center_lr(ipair, iauxil)
        tmp_cmplx2(:, jbf) = tmp_cmplx2(:, jbf) + c_t_cmplx2(:, ibf) * eri_3center_lr(ipair, iauxil)
      end do
      !$OMP END DO
      !$OMP END PARALLEL
      exchange_ao(:, :, ispin) = exchange_ao(:, :, ispin) &
                         - MATMUL( CONJG(TRANSPOSE(tmp_cmplx1(:, :))) , tmp_cmplx2(:, :) )

    end do
  end do

  deallocate(c_t_cmplx1)
  deallocate(tmp_cmplx1)
  deallocate(c_t_cmplx2)
  deallocate(tmp_cmplx2)


  call world%sum(exchange_ao)

  call timer_tddft_exchange%stop()

end subroutine setup_lr_exchange_ri_x2c_2


!=========================================================================
subroutine setup_exchange_genuine_ri(occupation, c_matrix, p_matrix, exchange_ao, eexchange)
  real(dp), intent(in)  :: occupation(:, :)
  real(dp), intent(in)  :: c_matrix(:, :, :)
  real(dp), intent(in)  :: p_matrix(:, :, :)
  real(dp), intent(out) :: exchange_ao(:, :, :)
  real(dp), intent(out) :: eexchange
  !=====
  integer              :: nbf, nstate
  integer              :: ibf, jbf, ispin, istate
  integer              :: nocc
  real(dp), allocatable :: tmp(:, :, :), ymat(:, :, :), buffer(:)
  real(dp), allocatable :: bmat(:, :), work(:, :), c_occ(:, :)
  integer              :: ipair, iauxil_local
  integer              :: nauxil_kept, kfirst, nk
  integer              :: iproc, kfirst_p, nk_p, nk_max
  !=====

  call timer_exchange%start()

  if( poorman%nproc > 1 ) call die('not coded')

  write(stdout, *) 'Calculate Exchange term with Resolution-of-Identity (genuine)'

  exchange_ao(:, :, :) = 0.0_dp

  ! Find highest occupied state
  nocc = get_number_occupied_states(occupation)

  nbf    = SIZE(exchange_ao, DIM=1)
  nstate = SIZE(occupation(:, :), DIM=1)

  ! ( P | 1/r12 | Q )^{-1} = W * W**T
  nauxil_kept = SIZE(eri_2center_inv_factor, DIM=2)
  ! Each rank takes a share of the W columns in the final contraction
  kfirst = ( world%rank * nauxil_kept ) / world%nproc + 1
  nk     = ( ( world%rank + 1 ) * nauxil_kept ) / world%nproc - kfirst + 1
  ! Largest k slice among the other ranks (size of the receive buffer)
  nk_max = 0
  do iproc=0, world%nproc - 1
    if( iproc == world%rank ) cycle
    nk_p   = ( ( iproc + 1 ) * nauxil_kept ) / world%nproc - ( iproc * nauxil_kept ) / world%nproc
    nk_max = MAX(nk_max, nk_p)
  end do

  call clean_allocate('tmp (genuine RI exchange)', tmp, nauxil_local, nbf, nocc, verbose=.FALSE.)
  call clean_allocate('Y slice (genuine RI exchange)', ymat, nk, nbf, nocc, verbose=.FALSE.)
  call clean_allocate('Y buffer (genuine RI exchange)', buffer, nk_max * nbf * nocc, verbose=.FALSE.)
  allocate(c_occ(nbf, nocc))

  do ispin=1, nspin

    ! tmp_{P \alpha i} = \sum_\gamma (\alpha \gamma | 1 / r12 | P ) * C_{\gamma i}
    ! The packed ( \alpha \gamma | P ) is unpacked into a symmetric matrix (diagonal pairs include a factor 0.5)
    c_occ(:, :) = c_matrix(:, 1:nocc, ispin)
    !$OMP PARALLEL PRIVATE(ipair, ibf, jbf, bmat, work)
    allocate(bmat(nbf, nbf), work(nbf, nocc))
    !$OMP DO
    do iauxil_local=1, nauxil_local
      bmat(:, :) = 0.0_dp
      do ipair=1, npair
        ibf = index_basis(1, ipair)
        jbf = index_basis(2, ipair)
        bmat(ibf, jbf) = bmat(ibf, jbf) + eri_3center(ipair, iauxil_local)
        bmat(jbf, ibf) = bmat(jbf, ibf) + eri_3center(ipair, iauxil_local)
      end do
      call DGEMM('N', 'N', nbf, nocc, nbf, 1.0d0, bmat, nbf, c_occ, nbf, 0.0d0, work, nbf)
      tmp(iauxil_local, :, :) = work(:, :)
    end do
    !$OMP END DO
    deallocate(bmat, work)
    !$OMP END PARALLEL

    ! Former coding without BLAS:
    ! tmp(:, :, :) = 0.0_dp
    ! ! GUILLAUME
    ! ! tmp_{i \alpha P} = \sum_\gamma C_\gamma i (\alpha \gamma | 1 / r12 | P )
    ! do iauxil_local=1, nauxil_local
    !   !$OMP PARALLEL PRIVATE(ibf, jbf)
    !   !$OMP DO REDUCTION(+:tmp)
    !   do ipair=1, npair
    !     ibf = index_basis(1, ipair)
    !     jbf = index_basis(2, ipair)
    !     tmp(iauxil_local, ibf, :) = tmp(iauxil_local, ibf, :) + c_matrix(jbf, 1:nocc, ispin) * eri_3center(ipair, iauxil_local)
    !     tmp(iauxil_local, jbf, :) = tmp(iauxil_local, jbf, :) + c_matrix(ibf, 1:nocc, ispin) * eri_3center(ipair, iauxil_local)
    !   end do
    !   !$OMP END DO
    !   !$OMP END PARALLEL
    ! end do

    ! Y_{k \alpha i} = \sum_P W_Pk * tmp_{P \alpha i}
    ! Computed slice by slice: each rank only keeps its own k slice
    do iproc=0, world%nproc - 1
      kfirst_p = ( iproc * nauxil_kept ) / world%nproc + 1
      nk_p     = ( ( iproc + 1 ) * nauxil_kept ) / world%nproc - kfirst_p + 1
      if( nk_p == 0 ) cycle

      ! A rank may hold no auxiliary function: its partial sum is zero
      if( iproc == world%rank ) then
        if( nauxil_local > 0 ) then
          call DGEMM('T', 'N', nk_p, nbf * nocc, nauxil_local, 1.0d0, eri_2center_inv_factor(1, kfirst_p), &
                     nauxil_local, tmp, nauxil_local, 0.0d0, ymat, nk_p)
        else
          ymat(:, :, :) = 0.0_dp
        end if
        call world%sum(ymat)
      else
        if( nauxil_local > 0 ) then
          call DGEMM('T', 'N', nk_p, nbf * nocc, nauxil_local, 1.0d0, eri_2center_inv_factor(1, kfirst_p), &
                     nauxil_local, tmp, nauxil_local, 0.0d0, buffer, nk_p)
        else
          buffer(1:nk_p * nbf * nocc) = 0.0_dp
        end if
        call world%sum(buffer(1:nk_p * nbf * nocc))
      end if
    end do

    ! \Sigma^x_{\alpha \beta} = - \sum_i f_i \sum_k Y_{k \alpha i} * Y_{k \beta i}
    if( nk > 0 ) then
      do istate=1, nocc
        call DSYRK('L', 'T', nbf, nk, -occupation(istate, ispin) / spin_fact, ymat(1, 1, istate), nk, &
                   1.0d0, exchange_ao(1, 1, ispin), nbf)
      end do
    end if
    do jbf=1, nbf
      do ibf=jbf+1, nbf
        exchange_ao(jbf, ibf, ispin) = exchange_ao(ibf, jbf, ispin)
      end do
    end do

  end do ! ispin
  call world%sum(exchange_ao)

  eexchange = 0.5_dp * SUM( exchange_ao(:, :, :) * p_matrix(:, :, :) )

  call clean_deallocate('tmp (genuine RI exchange)', tmp, verbose=.FALSE.)
  call clean_deallocate('Y slice (genuine RI exchange)', ymat, verbose=.FALSE.)
  call clean_deallocate('Y buffer (genuine RI exchange)', buffer, verbose=.FALSE.)
  deallocate(c_occ)

  call timer_exchange%stop()

end subroutine setup_exchange_genuine_ri


!=========================================================================
subroutine setup_exchange_genuine_ri_cmplx(occupation, c_matrix, p_matrix, exchange_ao, eexchange)
  real(dp), intent(in)  :: occupation(:, :)
  complex(dp), intent(in)  :: c_matrix(:, :, :)
  complex(dp), intent(in)  :: p_matrix(:, :, :)
  complex(dp), intent(out) :: exchange_ao(:, :, :)
  real(dp), intent(out) :: eexchange
  !=====
  integer              :: nbf, nstate
  integer              :: ibf, jbf, ispin, istate
  integer              :: nocc
  complex(dp), allocatable :: tmp(:, :, :), ymat(:, :, :), buffer(:)
  complex(dp), allocatable :: factor_cmplx(:, :)
  real(dp), allocatable    :: bmat(:, :), work_re(:, :), work_im(:, :)
  real(dp), allocatable    :: c_re(:, :), c_im(:, :)
  integer              :: ipair, iauxil_local
  integer              :: nauxil_kept, kfirst, nk
  integer              :: iproc, kfirst_p, nk_p, nk_max
  !=====

  call timer_exchange%start()

  if( poorman%nproc > 1 ) call die('not coded')

  write(stdout, *) 'Calculate Complex Exchange term with Resolution-of-Identity (genuine)'

  exchange_ao(:, :, :) = 0.0_dp

  ! Find highest occupied state
  nocc = get_number_occupied_states(occupation)

  nbf    = SIZE(exchange_ao, DIM=1)
  nstate = SIZE(occupation(:, :), DIM=1)

  ! ( P | 1/r12 | Q )^{-1} = W * W**T
  nauxil_kept = SIZE(eri_2center_inv_factor, DIM=2)
  ! Each rank takes a share of the W columns in the final contraction
  kfirst = ( world%rank * nauxil_kept ) / world%nproc + 1
  nk     = ( ( world%rank + 1 ) * nauxil_kept ) / world%nproc - kfirst + 1
  ! Largest k slice among the other ranks (size of the receive buffer)
  nk_max = 0
  do iproc=0, world%nproc - 1
    if( iproc == world%rank ) cycle
    nk_p   = ( ( iproc + 1 ) * nauxil_kept ) / world%nproc - ( iproc * nauxil_kept ) / world%nproc
    nk_max = MAX(nk_max, nk_p)
  end do

  allocate(factor_cmplx(nauxil_local, nauxil_kept))
  factor_cmplx(:, :) = eri_2center_inv_factor(:, :)
  call clean_allocate('tmp (genuine RI exchange)', tmp, nauxil_local, nbf, nocc, verbose=.FALSE.)
  call clean_allocate('Y slice (genuine RI exchange)', ymat, nk, nbf, nocc, verbose=.FALSE.)
  call clean_allocate('Y buffer (genuine RI exchange)', buffer, nk_max * nbf * nocc, verbose=.FALSE.)
  allocate(c_re(nbf, nocc), c_im(nbf, nocc))

  do ispin=1, nspin

    ! tmp_{P \alpha i} = \sum_\gamma (\alpha \gamma | 1 / r12 | P ) * C_{\gamma i}
    ! The packed ( \alpha \gamma | P ) is unpacked into a real symmetric matrix (diagonal pairs include a factor 0.5)
    ! and multiplied with the real and imaginary parts of C
    c_re(:, :) = REAL(c_matrix(:, 1:nocc, ispin), dp)
    c_im(:, :) = AIMAG(c_matrix(:, 1:nocc, ispin))
    !$OMP PARALLEL PRIVATE(ipair, ibf, jbf, bmat, work_re, work_im)
    allocate(bmat(nbf, nbf), work_re(nbf, nocc), work_im(nbf, nocc))
    !$OMP DO
    do iauxil_local=1, nauxil_local
      bmat(:, :) = 0.0_dp
      do ipair=1, npair
        ibf = index_basis(1, ipair)
        jbf = index_basis(2, ipair)
        bmat(ibf, jbf) = bmat(ibf, jbf) + eri_3center(ipair, iauxil_local)
        bmat(jbf, ibf) = bmat(jbf, ibf) + eri_3center(ipair, iauxil_local)
      end do
      call DGEMM('N', 'N', nbf, nocc, nbf, 1.0d0, bmat, nbf, c_re, nbf, 0.0d0, work_re, nbf)
      call DGEMM('N', 'N', nbf, nocc, nbf, 1.0d0, bmat, nbf, c_im, nbf, 0.0d0, work_im, nbf)
      tmp(iauxil_local, :, :) = CMPLX(work_re(:, :), work_im(:, :), dp)
    end do
    !$OMP END DO
    deallocate(bmat, work_re, work_im)
    !$OMP END PARALLEL

    ! Former coding without BLAS:
    ! tmp(:, :, :) = 0.0_dp
    ! ! GUILLAUME
    ! ! tmp_{i \alpha P} = \sum_\gamma C_\gamma i (\alpha \gamma | 1 / r12 | P )
    ! do iauxil_local=1, nauxil_local
    !   !$OMP PARALLEL PRIVATE(ibf, jbf)
    !   !$OMP DO REDUCTION(+:tmp)
    !   do ipair=1, npair
    !     ibf = index_basis(1, ipair)
    !     jbf = index_basis(2, ipair)
    !     tmp(iauxil_local, ibf, :) = tmp(iauxil_local, ibf, :) + c_matrix(jbf, 1:nocc, ispin) * eri_3center(ipair, iauxil_local)
    !     tmp(iauxil_local, jbf, :) = tmp(iauxil_local, jbf, :) + c_matrix(ibf, 1:nocc, ispin) * eri_3center(ipair, iauxil_local)
    !   end do
    !   !$OMP END DO
    !   !$OMP END PARALLEL
    ! end do

    ! Y_{k \alpha i} = \sum_P W_Pk * tmp_{P \alpha i}
    ! Computed slice by slice: each rank only keeps its own k slice
    do iproc=0, world%nproc - 1
      kfirst_p = ( iproc * nauxil_kept ) / world%nproc + 1
      nk_p     = ( ( iproc + 1 ) * nauxil_kept ) / world%nproc - kfirst_p + 1
      if( nk_p == 0 ) cycle

      ! A rank may hold no auxiliary function: its partial sum is zero
      if( iproc == world%rank ) then
        if( nauxil_local > 0 ) then
          call ZGEMM('T', 'N', nk_p, nbf * nocc, nauxil_local, (1.0d0, 0.0d0), factor_cmplx(1, kfirst_p), &
                     nauxil_local, tmp, nauxil_local, (0.0d0, 0.0d0), ymat, nk_p)
        else
          ymat(:, :, :) = (0.0_dp, 0.0_dp)
        end if
        call world%sum(ymat)
      else
        if( nauxil_local > 0 ) then
          call ZGEMM('T', 'N', nk_p, nbf * nocc, nauxil_local, (1.0d0, 0.0d0), factor_cmplx(1, kfirst_p), &
                     nauxil_local, tmp, nauxil_local, (0.0d0, 0.0d0), buffer, nk_p)
        else
          buffer(1:nk_p * nbf * nocc) = (0.0_dp, 0.0_dp)
        end if
        call world%sum(buffer(1:nk_p * nbf * nocc))
      end if
    end do

    ! \Sigma^x_{\alpha \beta} = - \sum_i f_i \sum_k Y_{k \alpha i} * conjg(Y_{k \beta i})
    !                    = - \sum_i f_i ( A**H * A )_{\alpha \beta}  with A = conjg(Y)
    ymat(:, :, :) = CONJG(ymat(:, :, :))
    if( nk > 0 ) then
      do istate=1, nocc
        call ZHERK('L', 'C', nbf, nk, -occupation(istate, ispin) / spin_fact, ymat(1, 1, istate), nk, &
                   1.0d0, exchange_ao(1, 1, ispin), nbf)
      end do
    end if
    do jbf=1, nbf
      do ibf=jbf+1, nbf
        exchange_ao(jbf, ibf, ispin) = CONJG(exchange_ao(ibf, jbf, ispin))
      end do
    end do

  end do ! ispin
  call world%sum(exchange_ao)

  eexchange = 0.5_dp * REAL( SUM( exchange_ao(:, :, :) * CONJG( p_matrix(:, :, :) ) ) , dp)

  call clean_deallocate('tmp (genuine RI exchange)', tmp, verbose=.FALSE.)
  call clean_deallocate('Y slice (genuine RI exchange)', ymat, verbose=.FALSE.)
  call clean_deallocate('Y buffer (genuine RI exchange)', buffer, verbose=.FALSE.)
  deallocate(factor_cmplx, c_re, c_im)

  call timer_exchange%stop()

end subroutine setup_exchange_genuine_ri_cmplx


!=========================================================================
! Calculate the exchange-correlation potential and energy
! * subroutine works for both real and complex wavefunctions c_matrix
!   using "class" syntax of Fortran2003
subroutine dft_exc_vxc_batch(batch_size, basis, occupation, c_matrix, vxc_ao, exc_xc, dft_xc_in, dm2_JK, xc_force)

  integer, intent(in)         :: batch_size
  type(basis_set), intent(in) :: basis
  real(dp), intent(in)        :: occupation(:, :)
  class(*), intent(in)        :: c_matrix(:, :, :)
  real(dp), intent(out)       :: vxc_ao(:, :, :)
  real(dp), intent(out)       :: exc_xc
  type(dft_xc_info), intent(in), optional :: dft_xc_in(:)
  real(dp), intent(in), optional          :: dm2_JK(:, :, :)
  real(dp), intent(out), optional         :: xc_force(:, :)
  !=====
  real(dp), parameter            :: TOL_RHO = 1.0e-9_dp
  real(dp), allocatable :: p_matrix_force(:, :, :)
  real(dp), allocatable :: bf_grad_force(:, :, :)
  real(dp), allocatable :: bf_hess_force(:, :, :)
  real(dp), allocatable :: edens_batch(:)
  type(dft_xc_info), allocatable :: dft_xc_local(:)
  integer              :: nstate
  integer              :: ibf, jbf, ispin, icoord
  integer              :: ixc
  integer              :: igrid_start, igrid_end, ir
  type(timer), pointer  :: timer_xxdft_xc, timer_xxdft_densities, timer_xxdft_libxc, timer_xxdft_vxc
  real(dp)             :: normalization(nspin)
  real(dp)             :: normalization_core
  real(dp)             :: rho_r_tot, s_rho_r, grad_rho_r_tot, factor_r
  real(dp), allocatable :: weight_batch(:)
  real(dp), allocatable :: tmp_batch(:, :)
  real(dp), allocatable :: basis_function_r_batch(:, :)
  real(dp), allocatable :: bf_gradx_batch(:, :)
  real(dp), allocatable :: bf_grady_batch(:, :)
  real(dp), allocatable :: bf_gradz_batch(:, :)
  real(dp), allocatable :: dedd_r_batch(:, :)
  real(dp), allocatable :: grad_rhor_batch(:, :, :)
  real(dp), allocatable :: dedgd_r_batch(:, :, :)
  integer(C_INT)              :: nr
  real(C_DOUBLE), allocatable :: PIr_batch(:)
  real(C_DOUBLE), allocatable :: rhor_batch(:, :)
  real(C_DOUBLE), allocatable :: sigma_batch(:, :)
  real(C_DOUBLE), allocatable :: vrho_batch(:, :)
  real(C_DOUBLE), allocatable :: exc_batch(:)
  real(C_DOUBLE), allocatable :: vsigma_batch(:, :)
  !=====

  !
  ! create a local copy of dft_xc (from m_inputparam) or dft_xc_in (optional argument)
  !
  if( PRESENT(dft_xc_in) ) then
    call copy_libxc_info(dft_xc_in, dft_xc_local)
  else
    call copy_libxc_info(dft_xc, dft_xc_local)
  end if

  exc_xc = 0.0_dp
  vxc_ao(:, :, :) = 0.0_dp
  if( PRESENT(xc_force) ) xc_force(:, :) = 0.0_dp

  if( dft_xc_local(1)%nxc == 0 ) return

  if( PRESENT(xc_force) ) then
    select type(c_matrix)
    type is(real(dp))
      allocate(p_matrix_force(basis%nbf, basis%nbf, nspin))
      call setup_density_matrix(c_matrix, occupation, p_matrix_force)
    class default
      call die('dft_exc_vxc_batch: xc forces only implemented for real wavefunctions')
    end select
    if( ALLOCATED(rhocore) ) call issue_warning('dft_exc_vxc_batch: xc forces do not include the NLCC core density')
  end if

  !
  ! Switch the timers: complex wavefunctions imply RT-TDDFT run
  select type(c_matrix)
  type is(real(dp))
    timer_xxdft_xc        => timer_dft_xc
    timer_xxdft_densities => timer_dft_density
    timer_xxdft_libxc     => timer_dft_libxc
    timer_xxdft_vxc       => timer_dft_vxc
  type is(complex(dp))
    timer_xxdft_xc        => timer_tddft_xc
    timer_xxdft_densities => timer_tddft_densities
    timer_xxdft_libxc     => timer_tddft_libxc
    timer_xxdft_vxc       => timer_tddft_vxc
  class default
    call die("dft_exc_vxc_batch: c_matrix is neither real nor complex")
  end select

  call timer_xxdft_xc%start()

  nstate = SIZE(occupation, DIM=1)

#if !defined(NO_LIBXC)

  if(.not.calc_type%is_noft) then ! MRM mutted only for NOFT
    write(stdout, *) 'Calculate DFT XC potential'
    if( batch_size /= 1 ) write(stdout, *) 'Using batches of size', batch_size
  end if

  normalization(:) = 0.0_dp
  normalization_core = 0.0_dp    ! core density has no spin

  !
  ! Loop over batches of grid points
  !
  do igrid_start=1, ngrid, batch_size
    igrid_end = MIN(ngrid, igrid_start+batch_size-1)
    nr = igrid_end - igrid_start + 1

    call timer_xxdft_densities%start()

    allocate(weight_batch(nr))
    allocate(rhor_batch(nspin, nr))
    allocate(basis_function_r_batch(basis%nbf, nr))
    allocate(exc_batch(nr))
    allocate(vrho_batch(nspin, nr))
    allocate(dedd_r_batch(nspin, nr))
    if( PRESENT(xc_force) ) then
      allocate(edens_batch(nr))
      edens_batch(:) = 0.0_dp
    end if
    if( (calc_type%is_noft .and. nspin==2) .and. PRESENT(dm2_JK) ) allocate(PIr_batch(nr))

    if( dft_xc_local(1)%needs_gradient ) then
      allocate(bf_gradx_batch(basis%nbf, nr))
      allocate(bf_grady_batch(basis%nbf, nr))
      allocate(bf_gradz_batch(basis%nbf, nr))
      allocate(grad_rhor_batch(nspin, nr, 3))
      allocate(dedgd_r_batch(3, nr, nspin))
      allocate(sigma_batch(2*nspin-1, nr))
      allocate(vsigma_batch(2*nspin-1, nr))
    end if

    weight_batch(:) = w_grid(igrid_start:igrid_end)

    call get_basis_functions_r_batch(basis, igrid_start, basis_function_r_batch)
    !
    ! Get the gradient at points r
    if( dft_xc_local(1)%needs_gradient ) &
      call get_basis_functions_gradr_batch(basis, igrid_start, bf_gradx_batch, bf_grady_batch, bf_gradz_batch)

    ! Calculate the density at points r for spin up and spin down
    ! Calculate grad rho at points r for spin up and spin down
    ! Calculate PI at points r (on-top pair density)
    if( (calc_type%is_noft .and. nspin==2) .and. PRESENT(dm2_JK) ) then ! RS-NOFT

      if( .NOT. dft_xc_local(1)%needs_gradient ) then
        call die('RS-NOFT not available for LDA functionals')
      end if

      call calc_PI_dens_grad_r_batch(occupation, dm2_JK, c_matrix, basis_function_r_batch, PIr_batch, &
      &                              bf_gradx_batch, bf_grady_batch, bf_gradz_batch, rhor_batch, grad_rhor_batch)

      !$OMP PARALLEL DO PRIVATE(rho_r_tot, s_rho_r, grad_rho_r_tot, factor_r, icoord)
      do ir=1, nr
        rho_r_tot = rhor_batch(1, ir) + rhor_batch(2, ir)
        if( ABS(rho_r_tot) > 1d-6 ) then
          s_rho_r = 1.0_dp -4.0_dp * PIr_batch(ir) / (rho_r_tot*rho_r_tot)
          if ( s_rho_r > 1d-6 ) then
            s_rho_r = rho_r_tot * SQRT(s_rho_r) 
          else
            s_rho_r = 0.0_dp
          end if
          ! rho_r
          rhor_batch(1, ir) = 0.5_dp * (rho_r_tot + s_rho_r) 
          rhor_batch(2, ir) = 0.5_dp * (rho_r_tot - s_rho_r)
          factor_r = rhor_batch(1, ir) / rho_r_tot
          ! grad_r
          do icoord=1, 3
            grad_rho_r_tot = grad_rhor_batch(1, ir, icoord) + grad_rhor_batch(2, ir, icoord)
            grad_rhor_batch(1, ir, icoord) = factor_r * grad_rho_r_tot
            grad_rhor_batch(2, ir, icoord) = (1.0_dp - factor_r) * grad_rho_r_tot
          end do
        end if
        sigma_batch(1, ir) = DOT_PRODUCT( grad_rhor_batch(1, ir, :), grad_rhor_batch(1, ir, :) )
        sigma_batch(2, ir) = DOT_PRODUCT( grad_rhor_batch(1, ir, :), grad_rhor_batch(2, ir, :) )
        sigma_batch(3, ir) = DOT_PRODUCT( grad_rhor_batch(2, ir, :), grad_rhor_batch(2, ir, :) )
      end do
      !$OMP END PARALLEL DO

    else ! KS-DFT

      if( .NOT. dft_xc_local(1)%needs_gradient ) then
        call calc_density_r_batch(occupation, c_matrix, basis_function_r_batch, rhor_batch)
        if(ALLOCATED(rhocore)) then
          do ispin=1, nspin
            rhor_batch(ispin, :) = rhor_batch(ispin, :) + rhocore(igrid_start:igrid_end) / REAL(nspin, dp)
          end do
        end if
      
        ! X2C average them
        if( x2c_ ) then
          rhor_batch(1, :) = ( rhor_batch(1, :)+rhor_batch(2, :) )/2.0_dp
          rhor_batch(2, :) = rhor_batch(1, :)
        end if
      
      else
        call calc_density_gradr_batch(occupation, c_matrix, basis_function_r_batch, &
                                     bf_gradx_batch, bf_grady_batch, bf_gradz_batch, rhor_batch, grad_rhor_batch)
        if(ALLOCATED(rhocore)) then
          do ispin=1, nspin
            rhor_batch(ispin, :)        = rhor_batch(ispin, :)        + rhocore(igrid_start:igrid_end) / REAL(nspin, dp)
            grad_rhor_batch(ispin, :, :) = grad_rhor_batch(ispin, :, :) + rhocore_grad(igrid_start:igrid_end, :) / REAL(nspin, dp)
          end do
        end if
      
        ! X2C average them
        if( x2c_ ) then
          rhor_batch(1, :)=( rhor_batch(1, :)+rhor_batch(2, :) )/2.0_dp
          rhor_batch(2, :)=rhor_batch(1, :)
          grad_rhor_batch(1, :, :)=( grad_rhor_batch(1, :, :) + grad_rhor_batch(2, :, :) )/2.0_dp
          grad_rhor_batch(2, :, :)=grad_rhor_batch(1, :, :)
        end if
      
        !$OMP PARALLEL DO
        do ir=1, nr
          sigma_batch(1, ir) = DOT_PRODUCT( grad_rhor_batch(1, ir, :) , grad_rhor_batch(1, ir, :) )
          if( nspin == 2 ) then
            sigma_batch(2, ir) = DOT_PRODUCT( grad_rhor_batch(1, ir, :) , grad_rhor_batch(2, ir, :) )
            sigma_batch(3, ir) = DOT_PRODUCT( grad_rhor_batch(2, ir, :) , grad_rhor_batch(2, ir, :) )
          end if
        end do
        !$OMP END PARALLEL DO
      
      end if
  
    end if ! selection RS-NOFT or normal KS-DFT

    ! Normalization
    normalization(:)      = normalization(:) + MATMUL( rhor_batch(:, :) , weight_batch(:) )
    if(ALLOCATED(rhocore)) then
      normalization_core = normalization_core + DOT_PRODUCT( rhocore(igrid_start:igrid_end), weight_batch(:) )
    end if

    call timer_xxdft_densities%stop()


    !
    ! LIBXC calls
    !
    call timer_xxdft_libxc%start()

    dedd_r_batch(:, :) = 0.0_dp
    if( dft_xc_local(1)%needs_gradient ) dedgd_r_batch(:, :, :) = 0.0_dp

    do ixc=1, dft_xc_local(1)%nxc
      if( ABS(dft_xc_local(ixc)%coeff) < 1.0e-6_dp ) cycle

      select case(dft_xc_local(ixc)%family)
      case(XC_FAMILY_LDA)
        call xc_lda_exc_vxc(dft_xc_local(ixc)%func, nr, rhor_batch, exc_batch, vrho_batch)

      case(XC_FAMILY_GGA, XC_FAMILY_HYB_GGA)
        call xc_gga_exc_vxc(dft_xc_local(ixc)%func, nr, rhor_batch, sigma_batch, exc_batch, &
                           vrho_batch, vsigma_batch)

        ! Remove too small densities to stabilize the computation
        ! especially useful for Becke88
        do ir=1, nr
          if( ALL( rhor_batch(:, ir) < TOL_RHO ) ) then
            exc_batch(ir)       = 0.0_dp
            vrho_batch(:, ir)   = 0.0_dp
            vsigma_batch(:, ir) = 0.0_dp
          end if
        end do

      case default
        write(stdout, *) 'Family id:', ixc, dft_xc_local(ixc)%family
        call die('dft_exc_vxc_batch: functional is not LDA nor GGA nor hybrid')
      end select

      ! XC energy
      exc_xc = exc_xc + SUM( weight_batch(:) * exc_batch(:) * SUM(rhor_batch(:, :), DIM=1) ) * dft_xc_local(ixc)%coeff
      if( PRESENT(xc_force) ) &
        edens_batch(:) = edens_batch(:) + exc_batch(:) * SUM(rhor_batch(:, :), DIM=1) * dft_xc_local(ixc)%coeff

      dedd_r_batch(:, :) = dedd_r_batch(:, :) + vrho_batch(:, :) * dft_xc_local(ixc)%coeff

      !
      ! Set up divergence term if needed (GGA case)
      !
      if( dft_xc_local(1)%needs_gradient ) then
        if(nspin==1) then

          do ir=1, nr
            dedgd_r_batch(:, ir, 1) = dedgd_r_batch(:, ir, 1)  &
                      + 2.0_dp * vsigma_batch(1, ir) * grad_rhor_batch(1, ir, :) * dft_xc_local(ixc)%coeff
          end do

        else

          do ir=1, nr
            dedgd_r_batch(:, ir, 1) = dedgd_r_batch(:, ir, 1) &
                     + ( 2.0_dp * vsigma_batch(1, ir) * grad_rhor_batch(1, ir, :) &
                                 + vsigma_batch(2, ir) * grad_rhor_batch(2, ir, :) ) * dft_xc_local(ixc)%coeff

            dedgd_r_batch(:, ir, 2) = dedgd_r_batch(:, ir, 2) &
                     + ( 2.0_dp * vsigma_batch(3, ir) * grad_rhor_batch(2, ir, :) &
                                 + vsigma_batch(2, ir) * grad_rhor_batch(1, ir, :) ) * dft_xc_local(ixc)%coeff
          end do

        end if

      end if

    end do ! loop on the XC functional

    call timer_xxdft_libxc%stop()



    !
    ! Eventually set up the vxc term
    !
    call timer_xxdft_vxc%start()

    allocate(tmp_batch(basis%nbf, nr))
    do ispin=1, nspin
      if( dft_xc_local(1)%needs_gradient ) then
        !
        ! GGA
        !
        !$OMP PARALLEL DO
        do ir=1, nr
          tmp_batch(:, ir) = weight_batch(ir) * dedd_r_batch(ispin, ir) * basis_function_r_batch(:, ir) * 0.50_dp
          tmp_batch(:, ir) = tmp_batch(:, ir) &
                          +  bf_gradx_batch(:, ir) * dedgd_r_batch(1, ir, ispin) * weight_batch(ir) &
                          +  bf_grady_batch(:, ir) * dedgd_r_batch(2, ir, ispin) * weight_batch(ir) &
                          +  bf_gradz_batch(:, ir) * dedgd_r_batch(3, ir, ispin) * weight_batch(ir)
        end do
        !$OMP END PARALLEL DO
        call DSYR2K('L', 'N', basis%nbf, nr, 1.0d0, basis_function_r_batch, basis%nbf, tmp_batch,basis%nbf, &
                   1.0d0, vxc_ao(:, :, ispin), basis%nbf)
      else

        !
        ! LDA
        !
        ! When of all deddr are negative, one can calculate its square-root and use the twice faster DSYRK routine
        ! The negative sign is restored at the DSYRK stage.
        if( ANY( dedd_r_batch(:, :) > 1.0e-15_dp ) ) then
          !$OMP PARALLEL DO
          do ir=1, nr
            tmp_batch(:, ir) = weight_batch(ir) * dedd_r_batch(ispin, ir) * basis_function_r_batch(:, ir) * 0.50_dp
          end do
          !$OMP END PARALLEL DO
          call DSYR2K('L', 'N', basis%nbf, nr, 1.0d0, basis_function_r_batch, basis%nbf, tmp_batch,basis%nbf, &
                     1.0d0, vxc_ao(:, :, ispin), basis%nbf)
        else
          !$OMP PARALLEL DO
          do ir=1, nr
            tmp_batch(:, ir) = SQRT( MAX(-weight_batch(ir) * dedd_r_batch(ispin, ir), 1.1e-15_dp) ) * basis_function_r_batch(:, ir)
          end do
          !$OMP END PARALLEL DO
          call DSYRK('L', 'N', basis%nbf, nr, -1.0d0, tmp_batch, basis%nbf, 1.0d0, vxc_ao(1, 1,ispin),basis%nbf)
        end if
      end if

    end do
    deallocate(tmp_batch)

    call timer_xxdft_vxc%stop()

    !
    ! XC forces from the basis functions, the grid points and the grid weights
    if( PRESENT(xc_force) ) then
      allocate(bf_grad_force(basis%nbf, nr, 3))
      if( dft_xc_local(1)%needs_gradient ) then
        bf_grad_force(:, :, 1) = bf_gradx_batch(:, :)
        bf_grad_force(:, :, 2) = bf_grady_batch(:, :)
        bf_grad_force(:, :, 3) = bf_gradz_batch(:, :)
        allocate(bf_hess_force(basis%nbf, nr, 6))
        call calculate_basis_functions_hessr_batch(basis, rr_grid(:, igrid_start:igrid_end), bf_hess_force)
      else
        call get_basis_functions_gradr_batch(basis, igrid_start, bf_grad_force(:, :, 1), &
                                             bf_grad_force(:, :, 2), bf_grad_force(:, :, 3))
      end if
      do ispin=1, nspin
        if( dft_xc_local(1)%needs_gradient ) then
          call xc_force_batch(basis, icenter_grid(igrid_start:igrid_end), p_matrix_force(:, :, ispin), weight_batch, &
                              dedd_r_batch(ispin, :), basis_function_r_batch, bf_grad_force, xc_force, &
                              dedgd_r_batch(:, :, ispin), bf_hess_force)
        else
          call xc_force_batch(basis, icenter_grid(igrid_start:igrid_end), p_matrix_force(:, :, ispin), weight_batch, &
                              dedd_r_batch(ispin, :), basis_function_r_batch, bf_grad_force, xc_force)
        end if
      end do
      ! Grid weights: F = - dE/dR
      edens_batch(:) = -weight_batch(:) * edens_batch(:)
      call grid_weight_gradient(igrid_start, edens_batch, xc_force)
      deallocate(bf_grad_force, edens_batch)
      if( ALLOCATED(bf_hess_force) ) deallocate(bf_hess_force)
    end if


    deallocate(weight_batch)
    deallocate(basis_function_r_batch)
    deallocate(exc_batch)
    deallocate(rhor_batch)
    if( ( calc_type%is_noft .AND. nspin==2 ) .AND. PRESENT(dm2_JK) ) deallocate(PIr_batch)
    deallocate(vrho_batch)
    deallocate(dedd_r_batch)
    if( dft_xc_local(1)%needs_gradient ) then
      deallocate(bf_gradx_batch)
      deallocate(bf_grady_batch)
      deallocate(bf_gradz_batch)
      deallocate(grad_rhor_batch)
      deallocate(sigma_batch)
      deallocate(dedgd_r_batch)
      deallocate(vsigma_batch)
    end if

  end do ! loop on the batches




  ! Symmetrize now
  do ispin=1, nspin
    do jbf=1, basis%nbf
      do ibf=jbf+1, basis%nbf
        vxc_ao(jbf, ibf, ispin) = vxc_ao(ibf, jbf, ispin)
      end do
    end do
  end do

  !
  ! Sum up the contributions from all procs only if needed
  call grid%sum(normalization)
  call grid%sum(normalization_core)
  call grid%sum(vxc_ao)
  call grid%sum(exc_xc)
  if( PRESENT(xc_force) ) then
    call grid%sum(xc_force)
    deallocate(p_matrix_force)
  end if


#else
  write(stdout, *) 'XC energy and potential set to zero'
  write(stdout, *) 'LIBXC is not present'
#endif

  if(.not.calc_type%is_noft) then ! MRM mutted only for NOFT
    write(stdout, '(/,a28,2(2x,f12.6))') ' Number of electrons:', normalization(:)
    if(ALLOCATED(rhocore)) then
      write(stdout, '(a28,2(2x,f12.6))') ' Number of core electrons for NLCC:', normalization_core
    end if
    write(stdout, '(a28,2x,f12.6,/)')    '  DFT xc energy (Ha):', exc_xc
  end if

  call timer_xxdft_xc%stop()

end subroutine dft_exc_vxc_batch


!=========================================================================
! XC force for one spin and one batch of grid points, from the basis functions and the grid point motion
! I_mu,g,a = w_g [ v d_a phi_mu (P phi)_mu + \sum_b g_b ( d_ab phi_mu (P phi)_mu + d_a phi_mu (P d_b phi)_mu ) ]
! with v = dE/drho and g = dE/d(grad rho)
! basis functions: F_A,a += 2 \sum_{mu \in A} \sum_g I_mu,g,a
! grid points:     F_A,a -= 2 \sum_{g \in A} \sum_mu I_mu,g,a    ( = - w_g [ v d_a rho + g . d_a grad rho ] )
subroutine xc_force_batch(basis, icenter_point, p_matrix, weight, dedd, bf_r, bf_grad, xc_force, dedgd, bf_hess)
  type(basis_set), intent(in)    :: basis
  integer, intent(in)            :: icenter_point(:)
  real(dp), intent(in)           :: p_matrix(:, :)
  real(dp), intent(in)           :: weight(:)
  real(dp), intent(in)           :: dedd(:)
  real(dp), intent(in)           :: bf_r(:, :)
  real(dp), intent(in)           :: bf_grad(:, :, :)
  real(dp), intent(inout)        :: xc_force(:, :)
  real(dp), intent(in), optional :: dedgd(:, :)
  real(dp), intent(in), optional :: bf_hess(:, :, :)
  !=====
  integer, parameter    :: IHESS(3, 3) = RESHAPE([1, 4, 5, 4, 2, 6, 5, 6, 3], [3, 3])
  integer               :: nbf, nr, ir, ibf, idir, jdir
  real(dp), allocatable :: x_batch(:, :), y_batch(:, :), gphi(:, :), integrand(:, :)
  !=====

  nbf = SIZE(bf_r, DIM=1)
  nr  = SIZE(bf_r, DIM=2)

  ! X = P phi
  allocate(x_batch(nbf, nr), integrand(nbf, nr))
  x_batch(:, :) = MATMUL(p_matrix, bf_r)

  if( PRESENT(dedgd) ) then
    ! Y = P ( w g . grad phi )
    allocate(gphi(nbf, nr), y_batch(nbf, nr))
    do ir=1, nr
      gphi(:, ir) = weight(ir) * ( dedgd(1, ir) * bf_grad(:, ir, 1) + dedgd(2, ir) * bf_grad(:, ir, 2) &
                                 + dedgd(3, ir) * bf_grad(:, ir, 3) )
    end do
    y_batch(:, :) = MATMUL(p_matrix, gphi)
  end if

  do idir=1, 3
    do ir=1, nr
      integrand(:, ir) = weight(ir) * dedd(ir) * bf_grad(:, ir, idir) * x_batch(:, ir)
    end do
    if( PRESENT(dedgd) ) then
      integrand(:, :) = integrand(:, :) + bf_grad(:, :, idir) * y_batch(:, :)
      do jdir=1, 3
        do ir=1, nr
          integrand(:, ir) = integrand(:, ir) &
                             + weight(ir) * dedgd(jdir, ir) * bf_hess(:, ir, IHESS(idir, jdir)) * x_batch(:, ir)
        end do
      end do
    end if
    do ibf=1, nbf
      xc_force(idir, basis%bff(ibf)%icenter) = xc_force(idir, basis%bff(ibf)%icenter) + 2.0_dp * SUM(integrand(ibf, :))
    end do
    do ir=1, nr
      xc_force(idir, icenter_point(ir)) = xc_force(idir, icenter_point(ir)) - 2.0_dp * SUM(integrand(:, ir))
    end do
  end do

  if( PRESENT(dedgd) ) deallocate(gphi, y_batch)
  deallocate(x_batch, integrand)

end subroutine xc_force_batch


!=========================================================================
subroutine dft_approximate_vhxc(basis, vhxc_ao)
  use m_dft_grid
  use m_eri_calculate

  type(basis_set), intent(in) :: basis
  real(dp), intent(out)       :: vhxc_ao(basis%nbf, basis%nbf)
  !=====
  real(dp), allocatable :: weight_batch(:)
  real(dp), allocatable :: basis_function_r_batch(:, :)
  real(dp), allocatable :: exc_batch(:)
  real(dp), allocatable :: rhor_batch(:)
  real(dp), allocatable :: vrho_batch(:)
  integer              :: igrid, ibf, jbf
  integer              :: igrid_start, igrid_end
  integer              :: ir, nr
  real(dp)             :: normalization
  real(dp)             :: exc
  real(dp)             :: vhgau(basis%nbf, basis%nbf)
  integer              :: icenter, ngau
  real(dp), allocatable :: alpha(:), coeff(:)
  logical              :: found
  !=====

  call timer_approx_ham%start()

  vhxc_ao(:, :) = 0.0_dp

  write(stdout, '(/,a)') ' Calculate approximate HXC potential with a superposition of atomic densities'

  do icenter=1, ncenter_nuclei
    if( grid%rank /= MODULO(icenter, grid%nproc) ) cycle

    ! Only place electrons were both a basis function and a Coulomb center are present
    found = .FALSE.
    do ibf=1, basis%nbf
      found = found .OR. ( NORM2( xatom(:, icenter) - basis%bff(ibf)%x0(:) ) < 1.0e-6_dp )
    end do
    if( .NOT. found ) cycle


    ngau = 4
    allocate(alpha(ngau), coeff(ngau))
    call element_atomicdensity(zvalence(icenter), zatom(icenter), coeff, alpha)


    call calculate_eri_approximate_hartree(basis, xatom(:, icenter), coeff, alpha, vhgau)
    vhxc_ao(:, :) = vhxc_ao(:, :) + vhgau(:, :)

    deallocate(alpha, coeff)
  end do

  write(stdout, *) 'Simple LDA functional on a coarse grid'
  !
  ! Create a temporary grid with low quality
  ! This grid is to be destroyed at the end of the present subroutine
  call init_dft_grid(basis, low, .FALSE., .FALSE., BATCH_SIZE)


  normalization = 0.0_dp
  exc           = 0.0_dp
  do igrid_start=1, ngrid, BATCH_SIZE
    igrid_end = MIN(ngrid, igrid_start+batch_size-1)
    nr = igrid_end - igrid_start + 1

    allocate(weight_batch(nr))
    allocate(basis_function_r_batch(basis%nbf, nr))
    allocate(exc_batch(nr))
    allocate(rhor_batch(nr))
    allocate(vrho_batch(nr))

    weight_batch(:) = w_grid(igrid_start:igrid_end)

    !
    ! Get all the functions and gradients at point rr
    call get_basis_functions_r_batch(basis, igrid_start, basis_function_r_batch)

    !
    ! Calculate the density at points r
    do ir=1, nr
      igrid = igrid_start + ir - 1
      call setup_atomic_density(basis, rr_grid(:, igrid), rhor_batch(ir))
    end do

    !
    ! Normalization
    normalization = normalization + SUM( rhor_batch(:) * weight_batch(:) )

    call teter_lda_vxc_exc(nr, rhor_batch, vrho_batch, exc_batch)

    !
    ! XC energy
    exc = exc + SUM( exc_batch(:) * weight_batch(:) * rhor_batch(:) )

    !
    ! HXC
    ! Hopefully, vrho is always negative
    do ir=1, nr
      basis_function_r_batch(:, ir) = SQRT( -weight_batch(ir) * vrho_batch(ir) ) * basis_function_r_batch(:, ir)
    end do
    call DSYRK('L', 'N', basis%nbf, nr, -1.0d0, basis_function_r_batch(1, 1), basis%nbf, 1.0d0, vhxc_ao(1,1), basis%nbf)


    deallocate(weight_batch)
    deallocate(basis_function_r_batch)
    deallocate(exc_batch)
    deallocate(rhor_batch)
    deallocate(vrho_batch)

  end do ! loop on the grid point
  !
  ! Sum up the contributions from all procs only if needed
  call grid%sum(normalization)
  call grid%sum(exc)
  call grid%sum(vhxc_ao)

  ! Symmetrize vhxc
  do ibf=1, basis%nbf
    do jbf=ibf+1, basis%nbf
      vhxc_ao(ibf, jbf) = vhxc_ao(jbf, ibf)
    end do
  end do

  write(stdout, '(/,a,2(2x,f12.6))') ' Number of electrons:', normalization
  write(stdout,  '(a,2(2x,f12.6))') '      XC energy (Ha):', exc

  !
  ! Temporary grid destroyed
  call destroy_dft_grid()

  call timer_approx_ham%stop()

end subroutine dft_approximate_vhxc


!=========================================================================
subroutine setup_hartree_mo(occupation, vhartree_mo, ehartree)

  real(dp), intent(in) :: occupation(:, :)
  real(dp), intent(out) :: vhartree_mo(:, :, :)
  real(dp), optional, intent(out) :: ehartree
  !=====
  integer :: nstate, istate, jstate, nocc, ispin
  real(dp), allocatable :: x_vector(:)
  !=====

  write(stdout, *) 'Calculate Hartree in MO basis with MO integrals'
  nstate = SIZE(occupation, DIM=1)
  nocc = get_number_occupied_states(occupation)
  allocate(x_vector(nauxil_local))

  if( .NOT. ALLOCATED(eri_3center_mo)) call die('setup_hartree_mo: MO integrals are not available')

  x_vector(:) = 0.0_dp
  do ispin=1, nspin
    do istate=1, nocc
      x_vector(:) = x_vector(:) + occupation(istate, ispin) * eri_3center_mo(:, istate, istate, ispin)
    end do
  end do
  !if( auxil%nproc > 1) call die('not coded yet how to find G=0')
  !x_vector(1) = 0.0_dp ! G=0 is removed
  do ispin=1, nspin
    do jstate=1, nstate
      do istate=1, nstate
        vhartree_mo(istate, jstate, ispin) = SUM( eri_3center_mo(:, istate, jstate, ispin) * x_vector(:) )
      end do
    end do
  end do
  deallocate(x_vector)
  call auxil%sum(vhartree_mo)

  if( PRESENT(ehartree) ) then
    ehartree = 0.0_dp
    do ispin=1, nspin
      do istate=1, nocc
        ehartree = ehartree + 0.5_dp * vhartree_mo(istate, istate, ispin) * occupation(istate, ispin) 
      end do
    end do
  end if

end subroutine setup_hartree_mo


!=========================================================================
subroutine setup_exchange_mo(occupation, sigx_mo, eexchange)

  real(dp), intent(in) :: occupation(:, :)
  real(dp), intent(out) :: sigx_mo(:, :, :)
  real(dp), optional, intent(out) :: eexchange
  !=====
  integer :: nstate, istate, nocc, ispin
  !=====

  write(stdout, *) 'Calculate Exchange in MO basis with MO integrals'
  nstate = SIZE(occupation, DIM=1)
  nocc = get_number_occupied_states(occupation)

  if( .NOT. ALLOCATED(eri_3center_mo)) call die('setup_exchange_mo: MO integrals are not available')

  sigx_mo(:, :, :) = 0.0_dp
  do ispin=1, nspin
    do istate=1, nocc
      call DSYRK('L', 'T', nstate, nauxil_local, -occupation(istate, ispin) / spin_fact, &
                 eri_3center_mo(1, 1, istate, ispin), nauxil_local, &
                 1.0d0, sigx_mo(1, 1, ispin), nstate)
    end do
    call matrix_lower_to_full(sigx_mo(:, :, ispin))
  end do
  call auxil%sum(sigx_mo)

  if( PRESENT(eexchange) ) then
    eexchange = 0.0_dp
    do ispin=1, nspin
      do istate=1, nocc
        eexchange = eexchange + 0.5_dp * sigx_mo(istate, istate, ispin) * occupation(istate, ispin)
      end do
    end do
  end if

end subroutine setup_exchange_mo


!=========================================================================
! Setup the initial c_matrix by diagonalizing an approximate Hamiltonian
!                         or by reading a Gaussian fchk
!                         or ...
subroutine init_c_matrix(basis, occupation, x_matrix, hkin, hnuc, c_matrix)

  type(basis_set), intent(in) :: basis
  real(dp), intent(in)        :: occupation(:, :)
  real(dp), intent(in)        :: x_matrix(:, :)
  real(dp), intent(in)        :: hkin(:, :), hnuc(:, :)
  real(dp), intent(out)       :: c_matrix(:, :, :)
  !=====
  integer :: nstate, istate, ilumo
  real(dp), allocatable :: one_mo(:)
  real(dp), allocatable :: htmp(:, :, :)
  real(dp) :: energy(basis%nbf, nspin)
  character(len=200)      :: file_name
  !=====

  nstate = SIZE(x_matrix, DIM=2)
  !
  !
  select case(TRIM(init_hamiltonian))
  case('GUESS', 'MIX')
    ! Calculate a very approximate vhxc based on simple gaussians density placed on atoms
    allocate(htmp(basis%nbf, basis%nbf, 1))

    call dft_approximate_vhxc(basis, htmp(:, :, 1))

    htmp(:, :, 1) = htmp(:, :, 1) + hkin(:, :) + hnuc(:, :)

    write(stdout, '(/,a)') ' Approximate hamiltonian'
    call diagonalize_hamiltonian_scalapack(htmp(:, :, 1:1), x_matrix, energy(:, 1:1), c_matrix(:, :, 1:1))

    deallocate(htmp)

  case('CORE', 'NOFT')
    allocate(htmp(basis%nbf, basis%nbf, 1))

    htmp(:, :, 1) = hkin(:, :) + hnuc(:, :)

    write(stdout, '(/,a)') ' Approximate hamiltonian'
    call diagonalize_hamiltonian_scalapack(htmp(:, :, 1:1), x_matrix, energy(:, 1:1), c_matrix(:, :, 1:1))

    deallocate(htmp)

  case('GAUSSIAN')
    write(file_name, '(2a)') TRIM(output_name), 'fchk'
    if( basis%nbf==nstate .AND. basis%gaussian_type == 'CART' ) then
      call read_guess_fchk(c_matrix, file_name, basis, nstate, nspin)
    else
      write(*, '(/,a)') ' Comment: The number of states is not equal to the number of basis functions'
      write(*, '(a)')   "          or pure/spherical basis functions are employed (set gaussian_type='cart')."
      write(*, '(a,/)') '          Using a CORE guess instead of a GAUSSIAN guess.'
      allocate(htmp(basis%nbf, basis%nbf, 1))
      htmp(:, :, 1) = hkin(:, :) + hnuc(:, :)
      write(stdout, '(/,a)') ' Approximate hamiltonian'
      call diagonalize_hamiltonian_scalapack(htmp(:, :, 1:1), x_matrix, energy(:, 1:1), c_matrix(:, :, 1:1))
      deallocate(htmp)
      c_matrix(:, :, nspin) = c_matrix(:, :, 1)
    end if

  case('CC4S_FILES')
    ! c_matrix is the identity (AO=MO)
    ! Be careful: orthonormality C**T * S* C /=1 not fulfilled here
    ! but c_matrix is not meant to be used when init_hamiltonian = 'skip'
    c_matrix(:,:,:) = 0.0_dp
    do istate=1,nstate
      c_matrix(istate,istate,1) = 1.0_dp
    end do

  case default
    call die('init_c_matrix: init_hamiltonian option is not valid')
  end select

  ! The hamiltonian is still spin-independent at this stage:
  select case(TRIM(init_hamiltonian))
  case('GAUSSIAN', 'CC4S_FILES')
    ! Don't do anything
  case default
    c_matrix(:,:,nspin) = c_matrix(:,:,1)
  end select


  ! Mixing the HOMO-LUMO for GUESS='MIX' and spin-compensated systems
  if( (TRIM(init_hamiltonian) == 'MIX' .AND. ABS(magnetization) < 1.0e-8_dp) .AND. nspin == 2 ) then
    write(stdout, '(a)') ' Guess including mixing the HOMO-LUMO'

    allocate(one_mo(basis%nbf))
    one_mo = zero
    ilumo = 0
    do istate=1, nstate
      if( occupation(istate, 2) < 1e-8 .AND. ilumo == 0) then
        ilumo = istate
      end if
    end do
    write(stdout, '(a,i5)') ' LUMO state ', ilumo
    ! Spin channel 1
    ! New HOMO = 1/sqrt(2)  ( HOMO - LUMO )
    ! New LUMO = 1/sqrt(2)  ( HOMO + LUMO )
    one_mo(:)             = ( c_matrix(:, ilumo-1, 1) + c_matrix(:, ilumo, 1) ) / SQRT(2.0_dp)
    c_matrix(:, ilumo-1, 1) = ( c_matrix(:, ilumo-1, 1) - c_matrix(:, ilumo, 1) ) / SQRT(2.0_dp)
    c_matrix(:, ilumo, 1)   = one_mo(:)
    ! Spin channel 2
    ! New HOMO = 1/sqrt(2)  ( HOMO + LUMO )
    ! New LUMO = 1/sqrt(2)  ( HOMO - LUMO )
    one_mo(:)             = ( c_matrix(:, ilumo-1, 2) + c_matrix(:, ilumo, 2) ) / SQRT(2.0_dp)
    c_matrix(:, ilumo, 2)   = ( c_matrix(:, ilumo-1, 2) - c_matrix(:, ilumo, 2) ) / SQRT(2.0_dp)
    c_matrix(:, ilumo-1, 2) = one_mo(:)
    deallocate(one_mo)
  end if


end subroutine init_c_matrix


!=========================================================================
subroutine init_c_matrix_cmplx(c_matrix, c_matrix_cmplx)

  real(dp), intent(in)     :: c_matrix(:, :, :)
  complex(dp), intent(out) :: c_matrix_cmplx(:, :, :)
  !=====
  character(len=6) :: up_down
  integer :: istate, nstate
  complex(dp) :: phase_factor
  real(dp)    :: ran_num
  !=====

  nstate = SIZE(c_matrix, DIM=2)

  up_down='      '
  write(stdout, '(/,a)') ' Adding Random Imaginary Phases '
  write(stdout, '(a,/)') ' ------------------------------ '
  do istate=1, nstate
    call random_number(ran_num) ! For complex orbs, each one has its own random phase (to have real and imaginary orbs)
    phase_factor = exp(im*ran_num)
    if( nspin==2 ) up_down='  up  '
    write(stdout, '(a,I10,a,a,f8.5,a,f8.5,a)') ' MO', istate, up_down, ': (', real(phase_factor), ',', aimag(phase_factor),')'
    c_matrix_cmplx(:, istate, 1)=phase_factor*c_matrix(:, istate, 1)
    if( nspin==2 ) then
      up_down=' down '
      phase_factor = conjg(phase_factor)
      write(stdout, '(a,I10,a,a,f8.5,a,f8.5,a)') ' MO', istate, up_down, ': (', real(phase_factor), ',', aimag(phase_factor),')'
      c_matrix_cmplx(:, istate, 2)=phase_factor*c_matrix(:, istate, 2) ! Time-rev. sym: spin-down = spin-up*
    end if
  end do
  write(stdout, *)

end subroutine init_c_matrix_cmplx


!=========================================================================
subroutine init_c_matrix_x2c(basis, c_matrix_rel, x_matrix_rel, hamiltonian_kin_nuc_rel)

  type(basis_set), intent(in) :: basis
  complex(dp), intent(in)     :: hamiltonian_kin_nuc_rel(:, :)
  complex(dp), intent(inout)  :: c_matrix_rel(:, :), x_matrix_rel(:, :)
  !=====
  integer                 :: istate, jstate, nstate, nstate_orth
  real(dp), allocatable    :: E_vec(:)
  real(dp), allocatable    :: vhxc_ao(:, :)
  complex(dp), allocatable :: hamiltonian_x2c_guess(:, :), hamiltonian_ortho(:, :), c_matrix_ortho(:, :)
  !=====
 
  nstate=2*basis%nbf                      ! AO^L spin-orbitals
  nstate_orth=SIZE(x_matrix_rel, DIM=2)   ! canonical spin-orbitals, nstate_orth <= nstate

  ! init_hamiltonian ( = CORE is alredy in c_matrix_rel )
  if( TRIM(init_hamiltonian) == 'GUESS' ) then
    allocate(vhxc_ao(basis%nbf, basis%nbf), hamiltonian_x2c_guess(nstate, nstate), E_vec(nstate_orth))
    allocate(hamiltonian_ortho(nstate_orth, nstate_orth), c_matrix_ortho(nstate_orth, nstate_orth))
    hamiltonian_x2c_guess=COMPLEX_ZERO
    call dft_approximate_vhxc(basis, vhxc_ao)
    do istate=1, nstate/2
      do jstate=1, nstate/2
         hamiltonian_x2c_guess(2*istate-1, 2*jstate-1)=vhxc_ao(istate, jstate)
         hamiltonian_x2c_guess(2*istate  , 2*jstate  )=vhxc_ao(istate, jstate)
      end do
    end do
    hamiltonian_x2c_guess=hamiltonian_x2c_guess+hamiltonian_kin_nuc_rel
    hamiltonian_ortho=MATMUL(TRANSPOSE(CONJG(x_matrix_rel)), MATMUL(hamiltonian_x2c_guess, x_matrix_rel))
    call diagonalize(' ', hamiltonian_ortho, E_vec, c_matrix_ortho)
    c_matrix_rel=MATMUL(x_matrix_rel, c_matrix_ortho)
    deallocate(vhxc_ao, hamiltonian_x2c_guess, hamiltonian_ortho, c_matrix_ortho, E_vec)
  end if

end subroutine init_c_matrix_x2c


!=========================================================================
! Calculate the H-F total energy from MO integrals
subroutine setup_hartreefock_totalenergy_mo(occupation, energy)
  real(dp), intent(in) :: occupation(:, :), energy(:, :)
  !=====
  integer :: nocc, nmo
  real(dp) :: etotal, ehartree, eexchange
  real(dp), allocatable :: htmp_mo(:, :, :)
  !=====

  if( nspin > 1) call die('setup_hartree_fock_mo: not coded for nspin > 1')

  nocc = get_number_occupied_states(occupation)
  nmo  = SIZE(occupation, DIM=1)

  ! "Band energy"
  etotal = SUM( occupation(1:nocc, :) * energy(1:nocc, :) )

  allocate(htmp_mo(nmo, nmo, nspin))
  call setup_hartree_mo(occupation, htmp_mo, ehartree)
  call setup_exchange_mo(occupation, htmp_mo, eexchange)
  deallocate(htmp_mo)

  etotal = etotal - ehartree - eexchange

  write(stdout, '(a25,f19.10)') 'HF Total Energy (Ha):', etotal

end subroutine setup_hartreefock_totalenergy_mo


end module m_hamiltonian_twobodies
!=========================================================================
