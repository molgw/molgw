!=========================================================================
! This file is part of MOLGW.
! Author: Fabien Bruneval
!
! This module contains
! the methods to perform the Atomic Orbital to Molecular Orbital transform
!
!=========================================================================
#include "molgw.h"
module m_eri_ao_mo
  use m_definitions
  use m_mpi
  use m_scalapack
  use m_memory
  use m_warning
  use m_basis_set
  use m_timing
  use m_eri
  use m_inputparam, only: nspin, has_auxil_basis
  use m_io, only: yaml_search_keyword, erase_file


  implicit none

  logical, protected :: eri_3center_mo_stay_in_memory = .FALSE.


  real(dp), protected, allocatable :: eri_3center_mo(:, :, :, :)

  ! Same content as eri_3center_mo, but stored with the auxiliary basis index
  ! LAST instead of first: eri_3center_mo_t(p, q, P, spin). 
  real(dp), protected, allocatable :: eri_3center_mo_t(:, :, :, :)

  real(dp), protected, allocatable :: eri_3center_mo_lr(:, :, :, :)

  real(dp), protected, allocatable :: eri_4center_mo_uks(:, :, :, :)

  complex(dp), protected, allocatable :: eri_3center_mo_cmplx(:, :, :, :)

  complex(dp), protected, allocatable :: eri_3center_mo_lr_cmplx(:, :, :, :)


contains


!=========================================================================
function evaluate_eri_mo(istate, jstate, ijspin, kstate, lstate, klspin)
  integer, intent(in) :: ijspin, klspin
  integer, intent(in) :: istate, jstate, kstate, lstate
  real(dp)           :: evaluate_eri_mo
  !=====

  if(has_auxil_basis) then
    evaluate_eri_mo = DOT_PRODUCT( eri_3center_mo(:, istate, jstate, ijspin) , eri_3center_mo(:, kstate, lstate, klspin) )
    call auxil%sum(evaluate_eri_mo)
  else
    evaluate_eri_mo = eri_4center_mo_uks(istate, jstate, kstate, lstate)
  end if


end function evaluate_eri_mo


!=========================================================================
function evaluate_eri_mo_ri(istate, jstate, ijspin, kstate, lstate, klspin)
  integer, intent(in) :: ijspin, klspin
  integer, intent(in) :: istate, jstate, kstate, lstate
  real(dp)           :: evaluate_eri_mo_ri
  !=====

  evaluate_eri_mo_ri = DOT_PRODUCT( eri_3center_mo(:, istate, jstate, ijspin) , eri_3center_mo(:, kstate, lstate, klspin) )

  call auxil%sum(evaluate_eri_mo_ri)

end function evaluate_eri_mo_ri


!=========================================================================
function evaluate_eri_mo_ri_lr(istate, jstate, ijspin, kstate, lstate, klspin)
  integer, intent(in) :: ijspin, klspin
  integer, intent(in) :: istate, jstate, kstate, lstate
  real(dp)           :: evaluate_eri_mo_ri_lr
  !=====

  evaluate_eri_mo_ri_lr = DOT_PRODUCT( eri_3center_mo_lr(:, istate, jstate, ijspin) , eri_3center_mo_lr(:, kstate, lstate, klspin) )

  call auxil%sum(evaluate_eri_mo_ri_lr)

end function evaluate_eri_mo_ri_lr


!=========================================================================
function evaluate_eri_mo_ri_cmplx(istate, jstate, ijspin, kstate, lstate, klspin)
  integer, intent(in) :: ijspin, klspin
  integer, intent(in) :: istate, jstate, kstate, lstate
  complex(dp)        :: evaluate_eri_mo_ri_cmplx
  !=====

  evaluate_eri_mo_ri_cmplx = SUM( eri_3center_mo_cmplx(:, istate, jstate, ijspin) &
                            * eri_3center_mo_cmplx(:, kstate, lstate, klspin) )

  call auxil%sum(evaluate_eri_mo_ri_cmplx)

end function evaluate_eri_mo_ri_cmplx
 

!=========================================================================
function evaluate_eri_mo_ri_lr_cmplx(istate, jstate, ijspin, kstate, lstate, klspin)
  integer, intent(in) :: ijspin, klspin
  integer, intent(in) :: istate, jstate, kstate, lstate
  complex(dp)        :: evaluate_eri_mo_ri_lr_cmplx
  !=====

 evaluate_eri_mo_ri_lr_cmplx=SUM( eri_3center_mo_lr_cmplx(:, istate, jstate, ijspin) &
                            * eri_3center_mo_lr_cmplx(:, kstate, lstate, klspin))
  
  call auxil%sum(evaluate_eri_mo_ri_lr_cmplx)
  
end function evaluate_eri_mo_ri_lr_cmplx
 

!=========================================================================
function evaluate_eri_mo_ri_x2c(istate, jstate, kstate, lstate)
  integer, intent(in) :: istate, jstate, kstate, lstate
  complex(dp)        :: evaluate_eri_mo_ri_x2c
  !=====

  ! La La La La,  Lb Lb Lb Lb, La Lb La Lb, and Lb La Lb La
  ! The rest of combinations (e.g. La La Lb La or La Lb Lb La, etc) are null due to tensor product definition
  evaluate_eri_mo_ri_x2c=SUM( eri_3center_mo_cmplx(:, istate, jstate, 1)*eri_3center_mo_cmplx(:, kstate, lstate, 1) & ! <La tensor_prod La | La tensor_prod La>  
                 + eri_3center_mo_cmplx(:, istate, jstate, 2)*eri_3center_mo_cmplx(:, kstate, lstate, 2)     & ! <Lb tensor_prod Lb | Lb tensor_prod Lb>
                 + eri_3center_mo_cmplx(:, istate, jstate, 1)*eri_3center_mo_cmplx(:, kstate, lstate, 2)     & ! <La tensor_prod Lb | La tensor_prod Lb>
                 + eri_3center_mo_cmplx(:, istate, jstate, 2)*eri_3center_mo_cmplx(:, kstate, lstate, 1)    )  ! <Lb tensor_prod La | Lb tensor_prod La>

  call auxil%sum(evaluate_eri_mo_ri_x2c)

end function evaluate_eri_mo_ri_x2c


!=========================================================================
pure function evaluate_eri_mo_ri_paral(istate, jstate, ijspin, kstate, lstate, klspin)
  integer, intent(in) :: ijspin, klspin
  integer, intent(in) :: istate, jstate, kstate, lstate
  real(dp)           :: evaluate_eri_mo_ri_paral
  !=====

  evaluate_eri_mo_ri_paral = DOT_PRODUCT( eri_3center_mo(:, istate, jstate, ijspin) , eri_3center_mo(:, kstate, lstate, klspin) )

end function evaluate_eri_mo_ri_paral


!=================================================================
subroutine calculate_eri_4center_mo(c_matrix, istate, ijspin, eri_mo_i)

  integer, intent(in)     :: istate, ijspin
  real(dp), intent(in)    :: c_matrix(:, :, :)
  real(dp), intent(inout) :: eri_mo_i(:, :, :, :)
  !=====
  logical, save         :: disclaimer = .TRUE.
  integer, save         :: istate_previous=0
  integer, save         :: ijspin_previous=0
  integer              :: nbf, nstate
  integer              :: klspin
  integer              :: ibf, jbf, kbf, lbf
  integer              :: lstate
  real(dp), allocatable :: eri_tmp3(:, :, :), eri_tmp2(:, :, :), eri_tmp1(:, :)
  integer(kind=int8)   :: iint
  integer              :: index_ij, index_kl, stride
  !=====

  nbf    = SIZE(c_matrix, DIM=1)
  nstate = SIZE(c_matrix, DIM=2)

  ! Check if the calculation can be skipped
  if( istate_previous == istate .AND. ijspin_previous == ijspin .AND. ANY(ABS(eri_mo_i(:, :, :, :))>1.0e-6_dp) ) then
    return
  else
    istate_previous = istate
    ijspin_previous = ijspin
  end if


  call timer_eri_4center_ao2mo%start()

  allocate(eri_tmp1(nbf, nstate))
  call clean_allocate('TMP array', eri_tmp2, nstate, nbf, nbf)
  call clean_allocate('TMP array', eri_tmp3, nbf, nbf, nbf)

  eri_tmp3(:, :, :) = 0.0_dp
  eri_mo_i(:, :, :, :) = 0.0_dp


  ! New implementation looping over the unique integrals
  ! write this disclaimer only at the first call
  if( disclaimer ) then
    write(stdout, '(1x,a)')        'AO to MO transform using the 8 permutation symmetries'
    write(stdout, '(1x,a,f9.3,a)') 'Make sure OMP_STACKSIZE is larger than ', &
                                    REAL(nbf, dp)**3 * REAL(dp, dp) / 1024.0_dp**2, ' (Mb)'
    disclaimer = .FALSE.
  end if
  !$OMP PARALLEL PRIVATE(index_ij, index_kl, ibf, jbf, kbf, lbf, stride)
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
  !$OMP DO REDUCTION(+:eri_tmp3) SCHEDULE(static, 1)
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

    eri_tmp3(jbf, kbf, lbf) = eri_tmp3(jbf, kbf, lbf) + eri_4center(iint) * c_matrix(ibf, istate, ijspin)
    if( ibf /= jbf ) then
      eri_tmp3(ibf, kbf, lbf) = eri_tmp3(ibf, kbf, lbf) + eri_4center(iint) * c_matrix(jbf, istate, ijspin)
      if( kbf /= lbf ) then
        eri_tmp3(ibf, lbf, kbf) = eri_tmp3(ibf, lbf, kbf) + eri_4center(iint) * c_matrix(jbf, istate, ijspin)
      end if
    end if
    if( kbf /= lbf ) then
      eri_tmp3(jbf, lbf, kbf) = eri_tmp3(jbf, lbf, kbf) + eri_4center(iint) * c_matrix(ibf, istate, ijspin)
    end if
    if( index_kl /= index_ij ) then
      eri_tmp3(lbf, ibf, jbf) = eri_tmp3(lbf, ibf, jbf) + eri_4center(iint) * c_matrix(kbf, istate, ijspin)
      if( ibf /= jbf ) then
        eri_tmp3(lbf, jbf, ibf) = eri_tmp3(lbf, jbf, ibf) + eri_4center(iint) * c_matrix(kbf, istate, ijspin)
        if( kbf /= lbf ) then
          eri_tmp3(kbf, jbf, ibf) = eri_tmp3(kbf, jbf, ibf) + eri_4center(iint) * c_matrix(lbf, istate, ijspin)
        end if
      end if
      if( kbf /= lbf ) then
        eri_tmp3(kbf, ibf, jbf) = eri_tmp3(kbf, ibf, jbf) + eri_4center(iint) * c_matrix(lbf, istate, ijspin)
      end if
    end if
  end do
  !$OMP END DO
  !$OMP END PARALLEL


  call DGEMM('T', 'N', nstate, nbf*nbf, nbf, 1.0d0, c_matrix(1, 1, ijspin), nbf, &
                                              eri_tmp3(1, 1, 1), nbf,    &
                                        0.0d0, eri_tmp2(1, 1, 1), nstate)

  do klspin=1, nspin
    do lbf=1, nbf
      call DGEMM('N', 'N', nstate, nstate, nbf, 1.0d0, eri_tmp2(1, 1, lbf), nstate,    &
                                                 c_matrix(1, 1, klspin), nbf, &
                                           0.0d0, eri_tmp3(1, 1, lbf), nbf)
    end do

    do lstate=1, nstate
      eri_tmp1(:, :) = TRANSPOSE( eri_tmp3(1:nstate, lstate, 1:nbf) )

      call DGEMM('T', 'N', nstate, nstate, nbf, 1.0d0, eri_tmp1(1, 1), nbf,              &
                                                c_matrix(1, 1, klspin), nbf,  &
                                           0.0d0, eri_mo_i(1, 1, lstate, klspin), nstate)

    end do
  end do !klspin

  deallocate(eri_tmp1)
  call clean_deallocate('TMP array', eri_tmp2)
  call clean_deallocate('TMP array', eri_tmp3)

  call timer_eri_4center_ao2mo%stop()

end subroutine calculate_eri_4center_mo


!=================================================================
subroutine calculate_eri_4center_mo_uks(c_matrix, nstate_min, nstate_max)

  real(dp), intent(in)    :: c_matrix(:, :, :)
  integer, intent(in)     :: nstate_min, nstate_max
  !=====
  integer              :: nbf, nstate, nstate_maxmin
  integer              :: ijspin, klspin
  integer              :: ibf, jbf, kbf, lbf
  integer              :: istate, jstate
  real(dp), allocatable :: eri_tmp3(:, :, :), eri_tmp2(:, :, :), eri_tmp1(:, :), eri_tmp1b(:, :)
  integer(kind=int8)   :: iint
  integer              :: index_ij, index_kl, stride
  !=====

  nbf    = SIZE(c_matrix, DIM=1)
  nstate = SIZE(c_matrix, DIM=2)

  write(stdout, '(/,1x,a)') 'Calculate all the 4-center MO integrals at once (using the 8 permutation symmetries)'
  write(stdout, '(1x,a,f9.3,a)') 'Make sure OMP_STACKSIZE is larger than ', REAL(nbf, dp)**3 * 8.0_dp / 1024.0_dp**2, ' (Mb)'

  if( nspin /= 1 ) call die('calculate_eri_4center_mo_uks: requires spin-restricted calculation')
  ! spin-unrestricted will be coded later
  ijspin = 1

  call timer_eri_4center_ao2mo%start()

  call clean_allocate('4-center MO integrals', eri_4center_mo_uks, &
                      nstate_min, nstate_max, nstate_min, nstate_max, nstate_min, nstate_max, nstate_min, nstate_max)
  eri_4center_mo_uks(:, :, :, :) = 0.0_dp
  nstate_maxmin = nstate_max - nstate_min + 1

  allocate(eri_tmp1(nstate_maxmin, nbf))
  allocate(eri_tmp1b(nbf, nbf))
  call clean_allocate('TMP array', eri_tmp2, nstate_maxmin, nbf, nbf)
  call clean_allocate('TMP array', eri_tmp3, nbf, nbf, nbf)


  do istate=nstate_min, nstate_max
    if( MODULO( istate - nstate_min , poorman%nproc ) /= poorman%rank ) cycle

    eri_tmp3(:, :, :) = 0.0_dp

    !$OMP PARALLEL PRIVATE(index_ij, index_kl, ibf, jbf, kbf, lbf, stride)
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
    !$OMP DO REDUCTION(+:eri_tmp3) SCHEDULE(static, 1)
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

      eri_tmp3(jbf, kbf, lbf) = eri_tmp3(jbf, kbf, lbf) + eri_4center(iint) * c_matrix(ibf, istate, ijspin)
      if( ibf /= jbf ) then
        eri_tmp3(ibf, kbf, lbf) = eri_tmp3(ibf, kbf, lbf) + eri_4center(iint) * c_matrix(jbf, istate, ijspin)
        if( kbf /= lbf ) then
          eri_tmp3(ibf, lbf, kbf) = eri_tmp3(ibf, lbf, kbf) + eri_4center(iint) * c_matrix(jbf, istate, ijspin)
        end if
      end if
      if( kbf /= lbf ) then
        eri_tmp3(jbf, lbf, kbf) = eri_tmp3(jbf, lbf, kbf) + eri_4center(iint) * c_matrix(ibf, istate, ijspin)
      end if
      if( index_kl /= index_ij ) then
        eri_tmp3(lbf, ibf, jbf) = eri_tmp3(lbf, ibf, jbf) + eri_4center(iint) * c_matrix(kbf, istate, ijspin)
        if( ibf /= jbf ) then
          eri_tmp3(lbf, jbf, ibf) = eri_tmp3(lbf, jbf, ibf) + eri_4center(iint) * c_matrix(kbf, istate, ijspin)
          if( kbf /= lbf ) then
            eri_tmp3(kbf, jbf, ibf) = eri_tmp3(kbf, jbf, ibf) + eri_4center(iint) * c_matrix(lbf, istate, ijspin)
          end if
        end if
        if( kbf /= lbf ) then
          eri_tmp3(kbf, ibf, jbf) = eri_tmp3(kbf, ibf, jbf) + eri_4center(iint) * c_matrix(lbf, istate, ijspin)
        end if
      end if
    end do
    !$OMP END DO
    !$OMP END PARALLEL

    call DGEMM('T', 'N', nstate_maxmin, nbf*nbf, nbf, 1.0d0, c_matrix(1, nstate_min, ijspin), nbf, &
                                                   eri_tmp3(1, 1, 1), nbf,             &
                                             0.0d0, eri_tmp2(1, 1, 1), nstate_maxmin)

    do klspin=1, nspin
      do jstate=nstate_min, nstate_max
        eri_tmp1b(:, :) = eri_tmp2(jstate-nstate_min+1, :, 1:nbf)
        call DGEMM('T', 'N', nstate_maxmin, nbf, nbf, 1.0d0, c_matrix(1, nstate_min, klspin), nbf,   &
                                                                 eri_tmp1b(1, 1), nbf,                  &
                                                           0.0d0, eri_tmp1(nstate_min, 1), nstate_maxmin)

        call DGEMM('N', 'N', nstate_maxmin, nstate_maxmin, nbf, &
                                              1.0d0, eri_tmp1(1, 1), nstate_maxmin,              &
                                                    c_matrix(1, nstate_min, klspin), nbf,  &
                                              0.0d0, eri_4center_mo_uks(nstate_min, nstate_min, jstate, istate), nstate_maxmin)
      end do
    end do !klspin

  end do !istate

  deallocate(eri_tmp1)
  deallocate(eri_tmp1b)
  call clean_deallocate('TMP array', eri_tmp2)
  call clean_deallocate('TMP array', eri_tmp3)

  call poorman%sum(eri_4center_mo_uks)

  call timer_eri_4center_ao2mo%stop()

end subroutine calculate_eri_4center_mo_uks


!=================================================================
subroutine destroy_eri_4center_mo_uks()
  !=====
  !=====

  call clean_deallocate('4-center MO integrals', eri_4center_mo_uks)

end subroutine destroy_eri_4center_mo_uks


!=================================================================
subroutine calculate_eri_3center_mo(c_matrix, mstate_min, mstate_max, nstate_min, nstate_max, timing, verbose, long_range, &
                                    only_one_spin)
  real(dp), intent(in)         :: c_matrix(:, :, :)
  integer, optional, intent(in) :: mstate_min, mstate_max, nstate_min, nstate_max
  type(timer), optional, intent(inout) :: timing
  logical, optional, intent(in) :: verbose, long_range, only_one_spin
  !=====
  logical              :: verbose_, lr_exists=.TRUE.
  integer              :: nbf, nstate, nspin_
  integer              :: mstate_min_, mstate_max_, nstate_min_, nstate_max_
  integer              :: mstate_count_, nstate_count_
  integer              :: kbf, lbf, iauxil
  integer              :: klspin
  real(dp), allocatable :: tmp1(:, :), tmp2(:, :), c_t(:, :)
  integer              :: ipair
  !=====

  nspin_ = nspin

  if( PRESENT(only_one_spin) ) then
    if( only_one_spin ) nspin_ = 1
  end if

  if( PRESENT(long_range) ) then
    if( long_range .AND. (.NOT. ALLOCATED(eri_3center_mo_lr)) ) lr_exists = .FALSE.
  end if

  ! eri_3center_mo(_lr) is/are already allocated, then assume that you know what you are doing
  if( ALLOCATED(eri_3center_mo) .AND. lr_exists ) then
    return
  end if

  if( PRESENT(timing) ) then
    call timing%start()
  else
    call timer_eri_3center_ao2mo%start()
  end if

  if(PRESENT(verbose)) then
    verbose_ = verbose
  else
    verbose_ = .TRUE.
  end if
  if(verbose_) then
    write(stdout, '(/,a)') ' Calculate 3-center integrals on molecular orbitals: AO -> MO transform'
  end if

  nbf    = SIZE(c_matrix, DIM=1)
  nstate = SIZE(c_matrix, DIM=2)

  if( PRESENT(mstate_min) ) then
    mstate_min_ = mstate_min
  else
    mstate_min_ = 1
  end if

  if( PRESENT(mstate_max) ) then
    mstate_max_ = mstate_max
  else
    mstate_max_ = nstate
  end if

  if( PRESENT(nstate_min) ) then
    nstate_min_ = nstate_min
  else
    nstate_min_ = 1
  end if

  if( PRESENT(nstate_max) ) then
    nstate_max_ = nstate_max
  else
    nstate_max_ = nstate
  end if

  mstate_count_ = mstate_max_ - mstate_min_ + 1
  nstate_count_ = nstate_max_ - nstate_min_ + 1

  !TODO merge the 2 last indexes to save a factor 2! (i<->j symmetry)
  call clean_allocate('3-center MO integrals', eri_3center_mo, 1, nauxil_local, &
                     mstate_min_, mstate_max_, nstate_min_, nstate_max_, 1, nspin_, verbose_)
  if(PRESENT(long_range)) then
    call clean_allocate('3-center_lr MO integrals', eri_3center_mo_lr, 1, nauxil_local_lr, &
                     mstate_min_, mstate_max_, nstate_min_, nstate_max_, 1, nspin_, verbose_)
    eri_3center_mo_lr(:, :, :, :) = 0.0_dp
  end if
  eri_3center_mo(:, :, :, :) = 0.0_dp

  call clean_allocate('TMP 3-center ints', tmp1, nstate_min_, nstate_max_, 1, nbf, verbose_)
  call clean_allocate('TMP 3-center ints', c_t , nstate_min_, nstate_max_, 1, nbf, verbose_)
  call clean_allocate('TMP 3-center ints', tmp2, mstate_min_, mstate_max_, nstate_min_, nstate_max_, verbose_)

  do klspin=1, nspin_

    c_t(:, :)  = TRANSPOSE( c_matrix(:, nstate_min_:nstate_max_, klspin) )

    do iauxil=1, nauxil_local
      if( MODULO( iauxil - 1 , poorman%nproc ) /= poorman%rank ) cycle

      tmp1(:, :) = 0.0_dp
      !$OMP PARALLEL PRIVATE(kbf, lbf)
      !$OMP DO REDUCTION(+:tmp1)
      do ipair=1, npair
        kbf = index_basis(1, ipair)
        lbf = index_basis(2, ipair)
        tmp1(:, kbf) = tmp1(:, kbf) +  c_t(:, lbf) * eri_3center(ipair, iauxil)
        tmp1(:, lbf) = tmp1(:, lbf) +  c_t(:, kbf) * eri_3center(ipair, iauxil)
      end do
      !$OMP END DO
      !$OMP END PARALLEL

      ! Transformation of the second index
      call DGEMM('T', 'T', mstate_count_, nstate_count_, nbf, &
                 1.0d0, c_matrix(1, mstate_min_, klspin), nbf, &
                       tmp1(nstate_min_, 1), nstate_count_,   &
                 0.0d0, tmp2(mstate_min_, nstate_min_), mstate_count_)

      ! Transposition (ij, P) -> (P, ij) happens here!
      eri_3center_mo(iauxil, mstate_min_:mstate_max_, nstate_min_:nstate_max_, klspin) &
                                  = tmp2(mstate_min_:mstate_max_, nstate_min_:nstate_max_)

    end do !iauxil

    if(PRESENT(long_range)) then
      do iauxil=1, nauxil_local_lr
        if( MODULO( iauxil - 1 , poorman%nproc ) /= poorman%rank ) cycle

        tmp1(:, :) = 0.0_dp
        !$OMP PARALLEL PRIVATE(kbf, lbf)
        !$OMP DO REDUCTION(+:tmp1)
        do ipair=1, npair
          kbf = index_basis(1, ipair)
          lbf = index_basis(2, ipair)
          tmp1(:, kbf) = tmp1(:, kbf) +  c_t(:, lbf) * eri_3center_lr(ipair, iauxil)
          tmp1(:, lbf) = tmp1(:, lbf) +  c_t(:, kbf) * eri_3center_lr(ipair, iauxil)
        end do
        !$OMP END DO
        !$OMP END PARALLEL

        ! Transformation of the second index
        call DGEMM('T', 'T', mstate_count_, nstate_count_, nbf, &
                   1.0d0, c_matrix(1, mstate_min_, klspin), nbf, &
                         tmp1(nstate_min_, 1), nstate_count_,   &
                   0.0d0, tmp2(mstate_min_, nstate_min_), mstate_count_)

        ! Transposition (ij, P) -> (P, ij) happens here!
        eri_3center_mo_lr(iauxil, mstate_min_:mstate_max_, nstate_min_:nstate_max_, klspin) &
                                    = tmp2(mstate_min_:mstate_max_, nstate_min_:nstate_max_)

      end do !iauxil_lr
    end if

  end do !klspin

  call clean_deallocate('TMP 3-center ints', tmp2, verbose_)
  call clean_deallocate('TMP 3-center ints', c_t, verbose_)
  call clean_deallocate('TMP 3-center ints', tmp1, verbose_)

  call poorman%sum(eri_3center_mo)
  if( PRESENT(long_range) ) call poorman%sum(eri_3center_mo_lr)

  if( PRESENT(timing) ) then
    call timing%stop()
  else
    call timer_eri_3center_ao2mo%stop()
  end if

end subroutine calculate_eri_3center_mo


!=========================================================================
! Same transform as calculate_eri_3center_mo, but stored in
! eri_3center_mo_t(p,q,P,spin): the auxiliary basis index is LAST, not
! first, so that eri_3center_mo_t(:,:,iaux,ispin) is a contiguous
! (nstate,nstate) submatrix (see the eri_3center_mo_t declaration above).
!=========================================================================
subroutine calculate_eri_3center_mo_t(c_matrix, mstate_min, mstate_max, nstate_min, nstate_max, timing, verbose, &
                                      only_one_spin)
  real(dp), intent(in)         :: c_matrix(:, :, :)
  integer, optional, intent(in) :: mstate_min, mstate_max, nstate_min, nstate_max
  type(timer), optional, intent(inout) :: timing
  logical, optional, intent(in) :: verbose, only_one_spin
  !=====
  logical              :: verbose_
  integer              :: nbf, nstate, nspin_
  integer              :: mstate_min_, mstate_max_, nstate_min_, nstate_max_
  integer              :: mstate_count_, nstate_count_
  integer              :: kbf, lbf, iauxil
  integer              :: klspin
  real(dp), allocatable :: tmp1(:, :), tmp2(:, :), c_t(:, :)
  integer              :: ipair
  !=====

  nspin_ = nspin

  if( PRESENT(only_one_spin) ) then
    if( only_one_spin ) nspin_ = 1
  end if

  ! eri_3center_mo_t is already allocated, then assume that you know what you are doing
  if( ALLOCATED(eri_3center_mo_t) ) then
    return
  end if

  if( PRESENT(timing) ) then
    call timing%start()
  else
    call timer_eri_3center_ao2mo%start()
  end if

  if(PRESENT(verbose)) then
    verbose_ = verbose
  else
    verbose_ = .TRUE.
  end if
  if(verbose_) then
    write(stdout, '(/,a)') ' Calculate 3-center integrals on molecular orbitals: AO -> MO transform (aux-last order)'
  end if

  nbf    = SIZE(c_matrix, DIM=1)
  nstate = SIZE(c_matrix, DIM=2)

  if( PRESENT(mstate_min) ) then
    mstate_min_ = mstate_min
  else
    mstate_min_ = 1
  end if

  if( PRESENT(mstate_max) ) then
    mstate_max_ = mstate_max
  else
    mstate_max_ = nstate
  end if

  if( PRESENT(nstate_min) ) then
    nstate_min_ = nstate_min
  else
    nstate_min_ = 1
  end if

  if( PRESENT(nstate_max) ) then
    nstate_max_ = nstate_max
  else
    nstate_max_ = nstate
  end if

  mstate_count_ = mstate_max_ - mstate_min_ + 1
  nstate_count_ = nstate_max_ - nstate_min_ + 1

  call clean_allocate('3-center MO integrals (t)', eri_3center_mo_t, mstate_min_, mstate_max_, &
                     nstate_min_, nstate_max_, 1, nauxil_local, 1, nspin_, verbose_)
  eri_3center_mo_t(:, :, :, :) = 0.0_dp

  call clean_allocate('TMP 3-center ints', tmp1, nstate_min_, nstate_max_, 1, nbf, verbose_)
  call clean_allocate('TMP 3-center ints', c_t , nstate_min_, nstate_max_, 1, nbf, verbose_)
  call clean_allocate('TMP 3-center ints', tmp2, mstate_min_, mstate_max_, nstate_min_, nstate_max_, verbose_)

  do klspin=1, nspin_

    c_t(:, :)  = TRANSPOSE( c_matrix(:, nstate_min_:nstate_max_, klspin) )

    do iauxil=1, nauxil_local
      if( MODULO( iauxil - 1 , poorman%nproc ) /= poorman%rank ) cycle

      tmp1(:, :) = 0.0_dp
      !$OMP PARALLEL PRIVATE(kbf, lbf)
      !$OMP DO REDUCTION(+:tmp1)
      do ipair=1, npair
        kbf = index_basis(1, ipair)
        lbf = index_basis(2, ipair)
        tmp1(:, kbf) = tmp1(:, kbf) +  c_t(:, lbf) * eri_3center(ipair, iauxil)
        tmp1(:, lbf) = tmp1(:, lbf) +  c_t(:, kbf) * eri_3center(ipair, iauxil)
      end do
      !$OMP END DO
      !$OMP END PARALLEL

      ! Transformation of the second index
      call DGEMM('T', 'T', mstate_count_, nstate_count_, nbf, &
                 1.0d0, c_matrix(1, mstate_min_, klspin), nbf, &
                       tmp1(nstate_min_, 1), nstate_count_,   &
                 0.0d0, tmp2(mstate_min_, nstate_min_), mstate_count_)

      ! Unlike calculate_eri_3center_mo, no (ij,P)->(P,ij) transposition
      ! happens here: the auxiliary index P=iauxil stays last.
      eri_3center_mo_t(mstate_min_:mstate_max_, nstate_min_:nstate_max_, iauxil, klspin) &
                                  = tmp2(mstate_min_:mstate_max_, nstate_min_:nstate_max_)

    end do !iauxil

  end do !klspin

  call clean_deallocate('TMP 3-center ints', tmp2, verbose_)
  call clean_deallocate('TMP 3-center ints', c_t, verbose_)
  call clean_deallocate('TMP 3-center ints', tmp1, verbose_)

  call poorman%sum(eri_3center_mo_t)

  if( PRESENT(timing) ) then
    call timing%stop()
  else
    call timer_eri_3center_ao2mo%stop()
  end if

end subroutine calculate_eri_3center_mo_t


!=================================================================
! Calculate LR Coulomb integrals and place them in eri_3center_mo
subroutine calculate_eri_3center_mo_lr(c_matrix, mstate_min, mstate_max, nstate_min, nstate_max, timing, verbose)
  real(dp), intent(in)         :: c_matrix(:, :, :)
  integer, optional, intent(in) :: mstate_min, mstate_max, nstate_min, nstate_max
  type(timer), optional, intent(inout) :: timing
  logical, optional, intent(in) :: verbose
  !=====
  logical              :: verbose_
  integer              :: nbf, nstate
  integer              :: mstate_min_, mstate_max_, nstate_min_, nstate_max_
  integer              :: mstate_count_, nstate_count_
  integer              :: kbf, lbf, iauxil, nauxil_local_
  integer              :: klspin
  real(dp), allocatable :: tmp1(:, :), tmp2(:, :), c_t(:, :)
  integer              :: ipair
  !=====

  ! eri_3center_mo is already allocated, then assume that you know what you are doing
  if( ALLOCATED(eri_3center_mo) ) then
    return
  end if

  if( PRESENT(timing) ) then
    call timing%start()
  else
    call timer_eri_3center_ao2mo%start()
  end if

  if(PRESENT(verbose)) then
    verbose_ = verbose
  else
    verbose_ = .TRUE.
  end if
  if(verbose_) then
    write(stdout, '(/,a)') ' Calculate 3-center integrals on molecular orbitals: AO -> MO transform'
  end if

  nbf    = SIZE(c_matrix, DIM=1)
  nstate = SIZE(c_matrix, DIM=2)

  if( PRESENT(mstate_min) ) then
    mstate_min_ = mstate_min
  else
    mstate_min_ = 1
  end if

  if( PRESENT(mstate_max) ) then
    mstate_max_ = mstate_max
  else
    mstate_max_ = nstate
  end if

  if( PRESENT(nstate_min) ) then
    nstate_min_ = nstate_min
  else
    nstate_min_ = 1
  end if

  if( PRESENT(nstate_max) ) then
    nstate_max_ = nstate_max
  else
    nstate_max_ = nstate
  end if

  mstate_count_ = mstate_max_ - mstate_min_ + 1
  nstate_count_ = nstate_max_ - nstate_min_ + 1

  nauxil_local_ = nauxil_local_lr
  !TODO merge the 2 last indexes to save a factor 2! (i<->j symmetry)
  call clean_allocate('3-center MO integrals', eri_3center_mo, 1, nauxil_local_, &
                     mstate_min_, mstate_max_, nstate_min_, nstate_max_, 1, nspin, verbose_)
  eri_3center_mo(:, :, :, :) = 0.0_dp

  call clean_allocate('TMP 3-center ints', tmp1, mstate_min_, mstate_max_, 1, nbf, verbose_)
  call clean_allocate('TMP 3-center ints', c_t , mstate_min_, mstate_max_, 1, nbf, verbose_)
  call clean_allocate('TMP 3-center ints', tmp2, mstate_min_, mstate_max_, nstate_min_, nstate_max_, verbose_)

  do klspin=1, nspin

    c_t(:, :)  = TRANSPOSE( c_matrix(:, mstate_min_:mstate_max_, klspin) )

    do iauxil=1, nauxil_local_
      if( MODULO( iauxil - 1 , poorman%nproc ) /= poorman%rank ) cycle

      tmp1(:, :) = 0.0_dp
      !$OMP PARALLEL PRIVATE(kbf, lbf)
      !$OMP DO REDUCTION(+:tmp1)
      do ipair=1, npair
        kbf = index_basis(1, ipair)
        lbf = index_basis(2, ipair)
        tmp1(:, kbf) = tmp1(:, kbf) +  c_t(:, lbf) * eri_3center_lr(ipair, iauxil)
        tmp1(:, lbf) = tmp1(:, lbf) +  c_t(:, kbf) * eri_3center_lr(ipair, iauxil)
      end do
      !$OMP END DO
      !$OMP END PARALLEL

      ! Transformation of the second index
      call DGEMM('N', 'N', mstate_count_, nstate_count_, nbf, &
                 1.0d0, tmp1(mstate_min_, 1), mstate_count_,   &
                       c_matrix(1, nstate_min_, klspin), nbf, &
                 0.0d0, tmp2(mstate_min_, nstate_min_), mstate_count_)

      ! Transposition happens here!
      eri_3center_mo(iauxil, mstate_min_:mstate_max_, nstate_min_:nstate_max_, klspin) &
                                  = tmp2(mstate_min_:mstate_max_, nstate_min_:nstate_max_)

    end do !iauxil

  end do !klspin

  call clean_deallocate('TMP 3-center ints', tmp2, verbose_)
  call clean_deallocate('TMP 3-center ints', c_t, verbose_)
  call clean_deallocate('TMP 3-center ints', tmp1, verbose_)

  call poorman%sum(eri_3center_mo)

  if( PRESENT(timing) ) then
    call timing%stop()
  else
    call timer_eri_3center_ao2mo%stop()
  end if

end subroutine calculate_eri_3center_mo_lr


!=================================================================
subroutine calculate_eri_3center_mo_cmplx(c_matrix_cmplx, mstate_min, mstate_max, nstate_min, nstate_max, timing, verbose, &
                                          long_range, only_one_spin)
  complex(dp), intent(in)         :: c_matrix_cmplx(:, :, :)
  integer, optional, intent(in) :: mstate_min, mstate_max, nstate_min, nstate_max
  type(timer), optional, intent(inout) :: timing
  logical, optional, intent(in) :: verbose, long_range, only_one_spin
  !=====
  logical              :: verbose_, lr_exists=.true.
  integer              :: nbf, nstate, nspin_
  integer              :: mstate_min_, mstate_max_, nstate_min_, nstate_max_
  integer              :: mstate_count_, nstate_count_
  integer              :: kbf, lbf, iauxil
  integer              :: klspin
  complex(dp), allocatable :: tmp1_cmplx(:, :), tmp2_cmplx(:, :), c_t_cmplx(:, :)
  integer              :: ipair
  !=====

  nspin_ = nspin

  if( PRESENT(only_one_spin) ) then
    if( only_one_spin ) nspin_ = 1
  end if

  if( PRESENT(long_range) ) then
    if( long_range .AND. (.NOT. ALLOCATED(eri_3center_mo_lr_cmplx)) ) lr_exists=.FALSE.
  end if

  ! eri_3center_mo(_lr) is/are already allocated, then assume that you know what you are doing
  if( ALLOCATED(eri_3center_mo_cmplx) .AND. lr_exists ) then
    return
  end if

  if( PRESENT(timing) ) then
    call timing%start()
  else
    call timer_eri_3center_ao2mo%start()
  end if

  if(PRESENT(verbose)) then
    verbose_ = verbose
  else
    verbose_ = .TRUE.
  end if
  if(verbose_) then
    write(stdout, '(/,a)') ' Calculate 3-center integrals on molecular orbitals: AO -> MO transform'
  end if

  nbf    = SIZE(c_matrix_cmplx, DIM=1)
  nstate = SIZE(c_matrix_cmplx, DIM=2)

  if( PRESENT(mstate_min) ) then
    mstate_min_ = mstate_min
  else
    mstate_min_ = 1
  end if

  if( PRESENT(mstate_max) ) then
    mstate_max_ = mstate_max
  else
    mstate_max_ = nstate
  end if

  if( PRESENT(nstate_min) ) then
    nstate_min_ = nstate_min
  else
    nstate_min_ = 1
  end if

  if( PRESENT(nstate_max) ) then
    nstate_max_ = nstate_max
  else
    nstate_max_ = nstate
  end if

  mstate_count_ = mstate_max_ - mstate_min_ + 1
  nstate_count_ = nstate_max_ - nstate_min_ + 1

  !TODO merge the 2 last indexes to save a factor 2! (i<->j symmetry)
  call clean_allocate('3-center MO integrals', eri_3center_mo_cmplx, 1, nauxil_local, &
                      mstate_min_, mstate_max_, nstate_min_, nstate_max_, 1, nspin_, verbose_)
  if(PRESENT(long_range)) then
    call clean_allocate('3-center_lr MO integrals', eri_3center_mo_lr_cmplx, 1, nauxil_local_lr, &
                     mstate_min_, mstate_max_, nstate_min_, nstate_max_, 1, nspin_, verbose_)
    eri_3center_mo_lr_cmplx(:, :, :, :) = (0.0_dp, 0.0_dp)
  end if
  eri_3center_mo_cmplx(:, :, :, :) = (0.0_dp, 0.0_dp)

  call clean_allocate('TMP 3-center ints', tmp1_cmplx, mstate_min_, mstate_max_, 1, nbf, verbose_)
  call clean_allocate('TMP 3-center ints', c_t_cmplx , mstate_min_, mstate_max_, 1, nbf, verbose_)
  call clean_allocate('TMP 3-center ints', tmp2_cmplx, mstate_min_, mstate_max_, nstate_min_, nstate_max_, verbose_)

  do klspin=1, nspin_

    c_t_cmplx(:, :)  = CONJG( TRANSPOSE( c_matrix_cmplx(:, mstate_min_:mstate_max_, klspin) ) )

    do iauxil=1, nauxil_local
      if( MODULO( iauxil - 1 , poorman%nproc ) /= poorman%rank ) cycle

      tmp1_cmplx(:, :) = complex_zero
      !$OMP PARALLEL PRIVATE(kbf, lbf)
      !$OMP DO REDUCTION(+:tmp1_cmplx)
      do ipair=1, npair
        kbf = index_basis(1, ipair)
        lbf = index_basis(2, ipair)
        tmp1_cmplx(:, kbf) = tmp1_cmplx(:, kbf) +  c_t_cmplx(:, lbf) * eri_3center(ipair, iauxil)
        tmp1_cmplx(:, lbf) = tmp1_cmplx(:, lbf) +  c_t_cmplx(:, kbf) * eri_3center(ipair, iauxil)
      end do
      !$OMP END DO
      !$OMP END PARALLEL

      ! Transformation of the second index
      call ZGEMM('N', 'N', mstate_count_, nstate_count_, nbf, &
                 complex_one, tmp1_cmplx(mstate_min_, 1), mstate_count_,   &
                       c_matrix_cmplx(1, nstate_min_, klspin), nbf, &
                 complex_zero, tmp2_cmplx(mstate_min_, nstate_min_), mstate_count_)

      ! Transposition happens here!
      eri_3center_mo_cmplx(iauxil, mstate_min_:mstate_max_, nstate_min_:nstate_max_, klspin) &
                                  = tmp2_cmplx(mstate_min_:mstate_max_, nstate_min_:nstate_max_)

    end do !iauxil

    if(PRESENT(long_range)) then
      do iauxil=1, nauxil_local_lr
        if( MODULO( iauxil - 1 , poorman%nproc ) /= poorman%rank ) cycle

        tmp1_cmplx(:, :) = complex_zero
        !$OMP PARALLEL PRIVATE(kbf, lbf)
        !$OMP DO REDUCTION(+:tmp1_cmplx)
        do ipair=1, npair
          kbf = index_basis(1, ipair)
          lbf = index_basis(2, ipair)
          tmp1_cmplx(:, kbf) = tmp1_cmplx(:, kbf) +  c_t_cmplx(:, lbf) * eri_3center_lr(ipair, iauxil)
          tmp1_cmplx(:, lbf) = tmp1_cmplx(:, lbf) +  c_t_cmplx(:, kbf) * eri_3center_lr(ipair, iauxil)
        end do
        !$OMP END DO
        !$OMP END PARALLEL

        ! Transformation of the second index
        call ZGEMM('N', 'N', mstate_count_, nstate_count_, nbf, &
                   complex_one, tmp1_cmplx(mstate_min_, 1), mstate_count_,   &
                         c_matrix_cmplx(1, nstate_min_, klspin), nbf, &
                   complex_zero, tmp2_cmplx(mstate_min_, nstate_min_), mstate_count_)
  
        ! Transposition (ij, P) -> (P, ij) happens here!
        eri_3center_mo_lr_cmplx(iauxil, mstate_min_:mstate_max_, nstate_min_:nstate_max_, klspin) &
                                    = tmp2_cmplx(mstate_min_:mstate_max_, nstate_min_:nstate_max_)
    
      end do !iauxil_lr
    end if

  end do !klspin

  call clean_deallocate('TMP 3-center ints', tmp2_cmplx, verbose_)
  call clean_deallocate('TMP 3-center ints', c_t_cmplx, verbose_)
  call clean_deallocate('TMP 3-center ints', tmp1_cmplx, verbose_)

  call poorman%sum(eri_3center_mo_cmplx)
  if( PRESENT(long_range) ) call poorman%sum(eri_3center_mo_lr_cmplx)

  if( PRESENT(timing) ) then
    call timing%stop()
  else
    call timer_eri_3center_ao2mo%stop()
  end if

end subroutine calculate_eri_3center_mo_cmplx


!=================================================================
subroutine calculate_eri_3center_mo_no(c_matrix_mo_no, eri_3center_no, timing, verbose)
  real(dp), intent(in)          :: c_matrix_mo_no(:, :, :)
  real(dp), allocatable, intent(out) :: eri_3center_no(:, :, :, :)
  type(timer), optional, intent(inout) :: timing
  logical, optional, intent(in) :: verbose
  !=====
  logical              :: verbose_, lr_exists=.TRUE.
  integer              :: nmo, nstate, nno, nspin_
  integer              :: mstate_min_, mstate_max_, nstate_min_, nstate_max_
  integer              :: mstate_count_, nstate_count_
  integer              :: kbf, lbf, iauxil
  integer              :: klspin
  real(dp), allocatable :: tmp1(:, :), tmp2(:, :), tmp3(:, :)
  integer              :: ipair
  !=====

  nspin_ = nspin

  ! eri_3center_mo is needed allocated, then assume that you know what you are doing
  if( .NOT. ALLOCATED(eri_3center_mo) ) then
    call die('calculate_eri_3center_mo_no: bug: eri_3center_mo is needed at this stage')
  end if

  if( PRESENT(timing) ) then
    call timing%start()
  else
    call timer_eri_3center_ao2mo%start()
  end if

  if(PRESENT(verbose)) then
    verbose_ = verbose
  else
    verbose_ = .TRUE.
  end if
  if(verbose_) then
    write(stdout, '(/,a)') ' Calculate 3-center integrals on molecular orbitals: AO -> MO transform'
  end if

  nmo = SIZE(c_matrix_mo_no, DIM=1)
  nno = SIZE(c_matrix_mo_no, DIM=2)

  mstate_min_ = 1
  mstate_max_ = nno
  nstate_min_ = 1
  nstate_max_ = nno

  mstate_count_ = mstate_max_ - mstate_min_ + 1
  nstate_count_ = nstate_max_ - nstate_min_ + 1

  call clean_allocate('3-center NO integrals', eri_3center_no, 1, nauxil_local, &
                      mstate_min_, mstate_max_, nstate_min_, nstate_max_, 1, nspin_, verbose_)
  eri_3center_no(:, :, :, :) = 0.0_dp

  call clean_allocate('TMP 3-center ints', tmp1, 1, nmo, 1, nmo, verbose_)
  call clean_allocate('TMP 3-center ints', tmp2, mstate_min_, mstate_max_, 1, nmo, verbose_)
  call clean_allocate('TMP 3-center ints', tmp3, mstate_min_, mstate_max_, nstate_min_, nstate_max_, verbose_)

  do klspin=1, nspin_

    do iauxil=1, nauxil_local
      if( MODULO( iauxil - 1 , poorman%nproc ) /= poorman%rank ) cycle

      tmp1(:, :) = eri_3center_mo(iauxil, :, :, klspin)
      ! Transformation of the first state index
      tmp2(:, :) = MATMUL( TRANSPOSE(c_matrix_mo_no(:, :, klspin)) , tmp1(:, :) )

      ! Transformation of the second state index
      tmp3(:, :) = MATMUL( tmp2(:, :), c_matrix_mo_no(:, :, klspin) )

      !! Transformation of the second state index
      !call DGEMM('T', 'T', mstate_count_, nstate_count_, nmo, &
      !           1.0d0, c_matrix(1, mstate_min_, klspin), nmo, &
      !                 tmp1(nstate_min_, 1), nstate_count_,   &
      !           0.0d0, tmp2(mstate_min_, nstate_min_), mstate_count_)

      ! Transposition (ij, P) -> (P, ij) happens here!
      eri_3center_no(iauxil, mstate_min_:mstate_max_, nstate_min_:nstate_max_, klspin) &
                                  = tmp3(mstate_min_:mstate_max_, nstate_min_:nstate_max_)

    end do !iauxil

  end do !klspin

  call clean_deallocate('TMP 3-center ints', tmp2, verbose_)
  call clean_deallocate('TMP 3-center ints', tmp3, verbose_)
  call clean_deallocate('TMP 3-center ints', tmp1, verbose_)

  call poorman%sum(eri_3center_mo)

  if( PRESENT(timing) ) then
    call timing%stop()
  else
    call timer_eri_3center_ao2mo%stop()
  end if

end subroutine calculate_eri_3center_mo_no


!=================================================================
subroutine calculate_eri_x2c(c_matrix_rel, nstate, nstate_min, nstate_max, mstate_min, mstate_max)
  complex(dp), intent(in)      :: c_matrix_rel(:, :)
  integer, intent(in)          :: nstate
  integer, optional, intent(in) :: nstate_min, nstate_max, mstate_min, mstate_max
  !=====
  integer                 :: ibf, istate, nbf
  integer                 :: nstate_min_, nstate_max_, mstate_min_, mstate_max_
  logical                 :: x2c_verbose = .FALSE.
  complex(dp), allocatable :: c_matrix_LaorLb(:, :, :)
  !=====

  nstate_min_ = 1; nstate_max_ = nstate; mstate_min_ = 1; mstate_max_ = nstate;
  ! nbf is the number of AO^L (the rows of c_matrix_rel / 2), nstate can be smaller (canonical large component)
  nbf = SIZE(c_matrix_rel, DIM=1) / 2
  if(PRESENT(nstate_min)) nstate_min_ = nstate_min
  if(PRESENT(nstate_max)) nstate_max_ = nstate_max
  if(PRESENT(mstate_min)) mstate_min_ = mstate_min
  if(PRESENT(mstate_max)) mstate_max_ = mstate_max
  allocate(c_matrix_LaorLb(nbf, nstate, nspin))

  !
  ! Setup the density La or Lb sub-matrices
  c_matrix_LaorLb=COMPLEX_ZERO
  do ibf=1, nbf
    do istate=1, nstate
      c_matrix_LaorLb(ibf, istate, 1)=c_matrix_rel(2*ibf-1, istate) ! L alpha coef. in spin channel 1
      c_matrix_LaorLb(ibf, istate, 2)=c_matrix_rel(2*ibf  , istate) ! L beta  coef. in spin channel 2
    end do
  end do

  call calculate_eri_3center_mo_cmplx(c_matrix_LaorLb, nstate_min_, nstate_max_, mstate_min_, mstate_max_, verbose=x2c_verbose)

  deallocate(c_matrix_LaorLb)

end subroutine calculate_eri_x2c


!=================================================================
subroutine destroy_eri_3center_mo(verbose, long_range, force)

  logical, optional, intent(in) :: verbose, long_range, force
  !=====
  logical :: verbose_
  !=====

  if( .NOT. PRESENT(force) ) then
    if( eri_3center_mo_stay_in_memory ) return
  end if

  if(PRESENT(verbose)) then
    verbose_ = verbose
  else
    verbose_ = .TRUE.
  end if

  if( ALLOCATED(eri_3center_mo) ) then
    if(verbose_) write(stdout, '(/,a)') ' Destroy 3-center integrals on MO'
    call clean_deallocate('3-center MO integrals', eri_3center_mo, verbose_)
  end if
  if(PRESENT(long_range)) then
    if(long_range) then
      if(verbose_) write(stdout, '(a,/)') ' Destroy 3-center_lr integrals on MO'
      call clean_deallocate('3-center_lr MO integrals', eri_3center_mo_lr, verbose_)
    end if
  end if

end subroutine destroy_eri_3center_mo


!=========================================================================
subroutine destroy_eri_3center_mo_t(verbose)

  logical, optional, intent(in) :: verbose
  !=====
  logical :: verbose_
  !=====

  if(PRESENT(verbose)) then
    verbose_ = verbose
  else
    verbose_ = .TRUE.
  end if

  if( ALLOCATED(eri_3center_mo_t) ) then
    if(verbose_) write(stdout, '(/,a)') ' Destroy 3-center integrals on MO (aux-last order)'
    call clean_deallocate('3-center MO integrals (t)', eri_3center_mo_t, verbose_)
  end if

end subroutine destroy_eri_3center_mo_t


!=================================================================
subroutine destroy_eri_3center_mo_cmplx(verbose, long_range)

  logical, optional, intent(in) :: verbose, long_range
  !=====
  logical :: verbose_
  !=====

  if(PRESENT(verbose)) then
    verbose_ = verbose
  else
    verbose_ = .TRUE.
  end if

  if(verbose_) write(stdout, '(/,a)') ' Destroy 3-center integrals on MO'
  call clean_deallocate('3-center MO integrals', eri_3center_mo_cmplx, verbose_)
  if(PRESENT(long_range)) then
    if(long_range) then
      if(verbose_) write(stdout, '(a,/)') ' Destroy 3-center_lr integrals on MO'
      call clean_deallocate('3-center_lr MO integrals', eri_3center_mo_lr_cmplx, verbose_)
    end if
  end if

end subroutine destroy_eri_3center_mo_cmplx


!=================================================================
subroutine destroy_eri_3center_mo_x2c()

  !=====
  logical :: x2c_verbose=.FALSE.
  !=====

  call clean_deallocate('3-center MO integrals', eri_3center_mo_cmplx, x2c_verbose)

end subroutine destroy_eri_3center_mo_x2c


!=================================================================
subroutine form_erimol(nbf, nstate_tot, nstate_jkl, c_matrix, c_matrix_cmplx, ERImol, ERImol_cmplx)

  integer, intent(in)            :: nbf, nstate_tot, nstate_jkl
  real(dp), optional, intent(in)  :: c_matrix(nbf, nstate_tot, nspin)
  real(dp), optional, intent(out) :: ERImol(nstate_tot, nstate_jkl, nstate_jkl, nstate_jkl)
  complex(dp), optional, intent(in)  :: c_matrix_cmplx(nbf, nstate_tot, nspin)
  complex(dp), optional, intent(out) :: ERImol_cmplx(nstate_tot, nstate_jkl, nstate_jkl, nstate_jkl)
  !=====
  integer                 :: pstate, istate, jstate, kstate
  integer                 :: ibf, jbf, abf, bbf
  real(dp), allocatable    :: tmp_pxjx(:, :)
  real(dp), allocatable    :: tmp_pijx(:)
  real(dp), allocatable    :: tmp_pxxx(:, :, :)
  complex(dp), allocatable :: tmp_pxjx_cmplx(:, :)
  complex(dp), allocatable :: tmp_pijx_cmplx(:)
  complex(dp), allocatable :: tmp_pxxx_cmplx(:, :, :)
  !=====
  ! Build <ij|kl> integrals
  !=====
  if(present(c_matrix_cmplx).and.present(ERImol_cmplx)) then

    allocate(tmp_pxxx_cmplx(nbf, nbf, nbf), tmp_pxjx_cmplx(nbf, nbf), tmp_pijx_cmplx(nbf))

    do pstate=1, nstate_tot
      tmp_pxxx_cmplx(:, :, :) = COMPLEX_ZERO
      do bbf=1, nbf
        do jbf=1, nbf
          if( negligible_basispair(jbf, bbf) ) cycle
          do abf=1, nbf
            do ibf=1, nbf
              if( negligible_basispair(ibf, abf) ) cycle
              tmp_pxxx_cmplx(abf, jbf, bbf)=tmp_pxxx_cmplx(abf, jbf, bbf) &
                              + CONJG(c_matrix_cmplx(ibf, pstate, 1)) * eri(ibf, abf, jbf, bbf)
            end do
          end do
        end do
      end do
      do jstate=1, nstate_jkl
        tmp_pxjx_cmplx(:, :) = COMPLEX_ZERO
        do bbf=1, nbf
          do abf=1, nbf
            tmp_pxjx_cmplx(abf, bbf) = SUM( conjg(c_matrix_cmplx(:, jstate, 1)) * tmp_pxxx_cmplx(abf, :, bbf) )
          end do
        end do
        do istate=1, nstate_jkl
          tmp_pijx_cmplx(:) = COMPLEX_ZERO
          do bbf=1, nbf
            tmp_pijx_cmplx(bbf) = SUM( c_matrix_cmplx(:, istate, 1) * tmp_pxjx_cmplx(:, bbf) )
          end do
          do kstate=1, nstate_jkl
            ERImol_cmplx(pstate, jstate, istate, kstate) = SUM( tmp_pijx_cmplx(:) * c_matrix_cmplx(:, kstate, 1) ) ! < pi|jk>
          end do
        end do
      end do
    end do ! pstate

    deallocate(tmp_pxxx_cmplx, tmp_pxjx_cmplx, tmp_pijx_cmplx)

  elseif(present(c_matrix).and.present(ERImol)) then

    allocate(tmp_pxxx(nbf, nbf, nbf), tmp_pxjx(nbf, nbf), tmp_pijx(nbf))

    do pstate=1, nstate_tot
      tmp_pxxx(:, :, :) = zero
      do bbf=1, nbf
        do jbf=1, nbf
          if( negligible_basispair(jbf, bbf) ) cycle
          do abf=1, nbf
            do ibf=1, nbf
              if( negligible_basispair(ibf, abf) ) cycle
              tmp_pxxx(abf, jbf, bbf)=tmp_pxxx(abf, jbf, bbf)+c_matrix(ibf, pstate, 1)*eri(ibf, abf, jbf, bbf)
            end do
          end do
        end do
      end do
      do jstate=1, nstate_jkl
        tmp_pxjx(:, :) = zero
        do bbf=1, nbf
          do abf=1, nbf
            tmp_pxjx(abf, bbf) = SUM( c_matrix(:, jstate, 1) * tmp_pxxx(abf, :, bbf) )
          end do
        end do
        do istate=1, nstate_jkl
          tmp_pijx(:) = zero
          do bbf=1, nbf
            tmp_pijx(bbf) = SUM( c_matrix(:, istate, 1) * tmp_pxjx(:, bbf) )
          end do
          do kstate=1, nstate_jkl
            ERImol(pstate, jstate, istate, kstate) = SUM( tmp_pijx(:) * c_matrix(:, kstate, 1) ) ! < pi|jk>
          end do
        end do
      end do
    end do ! pstate

    deallocate(tmp_pxxx, tmp_pxjx, tmp_pijx)

  else
    ! Nth to be done
  end if

end subroutine form_erimol


!=========================================================================
subroutine read_cc4s_coulombvertex(rootname)

  character(len=*), intent(in), optional :: rootname
  !=====
  character(len=128) :: rootname_ = 'molgw'
  integer :: nstate, istate, jstate, naux
  integer :: unitcv
  complex(dp), allocatable :: coulomb_vertex_ij(:)
  integer, allocatable :: yaml_integers(:)
  real(dp) :: rtmp
  integer :: first_index
#if defined(HAVE_MPI)
  integer :: complex_length
  integer :: ierr
  integer(kind=MPI_OFFSET_KIND) :: disp, disp_increment
  integer :: desc_tmp(NDEL), desc_mo(NDEL)
  real(dp), allocatable :: eri_3center_tmp(:, :)
  integer :: mtmp, ntmp, info
  integer :: nstate2
  integer :: ijstate_global, ijstate_local
#endif
  !=====

  if( PRESENT(rootname) ) then
    rootname_ = rootname
  end if

  if( nspin > 1 ) call die("read_cc4s_coulombvertex: spin polarized not implemented yet")
  
  call timer_read_coulombvertex%start()
  write(stdout, '(1x,a)') 'Reading ' // TRIM(rootname_) // '_CoulombVertex.yaml and ' &
                          // TRIM(rootname_) // '_CoulombVertex.elements'

  ! Keep 3-center ERI in memory forever
  eri_3center_mo_stay_in_memory = .TRUE.

  !
  ! Ensure CoulombVertex.yaml has been created with half grid
  call yaml_search_keyword(TRIM(rootname_) // '_CoulombVertex.yaml', 'halfGrid', yaml_integers)
  if( yaml_integers(1) /= 1 ) then
    call die('read_cc4s_coulombvertex: only works for half grid (i.e. real wavefunctions)')
  end if
  deallocate(yaml_integers)

  call yaml_search_keyword(TRIM(rootname_) // '_CoulombVertex.yaml', 'length', yaml_integers)
  naux   = yaml_integers(1)
  nstate = yaml_integers(2)
  write(stdout, '(1x,a,i6,a,i4,a,i4)') 'Dimensions read:', naux, ' x ', nstate, ' x ', nstate
  ! nauxil_global is 2*naux because of real and imaginary parts
  nauxil_global = 2 * naux

  call distribute_auxil_basis(nauxil_global)

  
  allocate(coulomb_vertex_ij(naux))

  call clean_allocate('3-center MO integrals', eri_3center_mo, 1, nauxil_local, 1, nstate, 1, nstate, 1, 1)

#if !defined(HAVE_MPI)
  write(stdout, '(/,1x,a)') 'Reading file ' // TRIM(rootname_) // '_CoulombVertex.elements with plain fortran'
  open(newunit=unitcv, file=TRIM(rootname_) // '_CoulombVertex.elements', form='unformatted', &
       access='stream', status='old', action='read')
  do istate=1, nstate
    do jstate=1, nstate
      read(unitcv) coulomb_vertex_ij(:)
      eri_3center_mo(1:naux, istate, jstate, 1)        = coulomb_vertex_ij(:)%re
      eri_3center_mo(naux+1:2*naux, istate, jstate, 1) = coulomb_vertex_ij(:)%im
    end do
  end do

  close(unitcv)

#else

  ! Create a SCALAPACK matrix (nauxil_global, nstate**2) that is distributed on column index only
  nstate2 = nstate**2
  mtmp = NUMROC(nauxil_global, block_row, iprow_cd, first_row, nprow_cd)
  ntmp = NUMROC(nstate2      , block_col, ipcol_cd, first_col, npcol_cd)
  call DESCINIT(desc_tmp, nauxil_global, nstate2, block_row, block_col, first_row, first_col, cntxt_cd, MAX(1, mtmp), info)

  call clean_allocate('Reading 3-center MO integrals', eri_3center_tmp, 1, mtmp, 1, ntmp)


  write(stdout, '(/,1x,a)') 'Reading file ' // TRIM(rootname_) // '_CoulombVertex.elements with MPI-IO'
  write(stdout, '(5x,a,i4,a,i4)') 'using a processor grid:', nprow_cd, ' x ', npcol_cd

  ! complex_length in bytes whereas STORAGE_SIZE is in bits
  complex_length = STORAGE_SIZE(coulomb_vertex_ij(1)) / 8
  disp_increment = INT(complex_length, KIND=MPI_OFFSET_KIND) * INT(naux, KIND=MPI_OFFSET_KIND)

  call MPI_FILE_OPEN(MPI_COMM_WORLD, TRIM(rootname_) // '_CoulombVertex.elements', &
                     MPI_MODE_RDONLY, &
                     MPI_INFO_NULL, unitcv, ierr)


  ! Start with -disp_increment, so that when adding disp_increment, we get 0 in the first iteration
  disp = -disp_increment
  ijstate_global = 0
  do jstate=1, nstate
    do istate=1, nstate
      ijstate_global = ijstate_global + 1
      disp = disp + disp_increment

      if( ipcol_cd /= INDXG2P(ijstate_global, block_col, 0, first_col, npcol_cd) ) cycle
      ijstate_local = INDXG2L(ijstate_global, block_col, 0, first_col, npcol_cd)

      call MPI_FILE_READ_AT(unitcv, disp, coulomb_vertex_ij, &
                            naux, MPI_DOUBLE_COMPLEX, MPI_STATUS_IGNORE, ierr)

      eri_3center_tmp(1:naux, ijstate_local)      = coulomb_vertex_ij(:)%re
      eri_3center_tmp(naux+1:2*naux, ijstate_local) = coulomb_vertex_ij(:)%im

    end do
  end do


  call DESCINIT(desc_mo, nauxil_global, nstate2, MB_eri3_mo, NB_eri3_mo, first_row, first_col, cntxt_eri3_mo, &
                MAX(1, nauxil_local), info)

  !
  ! Change distribution here
  write(stdout, '(1x,a,i4,a,i4,a,i4,a,i4,a)') &
                     'Change MO 3 center integral distribution (', &
                     nprow_cd, ' x ', npcol_cd, ')   to   (', &
                     nprow_eri3_mo, ' x ', npcol_eri3_mo, ')'
  call PDGEMR2D(nauxil_global, nstate2, eri_3center_tmp, 1, 1, desc_tmp, &
                                      eri_3center_mo, 1, 1, desc_mo, cntxt_eri3_mo)

  call clean_deallocate('Reading 3-center MO integrals', eri_3center_tmp)

  call MPI_FILE_CLOSE(unitcv, ierr)
#endif
  first_index = LBOUND(eri_3center_mo, DIM=2)
  rtmp = DOT_PRODUCT(eri_3center_mo(:, first_index, first_index, 1), eri_3center_mo(:, first_index, first_index, 1))
  call auxil%sum(rtmp)
  write(stdout, '(1x,a,es16.8)') 'Testing integral (11|11) (Ha):', rtmp

  call timer_read_coulombvertex%stop()

end subroutine read_cc4s_coulombvertex


!=========================================================================
subroutine write_cc4s_coulombvertex(nauxil_in, eri_3center_updated, desc, rootname)

  integer, intent(in) :: nauxil_in
  real(dp), intent(in) :: eri_3center_updated(:, :, :, :)
  integer, intent(in), optional :: desc(:)
  character(len=*), intent(in), optional :: rootname
  !=====
  character(len=128) :: rootname_ = 'molgw'
  integer :: naux_local
  integer :: nstate, istate, jstate, naux
  integer :: unitcv
  complex(dp), allocatable :: coulomb_vertex_ij(:)
  integer, allocatable :: yaml_integers(:)
  real(dp) :: rtmp
  integer :: complex_length
  integer :: nstate2, first_index
#if defined(HAVE_MPI)
  integer :: ierr
  integer(kind=MPI_OFFSET_KIND) :: disp, disp_increment
  integer :: desc_tmp(NDEL), desc_updated(NDEL)
  real(dp), allocatable :: eri_3center_tmp(:, :)
  integer :: mtmp, ntmp, info
  integer :: ijstate_global, ijstate_local
#endif
  !=====

  if( nspin > 1 ) call die("write_cc4s_coulombvertex: spin polarized not implemented yet")

  if( PRESENT(rootname) ) then
    rootname_ = rootname
  end if
  
  call timer_write_coulombvertex%start()
  write(stdout, '(1x,a)') 'Writing ' // TRIM(rootname_) // '_CoulombVertex.yaml and ' &
                          // TRIM(rootname_) // '_CoulombVertex.elements'

  first_index = LBOUND(eri_3center_updated, DIM=2)
  rtmp = DOT_PRODUCT(eri_3center_updated(:, first_index, first_index, 1), eri_3center_updated(:, first_index, first_index, 1))
  call auxil%sum(rtmp)
  write(stdout, '(1x,a,es16.8)') 'Testing integral (11|11) (Ha):', rtmp


  ! complex_length in bytes whereas STORAGE_SIZE is in bits
  complex_length = STORAGE_SIZE(coulomb_vertex_ij(1)) / 8

  if( MOD(nauxil_in, 2) == 0 ) then ! even
    naux = nauxil_in / 2
  else ! odd
    naux = (nauxil_in + 1) / 2
  end if

  allocate(coulomb_vertex_ij(naux))
  naux_local = SIZE(eri_3center_updated, DIM=1)
  nstate = SIZE(eri_3center_updated, DIM=2)
  nstate2 = nstate**2

  ! Write meta data in a yaml file
  open(newunit=unitcv, file=TRIM(rootname_) // '_CoulombVertex.yaml', form='formatted', status='replace', action='write')
  write(unitcv, '(a)')    'version: 100'
  write(unitcv, '(a)')    'type: Tensor'
  write(unitcv, '(a)')    'scalarType: Complex64'
  write(unitcv, '(a)')    'dimensions:'
  write(unitcv, '(a,i8)')    '- length:', naux
  write(unitcv, '(a)')    '  type: AuxiliaryField'
  write(unitcv, '(a,i8)')    '- length:', nstate
  write(unitcv, '(a)')    '  type: State'
  write(unitcv, '(a,i8)')    '- length:', nstate
  write(unitcv, '(a)')    '  type: State'
  write(unitcv, '(a)')    'elements:'
  write(unitcv, '(a)')    '  type: IeeeBinaryFile'
  write(unitcv, '(a)')    'unit: 1.0   # Atomic units'
  write(unitcv, '(a)')    'metaData:'
  write(unitcv, '(a)')    '  halfGrid: 1'
  close(unitcv)

  write(stdout, *) 'File size (bytes):', INT(complex_length, KIND=8) * INT(naux, KIND=8) * INT(nstate2, KIND = 8)

#if !defined(HAVE_MPI)
  write(stdout, '(/,1x,a)') 'Writing file ' // TRIM(rootname_) // '_CoulombVertex.elements with plain fortran'
  write(stdout, '(1x,a,i8,a,i4,a,i4)') 'Dimensions written: ', naux, ' x ', nstate, ' x ', nstate

  open(newunit=unitcv, file=TRIM(rootname_) // '_CoulombVertex.elements', form='unformatted', access='stream', &
       status='replace', action='write')
  do istate=LBOUND(eri_3center_updated, DIM=2), UBOUND(eri_3center_updated, DIM=2)
    do jstate=LBOUND(eri_3center_updated, DIM=3), UBOUND(eri_3center_updated, DIM=3)
      if( MOD(nauxil_in, 2) == 0 ) then ! even
        coulomb_vertex_ij(:) = CMPLX( eri_3center_updated(1:naux, istate, jstate, 1), &
                                      eri_3center_updated(naux+1:2*naux, istate, jstate, 1) )
      else ! odd
        coulomb_vertex_ij(1:naux-1) = CMPLX( eri_3center_updated(1:naux-1, istate, jstate, 1), &
                                             eri_3center_updated(naux+1:2*naux-1, istate, jstate, 1) )
        coulomb_vertex_ij(naux) = CMPLX( eri_3center_updated(naux, istate, jstate, 1), 0.0_dp )
      end if
      write(unitcv) coulomb_vertex_ij(:)
    end do
  end do

  close(unitcv)

#else

  ! Create a SCALAPACK matrix (nauxil_in, nstate**2) that is distributed on column index only
  mtmp = NUMROC(nauxil_in, block_row, iprow_cd, first_row, nprow_cd)
  ntmp = NUMROC(nstate2  , block_col, ipcol_cd, first_col, npcol_cd)
  call DESCINIT(desc_tmp, nauxil_in, nstate2, block_row, block_col, first_row, first_col, cntxt_cd, MAX(1, mtmp), info)

  call clean_allocate('Writing 3-center MO integrals', eri_3center_tmp, 1, mtmp, 1, ntmp)

  !
  ! Change distribution here
  write(stdout, '(1x,a,i4,a,i4,a,i4,a,i4,a)') &
                     'Change MO 3 center integral distribution (', &
                     nprow_eri3_mo, ' x ', npcol_eri3_mo, ')   to   (', &
                     nprow_cd, ' x ', npcol_cd, ')'

  if( PRESENT(desc) ) then
    desc_updated(:) = desc(:)
  else
    call DESCINIT(desc_updated, nauxil_in, nstate2, MB_eri3_mo, NB_eri3_mo, first_row, first_col, cntxt_eri3_mo, &
                  MAX(1, naux_local), info)
  end if

  call PDGEMR2D(nauxil_in, nstate2, eri_3center_updated, 1, 1, desc_updated, &
                                    eri_3center_tmp, 1, 1, desc_tmp, cntxt_eri3_mo)

  write(stdout, '(/,1x,a)') 'Writing file ' // TRIM(rootname_) // '_CoulombVertex.elements with MPI-IO'
  write(stdout, '(5x,a,i4,a,i4)') 'using a processor grid:', nprow_cd, ' x ', npcol_cd
  write(stdout, '(1x,a,i8,a,i4,a,i4)') 'Dimensions written: ', naux, ' x ', nstate, ' x ', nstate

  disp_increment = INT(complex_length, KIND=MPI_OFFSET_KIND) * INT(naux, KIND=MPI_OFFSET_KIND)

  !
  ! Erase file if it exists, MPI-IO needs it
  call erase_file(TRIM(rootname_) // '_CoulombVertex.elements')

  call MPI_FILE_OPEN(MPI_COMM_WORLD, TRIM(rootname_) // '_CoulombVertex.elements', &
                     MPI_MODE_WRONLY + MPI_MODE_CREATE, &
                     MPI_INFO_NULL, unitcv, ierr)


  ! Start with -disp_increment, so that when adding disp_increment, we get 0 in the first iteration
  disp = -disp_increment
  ijstate_global = 0
  do jstate=1, nstate
    do istate=1, nstate
      ijstate_global = ijstate_global + 1
      disp = disp + disp_increment

      if( ipcol_cd /= INDXG2P(ijstate_global, block_col, 0, first_col, npcol_cd) ) cycle
      ijstate_local = INDXG2L(ijstate_global, block_col, 0, first_col, npcol_cd)

      if( MOD(nauxil_in, 2) == 0 ) then ! even
        coulomb_vertex_ij(:) = CMPLX( eri_3center_tmp(1:naux, ijstate_local), eri_3center_tmp(naux+1:2*naux, ijstate_local) )
      else ! odd
        coulomb_vertex_ij(1:naux-1) = CMPLX( eri_3center_tmp(1:naux-1, ijstate_local), &
                                             eri_3center_tmp(naux+1:2*naux-1, ijstate_local) )
        coulomb_vertex_ij(naux) = CMPLX( eri_3center_tmp(naux, ijstate_local) , 0.0_dp )
      end if

      call MPI_FILE_WRITE_AT(unitcv, disp, coulomb_vertex_ij, &
                            naux, MPI_DOUBLE_COMPLEX, MPI_STATUS_IGNORE, ierr)


    end do
  end do


  call clean_deallocate('Writing 3-center MO integrals', eri_3center_tmp)

  call MPI_FILE_CLOSE(unitcv, ierr)
#endif
  write(stdout, '(1x,a)') 'Writing to file done'

  call timer_write_coulombvertex%stop()

end subroutine write_cc4s_coulombvertex


!=========================================================================
end module m_eri_ao_mo
