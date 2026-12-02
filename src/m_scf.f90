!=========================================================================
! This file is part of MOLGW.
! Author: Fabien Bruneval
!
! This module contains
! the self-consistent field cycle methods (DIIS, simple mixing)
!
!=========================================================================
#include "molgw.h"
module m_scf
  use m_definitions
  use m_warning
  use m_memory
  use m_timing
  use m_mpi
  use m_inputparam
  use m_scalapack
  use m_linear_algebra, only: invert, diagonalize_wo_vectors


  implicit none

  integer, private              :: nhistmax
  integer, private              :: nhist_current

  integer, private              :: nstate_scf, nbf_scf    ! Internal copy of the array dimensions

  ! local copies are distributed with SCALAPACK
  ! actual sizes are here:
  integer, private              :: mh, nh    ! hamiltonian size (nbf x nbf)  and also p_matrix size
  integer, private              :: mc, nc    ! wavefunction coeff size (nbf x nstate)
  integer, private              :: mr, nr    ! residual size (nstate x nstate)
  integer, private              :: desch(NDEL)
  integer, private              :: descc(NDEL)
  integer, private              :: descr(NDEL)

  real(dp), allocatable, private :: p_matrix_in(:, :, :)
  real(dp), allocatable, private :: ham_hist(:, :, :, :)
  real(dp), allocatable, private :: res_hist(:, :, :, :)
  real(dp), allocatable, private :: p_matrix_hist(:, :, :, :)
  real(dp), allocatable, private :: a_matrix_hist(:, :)
  real(dp), allocatable, private :: p_dot_h_hist(:, :)
  real(dp), allocatable, private :: en_hist(:)
  real(dp), allocatable, private :: alpha_diis(:)
  real(dp), allocatable, private :: x_hist(:, :)       ! auxiliary density history (Kerker preconditioning)
  real(dp), allocatable, private :: hk_hist(:, :, :)   ! Kerker correction history (does not enter the residuals)

  logical, private              :: adiis_regime

  integer, private              :: iscf
  real(dp), protected           :: scf_rms = -1.0_dp   ! last density-matrix change measured by check_converged

  type energy_contributions
    real(dp) :: nuc_nuc    = 0.0_dp
    real(dp) :: kinetic    = 0.0_dp
    real(dp) :: kin_nuc    = 0.0_dp
    real(dp) :: nucleus    = 0.0_dp
    real(dp) :: hartree    = 0.0_dp
    real(dp) :: exx_hyb    = 0.0_dp
    real(dp) :: exx        = 0.0_dp
    real(dp) :: anomalous  = 0.0_dp
    real(dp) :: xc         = 0.0_dp
    real(dp) :: mp2        = 0.0_dp
    real(dp) :: mp3        = 0.0_dp
    real(dp) :: rpa        = 0.0_dp
    real(dp) :: bse        = 0.0_dp
    real(dp) :: gw         = 0.0_dp
    real(dp) :: pbe_alpha  = 0.0_dp
    real(dp) :: total      = 0.0_dp
    real(dp) :: totalexx   = 0.0_dp
    real(dp) :: excit      = 0.0_dp       ! TDDFT excitation energy
    real(dp) :: id         = 0.0_dp       ! -iD correction
    real(dp) :: time       = -1.0_dp      ! time in TDDFT
    real(dp) :: work_p_nonconserv  = 0.0_dp   ! non-conservative work on the projectile in TDDFT
    real(dp) :: work_p             = 0.0_dp   ! conservative work on the projectile in TDDFT
    real(dp) :: singles = 0.0_dp
  end type



contains


!=========================================================================
subroutine init_scf(nbf_in, nstate_in)
  integer, intent(in)  :: nbf_in, nstate_in
  !=====
  integer :: info
  !=====

  write(stdout, '(/,1x,a)') 'Initialize the SCF mixing'

  adiis_regime = .FALSE.

  nbf_scf    = nbf_in
  nstate_scf = nstate_in

  ! Use contxt_sd for the SCALAPACK distribution
  mh = NUMROC(nbf_scf, block_row, iprow_sd, first_row, nprow_sd)
  nh = NUMROC(nbf_scf, block_col, ipcol_sd, first_col, npcol_sd)
  mc = NUMROC(nbf_scf, block_row, iprow_sd, first_row, nprow_sd)
  nc = NUMROC(nstate_scf, block_col, ipcol_sd, first_col, npcol_sd)
  mr = NUMROC(nstate_scf, block_row, iprow_sd, first_row, nprow_sd)
  nr = NUMROC(nstate_scf, block_col, ipcol_sd, first_col, npcol_sd)
  call DESCINIT(desch, nbf_scf, nbf_scf, block_row, block_col, first_row, first_col, cntxt_sd, MAX(1, mh), info)
  call DESCINIT(descc, nbf_scf, nstate_scf, block_row, block_col, first_row, first_col, cntxt_sd, MAX(1, mc), info)
  call DESCINIT(descr, nstate_scf, nstate_scf, block_row, block_col, first_row, first_col, cntxt_sd, MAX(1, mr), info)

  if( nprow_sd * npcol_sd > 1 ) then
    write(stdout, '(1x,a,i4,a,i4)') 'SCALAPACK processor grid used to reduce memory footprint: ', nprow_sd, ' x ', npcol_sd

    if( mixing_scheme == 'ADIIS' .OR. mixing_scheme == 'EDIIS' ) then
      call die('init_scf: ADIIS and EDIIS not implemented with SCALAPACK use DIIS or simple mixing instead')
    end if
  end if

  iscf          = 0
  nhist_current = 0

  select case(mixing_scheme)
  case('SIMPLE')
    nhistmax         = 2

  case('PULAY', 'DIIS')
    nhistmax         = npulay_hist
    allocate(a_matrix_hist(nhistmax, nhistmax))

  case('ADIIS', 'EDIIS')
    adiis_regime = .TRUE.
    nhistmax         = npulay_hist
    allocate(a_matrix_hist(nhistmax, nhistmax))
    allocate(p_dot_h_hist(nhistmax, nhistmax))

  case default
    call die('mixing scheme not implemented')
  end select


  call clean_allocate('Input density matrix', p_matrix_in, mh, nh, nspin)
  call clean_allocate('Hamiltonian history', ham_hist, mh, nh, nspin, nhistmax)
  call clean_allocate('Density matrix history', p_matrix_hist, mh, nh, nspin, nhistmax)
  if( mixing_scheme /= 'SIMPLE' ) then
    call clean_allocate('Residual history', res_hist, mr, nr, nspin, nhistmax)
  end if

  allocate(en_hist(nhistmax))
  if(ALLOCATED(x_hist)) deallocate(x_hist)
  if(ALLOCATED(hk_hist)) call clean_deallocate('Kerker correction history', hk_hist)

  write(stdout, *)

end subroutine init_scf


!=========================================================================
subroutine destroy_scf()
  !=====
  !=====

  if(ALLOCATED(en_hist))          deallocate(en_hist)
  if(ALLOCATED(p_matrix_in))      call clean_deallocate('Input density matrix', p_matrix_in)
  if(ALLOCATED(ham_hist))         call clean_deallocate('Hamiltonian history', ham_hist)
  if(ALLOCATED(res_hist))         call clean_deallocate('Residual history', res_hist)
  if(ALLOCATED(p_matrix_hist))    call clean_deallocate('Density matrix history', p_matrix_hist)
  if(ALLOCATED(a_matrix_hist))    deallocate(a_matrix_hist)
  if(ALLOCATED(p_dot_h_hist))     deallocate(p_dot_h_hist)
  if(ALLOCATED(x_hist))           deallocate(x_hist)
  if(ALLOCATED(hk_hist))          call clean_deallocate('Kerker correction history', hk_hist)

end subroutine destroy_scf


!=========================================================================
subroutine reset_scf_history()
  !=====
  !=====

  nhist_current = 0

end subroutine reset_scf_history


!=========================================================================
subroutine hamiltonian_prediction(s_matrix, x_matrix, p_matrix, ham, etot, x_aux, ham_kerker)
  real(dp), intent(in)    :: s_matrix(:, :)
  real(dp), intent(in)    :: x_matrix(:, :)
  real(dp), intent(inout) :: p_matrix(:, :, :)
  real(dp), intent(inout) :: ham(:, :, :)
  real(dp), intent(in)    :: etot
  ! Kerker preconditioning (Pulay-Kerker): x_aux is the auxiliary density of ham + ham_kerker on entry,
  ! of the predicted hamiltonian on exit. ham_kerker only enters the extrapolation, not the residuals.
  real(dp), intent(inout), optional :: x_aux(:)
  real(dp), intent(in), optional    :: ham_kerker(:, :)
  !=====
  integer               :: ispin, ihist
  real(dp), allocatable :: hk_mix(:, :), hk_global(:, :)
  !=====

  iscf = iscf + 1
  nhist_current  = MIN(nhist_current+1, nhistmax)

  allocate(alpha_diis(nhist_current))

  !
  ! Shift the old matrices and then store the new ones
  ! the newest is 1
  ! the oldest is nhistmax
  !
  en_hist(2:)             = en_hist(1:nhistmax-1)
  ham_hist(:, :, :, 2:)      = ham_hist(:, :, :, 1:nhistmax-1)
  p_matrix_hist(:, :, :, 2:) = p_matrix_hist(:, :, :, 1:nhistmax-1)
  if( ALLOCATED(res_hist) ) then
    res_hist(:, :, :, 2:)   = res_hist(:, :, :, 1:nhistmax-1)
  end if
  if( PRESENT(x_aux) .OR. PRESENT(ham_kerker) ) call timer_kerker_mixing%start()
  if( PRESENT(x_aux) ) then
    if( .NOT. ALLOCATED(x_hist) ) then
      allocate(x_hist(SIZE(x_aux), nhistmax))
      x_hist(:, :) = 0.0_dp
    end if
    x_hist(:, 2:) = x_hist(:, 1:nhistmax-1)
    x_hist(:, 1)  = x_aux(:)
  end if
  if( PRESENT(ham_kerker) ) then
    if( .NOT. ALLOCATED(hk_hist) ) then
      call clean_allocate('Kerker correction history', hk_hist, mh, nh, nhistmax)
      hk_hist(:, :, :) = 0.0_dp
    end if
    hk_hist(:, :, 2:) = hk_hist(:, :, 1:nhistmax-1)
    call create_distributed_copy(ham_kerker, desch, hk_hist(:, :, 1))
  end if
  if( PRESENT(x_aux) .OR. PRESENT(ham_kerker) ) call timer_kerker_mixing%stop()
  if( ALLOCATED(a_matrix_hist) ) then
    a_matrix_hist(2:, 2:) = a_matrix_hist(1:nhistmax-1, 1:nhistmax-1)
    a_matrix_hist(1, :)   = 0.0_dp
    a_matrix_hist(:, 1)   = 0.0_dp
  end if


  if( mixing_scheme == 'ADIIS' .OR. mixing_scheme == 'EDIIS' ) then
    p_dot_h_hist(2:, 2:) = p_dot_h_hist(1:nhistmax-1, 1:nhistmax-1)
    p_dot_h_hist(1, :)   = 0.0_dp
    p_dot_h_hist(:, 1)   = 0.0_dp
  end if

  !
  ! Set the newest values in history in position 1
  !
  en_hist(1) = etot
  ! Send the parts of the global matrix ham to the local copies ham_hist
  ! ham_hist(:,:,:,1)      = ham(:,:,:)
  ! p_matrix_hist(:,:,:,1) = p_matrix(:,:,:)
  call create_distributed_copy(ham, desch, ham_hist(:, :, :, 1))
  call create_distributed_copy(p_matrix, desch, p_matrix_hist(:, :, :, 1))


  ! Standard Pulay DIIS prediction here !
  if( mixing_scheme /= 'SIMPLE' ) then
    call diis_prediction(s_matrix, x_matrix, p_matrix, ham)
  else
    call simple_prediction(p_matrix, ham)
  end if


  ! If ADIIS or EDIIS prediction, overwrite the hamiltonian with a new one
  if( ( mixing_scheme == 'ADIIS' .OR. mixing_scheme == 'EDIIS' ) .AND. adiis_regime ) then
    call xdiis_prediction(p_matrix, ham)
  end if

  ! The auxiliary density and the Kerker correction follow the hamiltonian with the same mixing coefficients
  if( PRESENT(x_aux) .OR. PRESENT(ham_kerker) ) call timer_kerker_mixing%start()
  if( PRESENT(x_aux) ) then
    if( mixing_scheme == 'SIMPLE' ) then
      if( nhist_current >= 2 ) x_hist(:, 1) = alpha_mixing * x_hist(:, 1) + (1.0_dp - alpha_mixing) * x_hist(:, 2)
      x_aux(:) = x_hist(:, 1)
    else
      x_aux(:) = MATMUL( x_hist(:, 1:nhist_current), alpha_diis(1:nhist_current) )
    end if
  end if
  if( PRESENT(ham_kerker) ) then
    allocate(hk_mix(mh, nh))
    if( mixing_scheme == 'SIMPLE' ) then
      if( nhist_current >= 2 ) hk_hist(:, :, 1) = alpha_mixing * hk_hist(:, :, 1) + (1.0_dp - alpha_mixing) * hk_hist(:, :, 2)
      hk_mix(:, :) = hk_hist(:, :, 1)
    else
      hk_mix(:, :) = 0.0_dp
      do ihist=1, nhist_current
        hk_mix(:, :) = hk_mix(:, :) + alpha_diis(ihist) * hk_hist(:, :, ihist)
      end do
    end if
    allocate(hk_global(nbf_scf, nbf_scf))
    call gather_distributed_copy(desch, hk_mix, hk_global)
    do ispin=1, nspin
      ham(:, :, ispin) = ham(:, :, ispin) + hk_global(:, :)
    end do
    deallocate(hk_mix, hk_global)
  end if
  if( PRESENT(x_aux) .OR. PRESENT(ham_kerker) ) call timer_kerker_mixing%stop()

  ! p_matrix_in(:,:,:) = p_matrix(:,:,:)
  call create_distributed_copy(p_matrix, desch, p_matrix_in)
  deallocate(alpha_diis)

end subroutine hamiltonian_prediction


!=========================================================================
subroutine simple_prediction(p_matrix, ham)
  real(dp), intent(inout) :: p_matrix(:, :, :)
  real(dp), intent(inout) :: ham(:, :, :)
  !=====
  !=====

  if( nhist_current >= 2 ) then
    alpha_diis(1) = alpha_mixing
    alpha_diis(2) = 1.0_dp - alpha_mixing

    write(stdout, '(/,1x,a,f8.4)') 'Simple mixing with parameter:', alpha_mixing
    ham_hist(:, :, :, 1)      = alpha_mixing * ham_hist(:, :, :, 1) + (1.0_dp - alpha_mixing) * ham_hist(:, :, :, 2)
    p_matrix_hist(:, :, :, 1) = alpha_mixing * p_matrix_hist(:, :, :, 1) + (1.0_dp - alpha_mixing) * p_matrix_hist(:, :, :, 2)

  end if
  call gather_distributed_copy(desch, ham_hist(:, :, :, 1), ham)
  call gather_distributed_copy(desch, p_matrix_hist(:, :, :, 1), p_matrix)

end subroutine simple_prediction


!=========================================================================
subroutine diis_prediction(s_matrix, x_matrix, p_matrix, ham)
  real(dp), intent(in)    :: s_matrix(:, :)
  real(dp), intent(in)    :: x_matrix(:, :)
  real(dp), intent(inout) :: p_matrix(:, :, :)
  real(dp), intent(inout) :: ham(:, :, :)
  !=====
  integer                :: ispin
  integer                :: ihist, jhist, ndiis
  real(dp), allocatable   :: matrix_tmp1(:, :)
  real(dp), allocatable   :: matrix_tmp2(:, :)
  real(dp), allocatable   :: a_matrix(:, :)
  real(dp), allocatable   :: a_matrix_inv(:, :)
  real(dp), allocatable   :: residual_pred(:, :, :)
  real(dp), allocatable   :: corr_matrix(:, :)
  real(dp), allocatable   :: corr_eigval(:)
#if defined(HAVE_SCALAPACK)
  real(dp)               :: residual, work(1)
  real(dp), allocatable   :: s_matrix_distrib(:, :)
  real(dp), allocatable   :: x_matrix_distrib(:, :)
  real(dp), allocatable   :: p_matrix_distrib(:, :, :)
  real(dp), allocatable   :: ham_distrib(:, :, :)
#endif
  !=====

  call timer_diis%start()


  write(stdout, '(/,1x,a)') 'Pulay DIIS mixing'



  !
  ! Calculate the new residual as proposed in
  ! P. Pulay, J. Comput. Chem. 3, 554 (1982).
  !
  !  R =  X^T * [ H * P * S - S * P * H ] * X

  do ispin=1, nspin
    allocate(matrix_tmp1(nbf_scf, nbf_scf))
    allocate(matrix_tmp2(nbf_scf, nbf_scf))

    ! M2 = P * S
    call DSYMM('L', 'L', nbf_scf, nbf_scf, 1.0d0, p_matrix(1, 1, ispin), nbf_scf, s_matrix, nbf_scf, 0.0d0, matrix_tmp2, nbf_scf)

    ! M1 = H * M2 = H * P * S
    call DSYMM('L', 'L', nbf_scf, nbf_scf, 1.0d0, ham(1, 1, ispin), nbf_scf, matrix_tmp2, nbf_scf, 0.0d0, matrix_tmp1, nbf_scf)

    ! M2 = S * P * H = ( H * P * S )**T = M1**T
    matrix_tmp2(:, :) = TRANSPOSE( matrix_tmp1(:, :) )

    ! M1 = H * P * S - S * P * H = M1 - M2
    matrix_tmp1(:, :) = matrix_tmp1(:, :) - matrix_tmp2(:, :)

    deallocate(matrix_tmp2)
    allocate(matrix_tmp2(nstate_scf, nstate_scf))
    !
    ! R = X^T * M1 * X
    ! Remember that S**-1 = X * X^T
    call matmul_transaba_scalapack(scalapack_block_min, x_matrix, matrix_tmp1, matrix_tmp2)

#if defined(HAVE_SCALAPACK)
    if( iprow_sd < nprow_sd .AND. ipcol_sd < npcol_sd ) then
      call create_distributed_copy(matrix_tmp2, descr, res_hist(:, :, ispin, 1))
    end if
#else
    res_hist(:, :, ispin, 1) = matrix_tmp2(:, :)
#endif

    deallocate(matrix_tmp2)
    deallocate(matrix_tmp1)
  end do


  !
  ! Build up a_matrix that contains the scalar product of residuals
  !

  !
  ! The older parts of a_matrix are saved in a_matrix_hist
  ! Just calculate the new ones
#if defined(HAVE_SCALAPACK)
  if( iprow_sd < nprow_sd .AND. ipcol_sd < npcol_sd ) then
    a_matrix_hist(1, 1) = SUM( res_hist(:, :, :, 1)**2 ) * nspin
    do ihist=2, nhist_current
      a_matrix_hist(ihist, 1) = SUM( res_hist(:, :, :, ihist) * res_hist(:, :, :, 1) ) * nspin
    end do
  else
    a_matrix_hist(1:nhist_current, 1) = 0.0_dp
  end if
  call world%sum(a_matrix_hist(1, 1))
  call world%sum(a_matrix_hist(2:nhist_current, 1))

#else
  a_matrix_hist(1, 1) = SUM( res_hist(:, :, :, 1)**2 ) * nspin

  do ihist=2, nhist_current
    a_matrix_hist(ihist, 1) = SUM( res_hist(:, :, :, ihist) * res_hist(:, :, :, 1) ) * nspin
  end do
#endif
  a_matrix_hist(1, 2:nhist_current) = a_matrix_hist(2:nhist_current, 1)


  !
  ! Discard the oldest residuals when they are linearly dependent (small residual space)
  ! The stored history is left untouched
  ndiis = nhist_current
  do while( ndiis > 1 )
    allocate(corr_matrix(ndiis, ndiis), corr_eigval(ndiis))
    if( ANY( a_matrix_hist(1:ndiis, 1:ndiis) /= a_matrix_hist(1:ndiis, 1:ndiis) ) &
        .OR. ANY( [ ( a_matrix_hist(ihist, ihist), ihist=1, ndiis ) ] <= 0.0_dp ) ) then
      corr_eigval(1) = 0.0_dp
    else
      do jhist=1, ndiis
        do ihist=1, ndiis
          corr_matrix(ihist, jhist) = a_matrix_hist(ihist, jhist) &
                                      / SQRT( a_matrix_hist(ihist, ihist) * a_matrix_hist(jhist, jhist) )
        end do
      end do
      call diagonalize_wo_vectors(' ', corr_matrix, corr_eigval)
    end if
    deallocate(corr_matrix)
    if( corr_eigval(1) > 1.0e-10_dp ) then
      deallocate(corr_eigval)
      exit
    end if
    deallocate(corr_eigval)
    ndiis = ndiis - 1
  end do
  if( ndiis < nhist_current ) write(stdout, '(1x,a,i3,a,i3)') 'DIIS history reduced because of linear dependence: ', &
                                                             nhist_current, ' -> ', ndiis

  allocate(a_matrix(ndiis+1, ndiis+1))
  allocate(a_matrix_inv(ndiis+1, ndiis+1))

  a_matrix(1:ndiis, 1:ndiis) = a_matrix_hist(1:ndiis, 1:ndiis)


  !
  ! DIIS algorithm from Pulay (1980)
  !
  a_matrix(1:ndiis, ndiis+1) = -1.0_dp
  a_matrix(ndiis+1, 1:ndiis) = -1.0_dp
  a_matrix(ndiis+1, ndiis+1) =  0.0_dp

  a_matrix_inv(:, :) = a_matrix(:, :)
  call invert(a_matrix_inv)

  alpha_diis(1:ndiis) = -a_matrix_inv(1:ndiis, ndiis+1)
  alpha_diis(ndiis+1:) = 0.0_dp

  ! Renormalize the coefficients
  ! It should not be needed in principle, but sometimes it is
  if( ABS( SUM(alpha_diis(1:ndiis)) -1.0_dp ) > 1.0e-4_dp ) then
    call issue_warning('DIIS coefficients rescaled')
    alpha_diis(1:ndiis) = alpha_diis(1:ndiis) / SUM( alpha_diis(1:ndiis) )
  end if

  !
  ! Output the residual history and coefficients
  !
  write(stdout, '(a,4x,30(2x,es12.5))') '  Residuals:', ( SQRT(a_matrix(ihist, ihist)) , ihist=1, ndiis )
  write(stdout, '(a,30(2x,f12.6))')     ' Alpha DIIS: ', alpha_diis(1:ndiis)


  !
  ! Calculate the predicted hamiltonian
  !
  !residual_pred(:,:,:) = 0.0_dp
  !ham(:,:,:)           = 0.0_dp
  !p_matrix(:,:,:)      = 0.0_dp
  !do ihist=1,ndiis
  !  residual_pred(:,:,:) = residual_pred(:,:,:) + alpha_diis(ihist) * res_hist(:,:,:,ihist)
  !  ham(:,:,:)           = ham(:,:,:)           + alpha_diis(ihist) * ham_hist(:,:,:,ihist)
  !  p_matrix(:,:,:)      = p_matrix(:,:,:)      + alpha_diis(ihist) * p_matrix_hist(:,:,:,ihist)
  !end do

  allocate(residual_pred(mr, nr, nspin))

#if defined(HAVE_SCALAPACK)
  allocate(ham_distrib(mh, nh, nspin))
  allocate(p_matrix_distrib(mh, nh, nspin))
  if( iprow_sd < nprow_sd .AND. ipcol_sd < npcol_sd ) then
    residual = 0.0_dp
    residual_pred(:, :, :)    = 0.0_dp
    ham_distrib(:, :, :)      = 0.0_dp
    p_matrix_distrib(:, :, :) = 0.0_dp
    do ispin=1, nspin

      do ihist=1, ndiis
        call PDGEADD('N', nstate_scf, nstate_scf, alpha_diis(ihist), res_hist(:, :, ispin, ihist), 1, 1,descr,&
                     1.0_dp, residual_pred(:, :, ispin), 1, 1, descr)
        call PDGEADD('N', nbf_scf, nbf_scf, alpha_diis(ihist), ham_hist(:, :, ispin, ihist), 1, 1,desch,&
                     1.0_dp, ham_distrib(:, :, ispin), 1, 1, desch)
        call PDGEADD('N', nbf_scf, nbf_scf, alpha_diis(ihist), p_matrix_hist(:, :, ispin, ihist), 1, 1,desch,&
                     1.0_dp, p_matrix_distrib(:, :, ispin), 1, 1, desch)
      end do

      residual = residual + PDLANGE('F', nstate_scf, nstate_scf, residual_pred(:, :, ispin), 1, 1, descr, work)**2
    end do

  else
    residual = -1.0_dp
  end if
  call world%max(residual)
  call gather_distributed_copy(desch, ham_distrib, ham)
  call gather_distributed_copy(desch, p_matrix_distrib, p_matrix)
  write(stdout, '(a,2x,es12.5,/)') ' DIIS predicted residual:', SQRT( residual * nspin )

  deallocate(ham_distrib, p_matrix_distrib)

#else
  call DGEMV('N', nstate_scf*nstate_scf*nspin, ndiis, 1.0d0, res_hist     , nstate_scf*nstate_scf*nspin, &
             alpha_diis, 1, 0.0d0, residual_pred, 1)
  call DGEMV('N', nbf_scf*nbf_scf*nspin      , ndiis, 1.0d0, ham_hist     , nbf_scf*nbf_scf*nspin      , &
             alpha_diis, 1, 0.0d0, ham, 1)
  call DGEMV('N', nbf_scf*nbf_scf*nspin      , ndiis, 1.0d0, p_matrix_hist, nbf_scf*nbf_scf*nspin      , &
             alpha_diis, 1, 0.0d0, p_matrix, 1)

  write(stdout, '(a,2x,es12.5,/)') ' DIIS predicted residual:', NORM2( residual_pred(:, :, :) ) * SQRT(REAL(nspin, dp))

#endif

  deallocate(residual_pred)

  deallocate(a_matrix)
  deallocate(a_matrix_inv)

  call timer_diis%stop()

end subroutine diis_prediction


!=========================================================================
subroutine xdiis_prediction(p_matrix, ham)
  use m_lbfgs
  real(dp), intent(out)   :: p_matrix(:, :, :)
  real(dp), intent(out)   :: ham(:, :, :)
  !=====
  type(lbfgs_state)      :: lbfgs_plan
  integer                :: ispin
  integer                :: ihist, jhist, khist
  real(dp), allocatable   :: alpha_diis_mc(:)
  real(dp)               :: ph_trace
  real(dp), allocatable   :: half_ph(:, :)
  real(dp), allocatable   :: ti(:), gradf(:), ci(:), dcdt(:, :), diag(:)
  real(dp)               :: sum_ti2
  integer :: info, iproc
  integer :: imc, ibfgs
  integer :: nseed, iseed
  integer, allocatable :: seed(:)
  integer, parameter :: nmc = 1000000
  integer, parameter :: nbfgs = 20
  real(dp) :: f_xdiis, f_xdiis_min
  real(dp), parameter :: alpha_max=0.60_dp
  !=====

  call timer_diis%start()


  write(stdout, '(/,1x,a)') TRIM(mixing_scheme)//' mixing'

  p_dot_h_hist(1, :) = 0.0_dp
  p_dot_h_hist(:, 1) = 0.0_dp

  do ihist=1, nhist_current
    do ispin=1, nspin
      call trace_transab_scalapack(scalapack_block_min, p_matrix_hist(:, :, ispin, ihist), ham_hist(:, :, ispin, 1), ph_trace)
      p_dot_h_hist(ihist, 1) =  p_dot_h_hist(ihist, 1) + ph_trace
    end do
  end do

  do jhist=2, nhist_current
    do ispin=1, nspin
      call trace_transab_scalapack(scalapack_block_min, p_matrix_hist(:, :, ispin, 1), ham_hist(:, :, ispin, jhist), ph_trace)
      p_dot_h_hist(1, jhist) =  p_dot_h_hist(1, jhist) + ph_trace
    end do
  end do


  allocate(alpha_diis_mc(nhist_current))
  allocate(half_ph(nhist_current, nhist_current))
  half_ph(:, :) = p_dot_h_hist(1:nhist_current, 1:nhist_current) * 0.5_dp


  allocate(diag(nhist_current))

  do ihist=1, nhist_current
    diag(ihist) = en_hist(ihist) - half_ph(ihist, ihist)
  end do


  allocate(ti(nhist_current), ci(nhist_current))
  allocate(dcdt(nhist_current, nhist_current))
  allocate(gradf(nhist_current))

  ci(1)               = 1.0_dp
  ci(2:nhist_current) = 0.0_dp
  alpha_diis(:)  = ci(:)
  f_xdiis_min = eval_f_xdiis(ci)

  if( nhist_current > 1 ) then

    do ihist=1, nhist_current
      ti(1)  = 1.0_dp
      ti(2:) = 0.2_dp
    end do

    call lbfgs_init(lbfgs_plan, nhist_current, 5)

    do ibfgs=1, nbfgs

      sum_ti2 = SUM( ti(:)**2 )
      ci(:) = ti(:)**2 / sum_ti2

      do jhist=1, nhist_current
        do ihist=1, nhist_current
          dcdt(ihist, jhist) = - 2.0_dp * ti(ihist)**2 * ti(jhist) / sum_ti2**2
        end do
        dcdt(jhist, jhist) = dcdt(jhist, jhist) + 2.0_dp * ti(jhist) / sum_ti2
      end do


      ! Evaluate XDIIS function
      f_xdiis =  eval_f_xdiis(ci)

      gradf(:) = eval_gradf_xdiis(ci, dcdt)

      ! Perform a LBGS step
      info = lbfgs_execute(lbfgs_plan, ti, f_xdiis, gradf)

      !
      ! If the coefficient ci are identical within 1.0e-4, then consider they are converged
      if( ALL( ABS(ci(:) - ti(:)**2 / SUM( ti(:)**2 ) ) < 1.0e-4_dp ) ) then
        exit
      end if

      if( info <= 0 ) exit

    end do

    call lbfgs_destroy(lbfgs_plan)

    sum_ti2 = SUM( ti(:)**2 )
    ci(:) = ti(:)**2 / sum_ti2
    f_xdiis = eval_f_xdiis(ci)

    if( f_xdiis < f_xdiis_min ) then
      alpha_diis(:) = ci(:)
      f_xdiis_min = f_xdiis
    end if


    ! If a coefficient is too large, start again the minimization
    if( ANY( alpha_diis(2:) > alpha_max ) ) then

      !
      ! Find the offender
      khist = MAXLOC(alpha_diis(2:), DIM=1) + 1
      write(stdout, '(1x,a,i4,1x,f12.6)') 'Performing a sub-optimal XDIIS because one too-old coefficient is too large: ', &
                                         khist, alpha_diis(khist)

      call RANDOM_SEED(SIZE=nseed)
      allocate(seed(nseed))
      do iseed=1, nseed
        seed(iseed) = NINT( world%rank * iseed * pi * 27.21 )
      end do
      call RANDOM_SEED(PUT=seed)
      deallocate(seed)

      alpha_diis(1)   = alpha_max
      alpha_diis(2:)  = (1.0_dp - alpha_max) / REAL(nhist_current-1, dp)
      f_xdiis_min = eval_f_xdiis(alpha_diis)

      do imc=1, nmc
        if( MODULO( imc - 1 , world%nproc ) /= world%rank ) cycle

        ! Find random coefficients that keep alpha_k = alpha_max and that sum up to 1
        call RANDOM_NUMBER(alpha_diis_mc)
        alpha_diis_mc(khist) = alpha_max
        sum_ti2 = ( SUM( alpha_diis_mc(:khist-1) ) + SUM( alpha_diis_mc(khist+1:) ) )
        alpha_diis_mc(:khist-1) = alpha_diis_mc(:khist-1) / sum_ti2 * (1.0_dp - alpha_max)
        alpha_diis_mc(khist+1:) = alpha_diis_mc(khist+1:) / sum_ti2 * (1.0_dp - alpha_max)

        f_xdiis = eval_f_xdiis(alpha_diis_mc)

        if( f_xdiis < f_xdiis_min ) then
          f_xdiis_min = f_xdiis
          alpha_diis(:) = alpha_diis_mc(:)
        end if

      end do

      ! Propage f_xdiis_min and alpha_diis to all procs
      f_xdiis = f_xdiis_min
      call world%min(f_xdiis_min)

      if( ABS( f_xdiis_min - f_xdiis ) < 1.0e-14_dp ) then
        iproc = world%rank
      else
        iproc = -1
      end if
      call world%max(iproc)
      call world%bcast(iproc, alpha_diis)


    end if


  end if


  deallocate(ti, ci, gradf)
  deallocate(dcdt)
  deallocate(diag)

  write(stdout, '(1x,a,12(2x,f16.6))') TRIM(mixing_scheme)//' final coefficients:', alpha_diis(:)
  write(stdout, '(1x,a,12(2x,f16.8))') 'Total energy history:    ', en_hist(1:nhist_current)
  write(stdout, '(1x,a,12(2x,f16.8))') TRIM(mixing_scheme)//' final energy:      ', f_xdiis_min

  ham(:, :, :)      = 0.0_dp
  p_matrix(:, :, :) = 0.0_dp
  do ihist=1, nhist_current
    ham(:, :, :)      = ham(:, :, :)      + alpha_diis(ihist) * ham_hist(:, :, :, ihist)
    p_matrix(:, :, :) = p_matrix(:, :, :) + alpha_diis(ihist) * p_matrix_hist(:, :, :, ihist)
  end do

  deallocate(alpha_diis_mc)
  deallocate(half_ph)

  call timer_diis%stop()


contains


function eval_f_xdiis(xi)
  real(dp), intent(in) :: xi(nhist_current)
  real(dp) :: eval_f_xdiis
  !=====

  select case(mixing_scheme)
  case('EDIIS')
    eval_f_xdiis = DOT_PRODUCT( xi , MATMUL( half_ph , xi ) ) + DOT_PRODUCT( xi , diag )
  case('ADIIS')
    eval_f_xdiis =  en_hist(1) - 2.0_dp * half_ph(1, 1)  &
                 + 2.0_dp * DOT_PRODUCT( xi , half_ph(:, 1) ) &
                 - 2.0_dp * DOT_PRODUCT( half_ph(1, :) , xi )  &
                 + 2.0_dp * DOT_PRODUCT( xi , MATMUL( half_ph , xi ) )
  case default
    call die('eval_f_xdiis: sheme not allowed')
  end select

end function eval_f_xdiis


function eval_gradf_xdiis(xi, dxdt)
  real(dp), intent(in) :: xi(nhist_current)
  real(dp), intent(in) :: dxdt(nhist_current, nhist_current)
  real(dp) :: eval_gradf_xdiis(nhist_current)
  !=====

  select case(mixing_scheme)
  case('EDIIS')
    eval_gradf_xdiis(:) = MATMUL( diag , dxdt ) + MATMUL( TRANSPOSE(dxdt) , MATMUL( half_ph , xi ) )  &
                                                + MATMUL( xi , MATMUL( half_ph , dxdt ) )
  case('ADIIS')
    eval_gradf_xdiis(:) =  &
                  2.0_dp * MATMUL( TRANSPOSE(dxdt) , half_ph(:, 1) ) &
                - 2.0_dp * MATMUL( half_ph(1, :) , dxdt )  &
                + 2.0_dp * MATMUL( TRANSPOSE(dxdt) , MATMUL( half_ph , xi ) )  &
                + 2.0_dp * MATMUL( xi , MATMUL( half_ph , dxdt ) )
  case default
    call die('eval_gradf_xdiis: sheme not allowed')
  end select

end function eval_gradf_xdiis

end subroutine xdiis_prediction


!=========================================================================
! Linear damping of the output density matrix to damp out charge oscillations
!=========================================================================
subroutine density_matrix_preconditioning(p_matrix_new)

  real(dp), intent(inout)   :: p_matrix_new(:, :, :)
  !=====
  real(dp), allocatable     :: p_matrix_new_distrib(:, :, :)
  !=====

  if( density_matrix_damping > 1.0e-6 ) then

    write(stdout, '(1x,a,f8.4)') 'Apply a density damping with mixing: ', density_matrix_damping
    allocate(p_matrix_new_distrib, MOLD=p_matrix_in)
    call create_distributed_copy(p_matrix_new, desch, p_matrix_new_distrib)

    p_matrix_new_distrib(:, :, :) = p_matrix_in(:, :, :) &
                  +  ( p_matrix_new_distrib(:, :, :) - p_matrix_in(:, :, :) ) * ( 1.0_dp - density_matrix_damping)
    call gather_distributed_copy(desch, p_matrix_new_distrib, p_matrix_new)
    deallocate(p_matrix_new_distrib)

  end if

end subroutine density_matrix_preconditioning


!=========================================================================
function check_converged(p_matrix_new)

  logical               :: check_converged
  real(dp), intent(in)   :: p_matrix_new(:, :, :)
  !=====
  real(dp)              :: rms
#if defined(HAVE_SCALAPACK)
  real(dp), allocatable  :: delta_p_distrib(:, :, :)
  real(dp)              :: work(1)
#endif
  !=====

#if defined(HAVE_SCALAPACK)
  allocate(delta_p_distrib, MOLD=p_matrix_hist(:, :, :, 1))
  call create_distributed_copy(p_matrix_new, desch, delta_p_distrib)
  delta_p_distrib(:, :, :) = delta_p_distrib(:, :, :) - p_matrix_hist(:, :, :, 1)

  rms = PDLANGE('F', nbf_scf, nbf_scf, delta_p_distrib, 1, 1, desch, work) * SQRT( REAL(nspin,dp) )

  deallocate(delta_p_distrib)

#else
  rms = NORM2( p_matrix_new(:, :, :) - p_matrix_hist(:, :, :, 1) ) * SQRT( REAL(nspin, dp) )
#endif

  write(stdout, '(1x,a,es12.5)') 'Convergence criterium on the density matrix: ', rms
  scf_rms = rms

  if( ( mixing_scheme == 'ADIIS' .OR. mixing_scheme == 'EDIIS' ) .AND. adiis_regime ) then
    if( rms < diis_switch ) then
      write(stdout, '(1x,a,es12.5)') 'Fair convergence has been reached: lower than ', diis_switch
      write(stdout, *) 'Now switch on regular DIIS'
      adiis_regime = .FALSE.
    end if
  end if

  if( rms < tolscf ) then
    check_converged = .TRUE.
    write(stdout, *) ' ===> convergence has been reached'
    write(stdout, *)
  else
    check_converged = .FALSE.
    write(stdout, *) ' ===> convergence not reached yet'
    write(stdout, *)

    if( iscf == nscf ) then
      if( rms > 1.0e-2_dp ) then
        call issue_warning('SCF convergence is very poor')
      else if( rms > 1.0e-4_dp ) then
        call issue_warning('SCF convergence is poor')
      end if
    end if

  end if


end function check_converged


!=========================================================================
subroutine print_energy_yaml(name, en)
  character(len=*), intent(in)           :: name
  type(energy_contributions), intent(in) :: en
  !=====
  !=====

  if( .NOT. ( print_yaml_ .AND. is_iomaster ) ) return

  write(unit_yaml, '(/,a,a)') TRIM(name), ':'
  write(unit_yaml, '(4x,a)')             'unit: Ha'
  if( en%time > -1.0e-10_dp ) &
    write(unit_yaml, '(4x,a,1x,es18.10)') 'time:                ', en%time
  if( ABS(en%total) > 1.0e-10_dp ) &
    write(unit_yaml, '(4x,a,1x,es18.10)') 'total:               ', en%total
  if( ABS(en%totalexx) > 1.0e-10_dp ) &
    write(unit_yaml, '(4x,a,1x,es18.10)') 'total exx:           ', en%totalexx
  write(unit_yaml, '(4x,a,1x,es18.10)')   'nucleus-nucleus:     ', en%nuc_nuc
  write(unit_yaml, '(4x,a,1x,es18.10)')   'kinetic:             ', en%kinetic
  write(unit_yaml, '(4x,a,1x,es18.10)')   'electron-nucleus:    ', en%nucleus
  write(unit_yaml, '(4x,a,1x,es18.10)')   'hartree:             ', en%hartree
  if( ABS(en%exx) > 1.0e-10_dp ) &
    write(unit_yaml, '(4x,a,1x,es18.10)') 'exchange:            ', en%exx
  if( ABS(en%exx_hyb) > 1.0e-10_dp ) &
    write(unit_yaml, '(4x,a,1x,es18.10)') 'hybrid exchange:     ', en%exx_hyb
  if( ABS(en%xc) > 1.0e-10_dp ) &
    write(unit_yaml, '(4x,a,1x,es18.10)') 'exchange-correlation:', en%xc
  if( ABS(en%rpa) > 1.0e-10_dp ) &
    write(unit_yaml, '(4x,a,1x,es18.10)') 'rpa correlation:     ', en%rpa
  if( ABS(en%gw) > 1.0e-10_dp ) &
    write(unit_yaml, '(4x,a,1x,es18.10)') 'gw correlation:      ', en%gw
  if( ABS(en%mp2) > 1.0e-10_dp ) &
    write(unit_yaml, '(4x,a,1x,es18.10)') 'mp2 correlation:     ', en%mp2
  if( ABS(en%mp3) > 1.0e-10_dp ) &
    write(unit_yaml, '(4x,a,1x,es18.10)') 'mp3 correlation:     ', en%mp3
  if( ABS(en%excit) > 1.0e-10_dp ) &
    write(unit_yaml, '(4x,a,1x,es18.10)') 'excitation:          ', en%excit


end subroutine print_energy_yaml


!=========================================================================
end module m_scf
