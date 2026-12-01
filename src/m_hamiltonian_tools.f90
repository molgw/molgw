!=========================================================================
! This file is part of MOLGW.
! Author: Fabien Bruneval
!
! This module contains
! the methods to manipulate the Kohn-Sham Hamiltonian and wavefunctions
!
!=========================================================================
#include "molgw.h"
module m_hamiltonian_tools
  use m_definitions
  use m_timing
  use m_mpi
  use m_scalapack
  use m_warning
  use m_memory
  use m_cart_to_pure
  use m_basis_set
  use m_linear_algebra
  use m_inputparam


  implicit none

  interface setup_density_matrix
    module procedure setup_density_matrix_real
    module procedure setup_density_matrix_cmplx
  end interface setup_density_matrix

  interface setup_anomalous_density_matrix
    module procedure setup_anomalous_density_matrix_real
  end interface setup_anomalous_density_matrix

  interface p_ao_to_mo
    module procedure p_ao_to_mo_real
    module procedure p_ao_to_mo_cmplx
  end interface p_ao_to_mo


contains



!=========================================================================
pure function get_number_occupied_states(occupation) result(nocc)

  real(dp), intent(in) :: occupation(:, :)
  integer             :: nocc
  !=====
  integer :: nstate, istate, ispin, nspin_local
  !=====

  nstate      = SIZE(occupation(:, :), DIM=1)
  nspin_local = SIZE(occupation(:, :), DIM=2)

  ! Find highest occupied state
  nocc = 0
  do ispin=1, nspin_local
    do istate=1, nstate
      if( occupation(istate, ispin) < completely_empty )  cycle
      nocc = MAX(nocc, istate)
    end do
  end do


end function get_number_occupied_states


!=========================================================================
subroutine setup_density_matrix_real(c_matrix, occupation, p_matrix)
  real(dp), intent(in)  :: c_matrix(:, :, :)
  real(dp), intent(in)  :: occupation(:, :)
  real(dp), intent(out) :: p_matrix(:, :, :)
  !=====
  integer :: nbf, nstate, nocc
  integer :: ispin, ibf, jbf
  integer :: istate
  real(dp), allocatable :: c_matrix_sqrtocc(:, :)
  !=====

  call timer_density_matrix%start()

  if(.not.calc_type%is_noft) write(stdout, '(1x,a)') 'Build density matrix'

  nbf    = SIZE(c_matrix(:, :, :), DIM=1)
  nstate = SIZE(c_matrix(:, :, :), DIM=2)

  if( ANY( occupation(:, :) < -1.0e-1_dp ) ) then
    write(stdout, *) 'Min occupation:', MINVAL(occupation)
    call die('setup_density_matrix: negative occupation number should not happen here.')
  end if
  ! Find the number of occupatied states
  nocc = get_number_occupied_states(occupation)

  allocate(c_matrix_sqrtocc(nbf, nocc))

  p_matrix(:, :, :) = 0.0_dp
  do ispin=1, nspin

    do istate=1, nocc
      c_matrix_sqrtocc(:, istate) = c_matrix(:, istate, ispin) * SQRT(occupation(istate, ispin))
    end do

    call DSYRK('L', 'N', nbf, nocc, 1.0d0, c_matrix_sqrtocc, nbf, 0.0d0, p_matrix(1, 1, ispin), nbf)

    ! Symmetrize
    do jbf=1, nbf
      do ibf=jbf+1, nbf
        p_matrix(jbf, ibf, ispin) = p_matrix(ibf, jbf, ispin)
      end do
    end do
  end do

  deallocate(c_matrix_sqrtocc)

  call timer_density_matrix%stop()


end subroutine setup_density_matrix_real


!=========================================================================
subroutine setup_density_matrix_cmplx(c_matrix_cmplx, occupation, p_matrix_cmplx)

  complex(dp), intent(in)  :: c_matrix_cmplx(:, :, :)
  real(dp), intent(in)     :: occupation(:, :)
  complex(dp), intent(out) :: p_matrix_cmplx(:, :, :)
  !=====
  integer :: nbf, nocc
  integer :: ispin, ibf, jbf
  integer :: istate
  complex(dp), allocatable :: c_matrix_sqrtocc(:, :)
  !=====

  call timer_density_matrix_cmplx%start()

  nbf    = SIZE(c_matrix_cmplx(:, :, :), DIM=1)
  nocc   = SIZE(c_matrix_cmplx(:, :, :), DIM=2)

  if( ANY( occupation(:, :) < 0.0_dp ) ) call die('setup_density_matrix_cmplx: negative occupation number should not happen here.')

  allocate(c_matrix_sqrtocc(nbf, nocc))

  p_matrix_cmplx(:, :, :) = ( 0.0_dp , 0.0_dp )
  do ispin=1, nspin

    do istate=1, nocc
      c_matrix_sqrtocc(:, istate) = c_matrix_cmplx(:, istate, ispin) * SQRT(occupation(istate, ispin))
    end do
    call ZHERK('L', 'N', nbf, nocc, 1.0d0, c_matrix_sqrtocc, nbf, 0.0d0, p_matrix_cmplx(1, 1, ispin), nbf)


    ! Hermitianize
    do jbf=1, nbf
      do ibf=jbf+1, nbf
        p_matrix_cmplx(jbf, ibf, ispin) = CONJG( p_matrix_cmplx(ibf, jbf, ispin) )
      end do
    end do

  end do

  deallocate(c_matrix_sqrtocc)

  call timer_density_matrix_cmplx%stop()


end subroutine setup_density_matrix_cmplx


!=========================================================================
subroutine setup_energy_density_matrix(c_matrix, occupation, energy, q_matrix)
  real(dp), intent(in)  :: c_matrix(:, :, :)
  real(dp), intent(in)  :: occupation(:, :)
  real(dp), intent(in)  :: energy(:, :)
  real(dp), intent(out) :: q_matrix(:, :)
  !=====
  integer :: nbf, nstate
  integer :: ispin, ibf, jbf
  integer :: istate
  !=====

  call timer_density_matrix%start()

  write(stdout, '(1x,a)') 'Build energy-density matrix'

  nbf    = SIZE(c_matrix(:, :, :), DIM=1)
  nstate = SIZE(c_matrix(:, :, :), DIM=2)

  q_matrix(:, :) = 0.0_dp
  do ispin=1, nspin
    do istate=1, nstate
      if( occupation(istate, ispin) < completely_empty ) cycle
      call DSYR('L', nbf, occupation(istate, ispin)*energy(istate, ispin), c_matrix(:, istate, ispin), 1, q_matrix(:, :), nbf)
    end do
  end do


  ! Symmetrize
  do jbf=1, nbf
    do ibf=jbf+1, nbf
      q_matrix(jbf, ibf) = q_matrix(ibf, jbf)
    end do
  end do

  call timer_density_matrix%stop()


end subroutine setup_energy_density_matrix


!=========================================================================
subroutine setup_anomalous_density_matrix_real(c_matrix, sqrt_occ_hole, p_annom_matrix)
  real(dp), intent(in)  :: c_matrix(:, :, :)
  real(dp), intent(in)  :: sqrt_occ_hole(:, :)
  real(dp), intent(out) :: p_annom_matrix(:, :, :)
  !=====
  integer :: nbf, nstate, nocc
  integer :: ispin, ibf, jbf
  integer :: istate
  real(dp), allocatable :: c_matrix_sqrtsqrtocchole(:, :)
  !=====

  call timer_density_matrix%start()

  if(.not.calc_type%is_noft) write(stdout, '(1x,a)') 'Build anomalous density matrix'

  nbf    = SIZE(c_matrix(:, :, :), DIM=1)
  nstate = SIZE(c_matrix(:, :, :), DIM=2)

  if( ANY( sqrt_occ_hole(:, :) < -1.0e-5_dp ) ) then
    write(stdout, *) 'Min sqrt(occ  hole):', MINVAL(sqrt_occ_hole)
    call die('setup_density_matrix: negative occupation number should not happen here.')
  end if
  ! Find the number of occupatied states
  nocc = get_number_occupied_states(sqrt_occ_hole)

  allocate(c_matrix_sqrtsqrtocchole(nbf, nocc))

  p_annom_matrix(:, :, :) = 0.0_dp
  do ispin=1, nspin

    do istate=1, nocc
      c_matrix_sqrtsqrtocchole(:, istate) = c_matrix(:, istate, ispin) * SQRT(sqrt_occ_hole(istate,ispin))
    end do

    call DSYRK('L', 'N', nbf, nocc, 1.0d0, c_matrix_sqrtsqrtocchole, nbf, 0.0d0, p_annom_matrix(1, 1, ispin), nbf)

    ! Symmetrize
    do jbf=1, nbf
      do ibf=jbf+1, nbf
        p_annom_matrix(jbf, ibf, ispin) = p_annom_matrix(ibf, jbf, ispin)
      end do
    end do
  end do

  deallocate(c_matrix_sqrtsqrtocchole)

  call timer_density_matrix%stop()


end subroutine setup_anomalous_density_matrix_real


!=========================================================================
subroutine test_density_matrix(p_matrix, s_matrix)
  real(dp), intent(in)  :: p_matrix(:, :, :)
  real(dp), intent(in)  :: s_matrix(:, :)
  !=====
  integer              :: nbf
  integer              :: ispin
  real(dp), allocatable :: matrix(:, :)
  !=====

  nbf = SIZE(p_matrix(:, :, :), DIM=1)
  allocate(matrix(nbf, nbf))

  write(stdout, *) 'Check equality PSP = P'
  write(stdout, *) ' valid only for integer occupation numbers'

  do ispin=1, nspin

    !
    ! Calculate PSP
    matrix(:, :) = MATMUL( p_matrix(:, :, ispin), MATMUL( s_matrix(:, :) , p_matrix(:, :, ispin) ) )


    !call dump_out_matrix(1, '=== PSP ===', matrix)
    !call dump_out_matrix(1, '===  P  ===', p_matrix(:, :, ispin))

  end do

  deallocate(matrix)

end subroutine test_density_matrix


!=========================================================================
subroutine set_occupation(temperature, electrons_in, magnetization, energy, occupation, chem_pot)
  real(dp), intent(in)  :: electrons_in, magnetization, temperature
  real(dp), intent(in)  :: energy(:, :)
  real(dp), intent(out) :: occupation(:, :)
  real(dp), optional, intent(out) :: chem_pot
  !=====
  integer              :: nstate
  real(dp)             :: remaining_electrons(nspin)
  real(dp)             :: electrons_mu, mu, delta_mu, grad_electrons
  real(dp)             :: mu_change
  integer              :: istate, nlines, ilines
  logical              :: file_exists
  integer              :: occfile
  integer              :: iter
  !=====

  nstate = SIZE(occupation, DIM=1)

  if( temperature < 1.0e-8_dp ) then

    occupation(:, :)=0.0_dp

    inquire(file='manual_occupations', exist=file_exists)

    if(.NOT. file_exists) then
      remaining_electrons(1) = (electrons_in+magnetization) / REAL(nspin, dp)
      if(nspin==2) remaining_electrons(2) = (electrons_in-magnetization) / REAL(nspin, dp)

      do istate=1, nstate
        occupation(istate, :) = MIN(remaining_electrons(:), spin_fact)
        remaining_electrons(:)  = remaining_electrons(:) - occupation(istate, :)
      end do
    else
      write(stdout, *)
      write(stdout, *) 'occupations are read from file: manual_occupations'
      msg='reading manual occupations from file'
      call issue_warning(msg)
      open(newunit=occfile, file='manual_occupations', status='old')
      !
      ! read nlines, all other occupations are set to zero
      read(occfile, *) nlines
      do ilines=1, nlines
        read(occfile, *) occupation(ilines, :)
      end do
      close(occfile)
      write(stdout, *) 'occupations set, closing file'
    end if

  else

    !
    ! Finite temperature case
    !
    write(stdout, '(1x,a,f12.6,3x,f15.3)') 'Find new the occupations and Fermi level for temperature (Ha) (K): ', &
                                         temperature, temperature * Ha_K

    ! First, set mu half way between the HOMO and the LUMO
    mu = 0.50_dp * ( energy(NINT(electrons_in/2.0_dp)+1, 1) + energy(NINT(electrons_in/2.0_dp), 1) )

    delta_mu = 1.0e-5_dp
    electrons_mu = -1.0_dp
    iter = 0
    mu_change = 0.0_dp

    do while( ABS( electrons_mu - electrons_in ) > 1.0e-8_dp .AND. iter <= 100 )

      iter = iter + 1
      mu = mu + mu_change

      occupation(:, :) = fermi_dirac(energy, mu)
      electrons_mu    = SUM( occupation(:, :) )

      grad_electrons = ( SUM( fermi_dirac(energy, mu+delta_mu) ) - SUM( fermi_dirac(energy, mu-delta_mu) ) ) / ( 2.0_dp* delta_mu )

      ! Maximum change is made bounded within +/- 0.10 Hartree
      mu_change = -( electrons_mu - electrons_in ) / grad_electrons
      mu_change = MAX( MIN( mu_change , 0.10_dp / REAL(iter) ), -0.10_dp / REAL(iter) )

      !     write(*, *) iter, mu, mu_change, 0.10_dp / REAL(iter), electrons_mu

    end do

    write(stdout, '(1x,a,f12.6)') 'Fermi level (Ha): ', mu
    write(stdout, '(1x,a,f12.6)') 'Fermi level (eV): ', mu * Ha_eV

  end if

  !
  ! final check
  if( ABS( SUM(occupation(:, :)) - electrons_in ) > 1.0e-4_dp ) then
    write(stdout, *) 'occupation set up failed to give the right number of electrons'
    write(stdout, *) 'sum of occupations', SUM(occupation(:, :))
    write(stdout, *) 'electrons', electrons
    do istate=1, nstate
      write(stdout, *) istate, occupation(istate, :)
    end do
    call die('FAILURE in set_occupation')
  end if

  call dump_out_occupation('=== Occupations ===', occupation)

  if(present(chem_pot)) chem_pot=mu

contains

function fermi_dirac(energy_in, mu_in)
  real(dp), intent(in) :: energy_in(nstate, nspin)
  real(dp), intent(in) :: mu_in
  real(dp)            :: fermi_dirac(nstate, nspin)
  !=====

  fermi_dirac(:, :) = spin_fact / ( 1.0_dp + EXP( ( energy_in(:, :) - mu_in ) / temperature ) )

end function fermi_dirac

end subroutine set_occupation


!=========================================================================
subroutine dump_out_occupation(title, occupation)
  character(len=*), intent(in) :: title
  real(dp), intent(in)         :: occupation(:, :)
  !=====
  integer :: ihomo
  integer :: istate, nstate
  integer, parameter :: noutput=10
  !=====

  nstate = SIZE(occupation, DIM=1)

  ! approximate index of the HOMO (just for output)
  ihomo = NINT( SUM(occupation(:, :)) / 2.0_dp )

  write(stdout, '(/,1x,a)') TRIM(title)

  if( nspin == 2 ) then
    write(stdout, '(a)') '           spin 1       spin 2 '
  end if

  select case(nspin)
  case(1)
    do istate=MAX(1, ihomo-noutput), MIN(ihomo+noutput, nstate)
      write(stdout, '(1x,i5,2(2(1x,f12.5)),2x)') istate, occupation(istate, 1)
    end do
  case(2)
    do istate=MAX(1, ihomo-noutput), MIN(ihomo+noutput, nstate)
      write(stdout, '(1x,i5,2(2(1x,f12.5)),2x)') istate, occupation(istate, 1), occupation(istate, 2)
    end do
  end select
  write(stdout, *)

end subroutine dump_out_occupation


!=========================================================================
subroutine dump_out_energy(title, occupation, energy, is_x2c, is_ksb)
  character(len=*), intent(in) :: title
  real(dp), intent(in)         :: occupation(:, :), energy(:, :)
  logical, intent(in), optional :: is_x2c
  logical, intent(in), optional :: is_ksb
  !=====
  logical            :: is_ksb_
  integer, parameter :: MAXSIZE=300
  integer  :: istate, nocc, nstate
  !=====

  is_ksb_ = .false.
  if(present(is_ksb)) is_ksb_=is_ksb
  nocc   = get_number_occupied_states(occupation)
  ! in case occupation and energy arrays have different sizes
  nstate = MIN( SIZE(occupation, DIM=1) , SIZE(energy, DIM=1) )

  write(stdout, '(/,1x,a)') TRIM(title)

  if(nspin==1) then
    write(stdout, '(a)') '   #       (Ha)         (eV)      '
  else
    write(stdout, '(a)') '   #              (Ha)                      (eV)      '
    if(present(is_x2c)) then
      if(is_x2c) then
        write(stdout, '(a)') '            bar 1       ubar 2        bar 1       ubar 2'
      else
        write(stdout, '(a)') '           spin 1       spin 2       spin 1       spin 2'
      end if
    else
      write(stdout, '(a)') '           spin 1       spin 2       spin 1       spin 2'
    end if
  end if
  if(.NOT. is_ksb_) then
    do istate=MAX(1, nocc-MAXSIZE/2), MIN(nstate, nocc+MAXSIZE/2)
      select case(nspin)
      case(1)
        write(stdout, '(1x,i5,2(1x,f12.5),4x,f8.4)') istate, energy(istate, 1), energy(istate, 1)*Ha_eV, occupation(istate, 1)
      case(2)
        write(stdout, '(1x,i5,2(2(1x,f12.5)),4x,2(f8.4,2x))') istate, energy(istate, 1), energy(istate, 2), &
                                                            energy(istate, 1)*Ha_eV, energy(istate, 2)*Ha_eV, &
                                                            occupation(istate, 1), occupation(istate, 2)
      end select
      if(istate < nstate) then
        if( ANY( occupation(istate+1, :) < spin_fact/2.0_dp .AND. occupation(istate, :) > spin_fact/2.0_dp ) ) then
          if(nspin==1) then
            write(stdout, '(a)') '  -----------------------------'
          else
            write(stdout, '(a)') '  -------------------------------------------------------'
          end if
        end if
      end if
    end do
  else
    do istate=1,nstate
      select case(nspin)
      case(1)
        write(stdout, '(1x,i5,2(1x,f12.5),4x,f8.4)') istate, energy(istate, 1), energy(istate, 1)*Ha_eV, occupation(istate, 1)
      case(2)
        write(stdout, '(1x,i5,2(2(1x,f12.5)),4x,2(f8.4,2x))') istate, energy(istate, 1), energy(istate, 2), &
                                                            energy(istate, 1)*Ha_eV, energy(istate, 2)*Ha_eV, &
                                                            occupation(istate, 1), occupation(istate, 2)
      end select
      if(istate == nstate/2) then
        if(nspin==1) then
          write(stdout, '(a)') '  -----------------------------'
        else
          write(stdout, '(a)') '  -------------------------------------------------------'
        end if
      end if
    end do
  end if

  write(stdout, *)

end subroutine dump_out_energy


!=========================================================================
subroutine dump_out_energy_yaml(title, energy, lb, ub)
  character(len=*), intent(in) :: title
  real(dp), intent(in)         :: energy(:, :)
  integer, intent(in), optional :: lb, ub
  !=====
  integer          :: istate, ispin, istart, iend
  character(len=6) :: char6
  !=====

  if( .NOT. ( print_yaml_ .AND. is_iomaster ) ) return

  istart = LBOUND(energy, DIM=1)
  iend   = UBOUND(energy, DIM=1)

  if( PRESENT(lb) ) istart = MAX(lb, istart)
  if( PRESENT(ub) ) iend   = MIN(ub, iend)

  write(unit_yaml, '(/,a,a)') lower(TRIM(title)), ':'
  write(unit_yaml, '(4x,a)') 'unit: eV'
  do ispin=1, nspin
    write(unit_yaml, '(4x,a,i2,a)') 'spin channel', ispin, ':'
    do istate=istart, iend
      write(char6, '(i6)') istate
      write(unit_yaml, '(8x,a6,a,1x,es18.8)') ADJUSTL(char6), ':', energy(istate, ispin) * Ha_eV
    end do
  end do


end subroutine dump_out_energy_yaml


!=========================================================================
subroutine output_homolumo(calculation_name, occupation, energy, istate_min, istate_max)

  character(len=*), intent(in) :: calculation_name
  integer, intent(in)          :: istate_min, istate_max
  real(dp), intent(in)         :: occupation(:, :), energy(:, :)
  !=====
  real(dp) :: ehomo_tmp, elumo_tmp
  real(dp) :: ehomo(nspin), elumo(nspin)
  integer  :: ispin, istate, nstate
  !=====

  nstate = SIZE(occupation(:, :), DIM=1)

  do ispin=1, nspin
    ehomo_tmp=-HUGE(1.0_dp)
    elumo_tmp= HUGE(1.0_dp)

    do istate=istate_min, istate_max

      if( occupation(istate, ispin)/spin_fact > completely_empty ) then
        ehomo_tmp = MAX( ehomo_tmp , energy(istate, ispin) )
      end if

      if( occupation(istate, ispin)/spin_fact < 1.0_dp - completely_empty ) then
        elumo_tmp = MIN( elumo_tmp , energy(istate, ispin) )
      end if

    end do

    ehomo(ispin) = ehomo_tmp
    elumo(ispin) = elumo_tmp

  end do


  write(stdout, *)
  if( ALL( ehomo(:) > -1.0e6_dp ) ) then
    write(stdout, '(1x,a,1x,a,2(3x,f12.6))') TRIM(calculation_name), 'HOMO energy    (eV):', ehomo(:) * Ha_eV
  end if
  if( ALL( elumo(:) <  1.0e6_dp ) ) then
    write(stdout, '(1x,a,1x,a,2(3x,f12.6))') TRIM(calculation_name), 'LUMO energy    (eV):', elumo(:) * Ha_eV
  end if
  if( ALL( ehomo(:) > -1.0e6_dp ) .AND. ALL( elumo(:) <  1.0e6_dp ) ) then
    write(stdout, '(1x,a,1x,a,2(3x,f12.6))') TRIM(calculation_name), 'HOMO-LUMO gap  (eV):', ( elumo(:)-ehomo(:) ) * Ha_eV
  end if
  write(stdout, *)


end subroutine output_homolumo


!=========================================================================
!
! Get the MO diagonal from the hamiltonian-like matrix in AO basis
!
subroutine h_ao_to_mo_diag(c_matrix, h_ao, diag_mo)
  real(dp), intent(in)  :: c_matrix(:, :, :)
  real(dp), intent(in)  :: h_ao(..)
  real(dp), intent(out) :: diag_mo(:, :)
  !=====
  integer              :: nbf, nstate, nspin_local
  integer              :: ispin, istate
  real(dp), allocatable :: vector_tmp(:)
  !=====

  nbf         = SIZE(c_matrix(:, :, :), DIM=1)
  nstate      = SIZE(c_matrix(:, :, :), DIM=2)
  nspin_local = SIZE(c_matrix(:, :, :), DIM=3)


  allocate(vector_tmp(nbf))

  do ispin=1, nspin

    !matrix_inout(1:nstate, 1:nstate, ispin) = MATMUL( TRANSPOSE( c_matrix(:, :, ispin) ) , MATMUL( matrix_inout(:, :, ispin) , c_matrix(:, :, ispin) ) )
    !diag_i =  DOT_PRODUCT( c_matrix_restart(:, istate, ispin) , MATMUL( hamiltonian_hartree(:, :) , c_matrix_restart(:, istate, ispin) ) )
    do istate=1, nstate

      ! H * C_i
      select rank(h_ao)
        rank(2)
        call DSYMV('L', nbf, 1.0d0, h_ao(1, 1), nbf, &
                                c_matrix(1, istate, ispin), 1,  &
                          0.0d0, vector_tmp, 1)
        rank(3)
        call DSYMV('L', nbf, 1.0d0, h_ao(1, 1, ispin), nbf, &
                                c_matrix(1, istate, ispin), 1,  &
                          0.0d0, vector_tmp, 1)
      end select
      ! C_i**T * (H * C_i)
      diag_mo(istate, ispin) = DOT_PRODUCT( c_matrix(:, istate, ispin) , vector_tmp(:) )

    end do
  end do
  deallocate(vector_tmp)

end subroutine h_ao_to_mo_diag


!=========================================================================
!
! Transforms a hamiltonian-like quantity from AO to MO basis
!   H_MO = C**T * H_AO * C
!
subroutine h_ao_to_mo(c_matrix, h_ao, h_mo)
  real(dp), intent(in)  :: c_matrix(:, :, :)
  real(dp), intent(in)  :: h_ao(..)
  real(dp), intent(out) :: h_mo(:, :, :)
  !=====
  integer                 :: nbf, nstate, nspin_local
  integer                 :: ispin
  real(dp), allocatable    :: matrix_tmp(:, :)
  !=====

  nbf         = SIZE(c_matrix(:, :, :), DIM=1)
  nstate      = SIZE(c_matrix(:, :, :), DIM=2)
  nspin_local = SIZE(c_matrix(:, :, :), DIM=3)


  allocate(matrix_tmp(nbf, nstate))

  do ispin=1, nspin_local
    !matrix_inout(1:nstate, 1:nstate, ispin) = MATMUL( TRANSPOSE( c_matrix(:, :, ispin) ) , MATMUL( matrix_inout(:, :, ispin) , c_matrix(:, :, ispin) ) )

    ! H * C
    select rank(h_ao)
      rank(2)
      call DSYMM('L', 'L', nbf, nstate, 1.0d0, h_ao(1, 1), nbf, &
                                         c_matrix(1, 1, ispin), nbf,  &
                                   0.0d0, matrix_tmp(1, 1), nbf)
      rank(3)
      call DSYMM('L', 'L', nbf, nstate, 1.0d0, h_ao(1, 1, ispin), nbf, &
                                         c_matrix(1, 1, ispin), nbf,  &
                                   0.0d0, matrix_tmp(1, 1), nbf)
    end select

    ! C**T * (H * C)
#if defined(HAVE_MKL)
    call DGEMMT('L', 'T', 'N', nstate, nbf, 1.0d0, c_matrix(1, 1, ispin), nbf, &
                                            matrix_tmp(1, 1), nbf,          &
                                      0.0d0, h_mo(1, 1, ispin), nstate)
    call matrix_lower_to_full(h_mo(:, :, ispin))
#else
    call DGEMM('T', 'N', nstate, nstate, nbf, 1.0d0, c_matrix(1, 1, ispin), nbf, &
                                              matrix_tmp(1, 1), nbf,          &
                                        0.0d0, h_mo(1, 1, ispin), nstate)
#endif

  end do
  deallocate(matrix_tmp)

end subroutine h_ao_to_mo


!=========================================================================
!
! Transforms a hamiltonian-like quantity from MO to AO basis
!   H_AO = S * C * H_MO * (S * C)**T
!
subroutine h_mo_to_ao(c_matrix, s_matrix, h_mo, h_ao)

  real(dp), intent(in) :: c_matrix(:, :, :)
  real(dp), intent(in) :: s_matrix(:, :)
  real(dp), intent(in) :: h_mo(:, :, :)
  real(dp), intent(out) :: h_ao(:, :, :)
  !=====
  integer :: nbf, nstate
  integer :: ispin
  real(dp), allocatable :: SC_matrix_real(:, :)
  real(dp), allocatable :: tmp_matrix_real(:, :)
  !=====


  ! H_MO = C * H_AO * C**T
  !
  ! H_MO: nstate x nstate
  ! H_AO: nbf x nbf
  ! C: nbf x nstate
  ! S: nbf x nbf
  !
  ! Steps:
  ! 1. Compute S * C: nbf x nstate => real, DSYMM
  ! 2. Compute (S * C) * H: nbf x nstate => real, DSYMM
  ! 3. Compute ( (S * C) * H ) * (S * C)**T: nbf x nbf => real, DGEMMT

  nbf    = SIZE(c_matrix(:, :, :), DIM=1)
  nstate = SIZE(c_matrix(:, :, :), DIM=2)

  allocate(SC_matrix_real(nbf, nstate))
  allocate(tmp_matrix_real(nbf, nstate))

  do ispin=1, nspin

    ! Step 1
    call DSYMM('L', 'L', nbf, nstate, 1.0d0, &
               s_matrix(1, 1), nbf, &
               c_matrix(1, 1, ispin), nbf, &
               0.0d0, SC_matrix_real(1, 1), nbf)

    ! Step 2
    call DSYMM('R', 'L', nbf, nstate, 1.0d0, &
               h_mo(1, 1, ispin), nstate, &
               SC_matrix_real(1, 1), nbf, &
               0.0d0, tmp_matrix_real, nbf)

    ! Step 3
#if defined(HAVE_MKL)
    call DGEMMT('L', 'N', 'T', nbf, nstate, 1.0d0, &
                tmp_matrix_real(1, 1), nbf, &
                SC_matrix_real(1, 1), nbf, &
                0.0d0, h_ao(1, 1, ispin), nbf)
    call matrix_lower_to_full(h_ao(:, :, ispin))
#else
    call DGEMM('N', 'T', nbf, nbf, nstate, 1.0d0, &
               tmp_matrix_real(1, 1), nbf, &
               SC_matrix_real(1, 1), nbf, &
               0.0d0, h_ao(1, 1, ispin), nstate)
#endif

  end do

  deallocate(SC_matrix_real)
  deallocate(tmp_matrix_real)


end subroutine h_mo_to_ao


!=========================================================================
!
! Transforms a density-matrix-like quantity from MO to AO basis
!   P_AO = C**T * P_MO * C
!
subroutine p_mo_to_ao(c_matrix, p_mo, p_ao)
  real(dp), intent(in)  :: c_matrix(:, :, :)
  real(dp), intent(in)  :: p_mo(:, :, :)
  real(dp), intent(out) :: p_ao(:, :, :)
  !=====
  integer              :: nbf, nstate
  integer              :: ispin
  real(dp), allocatable :: matrix_tmp(:, :)
  !=====

  nbf    = SIZE(c_matrix(:, :, :), DIM=1)
  nstate = SIZE(c_matrix(:, :, :), DIM=2)


  allocate(matrix_tmp(nbf, nstate))

  do ispin=1, nspin
    !p_ao(1:nbf, 1:nbf, ispin) = MATMUL( c_matrix(:, :, ispin) , MATMUL( p_mo(:, :, ispin) , TRANSPOSE( c_matrix(:, :, ispin) ) ) )

    !  C * P
    call DSYMM('R', 'L', nbf, nstate, 1.0d0, p_mo(1, 1, ispin), nstate, &
                                       c_matrix(1, 1, ispin), nbf,  &
                                 0.0d0, matrix_tmp(1, 1), nbf)

    ! (C * P) * C**T
#if defined(HAVE_MKL)
    call DGEMMT('L', 'N', 'T', nbf, nstate, 1.0d0, matrix_tmp(1, 1), nbf, &
                                            c_matrix(1, 1, ispin), nbf, &
                                      0.0d0, p_ao(1, 1, ispin), nbf)
    call matrix_lower_to_full(p_ao(:, :, ispin))
#else
    call DGEMM('N', 'T', nbf, nbf, nstate, 1.0d0, matrix_tmp(1, 1), nbf, &
                                           c_matrix(1, 1, ispin), nbf,  &
                                     0.0d0, p_ao(1, 1, ispin), nbf)
#endif

  end do
  deallocate(matrix_tmp)

end subroutine p_mo_to_ao


!=========================================================================
!
! Transforms a density-matrix-like quantity from AO to MO basis
!   P_MO = (S * C)**T * P_AO * S * C
!
subroutine p_ao_to_mo_real(c_matrix, s_matrix, p_ao, p_mo)

  real(dp), intent(in) :: c_matrix(:, :, :)
  real(dp), intent(in) :: s_matrix(:, :)
  real(dp), intent(in) :: p_ao(:, :, :)
  real(dp), intent(out) :: p_mo(:, :, :)
  !=====
  integer :: nbf, nstate
  integer :: ispin
  real(dp), allocatable :: SC_matrix_real(:, :)
  real(dp), allocatable :: tmp_matrix_real(:, :)
  !=====

  call timer_density_matrix_MO%start()

  ! P_MO = C**T * S * P_AO * S * C
  ! P_MO: nstate x nstate
  ! P_AO: nbf x nbf
  ! C: nbf x nstate
  ! S: nbf x nbf
  !
  ! Steps:
  ! 1. Compute S * C: nbf x nstate => real, DSYMM
  ! 2. Compute P * (S * C): nbf x nstate => real, DSYMM
  ! 3. Compute (S * C)**T (P * S * C): nstate x nstate => real, DGEMMT

  nbf    = SIZE(c_matrix(:, :, :), DIM=1)
  nstate = SIZE(c_matrix(:, :, :), DIM=2)

  allocate(SC_matrix_real(nbf, nstate))
  allocate(tmp_matrix_real(nbf, nstate))

  do ispin=1, nspin

    ! Step 1
    call DSYMM('L', 'L', nbf, nstate, 1.0d0, s_matrix(1, 1), nbf, &
               c_matrix(1, 1, ispin), nbf, 0.0d0, SC_matrix_real(1, 1), nbf)

    ! Step 2
    call DSYMM('L', 'L', nbf, nstate, 1.0d0, p_ao(1, 1, ispin), nbf, &
               SC_matrix_real(1, 1), nbf, 0.0d0, tmp_matrix_real, nbf)

    ! Step 3
#if defined(HAVE_MKL)
    call DGEMMT('L', 'T', 'N', nstate, nbf, 1.0d0, &
                SC_matrix_real(1, 1), nbf, &
                tmp_matrix_real(1, 1), nbf, 0.0d0, &
                p_mo(1, 1, ispin), nstate)
    call matrix_lower_to_full(p_mo(:, :, ispin))
#else
    call DGEMM('T', 'N', nstate, nstate, nbf, 1.0d0, &
               SC_matrix_real(1, 1), nbf, &
               tmp_matrix_real(1, 1), nbf, 0.0d0, &
               p_mo(1, 1, ispin), nstate)
#endif

  end do

  deallocate(SC_matrix_real)
  deallocate(tmp_matrix_real)

  call timer_density_matrix_MO%stop()


end subroutine p_ao_to_mo_real


!=========================================================================
!
! Transforms a density-matrix-like quantity from AO to MO basis (complex version)
!   P_MO = (S * C)**T * P_AO * S * C
!
subroutine p_ao_to_mo_cmplx(c_matrix, s_matrix, p_ao, p_mo)

  real(dp), intent(in) :: c_matrix(:, :, :)
  real(dp), intent(in) :: s_matrix(:, :)
  complex(dp), intent(in) :: p_ao(:, :, :)
  complex(dp), intent(out) :: p_mo(:, :, :)
  !=====
  integer :: nbf, nstate
  integer :: ispin
  real(dp), allocatable :: SC_matrix_real(:, :)
  complex(dp), allocatable :: SC_matrix_cmplx(:, :)
  complex(dp), allocatable :: tmp_matrix_cmplx(:, :)
  !=====

  call timer_density_matrix_MO%start()

  ! P_MO = C**T * S * P_AO * S * C
  ! P_MO: nstate x nstate
  ! P_AO: nbf x nbf
  ! C: nbf x nstate
  ! S: nbf x nbf
  !
  ! Steps:
  ! 1. Compute S * C: nbf x nstate => real, DSYMM
  ! 2. Compute P (S * C): nbf x nstate => complex, ZHEMM
  ! 3. Compute (S * C)**T (P * S * C): nstate x nstate => complex, ZGEMMT

  nbf    = SIZE(c_matrix(:, :, :), DIM=1)
  nstate = SIZE(c_matrix(:, :, :), DIM=2)

  allocate(SC_matrix_real(nbf, nstate))
  allocate(SC_matrix_cmplx(nbf, nstate))
  allocate(tmp_matrix_cmplx(nbf, nstate))

  do ispin=1, nspin

    ! Step 1
    call DSYMM('L', 'U', nbf, nstate, 1.0d0, s_matrix(1, 1), nbf, &
               c_matrix(1, 1, ispin), nbf, 0.0d0, SC_matrix_real(1, 1), nbf)

    SC_matrix_cmplx(:, :) = SC_matrix_real(:, :)

    ! Step 2
    call ZHEMM('L', 'U', nbf, nstate, (1.0d0, 0.0d0), p_ao(:, :, ispin), nbf, &
               SC_matrix_cmplx, nbf, (0.0d0, 0.0d0), tmp_matrix_cmplx, nbf)

    ! Step 3
#if defined(HAVE_MKL)
    call ZGEMMT('L', 'C', 'N', nstate, nbf, (1.0d0, 0.0d0), &
                SC_matrix_cmplx(:, :), nbf, &
                tmp_matrix_cmplx(:, :), nbf, (0.0d0, 0.0d0), &
                p_mo(:, :, ispin), nstate)
    call matrix_lower_to_full(p_mo(:, :, ispin))
#else
    call ZGEMM('C', 'N', nstate, nstate, nbf, (1.0d0, 0.0d0), &
               SC_matrix_cmplx(:, :), nbf, &
               tmp_matrix_cmplx(:, :), nbf, (0.0d0, 0.0d0), &
               p_mo(:, :, ispin), nstate)
#endif

  end do

  deallocate(SC_matrix_real)
  deallocate(SC_matrix_cmplx)
  deallocate(tmp_matrix_cmplx)

  call timer_density_matrix_MO%stop()


end subroutine p_ao_to_mo_cmplx


!=========================================================================
subroutine evaluate_s2_operator(occupation, c_matrix, s_matrix)
  real(dp), intent(in)     :: occupation(:, :)
  real(dp), intent(in)     :: c_matrix(:, :, :)
  real(dp), intent(in)     :: s_matrix(:, :)
  !=====
  integer                 :: nstate, nbf, nocc1, nocc2
  integer                 :: istate, jstate
  real(dp)                :: s2, s2_exact
  real(dp)                :: n1, n2, nmax, nmin
  real(dp), allocatable   :: sc2_matrix(:, :), c1sc2_matrix(:, :)
  !=====

  if(nspin /= 2) return

  nstate = SIZE(occupation, DIM=1)
  nbf    = SIZE(c_matrix, DIM=1)

  n1 = SUM( occupation(:, 1) )  ! Number of spin up   electrons
  n2 = SUM( occupation(:, 2) )  ! Number of spin down electrons
  nmax = MAX(n1, n2)
  nmin = MIN(n1, n2)

  s2_exact = (nmax-nmin)/2.0_dp * ( (nmax-nmin)/2.0_dp + 1.0_dp )
  s2       = s2_exact + nmin

  nocc1 = 0
  nocc2 = 0
  do istate=1, nstate
    if( occupation(istate, 1) > 1.0e-6_dp ) nocc1 = istate
    if( occupation(istate, 2) > 1.0e-6_dp ) nocc2 = istate
  end do

  if( nocc1 > 0 .AND. nocc2 > 0 ) then
    ! S * C_spin2
    allocate(sc2_matrix(nbf, nocc2))
    call DSYMM('L', 'L', nbf, nocc2, 1.0d0, s_matrix(1, 1), nbf, &
                 c_matrix(1, 1, 2), nbf, 0.0d0, sc2_matrix(1, 1), nbf)
    ! C_spin1 * ( S * C_spin2 )
    allocate(c1sc2_matrix(nocc1, nocc2))
    call DGEMM('T', 'N', nocc1, nocc2, nbf, 1.0d0, c_matrix(1, 1, 1), nbf, &
                                                   sc2_matrix(1, 1), nbf, &
                                            0.0d0, c1sc2_matrix(1, 1), nocc1)
  
    do istate=1, nocc1
      do jstate=1, nocc2
        s2 = s2 - ABS( c1sc2_matrix(istate, jstate) * occupation(istate, 1) * occupation(jstate, 2) )**2
      end do
    end do

    deallocate(sc2_matrix, c1sc2_matrix)
  end if

  write(stdout, '(/,a,f8.4)') ' Total Spin S**2: ', s2
  write(stdout, '(a,f8.4)')   ' Instead of:      ', s2_exact


end subroutine evaluate_s2_operator


!=========================================================================
subroutine level_shifting_up(s_matrix, c_matrix, occupation, level_shifting_energy, hamiltonian)
  real(dp), intent(in)    :: s_matrix(:, :)
  real(dp), intent(in)    :: c_matrix(:, :, :)
  real(dp), intent(in)    :: occupation(:, :)
  real(dp), intent(in)    :: level_shifting_energy
  real(dp), intent(inout) :: hamiltonian(:, :, :)
  !=====
  integer              :: nstate
  integer              :: ispin, istate
  real(dp), allocatable :: sqrt_level_shifting(:)
  real(dp), allocatable :: matrix_tmp(:, :)
  !=====

  write(stdout, '(/,a)')     ' Level shifting switched on'
  write(stdout, '(a,f12.6)') '   energy shift (eV):', level_shifting_energy * Ha_eV

  if( level_shifting_energy < 0.0_dp ) then
    call die('level_shifting_energy has to be positive!')
  end if

  nstate = SIZE(occupation, DIM=1)
  allocate(matrix_tmp, MOLD=s_matrix)
  allocate(sqrt_level_shifting(nstate))

  do ispin=1, nspin
    !
    ! Shift up empty states only
    do istate=1, nstate
      if( occupation(istate, ispin) < completely_empty ) then
        sqrt_level_shifting(istate) = SQRT( level_shifting_energy )
      else
        sqrt_level_shifting(istate) = 0.0_dp
      end if
    end do
    forall(istate=1:nstate)
      matrix_tmp(:, istate) =  c_matrix(:, istate, ispin) * sqrt_level_shifting(istate)
    end forall

    !
    ! M = C * E * tC
    matrix_tmp(:, :) = MATMUL( matrix_tmp(:, 1:nstate) , TRANSPOSE(matrix_tmp(:, 1:nstate)) )
    ! M = S * M * S
    matrix_tmp(:, :) = MATMUL( s_matrix , MATMUL( matrix_tmp , s_matrix ) )

    ! Finally update the total hamiltonian
    hamiltonian(:, :, ispin) = hamiltonian(:, :, ispin) + matrix_tmp(:, :)

  end do

  deallocate(matrix_tmp)
  deallocate(sqrt_level_shifting)


end subroutine level_shifting_up


!=========================================================================
subroutine level_shifting_down(s_matrix, c_matrix, occupation, level_shifting_energy, energy, hamiltonian)
  real(dp), intent(in)    :: s_matrix(:, :)
  real(dp), intent(in)    :: c_matrix(:, :, :)
  real(dp), intent(in)    :: occupation(:, :)
  real(dp), intent(inout) :: energy(:, :)
  real(dp), intent(in)    :: level_shifting_energy
  real(dp), intent(inout) :: hamiltonian(:, :, :)
  !=====
  integer              :: nstate
  integer              :: ispin, istate
  real(dp), allocatable :: sqrt_level_shifting(:)
  real(dp), allocatable :: matrix_tmp(:, :)
  !=====

  if( level_shifting_energy < 0.0_dp ) then
    call die('level_shifting_energy has to be positive!')
  end if

  nstate = SIZE(occupation, DIM=1)
  allocate(matrix_tmp, MOLD=s_matrix)
  allocate(sqrt_level_shifting(nstate))

  !
  ! Shift down the energies of the virtual orbitals
  do ispin=1, nspin
    do istate=1, nstate
      if( occupation(istate, ispin) < completely_empty ) then
        energy(istate, ispin) = energy(istate, ispin) - level_shifting_energy
      end if
    end do
  end do


  do ispin=1, nspin
    !
    ! Shift down empty states only
    do istate=1, nstate
      if( occupation(istate, ispin) < completely_empty ) then
        sqrt_level_shifting(istate) = SQRT( level_shifting_energy )
      else
        sqrt_level_shifting(istate) = 0.0_dp
      end if
    end do
    forall(istate=1:nstate)
      matrix_tmp(:, istate) =  c_matrix(:, istate, ispin) * sqrt_level_shifting(istate)
    end forall

    !
    ! M = C * E * tC
    matrix_tmp(:, :) = MATMUL( matrix_tmp(:, 1:nstate) , TRANSPOSE(matrix_tmp(:, 1:nstate)) )
    ! M = S * M * S
    matrix_tmp(:, :) = MATMUL( s_matrix , MATMUL( matrix_tmp , s_matrix ) )

    ! Finally update the total hamiltonian
    hamiltonian(:, :, ispin) = hamiltonian(:, :, ispin) - matrix_tmp(:, :)

  end do

  deallocate(matrix_tmp)
  deallocate(sqrt_level_shifting)

end subroutine level_shifting_down


!=========================================================================
! Projector onto the space spanned by the last basis functions (the projectile ones, after nbf_t target functions)
! in the full basis:  Pi = S_{:,P} * S_PP^-1 * S_{P,:}
! The inverse of S_PP is restricted to the eigenvalues above min_overlap
!
subroutine setup_projectile_projector(s_matrix, nbf_t, projector)
  real(dp), intent(in)  :: s_matrix(:, :)
  integer, intent(in)   :: nbf_t
  real(dp), intent(out) :: projector(:, :)
  !=====
  integer               :: nbf, nbf_p, nkept, ikept, ibf, jbf
  real(dp), allocatable :: s_eigval(:), s_eigvec(:, :), amat(:, :), proj_tmp(:, :)
  !=====

  nbf   = SIZE(s_matrix, DIM=1)
  nbf_p = nbf - nbf_t

  allocate(s_eigval(nbf_p), s_eigvec(nbf_p, nbf_p))
  call diagonalize(' ', s_matrix(nbf_t+1:, nbf_t+1:), s_eigval, s_eigvec)
  ! Eigenvalues are sorted in ascending order
  nkept = COUNT( s_eigval(:) > min_overlap )

  ! Pi = A * A**T  with  A = S_{:,P} * U_kept * s_kept^-1/2
  allocate(amat(nbf, nkept))
  amat(:, :) = MATMUL( s_matrix(:, nbf_t+1:), s_eigvec(:, nbf_p-nkept+1:) )
  do ikept=1, nkept
    amat(:, ikept) = amat(:, ikept) / SQRT( s_eigval(nbf_p-nkept+ikept) )
  end do
  allocate(proj_tmp(nbf, nbf))
  call DSYRK('L', 'N', nbf, nkept, 1.0_dp, amat, nbf, 0.0_dp, proj_tmp(1, 1), nbf)
  do jbf=1, nbf
    do ibf=jbf+1, nbf
      proj_tmp(jbf, ibf) = proj_tmp(ibf, jbf)
    end do
  end do
  projector(:, :) = proj_tmp(:, :)

  deallocate(s_eigval, s_eigvec, amat, proj_tmp)

end subroutine setup_projectile_projector


!=========================================================================
subroutine setup_x_matrix(TOL_OVERLAP, s_matrix, nstate, x_matrix)

  real(dp), intent(in)                :: TOL_OVERLAP
  real(dp), intent(in)                :: s_matrix(:, :)
  integer, intent(out)                :: nstate
  real(dp), allocatable, intent(out)   :: x_matrix(:, :)
  !=====
  integer  :: nbf
  integer  :: istate, jbf
  real(dp), allocatable :: s_eigval(:)
  real(dp), allocatable :: matrix_tmp(:, :)
  !=====

  write(stdout, '(/,a)') ' Calculate the transformation matrix X '

  nbf = SIZE(s_matrix, DIM=1)

  allocate(matrix_tmp(nbf, nbf))
  allocate(s_eigval(nbf))

  matrix_tmp(:, :) = s_matrix(:, :)
  ! Diagonalization with or without SCALAPACK
  !! S = U*s*U^H
  call diagonalize_scalapack(scf_diago_flavor, scalapack_block_min, matrix_tmp, s_eigval)

  nstate = COUNT( s_eigval(:) > TOL_OVERLAP )

  call clean_allocate('Overlap X * X**H = S**-1', x_matrix, nbf, nstate)

  write(stdout, '(/,a)')       ' Filtering basis functions that induce overcompleteness'
  write(stdout, '(a,es10.2)')  '   S condition number               ', MAXVAL(s_eigval(:)) / MINVAL(s_eigval(:))
  write(stdout, '(a,es10.2)')  '   Lowest S eigenvalue is           ', MINVAL( s_eigval(:) )
  write(stdout, '(a,es10.2)')  '   Tolerance on overlap eigenvalues ', TOL_OVERLAP
  write(stdout, '(a,i5,a,i5)') '   Retaining ', nstate, ' among ', nbf

  !! X = U*s^(-1/2)
  istate = 0
  do jbf=1, nbf

    if( s_eigval(jbf) > TOL_OVERLAP ) then
      istate = istate + 1
      x_matrix(:, istate) = matrix_tmp(:, jbf) / SQRT( s_eigval(jbf) )
    end if

  end do

  deallocate(matrix_tmp, s_eigval)

end subroutine setup_x_matrix


!=========================================================================
subroutine setup_sqrt_overlap(s_matrix, s_matrix_sqrt)

  real(dp), intent(in)                 :: s_matrix(:, :)
  real(dp), allocatable, intent(inout) :: s_matrix_sqrt(:, :)
  !=====
  integer  :: nbf, jbf
  real(dp), allocatable :: s_eigval(:)
  real(dp), allocatable :: matrix_tmp(:, :)
  real(dp), allocatable :: y_matrix(:, :)
  !=====

  nbf = SIZE(s_matrix, DIM=1)

  allocate(matrix_tmp(nbf, nbf))
  allocate(s_eigval(nbf))
  allocate(y_matrix(nbf, nbf))
  y_matrix(:, :) = 0.0_dp

  matrix_tmp(:, :) = s_matrix(:, :)
  ! Diagonalization with SCALAPACK
  ! S = U*s*U^H
  call diagonalize_scalapack(scf_diago_flavor, scalapack_block_min, matrix_tmp, s_eigval)

  do jbf=1, nbf
    y_matrix(:, jbf) = matrix_tmp(:, jbf) * SQRT( s_eigval(jbf) )
  end do

  ! Calculate S^{1/2} matrix
  s_matrix_sqrt(:, :) = MATMUL( matrix_tmp(:, :), TRANSPOSE( y_matrix(:, :) ) )

  deallocate(matrix_tmp, s_eigval, y_matrix)

end subroutine setup_sqrt_overlap


!=========================================================================
! Orthogonalize C coefficients
! in output C verify C**T S C = I
subroutine orthogonalize_c_matrix(s_matrix, c_matrix)

  real(dp), intent(in)    :: s_matrix(:, :)
  real(dp), intent(inout) :: c_matrix(:, :, :)
  !=====
  integer :: ibf, ispin, nbf, nstate, nspin
  real(dp), allocatable :: xt(:, :)
  real(dp), allocatable :: eigval(:)
  !=====


  nbf = SIZE(c_matrix, DIM=1)
  nstate = SIZE(c_matrix, DIM=2)
  nspin = SIZE(c_matrix, DIM=3)

  !
  ! One should have
  !   C**T * S * C = I
  ! Introduce  S = X * X**T
  !   so that
  !   C**T * X * ( X**T * C ) = I
  !   ( X**T * C )**T  ( X**T * C ) = I
  !
  ! ( X**T * C ) are the wavefunctions coefficients in a orthogonal basis
  ! Gram-Schmidt can be used.

  ! Calculate X such as X * X**T = S
  allocate(xt(nbf, nbf))
  allocate(eigval(nbf))
  xt(:, :) = s_matrix(:, :)
  call diagonalize(' ', xt, eigval)
  if( ANY(eigval(:) < 0.0_dp) ) then
    call die('orthogonalize_c_matrix: overlap is not positive-definite')
  end if
  do ibf=1, nbf
    xt(:, ibf) = xt(:, ibf) * SQRT(eigval(ibf))
  end do
  ! xt = X**T
  xt(:, :) = TRANSPOSE(xt(:, :))
  deallocate(eigval)

  do ispin=1, nspin
    ! C' = X**T * C
    c_matrix(:, :, ispin) = MATMUL(xt, c_matrix(:, :, ispin))

    ! Gram-Schmidt step
    call orthogonalize(c_matrix(:, :, ispin))

    ! Get (X**T)**-1 to get back orthogonalized C
    call invert(xt)
    c_matrix(:, :, ispin) = MATMUL(xt, c_matrix(:, :, ispin))

  end do


end subroutine orthogonalize_c_matrix


!=========================================================================
subroutine setup_sqrt_density_matrix(p_matrix, p_matrix_sqrt, p_matrix_occ)

  real(dp), intent(in)  :: p_matrix(:, :, :)
  real(dp), intent(out) :: p_matrix_sqrt(:, :, :)
  real(dp), intent(out) :: p_matrix_occ(:, :)
  !=====
  integer              :: nbf
  integer              :: ispin, ibf
  !=====

  nbf = SIZE( p_matrix(:, :, :), DIM=1 )

  write(stdout, *) 'Calculate the square root of the density matrix'
  call timer_sqrt_density_matrix%start()

  do ispin=1, nspin
    p_matrix_sqrt(:, :, ispin) = p_matrix(:, :, ispin)
    ! Diagonalization with or without SCALAPACK
    call diagonalize_scalapack(scf_diago_flavor, scalapack_block_min, p_matrix_sqrt(:, :, ispin), p_matrix_occ(:, ispin))
    do ibf=1, nbf
      ! this is to avoid instabilities
      if( p_matrix_occ(ibf, ispin) < 1.0e-8_dp ) then
        p_matrix_occ(ibf, ispin)    = 0.0_dp
        p_matrix_sqrt(:, ibf, ispin) = 0.0_dp
      else
        p_matrix_sqrt(:, ibf, ispin) = p_matrix_sqrt(:, ibf, ispin) * SQRT( p_matrix_occ(ibf, ispin) )
      end if
    end do
  end do

  call timer_sqrt_density_matrix%stop()

end subroutine setup_sqrt_density_matrix


!=========================================================================
! Natural orbitals C and natural occupations f from the density matrix P
! by solving the generalized eigenvalue problem:
!   (S * P * S) * C = S * C * f
! with C**T * S * C = 1 and P = C * f * C**T
!
subroutine get_c_matrix_from_p_matrix(s_matrix, p_matrix, c_matrix, occupation)

  real(dp), intent(in)               :: s_matrix(:, :)
  real(dp), intent(in)               :: p_matrix(:, :, :)
  real(dp), allocatable, intent(out) :: c_matrix(:, :, :)
  real(dp), allocatable, intent(out) :: occupation(:, :)
  !=====
  real(dp), allocatable :: x_matrix(:, :), x_matrix_spin(:, :, :), p_matrix_ortho(:, :, :)
  integer              :: nbf, nstate, nstate_positive
  integer              :: ispin
  !=====

  nbf    = SIZE( p_matrix(:, :, :), DIM=1 )

  write(stdout, *) 'Diagonalize S * P * S to obtain the natural orbitals C'
  call timer_sqrt_density_matrix%start()

  ! X such that X**T * S * X = 1
  call setup_x_matrix(min_overlap, s_matrix, nstate, x_matrix)

  ! P_ortho = X**T * S * P * S * X
  allocate(x_matrix_spin(nbf, nstate, nspin))
  do ispin=1, nspin
    x_matrix_spin(:, :, ispin) = x_matrix(:, :)
  end do
  allocate(p_matrix_ortho(nstate, nstate, nspin))
  call p_ao_to_mo(x_matrix_spin, s_matrix, p_matrix, p_matrix_ortho)
  deallocate(x_matrix_spin)

  if( ALLOCATED(c_matrix) ) deallocate(c_matrix)
  if( ALLOCATED(occupation) ) deallocate(occupation)
  allocate(c_matrix(nbf, nstate, nspin))
  allocate(occupation(nstate, nspin))

  ! Minus P_ortho so that the eigenvalues are ordered from the largest to the lowest
  p_matrix_ortho(:, :, :) = -p_matrix_ortho(:, :, :)

  do ispin=1, nspin
    ! Diagonalization with or without SCALAPACK
    call diagonalize_scalapack(scf_diago_flavor, scalapack_block_min, p_matrix_ortho(:, :, ispin), occupation(:, ispin))

    ! C = X * U
    call DGEMM('N', 'N', nbf, nstate, nstate, 1.0_dp, x_matrix(1, 1), nbf, &
               p_matrix_ortho(1, 1, ispin), nstate, 0.0_dp, c_matrix(1, 1, ispin), nbf)
  end do

  occupation(:, :) = -occupation(:, :)

  deallocate(p_matrix_ortho)
  call clean_deallocate('Overlap X * X**H = S**-1', x_matrix)

  !
  ! Keep all the states, even those with negative occupations
  ! Sometimes needed to conserve the trace
  nstate_positive = COUNT( ALL( occupation(:, :) > -0.0001_dp , DIM=2 ) )

  if( nstate_positive /= nstate ) then
    call issue_warning('get_c_matrix_from_p_matrix: negative occupation numbers')
    write(stdout, '(1x,a,i4)')     'Number of negative eigenvalues: ', nstate - nstate_positive
    write(stdout, '(1x,a,*(1x,es18.8))') 'Most negative eigenvalue: ', occupation(nstate, :)
  end if

  call timer_sqrt_density_matrix%stop()

end subroutine get_c_matrix_from_p_matrix


!=========================================================================
subroutine diagonalize_hamiltonian_scalapack(hamiltonian, x_matrix, energy, c_matrix)

  real(dp), intent(in)  :: hamiltonian(:, :, :)
  real(dp), intent(in)  :: x_matrix(:, :)
  real(dp), intent(out) :: c_matrix(:, :, :)
  real(dp), intent(out) :: energy(:, :)
  !=====
  integer :: nspin_local, nbf, nstate
#if defined(HAVE_SCALAPACK)
  integer :: mh, nh, mc, nc, ms, ns
  integer :: nprow, npcol, iprow, ipcol
  integer :: info
  integer :: cntxt
  integer :: rank_sca, nprocs_sca
  integer :: desch(NDEL), descc(NDEL), descs(NDEL)
  integer  :: ilocal, jlocal, iglobal, jglobal
  integer  :: m_small, n_small
  real(dp), allocatable :: ham_local(:, :), c_matrix_local(:, :), s_matrix_local(:, :)
  real(dp), allocatable :: h_small(:, :)
  integer :: comm_grid
  logical :: use_elpa
#endif
  integer  :: ispin
  real(dp), allocatable :: h_small2(:, :, :)
  !=====

  nbf         = SIZE(c_matrix, DIM=1)
  nstate      = SIZE(c_matrix, DIM=2)
  nspin_local = SIZE(c_matrix, DIM=3)

#if defined(HAVE_SCALAPACK)

  nprow = MIN(nprow_sd, nbf/scalapack_block_min)
  npcol = MIN(npcol_sd, nbf/scalapack_block_min)
  nprow = MAX(nprow, 1)
  npcol = MAX(npcol, 1)

  if( nprow * npcol > 1 ) then
    write(stdout, '(1x,a,i4,a,i4)') 'Generalized diagonalization using SCALAPACK with a grid', nprow, ' x ', npcol
    call BLACS_PINFO( rank_sca, nprocs_sca )

    call BLACS_GET( -1, 0, cntxt )
    call BLACS_GRIDINIT( cntxt, 'R', nprow, npcol )
    call BLACS_GRIDINFO( cntxt, nprow, npcol, iprow, ipcol )

    c_matrix(:, :, :) = 0.0_dp

    ! ELPA needs a communicator restricted to the ranks of the grid (the split is collective over world)
    use_elpa = ( INDEX('lLnNgGhH', scf_diago_flavor(1:1)) > 0 )
    comm_grid = world%comm
    if( use_elpa ) call split_world_communicator(MERGE(0, 1, cntxt > 0), comm_grid)

    !
    ! Participate to the diagonalization only if the CPU has been selected
    ! in the grid
    if(cntxt > 0 ) then

      mh = NUMROC(nbf   , block_row, iprow, first_row, nprow)
      nh = NUMROC(nbf   , block_col, ipcol, first_col, npcol)
      mc = NUMROC(nbf   , block_row, iprow, first_row, nprow)
      nc = NUMROC(nstate, block_col, ipcol, first_col, npcol)
      ms = NUMROC(nstate, block_row, iprow, first_row, nprow)
      ns = NUMROC(nstate, block_col, ipcol, first_col, npcol)


      call DESCINIT(desch, nbf   , nbf   , block_row, block_col, first_row, first_col, cntxt, MAX(1, mh), info)
      call DESCINIT(descc, nbf   , nstate, block_row, block_col, first_row, first_col, cntxt, MAX(1, mc), info)
      call DESCINIT(descs, nstate, nstate, block_row, block_col, first_row, first_col, cntxt, MAX(1, ms), info)


      allocate(ham_local(mh, nh))
      allocate(c_matrix_local(mc, nc))
      allocate(s_matrix_local(mc, nc))
      allocate(h_small(ms, ns))

      !
      ! Set up the local copy of x_matrix
      do jlocal=1, nc
        jglobal = INDXL2G(jlocal, block_col, ipcol, first_col, npcol)
        do ilocal=1, mc
          iglobal = INDXL2G(ilocal, block_row, iprow, first_row, nprow)
          s_matrix_local(ilocal, jlocal) = x_matrix(iglobal, jglobal)
        end do
      end do



      do ispin=1, nspin_local
        write(stdout, '(a,i3)') ' Diagonalization for spin: ', ispin
        call timer_diago_hamiltonian%start()

        !
        ! Set up the local copy of hamiltonian
        do jlocal=1, nh
          jglobal = INDXL2G(jlocal, block_col, ipcol, first_col, npcol)
          do ilocal=1, mh
            iglobal = INDXL2G(ilocal, block_row, iprow, first_row, nprow)
            ham_local(ilocal, jlocal) = hamiltonian(iglobal, jglobal, ispin)
          end do
        end do

        !       h_small(:, :) = MATMUL( TRANSPOSE(x_matrix(:, :)) , &
        !                                MATMUL( hamiltonian(:, :, ispin) , x_matrix(:, :) ) )

        !
        ! H_small = ^tS^{-1/2} H S^{-1/2}
        call PDGEMM('N', 'N', nbf, nstate, nbf,                &
                    1.0_dp, ham_local, 1, 1, desch,           &
                    s_matrix_local, 1, 1, descc,             &
                    0.0_dp, c_matrix_local, 1, 1, descc)

        call PDGEMM('T', 'N', nstate, nstate, nbf,             &
                    1.0_dp, s_matrix_local, 1, 1, descc,      &
                    c_matrix_local, 1, 1, descc,             &
                    0.0_dp, h_small, 1, 1, descs)



        call diagonalize_sca(scf_diago_flavor, h_small, descs, energy(:, ispin), comm_grid)


        !       c_matrix(:, :, ispin) = MATMUL( x_matrix(:, :) , h_small(:, :) )

        !
        ! C = S^{-1/2} C_small
        call PDGEMM('N', 'N', nbf, nstate, nstate,             &
                    1.0_dp, s_matrix_local, 1, 1, descc,      &
                    h_small, 1, 1, descs,                    &
                    0.0_dp, c_matrix_local, 1, 1, descc)


        do jlocal=1, nc
          jglobal = INDXL2G(jlocal, block_col, ipcol, first_col, npcol)
          do ilocal=1, mc
            iglobal = INDXL2G(ilocal, block_row, iprow, first_row, nprow)
            c_matrix(iglobal, jglobal, ispin) = c_matrix_local(ilocal, jlocal)
          end do
        end do


        ! Nullify the eigval array for all CPUs but one, so that the all_reduce
        ! operation in the end yields the correct value
        ! Of course, using a broadcast instead would be a better solution, but I'm so lazy
        if( rank_sca /= 0 ) energy(:, ispin) = 0.0_dp


        call timer_diago_hamiltonian%stop()
      end do

      deallocate(ham_local, c_matrix_local, s_matrix_local, h_small)

      call BLACS_GRIDEXIT( cntxt )

    else
      energy(:, :) = 0.0_dp
    end if
    if( use_elpa ) call free_communicator(comm_grid)


    ! Poor man distribution TODO replace by a broadcast
    call world%sum(energy)
    call world%sum(c_matrix)

  else ! only one proc selected
#endif

    allocate(h_small2(nstate, nstate, 1))

    do ispin=1, nspin_local
      write(stdout, '(1x,a,i3)') 'Generalized diagonalization for spin: ', ispin
      call timer_diago_hamiltonian%start()

      !! h_small(:, :) = MATMUL( TRANSPOSE(x_matrix(:, :)) , &
      !!                          MATMUL( hamiltonian(:, :, ispin) , x_matrix(:, :) ) )
      call h_ao_to_mo(RESHAPE(x_matrix, [nbf, nstate, 1]), &
                      hamiltonian(:, :, ispin), h_small2)

      !allocate(h_small(nbf, nstate))
      !! H * X
      !call DGEMM('N', 'N', nbf, nstate, nbf, 1.0d0, hamiltonian(1, 1, ispin), nbf, &
      !                                        x_matrix(1, 1), nbf,      &
      !                                  0.0d0, h_small(1, 1), nbf)
      !! X**T * (H * X)
      !call DGEMM('T', 'N', nstate, nstate, nbf, 1.0d0, x_matrix(1, 1), nbf,  &
      !                                           h_small(1, 1), nbf,            &
      !                                     0.0d0, h_small2(1, 1, 1), nstate)
      !deallocate(h_small)

      ! H * C' = C' * E
      call diagonalize(scf_diago_flavor, h_small2(:, :, 1), energy(:, ispin))

      !c_matrix(:, 1:nstate, ispin) = MATMUL( x_matrix(:, :) , h_small2(:, :, 1) )
      ! C = X * C'
      call DGEMM('N', 'N', nbf, nstate, nstate, 1.0d0, x_matrix(1, 1), nbf,      &
                                                 h_small2(1, 1, 1), nstate, &
                                           0.0d0, c_matrix(1, 1, ispin), nbf)


      call timer_diago_hamiltonian%stop()
    end do

    deallocate(h_small2)

#if defined(HAVE_SCALAPACK)
  end if
#endif

end subroutine diagonalize_hamiltonian_scalapack


!=========================================================================
subroutine compute_KSB_dm1_and_trace(nstate,chem_pot,trace_dm1,H_KSB,U_QP,energy_QP,DM1)

  integer,  intent(in)  :: nstate
  real(dp), intent(in)  :: chem_pot
  real(dp), intent(out) :: trace_dm1
  real(dp), intent(in)  :: H_KSB(:, :, :)
  real(dp), intent(out) :: energy_QP(:, :)
  real(dp), intent(out) :: DM1(:, :, :)
  real(dp), intent(out) :: U_QP(:, :, :)
  !=====
  integer               :: ispin,istate
  !=====

  trace_dm1 = 0.0_dp
  DM1(:,:,:) = 0.0_dp 
  do ispin=1,nspin
    U_QP(:,:,ispin) = H_KSB(:,:,ispin)
    do istate=1,nstate
      U_QP(istate       ,istate       ,ispin) = U_QP(istate       ,istate       ,ispin) - chem_pot
      U_QP(nstate+istate,nstate+istate,ispin) = U_QP(nstate+istate,nstate+istate,ispin) + chem_pot
    end do
    call diagonalize(' ',U_QP(:,:,ispin),energy_QP(:,ispin),U_QP(:,:,ispin))
    do istate=1,nstate
      DM1(1:nstate,1:nstate,ispin)=DM1(1:nstate,1:nstate,ispin) &
       +matmul(U_QP(1:nstate,istate:istate,ispin),transpose(U_QP(1:nstate,istate:istate,ispin)))
    end do
    do istate=1,nstate
      trace_dm1=trace_dm1+DM1(istate,istate,ispin)
    end do
  end do
  trace_dm1=spin_fact*trace_dm1

end subroutine compute_KSB_dm1_and_trace

    
!=========================================================================
subroutine adjust_chem_pot_ksb(nstate,nelectrons,chem_pot,trace_dm1,H_KSB,U_QP,energy_QP,DM1)

  integer,  intent(in)    :: nstate
  real(dp), intent(in)    :: nelectrons
  real(dp), intent(inout) :: chem_pot
  real(dp), intent(out)   :: trace_dm1
  real(dp), intent(in)    :: H_KSB(:, :, :)
  real(dp), intent(out)   :: energy_QP(:, :)
  real(dp), intent(out)   :: DM1(:, :, :)
  real(dp), intent(out)   :: U_QP(:, :, :)
  !=====
  integer                 :: istate
  integer                 :: isteps
  real(dp)                :: thrs_closer
  real(dp)                :: delta_chem_pot
  real(dp)                :: chem_pot_change
  real(dp)                :: chem_pot_old
  real(dp)                :: grad_electrons
  real(dp)                :: trace_2up
  real(dp)                :: trace_up
  real(dp)                :: trace_down
  real(dp)                :: trace_2down
  real(dp)                :: trace_old
  !=====

  isteps = 0
  delta_chem_pot  = 2.0d-1
  thrs_closer     = 2.0d-1
  chem_pot_change = 0.0d0
  grad_electrons  = 1.0d0

  ! First approach close the value with an error lower than 0.02

  call compute_KSB_dm1_and_trace(nstate,chem_pot,trace_old,H_KSB,U_QP,energy_QP,DM1)
  do while( abs(trace_old-nelectrons) > thrs_closer .and. isteps <= 100 )
   isteps = isteps + 1
   call compute_KSB_dm1_and_trace(nstate,chem_pot,trace_old,H_KSB,U_QP,energy_QP,DM1)
   call compute_KSB_dm1_and_trace(nstate,chem_pot-delta_chem_pot,trace_down,H_KSB,U_QP,energy_QP,DM1)
   call compute_KSB_dm1_and_trace(nstate,chem_pot+delta_chem_pot,trace_up,H_KSB,U_QP,energy_QP,DM1)
   if( abs(trace_up-nelectrons) > abs(trace_old-nelectrons) .and. abs(trace_down-nelectrons) > abs(trace_old-nelectrons) ) then
     delta_chem_pot = 0.75d0*delta_chem_pot
     thrs_closer = 0.5d0*thrs_closer
     if(delta_chem_pot<1.0d-2) exit
   else
     if( abs(trace_up-nelectrons) < abs(trace_old-nelectrons) ) then
      chem_pot=chem_pot+delta_chem_pot
     else
      if( abs(trace_down-nelectrons) < abs(trace_old-nelectrons) ) then
       chem_pot=chem_pot-delta_chem_pot
      end if
     end if
   end if
  end do
  trace_dm1=trace_old

  ! Do  final search

  isteps = 0
  delta_chem_pot  = 1.0d-3
  do while( abs(trace_dm1-nelectrons) > 1.0d-6 .and. isteps <= 100 )
   isteps = isteps + 1
   chem_pot = chem_pot + chem_pot_change
   call compute_KSB_dm1_and_trace(nstate,chem_pot,trace_dm1,H_KSB,U_QP,energy_QP,DM1)
   call compute_KSB_dm1_and_trace(nstate,chem_pot+2.0d0*delta_chem_pot, trace_2up  ,H_KSB,U_QP,energy_QP,DM1)
   call compute_KSB_dm1_and_trace(nstate,chem_pot+      delta_chem_pot, trace_up   ,H_KSB,U_QP,energy_QP,DM1)
   call compute_KSB_dm1_and_trace(nstate,chem_pot-      delta_chem_pot, trace_down ,H_KSB,U_QP,energy_QP,DM1)
   call compute_KSB_dm1_and_trace(nstate,chem_pot-2.0d0*delta_chem_pot, trace_2down,H_KSB,U_QP,energy_QP,DM1)
!   grad_electrons = (trace_up-trace_down)/(2d0*delta_chem_pot)
   grad_electrons = (-trace_2up+8.0d0*trace_up-8.0d0*trace_down+trace_2down)/(12.0d0*delta_chem_pot)
   chem_pot_change = -(trace_dm1-nelectrons)/(grad_electrons+1.0d-10)
   ! Maximum change is bounded within +/- 0.10
   chem_pot_change = max( min( chem_pot_change , 0.1d0 / real(isteps) ), -0.1d0 / real(isteps) )
  end do
  call compute_KSB_dm1_and_trace(nstate,chem_pot,trace_dm1,H_KSB,U_QP,energy_QP,DM1)

  write(stdout, '(1x,a,f15.10,a,i5,a)') 'Optimized chemical potential ',chem_pot,' Ha. in', isteps,' iterations.' 
  write(stdout, '(1x,a,f12.5)')   'Number of electrons ',trace_dm1

end subroutine adjust_chem_pot_ksb

!=========================================================================
end module m_hamiltonian_tools
!=========================================================================
