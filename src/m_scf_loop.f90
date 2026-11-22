!=========================================================================
! This file is part of MOLGW.
! Author: Fabien Bruneval, Mauricio Rodriguez-Mayorga
!
! This module contains
! the main SCF loop for Hartree-Fock or generalized Kohn-Sham
!
!=========================================================================
#include "molgw.h"
module m_scf_loop
  use m_definitions
  use m_timing
  use m_warning
  use m_memory
  use m_linear_algebra
  use m_atoms
  use m_mpi
  use m_scalapack
  use m_basis_set
  use m_inputparam
  use m_scf
  use m_eri_ao_mo
  use m_dft_grid
  use m_spectral_function
  use m_hamiltonian_tools
  use m_hamiltonian_twobodies
  use m_hamiltonian_wrapper
  use m_hamiltonian_periodic
  use m_selfenergy_tools
  use m_linear_response
  use m_restart
  use m_gw_selfenergy_analytic
  use m_gw_selfenergy_srg
  use m_pt_selfenergy
  use m_kerker



  implicit none

contains


!=========================================================================
subroutine scf_loop(is_restart, &
                    basis, &
                    x_matrix, s_matrix, &
                    hamiltonian_kinetic, hamiltonian_nucleus, &
                    occupation, &
                    energy, &
                    hamiltonian_fock, &
                    c_matrix, en_gks, scf_has_converged, temperature_in)

  !=====
  logical, intent(in)                 :: is_restart
  type(basis_set), intent(inout)      :: basis
  real(dp), intent(in), optional      :: temperature_in
  real(dp), intent(in)                :: x_matrix(:, :)
  real(dp), intent(in)                :: s_matrix(:, :)
  real(dp), intent(in)                :: hamiltonian_kinetic(:, :)
  real(dp), intent(in)                :: hamiltonian_nucleus(:, :)
  real(dp), intent(inout)             :: occupation(:, :)
  real(dp), intent(out)               :: energy(:, :)
  real(dp), allocatable, intent(inout) :: hamiltonian_fock(:, :, :)
  real(dp), allocatable, intent(inout) :: c_matrix(:, :, :)
  type(energy_contributions), intent(inout) :: en_gks
  logical, intent(out)                :: scf_has_converged
  !=====
  type(spectral_function) :: wpol
  integer                 :: nstate
  logical                 :: stopfile_found
  integer                 :: file_density_matrix
  integer                 :: ispin, iscf
  type(basis_set)         :: basis_t, basis_p
  real(dp), allocatable   :: projector(:, :)
  real(dp)                :: temperature_
  real(dp), allocatable   :: p_matrix(:, :, :)
  real(dp), allocatable   :: hamiltonian(:, :, :)
  real(dp), allocatable   :: hamiltonian_hartree(:, :)
  real(dp), allocatable   :: hamiltonian_exx(:, :, :)
  real(dp), allocatable   :: hamiltonian_xc(:, :, :)
  real(dp), allocatable   :: hamiltonian_pbealpha(:, :)
  real(dp), allocatable   :: selfenergy_ao(:, :, :)
  integer                 :: istate_srg
  logical                 :: qs_requested, qs_applied, qs_history_reset
  logical                 :: srg_full_nodes
  real(dp)                :: srg_scf_rms
  real(dp), allocatable   :: z_srg(:)
  real(dp), allocatable   :: diag_tmp(:, :)
  real(dp), allocatable   :: x_kerker(:)
  real(dp), allocatable   :: ham_kerker(:, :)
  !=====


  call timer_scf%start()

  nstate = SIZE(x_matrix, DIM=2)
  temperature_ = temperature
  if(present(temperature_in)) temperature_ = temperature_in

  !
  ! Initialize the SCF mixing procedure
  call init_scf(basis%nbf, nstate)

  !
  ! Allocate the main arrays
  call clean_allocate('Total Hamiltonian H', hamiltonian, basis%nbf, basis%nbf, nspin)
  call clean_allocate('Hartree potential Vh', hamiltonian_hartree, basis%nbf, basis%nbf)
  call clean_allocate('Exchange operator Sigx', hamiltonian_exx, basis%nbf, basis%nbf, nspin)
  call clean_allocate('XC operator Vxc', hamiltonian_xc, basis%nbf, basis%nbf, nspin)
  call clean_allocate('Density matrix P', p_matrix, basis%nbf, basis%nbf, nspin)
  hamiltonian_exx(:, :, :) = 0.0_dp


  !
  ! Setup the grids for the quadrature of DFT potential/energy
  if( calc_type%is_dft ) then
    call init_dft_grid(basis, grid_level, dft_xc(1)%needs_gradient, .TRUE., BATCH_SIZE)
  end if

  !
  ! Setup the density matrix: p_matrix
  call setup_density_matrix(c_matrix, occupation, p_matrix)

  !
  ! Add +alpha empirical correction
  if( ABS(pbe_plus_alpha) > 1.0e-6_dp ) then
    call clean_allocate('+alpha potental', hamiltonian_pbealpha, basis%nbf, basis%nbf)
    call setup_pbe_plus_alpha(basis, hamiltonian_pbealpha)
  end if

  !
  ! Start the big scf loop
  !
  qs_requested = calc_type%selfenergy_technique == QS .AND. &
                 ( calc_type%selfenergy_approx == GW .OR. calc_type%selfenergy_approx == COHSEX &
                   .OR. calc_type%selfenergy_approx == GW_SRG .OR. calc_type%selfenergy_approx == PT2 )
  qs_applied = .FALSE.
  qs_history_reset = .FALSE.
  srg_full_nodes   = .FALSE.

  scf_cycles: do iscf=1, nscf
    write(stdout, '(/,1x,a)') '-------------------------------------------'
    write(stdout, '(a,1x,i4,/)') ' *** SCF cycle No:', iscf



    !
    ! Setup kinetic and nucleus contributions (that are independent of the
    ! density matrix and therefore of spin channel)
    !
    en_gks%kinetic  = SUM( hamiltonian_kinetic(:, :) * SUM(p_matrix(:, :, :), DIM=3) )
    do ispin=1, nspin
      hamiltonian(:, :, ispin) = hamiltonian_kinetic(:, :)
    end do

    en_gks%nucleus  = SUM( hamiltonian_nucleus(:, :) * SUM(p_matrix(:, :, :), DIM=3) )
    do ispin=1, nspin
      hamiltonian(:, :, ispin) = hamiltonian(:, :, ispin) + hamiltonian_nucleus(:, :)
    end do


    !
    ! PBE + alpha trick (experimental)
    !
    if( ABS(pbe_plus_alpha) > 1.0e-6_dp ) then
      do ispin=1, nspin
        hamiltonian(:, :, ispin) = hamiltonian(:, :, ispin) + hamiltonian_pbealpha(:, :)
        en_gks%pbe_alpha = SUM( hamiltonian_pbealpha(:, :) * SUM(p_matrix(:, :, :), DIM=3) )
      end do
    end if

    !
    ! Hartree contribution to the Hamiltonian
    !
    if( .NOT. calc_type%is_core ) then
      if( .NOT. pbc_ ) then
        call calculate_hartree(basis, p_matrix, hamiltonian_hartree, eh=en_gks%hartree)
      else
        !
        ! Don't do anything since hartree will be contained in HXC
        !
        hamiltonian_hartree(:, :) = 0.0_dp
      end if
    else
      ! is_core completely neglects the electron-electron interaction. (This is exact for 1 electron.)
      hamiltonian_hartree(:, :) = 0.0_dp
      en_gks%hartree = 0.0_dp
    end if

    do ispin=1, nspin
      hamiltonian(:, :, ispin) = hamiltonian(:, :, ispin) + hamiltonian_hartree(:, :)
    end do

    ! Kerker preconditioning of the Hartree response to the density residual
    if( kerker_k0 > 1.0e-6_dp .AND. .NOT. calc_type%is_core ) then
      if( .NOT. ALLOCATED(ham_kerker) ) allocate(ham_kerker(basis%nbf, basis%nbf))
      call kerker_precondition_hartree(p_matrix, x_kerker, ham_kerker)
    end if


    !
    !  XC part of the Hamiltonian
    !
    hamiltonian_xc(:, :, :) = 0.0_dp
    en_gks%exx_hyb = 0.0_dp

    !
    ! DFT XC potential is added here
    ! hamiltonian_xc is used as a temporary matrix
    if( .NOT. pbc_ ) then
      if( calc_type%is_dft ) then
        call dft_exc_vxc_batch(BATCH_SIZE, basis, occupation, c_matrix, hamiltonian_xc, en_gks%xc)
      end if
    else
      !
      ! With PBC, hamiltonian_xc is actually H+XC hamiltonian
      !
      call setup_hxc_periodic(basis, p_matrix, hamiltonian_xc, en_gks%hartree, en_gks%xc)
    end if

    !
    ! LR Exchange contribution to the Hamiltonian
    ! Use hamiltonian_exx as a temporary matrix (no need to save it for later use)
    if(calc_type%need_exchange_lr) then

      call calculate_exchange_lr(basis, p_matrix, hamiltonian_exx, ex=en_gks%exx_hyb, occupation=occupation, c_matrix=c_matrix)

      ! Rescale with beta_hybrid for range-separated hybrid functionals
      en_gks%exx_hyb = en_gks%exx_hyb * beta_hybrid
      hamiltonian_xc(:, :, :) = hamiltonian_xc(:, :, :) + hamiltonian_exx(:, :, :) * beta_hybrid

    end if

    !
    ! Exchange contribution to the Hamiltonian
    if( calc_type%need_exchange ) then

      call calculate_exchange(basis, p_matrix, hamiltonian_exx, ex=en_gks%exx, occupation=occupation, c_matrix=c_matrix)

      ! Rescale with alpha_hybrid for hybrid functionals
      en_gks%exx_hyb = en_gks%exx_hyb + alpha_hybrid * en_gks%exx
      hamiltonian_xc(:, :, :) = hamiltonian_xc(:, :, :) + hamiltonian_exx(:, :, :) * alpha_hybrid

    end if


    !
    ! QSGW or COHSEX self energy
    !
    if( ( calc_type%selfenergy_approx == GW .OR. calc_type%selfenergy_approx == COHSEX ) &
        .AND. calc_type%selfenergy_technique == QS  &
        .AND. ( iscf > 5 .OR. is_restart ) ) then

      qs_applied = .TRUE.

      call wpol%init(nstate, occupation, 0)
      call wpol%enforce_approximation('RPA')
      call polarizability(basis, occupation, energy, c_matrix, wpol, en_rpa=en_gks%rpa, en_gw=en_gks%gw)

      if( ABS(en_gks%rpa) > 1.e-6_dp) then
        en_gks%total = en_gks%total + en_gks%rpa
        write(stdout, '(/,a,f19.10)') ' RPA Total energy (Ha): ', en_gks%total
      end if

      !
      ! Set the range of states on which to evaluate the self-energy
      call selfenergy_set_state_range(nstate, occupation, range='all')

      allocate(selfenergy_ao(basis%nbf, basis%nbf, nspin))
      call gw_selfenergy_qs(occupation, energy, c_matrix, s_matrix, wpol, selfenergy_ao)

      call dump_out_matrix(.FALSE., '=== Self-energy ===', selfenergy_ao)
      call wpol%destroy()

      hamiltonian_xc(:, :, :) = hamiltonian_xc(:, :, :) + selfenergy_ao(:, :, :)
      deallocate(selfenergy_ao)

    end if

    !
    ! SRG-QSGW self energy
    !
    if( calc_type%selfenergy_approx == GW_SRG .AND. calc_type%selfenergy_technique == QS &
        .AND. ( iscf > 5 .OR. is_restart ) ) then

      qs_applied = .TRUE.

      call selfenergy_set_state_range(nstate, occupation, range='all')
      allocate(selfenergy_ao(basis%nbf, basis%nbf, nspin))

      if( TRIM(srg_method) == 'CONTOUR' ) then
        allocate(z_srg(nstate))
        srg_scf_rms = scf_rms
        if( srg_scf_rms < 0.0_dp ) srg_scf_rms = 1.0e10_dp
        ! No RPA poles are needed
        call gw_selfenergy_srg_contour_qs(occupation, energy, c_matrix, s_matrix, selfenergy_ao, &
                                          en_gks%rpa, en_gks%gw, z_srg, srg_scf_rms, srg_full_nodes)
        en_gks%total = en_gks%total + en_gks%rpa
        write(stdout, '(/,a,f19.10)') ' RPA Total energy (Ha): ', en_gks%total
        write(stdout, '(a,f19.10)') ' Galitskii-Migdal Total energy (Ha): ', en_gks%total - en_gks%rpa + en_gks%gw
        write(stdout, '(a,2f19.10)') ' RPA and Galitskii-Migdal correlation energies (Ha): ', en_gks%rpa, en_gks%gw
        write(stdout, '(/,1x,a)') 'SRG quasiparticle renormalization factors Z'
        do istate_srg=1, nstate
          write(stdout, '(1x,i5,2x,f12.6)') istate_srg, z_srg(istate_srg)
        end do
        deallocate(z_srg)
      else
        call wpol%init(nstate, occupation, 0)
        call wpol%enforce_approximation('RPA')
        call polarizability(basis, occupation, energy, c_matrix, wpol, en_rpa=en_gks%rpa, en_gw=en_gks%gw)

        if( ABS(en_gks%rpa) > 1.e-6_dp) then
          en_gks%total = en_gks%total + en_gks%rpa
          write(stdout, '(/,a,f19.10)') ' RPA Total energy (Ha): ', en_gks%total
        end if

        allocate(z_srg(nstate))
        call gw_selfenergy_srg_qs(occupation, energy, c_matrix, s_matrix, wpol, selfenergy_ao, z_srg)
        call wpol%destroy()
        write(stdout, '(/,1x,a)') 'SRG quasiparticle renormalization factors Z'
        do istate_srg=1, nstate
          write(stdout, '(1x,i5,2x,f12.6)') istate_srg, z_srg(istate_srg)
        end do
        deallocate(z_srg)
      end if

      call dump_out_matrix(.FALSE., '=== Self-energy ===', selfenergy_ao)

      hamiltonian_xc(:, :, :) = hamiltonian_xc(:, :, :) + selfenergy_ao(:, :, :)
      deallocate(selfenergy_ao)

    end if

    !
    ! QSPT2
    !
    if( calc_type%selfenergy_approx == PT2 .AND. calc_type%selfenergy_technique == QS .AND. ( iscf > 5 .OR. is_restart ) ) then

      qs_applied = .TRUE.

      !
      ! Set the range of states on which to evaluate the self-energy
      call selfenergy_set_state_range(nstate, occupation)

      allocate(selfenergy_ao(basis%nbf, basis%nbf, nspin))
      call pt2_selfenergy_qs(basis, occupation, energy, c_matrix, s_matrix, selfenergy_ao, en_gks%mp2)

      write(stdout, '(a,2x,f19.10)') ' MP2 Energy       (Ha):', en_gks%mp2
      write(stdout, *)
      en_gks%total = en_gks%total + en_gks%mp2
      write(stdout, '(a,2x,f19.10)') ' MP2 Total Energy (Ha):', en_gks%total

      call dump_out_matrix(.FALSE., '=== Self-energy ===', selfenergy_ao)

      hamiltonian_xc(:, :, :) = hamiltonian_xc(:, :, :) + selfenergy_ao(:, :, :)
      deallocate(selfenergy_ao)

    end if

    !
    ! Add the XC part of the hamiltonian to the total hamiltonian
    hamiltonian(:, :, :) = hamiltonian(:, :, :) + hamiltonian_xc(:, :, :)


    if( trim(excit_name) /= 'no' .AND. abs(scf_energy_shift) > 1e-6_dp ) then
      !
      ! Add the energy shift to the projectile with the projector onto the projectile basis functions
      call split_basis_set(basis, basis_t, basis_p)
      allocate(projector(basis%nbf, basis%nbf))
      call setup_projectile_projector(s_matrix, basis_t%nbf, projector)

      do ispin=1,nspin
        hamiltonian(:, :, ispin) = hamiltonian(:, :, ispin) + scf_energy_shift * projector(:, :)
      end do
      deallocate(projector)
    end if


    ! All the components of the energy have been calculated at this stage
    ! Sum up to get the total energy
    en_gks%total = en_gks%nuc_nuc + en_gks%kinetic + en_gks%nucleus + en_gks%hartree + en_gks%exx_hyb + en_gks%xc &
                     + en_gks%pbe_alpha

    ! Make sure all the MPI tasks have the exact same Hamiltonian
    ! It helps stabilizing the SCF cycles in parallel
    call world%sum(hamiltonian)
    hamiltonian(:, :, :) = hamiltonian(:, :, :) / REAL(world%nproc, dp)

    !
    ! If requested, the level shifting procedure is triggered:
    ! All the unoccupied states are penalized with an energy =  level_shifting_energy
    if( level_shifting_energy > 1.0e-6_dp ) then
      call level_shifting_up(s_matrix, c_matrix, occupation, level_shifting_energy, hamiltonian)
    end if

    ! DIIS or simple mixing on the hamiltonian
    ! The mixing history built without the QS self-energy is not consistent with it
    if( qs_applied .AND. .NOT. qs_history_reset ) then
      call reset_scf_history()
      qs_history_reset = .TRUE.
    end if
    if( ALLOCATED(x_kerker) ) then
      call hamiltonian_prediction(s_matrix, x_matrix, p_matrix, hamiltonian, en_gks%total, &
                                  x_aux=x_kerker, ham_kerker=ham_kerker)
    else
      call hamiltonian_prediction(s_matrix, x_matrix, p_matrix, hamiltonian, en_gks%total)
    end if


    !
    ! Diagonalize the Hamiltonian H
    ! Generalized eigenvalue problem with overlap matrix S
    ! H \varphi = E S \varphi
    ! save the old eigenvalues
    ! This subroutine works with or without scalapack
    call diagonalize_hamiltonian_scalapack(hamiltonian, x_matrix, energy, c_matrix)

    !
    ! When level_shifting is used, the unoccupied state energies have to be brought
    ! back to their original value,
    ! So that the "physical" energies are written down
    if( level_shifting_energy > 1.0e-6_dp ) then
      call level_shifting_down(s_matrix, c_matrix, occupation, level_shifting_energy, energy, hamiltonian)
    end if

    call dump_out_energy('=== Energies ===', occupation, energy)

    call output_homolumo('gKS', occupation, energy, 1, nstate)


    !
    ! Output the total energy and its components
    write(stdout, *)
    write(stdout, '(a25,1x,f19.10)') 'Nucleus-Nucleus (Ha):', en_gks%nuc_nuc
    write(stdout, '(a25,1x,f19.10)') 'Kinetic Energy  (Ha):', en_gks%kinetic
    write(stdout, '(a25,1x,f19.10)') 'Nucleus Energy  (Ha):', en_gks%nucleus
    write(stdout, '(a25,1x,f19.10)') 'Hartree Energy  (Ha):', en_gks%hartree
    if(calc_type%need_exchange) then
      write(stdout, '(a25,1x,f19.10)') 'Exchange Energy (Ha):', en_gks%exx_hyb
    end if
    if( calc_type%is_dft ) then
      write(stdout, '(a25,1x,f19.10)') 'XC Energy       (Ha):', en_gks%xc
    end if
    if( ABS(en_gks%pbe_alpha) > 1.0e-8_dp )  then
      write(stdout, '(a25,1x,f19.10)') '+ alpha correction (Ha):', en_gks%pbe_alpha
    end if
    write(stdout, '(/,a25,1x,f19.10,/)') 'Total Energy    (Ha):', en_gks%total


    ! If fractional occupancies are allowed, then recalculate the occupations
    if( temperature_ > 1.0e-8_dp ) then
      call set_occupation(temperature_, electrons, magnetization, energy, occupation)
    end if

    !
    ! Setup the new density matrix: p_matrix
    ! Save the old one for the convergence criterium
    call setup_density_matrix(c_matrix, occupation, p_matrix)


    !
    ! p_matrix preconditioning to damp out charge oscillations
    !
    if( density_matrix_damping > 1.0e-6_dp ) call density_matrix_preconditioning(p_matrix)


    scf_has_converged = check_converged(p_matrix)
    if( scf_has_converged .AND. qs_requested .AND. .NOT. qs_applied ) then
      write(stdout, '(1x,a,/)') 'The QS self-energy has not been applied yet: the SCF continues'
      scf_has_converged = .FALSE.
    end if
    inquire(file='STOP', exist=stopfile_found)

    if( scf_has_converged .OR. stopfile_found ) exit

    !
    ! Write down a "small" RESTART file at each step
    ! Self-consistent methods that need empty states keep all the states
    if( print_restart_ ) then
      if( qs_requested ) then
        call write_restart(SCF_RESTART, 'RESTART', basis, occupation, c_matrix, energy)
      else
        call write_restart(SMALL_RESTART, 'RESTART', basis, occupation, c_matrix, energy)
      end if
    end if


    !
    ! end of the big SCF loop
  end do scf_cycles


  write(stdout, '(/,1x,a)') '=================================================='
  write(stdout, '(1x,a)') 'The SCF loop ends here'
  write(stdout, '(1x,a)') '=================================================='

  !
  ! Cleanly deallocate the integral grid information
  ! and the scf mixing information
  !
  call destroy_scf()
  if( calc_type%is_dft ) call destroy_dft_grid()


  if( print_hartree_ ) then
    call print_hartee_expectation(basis, p_matrix, c_matrix, occupation, hamiltonian_hartree, hamiltonian_exx)
    call print_expectations(basis, c_matrix, hamiltonian_kinetic)
  end if

  if( print_density_matrix_ .AND. is_iomaster ) then
    write(stdout, '(1x,a)') 'Write DENSITY_MATRIX_GKS file'
    open(newunit=file_density_matrix, file='DENSITY_MATRIX_GKS', form='unformatted', action='write')
    do ispin=1, nspin
      write(file_density_matrix) p_matrix(:, :, ispin)
    end do
    close(file_density_matrix)
  end if

  !
  ! Form the final Fock matrix and store it only if needed
  !
  if( scf_has_converged  .AND. (.NOT. pbc_) &
   .AND. ( print_bigrestart_  &
          .OR. TRIM(pt_density_matrix) /= 'NO'   &
          .OR. calc_type%selfenergy_approx > 0  &
          .OR. calc_type%is_scgw )  ) then
    call get_fock_operator(basis, p_matrix, c_matrix, occupation, en_gks, &
                          hamiltonian, hamiltonian_xc, hamiltonian_exx, hamiltonian_fock)
  end if

  !
  ! Cleanly deallocate the arrays
  !
  call clean_deallocate('Density matrix P', p_matrix)
  call clean_deallocate('Total Hamiltonian H', hamiltonian)
  call clean_deallocate('Hartree potential Vh', hamiltonian_hartree)
  call clean_deallocate('Exchange operator Sigx', hamiltonian_exx)
  call clean_deallocate('XC operator Vxc', hamiltonian_xc)

  if( ALLOCATED(hamiltonian_pbealpha)) then
    allocate(diag_tmp(nstate, nspin))
    call h_ao_to_mo_diag(c_matrix, hamiltonian_pbealpha, diag_tmp)
    call dump_out_energy('=== + alpha shift ===', occupation, diag_tmp)
    deallocate(diag_tmp)

    call clean_deallocate('+alpha potential', hamiltonian_pbealpha)
  end if


  write(stdout, '(/,/,a25,1x,f19.10,/)') 'SCF Total Energy (Ha):', en_gks%total

  if( ABS(en_gks%exx) > 1.0e-10) then
    write(stdout, '(a25,1x,f19.10)')       '      EXX Energy (Ha):', en_gks%exx
    en_gks%totalexx = en_gks%nuc_nuc + en_gks%kinetic + en_gks%nucleus + en_gks%hartree + en_gks%exx
    write(stdout, '(a25,1x,f19.10)')       'Total EXX Energy (Ha):', en_gks%totalexx
  end if

  if( print_yaml_ .AND. is_iomaster ) then
    call print_scf_loop_yaml(scf_has_converged, iscf, scf_rms)
    call print_energy_yaml('scf energy', en_gks)
    call dump_out_energy_yaml('gks energies', energy)
  end if

  call timer_scf%stop()

end subroutine scf_loop


!=========================================================================
subroutine scf_loop_cmplx(is_restart, &
                    basis, &
                    x_matrix, s_matrix, &
                    hamiltonian_kinetic, hamiltonian_nucleus, &
                    occupation, &
                    energy, &
                    c_matrix, c_matrix_cmplx, en_gks, scf_has_converged)

  !=====
  logical, intent(in)                 :: is_restart
  type(basis_set), intent(inout)      :: basis
  real(dp), intent(in)                :: x_matrix(:, :)
  real(dp), intent(in)                :: s_matrix(:, :)
  real(dp), intent(in)                :: hamiltonian_kinetic(:, :)
  real(dp), intent(in)                :: hamiltonian_nucleus(:, :)
  real(dp), intent(inout)             :: occupation(:, :)
  real(dp), intent(out)               :: energy(:, :)
  real(dp), allocatable, intent(inout) :: c_matrix(:, :, :)
  complex(dp), allocatable, intent(inout) :: c_matrix_cmplx(:, :, :)
  type(energy_contributions), intent(inout) :: en_gks
  logical, intent(out)                :: scf_has_converged
  !=====
  integer                 :: nstate
  logical                 :: stopfile_found
  integer                 :: ispin, iscf, jbf, istate
  real(dp)                :: rms
  real(dp), allocatable   :: s_eigval(:)
  real(dp), allocatable   :: inv_x_matrix(:, :)
  real(dp), allocatable   :: matrix_tmp(:, :), matrix_tmp2(:, :)
  real(dp), allocatable   :: p_matrix_real(:, :)
  complex(dp), allocatable :: hsmall_cmplx(:, :), csmall_cmplx(:, :)
  complex(dp), allocatable :: hamiltonian_cmplx(:, :, :)
  complex(dp), allocatable :: p_matrix_cmplx(:, :, :), p_matrix_cmplx_old(:, :, :)
  complex(dp), allocatable :: ham_hist(:, :, :, :)
  !=====


  call timer_scf%start()

  rms = 1000.0
  nstate = SIZE(x_matrix, DIM=2)
  
  !
  ! Allocate the main arrays
  call clean_allocate('Total Hamiltonian H', hamiltonian_cmplx, basis%nbf, basis%nbf, nspin)
  call clean_allocate('H in orthogonalized basis', hsmall_cmplx, nstate, nstate)
  call clean_allocate('H eigenvectors', csmall_cmplx, nstate, nstate)
  call clean_allocate('Density matrix P', p_matrix_cmplx, basis%nbf, basis%nbf, nspin)
  call clean_allocate('Density matrix P(old)', p_matrix_cmplx_old, basis%nbf, basis%nbf, nspin)
  call clean_allocate('Hamiltonian history', ham_hist, basis%nbf, basis%nbf, nspin, 2)
  ham_hist=COMPLEX_ZERO 

  !
  ! Setup the grids for the quadrature of DFT potential/energy
  if( calc_type%is_dft ) then
    call init_dft_grid(basis, grid_level, dft_xc(1)%needs_gradient, .TRUE., BATCH_SIZE)
  end if

  !
  ! Setup the density matrix: p_matrix
  call setup_density_matrix_cmplx(c_matrix_cmplx, occupation, p_matrix_cmplx)


  !
  ! Start the big scf loop
  !
  do iscf=1, nscf
    write(stdout, '(/,1x,a)') '-------------------------------------------'
    write(stdout, '(a,1x,i4,/)') ' *** SCF cycle No:', iscf


    en_gks%kinetic = REAL( SUM( hamiltonian_kinetic(:, :) * SUM(p_matrix_cmplx(:, :, :), DIM=3) ), dp)
    en_gks%nucleus = REAL( SUM( hamiltonian_nucleus(:, :) * SUM(p_matrix_cmplx(:, :, :), DIM=3) ), dp)
    hamiltonian_cmplx=COMPLEX_ZERO

    !--Hamiltonian - Hartree Exchange Correlation---
    call calculate_hamiltonian_hxc_ri_cmplx(basis,                    &
                                            occupation,               &
                                            c_matrix_cmplx,           &
                                            p_matrix_cmplx,           &
                                            hamiltonian_cmplx, en_gks)

    !
    ! Setup kinetic and nucleus contributions (that are independent of the
    ! density matrix and therefore of spin channel)
    !
    do ispin=1, nspin
      hamiltonian_cmplx(:, :, ispin) = hamiltonian_cmplx(:, :, ispin)     &
                      + hamiltonian_kinetic(:, :) + hamiltonian_nucleus(:, :)
    end do

    !! Sum up to get the total energy
    en_gks%total = en_gks%nuc_nuc + en_gks%kinetic + en_gks%nucleus + en_gks%hartree + en_gks%exx_hyb + en_gks%xc

    ! Make sure all the MPI tasks have the exact same Hamiltonian
    ! It helps stabilizing the SCF cycles in parallel
    call world%sum(hamiltonian_cmplx)
    hamiltonian_cmplx(:, :, :) = hamiltonian_cmplx(:, :, :) / REAL(world%nproc, dp)

    !
    ! Simple mixing on the hamiltonian
    ! the newest is 1
    ! the oldest is 2
    if( iscf > 1) then
      ham_hist(:, :, :, 2)=ham_hist(:, :, :, 1)
    end if
    ham_hist(:, :, :, 1)=hamiltonian_cmplx(:, :, :)
    if( iscf > 1) then
      write(stdout, '(/,1x,a,f8.4)') 'Simple mixing with parameter:', alpha_mixing
      hamiltonian_cmplx(:, :, :) = alpha_mixing * ham_hist(:, :, :, 1) + (1.0_dp - alpha_mixing) * ham_hist(:, :, :, 2)
    end if

    !
    ! H \varphi = S \varphi E
    ! Diagonalize the Hamiltonian S^-1/2 H S^-1/2
    do ispin=1, nspin

      !
      ! H' = X**T * H * X
      ! TODO: slow coding. Use BLAS-level 3 in the future
      hsmall_cmplx(:, :) = MATMUL(TRANSPOSE(x_matrix), MATMUL(hamiltonian_cmplx(:, :, ispin), x_matrix))

      !
      ! H' * C' = C' * E
      call diagonalize(' ', hsmall_cmplx, energy(:, ispin), csmall_cmplx)

      !
      ! C = X * C'
      c_matrix_cmplx(:, :, ispin) = MATMUL(x_matrix, csmall_cmplx)
    end do

    call dump_out_energy('=== Energies ===', occupation, energy)

    call output_homolumo('gKS', occupation, energy, 1, nstate)


    !
    ! Output the total energy and its components
    write(stdout, *)
    write(stdout, '(a25,1x,f19.10)') 'Nucleus-Nucleus (Ha):', en_gks%nuc_nuc
    write(stdout, '(a25,1x,f19.10)') 'Kinetic Energy  (Ha):', en_gks%kinetic
    write(stdout, '(a25,1x,f19.10)') 'Nucleus Energy  (Ha):', en_gks%nucleus
    write(stdout, '(a25,1x,f19.10)') 'Hartree Energy  (Ha):', en_gks%hartree
    if(calc_type%need_exchange .OR. calc_type%need_exchange_lr) then
      write(stdout, '(a25,1x,f19.10)') 'Exchange Energy (Ha):', en_gks%exx_hyb
    end if
    if( calc_type%is_dft ) then
      write(stdout, '(a25,1x,f19.10)') 'XC Energy       (Ha):', en_gks%xc
    end if
    write(stdout, '(/,a25,1x,f19.10,/)') 'Total Energy    (Ha):', en_gks%total


    !
    ! Setup the new density matrix: p_matrix
    ! Save the old one for the convergence criterium
    call setup_density_matrix_cmplx(c_matrix_cmplx, occupation, p_matrix_cmplx)


 ! SCF convergence check
    if( iscf > 1) then
      rms = NORM2( real(p_matrix_cmplx(:, :, :)) - real(p_matrix_cmplx_old(:, :, :)) ) * SQRT( REAL(nspin, dp) ) &
          + NORM2( aimag(p_matrix_cmplx(:, :, :)) - aimag(p_matrix_cmplx_old(:, :, :)) ) * SQRT( REAL(nspin, dp) )
      p_matrix_cmplx_old(:, :, :)=p_matrix_cmplx(:, :, :)
      write(stdout, '(1x,a,es12.5)') 'Convergence criterium on the density matrix: ', rms
    else
      p_matrix_cmplx_old(:, :, :)=p_matrix_cmplx(:, :, :)
    end if

    if( rms < tolscf ) then
      scf_has_converged = .TRUE.
      write(stdout, *) ' ===> convergence has been reached'
      write(stdout, *)
    else
      scf_has_converged = .FALSE.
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

    inquire(file='STOP', exist=stopfile_found)

    ! This typically stops too early. We have to use tolscf<0 !
    if( scf_has_converged .OR. stopfile_found ) exit

    !
    ! end of the big SCF loop
  end do


  write(stdout, '(/,1x,a)') '=================================================='
  write(stdout, '(1x,a)') 'The SCF loop ends here'
  write(stdout, '(1x,a)') '=================================================='


  !
  ! Store the natural orbital basis representation of the density matrix in c_matrix
  ! and the occupation numbers in occupation(:, 1) \in [0:2]
  call clean_allocate('Density matrix P real', p_matrix_real, basis%nbf, basis%nbf)
  if(nspin == 2) then
   p_matrix_real(:, :) = REAL(p_matrix_cmplx(:, :, 1) + p_matrix_cmplx(:, :, 2))
  else
   p_matrix_real(:, :) = REAL(p_matrix_cmplx(:, :, 1))
  end if

  allocate(s_eigval(basis%nbf), matrix_tmp(basis%nbf, basis%nbf))
  matrix_tmp(:, :) = s_matrix(:, :)
  ! Diagonalization with or without SCALAPACK
  !! S = U*s*U^H
  call diagonalize_scalapack(scf_diago_flavor, scalapack_block_min, matrix_tmp, s_eigval)
  nstate = COUNT( s_eigval(:) > min_overlap )
  call clean_allocate('Overlap INV_X * INV_X**H = S', inv_x_matrix, basis%nbf, nstate)
  inv_x_matrix=0.0_dp
  write(stdout, '(/,a)')       ' Filtering basis functions that induce overcompleteness'
  write(stdout, '(a,es9.2)')   '   Lowest S eigenvalue is           ', MINVAL( s_eigval(:) )
  write(stdout, '(a,es9.2)')   '   Tolerance on overlap eigenvalues ', min_overlap
  write(stdout, '(a,i5,a,i5)') '   Retaining ', nstate, ' among ', basis%nbf
  !! INV_X = U*s^(1/2)
  istate = 0
  do jbf=1, basis%nbf
    if( s_eigval(jbf) > min_overlap ) then
      istate = istate + 1
      inv_x_matrix(:, istate) = matrix_tmp(:, jbf) * SQRT( s_eigval(jbf) )
    end if
  end do
  !  diag[ S^1/2 P S^1/2 ] -> V
  deallocate(matrix_tmp)
  allocate(matrix_tmp(nstate, nstate), matrix_tmp2(nstate, nstate))
  matrix_tmp2 = 0.0_dp;
  matrix_tmp = MATMUL(TRANSPOSE(inv_x_matrix), MATMUL(p_matrix_real, inv_x_matrix))
  call diagonalize(' ', matrix_tmp, occupation(:, 1), matrix_tmp2)
  !  C = S^-1/2 V
  c_matrix(:, :, 1) = MATMUL(x_matrix, matrix_tmp2)
  deallocate(matrix_tmp, matrix_tmp2, s_eigval)
  if(nspin == 2) then
   occupation(:, 2) = 0.0_dp
   c_matrix(:, :, 2) = 0.0_dp
  end if

  !
  ! Cleanly deallocate the integral grid information
  !
  if( calc_type%is_dft ) call destroy_dft_grid()


  !
  ! Cleanly deallocate the arrays
  !
  call clean_deallocate('Overlap INV_X * INV_X**H = S', inv_x_matrix)
  call clean_deallocate('Density matrix P real', p_matrix_real)
  call clean_deallocate('Density matrix P', p_matrix_cmplx)
  call clean_deallocate('Density matrix P(old)', p_matrix_cmplx_old)
  call clean_deallocate('Total Hamiltonian H', hamiltonian_cmplx)
  call clean_deallocate('H in orthogonalized basis', hsmall_cmplx)
  call clean_deallocate('H eigenvectors', csmall_cmplx)
  call clean_deallocate('Hamiltonian history', ham_hist)

  write(stdout, '(/,/,a25,1x,f19.10,/)') 'SCF Total Energy (Ha):', en_gks%total

  if( print_yaml_ .AND. is_iomaster ) then
    call print_scf_loop_yaml(scf_has_converged, iscf, rms)
    call print_energy_yaml('scf energy', en_gks)
    call dump_out_energy_yaml('gks energies', energy)
  end if

  call timer_scf%stop()

end subroutine scf_loop_cmplx

!=========================================================================
subroutine scf_loop_x2c(basis, &
                    x_matrix, x_matrix_real, &
                    s_matrix, s_matrix_real, &
                    hamiltonian_hcore, &
                    occupation, &
                    energy, &
                    c_matrix_rel, c_matrix, en_gks, scf_has_converged)

  !=====
  type(basis_set), intent(inout)         :: basis
  real(dp), intent(inout)                :: x_matrix_real(:, :)
  real(dp), intent(inout)                :: s_matrix_real(:, :)
  real(dp), intent(inout)                :: occupation(:, :)
  real(dp), intent(out)                  :: energy(:, :)
  real(dp), intent(inout)                :: c_matrix(:, :, :)
  complex(dp), intent(in)                :: x_matrix(:, :)
  complex(dp), intent(in)                :: s_matrix(:, :)
  complex(dp), intent(in)                :: hamiltonian_hcore(:, :)
  complex(dp), allocatable, intent(inout) :: c_matrix_rel(:, :)
  type(energy_contributions), intent(inout) :: en_gks
  logical, intent(out)                   :: scf_has_converged
  !=====
  integer                 :: nstate, nstate_orth
  logical                 :: is_x2c, stopfile_found
  integer                 :: iscf, istate, jstate, jbf, nelectrons
  real(dp)                :: rms
  real(dp), allocatable    :: s_eigval(:)
  real(dp), allocatable    :: energy_vec(:)
  real(dp), allocatable    :: inv_x_matrix(:, :), matrix_tmp(:, :), v_nat(:, :)
  real(dp), allocatable    :: p_matrix_real(:, :)
  complex(dp), allocatable :: occ_matrix_rel(:, :)
  complex(dp), allocatable :: hamiltonian_x2c(:, :), hamiltonian_ortho(:, :), c_matrix_ortho(:, :)
  complex(dp), allocatable :: p_matrix_rel(:, :), p_matrix_rel_old(:, :)  
  complex(dp), allocatable :: hamiltonian_Vhxc(:, :, :)
  complex(dp), allocatable :: hamiltonian_Vhxc2(:, :, :)
  complex(dp), allocatable :: c_matrix_LaorLb(:, :, :)
  complex(dp), allocatable :: p_matrix_LaorLb(:, :, :)
  complex(dp), allocatable :: ham_hist(:, :, :)
  !=====


  call timer_scf%start()

  is_x2c = .TRUE.
  rms = 1000.0
  nstate = 2 * basis%nbf              ! AO^L spin-orbitals
  nstate_orth = SIZE(x_matrix, DIM=2) ! canonical (linearly independent) spin-orbitals, nstate_orth <= nstate
  nelectrons = NINT(SUM(occupation(:, 1)) + SUM(occupation(:, 2)))
  if(nelectrons > nstate_orth/2) call die("In X2C the number of electrons cannot be > the num. of canonical large functions")
  occupation = 0.0_dp
  occupation(1:nelectrons, 1) = 1.0_dp
  occupation(1:nelectrons, 2) = 1.0_dp
  allocate(occ_matrix_rel(nstate_orth, nstate_orth))
  occ_matrix_rel=COMPLEX_ZERO
  do istate=1, nelectrons
    occ_matrix_rel(istate, istate) = 1.0_dp
  end do

  !
  ! Allocate the main arrays
  call clean_allocate('Total Hamiltonian H', hamiltonian_x2c, nstate, nstate)
  call clean_allocate('Hxc operator VHxc', hamiltonian_Vhxc, basis%nbf, basis%nbf, nspin)
  if(calc_type%need_exchange .OR. calc_type%need_exchange_lr) then
    call clean_allocate('Hxc operator VHxc2', hamiltonian_Vhxc2, basis%nbf, basis%nbf, nspin)
  end if
  call clean_allocate('Coefs. La or Lb C', c_matrix_LaorLb, basis%nbf, nstate_orth/2, nspin)
  call clean_allocate('Density matrix P_LaLb', p_matrix_LaorLb, basis%nbf, basis%nbf, nspin)
  call clean_allocate('Density matrix P', p_matrix_rel, nstate, nstate)
  call clean_allocate('Density matrix P(old)', p_matrix_rel_old, nstate, nstate)
  call clean_allocate('Hamiltonian history', ham_hist, nstate, nstate, 2)
  call clean_allocate('Total Hamiltonian H orthonormal', hamiltonian_ortho, nstate_orth, nstate_orth)
  call clean_allocate('C matrix orthonormal', c_matrix_ortho, nstate_orth, nstate_orth)
  call clean_allocate('State energies', energy_vec, nstate_orth)
  ham_hist=COMPLEX_ZERO 

  !
  ! Setup the grids for the quadrature of DFT potential/energy
  if( calc_type%is_dft ) then
    call init_dft_grid(basis, grid_level, dft_xc(1)%needs_gradient, .TRUE., BATCH_SIZE)
  end if

  !
  ! Setup the density matrices p_matrix_rel and p_matrix_LaorLb
  c_matrix_LaorLb=COMPLEX_ZERO
  do istate=1, basis%nbf
    do jstate=1, nelectrons
      c_matrix_LaorLb(istate, jstate, 1)=c_matrix_rel(2*istate-1, jstate) ! L alpha coef. in spin channel 1
      c_matrix_LaorLb(istate, jstate, 2)=c_matrix_rel(2*istate  , jstate) ! L beta  coef. in spin channel 2
    end do
  end do
  p_matrix_rel=matmul(c_matrix_rel, matmul(occ_matrix_rel, transpose(conjg(c_matrix_rel))))
  call setup_density_matrix_cmplx(c_matrix_LaorLb, occupation, p_matrix_LaorLb)


  !
  ! Start the big scf loop
  !
  do iscf=1, nscf
    write(stdout, '(/,1x,a)') '-------------------------------------------'
    write(stdout, '(a,1x,i4,/)') ' *** SCF cycle No:', iscf

    hamiltonian_x2c=COMPLEX_ZERO
    ham_hist(:, :, 2)=COMPLEX_ZERO 
    en_gks%exx_hyb=0.0_dp
    en_gks%kin_nuc=REAL(SUM(hamiltonian_hcore(:, :)*CONJG(p_matrix_rel(:, :))), dp)

    !--Hamiltonian - Hartree ---
    hamiltonian_Vhxc=COMPLEX_ZERO
    call calculate_hamiltonian_hartree_x2c(basis,                   &
                                           occupation,              &
                                           p_matrix_LaorLb,         &
                                           hamiltonian_Vhxc, en_gks)
    do istate=1, nstate/2
      do jstate=1, nstate/2
         hamiltonian_x2c(2*istate-1, 2*jstate-1) = hamiltonian_Vhxc(istate, jstate, 1) ! La spin channel unbar
         hamiltonian_x2c(2*istate  , 2*jstate  ) = hamiltonian_Vhxc(istate, jstate, 2) ! Lb spin channel   bar
      end do
    end do
    hamiltonian_x2c = hamiltonian_x2c + hamiltonian_hcore

    !--Hamiltonian - Exchange Correlation DFT ---
    if( calc_type%is_dft ) then
      hamiltonian_Vhxc=COMPLEX_ZERO
      call calculate_hamiltonian_xc_x2c(basis,                   &
                                        occupation,              &
                                        c_matrix_LaorLb,         &
                                        hamiltonian_Vhxc, en_gks)
      do istate=1, nstate/2
        do jstate=1, nstate/2
           hamiltonian_x2c(2*istate-1, 2*jstate-1)=hamiltonian_x2c(2*istate-1, 2*jstate-1) + hamiltonian_Vhxc(istate, jstate, 1) 
           hamiltonian_x2c(2*istate  , 2*jstate  )=hamiltonian_x2c(2*istate  , 2*jstate  ) + hamiltonian_Vhxc(istate, jstate, 1) 
        end do
      end do
    end if

    !
    ! LR Exchange + Time-rev. LR Exchange ---
    if(calc_type%need_exchange_lr) then
      hamiltonian_Vhxc=COMPLEX_ZERO
      hamiltonian_Vhxc2=COMPLEX_ZERO
      call setup_lr_exchange_ri_x2c_1(occupation, c_matrix_LaorLb, hamiltonian_Vhxc )
      call setup_lr_exchange_ri_x2c_2(occupation, c_matrix_LaorLb, hamiltonian_Vhxc2)
      do istate=1, nstate/2
        do jstate=1, nstate/2
           ham_hist(2*istate-1, 2*jstate-1, 2)=hamiltonian_Vhxc(istate, jstate, 1) ! < La tensor_product ( La |erf(wr)| La ) tensor_product La >
           ham_hist(2*istate  , 2*jstate  , 2)=hamiltonian_Vhxc(istate, jstate, 2) ! < Lb tensor_product ( Lb |erf(wr)| Lb ) tensor_product Lb >
           ham_hist(2*istate-1, 2*jstate  , 2)=hamiltonian_Vhxc2(istate, jstate, 1) ! < La tensor_product ( Lb |erf(wr)| La ) tensor_product Lb >
           ham_hist(2*istate  , 2*jstate-1, 2)=hamiltonian_Vhxc2(istate, jstate, 2) ! < Lb tensor_product ( La |erf(wr)| Lb ) tensor_product La >
        end do
      end do
      en_gks%exx_hyb = 0.5_dp * beta_hybrid * REAL( SUM(ham_hist(:, :, 2) * CONJG(p_matrix_rel(:, :))), dp )
      hamiltonian_x2c(:, :) = hamiltonian_x2c(:, :) + beta_hybrid * ham_hist(:, :, 2)
      ham_hist(:, :, 2) = COMPLEX_ZERO
    end if

    !--Hamiltonian - Exact Exchange + Time-rev. Exchange ---
    if(calc_type%need_exchange) then
      hamiltonian_Vhxc = COMPLEX_ZERO
      hamiltonian_Vhxc2 = COMPLEX_ZERO
      call setup_exchange_ri_x2c_1(occupation, c_matrix_LaorLb, hamiltonian_Vhxc )
      call setup_exchange_ri_x2c_2(occupation, c_matrix_LaorLb, hamiltonian_Vhxc2)
      do istate=1, nstate/2
        do jstate=1, nstate/2
           ham_hist(2*istate-1, 2*jstate-1, 2)=hamiltonian_Vhxc(istate, jstate, 1) ! < La tensor_product ( La | La ) tensor_product La >
           ham_hist(2*istate  , 2*jstate  , 2)=hamiltonian_Vhxc(istate, jstate, 2) ! < Lb tensor_product ( Lb | Lb ) tensor_product Lb >
           ham_hist(2*istate-1, 2*jstate  , 2)=hamiltonian_Vhxc2(istate, jstate, 1) ! < La tensor_product ( Lb | La ) tensor_product Lb >
           ham_hist(2*istate  , 2*jstate-1, 2)=hamiltonian_Vhxc2(istate, jstate, 2) ! < Lb tensor_product ( La | Lb ) tensor_product La >
        end do
      end do
      en_gks%exx_hyb = en_gks%exx_hyb + 0.5_dp * alpha_hybrid * REAL(SUM(ham_hist(:, :, 2)*CONJG(p_matrix_rel(:, :))), dp)
      hamiltonian_x2c(:, :) = hamiltonian_x2c(:, :) + alpha_hybrid * ham_hist(:, :, 2)
    end if

    !! Sum up to get the total energy
    en_gks%total = en_gks%nuc_nuc + en_gks%kin_nuc + en_gks%hartree + en_gks%exx_hyb + en_gks%xc

    ! Make sure all the MPI tasks have the exact same Hamiltonian
    ! It helps stabilizing the SCF cycles in parallel
    call world%sum(hamiltonian_x2c)
    hamiltonian_x2c(:, :) = hamiltonian_x2c(:, :) / REAL(world%nproc, dp)

    !
    ! Simple mixing on the hamiltonian
    ! the newest is 1
    ! the oldest is 2
    if( iscf > 1) then
      ham_hist(:, :, 2)=ham_hist(:, :, 1)
    end if
    ham_hist(:, :, 1)=hamiltonian_x2c(:, :)
    if( iscf > 1) then
      write(stdout, '(/,1x,a,f8.4)') 'Simple mixing with parameter:', alpha_mixing
      hamiltonian_x2c(:, :) = alpha_mixing * ham_hist(:, :, 1) + (1.0_dp - alpha_mixing) * ham_hist(:, :, 2)
    end if

    !
    ! H' = X**T * H * X
    ! TODO: slow coding. Use BLAS-level 3 in the future
    hamiltonian_ortho = MATMUL(TRANSPOSE(CONJG(x_matrix)), MATMUL(hamiltonian_x2c, x_matrix))

    !
    ! H' * C' = C' * E
    call diagonalize(' ', hamiltonian_ortho, energy_vec, c_matrix_ortho)
    do istate=1, nstate_orth/2
      energy(istate, 1)=energy_vec(2*istate-1)
      energy(istate, 2)=energy_vec(2*istate)
    end do

    !
    ! C = X * C'
    c_matrix_rel=MATMUL(x_matrix, c_matrix_ortho)

    occupation=0.0_dp
    occupation(1:nelectrons/2, 1)=1.0_dp
    occupation(1:nelectrons/2, 2)=1.0_dp
    call dump_out_energy('=== Energies ===', occupation, energy, is_x2c=is_x2c)

    call output_homolumo('gKS', occupation, energy, 1, nstate_orth/2)
    occupation=0.0_dp
    occupation(1:nelectrons, 1)=1.0_dp
    occupation(1:nelectrons, 2)=1.0_dp

    !
    ! Output the total energy and its components
    write(stdout, *)
    write(stdout, '(a25,1x,f19.10)') 'Nucleus-Nucleus (Ha):', en_gks%nuc_nuc
    write(stdout, '(a25,1x,f19.10)') 'Hcore Energy    (Ha):', en_gks%kin_nuc
    write(stdout, '(a25,1x,f19.10)') 'Hartree Energy  (Ha):', en_gks%hartree
    if(calc_type%need_exchange .OR. calc_type%need_exchange_lr) then
      write(stdout, '(a25,1x,f19.10)') 'Exchange Energy (Ha):', en_gks%exx_hyb
    end if
    if(calc_type%is_dft) then
      write(stdout, '(a25,1x,f19.10)') 'XC Energy       (Ha):', en_gks%xc
    end if
    write(stdout, '(/,a25,1x,f19.10,/)') 'Total Energy    (Ha):', en_gks%total

    !
    ! Setup the new density matrix: p_matrix_rel
    ! Save the old one for the convergence criterium
    c_matrix_LaorLb=COMPLEX_ZERO
    do istate=1, basis%nbf
      do jstate=1, nelectrons
        c_matrix_LaorLb(istate, jstate, 1)=c_matrix_rel(2*istate-1, jstate) ! L alpha coef. in spin channel 1
        c_matrix_LaorLb(istate, jstate, 2)=c_matrix_rel(2*istate  , jstate) ! L beta  coef. in spin channel 2
      end do
    end do
    p_matrix_rel=matmul(c_matrix_rel, matmul(occ_matrix_rel, transpose(conjg(c_matrix_rel))))
    call setup_density_matrix_cmplx(c_matrix_LaorLb, occupation, p_matrix_LaorLb)


 ! SCF convergence check
    if( iscf > 1) then
      rms = NORM2( real(p_matrix_rel(:, :))  - real(p_matrix_rel_old(:, :)) )  * SQRT( REAL(nspin, dp) ) &
          + NORM2( aimag(p_matrix_rel(:, :)) - aimag(p_matrix_rel_old(:, :)) ) * SQRT( REAL(nspin, dp) )
      p_matrix_rel_old(:, :)=p_matrix_rel(:, :)
      write(stdout, '(1x,a,es12.5)') 'Convergence criterium on the density matrix: ', rms
    else
      p_matrix_rel_old(:, :)=p_matrix_rel(:, :)
    end if

    if( rms < tolscf ) then
      scf_has_converged = .TRUE.
      write(stdout, *) ' ===> convergence has been reached'
      write(stdout, *)
    else
      scf_has_converged = .FALSE.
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

    inquire(file='STOP', exist=stopfile_found)

    ! This typically stops too early. We have to use tolscf<0 !
    if( scf_has_converged .OR. stopfile_found ) exit

    !
    ! end of the big SCF loop
  end do

  !
  ! Store the natural orbital basis representation of the density matrix in c_matrix
  ! and the occupation numbers in occupation(:, 1) \in [0:2]
  call clean_allocate('Density matrix P real', p_matrix_real, basis%nbf, basis%nbf)
  c_matrix(:, :, :) = 0.0_dp;
  p_matrix_real(:, :) = 0.0_dp
  occupation(:, :) = 0.0_dp
  !do istate=1, nstate/2
  !  do jstate=1, nstate/2
  !     p_matrix_real(istate, jstate)=real(p_matrix_rel(2*istate-1, 2*jstate-1) + p_matrix_rel(2*istate, 2*jstate))
  !  end do
  !end do
  !p_matrix_real=0.5_dp*(p_matrix_real + transpose(p_matrix_real))
  p_matrix_real(:, :)=real(p_matrix_LaorLb(:, :, 1) + p_matrix_LaorLb(:, :, 2))
  allocate(s_eigval(basis%nbf), matrix_tmp(basis%nbf, basis%nbf))     
  matrix_tmp(:, :) = s_matrix_real(:, :)
  ! Diagonalization with or without SCALAPACK
  !! S = U*s*U^H
  call diagonalize_scalapack(scf_diago_flavor, scalapack_block_min, matrix_tmp, s_eigval)
  nstate = COUNT( s_eigval(:) > min_overlap )
  call clean_allocate('Overlap INV_X * INV_X**H = S', inv_x_matrix, basis%nbf, nstate)
  inv_x_matrix=0.0_dp
  write(stdout, '(/,a)')       ' Filtering basis functions that induce overcompleteness'
  write(stdout, '(a,es9.2)')   '   Lowest S eigenvalue is           ', MINVAL( s_eigval(:) )
  write(stdout, '(a,es9.2)')   '   Tolerance on overlap eigenvalues ', min_overlap
  write(stdout, '(a,i5,a,i5)') '   Retaining ', nstate, ' among ', basis%nbf
  !! INV_X = U*s^(1/2)
  istate = 0
  do jbf=1, basis%nbf
    if( s_eigval(jbf) > min_overlap ) then
      istate = istate + 1
      inv_x_matrix(:, istate) = matrix_tmp(:, jbf) * SQRT( s_eigval(jbf) )
    end if
  end do
  !  diag[ S^1/2 P S^1/2 ] -> V
  deallocate(matrix_tmp)     
  allocate(matrix_tmp(nstate, nstate))     
  matrix_tmp=0.0_dp
  matrix_tmp=MATMUL(TRANSPOSE(inv_x_matrix), MATMUL(p_matrix_real, inv_x_matrix))
  allocate(v_nat(nstate, nstate))
  call diagonalize(' ', matrix_tmp, occupation(:, 1), v_nat)
  !  C = S^-1/2 V   (nbf x nstate, nstate <= nbf)
  c_matrix(:, :, 1) = MATMUL(x_matrix_real, v_nat)
  deallocate(matrix_tmp, s_eigval, v_nat)

  !
  ! Cleanly deallocate the integral grid information
  !
  if( calc_type%is_dft ) call destroy_dft_grid()


  !
  ! Cleanly deallocate the arrays
  !
  deallocate(occ_matrix_rel)
  call clean_deallocate('Overlap INV_X * INV_X**H = S real', inv_x_matrix)
  call clean_deallocate('Density matrix P real', p_matrix_real)
  call clean_deallocate('Density matrix P', p_matrix_rel)
  call clean_deallocate('Density matrix P_LaLb', p_matrix_LaorLb)
  call clean_deallocate('Density matrix P(old)', p_matrix_rel_old)
  call clean_deallocate('Coefs. La or Lb C', c_matrix_LaorLb)
  call clean_deallocate('Hxc operator VHxc', hamiltonian_Vhxc)
  call clean_deallocate('Total Hamiltonian H', hamiltonian_x2c)
  call clean_deallocate('Total Hamiltonian H orthonormal', hamiltonian_ortho)
  call clean_deallocate('C matrix orthonormal', c_matrix_ortho)
  call clean_deallocate('Hamiltonian history', ham_hist)
  call clean_deallocate('State energies', energy_vec)
  if(calc_type%need_exchange .OR. calc_type%need_exchange_lr) then
    call clean_deallocate('Hxc operator VHxc2', hamiltonian_Vhxc2)
  end if

  write(stdout, '(/,/,a25,1x,f19.10,/)') 'SCF Total Energy (Ha):', en_gks%total

  if( print_yaml_ .AND. is_iomaster ) then
    call print_scf_loop_yaml(scf_has_converged, iscf, rms)
    call print_energy_yaml('scf energy', en_gks)
    call dump_out_energy_yaml('gks energies', energy)
  end if

  call timer_scf%stop()

end subroutine scf_loop_x2c

!=========================================================================
subroutine scf_loop_bogoliubov(is_restart, &
                    basis, &
                    x_matrix, s_matrix, &
                    hamiltonian_kinetic, hamiltonian_nucleus, &
                    occupation, &
                    energy, &
                    hamiltonian_fock, &
                    c_matrix, en_gks, scf_has_converged)

  !=====
  logical, intent(in)                 :: is_restart
  type(basis_set), intent(inout)      :: basis
  real(dp), intent(in)                :: x_matrix(:, :)
  real(dp), intent(in)                :: s_matrix(:, :)
  real(dp), intent(in)                :: hamiltonian_kinetic(:, :)
  real(dp), intent(in)                :: hamiltonian_nucleus(:, :)
  real(dp), intent(inout)             :: occupation(:, :)
  real(dp), intent(inout)             :: energy(:, :)
  real(dp), allocatable, intent(inout) :: hamiltonian_fock(:, :, :)
  real(dp), allocatable, intent(inout) :: c_matrix(:, :, :)
  type(energy_contributions), intent(inout) :: en_gks
  logical, intent(out)                :: scf_has_converged
  !=====
  type(spectral_function) :: wpol
  integer                 :: nstate
  logical                 :: is_ksb, skip_diag, first_history, stopfile_found
  integer                 :: ispin, istate, jstate, iscf, nbf_twice, nstate_twice  
  real(dp)                :: rms, pairing_ri_fact 
  real(dp)                :: chem_pot, nelectrons, trace_dm1, norm_anom 
  real(dp), allocatable   :: occ_tmp(:)
  real(dp), allocatable   :: x_inv_matrix(:, :)
  real(dp), allocatable   :: c_matrix_tmp(:, :)
  real(dp), allocatable   :: sqrt_occ_hole(:, :)
  real(dp), allocatable   :: p_anom_mo(:, :)
  real(dp), allocatable   :: p_matrix(:, :, :)
  real(dp), allocatable   :: p_anom_matrix(:, :, :)
  real(dp), allocatable   :: p_matrix_old(:, :, :)
  real(dp), allocatable   :: p_anom_matrix_old(:, :, :)
  real(dp), allocatable   :: hamiltonian_hartree(:, :)
  real(dp), allocatable   :: hamiltonian_exx(:, :, :)
  real(dp), allocatable   :: hamiltonian_pairing(:, :, :)
  real(dp), allocatable   :: hamiltonian_xc(:, :, :)
  real(dp), allocatable   :: H_KSB(:, :, :)
  real(dp), allocatable   :: U_QP(:, :, :)
  real(dp), allocatable   :: occupation_QP(:, :)
  real(dp), allocatable   :: energy_QP(:, :)
  real(dp), allocatable   :: DM1(:, :, :)
  real(dp), allocatable   :: ham_hist(:, :, :, :)
  real(dp), allocatable   :: ham_anom_hist(:, :, :, :)
  !=====

  
  call timer_scf%start()

  is_ksb = .TRUE.
  first_history = .TRUE.
  rms = 1000.0
  nstate = SIZE(x_matrix, DIM=2)
  nbf_twice = 2*basis%nbf
  nstate_twice = 2*nstate
  pairing_ri_fact = 1.0_dp
  if( has_auxil_basis .AND. nspin==1 ) pairing_ri_fact=0.5_dp 

  !
  ! Initialize the SCF mixing procedure
  call init_scf(nbf_twice, nstate_twice)

  !
  ! Allocate the main arrays
  allocate(c_matrix_tmp(basis%nbf, nstate), occ_tmp(nstate))
  allocate(p_matrix_old(basis%nbf, basis%nbf, nspin), p_anom_matrix_old(basis%nbf, basis%nbf, nspin))
  allocate(ham_hist(basis%nbf, basis%nbf, 2, nspin))
  allocate(ham_anom_hist(basis%nbf, basis%nbf, 2, nspin))
  allocate(x_inv_matrix(nstate, basis%nbf), p_anom_mo(nstate, nstate))
  call clean_allocate('DM1 matrix', DM1, nstate, nstate, nspin)
  call clean_allocate('occupation_QP', occupation_QP, nstate_twice, nspin)
  call clean_allocate('energy_QP', energy_QP, nstate_twice, nspin)
  call clean_allocate('U_QP matrix', U_QP, nstate_twice, nstate_twice, nspin)
  call clean_allocate('H_KSB matrix', H_KSB, nstate_twice, nstate_twice, nspin)
  call clean_allocate('Hartree potential Vh', hamiltonian_hartree, basis%nbf, basis%nbf)
  call clean_allocate('Exchange operator Sigx', hamiltonian_exx, basis%nbf, basis%nbf, nspin)
  call clean_allocate('Pairing operator Delta', hamiltonian_pairing, basis%nbf, basis%nbf, nspin)
  call clean_allocate('XC operator Vxc', hamiltonian_xc, basis%nbf, basis%nbf, nspin)
  call clean_allocate('Density matrix P', p_matrix, basis%nbf, basis%nbf, nspin)
  call clean_allocate('Density matrix Panom', p_anom_matrix, basis%nbf, basis%nbf, nspin)
  call clean_allocate('Anomalous Sqrt(Occ Hole)', sqrt_occ_hole, nstate, nspin)
  x_inv_matrix(1:nstate, 1:basis%nbf) = matmul(transpose(x_matrix(1:basis%nbf, 1:nstate)), s_matrix(1:basis%nbf, 1:basis%nbf))
  hamiltonian_exx(:, :, :) = 0.0_dp
  hamiltonian_pairing(:, :, :) = 0.0_dp
  sqrt_occ_hole(:, :) = 0.0_dp

  !
  ! Setup the grids for the quadrature of DFT potential/energy
  if( calc_type%is_dft ) then
    call init_dft_grid(basis, grid_level, dft_xc(1)%needs_gradient, .TRUE., BATCH_SIZE)
  end if

  ! Calculate inital occupations using Fermi-Dirac distribution
  nelectrons = 0.0_dp
  if( temperature > 1.0e-8_dp ) then
    call set_occupation(temperature, electrons, magnetization, energy, occupation, &
                        chem_pot=chem_pot)
    do ispin=1, nspin
      nelectrons = nelectrons + sum(occupation(:, ispin))
    end do
    nelectrons = nint(nelectrons)
    do ispin=1, nspin
      do istate=1, nstate
        sqrt_occ_hole(istate, ispin) = SQRT( ABS((occupation(istate, ispin)/spin_fact) &
                                       * ( 1.0_dp - (occupation(istate, ispin)/spin_fact)) ) )
      end do
    end do
  end if

  !
  ! Setup the density matrix and the anomalous density matrix: p_matrix and p_anom_matrix
  call setup_density_matrix(c_matrix, occupation, p_matrix)
  call setup_anomalous_density_matrix(c_matrix, sqrt_occ_hole, p_anom_matrix)


  !
  ! Start the big scf loop
  !
  do iscf=1, nscf
    write(stdout, '(/,1x,a)') '-------------------------------------------'
    write(stdout, '(a,1x,i4,/)') ' *** SCF cycle No:', iscf

    ! Compute magnitude of the Annomalous density matrix in the X basis
    p_anom_mo(:, :) = 0.0_dp
    norm_anom = 0.0_dp
    do ispin=1, nspin
      p_anom_mo(1:nstate, 1:nstate)=p_anom_mo(1:nstate, 1:nstate)                                     &
        + matmul(matmul(x_inv_matrix(1:nstate, 1:basis%nbf), p_anom_matrix(1:basis%nbf, 1:basis%nbf, ispin)), &
            transpose(x_inv_matrix(1:nstate, 1:basis%nbf)))
    end do
    p_anom_mo = spin_fact * p_anom_mo
    p_anom_mo = matmul(transpose(p_anom_mo), p_anom_mo)
    do istate=1, nstate
     norm_anom = norm_anom + ABS(p_anom_mo(istate, istate))
    end do    

    !  Kinetic energy and ext potenial contributions
    en_gks%kinetic  = SUM( hamiltonian_kinetic(:, :) * SUM(p_matrix(:, :, :), DIM=3) )
    en_gks%nucleus  = SUM( hamiltonian_nucleus(:, :) * SUM(p_matrix(:, :, :), DIM=3) )
    

    !
    ! Setup kinetic and nucleus contributions (that are independent of the
    ! density matrix and therefore of spin channel)
    !
    do ispin=1, nspin
      hamiltonian_fock(:, :, ispin) = hamiltonian_kinetic(:, :) + hamiltonian_nucleus(:, :)
    end do

    !
    ! Hartree contribution to the Hamiltonian
    !
    call calculate_hartree(basis, p_matrix, hamiltonian_hartree, eh=en_gks%hartree)

    ! calc_type%is_core is an inefficient way to get the Kinetic + Nucleus Hamiltonian
    if( calc_type%is_core ) then
      hamiltonian_hartree(:, :) = 0.0_dp
      en_gks%hartree = 0.0_dp
    end if
    do ispin=1, nspin
      hamiltonian_fock(:, :, ispin) = hamiltonian_fock(:, :, ispin) + hamiltonian_hartree(:, :)
    end do

    !
    !  XC part of the Hamiltonian
    !
    hamiltonian_xc(:, :, :) = 0.0_dp
    en_gks%exx_hyb = 0.0_dp

    !
    ! DFT XC potential is added here
    ! hamiltonian_xc is used as a temporary matrix
    if( calc_type%is_dft ) then
      call dft_exc_vxc_batch(BATCH_SIZE, basis, occupation, c_matrix, hamiltonian_xc, en_gks%xc)
    end if

    !
    ! LR Exchange contribution to the Hamiltonian
    ! Use hamiltonian_exx as a temporary matrix (no need to save it for later use)
    if(calc_type%need_exchange_lr) then

      call calculate_exchange_lr(basis, p_matrix, hamiltonian_exx, ex=en_gks%exx_hyb, occupation=occupation, c_matrix=c_matrix)

      ! Rescale with beta_hybrid for range-separated hybrid functionals
      en_gks%exx_hyb = en_gks%exx_hyb * beta_hybrid
      hamiltonian_xc(:, :, :) = hamiltonian_xc(:, :, :) + hamiltonian_exx(:, :, :) * beta_hybrid

    end if

    !
    ! Exchange contribution to the Hamiltonian
    if( calc_type%need_exchange ) then

      call calculate_exchange(basis, p_matrix, hamiltonian_exx, ex=en_gks%exx, occupation=occupation, c_matrix=c_matrix)

      ! Rescale with alpha_hybrid for hybrid functionals
      en_gks%exx_hyb = en_gks%exx_hyb + alpha_hybrid * en_gks%exx
      hamiltonian_xc(:, :, :) = hamiltonian_xc(:, :, :) + hamiltonian_exx(:, :, :) * alpha_hybrid

    end if

    !
    ! Add the XC part of the hamiltonian to the total hamiltonian
    do ispin=1, nspin
      hamiltonian_fock(:, :, ispin) = hamiltonian_fock(:, :, ispin) + hamiltonian_xc(:, :, ispin)
    end do

    !
    ! Anomalous density contribution to the Hamiltonian 
    ! NOTE: for real orbitals we can use the exchange subroutine to build the hamiltonian_pairing
    !       by adjusting the spin_fact and the sign
    hamiltonian_pairing(:, :, :) = 0.0_dp
    en_gks%anomalous = 0.0_dp
    if( calc_type%need_exchange_pairing ) then
      sqrt_occ_hole(:, :) = spin_fact * sqrt_occ_hole(:, :)
      call calculate_exchange(basis, p_anom_matrix, hamiltonian_pairing, ex=en_gks%anomalous, &
                              occupation=sqrt_occ_hole, c_matrix=c_matrix)
      en_gks%anomalous = -pairing_ri_fact*spin_fact*spin_fact*bogoliubov_sigma*en_gks%anomalous
      hamiltonian_pairing(:, :, :) = -pairing_ri_fact*spin_fact*bogoliubov_sigma*hamiltonian_pairing(:, :, :)
    end if

    !
    ! Simple mixing on the hamiltonian
    ! the newest is 1
    ! the oldest is 2
    if( rms<1e-4 ) then
      if( first_history ) then
        do ispin=1, nspin
          ham_hist(:, :, 1, ispin)=hamiltonian_fock(:, :, ispin)
          ham_anom_hist(:, :, 1, ispin)=hamiltonian_pairing(:, :, ispin)
        end do
        first_history=.FALSE.
      else
        write(stdout, '(/,1x,a,f8.4)') 'Simple mixing with parameter:', alpha_mixing
        do ispin=1, nspin
          ham_hist(:, :, 2, ispin) = ham_hist(:, :, 1, ispin)
          ham_anom_hist(:, :, 2, ispin) = ham_anom_hist(:, :, 1, ispin)
          ham_hist(:, :, 1, ispin) = hamiltonian_fock(:, :, ispin)
          ham_anom_hist(:, :, 1, ispin) = hamiltonian_pairing(:, :, ispin)
          hamiltonian_fock(:, :, ispin) = alpha_mixing * ham_hist(:, :, 1, ispin) &
                                           + ( 1.0_dp - alpha_mixing ) * ham_hist(:, :, 2, ispin)
          hamiltonian_pairing(:, :, ispin) = alpha_mixing*ham_anom_hist(:, :, 1, ispin) &
                                             + ( 1.0_dp - alpha_mixing ) * ham_anom_hist(:, :, 2, ispin)
        end do
      end if
    end if

    !
    ! Make sure all the MPI tasks have the exact same Bogoliubov Hamiltonian parts
    ! It helps stabilizing the SCF cycles in parallel
    call world%sum(hamiltonian_fock)
    hamiltonian_fock(:, :, :) = hamiltonian_fock(:, :, :) / REAL(world%nproc, dp)
    call world%sum(hamiltonian_pairing)
    hamiltonian_pairing(:, :, :) = hamiltonian_pairing(:, :, :) / REAL(world%nproc, dp)

    !
    ! Check and adjust the chemical potential to ensure that the density matrix integrates to N
    do ispin=1, nspin
      H_KSB(1:nstate             , 1:nstate             , ispin) =  &    ! he
        matmul(transpose(c_matrix(1:basis%nbf, 1:nstate, ispin)),   &
        matmul(hamiltonian_fock(1:basis%nbf, 1:basis%nbf, ispin), c_matrix(1:basis%nbf, 1:nstate, ispin)))
      H_KSB(nstate + 1:nstate_twice, nstate + 1:nstate_twice, ispin) =  &    ! eh
       -H_KSB(1:nstate             , 1:nstate             , ispin)
      if ( ispin==1 ) then
        H_KSB(1:nstate             , nstate + 1:nstate_twice, ispin) =  &    ! hh
          matmul(transpose(c_matrix(1:basis%nbf, 1:nstate, ispin)),   &
          matmul(hamiltonian_pairing(1:basis%nbf, 1:basis%nbf, ispin), c_matrix(1:basis%nbf, 1:nstate, ispin)))
        H_KSB(nstate + 1:nstate_twice, 1:nstate             , ispin) =  &    ! ee
          H_KSB(1:nstate             , nstate + 1:nstate_twice, ispin)
      else
        H_KSB(1:nstate             , nstate + 1:nstate_twice, ispin) =  &    ! hh
         -matmul(transpose(c_matrix(1:basis%nbf, 1:nstate, ispin)),   &
          matmul(hamiltonian_pairing(1:basis%nbf, 1:basis%nbf, ispin), c_matrix(1:basis%nbf, 1:nstate, ispin)))
        H_KSB(nstate + 1:nstate_twice, 1:nstate             , ispin) =  &    ! ee
          H_KSB(1:nstate             , nstate + 1:nstate_twice, ispin)
      end if
    end do
    call compute_KSB_dm1_and_trace(nstate, chem_pot, trace_dm1, H_KSB, U_QP, energy_QP, DM1)
    if( abs(trace_dm1-nelectrons) > 1e-6 ) then
      call adjust_chem_pot_ksb(nstate, nelectrons, chem_pot, trace_dm1, H_KSB, U_QP, energy_QP, DM1) 
    end if

    ! 
    ! Compute the sqrt_occ_hole values from U_QP to show that for nspin=2 we have +- values
    ! DEBUG if
    if(.FALSE.) then
      do ispin = 1, nspin
        p_anom_mo(:, :) = 0.0_dp
        do istate = 1, nstate
          p_anom_mo(1:nstate, 1:nstate) = p_anom_mo(1:nstate, 1:nstate) &
           + matmul(U_QP(1:nstate, istate:istate, ispin),              &
               transpose(U_QP(nstate + 1:nstate_twice, istate:istate, ispin)))
        end do
        call diagonalize(' ', p_anom_mo, sqrt_occ_hole(:, ispin), p_anom_mo)
      end do
      write(stdout, *) 
      write(stdout, *) '=== +- Sqrt( Occ (1 - Occ) ) ==='
      do istate = 1, nstate
        write(stdout, '(*(f10.5))') sqrt_occ_hole(nstate - (istate - 1), :)
      end do
    end if

    ! All the components of the energy have been calculated at this stage
    ! Sum up to get the total energy
    en_gks%total = en_gks%nuc_nuc + en_gks%kinetic + en_gks%nucleus + en_gks%hartree + en_gks%exx_hyb + en_gks%xc &
                 + en_gks%anomalous

    !
    ! Compute new occupation numbers, and natural orbitals
    do ispin = 1, nspin
      skip_diag = .TRUE.
      do istate = 1, nstate
        do jstate = istate + 1, nstate
          if(abs(DM1(istate, jstate, ispin)) > 1e-8_dp) skip_diag = .FALSE.
          if(.NOT. skip_diag) exit 
        end do
        if(.NOT. skip_diag) exit 
      end do
      if(.NOT. skip_diag) then
        call diagonalize(' ', DM1(:, :, ispin), occ_tmp(:), DM1(:, :, ispin)) ! DM1 becomes the eigenvectors to build the NOs
        c_matrix_tmp(:, :) = matmul(c_matrix(:, :, ispin), DM1(:, :, ispin)) ! c_matrix contains the new NOs
        do istate = 1, nstate
          occupation(istate, ispin) = spin_fact * ABS(occ_tmp(nstate - (istate - 1))) ! Reshufle occ in descending order
          c_matrix(:, istate, ispin) = c_matrix_tmp(:, nstate - (istate - 1))    ! also reshufle the nat. orbs.
          sqrt_occ_hole(istate, ispin)= SQRT( ABS((occupation(istate, ispin) / spin_fact) &
                                     * (1.0_dp - (occupation(istate, ispin) / spin_fact))))
          occupation_QP(istate, ispin) = occupation(istate, ispin) / spin_fact
          occupation_QP(istate + nstate, ispin) = 1.0_dp - occupation(istate, ispin) / spin_fact
        end do
      else
        do istate = 1, nstate
          occupation(istate, ispin) = spin_fact * ABS(DM1(istate, istate, ispin)) ! The DM1 already contains the occupation numbers in its diagonal
          sqrt_occ_hole(istate, ispin) = SQRT( ABS((occupation(istate, ispin) / spin_fact)  &
                                        * (1.0_dp - (occupation(istate, ispin) / spin_fact))) )
          occupation_QP(istate, ispin) = occupation(istate, ispin) / spin_fact
          occupation_QP(istate + nstate, ispin) = 1.0_dp - occupation(istate, ispin) / spin_fact
        end do
      end if
    end do
    occupation_QP(:, :) = spin_fact * occupation_QP(:, :)
    call dump_out_energy('=== Energies ===', occupation_QP, energy_QP, is_ksb=is_ksb)

    !
    ! Output the total energy and its components
    write(stdout, *)
    write(stdout, '(a25,1x,f19.10)') 'Nucleus-Nucleus (Ha):', en_gks%nuc_nuc
    write(stdout, '(a25,1x,f19.10)') 'Kinetic Energy  (Ha):', en_gks%kinetic
    write(stdout, '(a25,1x,f19.10)') 'Nucleus Energy  (Ha):', en_gks%nucleus
    write(stdout, '(a25,1x,f19.10)') 'Hartree Energy  (Ha):', en_gks%hartree
    if(calc_type%need_exchange) then
      write(stdout, '(a25,1x,f19.10)') 'Exchange Energy (Ha):', en_gks%exx_hyb
    end if
    if( calc_type%is_dft ) then
      write(stdout, '(a25,1x,f19.10)') 'XC Energy       (Ha):', en_gks%xc
    end if
    write(stdout, '(a25,1x,f19.10)') 'Anomal   Energy (Ha):', en_gks%anomalous
    write(stdout, '(/,a25,1x,f19.10,/)') 'Total Energy    (Ha):', en_gks%total
    write(stdout, '(/,a25,1x,f19.10)') 'Norm Anomalous      :', norm_anom
    write(stdout, '(a25,1x,f19.10,/)') 'Chemical potential  :', chem_pot

    !
    ! Setup the new density matrices: p_matrix and p_anom_matrix
    call setup_density_matrix(c_matrix, occupation, p_matrix)
    call setup_anomalous_density_matrix(c_matrix, sqrt_occ_hole, p_anom_matrix)

    !
    ! SCF convergence check
    if( iscf > 1) then
      rms = 0.0_dp
      do ispin = 1, nspin
        rms = NORM2( p_matrix(:, :, ispin)  - p_matrix_old(:, :, ispin) )  * SQRT( REAL(nspin, dp) ) &
            + NORM2( p_anom_matrix(:, :, ispin) - p_anom_matrix_old(:, :, ispin) ) * SQRT( REAL(nspin, dp) )
      end do
      p_matrix_old(:, :, :) = p_matrix(:, :, :)
      p_anom_matrix_old(:, :, :) = p_anom_matrix(:, :, :)
      write(stdout, '(1x,a,es12.5)') 'Convergence criterium on the density matrix: ', rms
    else
      p_matrix_old(:, :, :) = p_matrix(:, :, :)
      p_anom_matrix_old(:, :, :) = p_anom_matrix(:, :, :)
    end if
    if( rms < tolscf ) then
      scf_has_converged = .TRUE.
      write(stdout, *) ' ===> convergence has been reached'
      write(stdout, *)
    else
      scf_has_converged = .FALSE.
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
    inquire(file='STOP', exist=stopfile_found)

    if( scf_has_converged .OR. stopfile_found ) exit

    !
    ! Write down a "small" RESTART file at each step
    if( print_restart_ ) then
      call write_restart(SMALL_RESTART, 'RESTART', basis, occupation, c_matrix, energy)
    end if


    !
    ! end of the big SCF loop
  end do


  write(stdout, '(/,1x,a)') '=================================================='
  write(stdout, '(1x,a)') 'The Bogoliubov SCF loop ends here'
  write(stdout, '(1x,a)') '=================================================='

  !
  ! Cleanly deallocate the integral grid information
  ! and the scf mixing information
  !
  call destroy_scf()
  if( calc_type%is_dft ) call destroy_dft_grid()


  !
  ! Cleanly deallocate the arrays
  !
  deallocate(c_matrix_tmp, occ_tmp)
  deallocate(p_matrix_old, p_anom_matrix_old)
  deallocate(ham_hist)
  deallocate(ham_anom_hist)
  deallocate(x_inv_matrix, p_anom_mo)
  call clean_deallocate('Density matrix P', p_matrix)
  call clean_deallocate('Density matrix Panom', p_anom_matrix)
  call clean_deallocate('Anomalous Sqrt(Occ Hole)', sqrt_occ_hole)
  call clean_deallocate('DM1 matrix', DM1)
  call clean_deallocate('occupation_QP matrix', occupation_QP)
  call clean_deallocate('energy_QP matrix', energy_QP)
  call clean_deallocate('U_QP matrix', U_QP)
  call clean_deallocate('H_KSB matrix', H_KSB)
  call clean_deallocate('Hartree potential Vh', hamiltonian_hartree)
  call clean_deallocate('Exchange operator Sigx', hamiltonian_exx)
  call clean_deallocate('Pairing operator Delta', hamiltonian_pairing)
  call clean_deallocate('XC operator Vxc', hamiltonian_xc)


  write(stdout, '(/,/,a25,1x,f19.10,/)') 'SCF Total Energy (Ha):', en_gks%total

  if( print_yaml_ .AND. is_iomaster ) then
    call print_scf_loop_yaml(scf_has_converged, iscf, rms)
    call print_energy_yaml('scf energy', en_gks)
    call dump_out_energy_yaml('gks energies', energy)
  end if

  call timer_scf%stop()

end subroutine scf_loop_bogoliubov


!=========================================================================
subroutine get_fock_operator(basis, p_matrix, c_matrix, occupation, en, &
                             hamiltonian, hamiltonian_xc, hamiltonian_exx, hamiltonian_fock)

  type(basis_set), intent(in)               :: basis
  type(energy_contributions), intent(inout) :: en
  real(dp), intent(in)        :: p_matrix(:, :, :), c_matrix(:, :, :)
  real(dp), intent(in)        :: occupation(:, :)
  real(dp), intent(in)        :: hamiltonian(:, :, :)
  real(dp), intent(in)        :: hamiltonian_xc(:, :, :)
  real(dp), intent(inout)     :: hamiltonian_exx(:, :, :)
  real(dp), intent(out)       :: hamiltonian_fock(:, :, :)
  !=====
  !=====

  !
  ! Get the exchange operator if not already calculated
  !
  if( .NOT. calc_type%need_exchange ) then
    call calculate_exchange(basis, p_matrix, hamiltonian_exx, ex=en%exx, occupation=occupation, c_matrix=c_matrix)
  end if

  hamiltonian_fock(:, :, :) = hamiltonian(:, :, :) - hamiltonian_xc(:, :, :) + hamiltonian_exx(:, :, :)

end subroutine get_fock_operator


!=========================================================================
! Print out the Hartree and exchange diagonal expectation values if requested
subroutine print_hartee_expectation(basis, p_matrix, c_matrix, occupation, hamiltonian_hartree, hamiltonian_exx)

  type(basis_set), intent(in) :: basis
  real(dp), intent(in)        :: p_matrix(:, :, :), c_matrix(:, :, :)
  real(dp), intent(in)        :: occupation(:, :)
  real(dp), intent(in)        :: hamiltonian_hartree(:, :)
  real(dp), intent(inout)     :: hamiltonian_exx(:, :, :)
  !=====
  integer                 :: restart_type
  integer                 :: nstate, nocc
  real(dp), allocatable    :: c_matrix_restart(:, :, :)
  real(dp), allocatable    :: h_ii(:, :)
  real(dp), allocatable    :: energy_restart(:, :), occupation_restart(:, :)
  !=====

  nstate = SIZE(c_matrix, DIM=2)
  nocc   = get_number_occupied_states(occupation)

  !
  ! Get the exchange operator if not already calculated
  !
  if( ALL( ABS(hamiltonian_exx(:, :, :)) < 1.0e-6_dp ) ) then
    call calculate_exchange(basis, p_matrix, hamiltonian_exx, occupation=occupation, c_matrix=c_matrix)
  end if

  call clean_allocate('RESTART: C', c_matrix_restart, basis%nbf, nstate, nspin)
  allocate(energy_restart(nstate, nspin))
  allocate(occupation_restart(nstate, nspin))
  allocate(h_ii(nstate, nspin))

  call read_restart(restart_type, 'RESTART_TEST', basis, occupation_restart, c_matrix_restart, energy_restart)

  if( restart_type == NO_RESTART ) then
    c_matrix_restart(:, :, :) = c_matrix(:, :, :)
  else
    write(stdout, '(1x,a,a)') 'RESTART file read: ', 'RESTART_TEST'
  end if

  call h_ao_to_mo_diag(c_matrix_restart, hamiltonian_hartree, h_ii)
  call dump_out_energy('=== Hartree expectation value ===', occupation, h_ii)
  call dump_out_energy_yaml('hartree expectation value', h_ii, 1, nstate)
  write(stdout, '(1x,a,2(3x,f12.6))') 'Hartree  HOMO expectation (eV):', h_ii(nocc, :) * Ha_eV


  call h_ao_to_mo_diag(c_matrix_restart, hamiltonian_exx, h_ii)
  call dump_out_energy('=== Exchange expectation value ===', occupation, h_ii)
  call dump_out_energy_yaml('exchange expectation value', h_ii, 1, nstate)
  write(stdout, '(1x,a,2(3x,f12.6))') 'Exchange HOMO expectation (eV):', h_ii(nocc, :) * Ha_eV

  deallocate(h_ii)
  deallocate(energy_restart, occupation_restart)
  call clean_deallocate('RESTART: C', c_matrix_restart)

end subroutine print_hartee_expectation


!=========================================================================
subroutine print_expectations(basis, c_matrix, hkin)

  type(basis_set), intent(inout) :: basis
  real(dp), intent(in)           :: c_matrix(:, :, :)
  real(dp), intent(in)           :: hkin(:, :)
  !=====
  real(dp), allocatable       :: p_matrix(:, :, :)
  real(dp), allocatable       :: hh(:, :), ekin(:, :)
  real(dp)                   :: ehartree_i
  integer                    :: ibf, jbf, nbf, nstate, istate, ispin
  character(len=6)           :: char6
  !=====

  write(stdout, *) 'Print expectations'
  nbf    = SIZE(c_matrix, DIM=1)
  nstate = SIZE(c_matrix, DIM=2)

  allocate(hh(nbf, nbf))
  allocate(p_matrix(nbf, nbf, nspin))
  allocate(ekin(nstate, nspin))

  call h_ao_to_mo_diag(c_matrix, hkin, ekin)


  if( print_yaml_ .AND. is_iomaster ) then
    write(unit_yaml, '(/,a)') 'kinetic expectation value:'
    write(unit_yaml, '(4x,a)') 'unit: Ha'
    do ispin=1, nspin
      write(unit_yaml, '(4x,a,i2,a)') 'spin channel', ispin, ':'
      do istate=1, nstate
        write(char6, '(i6)') istate
        write(unit_yaml, '(8x,a6,a,1x,es18.8)') ADJUSTL(char6), ':', ekin(istate, ispin)
      end do
    end do


    write(unit_yaml, '(/,a)') 'hartree self-interaction:'
    write(unit_yaml, '(4x,a)') 'unit: Ha'
  end if

  do ispin=1, nspin
    if( print_yaml_ .AND. is_iomaster ) write(unit_yaml, '(4x,a,i2,a)') 'spin channel', ispin, ':'
    do istate=1, nstate

      p_matrix(:, :, :) = 0.0_dp
      call DSYRK('L', 'N', nbf, 1, 1.0d0, c_matrix(1, istate, ispin), nbf, 0.0d0, p_matrix(1,1,ispin),nbf)
      ! Symmetrize
      do jbf=1, nbf
        do ibf=jbf + 1, nbf
          p_matrix(jbf, ibf, ispin) = p_matrix(ibf, jbf, ispin)
        end do
      end do

      call calculate_hartree(basis, p_matrix, hh, eh=ehartree_i)

      write(stdout, '(1x,a,i5,es16.6,1x,es16.6)') 'Eh i , T_i (Ha): ', ispin, ehartree_i, ekin(istate, ispin)
      if( print_yaml_ .AND. is_iomaster ) then
        write(char6, '(i6)') istate
        write(unit_yaml, '(8x,a6,a,1x,es18.8)') ADJUSTL(char6), ':', ehartree_i
      end if

    end do
  end do

  deallocate(hh, p_matrix, ekin)


end subroutine print_expectations


!=========================================================================
subroutine print_scf_loop_yaml(converged, iscf, rms)
  logical, intent(in)  :: converged
  integer, intent(in)  :: iscf   ! loop index on exit (nscf+1 when the loop ran to the end)
  real(dp), intent(in) :: rms
  !=====
  !=====

  write(unit_yaml, '(/,a)') 'scf loop:'
  if( converged ) then
    write(unit_yaml, '(4x,a)') 'converged:          True'
  else
    write(unit_yaml, '(4x,a)') 'converged:          False'
  end if
  write(unit_yaml, '(4x,a,1x,i8)')     'number of cycles: ', MIN(iscf, nscf)
  write(unit_yaml, '(4x,a,1x,es18.8)') 'tolerance target: ', tolscf
  write(unit_yaml, '(4x,a,1x,es18.8)') 'tolerance reached:', rms

end subroutine print_scf_loop_yaml


!=========================================================================
end module m_scf_loop
!=========================================================================
