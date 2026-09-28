!=========================================================================
! This file is part of MOLGW.
!
! Copyright (C) 2010-2026  Fabien Bruneval
! MOLGW is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! MOLGW is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with MOLGW.  If not, see <http://www.gnu.org/licenses/>.
!=========================================================================
!
! This is the main of MOLGW
!
! It consists of 3 parts:
!   1. Initialization
!   2. SCF cycles
!   3. Post-processings: GW, MP2, CI, TDDFT etc.
!
!=========================================================================
#include "molgw.h"
program molgw
  use m_definitions
  use m_timing
  use m_warning
  use m_memory
  use m_scalapack
  use m_inputparam
  use m_scf
  use m_atoms
  use m_ecp
  use m_gaussian
  use m_basis_set
  use m_lbfgs
  use m_eri
  use m_eri_calculate
  use m_eri_ao_mo
  use m_dft_grid
  use m_spectral_function
  use m_hamiltonian_onebody
  use m_hamiltonian_twobodies
  use m_hamiltonian_periodic
  use m_relativistic
  use m_selfenergy_tools
  use m_selfenergy_evaluation
  use m_scf_loop
  use m_realtime_tddft
  use m_virtual_orbital_space
  use m_ci
  use m_dm_analysis
  use m_dm_mbpt_driver
  use m_restart
  use m_multipole
  use m_io
  use m_fourier_quadrature
  use m_libcint_tools
  use m_noft
  use m_linear_response
  use m_acfd
  use m_mp2_energy
  use m_scgw
  use m_force
#if defined(HAVE_ELPA)
  use elpa
#endif
  implicit none

  !=====
  type(basis_set)            :: basis
  type(basis_set)            :: auxil_basis
  type(spectral_function)    :: wpol
  type(lbfgs_state)          :: lbfgs_plan
  type(energy_contributions) :: en_gks, en_mbpt, en_noft
  integer                  :: restart_type
  integer                  :: nstate, nocc
  integer                  :: istep, istring
  logical                  :: is_restart, is_big_restart, is_basis_restart
  logical                  :: restart_tddft_is_correct = .TRUE.
  logical                  :: scf_has_converged
  real(dp)                 :: eext
  real(dp), allocatable    :: hamiltonian_kinetic(:, :)
  real(dp), allocatable    :: hamiltonian_nucleus(:, :)
  real(dp), allocatable    :: hamiltonian_fock(:, :, :)
  real(dp), allocatable    :: s_matrix(:, :)
  real(dp), allocatable    :: x_matrix(:, :)
  real(dp), allocatable    :: s_matrix_sqrt(:, :)
  real(dp), allocatable    :: c_matrix(:, :, :)
  real(dp), allocatable    :: energy(:, :)
  real(dp), allocatable    :: energy_rel(:)
  real(dp), allocatable    :: occupation(:, :)
  real(dp), allocatable    :: exchange_m_vxc(:, :, :)
  complex(dp), allocatable :: c_matrix_cmplx(:, :, :)
  complex(dp), allocatable :: s_matrix_rel(:, :)
  complex(dp), allocatable :: x_matrix_rel(:, :)
  complex(dp), allocatable :: c_matrix_rel(:, :)
  complex(dp), allocatable :: hamiltonian_kin_nuc_rel(:, :)
  character(len=100)       :: basis_name_1
  character(len=200)       :: file_name
  character(len=100), allocatable :: basis_name_nrel(:)
  !=====

  !
  !
  ! Part 1 / 3 : Initialization
  !
  !

  call init_mpi_world()

  call init_scalapack()
  !
  ! initialize the warning counters
  call init_warning()

  !
  ! start counting time here
  call init_timers()
  call timer_molgw%start()

  !
  ! Output some welcome messages and compilation options
  call header()

  !
  ! Reading input file: the input parameters are stored in the module m_inputparam
  call read_inputfile_namelist()

  ! Finalize the MPI initialization
  call init_mpi_other_communicators(mpi_poorman_)

  !
  ! Build all the Cartesian to Pure Gaussian transforms
  call setup_cart_to_pure_transforms(pypzpx_order)

  !
  ! Prepare relaxation with LBFGS
  if( move_nuclei == 'relax' ) then
    call lbfgs_init(lbfgs_plan, 3*natom, 5, diag_guess=2.0_dp)
  end if

  !
  ! Initialize the HDF5 environment
#if defined(HAVE_HDF5)
  call hdf_init()
#endif

#if defined(HAVE_ELPA)
  if(elpa_init(ELPA_MIN_VERSION) /= ELPA_OK) call die("molgw: error when initialising ELPA")
#endif


  !
  ! Nucleus motion loop
  !
  geometry_loop: do istep=1, nstep

    if( move_nuclei == 'relax' ) then
      write(stdout, '(/,/,1x,a,i5,/)') ' === LBFGS step ', istep
    end if

    call timers_setstage(TIMING_PRESCF)
    call timer_prescf%start()


    if( x2c_ ) then
      !
      ! Build up the basis set
      !
      write(stdout, *) 'Setting up the L + S basis set for wavefunctions'
      call init_basis_set(basis_path, basis_name, ecp_basis_name, gaussian_type, &
                          even_tempered_alpha, even_tempered_beta, even_tempered_n_list, basis)

      ! Relativistic Hcore = Kinetic + electron-Vext. Build H^X2C and diag. to get the spinors
      !  sets nstate=2*basis%nbf for X2C
      !  sets nstate=4*basis%nbf for 4C
      call relativistic_init(basis, x2c_, electrons, nstate, c_matrix_rel, s_matrix_rel, x_matrix_rel, &
      & hamiltonian_kin_nuc_rel, energy_rel)
      allocate(basis_name_nrel(ncenter_basis))

      basis_name_1 = trim(basis_name(1))
      istring = INDEX(basis_name_1, '_rel')
      basis_name_nrel(:)= basis_name_1(1:istring-1)

      call destroy_basis_set(basis) ! Remove _rel from the basis name (use only Large component basis)

      !
      ! Build up the basis set
      !
      write(stdout, *) 'Setting up the L basis set for wavefunctions'
      call init_basis_set(basis_path, basis_name_nrel, ecp_basis_name, gaussian_type, &
         & even_tempered_alpha, even_tempered_beta, even_tempered_n_list, basis)
      deallocate(basis_name_nrel)

    else
      !
      ! Build up the basis set
      !
      write(stdout, *) 'Setting up the basis set for wavefunctions'
      call init_basis_set(basis_path, basis_name, ecp_basis_name, gaussian_type, &
                          even_tempered_alpha, even_tempered_beta, even_tempered_n_list, basis)
    end if


    !
    ! SCALAPACK distribution that depends on the system specific size, parameters etc.
    call init_scalapack_other(basis%nbf, eri3_nprow, eri3_npcol)

    !
    ! If an auxiliary basis is given, then set it up now
    if( has_auxil_basis .AND. .NOT. pbc_) then
      write(stdout, '(/,a)') ' Setting up the auxiliary basis set for Coulomb integrals'
      if( TRIM(capitalize(auxil_basis_name(1))) == 'AUTO' .OR. TRIM(capitalize(auxil_basis_name(1))) &
       &   == 'PAUTO' .OR.  TRIM(capitalize(ecp_auxil_basis_name(1))) == 'AUTO' .OR. &
       &   TRIM(capitalize(ecp_auxil_basis_name(1))) == 'PAUTO' ) then
        call init_auxil_basis_set_auto(auxil_basis_name, basis, gaussian_type, auto_auxil_fsam, &
       & auto_auxil_lmaxinc, auxil_basis)
      else
        call init_basis_set(basis_path, auxil_basis_name, ecp_auxil_basis_name, gaussian_type, &
                            even_tempered_alpha, even_tempered_beta, even_tempered_n_list, auxil_basis)
      end if
    end if

#if defined(HAVE_LIBCINT)
    if( has_auxil_basis .AND. .NOT. pbc_ ) then
      ! basis object will contain the information for the joint (basis, auxil_basis)
      call init_libcint(basis, auxil_basis)
      ! auxil_basis object will contain the information for the sole auxil_basis
      call init_libcint(auxil_basis)
    else
      call init_libcint(basis)
    end if
#endif

    ! Do some experimental analysis
    if( print_rho_grid_ ) call dm_dump(basis)

    !
    ! PBC sets up the FFT and nx cell replication here
    !  also precalculate the basis functions on the FFT grid and store them
    if( pbc_ ) then
      call set_fft_grid(basis)
    end if


    !
    ! Calculate overlap matrix S so to obtain "nstate" as soon as possible
    !
    call clean_allocate('Overlap matrix S', s_matrix, basis%nbf, basis%nbf)

    !
    ! Build up the overlap matrix S
    ! S only depends onto the basis set
    call setup_overlap(basis, s_matrix)

    !
    ! Calculate the square root inverse of the overlap matrix S
    ! Eliminate those eigenvalues that are too small in order to stabilize the
    ! calculation
    !
    ! A crucial parameter is defined here: nstate
    call setup_x_matrix(min_overlap, s_matrix, nstate, x_matrix)

    !
    ! Checking (C^x2c)^dagger S C^x2c =? I and overwrite s_matrix_rel, x_matrix_rel,
    ! c_matrix_rel and hamiltonian_kin_nuc_rel if the deviation from I is too large
    !
    if( x2c_ ) then
      if( TRIM(check_CdSC_x2c) == 'yes' ) then
        call check_CdaggerSC_I(basis, electrons, c_matrix_rel, s_matrix_rel, x_matrix_rel, energy_rel, &
        &  hamiltonian_kin_nuc_rel, s_matrix, x_matrix)
      end if
      deallocate(energy_rel)
    end if

    allocate(occupation(nstate, nspin))
    allocate(energy(nstate, nspin))
    !
    ! Build the first occupation array
    ! as the energy are not known yet, set temperature to zero
    call set_occupation(0.0_dp, electrons, magnetization, energy, occupation)

    !
    !
    ! Precalculate the Coulomb integrals here
    !
    !
    ! ERI are to be stored in the module m_eri
    call prepare_eri(basis)


    call calculation_parameters_yaml(basis%nbf, auxil_basis%nbf, nstate)

    !
    ! Attempt to evaluate the peak memory
    !
    if( memory_evaluation_ ) call evaluate_memory(basis%nbf, auxil_basis%nbf, nstate, occupation)


    if( .NOT. pbc_ ) then
      if( .NOT. has_auxil_basis ) then
        !
        ! If no auxiliary basis is given,
        ! then calculate the required 4-center integrals
        call calculate_eri(print_eri_, basis, 0.0_dp)
        !
        ! for Range-separated hybrids, calculate the long-range ERI
        if(calc_type%need_exchange_lr) then
          call calculate_eri(print_eri_, basis, rcut)
        end if

      else

        ! 2-center and 3-center integrals
        call calculate_eri_ri(basis, auxil_basis, 0.0_dp)


        ! If Range-Separated Hybrid are requested
        ! If is_big_restart, these integrals are NOT needed, I chose code this!
        if(calc_type%need_exchange_lr ) then
          ! 2-center and 3-center integrals
          call calculate_eri_ri(basis, auxil_basis, rcut)
        end if

        call reshuffle_distribution_3center()

      end if
    end if
    ! ERI integrals have been computed and stored
    !


    !
    ! Allocate the main arrays
    ! 2D arrays
    call clean_allocate('Kinetic operator T', hamiltonian_kinetic, basis%nbf, basis%nbf)
    call clean_allocate('Nucleus operator V', hamiltonian_nucleus, basis%nbf, basis%nbf)
    call clean_allocate('Fock operator F', hamiltonian_fock, basis%nbf, basis%nbf, nspin)

    !
    ! Try to read a RESTART file if it exists
    if( read_restart_ ) then
      call read_restart(restart_type, restart_input, basis, occupation, c_matrix, energy, hamiltonian_fock)
      ! read_restart may have resized the arrays
      ! occupation, energy and c_matrix should be consistent with nstate
      nstate = SIZE(occupation(:, :), DIM=1)
    else
      restart_type = NO_RESTART
      call clean_allocate('Wavefunctions C', c_matrix, basis%nbf, nstate, nspin)
    end if
    is_restart       = ( restart_type /= NO_RESTART )
    is_big_restart   = ( restart_type == BIG_RESTART )
    is_basis_restart = ( restart_type == BASIS_RESTART )
    if( is_restart .AND. (.NOT.is_big_restart) .AND. (.NOT.is_basis_restart) ) write(stdout, *) 'Restarting from a RESTART file'
    if( is_big_restart   ) write(stdout, *) 'Restarting from a finalized RESTART file'
    if( is_basis_restart ) write(stdout, *) 'Restarting from a finalized RESTART but with a different basis set'
    ! When a BIG RESTART file is provided, assume it contains converged SCF information
    scf_has_converged = is_big_restart


    !
    ! Calculate the parts of the hamiltonian that does not change along
    ! with the SCF cycles
    !

    !
    ! Kinetic energy contribution
    !
    call setup_kinetic(basis, hamiltonian_kinetic)

    !
    ! Nucleus-nucleus interaction
    ! and Nucleus-electron interaction (including ECP)
    !
    if( pbc_ ) then
      call setup_nucleus_periodic(basis, hamiltonian_nucleus, en_gks%nuc_nuc)
    else
      !
      ! Nucleus-nucleus repulsion contribution to the energy
      call nucleus_nucleus_energy(en_gks%nuc_nuc)
      call setup_nucleus(basis, hamiltonian_nucleus)
      if( nelement_ecp > 0 ) then
        call setup_nucleus_ecp(basis, hamiltonian_nucleus)
      end if
    end if

    if( TRIM(parabolic_conf) == 'yes' ) call setup_para_conf(basis, hamiltonian_nucleus)

    !
    ! External electric field
    call setup_electric_field(basis, eext, hamiltonian_nucleus)
    !
    ! Add the Nuclei-Electric Field interaction energy to nuc_nuc
    en_gks%nuc_nuc = en_gks%nuc_nuc + eext

    !If RESTART_TDDFT file exists and is correct, skip the SCF loop and start RT-TDDFT simulation
    if( read_tddft_restart_ ) then
      call check_restart_tddft(nstate, occupation, restart_tddft_is_correct)
      ! When restart_tddft_is_correct  is TRUE, then override scf_has_converged
      if( restart_tddft_is_correct ) scf_has_converged = .TRUE.
    end if


    if( restart_tddft_is_correct .AND. read_tddft_restart_ ) exit


    !
    ! For self-consistent calculations (QSMP2, QSGW, QSCOHSEX) that depend on empty states,
    ! ignore the restart file if it is not a big one
    if( calc_type%selfenergy_technique == QS ) then
      if( restart_type /= BIG_RESTART ) then
        call issue_warning('RESTART file has been ignored, since it does not contain the required empty states')
        is_restart = .FALSE.
      end if
    end if


    if( .NOT. is_restart) then
      if( .NOT. x2c_ ) then
        call init_c_matrix(basis, occupation, x_matrix, hamiltonian_kinetic, hamiltonian_nucleus, c_matrix)
      else
        !
        ! Init. guess for c_matrix_rel
        !
        call init_c_matrix_x2c(basis, c_matrix_rel, x_matrix_rel, hamiltonian_kin_nuc_rel)
      end if
    end if

    call timer_prescf%stop()
    call timers_setstage(TIMING_SCF)


    !
    !
    ! Part 2 / 3 : SCF cycles
    !
    !

    !
    ! Big SCF loop is in there
    ! Only do it if the calculation is NOT a big restart
    if( .NOT. is_big_restart .AND. nscf > 0 ) then
      if( x2c_ ) then

        write(stdout, '(a)')  ' '
        call issue_warning('X2C KS-DFT SCF is currently implemented only for testing')
        write(stdout, '(a)')  ' '

        call scf_loop_x2c(basis,                         &
                          x_matrix_rel, x_matrix,         &
                          s_matrix_rel, s_matrix,         &
                          hamiltonian_kin_nuc_rel,       &
                          occupation, energy,             &
                          c_matrix_rel, c_matrix, en_gks, scf_has_converged)

        nocc=nint(SUM(occupation(:, 1)))
        write(stdout, '(/,a)') ' Comment: The wavefunctions C contain the projected real natural orbitals'
        !MRM: WARNING! After this point, c_matrix contains the nat. orb. representation of the scalar dens. mat.
        !     and the occupation numbers (i.e. occupations(:, 1)) are \in [0, 2].
        write(stdout, '(/,1x,a)')  'Natural occupations: '
        write(stdout, '(8(2x,f14.6))') occupation(:, 1)
        write(stdout, '(1x,a,f14.6)') 'Trace:', SUM(occupation(:, 1))
        write(stdout, *)

      else

        if( .NOT. complex_scf_  .AND. .NOT. bogoliubov_scf_ ) then ! By default we use the real solution of the SCF equations
          call scf_loop(is_restart,                                     &
                        basis,                                          &
                        x_matrix, s_matrix,                             &
                        hamiltonian_kinetic, hamiltonian_nucleus,       &
                        occupation, energy,                             &
                        hamiltonian_fock,                               &
                        c_matrix, en_gks, scf_has_converged)
        else

          if( complex_scf_ ) then
            call issue_warning('Complex SCF is currently implemented only for testing')

            call clean_allocate('Wavefunctions C_cmplx', c_matrix_cmplx, basis%nbf, nstate, nspin)
            call init_c_matrix_cmplx(c_matrix, c_matrix_cmplx)

            call scf_loop_cmplx(is_restart,                                        &
                                basis,                                             &
                                x_matrix, s_matrix,                                &
                                hamiltonian_kinetic, hamiltonian_nucleus,          &
                                occupation, energy,                                &
                                c_matrix, c_matrix_cmplx, en_gks, scf_has_converged)

            write(stdout, '(/,a)') ' Comment: The wavefunctions C contain the projected real natural orbitals'
            !MRM: WARNING! After this point, c_matrix contains the natural orbital representation of the density matrix
            !     and the occupation numbers (i.e. occupations(:, 1)) are \in [0, 2].
            write(stdout, '(/,1x,a)')  'Natural occupations: '
            write(stdout, '(8(2x,f14.6))') occupation(:, 1)
            write(stdout, '(1x,a,f14.6)') 'Trace:', SUM(occupation(:, 1))
            write(stdout, *)
          end if

          if( bogoliubov_scf_ ) then
            call scf_loop(is_restart,                                     &
                          basis,                                          &
                          x_matrix, s_matrix,                             &
                          hamiltonian_kinetic, hamiltonian_nucleus,       &
                          occupation, energy,                             &
                          hamiltonian_fock,                               &
                          c_matrix, en_gks, scf_has_converged, temperature_in=0.0_dp)
            call scf_loop_bogoliubov(is_restart,                                &
                                     basis,                                     &
                                     x_matrix, s_matrix,                        &
                                     hamiltonian_kinetic, hamiltonian_nucleus,  &
                                     occupation, energy,                        &
                                     hamiltonian_fock,                          &
                                     c_matrix, en_gks, scf_has_converged)
          end if

        end if
      end if
    end if

    !
    ! Big RESTART file written if converged
    !
    if( scf_has_converged .AND. print_bigrestart_ ) then
      call write_restart(BIG_RESTART, 'RESTART', basis, occupation, c_matrix, energy, hamiltonian_fock)
    else
      if( print_restart_ ) then
        call write_restart(SMALL_RESTART, 'RESTART', basis, occupation, c_matrix, energy)
      end if
    end if
    if( pbc_ .AND. scf_has_converged ) then
      call write_restart_rhogrid()
    end if

    !
    ! HDF5 file with scf data
    if( scf_has_converged .AND. print_hdf5_ ) then
      call print_restart_hdf5(basis, s_matrix, c_matrix, occupation, energy)
    end if
    if( print_molden_ ) then
      call write_molden_file('molgw.MOLDEN', basis, occupation, energy, c_matrix)
    end if

    !
    ! If requested, evaluate the forces
    if( move_nuclei == 'relax' ) then
      call calculate_force(basis, auxil_basis, occupation, energy, c_matrix)
      call relax_atoms(lbfgs_plan, en_gks%total)
      call output_positions()

      if( MAXVAL(ABS(force(:, :))) < tolforce ) then
        write(stdout, '(1x,a,es16.6,a,es16.6,/)') 'Forces are     converged: ', MAXVAL(ABS(force(:, :))) , '   < ', tolforce
        exit
      else
        write(stdout, '(1x,a,es16.6,a,es16.6,/)') 'Forces are not converged: ', MAXVAL(ABS(force(:, :))) , '   > ', tolforce
        !
        ! If it is not the last step, then deallocate everything and start over
        if( istep /= nstep ) then
          call deallocate_eri()
          if( has_auxil_basis ) call destroy_eri_3center()
          if( has_auxil_basis .AND. calc_type%need_exchange_lr ) call destroy_eri_3center_lr()
          call clean_deallocate('Overlap matrix S', s_matrix)
          call clean_deallocate('Overlap X * X**H = S**-1', x_matrix)
          call clean_deallocate('Fock operator F', hamiltonian_fock)
          call clean_deallocate('Kinetic operator T', hamiltonian_kinetic)
          call clean_deallocate('Nucleus operator V', hamiltonian_nucleus)
          call clean_deallocate('Wavefunctions C', c_matrix)
          deallocate(energy, occupation)
          call destroy_basis_set(basis)
          if(has_auxil_basis) call destroy_basis_set(auxil_basis)
        end if
      end if
    else if( move_nuclei == 'force' ) then
      call calculate_force(basis, auxil_basis, occupation, energy, c_matrix)
    end if

#if defined(HAVE_LIBCINT)
    ! Reinitialize LIBCINT if atoms move
    call destroy_libcint(basis)
    if(has_auxil_basis) call destroy_libcint(auxil_basis)
#endif

  end do geometry_loop



  if( move_nuclei == 'relax' ) then
    call lbfgs_destroy(lbfgs_plan)
  end if
  if( move_nuclei /= 'no' ) call print_force_yaml()

  ! This overrides the value of scf_has_converged
  if( assume_scf_converged_ ) scf_has_converged = .TRUE.
  if( .NOT. scf_has_converged .AND. nscf > 0) then
    call issue_warning('SCF loop is not converged. The postscf calculations (if any) will be skipped. ' // &
                       'Use keyword assume_scf_converged to override this security check')
  end if

  !
  !
  ! Part 3 / 3 : Post-processings
  !
  !
  call timers_setstage(TIMING_POSTSCF)
  call timer_postscf%start()

#if defined(HAVE_LIBCINT)
  call destroy_libcint(basis)
  if( has_auxil_basis .AND. .NOT. pbc_ ) then
    call destroy_libcint(auxil_basis)
    call init_libcint(basis, auxil_basis)
    call init_libcint(auxil_basis)
  else
    call init_libcint(basis)
  end if
#endif

  if ( (.NOT. x2c_) .AND. (.NOT. complex_scf_) ) then
    !
    ! Evaluate spin contamination
    call evaluate_s2_operator(occupation, c_matrix, s_matrix)
  end if

  ! Computing on top of a gaussian calculation
  if( assume_scf_converged_ .AND. TRIM(init_hamiltonian) == 'GAUSSIAN') then
    if( basis%nbf == nstate .AND. basis%gaussian_type == 'CART' ) then
      call read_guess_fchk(c_matrix, file_name, basis, nstate, nspin, energy=energy)
      call write_restart(SMALL_RESTART, 'RESTART', basis, occupation, c_matrix, energy)
    else
      call die(' The number of states is not equal to the number of basis functions in Gaussian for restart.')
    end if
  end if
  if( TRIM(init_hamiltonian) == 'CC4S_FILES' ) then
    if(has_auxil_basis) call destroy_eri_3center()
    call read_cc4s_eigenenergies(basis, nstate, energy, occupation, c_matrix, s_matrix, hamiltonian_fock, cc4s_input)
    call read_cc4s_coulombvertex(cc4s_input)
    call setup_hartreefock_totalenergy_mo(occupation, energy)
  end if

  if( print_cc4s_files_ ) then
    if( TRIM(scf) /= 'HF') then
      call issue_warning("CC4S files are only meaningful when using scf ='HF'. Assuming expert user.")
    end if
    ! Call selfenergy_set_state_range to set up ncore_G and nvirtual_G
    call selfenergy_set_state_range(nstate, occupation)
    call write_cc4s_eigenenergies(occupation(ncore_G+1:nvirtual_G-1,:), &
                                  energy(ncore_G+1:nvirtual_G-1,:), rootname=cc4s_output)
    if( .NOT. pbc_ ) then
      call calculate_eri_3center_mo(c_matrix, ncore_G+1, nvirtual_G-1, ncore_G+1, nvirtual_G-1)
      call write_cc4s_coulombvertex(nauxil_global, eri_3center_mo, rootname=cc4s_output)
      call destroy_eri_3center_mo()
    else
      call calculate_coulombvertex_periodic(c_matrix, rootname=cc4s_output)
      !call calculate_coulombvertex_periodic_legacy(c_matrix)
      !call write_cc4s_coulombvertex(desc_eri3_mo_periodic(M_), eri_3center_mo_periodic, desc=desc_eri3_mo_periodic, &
      !                              rootname=cc4s_output)
      !call destroy_eri_3center_mo_periodic_legacy()
    end if
  end if

  if( print_multipole_ ) then
    !
    ! Evaluate the static dipole
    call static_dipole(basis, occupation, c_matrix, label='gks')
    !
    ! Evaluate the static quadrupole
    call static_quadrupole(basis, occupation, c_matrix)
  end if

  if( pbc_ .AND. cube_state_max - cube_state_min > 0) then
    call write_cube_file_periodic_wfn(c_matrix)
  end if

  if( print_wfn_ ) then
    call plot_wfn(basis, c_matrix)
    call plot_rho('GKS', basis, occupation, c_matrix)
  end if
  if( print_cube_ ) call plot_cube_wfn('GKS', basis, occupation, c_matrix)
  if( print_wfn_files_ )  then
    call print_wfn_file('GKS', basis, occupation, c_matrix, en_gks%total, energy, print_all=print_all_MO_wfn_file_)
  end if
  if( print_pdos_ ) then
    call clean_allocate('Square-Root of Overlap S{1/2}', s_matrix_sqrt, basis%nbf, basis%nbf)
    call setup_sqrt_overlap(s_matrix, s_matrix_sqrt)
    call mulliken_pdos(basis, s_matrix, c_matrix, occupation, energy)
    call lowdin_pdos(basis, s_matrix_sqrt, c_matrix, occupation, energy)
    call clean_deallocate('Square-Root of Overlap S{1/2}', s_matrix_sqrt)
  end if
  if( print_spatial_extension_ ) call spatial_extension(basis, c_matrix)
  if( print_dens_traj_ ) call plot_rho_traj_bunch_contrib(nstate, basis, occupation, c_matrix, 0, 0.0_dp)
  if( print_dens_traj_points_set_ ) call plot_rho_traj_points_set_contrib(nstate, basis, occupation, c_matrix, 0, 0.0_dp)
  !
  ! Do NOFT optimization
  !
  if( calc_type%is_noft ) then

    en_noft = en_gks
    if( x2c_ ) then ! relativistic
      call noft_energy(basis, occupation, en_noft%total, en_noft%nuc_nuc,  &
      &               c_matrix_rel=c_matrix_rel, hkin_nuc_rel=hamiltonian_kin_nuc_rel)
    else              ! non-relativistic
      call noft_energy(basis, occupation, en_noft%total, en_noft%nuc_nuc, &
      &               Aoverlap=s_matrix, c_matrix=c_matrix, hkin=hamiltonian_kinetic, hnuc=hamiltonian_nucleus)
    end if

    write(stdout, '(a,2x,f19.10,/)') ' NOFT Total Energy (Ha):', en_noft%total
    write(stdout, '(/,1x,a)')  'Natural occupations: '
    write(stdout, '(8(2x,f14.6))') occupation(:, 1)
    write(stdout, '(1x,a,f14.6)') 'Trace:', SUM(occupation(:, 1))
    write(stdout, *)

  end if

  !
  ! Do scGW (finite-temperature self-consistent GW)
  !
  if( calc_type%is_scgw ) then

    en_mbpt = en_gks
    call calculate_scgw(basis, occupation, energy, c_matrix, hamiltonian_kinetic, hamiltonian_nucleus, hamiltonian_fock, &
                        en_mbpt)

  end if

  !
  ! RT-TDDFT Simulation (only if SCF cycles were converged)
  !
  if( calc_type%is_real_time .AND. scf_has_converged ) then
    call realtime_tddft_propagation(basis, auxil_basis, occupation, c_matrix, restart_tddft_is_correct)
  end if



  !
  ! Calculate or read a correlated density matrix
  !
  if( ( read_fchk /= 'NO' &
        .OR. TRIM(pt_density_matrix) /= 'NO' &
        .OR. use_correlated_density_matrix_ ) &
      .AND. scf_has_converged ) then
    call get_dm_mbpt(basis, auxil_basis, occupation, energy, c_matrix, s_matrix, &
                     hamiltonian_kinetic, hamiltonian_nucleus, hamiltonian_fock)
  end if

  call clean_deallocate('Overlap matrix S', s_matrix)
  call clean_deallocate('Kinetic operator T', hamiltonian_kinetic)
  call clean_deallocate('Nucleus operator V', hamiltonian_nucleus)
  call clean_deallocate('H_rel in RKB', hamiltonian_kin_nuc_rel)
  call clean_deallocate('Overlap X * X**H = S**-1', x_matrix)
  call clean_deallocate('Full RKB S matrix', s_matrix_rel)
  call clean_deallocate('Full RKB X matrix', x_matrix_rel)

  !
  ! Prepare the diagonal of the matrix Sigma_x - Vxc
  ! for the forthcoming GW or PT corrections
  if( calc_type%selfenergy_approx > 0 .AND. calc_type%selfenergy_technique /= QS ) then
    call clean_allocate('Sigx - Vxc', exchange_m_vxc, nstate, nstate, nspin)
    call setup_exchange_m_vxc(basis, occupation, energy, c_matrix, hamiltonian_fock, exchange_m_vxc)
  end if

  !
  ! Linear-response time dependent calculations work for BSE and TDDFT
  ! or coupled-pertubed HF/KS
  ! (only if the SCF cycles were converged)
  if( ( TRIM(postscf) == 'TD' .OR. TRIM(postscf) == 'BSE' .OR. TRIM(postscf) == 'BSE-RPA' ) &
        .AND. scf_has_converged ) then
    call wpol%init(nstate, occupation, 0)
    call polarizability(basis, occupation, energy, c_matrix, wpol, print_optical_spectrum=.TRUE., &
                        calculate_w=.FALSE.)
    call wpol%destroy()
  end if

  if( ( TRIM(postscf) == 'CPHF' .OR. TRIM(postscf) == 'CPKS' ) .AND. scf_has_converged ) then
    call wpol%init(nstate, occupation, 0)
    call coupled_perturbed(basis, occupation, energy, c_matrix, wpol) ! Internally, it will call polarizability
    call wpol%destroy()
  end if

  !
  ! If RSH calculations were performed, then deallocate the LR integrals which
  ! are not needed anymore
  !
  if( calc_type%need_exchange_lr ) call deallocate_eri_4center_lr()
  if( has_auxil_basis .AND. calc_type%need_exchange_lr ) call destroy_eri_3center_lr()


  !
  ! CI calculation (only if SCF cycles were converged)
  !
  if( calc_type%is_ci .AND. scf_has_converged ) then
    if( nspin /= 1 ) call die('molgw: CI calculations need spin-restriction. Set nspin to 1')

    !
    ! Set the range of states on which to evaluate the self-energy
    call selfenergy_set_state_range(nstate, occupation)

    if( virtual_fno_ ) then
      call calculate_virtual_fno(basis, nstate, nsemax, occupation, energy, c_matrix)
    end if
    if(has_auxil_basis) then
      call calculate_eri_3center_mo(c_matrix)
    else
      call calculate_eri_4center_mo_uks(c_matrix, 1, MIN(nstate, nvirtualg-1))  ! TODO set the nstate_min to a more finely tuned value
    end if

    call prepare_ci(basis, MIN(nstate, nvirtualg-1), ncoreg, c_matrix)

    call full_ci_nelectrons(0, NINT(electrons), ci_spin_multiplicity-1, en_gks%nuc_nuc)

    if(calc_type%is_selfenergy) then
      if( ci_greens_function == 'BOTH' .OR. ci_greens_function == 'HOLES' ) then
        call full_ci_nelectrons( 1, NINT(electrons)-1, 1, en_gks%nuc_nuc)
      end if
      if( ci_greens_function == 'BOTH' .OR. ci_greens_function == 'ELECTRONS' ) then
        call full_ci_nelectrons(-1, NINT(electrons)+1, 1, en_gks%nuc_nuc)
      end if
      call full_ci_nelectrons_selfenergy(energy)
    end if


    if(has_auxil_basis) then
      call destroy_eri_3center_mo()
    else
      call destroy_eri_4center_mo_uks()
    end if

    call destroy_ci()

    if( virtual_fno_ ) then
      call destroy_fno(basis, nstate, energy, c_matrix)
    end if

  end if


  !
  ! final evaluation for RPAx total energy
  ! (can also use imaginary freqs. to speed-up dRPA (RPA) and dRPA (RPA+)
  !
  if( TRIM(postscf(1:3)) == 'RPA' .OR. TRIM(postscf) == 'BSE-I' ) then
    en_mbpt = en_gks
    call acfd_total_energy(basis, occupation, energy, c_matrix, hamiltonian_fock, en_mbpt)
  end if

  !
  ! final evaluation for MP2 total energy
  !
  if( calc_type%is_mp2 ) then
    call selfenergy_set_state_range(nstate, occupation)

    if( .NOT. x2c_ ) then ! non-relativistic

      if( .NOT. complex_scf_ ) then ! real

        if(has_auxil_basis) then
          call mp2_energy_ri(occupation, energy, c_matrix, en_gks%mp2)
        else
          call mp2_energy(occupation, c_matrix, energy, en_gks%mp2)
        end if
        if( correlation_singles_ ) then
          call correlation_energy_singles(basis, occupation, energy, c_matrix, hamiltonian_fock, en_gks%singles)
        endif

      else                         ! complex

        if(has_auxil_basis) then
          call mp2_energy_ri_cmplx(occupation, energy, c_matrix_cmplx, en_gks%mp2)
        else
          call issue_warning('MP2 with complex orbitals is available only with RI')
          en_gks%mp2 = 0.0_dp
        end if

      end if

      write(stdout, '(a,2x,f19.10)') ' MP2 Energy       (Ha):', en_gks%mp2
      write(stdout, *)
      en_gks%total = en_gks%nuc_nuc + en_gks%kinetic + en_gks%nucleus + en_gks%hartree + en_gks%exx + en_gks%mp2 + en_gks%singles
      
      if(kappa_hybrid /= zero) then
        en_gks%total = en_gks%nuc_nuc + en_gks%kinetic + en_gks%nucleus + en_gks%hartree + en_gks%exx_hyb + en_gks%xc &
                       + en_gks%mp2 + en_gks%singles
      end if

    else                    ! relativistic

      if(has_auxil_basis) then
        call mp2_energy_ri_x2c(2*nstate, nocc, energy, c_matrix_rel, en_gks%mp2, en_gks%exx)
      else
        call issue_warning('X2C MP2 is available only with RI')
        en_gks%exx = 0.0_dp
        en_gks%mp2 = 0.0_dp
      end if

      write(stdout, '(a,2x,f19.10)') ' MP2 Energy       (Ha):', en_gks%mp2
      write(stdout, *)
      en_gks%total = en_gks%nuc_nuc + en_gks%kin_nuc + en_gks%hartree + en_gks%exx + en_gks%mp2 + en_gks%singles

      if(kappa_hybrid /= zero) then
        en_gks%total = en_gks%nuc_nuc + en_gks%kin_nuc + en_gks%hartree + en_gks%exx_hyb + en_gks%xc + en_gks%mp2 + en_gks%singles
      end if

    end if

    write(stdout, '(a,2x,f19.10)') ' MP2 Total Energy (Ha):', en_gks%total
    write(stdout, *)

  end if


  !
  ! final evaluation for MP3 total energy
  !
  if( calc_type%is_mp3 ) then
    if(has_auxil_basis) then
      call mp3_energy_ri(occupation, energy, c_matrix, en_gks%mp3)
    else
      call die('MP3 energy without RI not implemented')
    end if
    write(stdout, '(a,2x,f19.10)') ' MP3 Energy       (Ha):', en_gks%mp3
    write(stdout, *)

    en_gks%total = en_gks%total + en_gks%mp3

    if(kappa_hybrid/=zero) then
      en_gks%total = en_gks%nuc_nuc + en_gks%kinetic + en_gks%nucleus + en_gks%hartree + en_gks%exx_hyb + en_gks%xc + en_gks%mp3
    end if

    write(stdout, '(a,2x,f19.10)') ' MP3 Total Energy (Ha):', en_gks%total
    write(stdout, *)

  end if

  if( calc_type%is_mp2 .OR. calc_type%is_mp3 ) then
    call print_energy_yaml('mbpt energy', en_gks)
  end if


  !
  ! Self-energy calculation: PT2, GW, GWGamma, COHSEX
  ! (only if the SCF cycles were converged)
  if( calc_type%selfenergy_approx > 0 .AND. calc_type%selfenergy_technique /= QS .AND. scf_has_converged ) then
    en_mbpt = en_gks
    call selfenergy_evaluation(basis, occupation, energy, c_matrix, exchange_m_vxc, en_mbpt)
    call print_energy_yaml('mbpt energy', en_mbpt)
    call clean_deallocate('Sigx - Vxc', exchange_m_vxc)
  end if


  !
  ! Cleanly exiting the code
  !
  if( pbc_ ) then
    call destroy_fft_grid()
  end if
  call destroy_eri_3center_mo(force=.TRUE.)
  if( x2c_ ) then
    call clean_deallocate('Full RKB wavefunctions C', c_matrix_rel)
  endif
  call clean_deallocate('Wavefunctions C_cmplx', c_matrix_cmplx)
  call clean_deallocate('Wavefunctions C', c_matrix)
  call clean_deallocate('Fock operator F', hamiltonian_fock)
  deallocate(energy, occupation)

  call deallocate_eri()
  if(has_auxil_basis) call destroy_eri_3center()

  call destroy_basis_set(basis)
  if( has_auxil_basis .AND. .NOT. pbc_ ) call destroy_basis_set(auxil_basis)
  call destroy_atoms()

#if defined(HAVE_LIBCINT)
  call destroy_libcint(basis)
  if(has_auxil_basis) call destroy_libcint(auxil_basis)
#endif

  call destroy_cart_to_pure_transforms()

  call timer_postscf%stop()
  call timer_molgw%stop()

  call this_is_the_end()

#if defined(HAVE_ELPA)
  call elpa_uninit()
#endif

#if defined(HAVE_HDF5)
  call hdf_finalize()
#endif

end program molgw


!=========================================================================
