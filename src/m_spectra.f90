!=========================================================================
! This file is part of MOLGW.
! Author: Fabien Bruneval
!
! This module contains
! the routines to extract the optical spectra, stopping power in linear-response
!
!=========================================================================
#include "molgw.h"
module m_spectra
  use m_definitions
  use m_timing
  use m_warning
  use m_memory
  use m_mpi
  use m_scalapack
  use m_cart_to_pure
  use m_inputparam
  use m_basis_set
  use m_spectral_function
  use m_hamiltonian_onebody







  implicit none

contains


!=========================================================================
subroutine optical_spectrum(is_triplet_currently, basis, occupation, c_matrix, chi, xpy_matrix, xmy_matrix, eigenvalue, &
                            bare_eigenvalue)

  logical, intent(in)                 :: is_triplet_currently
  type(basis_set), intent(in)         :: basis
  real(dp), intent(in)                :: occupation(:, :), c_matrix(:, :, :)
  type(spectral_function), intent(in) :: chi
  real(dp), intent(in)                :: xpy_matrix(:, :)
  real(dp), intent(in)                :: xmy_matrix(:, :)
  real(dp), intent(in)                :: eigenvalue(:)
  real(dp), intent(in), optional      :: bare_eigenvalue(:)
  !=====
  integer                            :: nstate, m_x, n_x
  integer                            :: gt
  integer                            :: nexc, iexc
  integer                            :: t_ia, t_jb
  integer                            :: t_ia_global, t_jb_global
  integer                            :: istate, astate, iaspin
  integer                            :: mpspin
  integer                            :: iomega, idir, jdir
  integer, parameter                  :: nomega=1000
  complex(dp)                        :: omega(nomega)
  real(dp)                           :: coeff(2*chi%npole_reso), trace
  real(dp)                           :: dynamical_pol(nomega, 3, 3), photoabsorp_cross(nomega, 3, 3)
  real(dp)                           :: static_polarizability(3, 3)
  real(dp), allocatable              :: oscillator_strength(:)
  real(dp)                           :: trk_sumrule, mean_excitation
  real(dp), allocatable              :: dipole_ao(:, :, :), dipole_mo(:, :, :, :)
  real(dp), allocatable              :: residue(:, :)
  integer                            :: dynpolfile
  integer                            :: photocrossfile
  integer                            :: parityi, parityj, reflectioni, reflectionj
  character(len=32)                  :: symsymbol
  character(len=6)                   :: char6
  !=====TransDens
  character(len=200)                 :: file_name
  real(dp)                           :: xpy_global(2*chi%npole_reso)
  integer                            :: icubefile
  real(dp), allocatable               :: phi(:, :), transdens(:)
  real(dp), parameter                 :: length=3.499470_dp
  real(dp)                           :: rr(3)
  real(dp)                           :: xmin, xmax, ymin, ymax, zmin, zmax
  real(dp)                           :: dx, dy, dz
  integer                            :: ix, iy, iz, iatom, igrid, ntot
  real(dp)                           :: basis_function_r(basis%nbf)
  real(dp)                           :: start, finish, start2, finish2, start3, finish3
  !=====


  !
  ! Calculate the spectrum now
  !
  call timer_spectrum%start()

  write(stdout, '(/,a)') ' Calculate the optical spectrum'

  gt = get_gaussian_type_tag(basis%gaussian_type)
  nstate = SIZE(c_matrix, DIM=2)
  m_x = SIZE(xpy_matrix, DIM=1)
  n_x = SIZE(xpy_matrix, DIM=2)

  nexc = nexcitation
  if( nexc == 0 ) nexc = chi%npole_reso

  !
  ! First precalculate all the needed dipole in the basis set
  !
  call setup_dipole_ao(basis, dipole_ao)

  !
  ! Get the dipole oscillator strength on states
  allocate(dipole_mo(nstate, nstate, nspin, 3))

  do idir=1, 3
    do mpspin=1, nspin
      dipole_mo(:, :, mpspin, idir) = MATMUL( TRANSPOSE( c_matrix(:, :, mpspin) ) , &
                                              MATMUL( dipole_ao(:, :, idir) , c_matrix(:, :, mpspin) ) )
    end do
  end do

  deallocate(dipole_ao)


  allocate(residue(3, nexc))

  residue(:, :) = 0.0_dp
  do t_ia=1, m_x
    t_ia_global = rowindex_local_to_global(iprow_sd, nprow_sd, t_ia)
    istate = chi%transition_table(1, t_ia_global)
    astate = chi%transition_table(2, t_ia_global)
    iaspin = chi%transition_table(3, t_ia_global)

    ! Let use (i <-> j) symmetry to halve the loop
    do t_jb=1, n_x
      t_jb_global = colindex_local_to_global(ipcol_sd, npcol_sd, t_jb)

      if( t_jb_global <= nexc) then
        residue(:, t_jb_global) = residue(:, t_jb_global) &
                     + dipole_mo(istate, astate, iaspin, :) * xpy_matrix(t_ia, t_jb) * SQRT(spin_fact)
      end if
    end do

  end do
  call world%sum(residue)

  deallocate(dipole_mo)


  if( is_iomaster .AND. print_yaml_ ) then
    write(unit_yaml, '(/,a)')  'optical spectrum:'
    write(unit_yaml, '(4x,a)') 'excitations:'
    if( is_triplet_currently ) then
      write(unit_yaml, '(8x,a)') 'spin multiplicity: triplet'
    else
      write(unit_yaml, '(8x,a)') 'spin multiplicity: singlet'
    end if
    write(unit_yaml, '(8x,a)') 'energies:'
    write(unit_yaml, '(12x,a)') 'units: eV'
    do iexc=1, nexc
      write(char6, '(i6)') iexc
      write(unit_yaml, '(12x,a6,a,1x,es18.8)') ADJUSTL(char6), ':', eigenvalue(iexc) * Ha_eV
    end do
    if( print_bare_energy_ .AND. PRESENT(bare_eigenvalue) ) then
      write(unit_yaml, '(8x,a)') 'bare energy contribution:'
      write(unit_yaml, '(12x,a)') 'units: eV'
      do iexc=1, nexc
        write(char6, '(i6)') iexc
        write(unit_yaml, '(12x,a6,a,1x,es18.8)') ADJUSTL(char6), ':', bare_eigenvalue(iexc) * Ha_eV
      end do
    end if
  end if

  write(stdout, '(/,5x,a)') 'Excitation energies (eV)     Oscil. strengths   [Symmetry] '

  trk_sumrule=0.0_dp
  mean_excitation=0.0_dp

  allocate(oscillator_strength(nexc))

  if( is_iomaster .AND. print_yaml_ ) then
      write(unit_yaml, '(8x,a)') 'transitions:'
  end if

  do t_jb_global=1, nexc
    t_jb = colindex_global_to_local('S', t_jb_global)

    if( is_triplet_currently ) then
      oscillator_strength(t_jb_global) = 0.0_dp
    else
      oscillator_strength(t_jb_global) = 2.0_dp/3.0_dp &
                     * DOT_PRODUCT(residue(:, t_jb_global), residue(:, t_jb_global)) * eigenvalue(t_jb_global)
    end if
    trk_sumrule = trk_sumrule + oscillator_strength(t_jb_global)
    mean_excitation = mean_excitation + oscillator_strength(t_jb_global) * LOG( eigenvalue(t_jb_global) )


    if( is_triplet_currently ) then
      symsymbol='3'
    else
      symsymbol='1'
    end if

    !
    ! Test the parity in case of molecule with inversion symmetry

    t_ia_global = 0
    do t_ia=1, m_x
      ! t_jb is zero if the proc is not in charge of this process
      if( t_jb /=0 ) then
        if( 0.5_dp * ABS( xpy_matrix(t_ia, t_jb) + xmy_matrix(t_ia, t_jb) ) > 0.1_dp ) then
          t_ia_global = rowindex_local_to_global(iprow_sd, nprow_sd, t_ia)
          exit
        end if
      end if
    end do
    call world%max(t_ia_global)
    if( t_ia_global == 0 ) cycle

    istate = chi%transition_table(1, t_ia_global)
    astate = chi%transition_table(2, t_ia_global)
    iaspin = chi%transition_table(3, t_ia_global)
    if(planar) then
      reflectioni = wfn_reflection(nstate, basis, c_matrix, istate, iaspin)
      reflectionj = wfn_reflection(nstate, basis, c_matrix, astate, iaspin)
      select case(reflectioni*reflectionj)
      case( 1)
        symsymbol=TRIM(symsymbol)//'(A1, B2 or Ap )'
      case(-1)
        symsymbol=TRIM(symsymbol)//'(A2, B1 or App)'
      end select
    end if
    if(inversion) then
      parityi = wfn_parity(nstate, basis, c_matrix, istate, iaspin)
      parityj = wfn_parity(nstate, basis, c_matrix, astate, iaspin)
      select case(parityi*parityj)
      case( 1)
        symsymbol=TRIM(symsymbol)//'g'
      case(-1)
        symsymbol=TRIM(symsymbol)//'u'
      end select
    end if

    if(t_jb_global <= 30) then
      write(stdout, '(1x,a,1x,i4.4,a3,2(f18.8,2x),5x,a32)') 'Exc.', t_jb_global, ' : ', &
                 eigenvalue(t_jb_global)*Ha_eV, oscillator_strength(t_jb_global), symsymbol
    end if

    !
    ! Output the transition coefficients
    coeff(:) = 0.0_dp
    xpy_global(:) = 0.0_dp
    do t_ia=1, m_x
      t_ia_global = rowindex_local_to_global('S',t_ia)
      istate = chi%transition_table(1, t_ia_global)
      astate = chi%transition_table(2, t_ia_global)
      if( t_jb /= 0 ) then
        ! Resonant
        coeff(                 t_ia_global) = 0.5_dp * ( xpy_matrix(t_ia, t_jb) + xmy_matrix(t_ia, t_jb) ) / SQRT(2.0_dp)
        ! Anti-Resonant
        coeff(chi%npole_reso + t_ia_global) = 0.5_dp * ( xpy_matrix(t_ia, t_jb) - xmy_matrix(t_ia, t_jb) ) / SQRT(2.0_dp)
        xpy_global(            t_ia_global) = xpy_matrix(t_ia, t_jb)
      end if
    end do
    call world%sum(coeff)
    call world%sum(xpy_global)

    ! Transition densities output in cube files
    if( t_jb_global >= cube_state_min .AND. t_jb_global <= cube_state_max .AND. nspin == 1 .AND. print_transition_density_ ) then
      xmin =MIN(MINVAL( xatom(1, :) ), MINVAL( xbasis(1, :) )) - length
      xmax =MAX(MAXVAL( xatom(1, :) ), MAXVAL( xbasis(1, :) )) + length
      ymin =MIN(MINVAL( xatom(2, :) ), MINVAL( xbasis(2, :) )) - length
      ymax =MAX(MAXVAL( xatom(2, :) ), MAXVAL( xbasis(2, :) )) + length
      zmin =MIN(MINVAL( xatom(3, :) ), MINVAL( xbasis(3, :) )) - length
      zmax =MAX(MAXVAL( xatom(3, :) ), MAXVAL( xbasis(3, :) )) + length
      dx = (xmax-xmin)/REAL(cube_nx, dp)
      dy = (ymax-ymin)/REAL(cube_ny, dp)
      dz = (zmax-zmin)/REAL(cube_nz, dp)
      ntot = cube_nx * cube_ny * cube_nz

      if( is_iomaster ) then
        allocate(phi(basis%nbf, nspin))
        allocate(transdens(ntot))
        write(file_name, '(a,i2.2,a)') 'trans-density_', t_jb_global, '.cube'
        open(newunit=icubefile, file=file_name)
        write(icubefile, '(a,i4)') 'cube file generated from MOLGW', t_jb_global
        write(icubefile, '(a,i4)') 'Transition density for excitation number', t_jb_global
        write(icubefile, '(i6,3(f12.6,2x))') natom, xmin, ymin, zmin
        write(icubefile, '(i6,3(f12.6,2x))') cube_nx, dx, 0., 0.
        write(icubefile, '(i6,3(f12.6,2x))') cube_ny, 0., dy, 0.
        write(icubefile, '(i6,3(f12.6,2x))') cube_nz, 0., 0., dz

        do iatom=1, natom
          write(icubefile, '(i6,4(2x,f12.6))') NINT(zatom(iatom)), 0.0, xatom(:, iatom)
        end do

        igrid = 0
        do ix=1, cube_nx
          rr(1) = xmin + (ix-1)*dx
          do iy=1, cube_ny
            rr(2) = ymin + (iy-1)*dy
            do iz=1, cube_nz
              rr(3) = zmin + (iz-1)*dz
              igrid = igrid + 1

              call calculate_basis_functions_r(basis, rr, basis_function_r)
              phi(:, 1) = MATMUL( basis_function_r(:) , c_matrix(:, :, 1) )

              transdens(igrid)= 0.0_dp
              do t_ia_global=1, chi%npole_reso
                istate = chi%transition_table(1, t_ia_global)
                astate = chi%transition_table(2, t_ia_global)
                transdens(igrid) = transdens(igrid) + xpy_global(t_ia_global) * phi(istate, 1) * phi(astate, 1)
              end do ! t_ia_global

            end do ! iz
          end do ! iy
        end do ! ix

        do igrid=1, ntot
          write(icubefile, '(e16.8)') SQRT(2.0_dp) * transdens(igrid)
        end do
        deallocate(phi, transdens)

        close(icubefile)
      end if
    end if

    if( is_iomaster .AND. print_yaml_ ) then
      write(char6, '(i6)') t_jb_global
      write(unit_yaml, '(12x,a6,a)') ADJUSTL(char6), ':'
      do t_ia_global=1, chi%npole_reso
        istate = chi%transition_table(1, t_ia_global)
        astate = chi%transition_table(2, t_ia_global)
        if( ABS(coeff(t_ia_global)) > 0.05_dp ) &
          write(unit_yaml, '(16x,a,i6,a,i6,a,es18.8,a,a,a)') '- [', istate, ', ', astate, ', ', &
                  coeff(t_ia_global), ', "', TRIM(symsymbol), '" ]'
        if( ABS(coeff(chi%npole_reso+t_ia_global)) > 0.05_dp ) &
          write(unit_yaml, '(16x,a,i6,a,i6,a,es18.8,a,a,a)') '- [', astate, ', ', istate, ', ', &
                  coeff(chi%npole_reso+t_ia_global), ', "', TRIM(symsymbol), '" ]'
      end do
    end if

    if( t_jb_global <= 30 ) then
      do t_ia_global=1, chi%npole_reso
        istate = chi%transition_table(1, t_ia_global)
        astate = chi%transition_table(2, t_ia_global)
        ! Resonant
        if( ABS(coeff(                   t_ia_global)) > 0.1_dp )  &
          write(stdout, '(8x,i4,a,i4,1x,f12.5)') istate, ' -> ', astate, coeff(t_ia_global)
        ! Anti-Resonant
        if( ABS(coeff(chi%npole_reso+t_ia_global)) > 0.1_dp )  &
          write(stdout, '(8x,i4,a,i4,1x,f12.5)') istate, ' <- ', astate, coeff(chi%npole_reso+t_ia_global)

      end do

      write(stdout, *)

    end if
  end do

  if( is_iomaster .AND. print_yaml_ ) then
    write(unit_yaml, '(8x,a)') 'oscillator strengths:'
    do iexc=1, nexc
      write(char6, '(i6)') iexc
      write(unit_yaml, '(12x,a6,a,1x,es18.8)') ADJUSTL(char6), ':', oscillator_strength(iexc)
    end do
  end if

  if( is_iomaster .AND. print_yaml_ .AND. print_transition_dipole_ ) then
    write(unit_yaml, '(8x,a)') 'transition dipoles:'
    write(unit_yaml, '(12x,a)') 'units: bohr'
    do iexc=1, nexc
      write(char6, '(i6)') iexc
      write(unit_yaml, '(12x,a6,a,es18.8,a,es18.8,a,es18.8,a)') ADJUSTL(char6), ': [', &
              residue(1, iexc), ', ', residue(2, iexc), ', ', residue(3, iexc), ']'
    end do
  end if

  deallocate(oscillator_strength)

  !
  ! For some calculation conditions, the rest of the subroutine is irrelevant
  ! So skip it! Skip it!
  if( is_triplet_currently ) then
    deallocate(residue)
    return
  end if


  !
  ! Calculate the dynamical dipole polarizability
  ! and the static dipole polarizability
  !
  ! Set the frequency mesh
  omega(1)     =MAX( 0.0_dp      , MINVAL(ABS(eigenvalue(:)))-10.00/Ha_eV)
  !omega(nomega)=MIN(200.0_dp/Ha_eV,MAXVAL(ABS(eigenvalue(:)))+10.00/Ha_eV)
  omega(nomega)=MIN(50.0_dp/Ha_eV, MAXVAL(ABS(eigenvalue(:)))+10.00/Ha_eV)
  do iomega=2, nomega-1
    omega(iomega) = omega(1) + ( omega(nomega)-omega(1) ) /REAL(nomega-1, dp) * (iomega-1)
  end do
  ! Add the broadening
  omega(:) = omega(:) + ieta

  dynamical_pol(:, :, :) = 0.0_dp
  static_polarizability(:, :) = 0.0_dp
  do t_ia=1, nexc
    forall(idir=1:3, jdir=1:3)
      dynamical_pol(:, idir, jdir) = dynamical_pol(:, idir, jdir) &
                           + residue(idir, t_ia) * residue(jdir, t_ia) &
                             * ( AIMAG( -1.0_dp  / ( omega(:) - eigenvalue(t_ia) ) ) &
                                 - AIMAG( -1.0_dp  / ( omega(:) + eigenvalue(t_ia) ) ) )
      static_polarizability(idir, jdir) = static_polarizability(idir, jdir) &
                     + 2.0_dp * residue(idir, t_ia) * residue(jdir, t_ia) / eigenvalue(t_ia)
    end forall
  end do
  !
  ! Get the photoabsorption cross section
  do iomega=1, nomega
    photoabsorp_cross(iomega, :, :) = 4.0_dp * pi * REAL(omega(iomega), dp) / c_speedlight * dynamical_pol(iomega, :, :)
  end do

  write(stdout, '(/,a)')     ' TRK sum rule: the two following numbers should compare well'
  write(stdout, '(a,f12.6)') ' Sum over oscillator strengths: ', trk_sumrule
  write(stdout, '(a,f12.6)') '   Number of valence electrons: ', SUM( occupation(ncore_W+1:, :) )

  write(stdout, '(/,a,f12.6)') ' Mean excitation energy (eV): ', EXP( mean_excitation / trk_sumrule ) * Ha_eV

  write(stdout, '(/,a)') ' Static dipole polarizability:'
  trace = 0.0_dp
  do idir=1, 3
    write(stdout, '(3(4x,f12.6))') static_polarizability(idir, :)
    trace = trace + static_polarizability(idir, idir) / 3.0_dp
  end do
  write(stdout, '(a,f12.6)') ' Static dipole polarizability trace: ', trace

  if( is_iomaster .AND. print_yaml_ ) then
    write(unit_yaml, '(8x,a,es18.8)') 'trk sum rule: ', trk_sumrule
    write(unit_yaml, '(8x,a,es18.8)') 'mean excitation energy: ', EXP( mean_excitation / trk_sumrule ) * Ha_eV
    write(unit_yaml, '(8x,a)')        'static polarizability:'
    do idir=1, 3
      do jdir=1, 3
        write(unit_yaml, '(12x,a,es18.8)') '- ', static_polarizability(idir, jdir)
      end do
    end do
  end if

  if( is_iomaster ) then

    open(newunit=dynpolfile, file='dynamical_dipole_polarizability.dat', form='formatted')
    open(newunit=photocrossfile, file='photoabsorption_cross_section.dat', form='formatted')
    write(dynpolfile, '(a)') '#  Imaginary part of dynamical dipole polarizability'
    write(dynpolfile, '(a)') '#  omega (eV)   Average     xx    yx    zx    xy    yy    zy    xz    yz    zz'
    write(photocrossfile, '(a)') '#  Imaginary part of dynamical dipole polarizability'
    write(photocrossfile, '(a)') '#  omega (eV)   Average     xx    yx    zx    xy    yy    zy    xz    yz    zz'
    do iomega=1, nomega
      write(dynpolfile, '(11(e18.8,2x))') REAL(omega(iomega), dp)*Ha_eV,                                      &
                                           ( dynamical_pol(iomega, 1, 1) + dynamical_pol(iomega, 2, 2) &
                                             + dynamical_pol(iomega, 3, 3) ) / 3.0_dp, &
                                           dynamical_pol(iomega, :, :)
      write(photocrossfile, '(11(e18.8,2x))') REAL(omega(iomega), dp)*Ha_eV,                                      &
                                             ( photoabsorp_cross(iomega, 1, 1) &
                                              + photoabsorp_cross(iomega, 2, 2) &
                                              + photoabsorp_cross(iomega, 3, 3) ) / 3.0_dp, &
                                             photoabsorp_cross(iomega, :, :)
    end do

    close(dynpolfile)
    close(photocrossfile)

  end if


  deallocate(residue)

  call timer_spectrum%stop()

end subroutine optical_spectrum


!=========================================================================
subroutine stopping_power(basis, c_matrix, chi, xpy_matrix, eigenvalue)

  type(basis_set), intent(in)         :: basis
  real(dp), intent(in)                :: c_matrix(:, :, :)
  type(spectral_function), intent(in) :: chi
  real(dp), intent(in)                :: xpy_matrix(:, :)
  real(dp), intent(in)                :: eigenvalue(chi%npole_reso)
  !=====
  integer                            :: nstate, m_x, n_x
  integer                            :: nqradial
  real(dp)                           :: dqradial
  integer                            :: nq
  integer                            :: gt
  integer                            :: t_ia, t_jb
  integer                            :: t_ia_global, t_jb_global
  integer                            :: nmat
  integer                            :: istate, astate, iaspin
  integer                            :: mpspin
  complex(dp), allocatable            :: gos_ao(:, :), gos_mo(:, :, :, :)
  complex(dp), allocatable            :: gos_tddft(:)
  integer                            :: iqs, iq, iiq, iqradial
  real(dp)                           :: fnq(chi%npole_reso)
  real(dp), allocatable               :: qvec_list(:, :), wq(:)
  real(dp), allocatable               :: bethe_sumrule(:)
  real(dp)                           :: qvec(3), qq
  integer                            :: iv
  real(dp)                           :: stopping_cross_section(nvel_projectile)
  !real(dp)                           :: stopping_exc(nvel_projectile,chi%npole_reso)
  real(dp)                           :: vlist(3, nvel_projectile), vv
  integer                            :: stride
  integer                            :: nq_batch
  integer                            :: fstopping
  !=====


  call timer_stopping%start()

  ! The stopping power is calculated for velocities proportional to vel_projectile
  if( NORM2(vel_projectile(:)) < 1.0e-6_dp ) then
    call issue_warning('stopping power: vel_projectile is zero. Skip the calculation')
    call timer_stopping%stop()
    return
  end if

  nqradial = stopping_nq
  dqradial = stopping_dq
  nq = nqradial
  allocate(qvec_list(3, nq), wq(nq), bethe_sumrule(nq))

  write(stdout, '(/,a)') ' Calculate the stopping power in a spherical system'
  gt = get_gaussian_type_tag(basis%gaussian_type)
  nstate = SIZE(c_matrix, DIM=2)
  m_x = SIZE(xpy_matrix, DIM=1)
  n_x = SIZE(xpy_matrix, DIM=2)

  if (nspin/=1) then
    msg='no nspin/=1 allowed'
    call issue_warning(msg)
    return
  end if

  stride = nprow_sd * npcol_sd
  write(stdout, *) 'Parallelize GOS calculation over ', stride


  !
  ! Setup the entire list of projectile velocities
  !
  do iv=1, nvel_projectile
    vlist(:, iv) = vel_projectile(:) * iv
  end do

  !
  ! Setup the entire q-vector list
  !
  do iqradial=1, nqradial
    qq = iqradial * dqradial
    qvec_list(1, iqradial) = 0.0_dp
    qvec_list(2, iqradial) = 0.0_dp
    qvec_list(3, iqradial) = qq
    wq(iqradial)          = dqradial
  end do

  if( print_yaml_ .AND. is_iomaster ) then
    write(unit_yaml, '(/,a)') 'stopping power:'
    write(unit_yaml, '(4x,a)') 'unit: a.u.'
    write(unit_yaml, '(4x,a)') 'q vectors:'
    do iq=1, nq
      write(unit_yaml, '(8x,a,es16.6,a,es16.6,a,es16.6,a)') '- [', qvec_list(1, iq), ' , ', &
                                                qvec_list(2, iq), ' , ', qvec_list(3, iq), ']'
    end do
  end if

  nmat=chi%npole_reso
  allocate(gos_tddft(chi%npole_reso))

  write(stdout, '(/,1x,a,f8.3,a,f8.3)') 'Loop over q-vectors from ', NORM2(qvec_list(:, 1)), ' to ', NORM2(qvec_list(:, nq))
  write(stdout, '(5x,a,f8.3)') 'with increment:', dqradial
  bethe_sumrule(:) = 0.0_dp
  stopping_cross_section(:) = 0.0_dp
  !stopping_exc(:,:) = 0.0_dp
  do iqs=1, nq, stride

    nq_batch = MIN(nq, iqs+stride-1) - iqs + 1
    allocate(gos_mo(nstate, nstate, nspin, nq_batch))
    gos_mo(:, :, :, :) = 0.0_dp

    do iiq=1, nq_batch
      if( iiq /= iprow_sd + 1 + nprow_sd * ipcol_sd ) cycle
      iq = iqs + iiq - 1
      qvec(:) = qvec_list(:, iq)
      ! Get the gos oscillator strength on states
      call setup_gos_ao(basis, qvec, gos_ao)

      do mpspin=1, nspin
        gos_mo(:, :, mpspin, iiq) = MATMUL( TRANSPOSE( c_matrix(:, :, mpspin) ) ,  MATMUL( gos_ao(:, :) , c_matrix(:, :, mpspin) ) )
      end do
      deallocate(gos_ao)
    end do

    call world%sum(gos_mo)

    do iiq=1, nq_batch
      iq = iqs + iiq - 1
      qvec(:) = qvec_list(:, iq)
      gos_tddft(:) = (0.0_dp, 0.0_dp)
      do t_ia=1, m_x
        t_ia_global = rowindex_local_to_global(iprow_sd, nprow_sd, t_ia)
        istate = chi%transition_table(1, t_ia_global)
        astate = chi%transition_table(2, t_ia_global)
        iaspin = chi%transition_table(3, t_ia_global)

        ! Use (i <-> j) symmetry to halve the loop
        do t_jb=1, n_x
          t_jb_global = colindex_local_to_global(ipcol_sd, npcol_sd, t_jb)

          gos_tddft(t_jb_global) = gos_tddft(t_jb_global) &
                       + gos_mo(istate, astate, iaspin, iiq) * xpy_matrix(t_ia, t_jb) * SQRT(spin_fact)
        end do

      end do
      call world%sum(gos_tddft)


      fnq(:) = 2.0_dp * ABS( gos_tddft(:) )**2 * eigenvalue(:) / SUM( qvec(:)**2 )
      bethe_sumrule(iq) = SUM(fnq(:))
      !do t_ia=1,nmat
      !  write(1234,*) NORM2(qvec),eigenvalue(t_ia),fnq(t_ia)
      !end do

      write(stdout, '(1x,a,f8.3,a,f12.6)') 'Bethe sumrule for q', NORM2(qvec(:)), ':', bethe_sumrule(iq)

      do iv=1, nvel_projectile
        vv = NORM2(vlist(:, iv))
        do t_ia=1, nmat
          if( NORM2(qvec) > eigenvalue(t_ia) / vv )   &
               stopping_cross_section(iv) = stopping_cross_section(iv) + ( 4.0_dp * pi ) / vv**2  &
                                              * fnq(t_ia)  / NORM2(qvec) * wq(iq)
          !if( NORM2(qvec) > eigenvalue(t_ia) / vv )   &
          !     stopping_exc(iv,t_ia) = stopping_exc(iv,t_ia) + ( 4.0_dp * pi ) / vv**2  &
          !                                     * fnq(t_ia)  / NORM2(qvec) * wq(iq)
        end do

      end do
    end do

    deallocate(gos_mo)

  end do

  deallocate(gos_tddft)

  if( print_yaml_ .AND. is_iomaster )  then
    write(unit_yaml, '(4x,a)') 'bethe sum rule:'
    do iq=1, nq
      write(unit_yaml, '(8x,a,es16.6,a,es16.6,a)') '- [', NORM2(qvec_list(:, iq)), ' , ', bethe_sumrule(iq), ']'
    end do
  end if

  write(stdout, *) 'Electronic stopping cross section: v, S0 (a.u.)'
  open(newunit=fstopping, file='stopping.dat')
  do iv=1, nvel_projectile
    write(stdout, '(1x,a,3(1x,f6.3),a,f12.6)') 'velocity ', vlist(:, iv), ' : ', stopping_cross_section(iv)
    write(fstopping, '(4(2x,es18.8))') vlist(:, iv), stopping_cross_section(iv)
  end do
  write(stdout, *)
  close(fstopping)

  !do t_ia=1,nmat
  !  write(2000+t_ia,*) '#', &
  !      chi%transition_table(1,MAXLOC(ABS(xpy_matrix(:,t_ia)),DIM=1)),&
  !      chi%transition_table(2,MAXLOC(ABS(xpy_matrix(:,t_ia)),DIM=1))
  !end do
  !do iv=1,nvel_projectile
  !  vv = NORM2(vlist(:,iv))
  !  do t_ia=1,12 ! nmat
  !    write(stdout,'(i6,1x,2(2x,f12.6))') t_ia,vv,stopping_exc(iv,t_ia)
  !  end do
  !end do

  if( print_yaml_ .AND. is_iomaster )  then
    write(unit_yaml, '(4x,a)') 'stopping cross section:'
    do iv=1, nvel_projectile
      write(unit_yaml, '(8x,a,es16.6,a,es16.6,a,es16.6,a,es16.6,a)') '- [', vlist(1, iv), ' , ', &
                                                                          vlist(2, iv), ' , ', vlist(3, iv), ' , ', &
                                                                          stopping_cross_section(iv), ']'
    end do
  end if


  deallocate(qvec_list, wq, bethe_sumrule)

  call timer_stopping%stop()


end subroutine stopping_power


!=========================================================================
subroutine stopping_power_3d(basis, c_matrix, chi, xpy_matrix, desc_x, eigenvalue)

  integer, intent(in)                 :: desc_x(NDEL)
  type(basis_set), intent(in)         :: basis
  real(dp), intent(in)                :: c_matrix(:, :, :)
  type(spectral_function), intent(in) :: chi
  real(dp), intent(in)                :: xpy_matrix(:, :)
  real(dp), intent(in)                :: eigenvalue(:)
  !=====
  real(dp), parameter                 :: QMAX = 10.0_dp ! cutoff on maximum q norm to save time
  real(dp)                           :: vlist(3, nvel_projectile), vv, v1(3), v2(3), v3(3)
  integer                            :: gt, nstate
  integer                            :: t_ia, t_jb
  integer                            :: nmat
  integer                            :: istate, astate, iaspin
  integer                            :: mpspin
  complex(dp), allocatable            :: gos_ao(:, :), gos_mo(:, :, :)
  complex(dp)                        :: gos_tddft
  real(dp)                           :: fnq
  real(dp)                           :: qvec(3), qq
  integer                            :: iv, idir
  real(dp)                           :: stopping_cross_section(nvel_projectile)
  real(dp)                           :: stopping_exc(nvel_projectile, chi%npole_reso)
  integer                            :: stride
  integer                            :: nq_batch
  integer                            :: fstopping
  integer, parameter                  :: ncostheta=200  ! from 0 to 1
  integer, parameter                  :: nphi=6         ! from 0 to 2pi
  integer                            :: iphi, icostheta
  real(dp)                           :: phi, costheta, dphi, dcostheta
  real(dp), allocatable               :: xpy_matrix_global(:, :)
  logical                            :: print_exc=.FALSE.
  !=====


  call timer_stopping%start()

  ! The stopping power is calculated for velocities proportional to vel_projectile
  if( NORM2(vel_projectile(:)) < 1.0e-6_dp ) then
    call issue_warning('stopping power: vel_projectile is zero. Skip the calculation')
    call timer_stopping%stop()
    return
  end if

  write(stdout, '(/,a)') ' Calculate the stopping power for a 3d system'
  gt = get_gaussian_type_tag(basis%gaussian_type)
  nstate = SIZE(c_matrix, DIM=2)

  if (nspin/=1) then
    msg='no nspin/=1 allowed'
    call issue_warning(msg)
    return
  end if

  call clean_allocate('temporary non-distributed X+Y matrix', xpy_matrix_global, chi%npole_reso, chi%npole_reso)
  call gather_distributed_copy(desc_x, xpy_matrix, xpy_matrix_global)

  !
  ! Setup the entire velocity list
  !
  do iv=1, nvel_projectile
    vlist(:, iv) = vel_projectile(:) * iv
  end do

  !
  ! Set the 3 axis (v1, v2, v3)
  ! v3 is along v
  ! v1 and v2 are orthogonal to v
  !
  v3(:) = vel_projectile(:) / NORM2(vel_projectile(:))
  ! if v3 has no component along x, then v1 will be (1 0 0)
  if( ABS(v3(1)) < 1.0e-6_dp ) then
    v1(1) = 1.0_dp
    v1(2) = 0.0_dp
    v1(3) = 0.0_dp
  else
    v1(1) = -v3(2)
    v1(2) = v3(1)
    v1(3) = 0.0_dp
    v1(:) = v1(:) / NORM2(v1(:))
  end if
  call cross_product(v1, v3, v2)
  v2(:) = -v2(:)

  stopping_cross_section(:) = 0.0_dp
  stopping_exc(:, :) = 0.0_dp
  fnq = 0.0_dp
  !phi = [ 0.0_dp, pi/2.0_dp, 0.0_dp]
  !costheta = [ 0.0_dp, 0.0_dp, 1.0_dp ]

  do iv=1, nvel_projectile

    !open(2000+iv)
    !write(2000+iv,*) 'n ','fnq  ','qq   ','costheta     ','phi'

    write(stdout, *) 'iv/nvel_projectile', iv, ' / ', nvel_projectile
    vv = NORM2(vlist(:, iv))
    !do idir = 1, 3
    do icostheta=1, ncostheta
      costheta  = REAL(icostheta, dp) / REAL(ncostheta, dp)
      dcostheta = 1.0_dp / REAL(ncostheta, dp)
      do iphi=1, nphi
        phi  = 2.0_dp * pi * REAL(iphi-1, dp) / REAL(nphi, dp)
        dphi = 2.0_dp * pi / REAL(nphi, dp)

        ! Poor man parallelization
        if( MODULO( iphi-1 + nphi*(icostheta-1), world%nproc ) /= world%rank ) cycle

        do t_jb=1, chi%npole_reso

          qq = ABS(eigenvalue(t_jb) / ( vv * costheta ))
          !qvec(1) = qq * SQRT( 1 - costheta**2 ) * COS(phi)
          !qvec(2) = qq * SQRT( 1 - costheta**2 ) * SIN(phi)
          !qvec(3) = qq * costheta
          qvec(:) = qq * SQRT( 1 - costheta**2 ) * COS(phi) * v1(:) &
                  + qq * SQRT( 1 - costheta**2 ) * SIN(phi) * v2(:) &
                  + qq * costheta * v3(:)
          if( qq > QMAX ) cycle

          call setup_gos_ao(basis, qvec, gos_ao)

          allocate(gos_mo(nstate, nstate, nspin))
          gos_mo(:, :, :) = 0.0_dp
          do mpspin=1, nspin
            gos_mo(:, :, mpspin) = MATMUL( TRANSPOSE( c_matrix(:, :, mpspin) ) ,  MATMUL( gos_ao(:, :) , c_matrix(:, :, mpspin) ) )
          end do
          deallocate(gos_ao)
          ! call world%sum(gos_mo)

          gos_tddft = (0.0_dp, 0.0_dp)
          do t_ia=1, chi%npole_reso
            istate = chi%transition_table(1, t_ia)
            astate = chi%transition_table(2, t_ia)
            iaspin = chi%transition_table(3, t_ia)

            gos_tddft = gos_tddft &
                           + gos_mo(istate, astate, iaspin) * xpy_matrix_global(t_ia, t_jb) * SQRT(spin_fact)
          end do
          deallocate(gos_mo)
          fnq = 2.0_dp * ABS( gos_tddft )**2 * eigenvalue(t_jb) / SUM( qvec(:)**2 )

          stopping_exc(iv, t_jb) = stopping_exc(iv, t_jb) + 2.0_dp / vv**2  &
                                              * fnq  * dphi * dcostheta    / ABS(costheta)

          !write(2000+iv,'(1x,i5.2,4(2x,f12.6))') t_jb,fnq,qq,costheta(idir),phi(idir)

        end do

      end do
    end do
    !close(2000+iv)
  end do ! velocity

  call world%sum(stopping_exc)
  stopping_cross_section(:) = SUM(stopping_exc(:, :), DIM=2)

  call clean_deallocate('temporary non-distributed X+Y matrix', xpy_matrix_global)

  write(stdout, *) 'Electronic stopping cross section: v, S0 (a.u.)'
  open(newunit=fstopping, file='stopping3d.dat')
  do iv=1, nvel_projectile
    write(stdout, '(1x,a,3(1x,f6.3),a,f12.6)') 'velocity ', vlist(:, iv), ' : ', stopping_cross_section(iv)
    write(fstopping, '(4(2x,es18.8))') vlist(:, iv), stopping_cross_section(iv)
    if( print_exc ) then
      vv = NORM2(vlist(:, iv))
      do t_jb=1, 15
        write(2000+t_jb, '(2(2x,f12.6))') vv, stopping_exc(iv, t_jb)
      end do
    end if
  end do
  write(stdout, *)
  close(fstopping)


  if( print_yaml_ .AND. is_iomaster )  then
    write(unit_yaml, '(4x,a)') 'stopping cross section 3d:'
    do iv=1, nvel_projectile
      write(unit_yaml, '(8x,a,es16.6,a,es16.6,a,es16.6,a,es16.6,a)') '- [', vlist(1, iv), ' , ', &
                                                                          vlist(2, iv), ' , ', vlist(3, iv), ' , ', &
                                                                          stopping_cross_section(iv), ']'
    end do
  end if

  call timer_stopping%stop()

end subroutine stopping_power_3d


!=========================================================================
end module m_spectra
!=========================================================================
