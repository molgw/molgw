!=========================================================================
! This file is part of MOLGW.
! Author: Fabien Bruneval
!
! This module contains
! the methods to deal with the basis set and basis functions
! It works for both wavefunctions basis sets and auxiliary basis sets
!
!=========================================================================
#include "molgw.h"
module m_basis_set
  use m_definitions
  use m_warning
  use m_timing
  use m_mpi
  use m_elements
  use m_string_tools, only: orbital_momentum_name, append_to_list
  use m_atoms
  use m_ecp
  use m_gaussian
  use m_cart_to_pure


  implicit none

  type basis_function
    integer                      :: shell_index                ! This basis function belongs to a shell of basis functions
                                                               ! with the same exponents and angular momentum
    integer                      :: index_in_shell             !
    integer                      :: am                         ! Angular momentum number: l=0, 1, 2, 3 ...
    character(len=1)             :: amc                        ! Angular momentum letter: s, p, d, f ...
    integer                      :: nx, ny, nz                   ! Angular momentum for cartesian gaussians
    integer                      :: mm                         ! Angular momentum for pure gaussians
    integer                      :: icenter                    ! Centered on which atom
    real(dp)                     :: x0(3)                      ! Coordinates of the gaussian center
    real(dp)                     :: v0(3)                      ! Velocity of the gaussian center
    integer                      :: ngaussian                  ! Number of primitive gausssians
    type(gaussian), allocatable  :: g(:)                       ! The primitive gaussian functions
    real(dp), allocatable        :: coeff(:)                   ! Their mixing coefficients
    real(dp)                     :: radius                     ! define radius as the 1.0/SQRT(MINVAl(g(:)%alpha))
  end type

  type shell_type
    integer               :: am
    integer               :: ng
    real(dp), allocatable :: alpha(:)
    real(dp), allocatable :: coeff(:)
    real(dp)              :: x0(3)
    real(dp)              :: v0(3)
    integer               :: icenter
    integer               :: istart, iend                ! index of the shell's basis functions in the final basis set
    integer               :: istart_cart, iend_cart      ! index of the shell's basis functions in the cartesian basis set
  end type shell_type


  !
  ! A basis set is a list of basis functions
  type basis_set
    !
    ! The list
    integer                          :: ammax           ! Maximum angular momentum contained in the basis set
    integer                          :: nbf             ! Number of basis functions in the basis set
    integer                          :: nbf_cart        ! Number of underlying Cartesian functions in the basis set
    integer                          :: nshell          ! Number of shells in the basis sets
                                                        ! A shell is a group of basis functions sharing:
                                                        ! the same center,
                                                        ! the same exponents,
                                                        ! the same mixing coefficients
                                                        ! and the same angular momentum
    character(len=4)                  :: gaussian_type  ! CART or PURE
    type(basis_function), allocatable :: bfc(:)         ! Cartesian basis function
    type(basis_function), allocatable :: bff(:)         ! Final basis function (can be Cartesian or Pure)
    type(shell_type), allocatable     :: shell(:)

    integer(C_INT) :: LIBCINT_natm, LIBCINT_nbas
    integer(C_INT) :: LIBCINT_offset
    integer(C_INT), allocatable :: LIBCINT_atm(:, :)
    integer(C_INT), allocatable :: LIBCINT_bas(:, :)
    real(C_DOUBLE), allocatable :: LIBCINT_env(:)

  end type basis_set

  private :: form_n_list


contains


!=========================================================================
subroutine init_basis_set(basis_path, basis_name, ecp_basis_name, gaussian_type, &
                          even_tempered_alpha, even_tempered_beta, even_tempered_n_list, basis)

  character(len=*), intent(in) :: basis_path
  character(len=100), intent(in) :: basis_name(:)
  character(len=4), intent(in) :: gaussian_type
  character(len=100), intent(in) :: ecp_basis_name(:)
  real(dp), intent(in)           :: even_tempered_alpha, even_tempered_beta
  character(len=*), intent(in)   :: even_tempered_n_list
  type(basis_set), intent(out)   :: basis
  !=====
  character(len=200)            :: basis_filename
  integer                       :: jbf, ng, ig
  integer                       :: ishell, ishell_file
  integer                       :: jbf_cart
  real(dp), allocatable         :: alpha(:), coeff(:)
  logical                       :: file_exists
  integer                       :: basisfile
  integer                       :: am_read, nshell_file
  logical, parameter            :: normalized=.TRUE.
  integer                       :: icenter
  integer                       :: index_in_shell
  integer                       :: nx, ny, nz, mm
  real(dp)                      :: x0(3)
  real(dp)                      :: v0(3)
  integer, allocatable :: n_list(:)
  integer :: il, ils
  real(dp), allocatable :: even_tempered_exponent(:)
  integer, allocatable  :: even_tempered_am(:)
  !=====

  basis%nbf           = 0
  basis%nbf_cart      = 0
  basis%nshell        = 0
  basis%gaussian_type = gaussian_type

  !
  ! Loop over basis centers
  !
  do icenter=1, ncenter_basis
    if( nelement_ecp > 0 ) then
      if( ANY( element_ecp(:) == zbasis(icenter) ) ) then
        basis_filename = ADJUSTL(TRIM(basis_path) // '/' // TRIM(ADJUSTL(element_name(zbasis(icenter)))) &
                        // '_' // TRIM(ecp_basis_name(icenter)))
        if( TRIM(capitalize(ecp_basis_name(icenter))) == 'NONE' ) cycle
      else
        basis_filename = ADJUSTL(TRIM(basis_path) // '/' // TRIM(ADJUSTL(element_name(zbasis(icenter)))) &
                       // '_' // TRIM(basis_name(icenter)))
        if( TRIM(capitalize(basis_name(icenter))) == 'NONE' ) cycle
      end if
    else
      basis_filename = ADJUSTL(TRIM(basis_path) // '/' // TRIM(ADJUSTL(element_name(zbasis(icenter)))) &
                     // '_' // TRIM(basis_name(icenter)))
      if( TRIM(capitalize(basis_name(icenter))) == 'NONE' ) cycle
    end if

    if( INDEX(capitalize(basis_filename), 'EVEN_TEMPERED' ) ==  0 ) then
      inquire(file=TRIM(basis_filename), exist=file_exists)
      if(.NOT.file_exists) then
        write(stdout, '(1x,a,a)') 'Looking for file ', TRIM(basis_filename)
        write(stdout, '(1x,a)')   'Remember the basis directory path is obtained (by priority order) from:'
        write(stdout, '(1x,a)')   '  1. the input variable basis_path'
        write(stdout, '(1x,a)')   '  2. the environment variable MOLGW_BASIS_PATH'
        write(stdout, '(1x,a)')   '  3. the location of the sources'
        call die('init_basis_set: basis set file not found')
      end if

      !
      ! read first to get all the dimensions
      open(newunit=basisfile, file=TRIM(basis_filename), status='old')
      read(basisfile, *) nshell_file
      if(nshell_file<1) call die('ERROR in basis set file')
      do ishell=1, nshell_file
        read(basisfile, *) ng, am_read
        if( ng < 1 ) call die('ERROR in basis set file')
        if( am_read == 10 ) call die('Deprecated basis set file with shared exponent SP orbitals. Please split them')
        basis%nbf_cart = basis%nbf_cart + number_basis_function_am('CART'             , am_read)
        basis%nbf      = basis%nbf      + number_basis_function_am(basis%gaussian_type, am_read)
        basis%nshell   = basis%nshell   + 1
        do ig=1, ng
          read(basisfile, *)
        end do
      end do
      close(basisfile)

    else
      !
      ! in case of even-tempered basis, parse the options that matters for the dimensions
      call form_n_list(even_tempered_n_list, n_list)

      do il=1, SIZE(n_list(:))
        basis%nbf_cart = basis%nbf_cart + number_basis_function_am('CART'             , il-1) * n_list(il)
        basis%nbf      = basis%nbf      + number_basis_function_am(basis%gaussian_type, il-1) * n_list(il)
        basis%nshell   = basis%nshell   + n_list(il)
      end do
      deallocate(n_list)
    end if

  end do

  allocate(basis%bfc(basis%nbf_cart))
  allocate(basis%bff(basis%nbf))
  allocate(basis%shell(basis%nshell))

  jbf         = 0
  jbf_cart    = 0
  ishell      = 0
  do icenter=1, ncenter_basis

    if( nelement_ecp > 0 ) then
      if( ANY( element_ecp(:) == zbasis(icenter) ) ) then
        basis_filename = ADJUSTL(TRIM(basis_path) // '/' // TRIM(ADJUSTL(element_name(zbasis(icenter)))) &
                        // '_' // TRIM(ecp_basis_name(icenter)))
        if( TRIM(capitalize(ecp_basis_name(icenter))) == 'NONE' ) cycle
      else
        basis_filename = ADJUSTL(TRIM(basis_path) // '/' // TRIM(ADJUSTL(element_name(zbasis(icenter)))) &
                       // '_' // TRIM(basis_name(icenter)))
        if( TRIM(capitalize(basis_name(icenter))) == 'NONE' ) cycle
      end if
    else
      basis_filename = ADJUSTL(TRIM(basis_path) // '/' // TRIM(ADJUSTL(element_name(zbasis(icenter)))) &
                      // '_' //TRIM(basis_name(icenter)))
      if( TRIM(capitalize(basis_name(icenter))) == 'NONE' ) cycle
    end if


    if( INDEX(capitalize(basis_filename), 'EVEN_TEMPERED' ) ==  0 ) then
      open(newunit=basisfile, file=TRIM(basis_filename), status='old')
      read(basisfile, *) nshell_file
    else
      call form_n_list(even_tempered_n_list, n_list)
      nshell_file = SUM(n_list(:))
      allocate(even_tempered_exponent(nshell_file))
      allocate(even_tempered_am(nshell_file))
      write(stdout, '(/,1x,a,i4)')         'Even-tempered basis is constructed for center: ', icenter
      write(stdout, '(1x,a25,es16.4)')     'Parameter    alpha: ', even_tempered_alpha
      write(stdout, '(1x,a25,es16.4)')     'Parameter     beta: ', even_tempered_beta
      write(stdout, '(1x,a25,*(i3,1x))')   'Parameter     lmax: ', SIZE(n_list(:))-1
      write(stdout, '(1x,a25,*(i3,1x))')   'Parameter   n_list: ', n_list(:)
      ishell_file = 0
      do il=1, SIZE(n_list(:))
        do ils=1, n_list(il)
          ishell_file = ishell_file + 1
          even_tempered_am(ishell_file)       = il-1
          even_tempered_exponent(ishell_file) = even_tempered_alpha * even_tempered_beta**( ((ils+2)/2-1)*(2*MODULO(ils, 2)-1) )
          write(stdout, '(5x,a,es16.6,1x,i2)') '* even-tempered basis function (exponent, angular momentum):', &
                                              even_tempered_exponent(ishell_file), even_tempered_am(ishell_file)
        end do
      end do
    end if

    do ishell_file=1, nshell_file
      ishell = ishell + 1

      if( INDEX(capitalize(basis_filename), 'EVEN_TEMPERED' ) ==  0 ) then
        read(basisfile, *) ng, am_read
        allocate(alpha(ng), coeff(ng))

        do ig=1, ng
          read(basisfile, *) alpha(ig), coeff(ig)
        end do
      else
        ng      = 1
        am_read = even_tempered_am(ishell_file)
        allocate(alpha(1), coeff(1))
        alpha(1) = even_tempered_exponent(ishell_file)
        coeff(1) = even_tempered_exponent(ishell_file)

      end if

      x0(:) = xbasis(:, icenter)
      v0(:) = vel_basis(:, icenter)

      !
      ! Shell setup
      !

      basis%shell(ishell)%am      = am_read
      basis%shell(ishell)%icenter = icenter
      basis%shell(ishell)%x0(:)   = x0(:)
      basis%shell(ishell)%v0(:)   = v0(:)
      basis%shell(ishell)%ng      = ng
      allocate(basis%shell(ishell)%alpha(ng))
      allocate(basis%shell(ishell)%coeff(ng))
      basis%shell(ishell)%alpha(:)    = alpha(:)
      basis%shell(ishell)%istart      = jbf + 1
      basis%shell(ishell)%iend        = jbf + number_basis_function_am(gaussian_type, am_read)
      basis%shell(ishell)%istart_cart = jbf_cart + 1
      basis%shell(ishell)%iend_cart   = jbf_cart + number_basis_function_am('CART', am_read)

      ! shell%coeff(:) is setup just after the basis functions


      !
      ! Basis function setup
      !

      !
      ! Ordering of Libint as explained in Kenny et al. J. Comput Chem. 29, 562 (2008).
      !
      nx = am_read
      ny = 0
      nz = 0
      index_in_shell = 0
      do
        ! Add the new basis function
        jbf_cart = jbf_cart + 1
        index_in_shell = index_in_shell + 1
        call init_basis_function(normalized, ng, nx, ny, nz, icenter, x0, v0, alpha, coeff, ishell, &
                                 index_in_shell, basis%bfc(jbf_cart))
        if(basis%gaussian_type == 'CART') then
          jbf = jbf + 1
          call init_basis_function(normalized, ng, nx, ny, nz, icenter, x0, v0, alpha, coeff, ishell, &
                                   index_in_shell, basis%bff(jbf))
        end if

        ! Break the loop when nz is equal to l
        if( nz == am_read ) exit

        if( nz < am_read - nx ) then
          ny = ny - 1
          nz = nz + 1
        else
          nx = nx - 1
          ny = am_read - nx
          nz = 0
        end if

      end do

      index_in_shell = 0
      if(basis%gaussian_type == 'PURE') then
        do mm=-am_read, am_read
          jbf = jbf + 1
          index_in_shell = index_in_shell + 1
          call init_basis_function_pure(normalized, ng, am_read, mm, icenter, x0, v0, alpha, coeff, ishell, &
                                        index_in_shell, basis%bff(jbf))
        end do
      end if

      !
      ! Include here the normalization part that does not depend on (nx, ny, nz)
      basis%shell(ishell)%coeff(:) = basis%bfc(jbf_cart-number_basis_function_am(gaussian_type, am_read)+1)%coeff(:) &
               * ( 2.0_dp / pi )**0.75_dp * 2.0_dp**am_read * alpha(:)**( 0.25_dp * ( 2.0_dp*am_read + 3.0_dp ) )

      deallocate(alpha, coeff)
    end do

    if( INDEX(capitalize(basis_filename), 'EVEN_TEMPERED' ) ==  0 ) then
      close(basisfile)
    else
      deallocate(even_tempered_am, even_tempered_exponent)
      deallocate(n_list)
    end if

    !
    ! END OF THE LOOP OVER BASIS CENTERS
  end do ! icenter

  ! Find the maximum angular momentum employed in the basis set
  basis%ammax = MAXVAL(basis%bfc(:)%am)

  !
  ! Define the radius of each basis function as
  ! r = 1/√α with α from the slowest decaying primitive
  do jbf=1, basis%nbf
    basis%bff(jbf)%radius = 1.0_dp / SQRT( MINVAl(basis%bff(jbf)%g(:)%alpha) )
  end do
  do jbf=1, basis%nbf_cart
    basis%bfc(jbf)%radius = 1.0_dp / SQRT( MINVAl(basis%bfc(jbf)%g(:)%alpha) )
  end do

  call echo_basis_summary(basis)

end subroutine init_basis_set


!=========================================================================
subroutine split_basis_set(basis, basis_t, basis_p)

  type(basis_set), intent(in)    :: basis
  type(basis_set), intent(out)   :: basis_t, basis_p
  !=====
  integer                       :: ibf, ibf_p, ibf_t
  integer                       :: ishell, ishell_p, ishell_t
  integer                       :: ibf_cart, ibf_cart_p, ibf_cart_t
  integer                       :: iatom
  !=====

  !! basis set is split into moving (P) and fixed (T+G) centered basis
  !! first get size info for allocation

  basis_p%nbf           = 0
  basis_p%nbf_cart      = 0
  basis_p%nshell        = 0
  basis_p%gaussian_type = basis%gaussian_type

  do ibf = 1, basis%nbf
    if ( ANY( ABS(basis%bff(ibf)%v0) > 1.0e-4 ) ) then       ! == if moving
      basis_p%nbf = basis_p%nbf + 1
    end if
  end do

  do ibf_cart = 1, basis%nbf_cart
    if ( ANY( ABS(basis%bfc(ibf_cart)%v0) > 1.0e-4 ) ) then
      basis_p%nbf_cart = basis_p%nbf_cart + 1
    end if
  end do

  do ishell = 1, basis%nshell
    if ( ANY( ABS(basis%shell(ishell)%v0) > 1.0e-4 ) ) then
      basis_p%nshell = basis_p%nshell + 1
    end if
  end do

  basis_t%nbf           = basis%nbf - basis_p%nbf
  basis_t%nbf_cart      = basis%nbf_cart - basis_p%nbf_cart
  basis_t%nshell        = basis%nshell - basis_p%nshell
  basis_t%gaussian_type = basis%gaussian_type

  ! The moving-basis code assumes that the moving functions come after all the fixed ones
  do ibf = 1, basis_t%nbf
    if( ANY( ABS(basis%bff(ibf)%v0) > 1.0e-4 ) ) &
      call die('split_basis_set: the basis functions moving with the projectile must come last')
  end do
  do ishell = 1, basis_t%nshell
    if( ANY( ABS(basis%shell(ishell)%v0) > 1.0e-4 ) ) &
      call die('split_basis_set: the basis shells moving with the projectile must come last')
  end do

  !! allocate bff, bfc and shell for T/P basis_set
  !! then assign each of them one by one from the original big basis_set

  allocate( basis_p%bff(basis_p%nbf) )
  allocate( basis_p%bfc(basis_p%nbf_cart) )
  allocate( basis_p%shell(basis_p%nshell) )

  allocate( basis_t%bff(basis_t%nbf) )
  allocate( basis_t%bfc(basis_t%nbf_cart) )
  allocate( basis_t%shell(basis_t%nshell) )

  ibf_p = 0
  ibf_t = 0
  do ibf = 1, basis%nbf
    if ( ANY( ABS(basis%bff(ibf)%v0) > 1.0e-4 ) ) then
      ibf_p = ibf_p + 1
      basis_p%bff(ibf_p) = basis%bff(ibf)
    else
      ibf_t = ibf_t + 1
      basis_t%bff(ibf_t) = basis%bff(ibf)
    end if
  end do

  ibf_cart_p = 0
  ibf_cart_t = 0
  do ibf_cart = 1, basis%nbf_cart
    if ( ANY( ABS(basis%bfc(ibf_cart)%v0) > 1.0e-4 ) ) then
      ibf_cart_p = ibf_cart_p + 1
      basis_p%bfc(ibf_cart_p) = basis%bfc(ibf_cart)
    else
      ibf_cart_t = ibf_cart_t + 1
      basis_t%bfc(ibf_cart_t) = basis%bfc(ibf_cart)
    end if
  end do

  ishell_p = 0
  ishell_t = 0
  do ishell = 1, basis%nshell
    if( ANY( ABS(basis%shell(ishell)%v0) > 1.0e-4 ) ) then
      ishell_p = ishell_p + 1
      basis_p%shell(ishell_p) = basis%shell(ishell)
      basis_p%shell(ishell_p)%istart = basis%shell(ishell)%istart - basis_t%nbf
      basis_p%shell(ishell_p)%iend = basis%shell(ishell)%iend - basis_t%nbf
      basis_p%shell(ishell_p)%istart_cart = basis%shell(ishell)%istart_cart - basis_t%nbf_cart
      basis_p%shell(ishell_p)%iend_cart = basis%shell(ishell)%iend_cart - basis_t%nbf_cart
    else
      ishell_t = ishell_t + 1
      basis_t%shell(ishell_t) = basis%shell(ishell)
    end if
  end do

  !! Find the maximum angular momentum employed in T/P basis set
  basis_t%ammax = MAXVAL(basis_t%bfc(:)%am)
  basis_p%ammax = MAXVAL(basis_p%bfc(:)%am)

  write(stdout, '(/,1x,a)') '==== TARGET basis summary ===='
  call echo_basis_summary(basis_t)

  write(stdout, '(/,1x,a)') '==== PROJECTILE basis summary ===='
  call echo_basis_summary(basis_p)


end subroutine split_basis_set

!=========================================================================
subroutine moving_basis_set(new_basis)

  type(basis_set), intent(inout) :: new_basis
  !=====
  real(dp)                      :: xproj_basis(3)
  integer                       :: jbf, ng, ig
  integer                       :: ishell
  integer                       :: jbf_cart
  real(dp), allocatable          :: alpha(:), coeff(:)
  integer                       :: am
  logical, parameter             :: normalized=.TRUE.
  integer                       :: index_in_shell
  integer                       :: nx, ny, nz, mm
  integer                       :: proj_iatom
  !=====
  ! Projectile is always the last of atom/atom_basis list

  do ishell = 1, new_basis%nshell
    if( ANY( ABS(new_basis%shell(ishell)%v0) > 1.0e-4 ) ) then

      proj_iatom = new_basis%shell(ishell)%icenter
      xproj_basis(:) = xbasis(:, proj_iatom)

      ! Update projectile position
      new_basis%shell(ishell)%x0(:)   = xproj_basis(:)

      ! Basis function setup
      !
      am             = new_basis%shell(ishell)%am
      ng             = new_basis%shell(ishell)%ng
      jbf            = new_basis%shell(ishell)%istart - 1
      jbf_cart       = new_basis%shell(ishell)%istart_cart - 1

      allocate(alpha(ng), coeff(ng))
      alpha(:)       = new_basis%shell(ishell)%alpha(:)

      nx             = am
      ny             = 0
      nz             = 0
      index_in_shell = 0

      do
        ! Update projectile basis functions
        jbf_cart        = jbf_cart + 1
        index_in_shell  = index_in_shell + 1
        coeff(:)        = new_basis%bfc(jbf_cart)%coeff(:)
        do ig = 1, ng
          new_basis%bfc(jbf_cart)%g(ig)%x0(:) = xproj_basis(:)
        end do
        call init_basis_function( normalized, ng, nx, ny, nz, proj_iatom, xproj_basis, vel_basis(:, proj_iatom), &
                        alpha, coeff, ishell, index_in_shell, new_basis%bfc(jbf_cart) )
        if( new_basis%gaussian_type == 'CART' ) then
          jbf           = jbf + 1
          coeff(:)      = new_basis%bff(jbf)%coeff(:)
          do ig = 1, ng
            new_basis%bff(jbf)%g(ig)%x0(:) = xproj_basis(:)
          end do
          call init_basis_function( normalized, ng, nx, ny, nz, proj_iatom, xproj_basis, &
              vel_basis(:, proj_iatom), alpha, coeff, ishell, index_in_shell, new_basis%bff(jbf) )
        end if

        ! Break the loop when nz is equal to l
        if( nz == am ) exit

        if( nz < am - nx ) then
          ny = ny - 1
          nz = nz + 1
        else
          nx = nx - 1
          ny = am - nx
          nz = 0
        end if

      end do

      index_in_shell = 0
      if( new_basis%gaussian_type == 'PURE' ) then
        do mm = -am, am
          jbf = jbf + 1
          index_in_shell = index_in_shell + 1
          do ig = 1, ng
            new_basis%bff(jbf)%g(ig)%x0(:) = xproj_basis(:)
          end do
          call init_basis_function_pure( normalized, ng, am, mm, proj_iatom, xproj_basis, &
              vel_basis(:, proj_iatom), alpha, coeff, ishell, index_in_shell, new_basis%bff(jbf) )
        end do
      end if
      deallocate(alpha, coeff)

    end if
  end do


end subroutine moving_basis_set


!=========================================================================
subroutine form_n_list(string_in, integers)
  character(len=*), intent(in)     :: string_in
  integer, allocatable, intent(inout) :: integers(:)
  !====
  character(len=256) :: string
  integer :: ilen, inextblank, itmp
  !====

  if( ALLOCATED(integers) ) deallocate(integers)

  ilen = LEN(TRIM(string_in))
  if( ilen == 0 ) then
    call die('init_basis_set_even_tempered: even-tempered basis requested but even_tempered_n_list is empty')
  end if

  string = string_in
  do while( ilen > 0 )
    string = ADJUSTL(string)
    inextblank = INDEX(string, ' ')

    read(string(1:inextblank-1), '(i3)') itmp
    call append_to_list(itmp, integers)

    string = string(inextblank+1:)
    ilen = LEN(TRIM(string))
  end do

end subroutine form_n_list


!=========================================================================
subroutine echo_basis_summary(basis)

  type(basis_set), intent(in)    :: basis
  !=====
  integer :: ibf
  !=====

  write(stdout, '(/,a50,i8)') 'Total number of basis functions:', basis%nbf
  if( basis%gaussian_type == 'PURE' ) then
    write(stdout, '(a50,i8)') 'Total number of cart. functions:', basis%nbf_cart
  end if
  write(stdout, '(a50,i8)') 'Number of shells:', basis%nshell

  if( basis%nshell > 0 ) then
    write(stdout, '(a50,i8)') 'Maximum angular momentum in the basis set:', basis%ammax
    write(stdout, '(a50,a8)') '                                          ', orbital_momentum_name(basis%ammax)
  end if

  if( basis%ammax > MOLGW_LMAX ) then
    write(stdout, *) 'Maximum angular momentum: ', basis%ammax
    write(stdout, *) 'while this compilation of LIBINT only supports: ', MOLGW_LMAX
    call die('echo_basis_summary: Angular momentum is too high')
  end if

  !
  ! Output all the basis functions for debugging
  if( .FALSE. ) then
    do ibf=1, basis%nbf_cart
      write(stdout, *) ' Cartesian function number', ibf
      call print_basis_function(basis%bfc(ibf))
    end do
  end if

  write(stdout, '(a,/)') ' Basis set is fit and ready'

end subroutine echo_basis_summary


!=========================================================================
! Return 'AUTO' or 'PAUTO' if the auxiliary basis is to be built automatically
! on all centers, '' if it is read from files.
! Die when named and automatic auxiliary basis sets are mixed.
!=========================================================================
function auxil_basis_auto_method(auxil_basis_name, ecp_auxil_basis_name) RESULT(method)
  character(len=100), intent(in) :: auxil_basis_name(:)
  character(len=100), intent(in) :: ecp_auxil_basis_name(:)
  character(len=5)               :: method
  !=====
  integer            :: icenter, nauto, npauto, nnamed
  character(len=100) :: name_center
  !=====

  nauto  = 0
  npauto = 0
  nnamed = 0
  do icenter=1, ncenter_basis
    ! ecp_auxil_basis for the ECP elements (if set), auxil_basis otherwise
    name_center = auxil_basis_name(icenter)
    if( nelement_ecp > 0 ) then
      if( ANY( element_ecp(:) == zbasis(icenter) ) .AND. LEN_TRIM(ecp_auxil_basis_name(icenter)) > 0 ) &
        name_center = ecp_auxil_basis_name(icenter)
    end if
    select case(TRIM(capitalize(name_center)))
    case('AUTO')
      nauto = nauto + 1
    case('PAUTO')
      npauto = npauto + 1
    case('NONE', '')
    case default
      nnamed = nnamed + 1
    end select
  end do

  if( nnamed > 0 .AND. nauto + npauto > 0 ) &
    call die('auxil_basis_auto_method: named and automatic (auto/pauto) auxiliary basis sets cannot be mixed.' &
             // ' Check auxil_basis and ecp_auxil_basis')
  if( nauto > 0 .AND. npauto > 0 ) &
    call die('auxil_basis_auto_method: auto and pauto auxiliary basis sets cannot be mixed.' &
             // ' Check auxil_basis and ecp_auxil_basis')

  if( npauto > 0 ) then
    method = 'PAUTO'
  else if( nauto > 0 ) then
    method = 'AUTO'
  else
    method = ''
  end if

end function auxil_basis_auto_method


!=========================================================================
!Build a system specific auxiliary basis based the 'Auto' recipe in Gaussian
subroutine init_auxil_basis_set_auto(pauto, basis, gaussian_type, auto_auxil_fsam, auto_auxil_lmaxinc, auxil_basis)

  logical, intent(in)            :: pauto
  character(len=4), intent(in)   :: gaussian_type
  type(basis_set), intent(in)    :: basis
  real(dp), intent(in)           :: auto_auxil_fsam
  integer, intent(in)            :: auto_auxil_lmaxinc
  type(basis_set), intent(out)   :: auxil_basis
  !=====
  logical :: new_primitive
  integer :: lmax_obs, lmax_abs, am, lval
  integer :: jbf, jbf_cart
  integer :: icenter, ncenter
  integer :: iprim, jprim
  integer :: ishell, jshell, nshell_max
  integer :: icandidate, ncandidate, index_exp, nprim
  integer :: index_current, am_current, am_selected
  integer :: itrial, jtrial, ntrial
  integer :: zcenter
  real(dp) :: exponent_current, exponent_selected
  real(dp), allocatable :: exponent_candidate(:), exponent_trial(:)
  integer, allocatable  :: am_candidate(:), am_trial(:)
  logical, allocatable  :: remaining_candidate(:)
  type(shell_type), allocatable :: shell_tmp(:)
  integer :: index_in_shell, nx, ny, nz, mm
  logical, parameter :: normalized=.TRUE.
  !=====

  call timer_auto_auxil%start()

  write(stdout, '(/,1x,a)')      'Auxiliary basis is constructed automatically'
  if( pauto ) then
    write(stdout, '(1x,a)')      '  Method: PAuto'
  else
    write(stdout, '(1x,a)')      '  Method: Auto'
  end if
  write(stdout, '(1x,a)')        '  recipe in Yang, Rendell, Frisch, J. Chem. Phys. 127, 074102 (2007)'
  write(stdout, '(1x,a25,f8.3)') 'Parameter    f_sam: ', auto_auxil_fsam
  write(stdout, '(1x,a25,i3)')   'Parameter l_MAXINC: ', auto_auxil_lmaxinc


  ncenter = MAXVAL( basis%shell(:)%icenter )
  !
  ! Evaluate the maximum number of shells possible
  nshell_max = 0
  do icenter=1, ncenter
    nprim = 0
    lmax_obs = 0
    do ishell=1, basis%nshell
      if( basis%shell(ishell)%icenter == icenter ) then
        nprim = nprim + basis%shell(ishell)%ng
        lmax_obs = MAX( lmax_obs , basis%shell(ishell)%am )
      end if
    end do
    if( pauto ) then
      nshell_max = nshell_max + nprim**2 * ( get_lmax_abs(lmax_obs, zbasis(icenter)) + 1 )
    else
      nshell_max = nshell_max + nprim * ( get_lmax_abs(lmax_obs, zbasis(icenter)) + 1 )
    end if
  end do


  ! Allocate a temporary storage for the shells
  allocate(shell_tmp(nshell_max))
  auxil_basis%nshell = 0

  write(stdout, '(/,1x,a)')       '========================================'
  do icenter=1, ncenter
    write(stdout, '(1x,a,i5,a,i5)') 'Center:', icenter, ' / ',ncenter


    am_current = 0
    zcenter = zbasis(icenter)

    ncandidate = SUM( basis%shell(:)%ng , MASK=(basis%shell(:)%icenter == icenter) )
    if( pauto ) ncandidate = ncandidate**2
    allocate(remaining_candidate(ncandidate))
    allocate(exponent_candidate(ncandidate), exponent_trial(ncandidate))
    allocate(am_candidate(ncandidate), am_trial(ncandidate))

    !
    !  Build the candidate set
    !
    remaining_candidate(:) = .TRUE.
    index_exp = 0
    lmax_obs = 0
    do ishell=1, basis%nshell
      if( basis%shell(ishell)%icenter /= icenter ) cycle
      lmax_obs = MAX( lmax_obs , basis%shell(ishell)%am )

      if( pauto ) then
        ! PAuto recipe:
        ! All the exponents sums are considered
        ! All the angular momenta sums are considered
        do jshell=1, basis%nshell
          if( basis%shell(jshell)%icenter /= icenter ) cycle
          nprim = basis%shell(ishell)%ng * basis%shell(jshell)%ng
          do iprim=1, basis%shell(ishell)%ng
            do jprim=1, basis%shell(jshell)%ng
              index_exp = index_exp + 1
              exponent_candidate(index_exp) = basis%shell(ishell)%alpha(iprim) + basis%shell(jshell)%alpha(jprim)
              am_candidate(index_exp)       = basis%shell(ishell)%am + basis%shell(jshell)%am
            end do
          end do
        end do
      else
        ! Auto recipe:
        ! All the exponents are doubled
        ! All the angular momenta are doubled
        nprim = basis%shell(ishell)%ng
        exponent_candidate(index_exp+1:index_exp+nprim) = basis%shell(ishell)%alpha(:) * 2.0_dp
        am_candidate(index_exp+1:index_exp+nprim)       = basis%shell(ishell)%am * 2
        index_exp = index_exp + nprim
      end if

    end do

    lmax_abs = get_lmax_abs(lmax_obs, zcenter)

    write(stdout, '(1x,a,i4)') 'Maximum angular momentum for this center: ', lmax_abs


    do while( ANY(remaining_candidate) )
      ntrial = 1
      index_current    = MAXLOC( exponent_candidate(:) , MASK=remaining_candidate(:) , DIM=1 )
      exponent_current = exponent_candidate(index_current)
      exponent_trial(1) = exponent_candidate(index_current)
      am_trial(1) = am_candidate(index_current)
      remaining_candidate(index_current) = .FALSE.

      !
      ! Find the trial set
      ! Duplicate primitives will be removed later
      do icandidate=1, ncandidate
        if( remaining_candidate(icandidate) .AND. exponent_current / exponent_candidate(icandidate) < auto_auxil_fsam ) then
          ntrial = ntrial + 1
          exponent_trial(ntrial) = exponent_candidate(icandidate)
          am_trial(ntrial)       = am_candidate(icandidate)
          remaining_candidate(icandidate) = .FALSE.
        end if
      end do

      !
      ! Find the unique primitives in the trial set
      exponent_selected = 1.0_dp
      nprim = 0
      do itrial=1, ntrial
        new_primitive = .TRUE.
        ! Check if any of the previous trial primitive has the same angular momentum and exponent
        do jtrial=1, itrial-1
          if( am_trial(itrial) == am_trial(jtrial) &
            .AND. ABS( exponent_trial(itrial) - exponent_trial(jtrial) ) < 1.0e-6_dp ) new_primitive = .FALSE.
        end do
        if( new_primitive ) then
          nprim = nprim + 1
          exponent_selected = exponent_selected * exponent_trial(itrial)
        end if
      end do
      exponent_selected = (exponent_selected)**( 1.0_dp / REAL(nprim, kind=dp) )

      am_selected = MAX( MAXVAL(am_trial(1:ntrial)) , am_current )

      am_selected = MIN( am_selected , lmax_abs )    ! Make sure the selected am is not larger than the allowed max
      am_current  = am_selected

      ! Save selected shell information
      write(stdout, '(5x,a,es16.6,1x,i2,1x,i2)') '. auxiliary function (exponent, min - max angular momenta):', &
                                          exponent_selected, 0, am_selected
      do am=0, am_selected
        auxil_basis%nshell = auxil_basis%nshell + 1
        shell_tmp(auxil_basis%nshell)%am    = am
        shell_tmp(auxil_basis%nshell)%ng    = 1
        allocate(shell_tmp(auxil_basis%nshell)%alpha(1))
        allocate(shell_tmp(auxil_basis%nshell)%coeff(1))
        shell_tmp(auxil_basis%nshell)%alpha(1) = exponent_selected
        shell_tmp(auxil_basis%nshell)%coeff(1) = 1.0_dp
        shell_tmp(auxil_basis%nshell)%icenter = icenter
        shell_tmp(auxil_basis%nshell)%x0(:) = xbasis(:, icenter)
        shell_tmp(auxil_basis%nshell)%v0(:) = vel_basis(:, icenter)
      end do

    end do


    deallocate(am_candidate, am_trial)
    deallocate(remaining_candidate)
    deallocate(exponent_candidate, exponent_trial)
  end do

  write(stdout, '(1x,a,/)')       '========================================'

  !
  ! Fill up the auxil_basis object
  !

  auxil_basis%gaussian_type = gaussian_type
  auxil_basis%ammax         = MAXVAL(shell_tmp(1:auxil_basis%nshell)%am)
  allocate(auxil_basis%shell(auxil_basis%nshell))
  auxil_basis%nbf           = 0
  auxil_basis%nbf_cart      = 0
  do ishell=1, auxil_basis%nshell
    am_current = shell_tmp(ishell)%am
    auxil_basis%nbf      = auxil_basis%nbf      + number_basis_function_am(gaussian_type, am_current)
    auxil_basis%nbf_cart = auxil_basis%nbf_cart + number_basis_function_am('CART'       , am_current)
  end do
  allocate(auxil_basis%bfc(auxil_basis%nbf_cart))
  allocate(auxil_basis%bff(auxil_basis%nbf))

  jbf = 0
  jbf_cart = 0
  do ishell=1, auxil_basis%nshell
    am_current = shell_tmp(ishell)%am

    auxil_basis%shell(ishell)%am     = shell_tmp(ishell)%am
    auxil_basis%shell(ishell)%icenter  = shell_tmp(ishell)%icenter
    auxil_basis%shell(ishell)%x0(:)  = shell_tmp(ishell)%x0(:)
    auxil_basis%shell(ishell)%v0(:)  = shell_tmp(ishell)%v0(:)
    auxil_basis%shell(ishell)%ng     = shell_tmp(ishell)%ng
    allocate(auxil_basis%shell(ishell)%alpha(1))
    allocate(auxil_basis%shell(ishell)%coeff(1))
    auxil_basis%shell(ishell)%alpha(:)    = shell_tmp(ishell)%alpha(:)
    auxil_basis%shell(ishell)%istart      = jbf + 1
    auxil_basis%shell(ishell)%iend        = jbf + number_basis_function_am(gaussian_type, am_current)
    auxil_basis%shell(ishell)%istart_cart = jbf_cart + 1
    auxil_basis%shell(ishell)%iend_cart   = jbf_cart + number_basis_function_am('CART', am_current)

    !
    ! Basis function setup
    !

    !
    ! Ordering of Libint as explained in Kenny et al. J. Comput Chem. 29, 562 (2008).
    !
    nx = am_current
    ny = 0
    nz = 0
    index_in_shell = 0
    do
      ! Add the new basis function
      jbf_cart = jbf_cart + 1
      index_in_shell = index_in_shell + 1
      call init_basis_function(normalized, 1, nx, ny, nz, shell_tmp(ishell)%icenter, shell_tmp(ishell)%x0, shell_tmp(ishell)%v0, &
               shell_tmp(ishell)%alpha, shell_tmp(ishell)%coeff, ishell, index_in_shell, auxil_basis%bfc(jbf_cart))
      if(auxil_basis%gaussian_type == 'CART') then
        jbf = jbf + 1
        call init_basis_function(normalized, 1, nx, ny, nz, shell_tmp(ishell)%icenter, shell_tmp(ishell)%x0, shell_tmp(ishell)%v0, &
               shell_tmp(ishell)%alpha, shell_tmp(ishell)%coeff, ishell, index_in_shell, auxil_basis%bff(jbf))
      end if

      ! Break the loop when nz is equal to l
      if( nz == am_current ) exit

      if( nz < am_current - nx ) then
        ny = ny - 1
        nz = nz + 1
      else
        nx = nx - 1
        ny = am_current - nx
        nz = 0
      end if

    end do

    index_in_shell = 0
    if(auxil_basis%gaussian_type == 'PURE') then
      do mm=-am_current, am_current
        jbf = jbf + 1
        index_in_shell = index_in_shell + 1
        call init_basis_function_pure(normalized, 1, am_current, mm, shell_tmp(ishell)%icenter, shell_tmp(ishell)%x0, &
           shell_tmp(ishell)%v0, shell_tmp(ishell)%alpha, shell_tmp(ishell)%coeff, ishell, index_in_shell, auxil_basis%bff(jbf))
      end do
    end if

    auxil_basis%shell(ishell)%coeff(1) = ( 2.0_dp / pi )**0.75_dp * 2.0_dp**am_current &
                                                   * shell_tmp(ishell)%alpha(1)**( 0.25_dp * ( 2.0_dp*am_current + 3.0_dp ) )

  end do


  call echo_basis_summary(auxil_basis)

  deallocate(shell_tmp)

  call timer_auto_auxil%stop()


contains

function get_lmax_abs(lmax_obs, zcenter) result(lmax_abs)
  integer, intent(in) :: zcenter, lmax_obs
  integer            :: lmax_abs
  !======
  integer :: lval
  !======
  if( zcenter <= 2 ) then
    lval = 0
  else if( zcenter <= 18) then
    lval = 1
  else if( zcenter <= 54) then
    lval = 2
  else
    lval = 3
  end if
  lmax_abs = MAX( lmax_obs + auto_auxil_lmaxinc , 2 * lval )

end function get_lmax_abs

end subroutine init_auxil_basis_set_auto


!=========================================================================
subroutine destroy_basis_set(basis)

  type(basis_set), intent(inout) :: basis
  !=====
  integer :: ishell
  !=====

  ! do ibf=1,basis%nbf_cart
  !   call destroy_basis_function(basis%bfc(ibf))
  ! end do
  ! do ibf=1,basis%nbf
  !   call destroy_basis_function(basis%bff(ibf))
  ! end do
  deallocate(basis%bfc)
  deallocate(basis%bff)
  do ishell=1, basis%nshell
    if(ALLOCATED(basis%shell(ishell)%alpha)) deallocate( basis%shell(ishell)%alpha )
    if(ALLOCATED(basis%shell(ishell)%coeff)) deallocate( basis%shell(ishell)%coeff )
  end do
  deallocate(basis%shell)

end subroutine destroy_basis_set


!=========================================================================
function compare_basis_set(basis1, basis2) result(same_basis_set)

  logical                    :: same_basis_set
  type(basis_set), intent(in) :: basis1, basis2
  !=====
  integer :: ibf
  !=====

  same_basis_set = .TRUE.

  if( basis1%ammax         /= basis2%ammax         )  same_basis_set = .FALSE.
  if( basis1%nbf           /= basis2%nbf           )  same_basis_set = .FALSE.
  if( basis1%nbf_cart      /= basis2%nbf_cart      )  same_basis_set = .FALSE.
  if( basis1%nshell        /= basis2%nshell        )  same_basis_set = .FALSE.
  if( basis1%gaussian_type /= basis2%gaussian_type )  same_basis_set = .FALSE.

  ! If the basis sets already differs, then exit immediately
  if( .NOT. same_basis_set ) return

  do ibf=1, basis1%nbf
    same_basis_set = same_basis_set .AND. compare_basis_function(basis1%bfc(ibf), basis2%bfc(ibf))
  end do


end function compare_basis_set


!=========================================================================
function compare_basis_function(bf1, bf2) result(same_basis_function)

  logical                         :: same_basis_function
  type(basis_function), intent(in) :: bf1, bf2
  !=====
  integer                         :: ig
  !=====

  same_basis_function = .TRUE.

  ! DO NOT compare the following commented fields. Not really necessary...
  ! bf1%shell_index
  ! bf1%amc
  if( bf1%am            /= bf2%am                        ) same_basis_function = .FALSE.
  if( bf1%nx            /= bf2%nx                        ) same_basis_function = .FALSE.
  if( bf1%ny            /= bf2%ny                        ) same_basis_function = .FALSE.
  if( bf1%nz            /= bf2%nz                        ) same_basis_function = .FALSE.
  if( bf1%icenter         /= bf2%icenter                 ) same_basis_function = .FALSE.
  if( ANY(ABS(bf1%x0(:) - bf2%x0(:)) > 1.0e-5_dp )       ) same_basis_function = .FALSE.
  if( ANY(ABS(bf1%v0(:) - bf2%v0(:)) > 1.0e-5_dp )       ) same_basis_function = .FALSE.
  if( bf1%ngaussian     /= bf2%ngaussian                 ) same_basis_function = .FALSE.

  ! If the basis functions already differs, then exit immediately
  if( .NOT. same_basis_function ) return

  do ig=1, bf1%ngaussian
    same_basis_function = same_basis_function .AND. compare_gaussian(bf1%g(ig), bf2%g(ig))
  end do
  if( ANY(ABS(bf1%coeff(:) - bf2%coeff(:)) > 1.0e-5_dp ) ) same_basis_function = .FALSE.


end function compare_basis_function


!=========================================================================
subroutine write_basis_set(unitfile, basis)

  integer, intent(in)         :: unitfile
  type(basis_set), intent(in) :: basis
  !=====
  integer :: ibf, ishell
  !=====

  write(unitfile)  basis%ammax
  write(unitfile)  basis%nbf
  write(unitfile)  basis%nbf_cart
  write(unitfile)  basis%nshell
  write(unitfile)  basis%gaussian_type
  do ibf=1, basis%nbf_cart
    call write_basis_function(unitfile, basis%bfc(ibf))
  end do
  do ishell=1, basis%nshell
    call write_basis_shell(unitfile, basis%shell(ishell))
  end do


end subroutine write_basis_set


!=========================================================================
subroutine read_basis_set(unitfile, basis)

  integer, intent(in)          :: unitfile
  type(basis_set), intent(out) :: basis
  !=====
  integer :: ibf, ishell
  !=====

  read(unitfile)  basis%ammax
  read(unitfile)  basis%nbf
  read(unitfile)  basis%nbf_cart
  read(unitfile)  basis%nshell
  read(unitfile)  basis%gaussian_type
  allocate(basis%bfc(basis%nbf_cart))
  do ibf=1, basis%nbf_cart
    call read_basis_function(unitfile, basis%bfc(ibf))
  end do
  allocate(basis%shell(basis%nshell))
  do ishell=1, basis%nshell
    call read_basis_shell(unitfile, basis%shell(ishell))
  end do


end subroutine read_basis_set


!=========================================================================
subroutine write_basis_function(unitfile, bf)

  integer, intent(in)              :: unitfile
  type(basis_function), intent(in) :: bf
  !=====
  !=====

  write(unitfile)  bf%shell_index
  write(unitfile)  bf%am
  write(unitfile)  bf%amc
  write(unitfile)  bf%nx
  write(unitfile)  bf%ny
  write(unitfile)  bf%nz
  write(unitfile)  bf%icenter
  write(unitfile)  bf%x0(:)
  write(unitfile)  bf%v0(:)
  write(unitfile)  bf%ngaussian
  write(unitfile)  bf%g(:)
  write(unitfile)  bf%coeff(:)


end subroutine write_basis_function


!=========================================================================
subroutine read_basis_function(unitfile, bf)

  integer, intent(in)               :: unitfile
  type(basis_function), intent(out) :: bf
  !=====
  !=====

  read(unitfile)  bf%shell_index
  read(unitfile)  bf%am
  read(unitfile)  bf%amc
  read(unitfile)  bf%nx
  read(unitfile)  bf%ny
  read(unitfile)  bf%nz
  read(unitfile)  bf%icenter
  read(unitfile)  bf%x0(:)
  read(unitfile)  bf%v0(:)
  read(unitfile)  bf%ngaussian
  allocate(bf%g(bf%ngaussian))
  read(unitfile)  bf%g(:)
  allocate(bf%coeff(bf%ngaussian))
  read(unitfile)  bf%coeff(:)

end subroutine read_basis_function


!=========================================================================
subroutine write_basis_shell(unitfile, shell)

  integer, intent(in)          :: unitfile
  type(shell_type), intent(in) :: shell
  !=====
  !=====

  write(unitfile) shell%am
  write(unitfile) shell%ng
  write(unitfile) shell%alpha(:)
  write(unitfile) shell%coeff(:)
  write(unitfile) shell%x0(:)
  write(unitfile) shell%v0(:)
  write(unitfile) shell%icenter
  write(unitfile) shell%istart, shell%iend
  write(unitfile) shell%istart_cart, shell%iend_cart

end subroutine write_basis_shell


!=========================================================================
subroutine read_basis_shell(unitfile, shell)

  integer, intent(in)           :: unitfile
  type(shell_type), intent(out) :: shell
  !=====
  !=====

  read(unitfile) shell%am
  read(unitfile) shell%ng
  allocate(shell%alpha(shell%ng))
  read(unitfile) shell%alpha(:)
  allocate(shell%coeff(shell%ng))
  read(unitfile) shell%coeff(:)
  read(unitfile) shell%x0(:)
  read(unitfile) shell%v0(:)
  read(unitfile) shell%icenter
  read(unitfile) shell%istart, shell%iend
  read(unitfile) shell%istart_cart, shell%iend_cart

end subroutine read_basis_shell


!=========================================================================
subroutine init_basis_function(normalized, ng, nx, ny, nz, icenter, x0, v0, alpha, coeff, shell_index, index_in_shell, bf)
  logical, intent(in)               :: normalized
  integer, intent(in)               :: ng, nx, ny, nz, shell_index, icenter, index_in_shell
  real(dp), intent(in)              :: x0(3), alpha(ng), v0(3)
  real(dp), intent(in)              :: coeff(ng)
  type(basis_function), intent(out) :: bf
  !=====
  integer                          :: ig
  real(dp)                         :: overlap
  !=====

  bf%ngaussian = ng
  allocate(bf%g(bf%ngaussian))
  allocate(bf%coeff(bf%ngaussian))
  bf%nx    = nx
  bf%ny    = ny
  bf%nz    = nz
  bf%am    = nx + ny + nz
  bf%mm    = -100          ! A fake value
  bf%amc   = orbital_momentum_name(bf%am)
  bf%icenter = icenter
  bf%x0(:) = x0(:)
  bf%v0(:) = v0(:)
  bf%shell_index    = shell_index
  bf%index_in_shell = index_in_shell

  ! All the gaussians of the contraction have the same orbital momentum
  do ig=1, bf%ngaussian
    call init_gaussian_cart(nx, ny, nz, alpha(ig), x0, bf%g(ig))
    bf%coeff(ig) = coeff(ig)
  end do

  !
  ! check the normalization if requested
  if( normalized ) then
    call overlap_basis_function(bf, bf, overlap)
    !
    ! Rescale the coefficients when necessary
    ! Criterium is very tight: 10**-14
    ! since double precision (fortran real64) have 15-17 significant digits in theory
    !
    if( ABS( overlap - 1.0_dp ) > 1.0e-14_dp ) then
      bf%coeff(:) = coeff(:) / SQRT( overlap )
    end if
  end if


end subroutine init_basis_function


!=========================================================================
subroutine init_basis_function_pure(normalized, ng, am, mm, icenter, x0, v0, alpha, coeff, shell_index, index_in_shell, bf)
  logical, intent(in)               :: normalized
  integer, intent(in)               :: ng, am, mm, shell_index, icenter, index_in_shell
  real(dp), intent(in)              :: x0(3), alpha(ng), v0(3)
  real(dp), intent(in)              :: coeff(ng)
  type(basis_function), intent(out) :: bf
  !=====
  !=====

  bf%ngaussian = ng
  allocate(bf%g(bf%ngaussian))
  allocate(bf%coeff(bf%ngaussian))
  bf%nx    = -1
  bf%ny    = -1
  bf%nz    = -1
  bf%am    = am
  bf%mm    = mm
  bf%amc   = orbital_momentum_name(bf%am)
  bf%icenter = icenter
  bf%x0(:) = x0(:)
  bf%v0(:) = v0(:)
  bf%shell_index = shell_index
  bf%index_in_shell = index_in_shell
  bf%g(:)%alpha = alpha(:)
  bf%coeff(:)   = coeff(:)
  if( normalized ) continue

  ! Do not need this

  !  ! All the gaussians of the contraction have the same orbital momentum
  !  do ig=1,bf%ngaussian
  !    call init_gaussian_cart(nx,ny,nz,alpha(ig),x0,bf%g(ig))
  !    bf%coeff(ig) = coeff(ig)
  !  end do
  !
  !  !
  !  ! check the normalization if requested
  !  if( normalized ) then
  !    call overlap_basis_function(bf,bf,overlap)
  !    if( ABS(overlap-1.0_dp) > 2.0e-5_dp ) then
  ! !     write(stdout,*) 'normalization is different from 1.0',overlap
  ! !     write(stdout,*) bf%nx,bf%ny,bf%nz
  ! !     write(stdout,*) 'assuming this is a generalized contraction and rescaling coefficients'
  !      bf%coeff(:) = coeff(:) / SQRT( overlap )
  !    end if
  !  end if


end subroutine init_basis_function_pure


!=========================================================================
subroutine destroy_basis_function(bf)
  type(basis_function), intent(inout) :: bf
  !=====

  deallocate(bf%g, bf%coeff)

end subroutine destroy_basis_function


!=========================================================================
subroutine print_basis_function(bf)
  type(basis_function), intent(in) :: bf
  !=====
  integer :: ig
  !=====

  write(stdout, *)
  write(stdout, *) '======  print out a basis function ======'
  write(stdout, '(a30,2x,1(1x,i3))')           'contraction of N gaussians', bf%ngaussian
  write(stdout, '(a30,5x,a1)')                 'orbital momentum', bf%amc
  write(stdout, '(a30,1x,3(f12.6,2x))')        'centered in', bf%x0(:)
  write(stdout, '(a30,1x,3(f12.6,2x))')        'center velocity', bf%v0(:)
  do ig=1, bf%ngaussian
    write(stdout, '(a30,2x,1x,i3,2x,f12.6)')   'coefficient', ig, bf%coeff(ig)
  end do
  write(stdout, *)
  do ig=1, bf%ngaussian
    call print_gaussian(bf%g(ig))
  end do
  write(stdout, *) '====== end of basis function ======'
  write(stdout, *)

end subroutine print_basis_function


!=========================================================================
! NOT TESTED
! normalization is not correct for sure
pure function eval_basis_function_pure_shell(shell, rr) RESULT(shellr)

  type(shell_type), intent(in) :: shell
  real(dp), intent(in)         :: rr(:, :)     ! 3 x nr
  real(dp), allocatable        :: shellr(:, :) ! nbf_in_shell x nr
  !=====
  integer                      :: nr, ig, ir
  real(dp), allocatable        :: dr(:, :), dr2(:), gaussian_part(:)
  real(dp), parameter :: factor = 1.0_dp / SQRT(4.0_dp * pi)
  !=====

  nr = SIZE(rr, DIM=2)
  allocate(dr(3, nr))
  allocate(dr2(nr), gaussian_part(nr))

  allocate(shellr(2*shell%am+1, nr))

  do concurrent(ir=1:nr)
    dr(:, ir) = rr(:, ir) - shell%x0(:)
  end do
  dr2(:) = SUM( dr(:, :)**2, DIM=1 )

  
  gaussian_part(:) = 0.0_dp
  do ig=1, shell%ng
    gaussian_part(:) = gaussian_part(:) + EXP( - shell%alpha(ig) * dr2(ir) ) * shell%coeff(ig)
  end do

  select case(shell%am)
  case(0)
    shellr(1, :) = factor * gaussian_part(:)

  case(1)
    shellr(1, :) = factor * dr(1, :) * gaussian_part(:)
    shellr(2, :) = factor * dr(2, :) * gaussian_part(:)
    shellr(3, :) = factor * dr(3, :) * gaussian_part(:)

  case(2)
    shellr(1, :) = SQRT(5.0_dp/4.0_dp) * factor * (3.0_dp * dr(3, :)**2 - dr2(:)) * gaussian_part(:)
    shellr(2, :) = SQRT(15.0_dp) * factor * dr(1, :) * dr(2, :) * gaussian_part(:)
    shellr(3, :) = SQRT(15.0_dp) * factor * dr(2, :) * dr(3, :) * gaussian_part(:)
    shellr(4, :) = SQRT(15.0_dp) * factor * dr(3, :) * dr(1, :) * gaussian_part(:)
    shellr(5, :) = SQRT(15.0_dp/4.0_dp) * factor * (dr(1, :)**2 - dr(2, :)**2) * gaussian_part(:)
    
  case default
    ! not coded
    shellr(:, :) = 0.0_dp
  end select


end function eval_basis_function_pure_shell


!=========================================================================
pure function eval_basis_function2(bf, x) result(eval_basis_function)
  type(basis_function), intent(in) :: bf
  real(dp), intent(in)             :: x(3)
  real(dp)                         :: eval_basis_function
  !=====
  integer  :: ig, nx, ny, nz
  real(dp) :: polynomial, dx2, dx(3)
  !=====

  dx(:) = x(:) - bf%x0(:)
  dx2 = SUM( dx(:)**2 )
  eval_basis_function = 0.0_dp
  nx = bf%g(1)%nx
  ny = bf%g(1)%ny
  nz = bf%g(1)%nz
  polynomial = dx(1)**nx * dx(2)**ny * dx(3)**nz
  do ig=1, bf%ngaussian
    eval_basis_function = eval_basis_function &
                  + bf%coeff(ig) * bf%g(ig)%norm_factor * EXP( - bf%g(ig)%alpha * dx2 ) &
                    * polynomial
  end do


end function eval_basis_function2


!=========================================================================
pure function eval_basis_function(bf, x)
  type(basis_function), intent(in) :: bf
  real(dp), intent(in)             :: x(3)
  real(dp)                        :: eval_basis_function
  !=====
  integer                         :: ig
  !=====

  eval_basis_function = 0.0_dp
  do ig=1, bf%ngaussian
    eval_basis_function = eval_basis_function + eval_gaussian(bf%g(ig), x) * bf%coeff(ig)
  end do

end function eval_basis_function


!=========================================================================
function eval_basis_function_grad(bf, x)
  type(basis_function), intent(in) :: bf
  real(dp), intent(in)             :: x(3)
  real(dp)                        :: eval_basis_function_grad(3)
  !=====
  integer                         :: ig
  !=====

  eval_basis_function_grad(:) = 0.0_dp
  do ig=1, bf%ngaussian
    eval_basis_function_grad(:) = eval_basis_function_grad(:) + eval_gaussian_grad(bf%g(ig), x) * bf%coeff(ig)
  end do

end function eval_basis_function_grad


!=========================================================================
! Hessian of a basis function: xx, yy, zz, xy, xz, yz
function eval_basis_function_hess(bf, x)
  type(basis_function), intent(in) :: bf
  real(dp), intent(in)             :: x(3)
  real(dp)                        :: eval_basis_function_hess(6)
  !=====
  integer                         :: ig
  !=====

  eval_basis_function_hess(:) = 0.0_dp
  do ig=1, bf%ngaussian
    eval_basis_function_hess(:) = eval_basis_function_hess(:) + eval_gaussian_hess(bf%g(ig), x) * bf%coeff(ig)
  end do

end function eval_basis_function_hess


!=========================================================================
function eval_basis_function_lapl(bf, x)
  type(basis_function), intent(in) :: bf
  real(dp), intent(in)             :: x(3)
  real(dp)                        :: eval_basis_function_lapl(3)
  !=====
  integer                         :: ig
  !=====

  eval_basis_function_lapl(:) = 0.0_dp
  do ig=1, bf%ngaussian
    eval_basis_function_lapl(:) = eval_basis_function_lapl(:) + eval_gaussian_lapl(bf%g(ig), x) * bf%coeff(ig)
  end do

end function eval_basis_function_lapl


!=========================================================================
subroutine overlap_basis_function(bf1, bf2, overlap)
  type(basis_function), intent(in) :: bf1, bf2
  real(dp), intent(out)            :: overlap
  !=====
  integer                         :: ig, jg
  real(dp)                        :: overlap_one_gaussian
  !=====

  overlap = 0.0_dp
  do ig=1, bf1%ngaussian
    do jg=1, bf2%ngaussian
      call overlap_recurrence(bf1%g(ig), bf2%g(jg), overlap_one_gaussian)
      overlap = overlap + overlap_one_gaussian * bf1%coeff(ig) * bf2%coeff(jg)
    end do
  end do


end subroutine overlap_basis_function


!=========================================================================
subroutine kinetic_basis_function(bf1, bf2, kinetic)
  type(basis_function), intent(in) :: bf1, bf2
  real(dp), intent(out)            :: kinetic
  !=====
  integer                         :: ig, jg
  real(dp)                        :: kinetic_one_gaussian
  !=====

  kinetic = 0.0_dp
  do ig=1, bf1%ngaussian
    do jg=1, bf2%ngaussian
      call kinetic_recurrence(bf1%g(ig), bf2%g(jg), kinetic_one_gaussian)
      kinetic = kinetic + kinetic_one_gaussian * bf1%coeff(ig) * bf2%coeff(jg)
    end do
  end do


end subroutine kinetic_basis_function


!=========================================================================
subroutine nucleus_basis_function(bf1, bf2, zatom, x, nucleus_pot)
  type(basis_function), intent(in) :: bf1, bf2
  real(dp), intent(in)             :: zatom, x(3)
  real(dp), intent(out)            :: nucleus_pot
  !=====
  integer                         :: ig, jg
  real(dp)                        :: nucleus_pot_one_gaussian
  !=====

  nucleus_pot = 0.0_dp
  do ig=1, bf1%ngaussian
    do jg=1, bf2%ngaussian
      call nucleus_recurrence(zatom, x, bf1%g(ig), bf2%g(jg), nucleus_pot_one_gaussian)
      nucleus_pot = nucleus_pot + nucleus_pot_one_gaussian * bf1%coeff(ig) * bf2%coeff(jg)
    end do
  end do


end subroutine nucleus_basis_function


!=========================================================================
subroutine basis_function_prod(bf1, bf2, bfprod)
  type(basis_function), intent(in)              :: bf1, bf2
  type(basis_function), allocatable, intent(out) :: bfprod(:)
  !=====
  integer           :: ig, jg
  logical, parameter :: unnormalized = .FALSE.
  integer           :: fake_shell = 1
  integer           :: fake_index = 1
  integer           :: nbfprod, ibf
  integer           :: ix, iy, iz
  real(dp)          :: coeff_xyzg(1), c_x, c_y, c_z
  real(dp)          :: coeff
  real(dp)          :: alpha(1)
  real(dp)          :: x0(3)
  real(dp)          :: v0(3)
  real(dp)          :: exp_fact
  !=====

  nbfprod = ( 1 + bf1%nx + bf2%nx ) * ( 1 + bf1%ny + bf2%ny ) * ( 1 + bf1%nz + bf2%nz) * bf1%ngaussian * bf2%ngaussian

  allocate(bfprod(nbfprod))

  ibf = 0
  do ig=1, bf1%ngaussian
    do jg=1, bf2%ngaussian

      alpha(1) = bf1%g(ig)%alpha + bf2%g(jg)%alpha
      coeff = bf1%coeff(ig) * bf2%coeff(jg) *  bf1%g(ig)%norm_factor * bf2%g(jg)%norm_factor
      x0(:)  = ( bf1%g(ig)%alpha * bf1%x0(:) + bf2%g(jg)%alpha * bf2%x0(:) ) / alpha(1)
      v0(:)  = bf1%v0(:) - bf2%v0(:)
      exp_fact = EXP( -bf1%g(ig)%alpha * bf2%g(jg)%alpha / alpha(1) * SUM( (bf1%x0(:)-bf2%x0(:))**2 ) )

      do ix=0, bf1%nx + bf2%nx
        c_x = c_1d(ix, bf1%nx, bf2%nx, bf1%x0(1), bf2%x0(1), x0(1))
        do iy=0, bf1%ny + bf2%ny
          c_y = c_1d(iy, bf1%ny, bf2%ny, bf1%x0(2), bf2%x0(2), x0(2))
          do iz=0, bf1%nz + bf2%nz
            c_z = c_1d(iz, bf1%nz, bf2%nz, bf1%x0(3), bf2%x0(3), x0(3))
            ibf = ibf + 1

            coeff_xyzg(1) = coeff * c_x * c_y * c_z
            call init_basis_function(unnormalized, 1, ix, iy, iz, 0, x0, v0, alpha, coeff_xyzg, fake_shell, fake_index, bfprod(ibf))

            ! override the normalization
            ! the product gaussians are UNnormalized
            ! consistently with the ERI basis
            bfprod(ibf)%g(1)%norm_factor = 1.0_dp

          end do
        end do
      end do

    end do
  end do


contains

function c_1d(ix, nx1, nx2, xi, xj, xk)
  integer, intent(in)  :: ix, nx1, nx2
  real(dp), intent(in) :: xi, xj, xk
  real(dp)            :: c_1d
  !=====
  integer :: ii, jj
  !=====

  c_1d = 0.0_dp
  do ii=0, nx1
    do jj=MAX(ix-ii, 0), nx2
      c_1d = c_1d + cnk(nx1, ii) * cnk(nx2, jj) * ( xk - xi )**(nx1-ii) * ( xk - xj )**(nx2-jj)
    end do
  end do

end function c_1d

end subroutine basis_function_prod


!=========================================================================
subroutine basis_function_dipole(bf1, bf2, dipole)
  type(basis_function), intent(in)  :: bf1, bf2
  real(dp), intent(out)             :: dipole(3)
  !=====
  type(basis_function)             :: bftmp
  real(dp)                         :: dipole_tmp
  logical, parameter                :: normalized = .FALSE.
  integer                          :: fake_shell = 1
  integer                          :: fake_index = 1
  real(dp), allocatable             :: bf2_alpha(:)
  !=====

  !
  ! Calculate < phi_1 | r | phi_2 >
  ! using r = ( r - B ) + B
  !
  allocate(bf2_alpha(bf2%ngaussian))
  bf2_alpha(:) = bf2%g(:)%alpha

  ! first set up | (x-Bx) phi_2 >
  call init_basis_function(normalized, bf2%ngaussian, bf2%nx+1, bf2%ny, bf2%nz, 0, bf2%x0, bf2%v0, &
                           bf2_alpha, bf2%coeff, fake_shell, fake_index, bftmp)
  ! override the usual normalization
  bftmp%g(:)%norm_factor = bf2%g(:)%norm_factor
  ! then overlap < phi1 | (x-Bx) phi2 >
  call overlap_basis_function(bf1, bftmp, dipole_tmp)
  dipole(1) = dipole_tmp
  ! first set up | Bx phi_2 >
  call init_basis_function(normalized, bf2%ngaussian, bf2%nx, bf2%ny, bf2%nz, 0, bf2%x0, bf2%v0, &
                           bf2_alpha, bf2%coeff, fake_shell, fake_index, bftmp)
  ! override the usual normalization
  bftmp%g(:)%norm_factor = bf2%g(:)%norm_factor
  ! then overlap < phi1 | Bx phi2 >
  call overlap_basis_function(bf1, bftmp, dipole_tmp)
  dipole(1) = dipole(1) + dipole_tmp * bf2%x0(1)

  ! first set up | (y-By) phi_2 >
  call init_basis_function(normalized, bf2%ngaussian, bf2%nx, bf2%ny+1, bf2%nz, 0, bf2%x0, bf2%v0, &
                           bf2_alpha, bf2%coeff, fake_shell, fake_index, bftmp)
  ! override the usual normalization
  bftmp%g(:)%norm_factor = bf2%g(:)%norm_factor
  ! then overlap < phi1 | (y-By) phi2 >
  call overlap_basis_function(bf1, bftmp, dipole_tmp)
  dipole(2) = dipole_tmp
  ! first set up | By phi_2 >
  call init_basis_function(normalized, bf2%ngaussian, bf2%nx, bf2%ny, bf2%nz, 0, bf2%x0, bf2%v0, &
                           bf2_alpha, bf2%coeff, fake_shell, fake_index, bftmp)
  ! override the usual normalization
  bftmp%g(:)%norm_factor = bf2%g(:)%norm_factor
  ! then overlap < phi1 | By phi2 >
  call overlap_basis_function(bf1, bftmp, dipole_tmp)
  dipole(2) = dipole(2) + dipole_tmp * bf2%x0(2)

  ! first set up | (z-Bz) phi_2 >
  call init_basis_function(normalized, bf2%ngaussian, bf2%nx, bf2%ny, bf2%nz+1, 0, bf2%x0, bf2%v0, &
                           bf2_alpha, bf2%coeff, fake_shell, fake_index, bftmp)
  ! override the usual normalization
  bftmp%g(:)%norm_factor = bf2%g(:)%norm_factor
  ! then overlap < phi1 | (z-Bz) phi2 >
  call overlap_basis_function(bf1, bftmp, dipole_tmp)
  dipole(3) = dipole_tmp
  ! first set up | Bz phi_2 >
  call init_basis_function(normalized, bf2%ngaussian, bf2%nx, bf2%ny, bf2%nz, 0, bf2%x0, bf2%v0, &
                           bf2_alpha, bf2%coeff, fake_shell, fake_index, bftmp)
  ! override the usual normalization
  bftmp%g(:)%norm_factor = bf2%g(:)%norm_factor
  ! then overlap < phi1 | Bz phi2 >
  call overlap_basis_function(bf1, bftmp, dipole_tmp)
  dipole(3) = dipole(3) + dipole_tmp * bf2%x0(3)

  deallocate(bf2_alpha)

end subroutine basis_function_dipole


!=========================================================================
subroutine basis_function_quadrupole(bf1, bf2, quad)
  type(basis_function), intent(in)  :: bf1, bf2
  real(dp), intent(out)             :: quad(3, 3)
  !=====
  type(basis_function)             :: bftmp
  real(dp)                         :: quad_tmp
  logical, parameter                :: normalized=.FALSE.
  integer                          :: fake_shell=1
  integer                          :: fake_index=1
  real(dp), allocatable             :: bf2_alpha(:)
  !=====

  !
  ! Calculate < phi_1 | x y | phi_2 >
  ! using x y = ( x - Bx ) * ( y - By) + Bx * ( y - By ) + By * ( x - Bx ) + Bx * By
  !

  allocate(bf2_alpha(bf2%ngaussian))
  bf2_alpha(:) = bf2%g(:)%alpha


  !
  !  terms x * y and y * x
  !

  ! first set up | (x-Bx)*(y-By) phi_2 >
  call init_basis_function(normalized, bf2%ngaussian, bf2%nx+1, bf2%ny+1, bf2%nz, 0, &
                 bf2%x0, bf2%v0, bf2_alpha, bf2%coeff, fake_shell, fake_index, bftmp)
  ! override the usual normalization
  bftmp%g(:)%norm_factor = bf2%g(:)%norm_factor
  ! then overlap < phi1 | (x-Bx)*(y-By) phi2 >
  call overlap_basis_function(bf1, bftmp, quad_tmp)
  quad(1, 2) = quad_tmp

  ! first set up | Bx*(y-By) phi_2 >
  call init_basis_function(normalized, bf2%ngaussian, bf2%nx, bf2%ny+1, bf2%nz, 0, &
                 bf2%x0, bf2%v0, bf2_alpha, bf2%coeff, fake_shell, fake_index, bftmp)
  ! override the usual normalization
  bftmp%g(:)%norm_factor = bf2%g(:)%norm_factor
  ! then overlap < phi1 | Bx*(y-By) phi2 >
  call overlap_basis_function(bf1, bftmp, quad_tmp)
  quad(1, 2) = quad(1, 2) + quad_tmp * bf2%x0(1)

  ! first set up | By*(x-Bx) phi_2 >
  call init_basis_function(normalized, bf2%ngaussian, bf2%nx+1, bf2%ny, bf2%nz, 0, &
                 bf2%x0, bf2%v0, bf2_alpha, bf2%coeff, fake_shell, fake_index, bftmp)
  ! override the usual normalization
  bftmp%g(:)%norm_factor = bf2%g(:)%norm_factor
  ! then overlap < phi1 | By*(x-Bx) phi2 >
  call overlap_basis_function(bf1, bftmp, quad_tmp)
  quad(1, 2) = quad(1, 2) + quad_tmp * bf2%x0(2)

  ! Overlap < phi1 | Bx*By phi2 >
  call overlap_basis_function(bf1, bf2, quad_tmp)
  quad(1, 2) = quad(1, 2) + quad_tmp * bf2%x0(1) * bf2%x0(2)

  quad(2, 1) = quad(1, 2)


  !
  !  terms x * z and z * x
  !

  ! first set up | (x-Bx)*(z-Bz) phi_2 >
  call init_basis_function(normalized, bf2%ngaussian, bf2%nx+1, bf2%ny, bf2%nz+1, 0, &
                 bf2%x0, bf2%v0, bf2_alpha, bf2%coeff, fake_shell, fake_index, bftmp)
  ! override the usual normalization
  bftmp%g(:)%norm_factor = bf2%g(:)%norm_factor
  ! then overlap < phi1 | (x-Bx)*(z-Bz) phi2 >
  call overlap_basis_function(bf1, bftmp, quad_tmp)
  quad(1, 3) = quad_tmp

  ! first set up | Bx*(z-Bz) phi_2 >
  call init_basis_function(normalized, bf2%ngaussian, bf2%nx, bf2%ny, bf2%nz+1, 0, &
                 bf2%x0, bf2%v0, bf2_alpha, bf2%coeff, fake_shell, fake_index, bftmp)
  ! override the usual normalization
  bftmp%g(:)%norm_factor = bf2%g(:)%norm_factor
  ! then overlap < phi1 | Bx*(z-Bz) phi2 >
  call overlap_basis_function(bf1, bftmp, quad_tmp)
  quad(1, 3) = quad(1, 3) + quad_tmp * bf2%x0(1)

  ! first set up | Bz*(x-Bx) phi_2 >
  call init_basis_function(normalized, bf2%ngaussian, bf2%nx+1, bf2%ny, bf2%nz, 0, &
                 bf2%x0, bf2%v0, bf2_alpha, bf2%coeff, fake_shell, fake_index, bftmp)
  ! override the usual normalization
  bftmp%g(:)%norm_factor = bf2%g(:)%norm_factor
  ! then overlap < phi1 | Bz*(x-Bx) phi2 >
  call overlap_basis_function(bf1, bftmp, quad_tmp)
  quad(1, 3) = quad(1, 3) + quad_tmp * bf2%x0(3)

  ! Overlap < phi1 | Bx*Bz phi2 >
  call overlap_basis_function(bf1, bf2, quad_tmp)
  quad(1, 3) = quad(1, 3) + quad_tmp * bf2%x0(1) * bf2%x0(3)

  quad(3, 1) = quad(1, 3)


  !
  !  terms y * z and z * y
  !

  ! first set up | (y-By)*(z-Bz) phi_2 >
  call init_basis_function(normalized, bf2%ngaussian, bf2%nx, bf2%ny+1, bf2%nz+1, 0, &
                 bf2%x0, bf2%v0, bf2_alpha, bf2%coeff, fake_shell, fake_index, bftmp)
  ! override the usual normalization
  bftmp%g(:)%norm_factor = bf2%g(:)%norm_factor
  ! then overlap < phi1 | (y-By)*(z-Bz) phi2 >
  call overlap_basis_function(bf1, bftmp, quad_tmp)
  quad(2, 3) = quad_tmp

  ! first set up | By*(z-Bz) phi_2 >
  call init_basis_function(normalized, bf2%ngaussian, bf2%nx, bf2%ny, bf2%nz+1, 0, &
                 bf2%x0, bf2%v0, bf2_alpha, bf2%coeff, fake_shell, fake_index, bftmp)
  ! override the usual normalization
  bftmp%g(:)%norm_factor = bf2%g(:)%norm_factor
  ! then overlap < phi1 | By*(z-Bz) phi2 >
  call overlap_basis_function(bf1, bftmp, quad_tmp)
  quad(2, 3) = quad(2, 3) + quad_tmp * bf2%x0(2)

  ! first set up | Bz*(y-By) phi_2 >
  call init_basis_function(normalized, bf2%ngaussian, bf2%nx, bf2%ny+1, bf2%nz, 0, &
                 bf2%x0, bf2%v0, bf2_alpha, bf2%coeff, fake_shell, fake_index, bftmp)
  ! override the usual normalization
  bftmp%g(:)%norm_factor = bf2%g(:)%norm_factor
  ! then overlap < phi1 | Bz*(y-By) phi2 >
  call overlap_basis_function(bf1, bftmp, quad_tmp)
  quad(2, 3) = quad(2, 3) + quad_tmp * bf2%x0(3)

  ! Overlap < phi1 | By*Bz phi2 >
  call overlap_basis_function(bf1, bf2, quad_tmp)
  quad(2, 3) = quad(2, 3) + quad_tmp * bf2%x0(2) * bf2%x0(3)

  quad(3, 2) = quad(2, 3)


  !
  !  term x * x
  !

  ! first set up | (x-Bx)*(x-Bx) phi_2 >
  call init_basis_function(normalized, bf2%ngaussian, bf2%nx+2, bf2%ny, bf2%nz, 0, &
                 bf2%x0, bf2%v0, bf2_alpha, bf2%coeff, fake_shell, fake_index, bftmp)
  ! override the usual normalization
  bftmp%g(:)%norm_factor = bf2%g(:)%norm_factor
  ! then overlap < phi1 | (x-Bx)^2 phi2 >
  call overlap_basis_function(bf1, bftmp, quad_tmp)
  quad(1, 1) = quad_tmp

  ! first set up | 2Bx*(x-Bx) phi_2 >
  call init_basis_function(normalized, bf2%ngaussian, bf2%nx+1, bf2%ny, bf2%nz, 0, &
                 bf2%x0, bf2%v0, bf2_alpha, bf2%coeff, fake_shell, fake_index, bftmp)
  ! override the usual normalization
  bftmp%g(:)%norm_factor = bf2%g(:)%norm_factor
  ! then overlap < phi1 | 2Bx*(x-Bx) phi2 >
  call overlap_basis_function(bf1, bftmp, quad_tmp)
  quad(1, 1) = quad(1, 1) + quad_tmp * 2.0_dp * bf2%x0(1)

  ! first set up | Bx**2 phi_2 >
  call init_basis_function(normalized, bf2%ngaussian, bf2%nx, bf2%ny, bf2%nz, 0, &
                 bf2%x0, bf2%v0, bf2_alpha, bf2%coeff, fake_shell, fake_index, bftmp)
  ! override the usual normalization
  bftmp%g(:)%norm_factor = bf2%g(:)%norm_factor
  ! then overlap < phi1 | Bx**2 phi2 >
  call overlap_basis_function(bf1, bftmp, quad_tmp)
  quad(1, 1) = quad(1, 1) + quad_tmp * bf2%x0(1)**2


  !
  !  term y * y
  !

  ! first set up | (y-By)^2 phi_2 >
  call init_basis_function(normalized, bf2%ngaussian, bf2%nx, bf2%ny+2, bf2%nz, 0, &
                 bf2%x0, bf2%v0, bf2_alpha, bf2%coeff, fake_shell, fake_index, bftmp)
  ! override the usual normalization
  bftmp%g(:)%norm_factor = bf2%g(:)%norm_factor
  ! then overlap < phi1 | (y-By)^2 phi2 >
  call overlap_basis_function(bf1, bftmp, quad_tmp)
  quad(2, 2) = quad_tmp

  ! first set up | 2B*(y-By) phi_2 >
  call init_basis_function(normalized, bf2%ngaussian, bf2%nx, bf2%ny+1, bf2%nz, 0, &
                 bf2%x0, bf2%v0, bf2_alpha, bf2%coeff, fake_shell, fake_index, bftmp)
  ! override the usual normalization
  bftmp%g(:)%norm_factor = bf2%g(:)%norm_factor
  ! then overlap < phi1 | 2B*(y-By) phi2 >
  call overlap_basis_function(bf1, bftmp, quad_tmp)
  quad(2, 2) = quad(2, 2) + quad_tmp * 2.0_dp * bf2%x0(2)

  ! first set up | By**2 phi_2 >
  call init_basis_function(normalized, bf2%ngaussian, bf2%nx, bf2%ny, bf2%nz, 0, &
                 bf2%x0, bf2%v0, bf2_alpha, bf2%coeff, fake_shell, fake_index, bftmp)
  ! override the usual normalization
  bftmp%g(:)%norm_factor = bf2%g(:)%norm_factor
  ! then overlap < phi1 | By**2 phi2 >
  call overlap_basis_function(bf1, bftmp, quad_tmp)
  quad(2, 2) = quad(2, 2) + quad_tmp * bf2%x0(2)**2


  !
  !  term z * z
  !

  ! first set up | (z-Bz)^2 phi_2 >
  call init_basis_function(normalized, bf2%ngaussian, bf2%nx, bf2%ny, bf2%nz+2, 0, &
                 bf2%x0, bf2%v0, bf2_alpha, bf2%coeff, fake_shell, fake_index, bftmp)
  ! override the usual normalization
  bftmp%g(:)%norm_factor = bf2%g(:)%norm_factor
  ! then overlap < phi1 | (z-Bz)^2 phi2 >
  call overlap_basis_function(bf1, bftmp, quad_tmp)
  quad(3, 3) = quad_tmp

  ! first set up | 2B*(z-Bz) phi_2 >
  call init_basis_function(normalized, bf2%ngaussian, bf2%nx, bf2%ny, bf2%nz+1, 0, &
                 bf2%x0, bf2%v0, bf2_alpha, bf2%coeff, fake_shell, fake_index, bftmp)
  ! override the usual normalization
  bftmp%g(:)%norm_factor = bf2%g(:)%norm_factor
  ! then overlap < phi1 | 2B*(z-Bz) phi2 >
  call overlap_basis_function(bf1, bftmp, quad_tmp)
  quad(3, 3) = quad(3, 3) + quad_tmp * 2.0_dp * bf2%x0(3)

  ! first set up | Bz**2 phi_2 >
  call init_basis_function(normalized, bf2%ngaussian, bf2%nx, bf2%ny, bf2%nz, 0, &
                 bf2%x0, bf2%v0, bf2_alpha, bf2%coeff, fake_shell, fake_index, bftmp)
  ! override the usual normalization
  bftmp%g(:)%norm_factor = bf2%g(:)%norm_factor
  ! then overlap < phi1 | Bz**2 phi2 >
  call overlap_basis_function(bf1, bftmp, quad_tmp)
  quad(3, 3) = quad(3, 3) + quad_tmp * bf2%x0(3)**2


  deallocate(bf2_alpha)


end subroutine basis_function_quadrupole


!=========================================================================
! Calculate < ϕ_α | exp(i 𝐪·𝐫) | ϕ_β >
subroutine basis_function_gos(bf1, bf2, qvec, gos_bf1bf2)
  type(basis_function), intent(in)  :: bf1, bf2
  real(dp), intent(in)              :: qvec(3)
  complex(dp), intent(out)          :: gos_bf1bf2
  !=====
  integer                          :: ig, jg
  complex(dp)                      :: gos_one_gaussian
  !=====

  gos_bf1bf2 = 0.0_dp
  do ig=1, bf1%ngaussian
    do jg=1, bf2%ngaussian
      call evaluate_gos(bf1%g(ig), bf2%g(jg), qvec, gos_one_gaussian)
      gos_bf1bf2 = gos_bf1bf2 + gos_one_gaussian * bf1%coeff(ig) * bf2%coeff(jg)
    end do
  end do

end subroutine basis_function_gos


!=========================================================================
function basis_function_fourier(bf, qvec) RESULT(fourier_bf)
  type(basis_function), intent(in)  :: bf
  real(dp), intent(in)              :: qvec(3)
  complex(dp)                      :: fourier_bf
  !=====
  integer                          :: ig
  !=====

  fourier_bf = 0.0_dp
  do ig=1, bf%ngaussian
    fourier_bf = fourier_bf + eval_gaussian_fourier(bf%g(ig), qvec) * bf%coeff(ig)
  end do

end function basis_function_fourier


!=========================================================================
end module m_basis_set
!=========================================================================
