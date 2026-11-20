!=========================================================================
! This file is part of MOLGW.
! Author: Fabien Bruneval
!
! This module contains
! the basic operations related to the quadrature needed to evaluate the
! exchange-correlation integrals
!
!=========================================================================
#include "molgw.h"
module m_dft_grid
  use m_definitions
  use m_warning, only: die
  use m_mpi
  use m_memory
  use m_timing
  use m_cart_to_pure
  use m_inputparam, only: partition_scheme, grid_memory
  use m_basis_set
  use m_elements
  use m_atoms
  use m_ecp
  use m_numerical_tools, only: coeffs_gausslegint

  implicit none

  integer, parameter :: BATCH_SIZE = 128
  !
  ! Grid definition
  integer, protected    :: ngrid
  integer, private      :: nradial
  integer, private      :: nangular_fine
  integer, private      :: nangular_coarse

  real(dp), protected, allocatable :: rr_grid(:, :)
  real(dp), protected, allocatable :: w_grid(:)
  integer, protected, allocatable  :: icenter_grid(:)   ! center that owns the grid point
  real(dp), protected, allocatable :: bf_rad2(:)

  real(dp), parameter, private :: pruning_limit = 0.75_dp    ! in terms of covalent radius

  real(dp), parameter, private :: aa = 0.64_dp ! Scuseria value

  real(dp), parameter, private :: TOL_WEIGHT = 1.0e-14_dp

  !
  ! Function evaluation storage
  integer, private              :: ngrid_stored
  real(dp), allocatable, private :: bfr(:, :)
  real(dp), allocatable, private :: bfgx(:, :)
  real(dp), allocatable, private :: bfgy(:, :)
  real(dp), allocatable, private :: bfgz(:, :)

  real(dp), allocatable, protected :: rhocore(:)
  real(dp), allocatable, protected :: rhocore_grad(:, :)

contains


!=========================================================================
subroutine init_dft_grid(basis, grid_level_in, needs_gradient, precalculate_wfn, batch_size)

  type(basis_set), intent(in) :: basis
  integer, intent(in)         :: grid_level_in
  logical, intent(in)         :: needs_gradient, precalculate_wfn
  integer, intent(in)         :: batch_size
  !=====
  integer              :: ngrid_max_allowed
  integer              :: iradial, icenter, iangular, ir, ir1, igrid
  integer              :: n1, n2, nangular, ngridmax
  real(dp)             :: weight, radius, ri
  real(dp), allocatable :: x1(:), x2(:)
  real(dp), allocatable :: y1(:), y2(:)
  real(dp), allocatable :: z1(:), z2(:)
  real(dp), allocatable :: w1(:), w2(:)
  real(dp), allocatable :: xa(:, :), wxa(:, :)
  real(dp)             :: p_becke(ncenter_basis), s_becke(ncenter_basis, ncenter_basis), fact_becke
  real(dp)             :: rk(ncenter_basis), kj(ncenter_basis, ncenter_basis)
  real(dp)             :: mu, alpha, xtmp, mu_aa, rtmp
  integer              :: jcenter, kcenter
  real(dp), allocatable :: rr_grid_tmp(:, :)
  real(dp), allocatable :: w_grid_tmp(:)
  integer, allocatable  :: icenter_grid_tmp(:)
  !=====

  if( TIMING_current_stage == TIMING_POSTSCF ) then
    call timer_tddft_grid_init%start()
    call timer_tddft_grid_generation%start()
  else
    call timer_grid_init%start()
    call timer_grid_generation%start()
  end if


  ngrid_stored = 0
  select case(grid_level_in)
  case(low)       ! accuracy not guaranted, just for quick test runs
    nradial         =  25
    nangular_fine   =  26
    nangular_coarse =   6
  case(medium)    ! 10 meV accuracy on potentials
    nradial         =  40
    nangular_fine   =  50
    nangular_coarse =  14
  case(high)      !  1 meV accuracy on potentials
    nradial         =  60
    nangular_fine   = 110
    nangular_coarse =  38
  case(very_high) ! almost perfect potentials
    nradial         =  70
    nangular_fine   = 170
    nangular_coarse =  50
  case(insane)    ! overdoing a lot
    nradial         = 200
    nangular_fine   = 434
    nangular_coarse = 434
  case default
    call die('integration quality not recognized')
  end select

  allocate(xa(nradial, ncenter_basis), wxa(nradial, ncenter_basis))
  allocate(x1(nangular_fine), y1(nangular_fine), z1(nangular_fine), w1(nangular_fine))
  allocate(x2(nangular_coarse), y2(nangular_coarse), z2(nangular_coarse), w2(nangular_coarse))

  !
  ! spherical integration
  !

  ! !
  ! ! radial part with Gauss-Legendre
  ! call coeffs_gausslegint(-1.0_dp,1.0_dp,xa(:,1),wxa(:,1),nradial)
  ! !
  ! ! Transformation from [-1;1] to [0;+\infty[
  ! ! taken from M. Krack JCP 1998
  ! wxa(:,1) = wxa(:,1) * ( 1.0_dp / log(2.0_dp) / ( 1.0_dp - xa(:,1) ) )
  ! xa(:,1)  = log( 2.0_dp / (1.0_dp - xa(:,1) ) ) / log(2.0_dp)
  !
  ! ! All atoms have the same grid
  ! do icenter=2,ncenter_basis
  !   xa(:,icenter)  =  xa(:,1)
  !   wxa(:,icenter) = wxa(:,1)
  ! end do


  !
  ! LOG3 radial grid (Mura - Knowles)
  do icenter=1, ncenter_basis

    select case(zbasis(icenter))
    case(3, 4, 11, 12, 19, 20, 30, 48)
      alpha = 7.0_dp
    case default
      alpha = 5.0_dp
    end select

    do iradial=1, nradial
      xtmp = ( iradial - 0.5_dp ) / REAL(nradial, dp)
      xa(iradial, icenter)   = -alpha * log( 1.0_dp - xtmp**3)
      wxa(iradial, icenter)  = 3.0_dp * alpha * xtmp**2 / ( 1.0_dp - xtmp**3 ) / REAL(nradial, dp)
    end do

  end do



  n1 = nangular_fine
  ! angular part with Lebedev - Laikov
  ! (x1,y1,z1) on the unit sphere
  select case(nangular_fine)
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
    write(stdout, *) 'grid points: ', nangular_fine
    call die('Lebedev grid is not available')
  end select

  n2 = nangular_coarse
  ! angular part with Lebedev - Laikov
  ! (x2,y2,z2) on the unit sphere
  select case(nangular_coarse)
  case(6)
    call ld0006(x2, y2, z2, w2, n2)
  case(14)
    call ld0014(x2, y2, z2, w2, n2)
  case(26)
    call ld0026(x2, y2, z2, w2, n2)
  case(38)
    call ld0038(x2, y2, z2, w2, n2)
  case(50)
    call ld0050(x2, y2, z2, w2, n2)
  case(74)
    call ld0074(x2, y2, z2, w2, n2)
  case(86)
    call ld0086(x2, y2, z2, w2, n2)
  case(110)
    call ld0110(x2, y2, z2, w2, n2)
  case(146)
    call ld0146(x2, y2, z2, w2, n2)
  case(170)
    call ld0170(x2, y2, z2, w2, n2)
  case(230)
    call ld0230(x2, y2, z2, w2, n2)
  case(434)
    call ld0434(x2, y2, z2, w2, n2)
  case default
    write(stdout, *) 'grid points: ', nangular_coarse
    call die('Lebedev grid is not available')
  end select

  ! Calculate the maximum number of grid points
  ngridmax = 0
  do icenter=1, ncenter_basis
    radius = element_covalent_radius(zbasis(icenter))
    do iradial=1, nradial
      if( xa(iradial, icenter) < pruning_limit * radius ) then
        ngridmax = ngridmax + nangular_coarse
      else
        ngridmax = ngridmax + nangular_fine
      end if
    end do
  end do

  do kcenter=1, ncenter_basis
    do jcenter=1, ncenter_basis
      kj(jcenter, kcenter) = NORM2( xbasis(:, kcenter) - xbasis(:, jcenter) )
    end do
  end do

  !
  ! Temporary storage before the screening of the low weights
  allocate(rr_grid_tmp(3, ngridmax), w_grid_tmp(ngridmax), icenter_grid_tmp(ngridmax))

  rr_grid_tmp(:, :) = 0.0_dp
  w_grid_tmp(:)    = 0.0_dp
  ir    = 0
  do icenter=1, ncenter_basis
    radius = element_covalent_radius(zbasis(icenter))

    ! Find the minimum distance to another atom
    ri = MINVAL(kj(:, icenter))


    do iradial=1, nradial
      if( xa(iradial, icenter) < pruning_limit * radius ) then
        nangular = nangular_coarse
      else
        nangular = nangular_fine
      end if

      do iangular=1, nangular
        ir = ir + 1
        icenter_grid_tmp(ir) = icenter

        ! Parallelization of the weights generation
        if( MODULO(ir-1, world%nproc) /= world%rank ) cycle

        if( xa(iradial, icenter) < pruning_limit * radius ) then
          rr_grid_tmp(1, ir) = xa(iradial, icenter) * x2(iangular) + xbasis(1, icenter)
          rr_grid_tmp(2, ir) = xa(iradial, icenter) * y2(iangular) + xbasis(2, icenter)
          rr_grid_tmp(3, ir) = xa(iradial, icenter) * z2(iangular) + xbasis(3, icenter)
          weight   = wxa(iradial, icenter) * w2(iangular) * xa(iradial, icenter)**2 * 4.0_dp * pi
        else
          rr_grid_tmp(1, ir) = xa(iradial, icenter) * x1(iangular) + xbasis(1, icenter)
          rr_grid_tmp(2, ir) = xa(iradial, icenter) * y1(iangular) + xbasis(2, icenter)
          rr_grid_tmp(3, ir) = xa(iradial, icenter) * z1(iangular) + xbasis(3, icenter)
          weight   = wxa(iradial, icenter) * w1(iangular) * xa(iradial, icenter)**2 * 4.0_dp * pi
        end if


        select case(partition_scheme)
        case('BECKE')
          !
          ! Partitionning scheme of Axel Becke, J. Chem. Phys. 88, 2547 (1988).
          !
          do kcenter=1, ncenter_basis
            rk(kcenter) = NORM2(rr_grid_tmp(:, ir)-xbasis(:, kcenter))
          end do

          s_becke(:, :) = 1.0_dp
          !$OMP PARALLEL PRIVATE(mu, rtmp)
          !$OMP DO
          do kcenter=1, ncenter_basis
            do jcenter=kcenter+1, ncenter_basis
              mu = ( rk(kcenter) - rk(jcenter) ) / kj(kcenter, jcenter)
              rtmp = smooth_step(smooth_step(smooth_step(mu)))
              s_becke(jcenter, kcenter) = 0.5_dp * ( 1.0_dp - rtmp )
              s_becke(kcenter, jcenter) = 0.5_dp * ( 1.0_dp + rtmp )
            end do
          end do
          !$OMP END DO
          !$OMP END PARALLEL

          p_becke(:) = PRODUCT(s_becke(:, :), DIM=1)
          fact_becke = p_becke(icenter) / SUM( p_becke(:) )

        case('SSF')
          !
          ! Partitionning scheme of Stratmann, Scuseria, Frisch, Chem. Phys. Lett. 257, 213 (1996)
          !

          !
          ! First screen the "obvious" values
          if( NORM2(rr_grid_tmp(:, ir)-xbasis(:, icenter)) < 0.5_dp * ( 1.0_dp - aa ) * ri ) then
            fact_becke = 1.0_dp

          else

            s_becke(:, :) = 1.0_dp

            do kcenter=1, ncenter_basis
              rk(kcenter) = NORM2(rr_grid_tmp(:, ir)-xbasis(:, kcenter))
            end do

            !$OMP PARALLEL PRIVATE(mu, mu_aa, rtmp)
            !$OMP DO
            do kcenter=1, ncenter_basis
              do jcenter=kcenter+1, ncenter_basis

                mu = ( rk(kcenter) - rk(jcenter) ) / kj(kcenter, jcenter)

                if( mu < -aa ) then
                  s_becke(kcenter, jcenter) = 0.0_dp
                else if( mu > aa ) then
                  s_becke(jcenter, kcenter) = 0.0_dp
                else
                  mu_aa = mu / aa
                  rtmp = ( 35.0_dp * mu_aa - 35.0_dp * mu_aa**3 + 21.0_dp * mu_aa**5 - 5.0_dp * mu_aa**7 ) / 16.0_dp

                  s_becke(jcenter, kcenter) = 0.5_dp * ( 1.0_dp - rtmp )
                  s_becke(kcenter, jcenter) = 0.5_dp * ( 1.0_dp + rtmp )
                end if

              end do
            end do
            !$OMP END DO
            !$OMP END PARALLEL

            p_becke(:) = PRODUCT(s_becke(:, :), DIM=1)
            fact_becke = p_becke(icenter) / SUM( p_becke(:) )
          end if

        case default
          call die('Invalid choice for the partition scheme. Change partion_scheme value in the input file')
        end select

        w_grid_tmp(ir) = weight * fact_becke

      end do
    end do
  end do

  deallocate(x1, y1, z1, w1)
  deallocate(x2, y2, z2, w2)

  call world%sum(rr_grid_tmp)
  call world%sum(w_grid_tmp)


  ! Denombrate the number of non-negligible weight in the quadrature
  ngrid = COUNT( w_grid_tmp(:) > TOL_WEIGHT )

  write(stdout, '(/,a)')      ' Setup the DFT quadrature'
  write(stdout, '(1x,a,i12)') 'Total number of grid points: ', ngrid

  ! Distribute the grid over processors
  call init_dft_grid_distribution(ngrid)

  write(stdout, '(a,i4,1x,i4,1x,i4)') ' discretization grid per atom [radial , angular max - angular min] ', &
                                    nradial, nangular_fine, nangular_coarse
  write(stdout, '(a,i8)')             ' total number of real-space points for this mpi task', ngrid

  allocate(rr_grid(3, ngrid), w_grid(ngrid), icenter_grid(ngrid))


  igrid = 0
  ir = 0
  do ir1=1, ngridmax
    if( w_grid_tmp(ir1) > TOL_WEIGHT ) then
      igrid = igrid + 1
      if( is_my_grid_task(igrid) ) then
        ir = ir + 1
        w_grid(ir) = w_grid_tmp(ir1)
        rr_grid(:, ir) = rr_grid_tmp(:, ir1)
        icenter_grid(ir) = icenter_grid_tmp(ir1)
      end if

    end if
  end do


  deallocate(rr_grid_tmp, w_grid_tmp, icenter_grid_tmp)

  if( TIMING_current_stage == TIMING_POSTSCF ) then
    call timer_tddft_grid_generation%stop()
  else
    call timer_grid_generation%stop()
  end if


  !
  ! Once the grid is set up,
  ! precalculate the wavefunctions and their gradient on a part of the grid
  !
  if( precalculate_wfn ) then

    if( TIMING_current_stage == TIMING_POSTSCF ) then
      call timer_tddft_grid_wfn%start()
    else
      call timer_grid_wfn%start()
    end if
    !
    ! grid_memory is given in Megabytes
    ! If gradient is needed, the storage is 4 times larger
    if( .NOT. needs_gradient ) then
      ngrid_max_allowed = NINT( grid_memory * 1024.0_dp**2 / ( REAL(basis%nbf, dp) * REAL(dp, dp) ) )
    else
      ngrid_max_allowed = NINT( grid_memory * 1024.0_dp**2 / ( 4.0_dp * REAL(basis%nbf, dp) * REAL(dp, dp) ) )
    end if

    ngrid_stored = MIN(ngrid, ngrid_max_allowed)
    ! Enforce a multiple of batches
    ngrid_stored = batch_size * ( ngrid_stored/batch_size )

    call prepare_basis_functions_r(basis, batch_size)
    if( needs_gradient ) then
      call prepare_basis_functions_gradr(basis, batch_size)
    end if
    if( TIMING_current_stage == TIMING_POSTSCF ) then
      call timer_tddft_grid_wfn%stop()
    else
      call timer_grid_wfn%stop()
    end if

  else
    ngrid_stored = 0
  end if

  call setup_rhocore_grid()

  if( TIMING_current_stage == TIMING_POSTSCF ) then
    call timer_tddft_grid_init%stop()
  else
    call timer_grid_init%stop()
  end if

end subroutine init_dft_grid


!=========================================================================
subroutine setup_rhocore_grid()

  !=====
  integer :: ie, icenter, ir, irad
  real(dp) :: rmax, rr, ra(3), dr
  logical :: need_rhocore, element_has_rhocore
  !=====

  if( .NOT. ALLOCATED(ecp) ) return
  need_rhocore = .FALSE.

  !
  ! Set up rhocore for non-linear core correction from the pseudopotential in PSP6 or PSP8 format
  !
  if( ANY(ecp(:)%ecp_format==ECP_PSP6) .OR. ANY(ecp(:)%ecp_format==ECP_PSP8) ) then
    do ie=1, nelement_ecp
      need_rhocore = need_rhocore .OR. ALLOCATED(ecp(ie)%rhocore)
    end do
  end if

  if( .NOT. need_rhocore) return

  allocate(rhocore(ngrid))
  allocate(rhocore_grad(ngrid, 3))
  rhocore(:)        = 0.0_dp
  rhocore_grad(:, :) = 0.0_dp

  do icenter=1, ncenter_nuclei
    element_has_rhocore = .FALSE.
    do ie=1, nelement_ecp
      if( ABS( element_ecp(ie) - zatom(icenter) ) < 1.0e-5_dp ) then
        element_has_rhocore = ALLOCATED(ecp(ie)%rhocore)
        exit
      end if
    end do

    if( .NOT. element_has_rhocore ) cycle

    rmax = ecp(ie)%rad(ecp(ie)%mmax-1)
    dr   = ecp(ie)%rad(2) - ecp(ie)%rad(1)

    do ir=1, ngrid
      ra(:) = rr_grid(:, ir) - xatom(:, icenter)
      rr = NORM2( ra(:) )
      if( rr < rmax ) then
        irad = FLOOR( rr / dr ) + 1
        rhocore(ir) = rhocore(ir) &
            + ecp(ie)%rhocore(irad, 1)   * ( ecp(ie)%rad(irad+1) - rr ) / ( ecp(ie)%rad(irad+1)-ecp(ie)%rad(irad) ) &
            + ecp(ie)%rhocore(irad+1, 1) * ( rr - ecp(ie)%rad(irad  ) ) / ( ecp(ie)%rad(irad+1)-ecp(ie)%rad(irad) )
        ! Avoid division by zero
        if( rr > 1.0e-8_dp ) then
          rhocore_grad(ir, :) = rhocore_grad(ir, :) &
              + (  ecp(ie)%rhocore(irad, 2)   * ( ecp(ie)%rad(irad+1) - rr ) / ( ecp(ie)%rad(irad+1)-ecp(ie)%rad(irad) ) &
                 + ecp(ie)%rhocore(irad+1, 2) * ( rr - ecp(ie)%rad(irad  ) ) / ( ecp(ie)%rad(irad+1)-ecp(ie)%rad(irad) ) ) &
                * ra(:) / rr
        end if
      end if
    end do

  end do
  write(*, *) 'Core density integral: ', SUM(w_grid(:)*rhocore(:))


end subroutine setup_rhocore_grid


!=========================================================================
subroutine destroy_dft_grid()

  deallocate(rr_grid)
  deallocate(w_grid)
  if( ALLOCATED(icenter_grid) ) deallocate(icenter_grid)
  if( ALLOCATED(bf_rad2) ) then
    deallocate(bf_rad2)
  end if

  if( ALLOCATED(bfr) ) then
    call clean_deallocate('basis ftns on grid', bfr)
  end if
  if( ALLOCATED(bfgx) ) then
    call clean_deallocate('basis grad ftns on grid', bfgx)
  end if
  if( ALLOCATED(bfgy) ) then
    call clean_deallocate('basis grad ftns on grid', bfgy)
  end if
  if( ALLOCATED(bfgz) ) then
    call clean_deallocate('basis grad ftns on grid', bfgz)
  end if
  if( ALLOCATED(rhocore)) deallocate(rhocore)
  if( ALLOCATED(rhocore_grad)) deallocate(rhocore_grad)
  call destroy_dft_grid_distribution()

end subroutine destroy_dft_grid


!=========================================================================
function smooth_step(mu)
  real(dp) :: smooth_step
  real(dp), intent(in) :: mu
  !=====

  smooth_step = 0.5_dp * mu * ( 3.0_dp - mu**2 )

end function smooth_step


!=========================================================================
! Partition cell function s(mu) = 1/2 ( 1 - t(mu) ) and its derivative ds/dmu for Becke or SSF
subroutine cell_function(mu, s_mu, ds_mu)
  real(dp), intent(in)  :: mu
  real(dp), intent(out) :: s_mu, ds_mu
  !=====
  real(dp) :: f1, f2, f3, z
  !=====

  select case(partition_scheme)
  case('BECKE')
    ! t = f(f(f(mu))),  f(x) = 3/2 x - 1/2 x^3
    f1 = smooth_step(mu)
    f2 = smooth_step(f1)
    f3 = smooth_step(f2)
    s_mu  = 0.5_dp * ( 1.0_dp - f3 )
    ds_mu = -0.5_dp * 1.5_dp * ( 1.0_dp - f2**2 ) * 1.5_dp * ( 1.0_dp - f1**2 ) * 1.5_dp * ( 1.0_dp - mu**2 )
  case default
    ! SSF: t = ( 35 z - 35 z^3 + 21 z^5 - 5 z^7 ) / 16,  z = mu / a
    if( mu <= -aa ) then
      s_mu  = 1.0_dp
      ds_mu = 0.0_dp
    else if( mu >= aa ) then
      s_mu  = 0.0_dp
      ds_mu = 0.0_dp
    else
      z = mu / aa
      s_mu  = 0.5_dp * ( 1.0_dp - ( 35.0_dp * z - 35.0_dp * z**3 + 21.0_dp * z**5 - 5.0_dp * z**7 ) / 16.0_dp )
      ds_mu = -0.5_dp * ( 35.0_dp - 105.0_dp * z**2 + 105.0_dp * z**4 - 35.0_dp * z**6 ) / ( 16.0_dp * aa )
    end if
  end select

end subroutine cell_function


!=========================================================================
! Grid weight contribution to the energy gradient for a batch of points
! w_g = w0_g P_A(r_g),  P_A = Z_A / \sum_C Z_C,  Z_C = \prod_{D /= C} s(mu_CD),  mu_CD = ( |r-R_C| - |r-R_D| ) / R_CD
! dE/dR_B += w_g f_g ( dZ_A/dR_B / Z_A - \sum_C dZ_C/dR_B / Z )   for B /= A (r_g fixed)
! dE/dR_A  = - \sum_{B /= A} dE/dR_B                             (translational invariance)
subroutine grid_weight_gradient(igrid_start, wf, grad)
  integer, intent(in)     :: igrid_start
  real(dp), intent(in)    :: wf(:)          ! w_g * f_g
  real(dp), intent(inout) :: grad(:, :)     ! dE/dR
  !=====
  integer  :: nr, ir, igrid, icenter, jcenter, kcenter, lcenter, owner
  real(dp) :: rr(3), zsum, prod_excl, dmu(3, 2)
  real(dp) :: rk(ncenter_basis), uk(3, ncenter_basis), kj(ncenter_basis, ncenter_basis)
  real(dp) :: s_cell(ncenter_basis, ncenter_basis), ds_cell(ncenter_basis, ncenter_basis)
  real(dp) :: mu(ncenter_basis, ncenter_basis)
  real(dp) :: zc(ncenter_basis), dzc(3, ncenter_basis, ncenter_basis)   ! dzc(:, B, C) = dZ_C/dR_B
  real(dp) :: dlnp(3, ncenter_basis)
  !=====

  if( ncenter_basis == 1 ) return
  nr = SIZE(wf)

  do jcenter=1, ncenter_basis
    do icenter=1, ncenter_basis
      kj(icenter, jcenter) = NORM2( xbasis(:, icenter) - xbasis(:, jcenter) )
    end do
  end do

  do ir=1, nr
    igrid = igrid_start + ir - 1
    owner = icenter_grid(igrid)
    rr(:) = rr_grid(:, igrid)

    do icenter=1, ncenter_basis
      rk(icenter)    = NORM2( rr(:) - xbasis(:, icenter) )
      uk(:, icenter) = ( rr(:) - xbasis(:, icenter) ) / rk(icenter)
    end do

    s_cell(:, :)  = 1.0_dp
    ds_cell(:, :) = 0.0_dp
    do jcenter=1, ncenter_basis
      do icenter=1, ncenter_basis
        if( icenter == jcenter ) cycle
        mu(icenter, jcenter) = ( rk(icenter) - rk(jcenter) ) / kj(icenter, jcenter)
        call cell_function(mu(icenter, jcenter), s_cell(icenter, jcenter), ds_cell(icenter, jcenter))
      end do
    end do
    zc(:) = PRODUCT(s_cell(:, :), DIM=2)
    zsum  = SUM(zc(:))

    ! dZ_C/dR_B with explicit dependence on the nuclei only
    dzc(:, :, :) = 0.0_dp
    do kcenter=1, ncenter_basis
      do lcenter=1, ncenter_basis
        if( kcenter == lcenter ) cycle
        if( ABS(ds_cell(kcenter, lcenter)) < 1.0e-30_dp ) cycle
        prod_excl = 1.0_dp
        do jcenter=1, ncenter_basis
          if( jcenter == kcenter .OR. jcenter == lcenter ) cycle
          prod_excl = prod_excl * s_cell(kcenter, jcenter)
        end do
        ! dmu_CD/dR_C = -u_C / R_CD - mu_CD e_CD / R_CD,  dmu_CD/dR_D = u_D / R_CD + mu_CD e_CD / R_CD
        dmu(:, 1) = -uk(:, kcenter) / kj(kcenter, lcenter) &
                    - mu(kcenter, lcenter) * ( xbasis(:, kcenter) - xbasis(:, lcenter) ) / kj(kcenter, lcenter)**2
        dmu(:, 2) =  uk(:, lcenter) / kj(kcenter, lcenter) &
                    + mu(kcenter, lcenter) * ( xbasis(:, kcenter) - xbasis(:, lcenter) ) / kj(kcenter, lcenter)**2
        dzc(:, kcenter, kcenter) = dzc(:, kcenter, kcenter) + prod_excl * ds_cell(kcenter, lcenter) * dmu(:, 1)
        dzc(:, lcenter, kcenter) = dzc(:, lcenter, kcenter) + prod_excl * ds_cell(kcenter, lcenter) * dmu(:, 2)
      end do
    end do

    do jcenter=1, ncenter_basis
      dlnp(:, jcenter) = dzc(:, jcenter, owner) / zc(owner) - SUM(dzc(:, jcenter, :), DIM=2) / zsum
    end do
    dlnp(:, owner) = 0.0_dp
    dlnp(:, owner) = -SUM(dlnp(:, :), DIM=2)

    grad(:, 1:ncenter_basis) = grad(:, 1:ncenter_basis) + wf(ir) * dlnp(:, :)
  end do

end subroutine grid_weight_gradient


!=========================================================================
!=========================================================================
subroutine prepare_basis_functions_r(basis, batch_size)

  type(basis_set), intent(in) :: basis
  integer, intent(in)         :: batch_size
  !=====
  integer                    :: igrid
  !=====

  write(stdout, '(1x,a,i7)') 'Precalculate the functions on N grid points ', ngrid_stored
  if( batch_size /= 1 ) then
    write(stdout, '(3x,a,i5,a,i4)') 'which corresponds to ', ngrid_stored/batch_size, ' batches of size ', batch_size
  end if
  call clean_allocate('basis ftns on grid', bfr, basis%nbf, ngrid_stored)

  call calculate_basis_functions_r_batch(basis, rr_grid(:, 1:ngrid_stored), bfr)

end subroutine prepare_basis_functions_r


!=========================================================================
subroutine prepare_basis_functions_gradr(basis, batch_size)

  type(basis_set), intent(in) :: basis
  integer, intent(in)         :: batch_size
  !=====
  integer                    :: igrid
  !=====

  write(stdout, *) 'Precalculate the gradients on N grid points', ngrid_stored
  if( batch_size /= 1 ) then
    write(stdout, '(3x,a,i5,a,i4)') 'which corresponds to ', ngrid_stored/batch_size, ' batches of size ', batch_size
  end if
  call clean_allocate('basis grad ftns on grid', bfgx, basis%nbf, ngrid_stored)
  call clean_allocate('basis grad ftns on grid', bfgy, basis%nbf, ngrid_stored)
  call clean_allocate('basis grad ftns on grid', bfgz, basis%nbf, ngrid_stored)


  call calculate_basis_functions_gradr_batch(basis, rr_grid(:, 1:ngrid_stored), bfgx, bfgy, bfgz)

end subroutine prepare_basis_functions_gradr


!=========================================================================
subroutine get_basis_functions_r_batch(basis, igrid, basis_function_r)

  type(basis_set), intent(in) :: basis
  integer, intent(in)         :: igrid
  real(dp), intent(out)       :: basis_function_r(:, :)
  !=====
  integer                    :: nr
  !=====

  nr = SIZE(basis_function_r, DIM=2)

  ! Check if the batch had been fully precalculated
  ! else calculate it now.
  if( igrid <= ngrid_stored .AND. igrid+nr-1 <= ngrid_stored ) then
    basis_function_r(:, :) = bfr(:, igrid:igrid+nr-1)
  else
    call calculate_basis_functions_r_batch(basis, rr_grid(:, igrid:igrid+nr-1), basis_function_r)
  end if

end subroutine get_basis_functions_r_batch


!=========================================================================
subroutine get_basis_functions_gradr_batch(basis, igrid, bf_gradx, bf_grady, bf_gradz)

  type(basis_set), intent(in) :: basis
  integer, intent(in)         :: igrid
  real(dp), intent(out)       :: bf_gradx(:, :), bf_grady(:, :), bf_gradz(:, :)
  !=====
  integer                    :: nr
  !=====

  nr = SIZE(bf_gradx, DIM=2)

  ! Check if the batch had been fully precalculated
  ! else calculate it now.
  if( igrid <= ngrid_stored .AND. igrid+nr-1 <= ngrid_stored ) then
    bf_gradx(:, :) = bfgx(:, igrid:igrid+nr-1)
    bf_grady(:, :) = bfgy(:, igrid:igrid+nr-1)
    bf_gradz(:, :) = bfgz(:, igrid:igrid+nr-1)
  else
    call calculate_basis_functions_gradr_batch(basis, rr_grid(:, igrid:igrid+nr-1), &
                                              bf_gradx, bf_grady, bf_gradz)
  end if

end subroutine get_basis_functions_gradr_batch


!=========================================================================
subroutine calculate_basis_functions_r(basis, rr, basis_function_r)

  type(basis_set), intent(in) :: basis
  real(dp), intent(in)        :: rr(3)
  real(dp), intent(out)       :: basis_function_r(basis%nbf)
  !=====
  integer              :: gt
  integer              :: i_cart
  integer              :: ishell, ibf1, ibf2, ibf1_cart
  integer              :: ni_cart, li
  real(dp), allocatable :: basis_function_r_cart(:)
  !=====


  gt = get_gaussian_type_tag(basis%gaussian_type)

  !$OMP PARALLEL PRIVATE(li, ni_cart, ibf1, ibf1_cart, ibf2, basis_function_r_cart)
  !$OMP DO
  do ishell=1, basis%nshell
    li        = basis%shell(ishell)%am
    ni_cart   = number_basis_function_am('CART',li)
    ibf1      = basis%shell(ishell)%istart
    ibf1_cart = basis%shell(ishell)%istart_cart
    ibf2      = basis%shell(ishell)%iend


    allocate(basis_function_r_cart(ni_cart))

    do i_cart=1, ni_cart
      basis_function_r_cart(i_cart) = eval_basis_function(basis%bfc(ibf1_cart+i_cart-1), rr)
    end do
    basis_function_r(ibf1:ibf2) = MATMUL(  basis_function_r_cart(:) , cart_to_pure(li, gt)%matrix(:, :) )
    deallocate(basis_function_r_cart)

  end do
  !$OMP END DO
  !$OMP END PARALLEL


end subroutine calculate_basis_functions_r


!=========================================================================
subroutine calculate_basis_functions_r_batch(basis, rr, basis_function_r)

  type(basis_set), intent(in) :: basis
  real(dp), intent(in)        :: rr(:, :)
  real(dp), intent(out)       :: basis_function_r(:, :)
  !=====
  integer              :: gt
  integer              :: ir, nr
  integer              :: ishell, ibf1, ibf2, ibf1_cart
  integer              :: i_cart
  integer              :: ni_cart, li
  real(dp), allocatable :: basis_function_r_cart(:, :)
  !=====

  nr = SIZE(basis_function_r(:, :), DIM=2)

  gt = get_gaussian_type_tag(basis%gaussian_type)

  !$OMP PARALLEL PRIVATE(li, ni_cart, ibf1, ibf1_cart, ibf2, basis_function_r_cart)
  !$OMP DO
  do ishell=1, basis%nshell
    li      = basis%shell(ishell)%am
    ni_cart = number_basis_function_am('CART',li)
    ibf1      = basis%shell(ishell)%istart
    ibf1_cart = basis%shell(ishell)%istart_cart
    ibf2      = basis%shell(ishell)%iend

    allocate(basis_function_r_cart(ni_cart, nr))

    do ir=1, nr
      do i_cart=1, ni_cart
        basis_function_r_cart(i_cart, ir) = eval_basis_function(basis%bfc(ibf1_cart+i_cart-1), rr(:, ir))
      end do
    end do

    basis_function_r(ibf1:ibf2, :) = MATMUL(  TRANSPOSE(cart_to_pure(li, gt)%matrix(:, :)) , basis_function_r_cart(:, :) )
    deallocate(basis_function_r_cart)

  end do
  !$OMP END DO
  !$OMP END PARALLEL


end subroutine calculate_basis_functions_r_batch


!=========================================================================
subroutine calculate_basis_functions_gradr(basis, rr, basis_function_gradr)

  type(basis_set), intent(in) :: basis
  real(dp), intent(in)        :: rr(3)
  real(dp), intent(out)       :: basis_function_gradr(3, basis%nbf)
  !=====
  integer              :: gt
  integer              :: ishell, ibf1, ibf2, ibf1_cart
  integer              :: i_cart
  integer              :: ni_cart, li
  real(dp), allocatable :: basis_function_gradr_cart(:, :)
  !=====

  gt = get_gaussian_type_tag(basis%gaussian_type)

  !$OMP PARALLEL PRIVATE(li, ni_cart, ibf1, ibf1_cart, ibf2, basis_function_gradr_cart)
  !$OMP DO
  do ishell=1, basis%nshell
    li      = basis%shell(ishell)%am
    ni_cart = number_basis_function_am('CART',li)
    ibf1      = basis%shell(ishell)%istart
    ibf1_cart = basis%shell(ishell)%istart_cart
    ibf2      = basis%shell(ishell)%iend

    allocate(basis_function_gradr_cart(3, ni_cart))

    do i_cart=1, ni_cart
      basis_function_gradr_cart(:, i_cart) = eval_basis_function_grad(basis%bfc(ibf1_cart+i_cart-1), rr)
    end do

    basis_function_gradr(:, ibf1:ibf2) = MATMUL( basis_function_gradr_cart(:, :) , cart_to_pure(li, gt)%matrix(:, :) )

    deallocate(basis_function_gradr_cart)

  end do
  !$OMP END DO
  !$OMP END PARALLEL


end subroutine calculate_basis_functions_gradr


!=========================================================================
subroutine calculate_basis_functions_gradr_batch(basis, rr, bf_gradx, bf_grady, bf_gradz)

  type(basis_set), intent(in) :: basis
  real(dp), intent(in)        :: rr(:, :)
  real(dp), intent(out)       :: bf_gradx(:, :)
  real(dp), intent(out)       :: bf_grady(:, :)
  real(dp), intent(out)       :: bf_gradz(:, :)
  !=====
  integer              :: gt
  integer              :: ir, nr
  integer              :: ishell, ibf1, ibf2, ibf1_cart
  integer              :: i_cart
  integer              :: ni_cart, li
  real(dp), allocatable :: basis_function_gradr_cart(:, :, :)
  !=====

  nr = SIZE(bf_gradx, DIM=2)
  gt = get_gaussian_type_tag(basis%gaussian_type)

  !$OMP PARALLEL PRIVATE(li, ni_cart, ibf1, ibf1_cart, ibf2, basis_function_gradr_cart)
  !$OMP DO
  do ishell=1, basis%nshell
    li      = basis%shell(ishell)%am
    ni_cart = number_basis_function_am('CART',li)
    ibf1      = basis%shell(ishell)%istart
    ibf1_cart = basis%shell(ishell)%istart_cart
    ibf2      = basis%shell(ishell)%iend

    allocate(basis_function_gradr_cart(ni_cart, nr, 3))

    do ir=1, nr
      do i_cart=1, ni_cart
        basis_function_gradr_cart(i_cart, ir, :) = eval_basis_function_grad(basis%bfc(ibf1_cart+i_cart-1), rr(:, ir))
      end do
    end do

    bf_gradx(ibf1:ibf2, :) = MATMUL(  TRANSPOSE(cart_to_pure(li, gt)%matrix(:, :)) , basis_function_gradr_cart(:, :, 1) )
    bf_grady(ibf1:ibf2, :) = MATMUL(  TRANSPOSE(cart_to_pure(li, gt)%matrix(:, :)) , basis_function_gradr_cart(:, :, 2) )
    bf_gradz(ibf1:ibf2, :) = MATMUL(  TRANSPOSE(cart_to_pure(li, gt)%matrix(:, :)) , basis_function_gradr_cart(:, :, 3) )

    deallocate(basis_function_gradr_cart)

  end do
  !$OMP END DO
  !$OMP END PARALLEL


end subroutine calculate_basis_functions_gradr_batch


!=========================================================================
!=========================================================================
! Hessian of the basis functions on a batch of points: bf_hess(nbf, nr, 6) with xx, yy, zz, xy, xz, yz
subroutine calculate_basis_functions_hessr_batch(basis, rr, bf_hess)

  type(basis_set), intent(in) :: basis
  real(dp), intent(in)        :: rr(:, :)
  real(dp), intent(out)       :: bf_hess(:, :, :)
  !=====
  integer              :: gt
  integer              :: ir, nr, icomp
  integer              :: ishell, ibf1, ibf2, ibf1_cart
  integer              :: i_cart
  integer              :: ni_cart, li
  real(dp), allocatable :: basis_function_hessr_cart(:, :, :)
  !=====

  nr = SIZE(bf_hess, DIM=2)
  gt = get_gaussian_type_tag(basis%gaussian_type)

  !$OMP PARALLEL PRIVATE(li, ni_cart, ibf1, ibf1_cart, ibf2, basis_function_hessr_cart)
  !$OMP DO
  do ishell=1, basis%nshell
    li      = basis%shell(ishell)%am
    ni_cart = number_basis_function_am('CART',li)
    ibf1      = basis%shell(ishell)%istart
    ibf1_cart = basis%shell(ishell)%istart_cart
    ibf2      = basis%shell(ishell)%iend

    allocate(basis_function_hessr_cart(ni_cart, nr, 6))

    do ir=1, nr
      do i_cart=1, ni_cart
        basis_function_hessr_cart(i_cart, ir, :) = eval_basis_function_hess(basis%bfc(ibf1_cart+i_cart-1), rr(:, ir))
      end do
    end do

    do icomp=1, 6
      bf_hess(ibf1:ibf2, :, icomp) = MATMUL( TRANSPOSE(cart_to_pure(li, gt)%matrix(:, :)) , basis_function_hessr_cart(:, :, icomp) )
    end do

    deallocate(basis_function_hessr_cart)

  end do
  !$OMP END DO
  !$OMP END PARALLEL

end subroutine calculate_basis_functions_hessr_batch


!=========================================================================
subroutine calculate_basis_functions_laplr(basis, rr, basis_function_gradr, basis_function_laplr)

  type(basis_set), intent(in) :: basis
  real(dp), intent(in)        :: rr(3)
  real(dp), intent(out)       :: basis_function_gradr(3, basis%nbf)
  real(dp), intent(out)       :: basis_function_laplr(3, basis%nbf)
  !=====
  integer              :: gt
  integer              :: ishell, ibf1, ibf2, ibf1_cart
  integer              :: i_cart
  integer              :: ni_cart, li
  real(dp), allocatable :: basis_function_gradr_cart(:, :)
  real(dp), allocatable :: basis_function_laplr_cart(:, :)
  !=====

  gt = get_gaussian_type_tag(basis%gaussian_type)

  do ishell=1, basis%nshell
    li      = basis%shell(ishell)%am
    ni_cart = number_basis_function_am('CART',li)
    ibf1      = basis%shell(ishell)%istart
    ibf1_cart = basis%shell(ishell)%istart_cart
    ibf2      = basis%shell(ishell)%iend


    allocate(basis_function_gradr_cart(3, ni_cart))
    allocate(basis_function_laplr_cart(3, ni_cart))

    do i_cart=1, ni_cart
      basis_function_gradr_cart(:, i_cart)        = eval_basis_function_grad(basis%bfc(ibf1_cart+i_cart-1), rr)
      basis_function_laplr_cart(:, i_cart)        = eval_basis_function_lapl(basis%bfc(ibf1_cart+i_cart-1), rr)
    end do

    basis_function_gradr(:, ibf1:ibf2) = MATMUL(  basis_function_gradr_cart(:, :) , cart_to_pure(li, gt)%matrix(:, :) )
    basis_function_laplr(:, ibf1:ibf2) = MATMUL(  basis_function_laplr_cart(:, :) , cart_to_pure(li, gt)%matrix(:, :) )
    deallocate(basis_function_gradr_cart, basis_function_laplr_cart)

  end do


end subroutine calculate_basis_functions_laplr


!=========================================================================
end module m_dft_grid
!=========================================================================
