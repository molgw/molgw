!=========================================================================
! This file is part of MOLGW.
! Author: Fabien Bruneval
!
! This module contains
! the Kerker preconditioning of the Hartree response in the SCF mixing
!
! In the Coulomb-orthonormalized auxiliary basis, the Kerker filter G^2/(G^2+k0^2)
! is the matrix W = V^{-1/2} V^{Yukawa} V^{-1/2}.
! The Yukawa kernel exp(-k0 r)/r is obtained from erf-attenuated integrals:
!   exp(-k0 r)/r = 1/r - \sum_q w_q erf(omega_q r)/r     (Gauss-Laguerre quadrature)
!
!=========================================================================
#include "molgw.h"
module m_kerker
  use m_definitions
  use m_warning
  use m_memory
  use m_mpi
  use m_scalapack
  use m_inputparam, only: kerker_k0
  use m_basis_set
  use m_linear_algebra, only: diagonalize_wo_vectors
  use m_libcint_tools
  use m_eri, only: eri_3center, npair, nauxil_local, nauxil_global, index_basis, ibf_auxil_g
  use m_eri_calculate, only: eri_2center, desc_2center, eri_2center_sqrtinv, desc_2center_sqrtinv, &
                             calculate_integrals_eri_2center_scalapack, destroy_eri_2center


  implicit none

  private
  public :: init_kerker, destroy_kerker, kerker_precondition_hartree

  integer, parameter :: KERKER_NQUAD = 8   ! number of erf-attenuated kernels in the Yukawa quadrature

  real(dp), allocatable :: w_kerker(:, :)   ! nauxil_global x nauxil_global, replicated on all procs


contains


!=========================================================================
! Build the Kerker matrix W = 1 - V^{-1/2} [ \sum_q w_q V^{erf}(omega_q) ] V^{-1/2}
! Must be called right after the short-range RI integrals, while eri_2center_sqrtinv is available
!=========================================================================
subroutine init_kerker(auxil_basis)
  type(basis_set), intent(inout) :: auxil_basis
  !=====
  integer               :: naux, iquad, iaux
  real(dp)              :: u_quad(KERKER_NQUAD), w_quad(KERKER_NQUAD), omega
  real(dp), allocatable :: a_local(:, :), a_global(:, :), sqrtinv_global(:, :), tmp(:, :), eigval(:)
  !=====

  if( ALLOCATED(w_kerker) ) call destroy_kerker()

  naux = auxil_basis%nbf

  write(stdout, '(/,1x,a,f10.5,a)') 'Kerker preconditioning of the Hartree response with k0 = ', kerker_k0, ' bohr^-1'
  write(stdout, '(1x,a,i4)')        'Yukawa kernel from erf-attenuated kernels, number of quadrature points: ', KERKER_NQUAD

  call gauss_laguerre(u_quad, w_quad)

  !
  ! A = \sum_q w_q V^{erf}(omega_q) in the distributed layout of eri_2center (lower triangle only)
  !
  do iquad=1, KERKER_NQUAD
    omega = 0.5_dp * kerker_k0 / SQRT(u_quad(iquad))
    write(stdout, '(1x,a,i3,a,es12.4,a,es12.4)') 'Quadrature point ', iquad, '   omega (bohr^-1): ', omega, &
                                                 '   weight: ', w_quad(iquad)
    call calculate_integrals_eri_2center_scalapack(auxil_basis, 1.0_dp / omega)
    if( .NOT. ALLOCATED(a_local) ) then
      if( ALLOCATED(eri_2center) ) then
        allocate(a_local, MOLD=eri_2center)
      else
        allocate(a_local(0, 0))
      end if
      a_local(:, :) = 0.0_dp
    end if
    if( ALLOCATED(eri_2center) ) a_local(:, :) = a_local(:, :) + w_quad(iquad) * eri_2center(:, :)
  end do
#if defined(HAVE_LIBCINT)
  call set_erf_screening_length_libcint(auxil_basis, 0.0_dp)
#endif

  allocate(a_global(naux, naux))
  allocate(sqrtinv_global(naux, nauxil_global))
  call gather_3center_grid(desc_2center, a_local, a_global)
  if( ALLOCATED(eri_2center_sqrtinv) ) then
    call gather_3center_grid(desc_2center_sqrtinv, eri_2center_sqrtinv, sqrtinv_global)
  else
    deallocate(a_local)
    allocate(a_local(0, 0))
    call gather_3center_grid(desc_2center_sqrtinv, a_local, sqrtinv_global)
  end if
  deallocate(a_local)
  call destroy_eri_2center()

  ! Only the lower triangle of the 2-center integrals is calculated
  do iaux=1, naux
    a_global(iaux, iaux+1:) = a_global(iaux+1:, iaux)
  end do

  !
  ! W = 1 - S^T A S  with S = V^{-1/2}
  !
  allocate(tmp(naux, nauxil_global))
  call DGEMM('N', 'N', naux, nauxil_global, naux, 1.0_dp, a_global, naux, sqrtinv_global, naux, 0.0_dp, tmp, naux)
  deallocate(a_global)
  call clean_allocate('Kerker matrix W', w_kerker, nauxil_global, nauxil_global)
  call DGEMM('T', 'N', nauxil_global, nauxil_global, naux, -1.0_dp, sqrtinv_global, naux, tmp, naux, &
             0.0_dp, w_kerker, nauxil_global)
  deallocate(tmp, sqrtinv_global)
  do iaux=1, nauxil_global
    w_kerker(iaux, iaux) = w_kerker(iaux, iaux) + 1.0_dp
  end do
  w_kerker(:, :) = 0.5_dp * ( w_kerker(:, :) + TRANSPOSE(w_kerker(:, :)) )

  ! The eigenvalues of W are the Kerker filter values: they should lie in ]0,1]
  allocate(tmp, SOURCE=w_kerker)
  allocate(eigval(nauxil_global))
  call diagonalize_wo_vectors(' ', tmp, eigval)
  write(stdout, '(1x,a,es12.4,a,es12.4,/)') 'Kerker filter eigenvalues range: ', MINVAL(eigval), ' to ', MAXVAL(eigval)
  if( MINVAL(eigval) < -1.0e-6_dp .OR. MAXVAL(eigval) > 1.0_dp + 1.0e-6_dp ) &
    call issue_warning('init_kerker: Kerker filter eigenvalues outside [0,1]')
  deallocate(tmp, eigval)

end subroutine init_kerker


!=========================================================================
subroutine destroy_kerker()
  !=====

  if( ALLOCATED(w_kerker) ) call clean_deallocate('Kerker matrix W', w_kerker)

end subroutine destroy_kerker


!=========================================================================
! Replace the Hartree response to the residual by its Kerker-filtered version:
!   x_eff = x_in + W ( x_out - x_in )
!   hamiltonian += B ( x_eff - x_out )
! x_kerker: on entry x_in, the auxiliary density of the input Hamiltonian
!           (unallocated at the first SCF cycle); on exit x_eff
!=========================================================================
subroutine kerker_precondition_hartree(p_matrix, x_kerker, hamiltonian)
  real(dp), intent(in)                 :: p_matrix(:, :, :)
  real(dp), allocatable, intent(inout) :: x_kerker(:)
  real(dp), intent(inout)              :: hamiltonian(:, :, :)
  !=====
  integer               :: nbf, ipair, kbf, lbf, ibf, ispin
  real(dp), allocatable :: pmat(:), x_out(:), x_local(:), dx(:), wdx(:), hcorr(:, :)
  !=====

  if( .NOT. ALLOCATED(w_kerker) ) call die('kerker_precondition_hartree: init_kerker has not been called')

  nbf = SIZE(hamiltonian, DIM=1)

  !
  ! x_out = B^T P  (auxiliary density of the output density matrix)
  ! the diagonal pairs of eri_3center include a factor 0.5
  !
  allocate(pmat(npair), x_local(nauxil_local), x_out(nauxil_global))
  do ipair=1, npair
    kbf = index_basis(1, ipair)
    lbf = index_basis(2, ipair)
    pmat(ipair) = SUM(p_matrix(kbf, lbf, :)) * 2.0_dp
  end do
  call DGEMV('T', npair, nauxil_local, 1.0_dp, eri_3center, npair, pmat, 1, 0.0_dp, x_local, 1)
  x_out(:) = 0.0_dp
  x_out(ibf_auxil_g(:)) = x_local(:)
  call auxil%sum(x_out)

  if( .NOT. ALLOCATED(x_kerker) ) then
    ! First cycle: no input auxiliary density yet, no preconditioning
    allocate(x_kerker, SOURCE=x_out)
    deallocate(pmat, x_local, x_out)
    return
  end if

  !
  ! x_eff = x_in + W ( x_out - x_in )
  !
  allocate(dx(nauxil_global), wdx(nauxil_global))
  dx(:) = x_out(:) - x_kerker(:)
  call DSYMV('L', nauxil_global, 1.0_dp, w_kerker, nauxil_global, dx, 1, 0.0_dp, wdx, 1)
  x_kerker(:) = x_kerker(:) + wdx(:)

  write(stdout, '(1x,a,es12.4,a,es12.4)') 'Kerker preconditioning:  |x_out - x_in| = ', NORM2(dx), &
                                          '   |x_eff - x_out| = ', NORM2(x_kerker(:) - x_out(:))

  !
  ! hamiltonian += B ( x_eff - x_out )
  !
  x_local(:) = x_kerker(ibf_auxil_g(:)) - x_out(ibf_auxil_g(:))
  call DGEMV('N', npair, nauxil_local, 1.0_dp, eri_3center, npair, x_local, 1, 0.0_dp, pmat, 1)
  call auxil%sum(pmat)

  ! Negligible shell pairs are absent from index_basis
  allocate(hcorr(nbf, nbf))
  hcorr(:, :) = 0.0_dp
  do ipair=1, npair
    kbf = index_basis(1, ipair)
    lbf = index_basis(2, ipair)
    hcorr(kbf, lbf) = pmat(ipair)
    hcorr(lbf, kbf) = pmat(ipair)
  end do
  do ibf=1, nbf
    hcorr(ibf, ibf) = hcorr(ibf, ibf) * 2.0_dp
  end do
  do ispin=1, SIZE(hamiltonian, DIM=3)
    hamiltonian(:, :, ispin) = hamiltonian(:, :, ispin) + hcorr(:, :)
  end do

  deallocate(pmat, x_local, x_out, dx, wdx, hcorr)

end subroutine kerker_precondition_hartree


!=========================================================================
! Gauss-Laguerre quadrature \int_0^\infty e^{-u} f(u) du = \sum_q w_q f(u_q)
! from the eigendecomposition of the Jacobi matrix (Golub-Welsch)
!=========================================================================
subroutine gauss_laguerre(u_quad, w_quad)
  real(dp), intent(out) :: u_quad(:), w_quad(:)
  !=====
  integer               :: nquad, iquad, info
  real(dp), allocatable :: offdiag(:), eigvec(:, :), work(:)
  !=====

  nquad = SIZE(u_quad)
  allocate(offdiag(MAX(1, nquad-1)), eigvec(nquad, nquad), work(MAX(1, 2*nquad-2)))
  do iquad=1, nquad
    u_quad(iquad) = REAL(2 * iquad - 1, dp)
  end do
  do iquad=1, nquad-1
    offdiag(iquad) = REAL(iquad, dp)
  end do
  call DSTEV('V', nquad, u_quad, offdiag, eigvec, nquad, work, info)
  if( info /= 0 ) call die('gauss_laguerre: diagonalization failed')
  w_quad(:) = eigvec(1, :)**2
  deallocate(offdiag, eigvec, work)

end subroutine gauss_laguerre


!=========================================================================
! Gather a matrix distributed on the 3-center SCALAPACK grid into a global matrix on all procs
! Each element is owned by a single proc of the grid
!=========================================================================
subroutine gather_3center_grid(desc, matrix_local, matrix_global)
  integer, intent(in)   :: desc(NDEL)
  real(dp), intent(in)  :: matrix_local(:, :)
  real(dp), intent(out) :: matrix_global(:, :)
  !=====
#if defined(HAVE_SCALAPACK)
  integer :: ilocal, jlocal, iglobal, jglobal
#endif
  !=====

#if defined(HAVE_SCALAPACK)
  matrix_global(:, :) = 0.0_dp
  if( cntxt_3center > 0 ) then
    do jlocal=1, SIZE(matrix_local, DIM=2)
      jglobal = colindex_local_to_global(desc, jlocal)
      do ilocal=1, SIZE(matrix_local, DIM=1)
        iglobal = rowindex_local_to_global(desc, ilocal)
        matrix_global(iglobal, jglobal) = matrix_local(ilocal, jlocal)
      end do
    end do
  end if
  call world%sum(matrix_global)
#else
  matrix_global(:, :) = matrix_local(:, :)
#endif

end subroutine gather_3center_grid


!=========================================================================
end module m_kerker
!=========================================================================
