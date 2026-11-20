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

  ! W (nauxil_global x nauxil_global) is distributed on the 3-center SCALAPACK grid
  real(dp), allocatable :: w_kerker(:, :)
  integer               :: desc_w(NDEL)


contains


!=========================================================================
! Build the Kerker matrix W = 1 - V^{-1/2} [ \sum_q w_q V^{erf}(omega_q) ] V^{-1/2}
! Must be called right after the short-range RI integrals, while eri_2center_sqrtinv is available
!=========================================================================
subroutine init_kerker(auxil_basis)
  type(basis_set), intent(inout) :: auxil_basis
  !=====
  integer               :: naux, iquad, iaux
  integer               :: mlocal, nlocal, ilocal, jlocal, info
  real(dp)              :: u_quad(KERKER_NQUAD), w_quad(KERKER_NQUAD), omega
  real(dp)              :: eigval_min, eigval_max
  real(dp), allocatable :: a_local(:, :), t_local(:, :), tmp(:, :), eigval(:)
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

  eigval_min =  HUGE(1.0_dp)
  eigval_max = -HUGE(1.0_dp)

  if( cntxt_3center > 0 ) then

    !
    ! Symmetrize A from its lower triangle: A + A^T with the diagonal counted once
    !
    allocate(tmp, SOURCE=a_local)
#if defined(HAVE_SCALAPACK)
    call PDGEADD('T', naux, naux, 1.0_dp, a_local, 1, 1, desc_2center, 1.0_dp, tmp, 1, 1, desc_2center)
    do jlocal=1, SIZE(tmp, DIM=2)
      do ilocal=1, SIZE(tmp, DIM=1)
        if( rowindex_local_to_global(desc_2center, ilocal) == colindex_local_to_global(desc_2center, jlocal) ) &
          tmp(ilocal, jlocal) = 0.5_dp * tmp(ilocal, jlocal)
      end do
    end do
#else
    do iaux=1, naux
      tmp(iaux, iaux+1:) = tmp(iaux+1:, iaux)
    end do
#endif
    deallocate(a_local)

    !
    ! T = A S  and  W = 1 - S^T T  with S = V^{-1/2}
    !
    allocate(t_local, MOLD=eri_2center_sqrtinv)
    mlocal = NUMROC(nauxil_global, MB_3center, iprow_3center, first_row, nprow_3center)
    nlocal = NUMROC(nauxil_global, NB_3center, ipcol_3center, first_col, npcol_3center)
    call clean_allocate('Kerker matrix W', w_kerker, mlocal, nlocal)
#if defined(HAVE_SCALAPACK)
    call DESCINIT(desc_w, nauxil_global, nauxil_global, MB_3center, NB_3center, first_row, first_col, &
                  cntxt_3center, MAX(1, mlocal), info)
    call PDGEMM('N', 'N', naux, nauxil_global, naux, 1.0_dp, tmp, 1, 1, desc_2center, &
                eri_2center_sqrtinv, 1, 1, desc_2center_sqrtinv, 0.0_dp, t_local, 1, 1, desc_2center_sqrtinv)
    call PDGEMM('T', 'N', nauxil_global, nauxil_global, naux, -1.0_dp, eri_2center_sqrtinv, 1, 1, desc_2center_sqrtinv, &
                t_local, 1, 1, desc_2center_sqrtinv, 0.0_dp, w_kerker, 1, 1, desc_w)
    do jlocal=1, nlocal
      do ilocal=1, mlocal
        if( rowindex_local_to_global(desc_w, ilocal) == colindex_local_to_global(desc_w, jlocal) ) &
          w_kerker(ilocal, jlocal) = w_kerker(ilocal, jlocal) + 1.0_dp
      end do
    end do
#else
    call DGEMM('N', 'N', naux, nauxil_global, naux, 1.0_dp, tmp, naux, eri_2center_sqrtinv, naux, 0.0_dp, t_local, naux)
    call DGEMM('T', 'N', nauxil_global, nauxil_global, naux, -1.0_dp, eri_2center_sqrtinv, naux, t_local, naux, &
               0.0_dp, w_kerker, nauxil_global)
    do iaux=1, nauxil_global
      w_kerker(iaux, iaux) = w_kerker(iaux, iaux) + 1.0_dp
    end do
#endif
    deallocate(tmp, t_local)

    ! The eigenvalues of W are the Kerker filter values: they should lie in ]0,1]
    allocate(tmp, SOURCE=w_kerker)
    allocate(eigval(nauxil_global))
#if defined(HAVE_SCALAPACK)
    call diagonalize_eigval_sca(' ', tmp, desc_w, eigval)
#else
    call diagonalize_wo_vectors(' ', tmp, eigval)
#endif
    eigval_min = MINVAL(eigval)
    eigval_max = MAXVAL(eigval)
    deallocate(tmp, eigval)

  else
    deallocate(a_local)
    call clean_allocate('Kerker matrix W', w_kerker, 0, 0)
  end if
  call destroy_eri_2center()

  call world%min(eigval_min)
  call world%max(eigval_max)
  write(stdout, '(1x,a,es12.4,a,es12.4,/)') 'Kerker filter eigenvalues range: ', eigval_min, ' to ', eigval_max
  if( eigval_min < -1.0e-6_dp .OR. eigval_max > 1.0_dp + 1.0e-6_dp ) &
    call issue_warning('init_kerker: Kerker filter eigenvalues outside [0,1]')

end subroutine init_kerker


!=========================================================================
subroutine destroy_kerker()
  !=====

  if( ALLOCATED(w_kerker) ) call clean_deallocate('Kerker matrix W', w_kerker)

end subroutine destroy_kerker


!=========================================================================
! Kerker-filtered Hartree response to the residual:
!   x_eff = x_in + W ( x_out - x_in )
!   ham_kerker = B ( x_eff - x_out )
! ham_kerker only enters the extrapolation of the hamiltonian, not the DIIS residuals.
! x_kerker: on entry x_in, the auxiliary density of the input Hamiltonian
!           (unallocated at the first SCF cycle); on exit x_eff
!=========================================================================
subroutine kerker_precondition_hartree(p_matrix, x_kerker, ham_kerker)
  real(dp), intent(in)                 :: p_matrix(:, :, :)
  real(dp), allocatable, intent(inout) :: x_kerker(:)
  real(dp), intent(out)                :: ham_kerker(:, :)
  !=====
  integer               :: nbf, ipair, kbf, lbf, ibf
  real(dp), allocatable :: pmat(:), x_out(:), x_local(:), dx(:), wdx(:)
  !=====

  if( .NOT. ALLOCATED(w_kerker) ) call die('kerker_precondition_hartree: init_kerker has not been called')

  nbf = SIZE(ham_kerker, DIM=1)
  ham_kerker(:, :) = 0.0_dp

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
  call kerker_apply_w(dx, wdx)
  x_kerker(:) = x_kerker(:) + wdx(:)

  write(stdout, '(1x,a,es12.4,a,es12.4)') 'Kerker preconditioning:  |x_out - x_in| = ', NORM2(dx), &
                                          '   |x_eff - x_out| = ', NORM2(x_kerker(:) - x_out(:))

  !
  ! ham_kerker = B ( x_eff - x_out )
  !
  x_local(:) = x_kerker(ibf_auxil_g(:)) - x_out(ibf_auxil_g(:))
  call DGEMV('N', npair, nauxil_local, 1.0_dp, eri_3center, npair, x_local, 1, 0.0_dp, pmat, 1)
  call auxil%sum(pmat)

  ! Negligible shell pairs are absent from index_basis: their entries stay 0
  do ipair=1, npair
    kbf = index_basis(1, ipair)
    lbf = index_basis(2, ipair)
    ham_kerker(kbf, lbf) = pmat(ipair)
    ham_kerker(lbf, kbf) = pmat(ipair)
  end do
  do ibf=1, nbf
    ham_kerker(ibf, ibf) = ham_kerker(ibf, ibf) * 2.0_dp
  end do

  deallocate(pmat, x_local, x_out, dx, wdx)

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
! wdx = W dx for a vector dx replicated on all procs, W being distributed on the 3-center grid
! Each element of W is owned by a single proc of the grid
!=========================================================================
subroutine kerker_apply_w(dx, wdx)
  real(dp), intent(in)  :: dx(:)
  real(dp), intent(out) :: wdx(:)
  !=====
#if defined(HAVE_SCALAPACK)
  integer               :: mlocal, nlocal, ilocal, jlocal
  real(dp), allocatable :: dx_local(:), wdx_local(:)
#endif
  !=====

#if defined(HAVE_SCALAPACK)
  wdx(:) = 0.0_dp
  mlocal = SIZE(w_kerker, DIM=1)
  nlocal = SIZE(w_kerker, DIM=2)
  if( cntxt_3center > 0 .AND. mlocal > 0 .AND. nlocal > 0 ) then
    allocate(dx_local(nlocal), wdx_local(mlocal))
    do jlocal=1, nlocal
      dx_local(jlocal) = dx(colindex_local_to_global(desc_w, jlocal))
    end do
    call DGEMV('N', mlocal, nlocal, 1.0_dp, w_kerker, mlocal, dx_local, 1, 0.0_dp, wdx_local, 1)
    do ilocal=1, mlocal
      wdx(rowindex_local_to_global(desc_w, ilocal)) = wdx_local(ilocal)
    end do
    deallocate(dx_local, wdx_local)
  end if
  call world%sum(wdx)
#else
  call DGEMV('N', SIZE(dx), SIZE(dx), 1.0_dp, w_kerker, SIZE(dx), dx, 1, 0.0_dp, wdx, 1)
#endif

end subroutine kerker_apply_w


!=========================================================================
end module m_kerker
!=========================================================================
