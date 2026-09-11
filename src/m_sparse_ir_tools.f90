!=========================================================================
! This file is part of MOLGW.
! Author: Fabien Bruneval
!
! This module contains
! the methods to interface with the C API of the sparse-ir library
! (intermediate representation / sparse sampling of Matsubara Green's
! functions), used by the finite-temperature self-consistent GW module.
! * explicit interfaces with C binding, no dependency on any pre-existing
!   Fortran binding package
!
! Only the subset of the sparse-ir C API (libsparseir, see the
! sparse-ir-capi crate of https://github.com/SpM-lab/sparse-ir-rs) that is
! needed to build a finite-temperature IR basis and to fit/evaluate
! Green's-function-like objects on sparse tau / Matsubara sampling grids
! is bound here: logistic kernel, SVE, finite-temperature basis, basis
! functions (u), and tau / Matsubara sparse sampling.
!
!=========================================================================
#include "molgw.h"
module m_sparse_ir_tools
  use, intrinsic :: ISO_C_BINDING
  use m_definitions
  use m_warning

  implicit none
  private

  !=========================================================================
  ! Constants mirrored from sparseir.h
  !=========================================================================
  integer(C_INT), parameter, public :: IR_STATISTICS_BOSONIC   =  0_C_INT
  integer(C_INT), parameter, public :: IR_STATISTICS_FERMIONIC =  1_C_INT

  integer(C_INT), parameter, public :: IR_ORDER_ROW_MAJOR      =  0_C_INT
  integer(C_INT), parameter, public :: IR_ORDER_COLUMN_MAJOR   =  1_C_INT

  integer(C_INT), parameter, public :: IR_TWORK_FLOAT64        =  0_C_INT
  integer(C_INT), parameter, public :: IR_TWORK_FLOAT64X2      =  1_C_INT
  integer(C_INT), parameter, public :: IR_TWORK_AUTO           = -1_C_INT

  integer(C_INT), parameter, public :: IR_COMPUTATION_SUCCESS  =  0_C_INT

  public :: sparseir_check

  public :: spir_logistic_kernel_new, &
            spir_kernel_release, &
            spir_sve_result_new, &
            spir_sve_result_release, &
            spir_basis_new, &
            spir_basis_release, &
            spir_basis_get_size, &
            spir_basis_get_stats, &
            spir_basis_get_n_default_taus, &
            spir_basis_get_default_taus, &
            spir_basis_get_n_default_matsus, &
            spir_basis_get_default_matsus, &
            spir_basis_get_u, &
            spir_basis_get_uhat, &
            spir_funcs_release, &
            spir_funcs_get_size, &
            spir_funcs_batch_eval, &
            spir_funcs_batch_eval_matsu, &
            spir_tau_sampling_new, &
            spir_matsu_sampling_new, &
            spir_sampling_release, &
            spir_sampling_get_npoints, &
            spir_sampling_get_taus, &
            spir_sampling_get_matsus, &
            spir_sampling_eval_dd, &
            spir_sampling_eval_dz, &
            spir_sampling_eval_zz, &
            spir_sampling_fit_dd, &
            spir_sampling_fit_zz, &
            spir_sampling_fit_zd


  !=========================================================================
  ! interfaces to the sparse-ir C API with ISO_C_BINDING
  !=========================================================================
  interface

    !-----------------------------------------------------------------
    ! logistic kernel and SVE (shared by the fermionic and bosonic bases)
    !-----------------------------------------------------------------
    ! create the logistic SVE kernel of range lambda = beta * omega_max
    function spir_logistic_kernel_new(lambda, status) BIND(C)
      import :: C_PTR, C_DOUBLE, C_INT
      implicit none
      real(C_DOUBLE), value       :: lambda
      integer(C_INT), intent(out) :: status
      type(C_PTR)                 :: spir_logistic_kernel_new
    end function spir_logistic_kernel_new

    ! release a kernel object created by spir_logistic_kernel_new
    subroutine spir_kernel_release(kernel) BIND(C)
      import :: C_PTR
      implicit none
      type(C_PTR), value :: kernel
    end subroutine spir_kernel_release

    ! compute the singular value expansion of a kernel down to accuracy epsilon
    function spir_sve_result_new(k, epsilon, lmax, n_gauss, twork, status) BIND(C)
      import :: C_PTR, C_DOUBLE, C_INT
      implicit none
      type(C_PTR), value           :: k
      real(C_DOUBLE), value        :: epsilon
      integer(C_INT), value        :: lmax, n_gauss, twork
      integer(C_INT), intent(out)  :: status
      type(C_PTR)                  :: spir_sve_result_new
    end function spir_sve_result_new

    ! release an SVE result object created by spir_sve_result_new
    subroutine spir_sve_result_release(sve) BIND(C)
      import :: C_PTR
      implicit none
      type(C_PTR), value :: sve
    end subroutine spir_sve_result_release

    !-----------------------------------------------------------------
    ! finite-temperature IR basis (fermionic or bosonic, from statistics)
    !-----------------------------------------------------------------
    ! build the fermionic or bosonic finite-temperature IR basis from a kernel and its SVE
    function spir_basis_new(statistics, beta, omega_max, epsilon, k, sve, max_size, status) BIND(C)
      import :: C_PTR, C_DOUBLE, C_INT
      implicit none
      integer(C_INT), value        :: statistics
      real(C_DOUBLE), value        :: beta, omega_max, epsilon
      type(C_PTR), value           :: k, sve
      integer(C_INT), value        :: max_size
      integer(C_INT), intent(out)  :: status
      type(C_PTR)                  :: spir_basis_new
    end function spir_basis_new

    ! release a basis object created by spir_basis_new
    subroutine spir_basis_release(basis) BIND(C)
      import :: C_PTR
      implicit none
      type(C_PTR), value :: basis
    end subroutine spir_basis_release

    ! get the number of IR basis functions L (rank retained after truncation)
    function spir_basis_get_size(b, bsize) BIND(C)
      import :: C_PTR, C_INT
      implicit none
      type(C_PTR), value           :: b
      integer(C_INT), intent(out)  :: bsize
      integer(C_INT)                :: spir_basis_get_size
    end function spir_basis_get_size

    ! get whether a basis is fermionic or bosonic (IR_STATISTICS_*)
    function spir_basis_get_stats(b, statistics) BIND(C)
      import :: C_PTR, C_INT
      implicit none
      type(C_PTR), value           :: b
      integer(C_INT), intent(out)  :: statistics
      integer(C_INT)                :: spir_basis_get_stats
    end function spir_basis_get_stats

    ! get the number of library-recommended sparse tau sampling points
    function spir_basis_get_n_default_taus(b, num_points) BIND(C)
      import :: C_PTR, C_INT
      implicit none
      type(C_PTR), value           :: b
      integer(C_INT), intent(out)  :: num_points
      integer(C_INT)                :: spir_basis_get_n_default_taus
    end function spir_basis_get_n_default_taus

    ! get the library-recommended sparse tau sampling points, in [0,beta]
    function spir_basis_get_default_taus(b, points) BIND(C)
      import :: C_PTR, C_INT, C_DOUBLE
      implicit none
      type(C_PTR), value :: b
      real(C_DOUBLE)      :: points(*)
      integer(C_INT)       :: spir_basis_get_default_taus
    end function spir_basis_get_default_taus

    ! get the number of library-recommended sparse Matsubara sampling points
    function spir_basis_get_n_default_matsus(b, positive_only, num_points) BIND(C)
      import :: C_PTR, C_INT, C_BOOL
      implicit none
      type(C_PTR), value           :: b
      logical(C_BOOL), value       :: positive_only
      integer(C_INT), intent(out)  :: num_points
      integer(C_INT)                :: spir_basis_get_n_default_matsus
    end function spir_basis_get_n_default_matsus

    ! get the library-recommended sparse Matsubara sampling points (integer indices n)
    function spir_basis_get_default_matsus(b, positive_only, points) BIND(C)
      import :: C_PTR, C_INT, C_BOOL, C_INT64_T
      implicit none
      type(C_PTR), value      :: b
      logical(C_BOOL), value  :: positive_only
      integer(C_INT64_T)      :: points(*)
      integer(C_INT)           :: spir_basis_get_default_matsus
    end function spir_basis_get_default_matsus

    ! get the imaginary-time basis functions u_l(tau) as a spir_funcs object
    function spir_basis_get_u(b, status) BIND(C)
      import :: C_PTR, C_INT
      implicit none
      type(C_PTR), value           :: b
      integer(C_INT), intent(out)  :: status
      type(C_PTR)                  :: spir_basis_get_u
    end function spir_basis_get_u

    ! get the Matsubara-frequency basis functions uhat_l(iw_n) as a spir_funcs object
    function spir_basis_get_uhat(b, status) BIND(C)
      import :: C_PTR, C_INT
      implicit none
      type(C_PTR), value           :: b
      integer(C_INT), intent(out)  :: status
      type(C_PTR)                  :: spir_basis_get_uhat
    end function spir_basis_get_uhat

    !-----------------------------------------------------------------
    ! basis functions (u: imaginary-time functions, uhat: their Matsubara transform)
    !-----------------------------------------------------------------
    ! release a funcs object created by spir_basis_get_u or spir_basis_get_uhat
    subroutine spir_funcs_release(funcs) BIND(C)
      import :: C_PTR
      implicit none
      type(C_PTR), value :: funcs
    end subroutine spir_funcs_release

    ! get the number of functions L held in a funcs object
    function spir_funcs_get_size(funcs, fsize) BIND(C)
      import :: C_PTR, C_INT
      implicit none
      type(C_PTR), value           :: funcs
      integer(C_INT), intent(out)  :: fsize
      integer(C_INT)                :: spir_funcs_get_size
    end function spir_funcs_get_size

    ! evaluate all u_l(x) (continuous functions, e.g. tau) at a batch of points x
    function spir_funcs_batch_eval(funcs, order, num_points, xs, out) BIND(C)
      import :: C_PTR, C_INT, C_DOUBLE
      implicit none
      type(C_PTR), value      :: funcs
      integer(C_INT), value   :: order, num_points
      real(C_DOUBLE)          :: xs(*)
      real(C_DOUBLE)          :: out(*)
      integer(C_INT)           :: spir_funcs_batch_eval
    end function spir_funcs_batch_eval

    ! evaluate all uhat_l(iw_n) (Matsubara functions) at a batch of integer indices n
    function spir_funcs_batch_eval_matsu(funcs, order, num_freqs, ns, out) BIND(C)
      import :: C_PTR, C_INT, C_INT64_T, C_DOUBLE_COMPLEX
      implicit none
      type(C_PTR), value         :: funcs
      integer(C_INT), value      :: order, num_freqs
      integer(C_INT64_T)         :: ns(*)
      complex(C_DOUBLE_COMPLEX)  :: out(*)
      integer(C_INT)              :: spir_funcs_batch_eval_matsu
    end function spir_funcs_batch_eval_matsu

    !-----------------------------------------------------------------
    ! sparse sampling (tau and Matsubara), created from the default,
    ! library-recommended sampling points of a basis
    !-----------------------------------------------------------------
    ! build a tau-domain sparse sampling object at the given tau points
    function spir_tau_sampling_new(b, num_points, points, status) BIND(C)
      import :: C_PTR, C_INT, C_DOUBLE
      implicit none
      type(C_PTR), value           :: b
      integer(C_INT), value        :: num_points
      real(C_DOUBLE)                :: points(*)
      integer(C_INT), intent(out)  :: status
      type(C_PTR)                   :: spir_tau_sampling_new
    end function spir_tau_sampling_new

    ! build a Matsubara-domain sparse sampling object at the given frequency indices
    function spir_matsu_sampling_new(b, positive_only, num_points, points, status) BIND(C)
      import :: C_PTR, C_INT, C_BOOL, C_INT64_T
      implicit none
      type(C_PTR), value           :: b
      logical(C_BOOL), value       :: positive_only
      integer(C_INT), value        :: num_points
      integer(C_INT64_T)           :: points(*)
      integer(C_INT), intent(out)  :: status
      type(C_PTR)                   :: spir_matsu_sampling_new
    end function spir_matsu_sampling_new

    ! release a sampling object created by spir_tau_sampling_new or spir_matsu_sampling_new
    subroutine spir_sampling_release(sampling) BIND(C)
      import :: C_PTR
      implicit none
      type(C_PTR), value :: sampling
    end subroutine spir_sampling_release

    ! get the number of sampling points held by a sampling object
    function spir_sampling_get_npoints(s, num_points) BIND(C)
      import :: C_PTR, C_INT
      implicit none
      type(C_PTR), value           :: s
      integer(C_INT), intent(out)  :: num_points
      integer(C_INT)                :: spir_sampling_get_npoints
    end function spir_sampling_get_npoints

    ! get the tau points of a tau-domain sampling object
    function spir_sampling_get_taus(s, points) BIND(C)
      import :: C_PTR, C_INT, C_DOUBLE
      implicit none
      type(C_PTR), value :: s
      real(C_DOUBLE)      :: points(*)
      integer(C_INT)       :: spir_sampling_get_taus
    end function spir_sampling_get_taus

    ! get the Matsubara frequency indices n of a Matsubara-domain sampling object
    function spir_sampling_get_matsus(s, points) BIND(C)
      import :: C_PTR, C_INT, C_INT64_T
      implicit none
      type(C_PTR), value  :: s
      integer(C_INT64_T)  :: points(*)
      integer(C_INT)       :: spir_sampling_get_matsus
    end function spir_sampling_get_matsus

    !-----------------------------------------------------------------
    ! evaluate: IR coefficients -> values at the sparse sampling points
    !-----------------------------------------------------------------
    ! evaluate: real IR coefficients -> real values at the sampling points (e.g. tau)
    function spir_sampling_eval_dd(s, backend, order, ndim, input_dims, target_dim, input, out) BIND(C)
      import :: C_PTR, C_INT, C_DOUBLE
      implicit none
      type(C_PTR), value      :: s, backend
      integer(C_INT), value   :: order, ndim, target_dim
      integer(C_INT)          :: input_dims(*)
      real(C_DOUBLE)          :: input(*)
      real(C_DOUBLE)          :: out(*)
      integer(C_INT)           :: spir_sampling_eval_dd
    end function spir_sampling_eval_dd

    ! evaluate: real IR coefficients -> complex values at the sampling points (e.g. Matsubara)
    function spir_sampling_eval_dz(s, backend, order, ndim, input_dims, target_dim, input, out) BIND(C)
      import :: C_PTR, C_INT, C_DOUBLE, C_DOUBLE_COMPLEX
      implicit none
      type(C_PTR), value          :: s, backend
      integer(C_INT), value       :: order, ndim, target_dim
      integer(C_INT)              :: input_dims(*)
      real(C_DOUBLE)              :: input(*)
      complex(C_DOUBLE_COMPLEX)   :: out(*)
      integer(C_INT)               :: spir_sampling_eval_dz
    end function spir_sampling_eval_dz

    ! evaluate: complex IR coefficients -> complex values at the sampling points
    function spir_sampling_eval_zz(s, backend, order, ndim, input_dims, target_dim, input, out) BIND(C)
      import :: C_PTR, C_INT, C_DOUBLE_COMPLEX
      implicit none
      type(C_PTR), value          :: s, backend
      integer(C_INT), value       :: order, ndim, target_dim
      integer(C_INT)              :: input_dims(*)
      complex(C_DOUBLE_COMPLEX)   :: input(*)
      complex(C_DOUBLE_COMPLEX)   :: out(*)
      integer(C_INT)               :: spir_sampling_eval_zz
    end function spir_sampling_eval_zz

    !-----------------------------------------------------------------
    ! fit: values at the sparse sampling points -> IR coefficients
    !-----------------------------------------------------------------
    ! fit: real values at the sampling points -> real IR coefficients
    function spir_sampling_fit_dd(s, backend, order, ndim, input_dims, target_dim, input, out) BIND(C)
      import :: C_PTR, C_INT, C_DOUBLE
      implicit none
      type(C_PTR), value      :: s, backend
      integer(C_INT), value   :: order, ndim, target_dim
      integer(C_INT)          :: input_dims(*)
      real(C_DOUBLE)          :: input(*)
      real(C_DOUBLE)          :: out(*)
      integer(C_INT)           :: spir_sampling_fit_dd
    end function spir_sampling_fit_dd

    ! fit: complex values at the sampling points -> complex IR coefficients
    function spir_sampling_fit_zz(s, backend, order, ndim, input_dims, target_dim, input, out) BIND(C)
      import :: C_PTR, C_INT, C_DOUBLE_COMPLEX
      implicit none
      type(C_PTR), value          :: s, backend
      integer(C_INT), value       :: order, ndim, target_dim
      integer(C_INT)              :: input_dims(*)
      complex(C_DOUBLE_COMPLEX)   :: input(*)
      complex(C_DOUBLE_COMPLEX)   :: out(*)
      integer(C_INT)               :: spir_sampling_fit_zz
    end function spir_sampling_fit_zz

    ! fit: complex values at the sampling points -> real IR coefficients (drops the imaginary part)
    function spir_sampling_fit_zd(s, backend, order, ndim, input_dims, target_dim, input, out) BIND(C)
      import :: C_PTR, C_INT, C_DOUBLE, C_DOUBLE_COMPLEX
      implicit none
      type(C_PTR), value          :: s, backend
      integer(C_INT), value       :: order, ndim, target_dim
      integer(C_INT)              :: input_dims(*)
      complex(C_DOUBLE_COMPLEX)   :: input(*)
      real(C_DOUBLE)              :: out(*)
      integer(C_INT)               :: spir_sampling_fit_zd
    end function spir_sampling_fit_zd

  end interface


contains


!=========================================================================
subroutine sparseir_check(status, calling_routine)
  integer(C_INT), intent(in)   :: status
  character(len=*), intent(in) :: calling_routine
  !=====

  if( status /= IR_COMPUTATION_SUCCESS ) then
    write(msg, '(3a,i0)') 'sparse-ir C API error in ', TRIM(calling_routine), ': status = ', status
    call die(msg)
  endif

end subroutine sparseir_check


end module m_sparse_ir_tools
!=========================================================================
