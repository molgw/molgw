!=========================================================================
! This file is part of MOLGW.
! Author: Fabien Bruneval
!
! This file contains
! a module with some SCALAPACK wrappers
! These wrappers are meant to be independant from the global variables
! defined in module m_mpi:
! All the required SCALAPACK proc grid information, block size are contained in a descriptor
!
! All the subroutine are meant to be valid with OR without SCALAPACK
! Do not forget the preprocessor flags!
!
!=========================================================================
#include "molgw.h"
module m_scalapack
  use m_definitions
  use m_warning, only: issue_warning, die, msg
  use m_mpi
  use m_linear_algebra
  use m_scalapack_interface
  use m_elpa
#if defined(HAVE_MPI)
  use mpi
#endif

  implicit none

  !
  ! SCALAPACK variables
  !
  ! Choose a rather large value of block size to avoid the scattering of the basis function shells across different processors
#if defined(HAVE_ELPA)
  ! ELPA doesn't like when block size is higher than matrix size
  integer, parameter :: SCALAPACK_BLOCKSIZE_MAX = 4
#else
  integer, parameter :: SCALAPACK_BLOCKSIZE_MAX = 64
#endif

  integer, parameter :: block_row = SCALAPACK_BLOCKSIZE_MAX
  integer, parameter :: block_col = SCALAPACK_BLOCKSIZE_MAX
  integer, parameter :: first_row = 0
  integer, parameter :: first_col = 0


  ! Indexes in the BLACS descriptor
  integer, parameter :: NDEL   = 9
  integer, parameter :: DTYPE_ = 1     ! Dense or Sparse (always dense here)
  integer, parameter :: CTXT_  = 2     ! Context
  integer, parameter :: M_     = 3     ! Number of rows
  integer, parameter :: N_     = 4     ! Number of cols
  integer, parameter :: MB_    = 5     ! Blocking factor for rows
  integer, parameter :: NB_    = 6     ! Blocking factor for cols
  integer, parameter :: RSRC_  = 7     ! First row
  integer, parameter :: CSRC_  = 8     ! First col
  integer, parameter :: LLD_   = 9     ! Number of rows in the local sub-matrix

  ! Specific values for the MPI / SCALAPACK transposition

  integer, protected :: nproc_sca = 1
  integer, protected :: iproc_sca = 0

  ! SCALAPACK grid for master only
  integer, protected :: cntxt_master

  ! SCALAPACK grid: auxiliary basis distribution in AO basis ( alpha beta | P ): 1 x auxil%nproc
  integer, protected :: cntxt_eri3_ao
  integer, protected :: nprow_eri3_ao
  integer, protected :: npcol_eri3_ao
  integer, protected :: iprow_eri3_ao
  integer, protected :: ipcol_eri3_ao
  integer, protected :: MB_eri3_ao = 1
  integer, protected :: NB_eri3_ao = 1

  ! SCALAPACK grid: auxiliary basis distribution in MO basis ( P | i j): auxil%nproc x 1
  integer, protected :: cntxt_eri3_mo
  integer, protected :: nprow_eri3_mo
  integer, protected :: npcol_eri3_mo
  integer, protected :: iprow_eri3_mo
  integer, protected :: ipcol_eri3_mo
  integer, protected :: MB_eri3_mo = 1
  integer, protected :: NB_eri3_mo = 1

  ! SCALAPACK grid for 3 center integrals
  integer, protected :: cntxt_3center
  integer, protected :: nprow_3center, npcol_3center, iprow_3center, ipcol_3center
  integer, protected :: MB_3center = block_row
  integer, protected :: NB_3center = block_col

  ! SCALAPACK grid: square distribution
  integer, protected :: cntxt_sd
  integer, protected :: nprow_sd
  integer, protected :: npcol_sd
  integer, protected :: iprow_sd
  integer, protected :: ipcol_sd

  ! SCALAPACK grid: row distribution
  integer, protected :: cntxt_rd
  integer, protected :: nprow_rd
  integer, protected :: npcol_rd
  integer, protected :: iprow_rd
  integer, protected :: ipcol_rd

  ! SCALAPACK grid: column distribution
  integer, protected :: cntxt_cd
  integer, protected :: nprow_cd
  integer, protected :: npcol_cd
  integer, protected :: iprow_cd
  integer, protected :: ipcol_cd

  ! Correspondence between SCALAPACK ham and MPI
  integer, allocatable, protected :: rank_sca_to_mpi(:, :)

  interface colindex_local_to_global
    module procedure colindex_local_to_global_distrib
    module procedure colindex_local_to_global_procindex
    module procedure colindex_local_to_global_descriptor
  end interface

  interface rowindex_local_to_global
    module procedure rowindex_local_to_global_distrib
    module procedure rowindex_local_to_global_procindex
    module procedure rowindex_local_to_global_descriptor
  end interface

  interface rowindex_global_to_local
    module procedure rowindex_global_to_local_distrib
    module procedure rowindex_global_to_local_descriptor
  end interface

  interface colindex_global_to_local
    module procedure colindex_global_to_local_distrib
    module procedure colindex_global_to_local_descriptor
  end interface

  interface diagonalize_sca
    module procedure diagonalize_inplace_sca_dp
    module procedure diagonalize_outofplace_sca_dp
    module procedure diagonalize_inplace_sca_cdp
  end interface

  interface diagonalize_scalapack
    module procedure diagonalize_scalapack_dp
    module procedure diagonalize_scalapack_cdp
  end interface

  interface create_distributed_copy
    module procedure create_distributed_copy_nospin_dp
    module procedure create_distributed_copy_spin_dp
    module procedure create_distributed_copy_nospin_cdp
  end interface create_distributed_copy

  interface gather_distributed_copy
    module procedure gather_distributed_copy_nospin_dp
    module procedure gather_distributed_copy_spin_dp
    module procedure gather_distributed_copy_nospin_cdp
  end interface gather_distributed_copy

  interface matmul_ab_scalapack
    module procedure matmul_ab_scalapack_dp
    module procedure matmul_ab_scalapack_cdp
  end interface matmul_ab_scalapack

  interface matmul_abc_scalapack
    module procedure matmul_abc_scalapack_dp
    module procedure matmul_abc_scalapack_cdp
  end interface matmul_abc_scalapack

  interface matmul_transaba_scalapack
    module procedure matmul_transaba_scalapack_dp
    module procedure matmul_transaba_scalapack_cdp
  end interface

#if defined(HAVE_SCALAPACK)
  interface
    integer function NUMROC(n, nb, iproc, isrcproc, nproc)
      integer, intent(in) :: n         ! global number of rows/cols
      integer, intent(in) :: nb        ! blocking factor (block size)
      integer, intent(in) :: iproc     ! process coordinate (owner)
      integer, intent(in) :: isrcproc  ! source process coordinate
      integer, intent(in) :: nproc     ! total number of processes
    end function NUMROC
    integer function INDXL2G(indxloc, nb, iproc, isrcproc, nproc)
      integer, intent(in) :: indxloc   ! local index
      integer, intent(in) :: nb        ! blocking factor
      integer, intent(in) :: iproc     ! process coordinate (owner)
      integer, intent(in) :: isrcproc  ! source process coordinate
      integer, intent(in) :: nproc     ! total number of processes
    end function INDXL2G
    integer function INDXG2L(indglob, nb, iproc, isrcproc, nproc)
      implicit none
      integer, intent(in) :: indglob   ! global index (1-based)
      integer, intent(in) :: nb        ! blocking factor
      integer, intent(in) :: iproc     ! local dummy (kept for API compatibility)
      integer, intent(in) :: isrcproc  ! source process coordinate
      integer, intent(in) :: nproc     ! total number of processes
    end function INDXG2L
    integer function INDXG2P(indxglob, nb, iproc, isrcproc, nproc)
      integer, intent(in) :: indxglob  ! global index
      integer, intent(in) :: nb        ! blocking factor
      integer, intent(in) :: iproc     ! (not used internally by indxg2p but part of interface)
      integer, intent(in) :: isrcproc  ! source process coordinate
      integer, intent(in) :: nproc     ! total number of processes
    end function INDXG2P
    double precision function PDLANGE(norm, m, n, a, ia, ja, desca, work)
      character, intent(in) :: norm
      integer, intent(in) :: m, n
      integer, intent(in) :: ia, ja
      integer, intent(in) :: desca(*)
      double precision, intent(in) :: a(*)
      double precision, intent(inout) :: work(*)
    end function PDLANGE
    double precision function PDLATRA(m, a, ia, ja, desca)
      integer, intent(in) :: m
      integer, intent(in) :: ia, ja
      integer, intent(in) :: desca(*)
      double precision, intent(in) :: a(*)
    end function PDLATRA
    double precision function PDLAMCH(ictxt, cmach)
      implicit none
      integer, intent(in) :: ictxt
      character, intent(in) :: cmach
    end function PDLAMCH
  end interface
#endif

contains


#if !defined(HAVE_SCALAPACK)
!=========================================================================
! Fake SCALAPACK subroutines to be able to run without SCALAPACK
!
!=========================================================================
function NUMROC(n_in, idum1, idum2, idum3, idum4)
  integer, intent(in) :: n_in
  integer, intent(in) :: idum1, idum2, idum3, idum4
  integer            :: NUMROC
  !=====

  NUMROC = n_in

end function NUMROC


!=========================================================================
function INDXL2G(indxloc, nb, iproc, isrcproc, nprocs )
  integer, intent(in)  :: indxloc, iproc, isrcproc, nb, nprocs
  integer             :: INDXL2G
  !=====

  !INDXL2G = nprocs * nb *( ( indxloc - 1 ) / nb ) + MOD( indxloc - 1 , nb ) &
  !           + MOD( nprocs + iproc - isrcproc , nprocs ) * nb + 1
  INDXL2G = indxloc

end function INDXL2G


!=========================================================================
subroutine DESCINIT(desc, mmat, nmat, idum3, idum4, idum5, idum6, cntxtdum, idum7, info)
  integer, intent(inout) :: desc(NDEL)
  integer, intent(in)    :: mmat, nmat, idum3, idum4, idum5, idum6, idum7
  integer, intent(in)    :: cntxtdum
  integer, intent(out)   :: info
  !=====

  desc(DTYPE_) = 1
  desc(CTXT_)  = cntxtdum
  desc(M_)     = mmat
  desc(N_)     = nmat
  desc(MB_)    = 1
  desc(NB_)    = 1
  desc(RSRC_)  = 0
  desc(CSRC_)  = 0
  desc(LLD_)   = idum7

  info = 0

end subroutine DESCINIT


!=========================================================================
function INDXG2L(iglobal, idum1, idum2, idum3, idum4)
  integer, intent(in)  :: iglobal
  integer, intent(in)  :: idum1, idum2, idum3, idum4
  integer             :: INDXG2L
  !=====

  INDXG2L = iglobal

end function INDXG2L


!=========================================================================
function INDXG2P(iglobal, idum1, idum2, idum3, idum4)
  integer, intent(in)  :: iglobal
  integer, intent(in)  :: idum1, idum2, idum3, idum4
  integer             :: INDXG2P
  !=====

  INDXG2P = 0

end function INDXG2P


!=========================================================================
subroutine BLACS_GRIDINFO(icntxt, nprow, npcol, iprow, ipcol)
  integer, intent(in)  :: icntxt
  integer, intent(out) :: nprow, npcol, iprow, ipcol
  !=====
  !=====
  nprow = 1
  npcol = 1
  iprow = 0
  ipcol = 0

end subroutine BLACS_GRIDINFO


#endif


!=========================================================================
!
!  This is a pure function copy of the regular BLACS INDXL2G function
!  INDXL2G computes the global index of a distributed matrix entry
!  pointed to by the local index INDXLOC of the process indicated by
!  IPROC.
!
!=========================================================================
pure function indxl2g_pure(indxloc, nb, iproc, isrcproc, nprocs ) RESULT(indxl2g)
  integer, intent(in)  :: indxloc, iproc, isrcproc, nb, nprocs
  integer             :: indxl2g
  !=====

  indxl2g = nprocs * nb *( ( indxloc - 1 ) / nb ) + MOD( indxloc - 1 , nb ) &
             + MOD( nprocs + iproc - isrcproc , nprocs ) * nb + 1

end function indxl2g_pure


!=========================================================================
! Create a distributed copy of a global matrix owned by each core
!
!=========================================================================
subroutine create_distributed_copy_nospin_dp(matrix_global, desc, matrix)
  integer, intent(in)   :: desc(NDEL)
  real(dp), intent(in)  :: matrix_global(:, :)
  real(dp), intent(out) :: matrix(:, :)
  !=====
  integer              :: mlocal, nlocal
  integer              :: ilocal, jlocal, iglobal, jglobal
  integer              :: nprow, npcol, iprow, ipcol
  !=====

  mlocal = SIZE( matrix , DIM=1 )
  nlocal = SIZE( matrix , DIM=2 )

  call BLACS_GRIDINFO(desc(CTXT_), nprow, npcol, iprow, ipcol)

  if( iprow < nprow .AND. ipcol < npcol ) then
    do jlocal=1, nlocal
      jglobal = colindex_local_to_global(desc, jlocal)
      do ilocal=1, mlocal
        iglobal = rowindex_local_to_global(desc, ilocal)
        matrix(ilocal, jlocal) = matrix_global(iglobal, jglobal)
      end do
    end do
  end if


end subroutine create_distributed_copy_nospin_dp


!=========================================================================
! Create a distributed copy of a global matrix owned by each core
! with spin
!=========================================================================
subroutine create_distributed_copy_spin_dp(matrix_global, desc, matrix)
  integer, intent(in)   :: desc(NDEL)
  real(dp), intent(in)  :: matrix_global(:, :, :)
  real(dp), intent(out) :: matrix(:, :, :)
  !=====
  integer              :: idim3, ndim3
  integer              :: mlocal, nlocal
  integer              :: ilocal, jlocal, iglobal, jglobal
  integer              :: nprow, npcol, iprow, ipcol
  !=====

  mlocal = SIZE( matrix , DIM=1 )
  nlocal = SIZE( matrix , DIM=2 )
  ndim3  = SIZE( matrix , DIM=3 )

  call BLACS_GRIDINFO(desc(CTXT_), nprow, npcol, iprow, ipcol)

  if( iprow < nprow .AND. ipcol < npcol ) then
    do idim3=1, ndim3
      do jlocal=1, nlocal
        jglobal = colindex_local_to_global(desc, jlocal)
        do ilocal=1, mlocal
          iglobal = rowindex_local_to_global(desc, ilocal)
          matrix(ilocal, jlocal, idim3) = matrix_global(iglobal, jglobal, idim3)
        end do
      end do
    end do
  end if


end subroutine create_distributed_copy_spin_dp


!=========================================================================
! Create a distributed copy of a global matrix owned by each core (complex)
!
!=========================================================================
subroutine create_distributed_copy_nospin_cdp(matrix_global, desc, matrix)
  integer, intent(in)      :: desc(NDEL)
  complex(dp), intent(in)  :: matrix_global(:, :)
  complex(dp), intent(out) :: matrix(:, :)
  !=====
  integer              :: mlocal, nlocal
  integer              :: ilocal, jlocal, iglobal, jglobal
  integer              :: nprow, npcol, iprow, ipcol
  !=====

  mlocal = SIZE( matrix , DIM=1 )
  nlocal = SIZE( matrix , DIM=2 )

  call BLACS_GRIDINFO(desc(CTXT_), nprow, npcol, iprow, ipcol)

  if( iprow < nprow .AND. ipcol < npcol ) then
    do jlocal=1, nlocal
      jglobal = colindex_local_to_global(desc, jlocal)
      do ilocal=1, mlocal
        iglobal = rowindex_local_to_global(desc, ilocal)
        matrix(ilocal, jlocal) = matrix_global(iglobal, jglobal)
      end do
    end do
  end if


end subroutine create_distributed_copy_nospin_cdp


!=========================================================================
! Gather a distributed matrix into a global matrix owned by each core
!
!=========================================================================
subroutine gather_distributed_copy_nospin_dp(desc, matrix, matrix_global)
  integer, intent(in)   :: desc(NDEL)
  real(dp), intent(in)  :: matrix(:, :)
  real(dp), intent(out) :: matrix_global(:, :)
  !=====
  integer              :: cntxt
  integer              :: mlocal, nlocal, mglobal, nglobal
  integer              :: ilocal, jlocal, iglobal, jglobal
  integer              :: rank_master, iprow, ipcol, nprow, npcol
  !=====

#if defined(HAVE_SCALAPACK)

  cntxt = desc(CTXT_)
  call BLACS_GRIDINFO( cntxt, nprow, npcol, iprow, ipcol )

  ! Find the master
  if( iprow == 0 .AND. ipcol == 0 ) then
    rank_master = world%rank
  else
    rank_master = -1
  end if
  call world%max(rank_master)

  if( iprow < nprow .AND. ipcol < npcol ) then

    mlocal  = SIZE( matrix , DIM=1 )
    nlocal  = SIZE( matrix , DIM=2 )
    mglobal = SIZE( matrix_global , DIM=1 )
    nglobal = SIZE( matrix_global , DIM=2 )

    matrix_global(:, :) = 0.0_dp
    do jlocal=1, nlocal
      jglobal = colindex_local_to_global(desc, jlocal)
      do ilocal=1, mlocal
        iglobal = rowindex_local_to_global(desc, ilocal)
        matrix_global(iglobal, jglobal) = matrix(ilocal, jlocal)
      end do
    end do

    ! Only the master proc (0, 0) gets the complete information
    call DGSUM2D(cntxt, 'A', ' ', mglobal, nglobal, matrix_global(1, 1), mglobal, 0, 0)

  end if

  call world%bcast(rank_master, matrix_global)

#else

  matrix_global(:, :) = matrix(:, :)

#endif

end subroutine gather_distributed_copy_nospin_dp


!=========================================================================
! Gather a distributed matrix into a global matrix owned by each core
!
!=========================================================================
subroutine gather_distributed_copy_spin_dp(desc, matrix, matrix_global)
  integer, intent(in)   :: desc(NDEL)
  real(dp), intent(in)  :: matrix(:, :, :)
  real(dp), intent(out) :: matrix_global(:, :, :)
  !=====
  integer              :: cntxt
  integer              :: idim3, ndim3
  integer              :: mlocal, nlocal, mglobal, nglobal
  integer              :: ilocal, jlocal, iglobal, jglobal
  integer              :: rank_master, iprow, ipcol, nprow, npcol
  !=====

#if defined(HAVE_SCALAPACK)

  cntxt = desc(CTXT_)
  call BLACS_GRIDINFO( cntxt, nprow, npcol, iprow, ipcol )

  ! Find the master
  if( iprow == 0 .AND. ipcol == 0 ) then
    rank_master = world%rank
  else
    rank_master = -1
  end if
  call world%max(rank_master)

  if( iprow < nprow .AND. ipcol < npcol ) then
    mlocal  = SIZE( matrix , DIM=1 )
    nlocal  = SIZE( matrix , DIM=2 )
    mglobal = SIZE( matrix_global , DIM=1 )
    nglobal = SIZE( matrix_global , DIM=2 )
    ndim3   = SIZE( matrix , DIM=3 )

    matrix_global(:, :, :) = 0.0_dp
    do idim3=1, ndim3
      do jlocal=1, nlocal
        jglobal = colindex_local_to_global(desc, jlocal)
        do ilocal=1, mlocal
          iglobal = rowindex_local_to_global(desc, ilocal)
          matrix_global(iglobal, jglobal, idim3) = matrix(ilocal, jlocal, idim3)
        end do
      end do

      ! Only the master proc (0, 0) gets the complete information
      call DGSUM2D(cntxt, 'A', ' ', mglobal, nglobal, matrix_global(1, 1, idim3), mglobal, 0, 0)
    end do

  end if
  call world%bcast(rank_master, matrix_global)

#else
  matrix_global(:, :, :) = matrix(:, :, :)
#endif

end subroutine gather_distributed_copy_spin_dp


!=========================================================================
! Gather a distributed matrix into a global matrix owned by each core (complex)
!
!=========================================================================
subroutine gather_distributed_copy_nospin_cdp(desc, matrix, matrix_global)
  integer, intent(in)                  :: desc(NDEL)
  complex(dp), allocatable, intent(in)  :: matrix(:, :)
  complex(dp), intent(out)             :: matrix_global(:, :)
  !=====
  integer              :: cntxt
  integer              :: mlocal, nlocal, mglobal, nglobal
  integer              :: ilocal, jlocal, iglobal, jglobal
  integer              :: rank_master, iprow, ipcol, nprow, npcol
  !=====

#if defined(HAVE_SCALAPACK)

  cntxt = desc(CTXT_)
  call BLACS_GRIDINFO( cntxt, nprow, npcol, iprow, ipcol )

  ! Find the master
  if( iprow == 0 .AND. ipcol == 0 ) then
    rank_master = world%rank
  else
    rank_master = -1
  end if
  call world%max(rank_master)

  if( iprow < nprow .AND. ipcol < npcol ) then
    mlocal  = SIZE( matrix , DIM=1 )
    nlocal  = SIZE( matrix , DIM=2 )
    mglobal = SIZE( matrix_global , DIM=1 )
    nglobal = SIZE( matrix_global , DIM=2 )

    matrix_global(:, :) = (0.0_dp, 0.0_dp)
    do jlocal=1, nlocal
      jglobal = colindex_local_to_global(desc, jlocal)
      do ilocal=1, mlocal
        iglobal = rowindex_local_to_global(desc, ilocal)
        matrix_global(iglobal, jglobal) = matrix(ilocal, jlocal)
      end do
    end do

    ! Only the master proc (0, 0) gets the complete information
    call ZGSUM2D(cntxt, 'A', ' ', mglobal, nglobal, matrix_global, mglobal, 0, 0)

  end if

  call world%bcast(rank_master, matrix_global)

#else

  matrix_global(:, :) = matrix(:, :)

#endif

end subroutine gather_distributed_copy_nospin_cdp


!=========================================================================
! Multiply on the left or on the right a distributed square matrix
! with a non-distributed diagonal
!=========================================================================
subroutine matmul_diag_sca(side, diag, desc, matrix)
  character(len=1), intent(in) :: side
  integer, intent(in)          :: desc(NDEL)
  real(dp), intent(in)         :: diag(:)
  real(dp), intent(inout)      :: matrix(:, :)
  !=====
  integer                     :: nglobal
  integer                     :: mlocal, nlocal
  integer                     :: iglobal, jglobal, ilocal, jlocal
  !=====

  nglobal = SIZE( diag(:) )
  mlocal  = SIZE( matrix , DIM=1 )
  nlocal  = SIZE( matrix , DIM=2 )


  select case(side)
  case('L')
#if !defined(HAVE_SCALAPACK)
    forall(iglobal=1:nglobal)
      matrix(iglobal, :) = matrix(iglobal, :) * diag(iglobal)
    end forall
#else
    ! Alternative coding
    !   do iglobal=1, nglobal
    !     call PDSCAL(nglobal, diag(iglobal), matrix, iglobal, 1, desc, nglobal)
    !   end do
    do ilocal=1, mlocal
      iglobal = rowindex_local_to_global(desc, ilocal)
      matrix(ilocal, :) = matrix(ilocal, :) * diag(iglobal)
    end do
#endif


  case('R')
#if !defined(HAVE_SCALAPACK)
    forall(jglobal=1:nglobal)
      matrix(:, jglobal) = matrix(:, jglobal) * diag(jglobal)
    end forall
#else
    ! Alternative coding
    !   do jglobal=1, nglobal
    !     call PDSCAL(nglobal, diag(jglobal), matrix, 1, jglobal, desc, 1)
    !   end do
    do jlocal=1, nlocal
      jglobal = colindex_local_to_global(desc, jlocal)
      matrix(:, jlocal) = matrix(:, jlocal) * diag(jglobal)
    end do
#endif


  case default
    if( side /= 'L' .AND. side /= 'R' ) then
      call die('matmul_diag_sca: argument side should be L or R')
    end if
  end select


end subroutine matmul_diag_sca


!=========================================================================
! Diagonalize a REAL SYMMETRIC distributed matrix to get eigenvalues only
!
!=========================================================================
subroutine diagonalize_eigval_sca(flavor, matrix, desc, eigval)
  character(len=1), intent(in) :: flavor
  integer, intent(in)     :: desc(NDEL)
  real(dp), intent(inout) :: matrix(:, :)
  real(dp), intent(out)   :: eigval(:)
  !=====
  integer              :: nglobal
  integer              :: desc_eigvec(NDEL)
  integer              :: mlocal, nlocal
  integer              :: lwork, info
  real(dp), allocatable :: work(:)
  real(dp), allocatable :: eigvec(:, :)
  integer              :: neigval, neigvec
  integer, allocatable  :: iwork(:)
  integer              :: liwork
  !=====

  nglobal = SIZE(eigval)

#if defined(HAVE_SCALAPACK)
  desc_eigvec = desc

  mlocal = SIZE( matrix , DIM=1 )
  nlocal = SIZE( matrix , DIM=2 )

  allocate(eigvec(1, 1))

  !
  ! First call to get the dimension of the array work
  lwork = -1
  allocate(work(1))
  call PDSYEV('N', 'L', nglobal, matrix, 1, 1, desc, eigval, eigvec, 1, 1, desc_eigvec, work, lwork, info)


  !
  ! Second call to actually perform the diago
  lwork = NINT(work(1))

  deallocate(work)
  allocate(work(lwork))
  call PDSYEV('N', 'L', nglobal, matrix, 1, 1, desc, eigval, eigvec, 1, 1, desc_eigvec, work, lwork, info)

  deallocate(work)


  deallocate(eigvec)

#else

  call diagonalize_wo_vectors(flavor, matrix, eigval)

#endif


end subroutine diagonalize_eigval_sca


!=========================================================================
! Diagonalize a REAL SYMMETRIC distributed matrix
!
!=========================================================================
subroutine diagonalize_inplace_sca_dp(flavor, matrix, desc, eigval, comm_grid)
  character(len=1), intent(in) :: flavor
  integer, intent(in)          :: desc(NDEL)
  real(dp), intent(inout)      :: matrix(:, :)
  real(dp), intent(out)        :: eigval(:)
  integer, intent(in), optional :: comm_grid  ! communicator of the ranks of the grid (default: world)
  !=====
  integer              :: desc_eigvec(NDEL)
  integer              :: mlocal, nlocal, nglobal
  integer              :: lwork, info
  integer              :: nprow, npcol, iprow, ipcol
  real(dp), allocatable :: work(:)
  real(dp), allocatable :: eigvec(:, :)
  integer, allocatable  :: iwork(:)
  integer              :: liwork
  integer              :: neigval, neigvec
  real(dp)             :: ABSTOL
  real(dp)             :: gap(nprow_sd*npcol_sd)
  integer              :: iclustr(2*nprow_sd*npcol_sd)
  integer, allocatable  :: ifail(:)
#if defined(HAVE_ELPA)
  type(elpa_hdl_t)     :: elpa_hdl
  integer              :: use_gpu, comm_elpa
  logical              :: use_two_stage
#endif
  !=====

  ! eigval may be longer than the matrix (e.g. nbf instead of nstate)
  nglobal = desc(M_)

#if defined(HAVE_SCALAPACK)

  call BLACS_GRIDINFO( desc(CTXT_), nprow, npcol, iprow, ipcol )

  ! Only call SCALAPACK when using more than 1 proc
  if( nprow * npcol > 1 ) then

    desc_eigvec = desc

    mlocal = SIZE( matrix , DIM=1 )
    nlocal = SIZE( matrix , DIM=2 )

    allocate(eigvec(mlocal, nlocal))

    ! ELPA-based flavors (see diagonalize_outofplace_sca_dp)
    if( INDEX('lLnNgGhH', flavor) > 0 ) then
#if defined(HAVE_ELPA)
      use_gpu = 0
      use_two_stage = .TRUE.
      if( INDEX('gGhH', flavor) > 0 ) use_gpu = 1
      if( INDEX('gGnN', flavor) > 0 ) use_two_stage = .FALSE.
      if( PRESENT(comm_grid) ) then
        comm_elpa = comm_grid
      else
        if( nprow * npcol /= world%nproc ) call die('diagonalize_inplace_sca_dp: ELPA on a sub-grid requires comm_grid')
        comm_elpa = world%comm
      end if

      call elpa_func_allocate(elpa_hdl, gpu=use_gpu, blacs_ctx=desc(CTXT_))
      call elpa_func_set_matrix(elpa_hdl, nglobal, desc(MB_), nglobal, mlocal, nlocal)
      call elpa_func_get_communicators(elpa_hdl, comm_elpa, iprow, ipcol)
      call elpa_func_solve_evp(elpa_hdl, matrix, eigvec, eigval(1:nglobal), nglobal, use_two_stage)
      call elpa_func_deallocate(elpa_hdl)
#else
      call die('diagonalize_inplace_sca_dp: you requested a diago flavor among {L, N, G, H}, ' // &
               'but MOLGW was not compiled with ELPA support.')
#endif
    else
      !
      ! First call to get the dimensions of the work arrays
      lwork = -1
      allocate(work(3))

      select case(flavor)
      case('r', 'R')
        liwork = -1
        allocate(iwork(1))
        call PDSYEVR('V', 'A', 'L', nglobal, matrix, 1, 1, desc, 0.0d0, 0.0d0, 0, 0, &
                    neigval, neigvec, eigval, eigvec, 1, 1, desc_eigvec, work, lwork, iwork, liwork, info)
      case('x', 'X')
        liwork = -1
        allocate(iwork(1))
        allocate(ifail(nglobal))
        ABSTOL = PDLAMCH(desc(CTXT_), 'U')
        call PDSYEVX('V', 'A', 'L', nglobal, matrix, 1, 1, desc, 0.0_dp, 0.0_dp, 0, 0, &
                    ABSTOL, neigval, neigvec, eigval, -1.0_dp,                 &
                    eigvec, 1, 1, desc_eigvec, work, lwork, iwork, liwork,        &
                    ifail, iclustr, gap, info)
      case default
        call PDSYEV('V', 'L', nglobal, matrix, 1, 1, desc, eigval, eigvec, 1, 1, desc_eigvec, work, lwork, info)
      end select

      !
      ! Second call to actually perform the diago
      lwork = NINT(work(1))
      deallocate(work)
      allocate(work(lwork))

      select case(flavor)
      case('r', 'R')
        liwork = iwork(1)
        deallocate(iwork)
        allocate(iwork(liwork))
        call PDSYEVR('V', 'A', 'L', nglobal, matrix, 1, 1, desc, 0.0d0, 0.0d0, 0, 0, &
                    neigval, neigvec, eigval, eigvec, 1, 1, desc_eigvec, work, lwork, iwork, liwork, info)
        deallocate(iwork)
      case('x', 'X')
        liwork = iwork(1)
        deallocate(iwork)
        allocate(iwork(liwork))
        call PDSYEVX('V', 'A', 'L', nglobal, matrix, 1, 1, desc, 0.0_dp, 0.0_dp, 0, 0, &
                    ABSTOL, neigval, neigvec, eigval, -1.0_dp,                 &
                    eigvec, 1, 1, desc_eigvec, work, lwork, iwork, liwork,        &
                    ifail, iclustr, gap, info)
        if( info /= 0 ) then
          write(msg, '(a,i8)') 'diagonalize_inplace_sca_dp: PDSYEVX returned info=', info
          call issue_warning(msg)
        end if
        deallocate(iwork, ifail)
      case default
        call PDSYEV('V', 'L', nglobal, matrix, 1, 1, desc, eigval, eigvec, 1, 1, desc_eigvec, work, lwork, info)
      end select
      deallocate(work)
    end if


    matrix(:, :) = eigvec(:, :)

    deallocate(eigvec)

  else
#endif

    call diagonalize(flavor, matrix, eigval)

#if defined(HAVE_SCALAPACK)
  end if
#endif


end subroutine diagonalize_inplace_sca_dp


!=========================================================================
! Diagonalize a COMPLEX HERMITIAN distributed matrix
!
!=========================================================================
subroutine diagonalize_inplace_sca_cdp(flavor, matrix, desc, eigval, comm_grid)
  character(len=1), intent(in) :: flavor
  integer, intent(in)          :: desc(NDEL)
  complex(dp), intent(inout)   :: matrix(:, :)
  real(dp), intent(out)        :: eigval(:)
  integer, intent(in), optional :: comm_grid  ! communicator of the ranks of the grid (default: world)
  !=====
  integer              :: nglobal
  integer              :: desc_eigvec(NDEL)
  integer              :: mlocal, nlocal
  integer              :: lwork, lrwork, liwork, info
  integer              :: nprow, npcol, iprow, ipcol
  integer              :: neigval, neigvec
  complex(dp), allocatable :: work(:)
  real(dp), allocatable    :: rwork(:)
  integer, allocatable     :: iwork(:)
  complex(dp), allocatable :: eigvec(:, :)
#if defined(HAVE_ELPA)
  type(elpa_hdl_t)     :: elpa_hdl
  integer              :: use_gpu, comm_elpa
  logical              :: use_two_stage
#endif
  !=====

  ! eigval may be longer than the matrix (e.g. nbf instead of nstate)
  nglobal = desc(M_)

#if defined(HAVE_SCALAPACK)
  call BLACS_GRIDINFO( desc(CTXT_), nprow, npcol, iprow, ipcol )

  ! Only call SCALAPACK when using more than 1 proc
  if( nprow * npcol > 1 ) then
    desc_eigvec = desc

    mlocal = SIZE( matrix , DIM=1 )
    nlocal = SIZE( matrix , DIM=2 )

    allocate(eigvec(mlocal, nlocal))

    ! ELPA-based flavors (see diagonalize_outofplace_sca_dp)
    if( INDEX('lLnNgGhH', flavor) > 0 ) then
#if defined(HAVE_ELPA)
      use_gpu = 0
      use_two_stage = .TRUE.
      if( INDEX('gGhH', flavor) > 0 ) use_gpu = 1
      if( INDEX('gGnN', flavor) > 0 ) use_two_stage = .FALSE.
      if( PRESENT(comm_grid) ) then
        comm_elpa = comm_grid
      else
        if( nprow * npcol /= world%nproc ) call die('diagonalize_inplace_sca_cdp: ELPA on a sub-grid requires comm_grid')
        comm_elpa = world%comm
      end if

      call elpa_func_allocate(elpa_hdl, gpu=use_gpu, blacs_ctx=desc(CTXT_))
      call elpa_func_set_matrix(elpa_hdl, nglobal, desc(MB_), nglobal, mlocal, nlocal)
      call elpa_func_get_communicators(elpa_hdl, comm_elpa, iprow, ipcol)
      call elpa_func_solve_evp(elpa_hdl, matrix, eigvec, eigval(1:nglobal), nglobal, use_two_stage)
      call elpa_func_deallocate(elpa_hdl)
#else
      call die('diagonalize_inplace_sca_cdp: you requested a diago flavor among {L, N, G, H}, ' // &
               'but MOLGW was not compiled with ELPA support.')
#endif
    else
      !
      ! First call to get the dimensions of the work arrays
      lwork  = -1
      lrwork = -1
      liwork = -1
      allocate(work(1), rwork(1), iwork(1))
      select case(flavor)
      case('r', 'R')
        call PZHEEVR('V', 'A', 'L', nglobal, matrix, 1, 1, desc, 0.0_dp, 0.0_dp, 0, 0, &
                     neigval, neigvec, eigval, eigvec, 1, 1, desc_eigvec, &
                     work, lwork, rwork, lrwork, iwork, liwork, info)
      case default
        call PZHEEV('V', 'L', nglobal, matrix, 1, 1, desc, eigval, eigvec, 1, 1, desc_eigvec, work, lwork, rwork, lrwork, info)
      end select

      !
      ! Second call to actually perform the diago
      lwork  = NINT(REAL(work(1), dp))
      lrwork = NINT(rwork(1))
      liwork = MAX(1, iwork(1))
      deallocate(work, rwork, iwork)
      allocate(work(lwork), rwork(lrwork), iwork(liwork))
      select case(flavor)
      case('r', 'R')
        call PZHEEVR('V', 'A', 'L', nglobal, matrix, 1, 1, desc, 0.0_dp, 0.0_dp, 0, 0, &
                     neigval, neigvec, eigval, eigvec, 1, 1, desc_eigvec, &
                     work, lwork, rwork, lrwork, iwork, liwork, info)
      case default
        call PZHEEV('V', 'L', nglobal, matrix, 1, 1, desc, eigval, eigvec, 1, 1, desc_eigvec, work, lwork, rwork, lrwork, info)
      end select
      deallocate(work, rwork, iwork)
    end if

    matrix(:, :) = eigvec(:, :)

    deallocate(eigvec)

  else
#endif

    call diagonalize(flavor, matrix, eigval)

#if defined(HAVE_SCALAPACK)
  end if
#endif


end subroutine diagonalize_inplace_sca_cdp


!=========================================================================
! Diagonalize a REAL SYMMETRIC distributed matrix
!
!=========================================================================
subroutine diagonalize_outofplace_sca_dp(flavor, matrix, desc, eigval, eigvec, desc_eigvec)
  character(len=1), intent(in) :: flavor
  integer, intent(in)          :: desc(NDEL)
  integer, intent(in)          :: desc_eigvec(NDEL)
  real(dp), intent(inout)      :: matrix(:, :)
  real(dp), intent(out)        :: eigval(:)
  real(dp), intent(out)        :: eigvec(:, :)
  !=====
  integer              :: nglobal
  integer              :: nprow, npcol, iprow, ipcol
  integer              :: lwork, info
  real(dp), allocatable :: work(:)
  integer, allocatable  :: iwork(:)
  integer              :: liwork
  integer              :: neigval, neigvec, m, n
  real(dp)             :: ABSTOL
  integer              :: iclustr(2 * nprow_sd * npcol_sd)
  real(dp)             :: gap(nprow_sd * npcol_sd)
  integer, allocatable  :: ifail(:)
  real(sp), allocatable :: work_sp(:)
  real(sp), allocatable :: matrix_sp(:, :)
  real(sp), allocatable :: eigvec_sp(:, :)
  real(sp), allocatable :: eigval_sp(:)
#if defined(HAVE_ELPA)
  type(elpa_hdl_t) :: elpa_hdl
  integer          :: use_gpu
  logical          :: use_two_stage
#endif
  !=====

  nglobal = desc(M_)

#if defined(HAVE_SCALAPACK)
  call BLACS_GRIDINFO( desc(CTXT_), nprow, npcol, iprow, ipcol )

  ! Only call SCALAPACK when using more than 1 proc
  if( nprow * npcol > 1 ) then

    select case(flavor)
    case('r', 'R')
      lwork = -1
      allocate(work(3))
      liwork = -1
      allocate(iwork(1))
      call PDSYEVR('V', 'A', 'L', nglobal, matrix, 1, 1, desc, 0.0d0, 0.0d0, 0, 0, &
                  neigval, neigvec, eigval, eigvec, 1, 1, desc_eigvec, work, lwork, iwork, liwork, info)

      lwork = NINT(work(1))
      deallocate(work)
      allocate(work(lwork))
      liwork = iwork(1)
      deallocate(iwork)
      allocate(iwork(liwork))
      call PDSYEVR('V', 'A', 'L', nglobal, matrix, 1, 1, desc, 0.0d0, 0.0d0, 0, 0, &
                  neigval, neigvec, eigval, eigvec, 1, 1, desc_eigvec, work, lwork, iwork, liwork, info)
      deallocate(iwork)
      deallocate(work)

    ! ELPA-based flavors:
    ! L: CPU with 2-stage solver
    ! N: CPU with 1-stage solver (testing purposes, slower than L)
    ! G: GPU with 1-stage solver
    ! H: GPU with 2-stage solver (testing purposes, slower than G)
    case('l', 'L', 'n', 'N', 'g', 'G', 'h', 'H')

#if defined(HAVE_ELPA)
      m = SIZE(matrix, DIM=1)
      n = SIZE(matrix, DIM=2)
      neigvec = nglobal  ! Full diago only
      use_gpu = 0
      use_two_stage = .TRUE.
      if( INDEX('gGhH', flavor) > 0 ) use_gpu = 1
      if( INDEX('gGnN', flavor) > 0 ) use_two_stage  = .FALSE.

      call elpa_func_allocate(elpa_hdl, gpu=use_gpu, blacs_ctx=desc(CTXT_))

      call elpa_func_set_matrix(elpa_hdl, nglobal, desc(MB_), neigvec, m, n)

      call elpa_func_get_communicators(elpa_hdl, world%comm, iprow_sd, ipcol_sd)

      call elpa_func_solve_evp(elpa_hdl, matrix, eigvec, eigval, nglobal, use_two_stage)

      call elpa_func_deallocate(elpa_hdl)
#else
      call die('diagonalize_outofplace_sca_dp: you requested a diago flavor among {L, N, G, H}, ' // &
               'but MOLGW was not compiled with ELPA support.')
#endif

    case('d', 'D')
      lwork = -1
      allocate(work(3))
      liwork = -1
      allocate(iwork(1))
      call PDSYEVD('V', 'L', nglobal, matrix, 1, 1, desc, eigval, eigvec, 1, 1, desc_eigvec, work, lwork, iwork, liwork, info)

      lwork = NINT(work(1))
      deallocate(work)
      allocate(work(lwork))
      liwork = iwork(1)
      deallocate(iwork)
      allocate(iwork(liwork))
      call PDSYEVD('V', 'L', nglobal, matrix, 1, 1, desc, eigval, eigvec, 1, 1, desc_eigvec, work, lwork, iwork, liwork, info)
      deallocate(iwork)
      if( info /= 0 ) then
        write(msg, '(a,i8,a)') 'diagonalize_outofplace_sca_dp: PDSYEVD returned info=', info, '. Use the diago flavor R'
        call die(msg)
      end if

    case('x', 'X')
      lwork = -1
      allocate(work(3))
      liwork = -1
      allocate(iwork(1), ifail(nglobal))
      ABSTOL = PDLAMCH(desc(CTXT_), 'U')
      call PDSYEVX('V', 'A', 'L', nglobal, matrix, 1, 1, desc, 0.0_dp, 0.0_dp, 0, 0, &
                  ABSTOL, neigval, neigvec, eigval, -1.0_dp,                 &
                  eigvec, 1, 1, desc_eigvec, work, lwork, iwork, liwork,        &
                  ifail, iclustr, gap, info)

      lwork = NINT(work(1))
      deallocate(work)
      allocate(work(lwork))
      liwork = iwork(1)
      deallocate(iwork)
      allocate(iwork(liwork))
      call PDSYEVX('V', 'A', 'L', nglobal, matrix, 1, 1, desc, 0.0_dp, 0.0_dp, 0, 0, &
                  ABSTOL, neigval, neigvec, eigval, -1.0_dp,                 &
                  eigvec, 1, 1, desc_eigvec, work, lwork, iwork, liwork,        &
                  ifail, iclustr, gap, info)
      if( info /= 0 ) then
        write(msg, '(a,i8)') 'diagonalize_outofplace_sca_dp: PDSYEVX returned info=', info
        call issue_warning(msg)
      end if
      deallocate(iwork, ifail)
      deallocate(work)

    case('s', 'S')
      call issue_warning('Experimental feature: Convert double to single precision for diagonalization ' // &
                         'to improve performance. May affect accuracy.')
      lwork = -1
      allocate(work_sp(3))
      allocate(eigval_sp(nglobal))
      allocate(matrix_sp(SIZE(matrix, DIM=1), SIZE(matrix, DIM=2)))
      allocate(eigvec_sp(SIZE(eigvec, DIM=1), SIZE(eigvec, DIM=2)))
      matrix_sp(:, :) = matrix(:, :)
      call PSSYEV('V', 'L', nglobal, matrix_sp, 1, 1, desc, eigval_sp, eigvec_sp, 1, 1, desc_eigvec, work_sp, lwork, info)

      lwork = NINT(work_sp(1))
      deallocate(work_sp)
      allocate(work_sp(lwork))
      call PSSYEV('V', 'L', nglobal, matrix_sp, 1, 1, desc, eigval_sp, eigvec_sp, 1, 1, desc_eigvec, work_sp, lwork, info)
      deallocate(work_sp)
      deallocate(matrix_sp)
      eigvec(:, :) = eigvec_sp(:, :)
      eigval(:)   = eigval_sp(:)
      deallocate(eigvec_sp, eigval_sp)

    case('e', 'E')
      call issue_warning('Experimental feature: Convert double to single precision for diagonalization ' // &
                         'to improve performance. May affect accuracy.')
      lwork = -1
      allocate(work_sp(3))
      liwork = -1
      allocate(iwork(1))
      allocate(eigval_sp(nglobal))
      allocate(matrix_sp(SIZE(matrix, DIM=1), SIZE(matrix, DIM=2)))
      allocate(eigvec_sp(SIZE(eigvec, DIM=1), SIZE(eigvec, DIM=2)))
      matrix_sp(:, :) = matrix(:, :)
      call PSSYEVD('V', 'L', nglobal, matrix_sp, 1, 1, desc, eigval_sp, eigvec_sp, 1, 1, desc_eigvec, &
                   work_sp, lwork, iwork, liwork, info)

      lwork = NINT(work_sp(1))
      deallocate(work_sp)
      allocate(work_sp(lwork))
      liwork = iwork(1)
      deallocate(iwork)
      allocate(iwork(liwork))
      call PSSYEVD('V', 'L', nglobal, matrix_sp, 1, 1, desc, eigval_sp, eigvec_sp, 1, 1, desc_eigvec, &
                   work_sp, lwork, iwork, liwork, info)
      deallocate(iwork)
      deallocate(work_sp)
      deallocate(matrix_sp)
      eigvec(:, :) = eigvec_sp(:, :)
      eigval(:)   = eigval_sp(:)
      deallocate(eigvec_sp, eigval_sp)

    case('f', 'F')
      call issue_warning('Experimental feature: Convert double to single precision for diagonalization ' // &
                         'to improve performance. May affect accuracy.')

      lwork = -1
      allocate(work_sp(3))
      liwork = -1
      allocate(iwork(1))
      allocate(eigval_sp(nglobal))
      allocate(matrix_sp(SIZE(matrix, DIM=1), SIZE(matrix, DIM=2)))
      allocate(eigvec_sp(SIZE(eigvec, DIM=1), SIZE(eigvec, DIM=2)))
      matrix_sp(:, :) = matrix(:, :)
      call PSSYEVR( 'V', 'A', 'L', nglobal, matrix_sp, 1, 1, desc, 0.0, 0.0, 0, 0, &
                   neigval, neigvec, eigval_sp, eigvec_sp, 1, 1, desc_eigvec, work_sp, lwork, iwork, liwork, info)

      lwork = NINT(work_sp(1))
      deallocate(work_sp)
      allocate(work_sp(lwork))
      liwork = iwork(1)
      deallocate(iwork)
      allocate(iwork(liwork))
      call PSSYEVR( 'V', 'A', 'L', nglobal, matrix_sp, 1, 1, desc, 0.0, 0.0, 0, 0, &
                   neigval, neigvec, eigval_sp, eigvec_sp, 1, 1, desc_eigvec, work_sp, lwork, iwork, liwork, info)

      deallocate(iwork)
      deallocate(work_sp)
      deallocate(matrix_sp)
      eigvec(:, :) = eigvec_sp(:, :)
      eigval(:)   = eigval_sp(:)
      deallocate(eigvec_sp, eigval_sp)


    case default
      lwork = -1
      allocate(work(3))
      call PDSYEV('V', 'L', nglobal, matrix, 1, 1, desc, eigval, eigvec, 1, 1, desc_eigvec, work, lwork, info)

      lwork = NINT(work(1))
      deallocate(work)
      allocate(work(lwork))
      call PDSYEV('V', 'L', nglobal, matrix, 1, 1, desc, eigval, eigvec, 1, 1, desc_eigvec, work, lwork, info)
      deallocate(work)

    end select




  else
#endif

    call diagonalize(flavor, matrix, eigval, eigvec)

#if defined(HAVE_SCALAPACK)
  end if
#endif

end subroutine diagonalize_outofplace_sca_dp


!=========================================================================
! Diagonalize a non-distributed matrix
!
!=========================================================================
subroutine diagonalize_scalapack_dp(flavor, scalapack_block_min, matrix_global, eigval)
  character(len=1), intent(in) :: flavor
  integer, intent(in)          :: scalapack_block_min
  real(dp), intent(inout)      :: matrix_global(:, :)
  real(dp), intent(out)        :: eigval(:)
  !=====
  integer :: nmat
  integer :: cntxt
  integer :: mlocal, nlocal
  integer :: nprow, npcol, iprow, ipcol
  integer :: info
  integer :: iglobal, jglobal, ilocal, jlocal
  integer :: descm(NDEL), descz(NDEL)
  real(dp), allocatable :: matrix(:, :)
  real(dp), allocatable :: eigvec(:, :)
  integer :: rank_master
  integer :: comm_grid
  logical :: use_elpa
  !=====

  nmat = SIZE(eigval)

#if defined(HAVE_SCALAPACK)
  call select_nprow_npcol(scalapack_block_min, nmat, nmat, nprow, npcol)

  if( nprow * npcol > 1 ) then

    call BLACS_GET( -1, 0, cntxt )
    call BLACS_GRIDINIT( cntxt, 'R', nprow, npcol )
    call BLACS_GRIDINFO( cntxt, nprow, npcol, iprow, ipcol )
    ! ranks outside the grid get the invalid context -1: they skip the grid operations in gather_distributed_copy
    descm(:)     = 0
    descm(CTXT_) = cntxt
    write(stdout, '(a, i4, a, i4)') ' Diagonalization using SCALAPACK with a grid', nprow, ' x ', npcol

    ! Find the master
    if( iprow == 0 .AND. ipcol == 0 ) then
      rank_master = world%rank
    else
      rank_master = -1
    end if
    call world%max(rank_master)

    ! ELPA needs a communicator restricted to the ranks of the grid (the split is collective over world)
    use_elpa = ( INDEX('lLnNgGhH', flavor) > 0 )
    comm_grid = world%comm
    if( use_elpa ) call split_world_communicator(MERGE(0, 1, iprow < nprow .AND. ipcol < npcol), comm_grid)

    !
    ! Participate to the diagonalization only if the CPU has been selected
    ! in the grid
    if( iprow < nprow .AND. ipcol < npcol ) then
      mlocal = NUMROC(nmat, block_row, iprow, first_row, nprow)
      nlocal = NUMROC(nmat, block_col, ipcol, first_col, npcol)

      allocate(matrix(mlocal, nlocal))

      call DESCINIT(descm, nmat, nmat, block_row, block_col, first_row, first_col, cntxt, MAX(1, mlocal), info)

      ! Set up the local copy of the matrix_global
      call create_distributed_copy(matrix_global, descm, matrix)

      call diagonalize_sca(flavor, matrix, descm, eigval, comm_grid)

    end if

    call gather_distributed_copy(descm, matrix, matrix_global)

    if( iprow < nprow .AND. ipcol < npcol ) then
      deallocate(matrix)
      call BLACS_GRIDEXIT( cntxt )
    end if
    if( use_elpa ) call free_communicator(comm_grid)

    ! Then the master proc (0, 0) broadcasts to all the others
    call world%bcast(rank_master, eigval)


  else ! Only one SCALAPACK proc
#endif

    call diagonalize(flavor, matrix_global, eigval)

#if defined(HAVE_SCALAPACK)
  end if
#endif


end subroutine diagonalize_scalapack_dp

!=========================================================================
! Diagonalize a non-distributed matrix
!
!=========================================================================
subroutine diagonalize_scalapack_cdp(flavor, scalapack_block_min, matrix_global, eigval)
  character(len=1), intent(in) :: flavor
  integer, intent(in)          :: scalapack_block_min
  complex(dp), intent(inout)   :: matrix_global(:, :)
  real(dp), intent(out)        :: eigval(:)
  !=====
  integer :: nmat
  integer :: cntxt
  integer :: mlocal, nlocal
  integer :: nprow, npcol, iprow, ipcol
  integer :: info
  integer :: iglobal, jglobal, ilocal, jlocal
  integer :: descm(NDEL), descz(NDEL)
  complex(dp), allocatable :: matrix(:, :)
  integer :: rank_master
  integer :: comm_grid
  logical :: use_elpa
  !=====

  nmat = SIZE(eigval)

#if defined(HAVE_SCALAPACK)
  call select_nprow_npcol(scalapack_block_min, nmat, nmat, nprow, npcol)

  if( nprow * npcol > 1 ) then

    call BLACS_GET( -1, 0, cntxt )
    call BLACS_GRIDINIT( cntxt, 'R', nprow, npcol )
    call BLACS_GRIDINFO( cntxt, nprow, npcol, iprow, ipcol )
    ! ranks outside the grid get the invalid context -1: they skip the grid operations in gather_distributed_copy
    descm(:)     = 0
    descm(CTXT_) = cntxt
    write(stdout, '(a, i4, a, i4)') ' Diagonalization using SCALAPACK with a grid', nprow, ' x ', npcol

    ! Find the master
    if( iprow == 0 .AND. ipcol == 0 ) then
      rank_master = world%rank
    else
      rank_master = -1
    end if
    call world%max(rank_master)

    ! ELPA needs a communicator restricted to the ranks of the grid (the split is collective over world)
    use_elpa = ( INDEX('lLnNgGhH', flavor) > 0 )
    comm_grid = world%comm
    if( use_elpa ) call split_world_communicator(MERGE(0, 1, iprow < nprow .AND. ipcol < npcol), comm_grid)

    !
    ! Participate to the diagonalization only if the CPU has been selected
    ! in the grid
    if( iprow < nprow .AND. ipcol < npcol ) then
      mlocal = NUMROC(nmat, block_row, iprow, first_row, nprow)
      nlocal = NUMROC(nmat, block_col, ipcol, first_col, npcol)

      allocate(matrix(mlocal, nlocal))

      call DESCINIT(descm, nmat, nmat, block_row, block_col, first_row, first_col, cntxt, MAX(1, mlocal), info)

      ! Set up the local copy of the matrix_global
      call create_distributed_copy(matrix_global, descm, matrix)

      call diagonalize_sca(flavor, matrix, descm, eigval, comm_grid)

    end if

    call gather_distributed_copy(descm, matrix, matrix_global)

    if( iprow < nprow .AND. ipcol < npcol ) then
      deallocate(matrix)
      call BLACS_GRIDEXIT( cntxt )
    end if
    if( use_elpa ) call free_communicator(comm_grid)

    ! Then the master proc (0, 0) broadcasts to all the others
    call world%bcast(rank_master, eigval)


  else ! Only one SCALAPACK proc
#endif

    call diagonalize(flavor, matrix_global, eigval)

#if defined(HAVE_SCALAPACK)
  end if
#endif


end subroutine diagonalize_scalapack_cdp


!=========================================================================
! Calculate C = A * B for non-distributed REAL matrices
!
!=========================================================================
subroutine matmul_ab_scalapack_dp(scalapack_block_min, a_matrix, b_matrix, c_matrix)
  integer, intent(in)     :: scalapack_block_min
  real(dp), intent(in)    :: a_matrix(:, :)
  real(dp), intent(in)    :: b_matrix(:, :)
  real(dp), intent(out)   :: c_matrix(:, :)
  !=====
  integer                :: mmat, nmat, kmat, lmat
  integer                :: kmat1, lmat1
  real(dp), allocatable   :: a_matrix_local(:, :)
  real(dp), allocatable   :: b_matrix_local(:, :)
  real(dp), allocatable   :: c_matrix_local(:, :)
  integer :: cntxt
  integer :: ma, na, mb, nb, mc, nc
  integer :: desca(NDEL), descb(NDEL), descc(NDEL)
  integer :: nprow, npcol, iprow, ipcol
  integer :: info
  !=====

  mmat  = SIZE( a_matrix , DIM=1)
  kmat1 = SIZE( a_matrix , DIM=2)
  kmat  = SIZE( b_matrix , DIM=1)
  lmat1 = SIZE( b_matrix , DIM=2)
  lmat  = SIZE( c_matrix , DIM=1)
  nmat  = SIZE( c_matrix , DIM=2)

  if( kmat1 /= kmat ) call die('Dimension error in matmul_ab_scalapack_dp')
  if( mmat  /= lmat ) call die('Dimension error in matmul_ab_scalapack_dp')
  if( lmat1 /= nmat ) call die('Dimension error in matmul_ab_scalapack_dp')


#if defined(HAVE_SCALAPACK)
  call select_nprow_npcol(scalapack_block_min, mmat, nmat, nprow, npcol)

  if( nprow /= 1 .OR. npcol /= 1 ) then

    call BLACS_GET( -1, 0, cntxt )
    call BLACS_GRIDINIT( cntxt, 'R', nprow, npcol )
    call BLACS_GRIDINFO( cntxt, nprow, npcol, iprow, ipcol )
    ! ranks outside the grid get the invalid context -1: they skip the grid operations in gather_distributed_copy
    descc(:)     = 0
    descc(CTXT_) = cntxt
    write(stdout, '(a, i4, a, i4)') ' Matrix product using SCALAPACK with a grid', nprow, ' x ', npcol

    !
    ! Participate to the calculation only if the CPU has been selected
    ! in the grid
    if( iprow < nprow .AND. ipcol < npcol ) then

      !
      ! Distribute A
      ma = NUMROC(mmat, block_row, iprow, first_row, nprow)
      na = NUMROC(kmat1, block_col, ipcol, first_col, npcol)
      allocate(a_matrix_local(ma, na))
      call DESCINIT(desca, mmat, kmat1, block_row, block_col, first_row, first_col, cntxt, MAX(1, ma), info)
      ! Set up the local copy of the global matrix A
      call create_distributed_copy(a_matrix, desca, a_matrix_local)
      !
      ! Distribute B
      mb = NUMROC(kmat, block_row, iprow, first_row, nprow)
      nb = NUMROC(lmat1, block_col, ipcol, first_col, npcol)
      allocate(b_matrix_local(mb, nb))
      call DESCINIT(descb, kmat, lmat1, block_row, block_col, first_row, first_col, cntxt, MAX(1, mb), info)
      ! Set up the local copy of the global matrix B
      call create_distributed_copy(b_matrix, descb, b_matrix_local)
      !
      ! Prepare C = A * B
      mc = NUMROC(mmat, block_row, iprow, first_row, nprow)
      nc = NUMROC(nmat, block_col, ipcol, first_col, npcol)
      allocate(c_matrix_local(mc, nc))
      call DESCINIT(descc, mmat, nmat, block_row, block_col, first_row, first_col, cntxt, MAX(1, mc), info)

      ! Calculate C = A * B
      call PDGEMM('N', 'N', mmat, nmat, kmat, 1.0_dp, a_matrix_local, 1, 1, desca,    &
                  b_matrix_local, 1, 1, descb, 0.0_dp, c_matrix_local, 1, 1, descc)

      deallocate(a_matrix_local, b_matrix_local)


    end if

    call gather_distributed_copy(descc, c_matrix_local, c_matrix)

    if( iprow < nprow .AND. ipcol < npcol ) then
      deallocate(c_matrix_local)
      call BLACS_GRIDEXIT( cntxt )
    end if


  else ! Only one SCALAPACK proc

    !   c_matrix(:, :) = MATMUL( a_matrix , b_matrix )
    call DGEMM('N', 'N', mmat, nmat, kmat, 1.0_dp, a_matrix, mmat, b_matrix, kmat, 0.0_dp, c_matrix, mmat)

  end if

#else

  ! c_matrix(:, :) = MATMUL( a_matrix , b_matrix )
  call DGEMM('N', 'N', mmat, nmat, kmat, 1.0_dp, a_matrix, mmat, b_matrix, kmat, 0.0_dp, c_matrix, mmat)



#endif


end subroutine matmul_ab_scalapack_dp


!=========================================================================
! Calculate C = A * B for non-distributed COMPLEX matrices
!
!=========================================================================
subroutine matmul_ab_scalapack_cdp(scalapack_block_min, a_matrix, b_matrix, c_matrix)
  integer, intent(in)      :: scalapack_block_min
  complex(dp), intent(in)  :: a_matrix(:, :)
  complex(dp), intent(in)  :: b_matrix(:, :)
  complex(dp), intent(out) :: c_matrix(:, :)
  !=====
  integer                   :: mmat, nmat, kmat, lmat
  integer                   :: kmat1, lmat1
  complex(dp), allocatable   :: a_matrix_local(:, :)
  complex(dp), allocatable   :: b_matrix_local(:, :)
  complex(dp), allocatable   :: c_matrix_local(:, :)
  integer :: cntxt
  integer :: ma, na, mb, nb, mc, nc
  integer :: desca(NDEL), descb(NDEL), descc(NDEL)
  integer :: nprow, npcol, iprow, ipcol
  integer :: info
  complex(dp), parameter :: ONE  = (1.0_dp, 0.0_dp)
  complex(dp), parameter :: ZERO = (0.0_dp, 0.0_dp)
  !=====

  mmat  = SIZE( a_matrix , DIM=1)
  kmat1 = SIZE( a_matrix , DIM=2)
  kmat  = SIZE( b_matrix , DIM=1)
  lmat1 = SIZE( b_matrix , DIM=2)
  lmat  = SIZE( c_matrix , DIM=1)
  nmat  = SIZE( c_matrix , DIM=2)

  if( kmat1 /= kmat ) call die('Dimension error in matmul_ab_scalapack_cdp')
  if( mmat  /= lmat ) call die('Dimension error in matmul_ab_scalapack_cdp')
  if( lmat1 /= nmat ) call die('Dimension error in matmul_ab_scalapack_cdp')


#if defined(HAVE_SCALAPACK)
  call select_nprow_npcol(scalapack_block_min, mmat, nmat, nprow, npcol)

  if( nprow /= 1 .OR. npcol /= 1 ) then

    call BLACS_GET( -1, 0, cntxt )
    call BLACS_GRIDINIT( cntxt, 'R', nprow, npcol )
    call BLACS_GRIDINFO( cntxt, nprow, npcol, iprow, ipcol )
    ! ranks outside the grid get the invalid context -1: they skip the grid operations in gather_distributed_copy
    descc(:)     = 0
    descc(CTXT_) = cntxt
    write(stdout, '(a, i4, a, i4)') ' Matrix product using SCALAPACK with a grid', nprow, ' x ', npcol

    !
    ! Participate to the calculation only if the CPU has been selected
    ! in the grid
    if( iprow < nprow .AND. ipcol < npcol ) then

      !
      ! Distribute A
      ma = NUMROC(mmat, block_row, iprow, first_row, nprow)
      na = NUMROC(kmat1, block_col, ipcol, first_col, npcol)
      allocate(a_matrix_local(ma, na))
      call DESCINIT(desca, mmat, kmat1, block_row, block_col, first_row, first_col, cntxt, MAX(1, ma), info)
      ! Set up the local copy of the global matrix A
      call create_distributed_copy(a_matrix, desca, a_matrix_local)
      !
      ! Distribute B
      mb = NUMROC(kmat, block_row, iprow, first_row, nprow)
      nb = NUMROC(lmat1, block_col, ipcol, first_col, npcol)
      allocate(b_matrix_local(mb, nb))
      call DESCINIT(descb, kmat, lmat1, block_row, block_col, first_row, first_col, cntxt, MAX(1, mb), info)
      ! Set up the local copy of the global matrix B
      call create_distributed_copy(b_matrix, descb, b_matrix_local)
      !
      ! Prepare C = A * B
      mc = NUMROC(mmat, block_row, iprow, first_row, nprow)
      nc = NUMROC(nmat, block_col, ipcol, first_col, npcol)
      allocate(c_matrix_local(mc, nc))
      call DESCINIT(descc, mmat, nmat, block_row, block_col, first_row, first_col, cntxt, MAX(1, mc), info)

      ! Calculate C = A * B
      call PZGEMM('N', 'N', mmat, nmat, kmat, ONE, a_matrix_local, 1, 1, desca,    &
                  b_matrix_local, 1, 1, descb, ZERO, c_matrix_local, 1, 1, descc)

      deallocate(a_matrix_local, b_matrix_local)


    end if

    call gather_distributed_copy(descc, c_matrix_local, c_matrix)

    if( iprow < nprow .AND. ipcol < npcol ) then
      deallocate(c_matrix_local)
      call BLACS_GRIDEXIT( cntxt )
    end if


  else ! Only one SCALAPACK proc

    !   c_matrix(:, :) = MATMUL( a_matrix , b_matrix )
    call ZGEMM('N', 'N', mmat, nmat, kmat, ONE, a_matrix, mmat, b_matrix, kmat, ZERO, c_matrix, mmat)

  end if

#else

  ! c_matrix(:, :) = MATMUL( a_matrix , b_matrix )
  call ZGEMM('N', 'N', mmat, nmat, kmat, ONE, a_matrix, mmat, b_matrix, kmat, ZERO, c_matrix, mmat)



#endif


end subroutine matmul_ab_scalapack_cdp


!=========================================================================
! Calculate D = A * B * C for non-distributed matrices
!
!=========================================================================
subroutine matmul_abc_scalapack_dp(scalapack_block_min, a_matrix, b_matrix, c_matrix, d_matrix)
  integer, intent(in)     :: scalapack_block_min
  real(dp), intent(in)    :: a_matrix(:, :)
  real(dp), intent(in)    :: b_matrix(:, :)
  real(dp), intent(in)    :: c_matrix(:, :)
  real(dp), intent(out)   :: d_matrix(:, :)
  !=====
  integer                :: mmat, nmat, kmat, lmat
  integer                :: mmat1, nmat1, kmat1, lmat1
  real(dp), allocatable   :: a_matrix_local(:, :)
  real(dp), allocatable   :: b_matrix_local(:, :)
  real(dp), allocatable   :: c_matrix_local(:, :)
  real(dp), allocatable   :: d_matrix_local(:, :)
  real(dp), allocatable   :: m_matrix_local(:, :)
  real(dp), allocatable   :: m_matrix(:, :)
  integer :: cntxt
  integer :: ma, na, mb, nb, mc, nc, md, nd, mm, nm
  integer :: desca(NDEL), descb(NDEL), descc(NDEL), descd(NDEL)
  integer :: descm(NDEL)
  integer :: nprow, npcol, iprow, ipcol
  integer :: info
  !=====

  mmat  = SIZE( a_matrix , DIM=1)
  kmat1 = SIZE( a_matrix , DIM=2)
  kmat  = SIZE( b_matrix , DIM=1)
  lmat1 = SIZE( b_matrix , DIM=2)
  lmat  = SIZE( c_matrix , DIM=1)
  nmat1 = SIZE( c_matrix , DIM=2)
  mmat1 = SIZE( d_matrix , DIM=1)
  nmat  = SIZE( d_matrix , DIM=2)

  if( mmat1 /= mmat ) call die('Dimension error in matmul_abc_scalapack_dp')
  if( nmat1 /= nmat ) call die('Dimension error in matmul_abc_scalapack_dp')
  if( kmat1 /= kmat ) call die('Dimension error in matmul_abc_scalapack_dp')
  if( lmat1 /= lmat ) call die('Dimension error in matmul_abc_scalapack_dp')


#if defined(HAVE_SCALAPACK)
  call select_nprow_npcol(scalapack_block_min, mmat, nmat, nprow, npcol)

  if( nprow /= 1 .OR. npcol /= 1 ) then

    call BLACS_GET( -1, 0, cntxt )
    call BLACS_GRIDINIT( cntxt, 'R', nprow, npcol )
    call BLACS_GRIDINFO( cntxt, nprow, npcol, iprow, ipcol )
    ! ranks outside the grid get the invalid context -1: they skip the grid operations in gather_distributed_copy
    descd(:)     = 0
    descd(CTXT_) = cntxt
    write(stdout, '(a, i4, a, i4)') ' Matrix product using SCALAPACK with a grid', nprow, ' x ', npcol


    !
    ! Participate to the diagonalization only if the CPU has been selected
    ! in the grid
    if( iprow < nprow .AND. ipcol < npcol ) then

      !
      ! Distribute A
      ma = NUMROC(mmat, block_row, iprow, first_row, nprow)
      na = NUMROC(kmat, block_col, ipcol, first_col, npcol)
      allocate(a_matrix_local(ma, na))
      call DESCINIT(desca, mmat, kmat, block_row, block_col, first_row, first_col, cntxt, MAX(1, ma), info)
      ! Set up the local copy of the global matrix A
      call create_distributed_copy(a_matrix, desca, a_matrix_local)
      !
      ! Distribute B
      mb = NUMROC(kmat, block_row, iprow, first_row, nprow)
      nb = NUMROC(lmat, block_col, ipcol, first_col, npcol)
      allocate(b_matrix_local(mb, nb))
      call DESCINIT(descb, kmat, lmat, block_row, block_col, first_row, first_col, cntxt, MAX(1, mb), info)
      ! Set up the local copy of the global matrix B
      call create_distributed_copy(b_matrix, descb, b_matrix_local)
      !
      ! Prepare M = A * B
      mm = NUMROC(mmat, block_row, iprow, first_row, nprow)
      nm = NUMROC(lmat, block_col, ipcol, first_col, npcol)
      allocate(m_matrix_local(mm, nm))
      call DESCINIT(descm, mmat, lmat, block_row, block_col, first_row, first_col, cntxt, MAX(1, mm), info)

      ! Calculate M = A * B
      call PDGEMM('N', 'N', mmat, lmat, kmat, 1.0_dp, a_matrix_local, 1, 1, desca,    &
                  b_matrix_local, 1, 1, descb, 0.0_dp, m_matrix_local, 1, 1, descm)

      deallocate(a_matrix_local, b_matrix_local)

      !
      ! Distribute C
      mc = NUMROC(lmat, block_row, iprow, first_row, nprow)
      nc = NUMROC(nmat, block_col, ipcol, first_col, npcol)
      allocate(c_matrix_local(mc, nc))
      call DESCINIT(descc, lmat, nmat, block_row, block_col, first_row, first_col, cntxt, MAX(1, mc), info)
      ! Set up the local copy of the global matrix C
      call create_distributed_copy(c_matrix, descc, c_matrix_local)

      !
      ! Prepare D = M * C
      md = NUMROC(mmat, block_row, iprow, first_row, nprow)
      nd = NUMROC(nmat, block_col, ipcol, first_col, npcol)
      allocate(d_matrix_local(md, nd))
      call DESCINIT(descd, mmat, nmat, block_row, block_col, first_row, first_col, cntxt, MAX(1, md), info)

      ! Calculate D = M * C
      call PDGEMM('N', 'N', mmat, nmat, lmat, 1.0_dp, m_matrix_local, 1, 1, descm,    &
                  c_matrix_local, 1, 1, descc, 0.0_dp, d_matrix_local, 1, 1, descd)

      deallocate(m_matrix_local, c_matrix_local)

    end if

    call gather_distributed_copy(descd, d_matrix_local, d_matrix)

    if( iprow < nprow .AND. ipcol < npcol ) then
      deallocate(d_matrix_local)
      call BLACS_GRIDEXIT( cntxt )
    end if


  else ! Only one SCALAPACK proc

    allocate(m_matrix(mmat, lmat))

    !   m_matrix(:, :) = MATMUL( a_matrix , b_matrix )
    !   d_matrix(:, :) = MATMUL( m_matrix , c_matrix )
    call DGEMM('N', 'N', mmat, lmat, kmat, 1.0_dp, a_matrix, mmat, b_matrix, kmat, 0.0_dp, m_matrix, mmat)
    call DGEMM('N', 'N', mmat, nmat, lmat, 1.0_dp, m_matrix, mmat, c_matrix, lmat, 0.0_dp, d_matrix, mmat)


    deallocate(m_matrix)

  end if

#else

  allocate(m_matrix(mmat, lmat))

  ! m_matrix(:, :) = MATMUL( a_matrix , b_matrix )
  ! d_matrix(:, :) = MATMUL( m_matrix , c_matrix )
  call DGEMM('N', 'N', mmat, lmat, kmat, 1.0_dp, a_matrix, mmat, b_matrix, kmat, 0.0_dp, m_matrix, mmat)
  call DGEMM('N', 'N', mmat, nmat, lmat, 1.0_dp, m_matrix, mmat, c_matrix, lmat, 0.0_dp, d_matrix, mmat)

  deallocate(m_matrix)


#endif


end subroutine matmul_abc_scalapack_dp


!=========================================================================
! Calculate D = A * B * C for non-distributed COMPLEX matrices
!
!=========================================================================
subroutine matmul_abc_scalapack_cdp(scalapack_block_min, a_matrix, b_matrix, c_matrix, d_matrix)
  integer, intent(in)      :: scalapack_block_min
  complex(dp), intent(in)  :: a_matrix(:, :)
  complex(dp), intent(in)  :: b_matrix(:, :)
  complex(dp), intent(in)  :: c_matrix(:, :)
  complex(dp), intent(out) :: d_matrix(:, :)
  !=====
  integer                 :: mmat, nmat, kmat, lmat
  integer                 :: mmat1, nmat1, kmat1, lmat1
  complex(dp), allocatable :: a_matrix_local(:, :)
  complex(dp), allocatable :: b_matrix_local(:, :)
  complex(dp), allocatable :: c_matrix_local(:, :)
  complex(dp), allocatable :: d_matrix_local(:, :)
  complex(dp), allocatable :: m_matrix_local(:, :)
  complex(dp), allocatable :: m_matrix(:, :)
  integer :: cntxt
  integer :: ma, na, mb, nb, mc, nc, md, nd, mm, nm
  integer :: desca(NDEL), descb(NDEL), descc(NDEL), descd(NDEL)
  integer :: descm(NDEL)
  integer :: nprow, npcol, iprow, ipcol
  integer :: info
  complex(dp), parameter :: ONE  = (1.0_dp, 0.0_dp)
  complex(dp), parameter :: ZERO = (0.0_dp, 0.0_dp)
  !=====

  mmat  = SIZE( a_matrix , DIM=1)
  kmat1 = SIZE( a_matrix , DIM=2)
  kmat  = SIZE( b_matrix , DIM=1)
  lmat1 = SIZE( b_matrix , DIM=2)
  lmat  = SIZE( c_matrix , DIM=1)
  nmat1 = SIZE( c_matrix , DIM=2)
  mmat1 = SIZE( d_matrix , DIM=1)
  nmat  = SIZE( d_matrix , DIM=2)

  if( mmat1 /= mmat ) call die('Dimension error in matmul_abc_scalapack_cdp')
  if( nmat1 /= nmat ) call die('Dimension error in matmul_abc_scalapack_cdp')
  if( kmat1 /= kmat ) call die('Dimension error in matmul_abc_scalapack_cdp')
  if( lmat1 /= lmat ) call die('Dimension error in matmul_abc_scalapack_cdp')


#if defined(HAVE_SCALAPACK)
  call select_nprow_npcol(scalapack_block_min, mmat, nmat, nprow, npcol)

  if( nprow /= 1 .OR. npcol /= 1 ) then

    call BLACS_GET( -1, 0, cntxt )
    call BLACS_GRIDINIT( cntxt, 'R', nprow, npcol )
    call BLACS_GRIDINFO( cntxt, nprow, npcol, iprow, ipcol )
    ! ranks outside the grid get the invalid context -1: they skip the grid operations in gather_distributed_copy
    descd(:)     = 0
    descd(CTXT_) = cntxt
    write(stdout, '(a, i4, a, i4)') ' Matrix product using SCALAPACK with a grid', nprow, ' x ', npcol


    !
    ! Participate to the diagonalization only if the CPU has been selected
    ! in the grid
    if( iprow < nprow .AND. ipcol < npcol ) then

      !
      ! Distribute A
      ma = NUMROC(mmat, block_row, iprow, first_row, nprow)
      na = NUMROC(kmat, block_col, ipcol, first_col, npcol)
      allocate(a_matrix_local(ma, na))
      call DESCINIT(desca, mmat, kmat, block_row, block_col, first_row, first_col, cntxt, MAX(1, ma), info)
      ! Set up the local copy of the global matrix A
      call create_distributed_copy(a_matrix, desca, a_matrix_local)
      !
      ! Distribute B
      mb = NUMROC(kmat, block_row, iprow, first_row, nprow)
      nb = NUMROC(lmat, block_col, ipcol, first_col, npcol)
      allocate(b_matrix_local(mb, nb))
      call DESCINIT(descb, kmat, lmat, block_row, block_col, first_row, first_col, cntxt, MAX(1, mb), info)
      ! Set up the local copy of the global matrix B
      call create_distributed_copy(b_matrix, descb, b_matrix_local)
      !
      ! Prepare M = A * B
      mm = NUMROC(mmat, block_row, iprow, first_row, nprow)
      nm = NUMROC(lmat, block_col, ipcol, first_col, npcol)
      allocate(m_matrix_local(mm, nm))
      call DESCINIT(descm, mmat, lmat, block_row, block_col, first_row, first_col, cntxt, MAX(1, mm), info)

      ! Calculate M = A * B
      call PZGEMM('N', 'N', mmat, lmat, kmat, ONE, a_matrix_local, 1, 1, desca,    &
                  b_matrix_local, 1, 1, descb, ZERO, m_matrix_local, 1, 1, descm)

      deallocate(a_matrix_local, b_matrix_local)

      !
      ! Distribute C
      mc = NUMROC(lmat, block_row, iprow, first_row, nprow)
      nc = NUMROC(nmat, block_col, ipcol, first_col, npcol)
      allocate(c_matrix_local(mc, nc))
      call DESCINIT(descc, lmat, nmat, block_row, block_col, first_row, first_col, cntxt, MAX(1, mc), info)
      ! Set up the local copy of the global matrix C
      call create_distributed_copy(c_matrix, descc, c_matrix_local)

      !
      ! Prepare D = M * C
      md = NUMROC(mmat, block_row, iprow, first_row, nprow)
      nd = NUMROC(nmat, block_col, ipcol, first_col, npcol)
      allocate(d_matrix_local(md, nd))
      call DESCINIT(descd, mmat, nmat, block_row, block_col, first_row, first_col, cntxt, MAX(1, md), info)

      ! Calculate D = M * C
      call PZGEMM('N', 'N', mmat, nmat, lmat, ONE, m_matrix_local, 1, 1, descm,    &
                  c_matrix_local, 1, 1, descc, ZERO, d_matrix_local, 1, 1, descd)

      deallocate(m_matrix_local, c_matrix_local)

    end if

    call gather_distributed_copy(descd, d_matrix_local, d_matrix)

    if( iprow < nprow .AND. ipcol < npcol ) then
      deallocate(d_matrix_local)
      call BLACS_GRIDEXIT( cntxt )
    end if


  else ! Only one SCALAPACK proc

    allocate(m_matrix(mmat, lmat))

    !   m_matrix(:, :) = MATMUL( a_matrix , b_matrix )
    !   d_matrix(:, :) = MATMUL( m_matrix , c_matrix )
    call ZGEMM('N', 'N', mmat, lmat, kmat, ONE, a_matrix, mmat, b_matrix, kmat, ZERO, m_matrix, mmat)
    call ZGEMM('N', 'N', mmat, nmat, lmat, ONE, m_matrix, mmat, c_matrix, lmat, ZERO, d_matrix, mmat)


    deallocate(m_matrix)

  end if

#else

  allocate(m_matrix(mmat, lmat))

  ! m_matrix(:, :) = MATMUL( a_matrix , b_matrix )
  ! d_matrix(:, :) = MATMUL( m_matrix , c_matrix )
  call ZGEMM('N', 'N', mmat, lmat, kmat, ONE, a_matrix, mmat, b_matrix, kmat, ZERO, m_matrix, mmat)
  call ZGEMM('N', 'N', mmat, nmat, lmat, ONE, m_matrix, mmat, c_matrix, lmat, ZERO, d_matrix, mmat)

  deallocate(m_matrix)


#endif


end subroutine matmul_abc_scalapack_cdp


!=========================================================================
! Calculate C = A^T * B * A for non-distributed REAL matrices
!
!=========================================================================
subroutine matmul_transaba_scalapack_dp(scalapack_block_min, a_matrix, b_matrix, c_matrix)
  integer, intent(in)     :: scalapack_block_min
  real(dp), intent(in)    :: a_matrix(:, :)
  real(dp), intent(in)    :: b_matrix(:, :)
  real(dp), intent(out)   :: c_matrix(:, :)
  !=====
  integer                :: mmat, kmat
  integer                :: mmat1, kmat1
  integer                :: mmat2, kmat2
  real(dp), allocatable   :: a_matrix_local(:, :)
  real(dp), allocatable   :: b_matrix_local(:, :)
  real(dp), allocatable   :: c_matrix_local(:, :)
  real(dp), allocatable   :: m_matrix_local(:, :)
  real(dp), allocatable   :: m_matrix(:, :)
  integer :: cntxt
  integer :: ma, na, mb, nb, mc, nc, mm, nm
  integer :: desca(NDEL), descb(NDEL), descc(NDEL)
  integer :: descm(NDEL)
  integer :: nprow, npcol, iprow, ipcol
  integer :: info
  !=====

  kmat  = SIZE( a_matrix , DIM=1)
  mmat  = SIZE( a_matrix , DIM=2)
  kmat1 = SIZE( b_matrix , DIM=1)
  kmat2 = SIZE( b_matrix , DIM=2)
  mmat1 = SIZE( c_matrix , DIM=1)
  mmat2 = SIZE( c_matrix , DIM=2)

  if( mmat1 /= mmat ) then
    write(msg, *) 'mmat1 /= mmat', mmat1, mmat
    call die('Dimension error in matmul_transaba_scalapack_dp'//msg)
  end if
  if( mmat2 /= mmat ) then
    write(msg, *) 'mmat2 /= mmat', mmat2, mmat
    call die('Dimension error in matmul_transaba_scalapack_dp'//msg)
  end if
  if( kmat1 /= kmat ) then
    write(msg, *) 'kmat1 /= kmat', kmat1, kmat
    call die('Dimension error in matmul_transaba_scalapack_dp'//msg)
  end if
  if( kmat2 /= kmat ) then
    write(msg, *) 'kmat2 /= kmat', kmat2, kmat
    call die('Dimension error in matmul_transaba_scalapack_dp'//msg)
  end if


#if defined(HAVE_SCALAPACK)
  call select_nprow_npcol(scalapack_block_min, mmat, mmat, nprow, npcol)

  if( nprow /= 1 .OR. npcol /= 1 ) then

    call BLACS_GET( -1, 0, cntxt )
    call BLACS_GRIDINIT( cntxt, 'R', nprow, npcol )
    call BLACS_GRIDINFO( cntxt, nprow, npcol, iprow, ipcol )
    ! ranks outside the grid get the invalid context -1: they skip the grid operations in gather_distributed_copy
    descc(:)     = 0
    descc(CTXT_) = cntxt
    write(stdout, '(a, i4, a, i4)') ' Matrix product using SCALAPACK with a grid', nprow, ' x ', npcol

    !
    ! Participate to the diagonalization only if the CPU has been selected
    ! in the grid
    if( iprow < nprow .AND. ipcol < npcol ) then

      !
      ! Distribute A
      ma = NUMROC(kmat, block_row, iprow, first_row, nprow)
      na = NUMROC(mmat, block_col, ipcol, first_col, npcol)
      allocate(a_matrix_local(ma, na))
      call DESCINIT(desca, kmat, mmat, block_row, block_col, first_row, first_col, cntxt, MAX(1, ma), info)
      ! Set up the local copy of the global matrix A
      call create_distributed_copy(a_matrix, desca, a_matrix_local)
      !
      ! Distribute B
      mb = NUMROC(kmat, block_row, iprow, first_row, nprow)
      nb = NUMROC(kmat, block_col, ipcol, first_col, npcol)
      allocate(b_matrix_local(mb, nb))
      call DESCINIT(descb, kmat, kmat, block_row, block_col, first_row, first_col, cntxt, MAX(1, mb), info)
      ! Set up the local copy of the global matrix B
      call create_distributed_copy(b_matrix, descb, b_matrix_local)
      !
      ! Prepare M = A^T * B
      mm = NUMROC(mmat, block_row, iprow, first_row, nprow)
      nm = NUMROC(kmat, block_col, ipcol, first_col, npcol)
      allocate(m_matrix_local(mm, nm))
      call DESCINIT(descm, mmat, kmat, block_row, block_col, first_row, first_col, cntxt, MAX(1, mm), info)

      ! Calculate M = A^T * B
      call PDGEMM('T', 'N', mmat, kmat, kmat, 1.0_dp, a_matrix_local, 1, 1, desca,    &
                  b_matrix_local, 1, 1, descb, 0.0_dp, m_matrix_local, 1, 1, descm)

      deallocate(b_matrix_local)

      !
      ! Prepare C = M * A
      mc = NUMROC(mmat, block_row, iprow, first_row, nprow)
      nc = NUMROC(mmat, block_col, ipcol, first_col, npcol)
      allocate(c_matrix_local(mc, nc))
      call DESCINIT(descc, mmat, mmat, block_row, block_col, first_row, first_col, cntxt, MAX(1, mc), info)

      ! Calculate C = M * A
      call PDGEMM('N', 'N', mmat, mmat, kmat, 1.0_dp, m_matrix_local, 1, 1, descm,    &
                  a_matrix_local, 1, 1, desca, 0.0_dp, c_matrix_local, 1, 1, descc)

      deallocate(m_matrix_local, a_matrix_local)

    end if

    call gather_distributed_copy(descc, c_matrix_local, c_matrix)

    if( iprow < nprow .AND. ipcol < npcol ) then
      deallocate(c_matrix_local)
      call BLACS_GRIDEXIT( cntxt )
    end if


  else ! Only one SCALAPACK proc

    allocate(m_matrix(mmat, kmat))

    !   m_matrix(:, :) = MATMUL( TRANSPOSE(a_matrix) , b_matrix )
    !   c_matrix(:, :) = MATMUL( m_matrix , a_matrix )
    call DGEMM('T', 'N', mmat, kmat, kmat, 1.0_dp, a_matrix, kmat, b_matrix, kmat, 0.0_dp, m_matrix, mmat)
    call DGEMM('N', 'N', mmat, mmat, kmat, 1.0_dp, m_matrix, mmat, a_matrix, kmat, 0.0_dp, c_matrix, mmat)

    deallocate(m_matrix)

  end if

#else

  allocate(m_matrix(mmat, kmat))

  ! m_matrix(:, :) = MATMUL( TRANSPOSE(a_matrix) , b_matrix )
  ! c_matrix(:, :) = MATMUL( m_matrix , a_matrix )
  call DGEMM('T', 'N', mmat, kmat, kmat, 1.0_dp, a_matrix, kmat, b_matrix, kmat, 0.0_dp, m_matrix, mmat)
  call DGEMM('N', 'N', mmat, mmat, kmat, 1.0_dp, m_matrix, mmat, a_matrix, kmat, 0.0_dp, c_matrix, mmat)

  deallocate(m_matrix)


#endif


end subroutine matmul_transaba_scalapack_dp


!=========================================================================
! Calculate C = A^T * B * A for non-distributed REAL matrices
!
!=========================================================================
subroutine matmul_transaba_scalapack_cdp(scalapack_block_min, a_matrix, b_matrix, c_matrix)
  integer, intent(in)      :: scalapack_block_min
  complex(dp), intent(in)  :: a_matrix(:, :)
  complex(dp), intent(in)  :: b_matrix(:, :)
  complex(dp), intent(out) :: c_matrix(:, :)
  !=====
  complex(dp), parameter   :: ONE  = (1.0_dp, 0.0_dp)
  complex(dp), parameter   :: ZERO = (0.0_dp, 0.0_dp)
  integer                 :: mmat, kmat
  integer                 :: mmat1, kmat1
  integer                 :: mmat2, kmat2
  complex(dp), allocatable :: a_matrix_local(:, :)
  complex(dp), allocatable :: b_matrix_local(:, :)
  complex(dp), allocatable :: c_matrix_local(:, :)
  complex(dp), allocatable :: m_matrix_local(:, :)
  complex(dp), allocatable :: m_matrix(:, :)
  integer :: cntxt
  integer :: ma, na, mb, nb, mc, nc, mm, nm
  integer :: desca(NDEL), descb(NDEL), descc(NDEL)
  integer :: descm(NDEL)
  integer :: nprow, npcol, iprow, ipcol
  integer :: info
  !=====

  kmat  = SIZE( a_matrix , DIM=1)
  mmat  = SIZE( a_matrix , DIM=2)
  kmat1 = SIZE( b_matrix , DIM=1)
  kmat2 = SIZE( b_matrix , DIM=2)
  mmat1 = SIZE( c_matrix , DIM=1)
  mmat2 = SIZE( c_matrix , DIM=2)

  if( mmat1 /= mmat ) then
    write(msg, *) 'mmat1 /= mmat', mmat1, mmat
    call die('Dimension error in matmul_transaba_scalapack_cdp'//msg)
  end if
  if( mmat2 /= mmat ) then
    write(msg, *) 'mmat2 /= mmat', mmat2, mmat
    call die('Dimension error in matmul_transaba_scalapack_cdp'//msg)
  end if
  if( kmat1 /= kmat ) then
    write(msg, *) 'kmat1 /= kmat', kmat1, kmat
    call die('Dimension error in matmul_transaba_scalapack_cdp'//msg)
  end if
  if( kmat2 /= kmat ) then
    write(msg, *) 'kmat2 /= kmat', kmat2, kmat
    call die('Dimension error in matmul_transaba_scalapack_cdp'//msg)
  end if


#if defined(HAVE_SCALAPACK)
  call select_nprow_npcol(scalapack_block_min, mmat, mmat, nprow, npcol)

  if( nprow /= 1 .OR. npcol /= 1 ) then

    call BLACS_GET( -1, 0, cntxt )
    call BLACS_GRIDINIT( cntxt, 'R', nprow, npcol )
    call BLACS_GRIDINFO( cntxt, nprow, npcol, iprow, ipcol )
    ! ranks outside the grid get the invalid context -1: they skip the grid operations in gather_distributed_copy
    descc(:)     = 0
    descc(CTXT_) = cntxt
    write(stdout, '(a, i4, a, i4)') ' Matrix product using SCALAPACK with a grid', nprow, ' x ', npcol

    !
    ! Participate to the diagonalization only if the CPU has been selected
    ! in the grid
    if( iprow < nprow .AND. ipcol < npcol ) then

      !
      ! Distribute A
      ma = NUMROC(kmat, block_row, iprow, first_row, nprow)
      na = NUMROC(mmat, block_col, ipcol, first_col, npcol)
      allocate(a_matrix_local(ma, na))
      call DESCINIT(desca, kmat, mmat, block_row, block_col, first_row, first_col, cntxt, MAX(1, ma), info)
      ! Set up the local copy of the global matrix A
      call create_distributed_copy(a_matrix, desca, a_matrix_local)
      !
      ! Distribute B
      mb = NUMROC(kmat, block_row, iprow, first_row, nprow)
      nb = NUMROC(kmat, block_col, ipcol, first_col, npcol)
      allocate(b_matrix_local(mb, nb))
      call DESCINIT(descb, kmat, kmat, block_row, block_col, first_row, first_col, cntxt, MAX(1, mb), info)
      ! Set up the local copy of the global matrix B
      call create_distributed_copy(b_matrix, descb, b_matrix_local)
      !
      ! Prepare M = A^T * B
      mm = NUMROC(mmat, block_row, iprow, first_row, nprow)
      nm = NUMROC(kmat, block_col, ipcol, first_col, npcol)
      allocate(m_matrix_local(mm, nm))
      call DESCINIT(descm, mmat, kmat, block_row, block_col, first_row, first_col, cntxt, MAX(1, mm), info)

      ! Calculate M = A^T * B
      call PZGEMM('T', 'N', mmat, kmat, kmat, ONE, a_matrix_local, 1, 1, desca,    &
                  b_matrix_local, 1, 1, descb, ZERO, m_matrix_local, 1, 1, descm)

      deallocate(b_matrix_local)

      !
      ! Prepare C = M * A
      mc = NUMROC(mmat, block_row, iprow, first_row, nprow)
      nc = NUMROC(mmat, block_col, ipcol, first_col, npcol)
      allocate(c_matrix_local(mc, nc))
      call DESCINIT(descc, mmat, mmat, block_row, block_col, first_row, first_col, cntxt, MAX(1, mc), info)

      ! Calculate C = M * A
      call PZGEMM('N', 'N', mmat, mmat, kmat, ONE, m_matrix_local, 1, 1, descm,    &
                  a_matrix_local, 1, 1, desca, ZERO, c_matrix_local, 1, 1, descc)

      deallocate(m_matrix_local, a_matrix_local)

    end if

    call gather_distributed_copy(descc, c_matrix_local, c_matrix)

    if( iprow < nprow .AND. ipcol < npcol ) then
      deallocate(c_matrix_local)
      call BLACS_GRIDEXIT( cntxt )
    end if


  else ! Only one SCALAPACK proc

    allocate(m_matrix(mmat, kmat))

    !   m_matrix(:, :) = MATMUL( TRANSPOSE(a_matrix) , b_matrix )
    !   c_matrix(:, :) = MATMUL( m_matrix , a_matrix )
    call ZGEMM('T', 'N', mmat, kmat, kmat, ONE, a_matrix, kmat, b_matrix, kmat, ZERO, m_matrix, mmat)
    call ZGEMM('N', 'N', mmat, mmat, kmat, ONE, m_matrix, mmat, a_matrix, kmat, ZERO, c_matrix, mmat)

    deallocate(m_matrix)

  end if

#else

  allocate(m_matrix(mmat, kmat))

  ! m_matrix(:, :) = MATMUL( TRANSPOSE(a_matrix) , b_matrix )
  ! c_matrix(:, :) = MATMUL( m_matrix , a_matrix )
  call ZGEMM('T', 'N', mmat, kmat, kmat, ONE, a_matrix, kmat, b_matrix, kmat, ZERO, m_matrix, mmat)
  call ZGEMM('N', 'N', mmat, mmat, kmat, ONE, m_matrix, mmat, a_matrix, kmat, ZERO, c_matrix, mmat)

  deallocate(m_matrix)


#endif


end subroutine matmul_transaba_scalapack_cdp


!=========================================================================
! Calculate Trace ( A^T * B ) for non-distributed matrices
!
!=========================================================================
subroutine trace_transab_scalapack(scalapack_block_min, a_matrix, b_matrix, ab_trace)
  integer, intent(in)     :: scalapack_block_min
  real(dp), intent(in)    :: a_matrix(:, :)
  real(dp), intent(in)    :: b_matrix(:, :)
  real(dp), intent(out)   :: ab_trace
  !=====
  integer                :: mmat1, kmat1
  integer                :: mmat2, kmat2
  real(dp), allocatable   :: a_matrix_local(:, :)
  real(dp), allocatable   :: b_matrix_local(:, :)
  real(dp), allocatable   :: m_matrix_local(:, :)
  real(dp), allocatable   :: m_matrix(:, :)
  integer :: cntxt
  integer :: ma, na, mb, nb, mm, nm
  integer :: desca(NDEL), descb(NDEL)
  integer :: descm(NDEL)
  integer :: nprow, npcol, iprow, ipcol
  integer :: info
  !=====

  kmat1 = SIZE( a_matrix , DIM=1)
  kmat2 = SIZE( a_matrix , DIM=2)
  mmat1 = SIZE( b_matrix , DIM=1)
  mmat2 = SIZE( b_matrix , DIM=2)

  if( mmat1 /= kmat1 ) then
    write(msg, *) 'kmat1 /= mmat1', kmat1, mmat1
    call die('Dimension error in trace_transab_scalapack'//msg)
  end if
  if( mmat2 /= kmat2 ) then
    write(msg, *) 'mmat2 /= kmat2', mmat2, kmat2
    call die('Dimension error in trace_transab_scalapack'//msg)
  end if

#if defined(HAVE_SCALAPACK)
  call select_nprow_npcol(scalapack_block_min, kmat1, kmat2, nprow, npcol)

  if( nprow /= 1 .OR. npcol /= 1 ) then

    call BLACS_GET( -1, 0, cntxt )
    call BLACS_GRIDINIT( cntxt, 'R', nprow, npcol )
    call BLACS_GRIDINFO( cntxt, nprow, npcol, iprow, ipcol )
    write(stdout, '(a, i4, a, i4)') ' Trace of matrix product using SCALAPACK with a grid', nprow, ' x ', npcol

    !
    ! Participate to the calculation only if the CPU has been selected
    ! in the grid
    if( iprow < nprow .AND. ipcol < npcol ) then

      !
      ! Distribute A
      ma = NUMROC(kmat1, block_row, iprow, first_row, nprow)
      na = NUMROC(kmat2, block_col, ipcol, first_col, npcol)
      allocate(a_matrix_local(ma, na))
      call DESCINIT(desca, kmat1, kmat2, block_row, block_col, first_row, first_col, cntxt, MAX(1, ma), info)
      ! Set up the local copy of the global matrix A
      call create_distributed_copy(a_matrix, desca, a_matrix_local)
      !
      ! Distribute B
      mb = NUMROC(mmat1, block_row, iprow, first_row, nprow)
      nb = NUMROC(mmat2, block_col, ipcol, first_col, npcol)
      allocate(b_matrix_local(mb, nb))
      call DESCINIT(descb, mmat1, mmat2, block_row, block_col, first_row, first_col, cntxt, MAX(1, mb), info)
      ! Set up the local copy of the global matrix B
      call create_distributed_copy(b_matrix, descb, b_matrix_local)
      !
      ! Prepare M = A^T * B
      mm = NUMROC(kmat2, block_row, iprow, first_row, nprow)
      nm = NUMROC(mmat2, block_col, ipcol, first_col, npcol)
      allocate(m_matrix_local(mm, nm))
      call DESCINIT(descm, kmat2, mmat2, block_row, block_col, first_row, first_col, cntxt, MAX(1, mm), info)

      ! Calculate M = A^T * B
      call PDGEMM('T', 'N', kmat2, mmat2, mmat1, 1.0_dp, a_matrix_local, 1, 1, desca,    &
                  b_matrix_local, 1, 1, descb, 0.0_dp, m_matrix_local, 1, 1, descm)

      deallocate(a_matrix_local)
      deallocate(b_matrix_local)

      ab_trace = PDLATRA(kmat2, m_matrix_local, 1, 1, descm) / REAL(nprow*npcol, dp)

      call BLACS_GRIDEXIT( cntxt )

    else
      ab_trace = 0.0_dp
    end if

    call world%sum(ab_trace)



  else ! Only one SCALAPACK proc

    allocate(m_matrix(kmat2, mmat2))

    m_matrix(:, :) = MATMUL( TRANSPOSE(a_matrix) , b_matrix )
    ab_trace = matrix_trace(m_matrix)

    ! FIXME the following coding
    !   call DGEMM('T', 'N', mmat, kmat, kmat, 1.0_dp, a_matrix, kmat, b_matrix, kmat, 0.0_dp, m_matrix, mmat)
    !   call DGEMM('N', 'N', mmat, mmat, kmat, 1.0_dp, m_matrix, mmat, a_matrix, kmat, 0.0_dp, c_matrix, mmat)

    deallocate(m_matrix)

  end if

#else

  allocate(m_matrix(kmat2, mmat2))

  m_matrix(:, :) = MATMUL( TRANSPOSE(a_matrix) , b_matrix )
  ab_trace = matrix_trace(m_matrix)

  ! call DGEMM('T', 'N', mmat, kmat, kmat, 1.0_dp, a_matrix, kmat, b_matrix, kmat, 0.0_dp, m_matrix, mmat)
  ! call DGEMM('N', 'N', mmat, mmat, kmat, 1.0_dp, m_matrix, mmat, a_matrix, kmat, 0.0_dp, c_matrix, mmat)

  deallocate(m_matrix)


#endif


end subroutine trace_transab_scalapack


!=========================================================================
! Calculate D = A * B * C for distributed matrices
!
!=========================================================================
subroutine matmul_abc_sca(desca, a_matrix_local, descb, b_matrix_local, descc, c_matrix_local, descd, d_matrix_local)
  integer , intent(in)  :: desca(NDEL), descb(NDEL), descc(NDEL), descd(NDEL)
  real(dp), intent(in)  :: a_matrix_local(:, :)
  real(dp), intent(in)  :: b_matrix_local(:, :)
  real(dp), intent(in)  :: c_matrix_local(:, :)
  real(dp), intent(out) :: d_matrix_local(:, :)
  !=====
  integer              :: mmat, nmat, kmat, lmat
  integer              :: mmat1, nmat1, kmat1, lmat1
  real(dp), allocatable :: m_matrix_local(:, :)
  real(dp), allocatable :: m_matrix(:, :)
  integer :: cntxt
  integer :: ma, na, mb, nb, mc, nc, md, nd, mm, nm
  integer :: descm(NDEL)
  integer :: nprow, npcol, iprow, ipcol
  integer :: info
  !=====

  mmat  = desca(M_)
  kmat1 = desca(N_)
  kmat  = descb(M_)
  lmat1 = descb(N_)
  lmat  = descc(M_)
  nmat1 = descc(N_)
  mmat1 = descd(M_)
  nmat  = descd(N_)

  if( mmat1 /= mmat ) call die('Dimension error in matmul_abc_scalapack')
  if( nmat1 /= nmat ) call die('Dimension error in matmul_abc_scalapack')
  if( kmat1 /= kmat ) call die('Dimension error in matmul_abc_scalapack')
  if( lmat1 /= lmat ) call die('Dimension error in matmul_abc_scalapack')


#if defined(HAVE_SCALAPACK)

  cntxt = desca(CTXT_)
  call BLACS_GRIDINFO( cntxt, nprow, npcol, iprow, ipcol )
  write(stdout, '(a, i4, a, i4)') ' Matrix product A * B * C using SCALAPACK with a grid', nprow, ' x ', npcol

  !
  ! Participate to the diagonalization only if the CPU has been selected
  ! in the grid
  if( iprow < nprow .AND. ipcol < npcol ) then

    !
    ! Prepare M = A * B
    mm = NUMROC(mmat, block_row, iprow, first_row, nprow)
    nm = NUMROC(lmat, block_col, ipcol, first_col, npcol)
    allocate(m_matrix_local(mm, nm))
    call DESCINIT(descm, mmat, lmat, block_row, block_col, first_row, first_col, cntxt, MAX(1, mm), info)

    ! Calculate M = A * B
    call PDGEMM('N', 'N', mmat, lmat, kmat, 1.0_dp, a_matrix_local, 1, 1, desca,    &
                b_matrix_local, 1, 1, descb, 0.0_dp, m_matrix_local, 1, 1, descm)

    ! Calculate D = M * C
    call PDGEMM('N', 'N', mmat, nmat, lmat, 1.0_dp, m_matrix_local, 1, 1, descm,    &
                c_matrix_local, 1, 1, descc, 0.0_dp, d_matrix_local, 1, 1, descd)

    deallocate(m_matrix_local)

  end if

#else
  d_matrix_local(:, :) = MATMUL( a_matrix_local(:, :) , MATMUL( b_matrix_local(:, :) , c_matrix_local(:, :) ) )
#endif


end subroutine matmul_abc_sca


!=========================================================================
! Calculate C = A^T * B * A for distributed matrices
!
!=========================================================================
subroutine matmul_transaba_sca(desca, a_matrix_local, descb, b_matrix_local, descc, c_matrix_local)
  integer, intent(in)     :: desca(NDEL), descb(NDEL), descc(NDEL)
  real(dp), intent(in)    :: a_matrix_local(:, :)
  real(dp), intent(in)    :: b_matrix_local(:, :)
  real(dp), intent(out)   :: c_matrix_local(:, :)
  !=====
  integer                :: mmat, kmat
  integer                :: mmat1, kmat1
  integer                :: mmat2, kmat2
  real(dp), allocatable   :: m_matrix_local(:, :)
  integer :: cntxt
  integer :: ma, na, mb, nb, mc, nc, mm, nm
  integer :: descm(NDEL)
  integer :: nprow, npcol, iprow, ipcol
  integer :: info
  !=====


  kmat  = desca(M_)
  mmat  = desca(N_)
  kmat1 = descb(M_)
  kmat2 = descb(N_)
  mmat1 = descc(M_)
  mmat2 = descc(N_)

  if( mmat1 /= mmat ) then
    write(msg, *) 'mmat1 /= mmat', mmat1, mmat
    call die('Dimension error in matmul_transaba_scalapack'//msg)
  end if
  if( mmat2 /= mmat ) then
    write(msg, *) 'mmat2 /= mmat', mmat2, mmat
    call die('Dimension error in matmul_transaba_scalapack'//msg)
  end if
  if( kmat1 /= kmat ) then
    write(msg, *) 'kmat1 /= kmat', kmat1, kmat
    call die('Dimension error in matmul_transaba_scalapack'//msg)
  end if
  if( kmat2 /= kmat ) then
    write(msg, *) 'kmat2 /= kmat', kmat2, kmat
    call die('Dimension error in matmul_transaba_scalapack'//msg)
  end if

#if defined(HAVE_SCALAPACK)
  cntxt = desca(CTXT_)
  call BLACS_GRIDINFO( cntxt, nprow, npcol, iprow, ipcol )
  write(stdout, '(a, i4, a, i4)') ' Matrix product A**T * B * A using SCALAPACK with a grid', nprow, ' x ', npcol

  !
  ! Participate to the diagonalization only if the CPU has been selected
  ! in the grid
  if( iprow < nprow .AND. ipcol < npcol ) then

    !
    ! Prepare M = A^T * B
    mm = NUMROC(mmat, block_row, iprow, first_row, nprow)
    nm = NUMROC(kmat, block_col, ipcol, first_col, npcol)
    allocate(m_matrix_local(mm, nm))
    call DESCINIT(descm, mmat, kmat, block_row, block_col, first_row, first_col, cntxt, MAX(1, mm), info)

    ! Calculate M = A^T * B
    call PDGEMM('T', 'N', mmat, kmat, kmat, 1.0_dp, a_matrix_local, 1, 1, desca,    &
                b_matrix_local, 1, 1, descb, 0.0_dp, m_matrix_local, 1, 1, descm)

    ! Calculate C = M * A
    call PDGEMM('N', 'N', mmat, mmat, kmat, 1.0_dp, m_matrix_local, 1, 1, descm,    &
                a_matrix_local, 1, 1, desca, 0.0_dp, c_matrix_local, 1, 1, descc)

    deallocate(m_matrix_local)

  end if

#else
  c_matrix_local(:, :) = MATMUL( TRANSPOSE(a_matrix_local) , MATMUL( b_matrix_local , a_matrix_local ) )
#endif


end subroutine matmul_transaba_sca


!=========================================================================
! Transform a lower or upper triangular matrix into the full representation
!
!=========================================================================
subroutine symmetrize_matrix_sca(uplo, nglobal, desc, matrix, desc_tmp, matrix_tmp)
  character(len=1), intent(in) :: uplo
  integer, intent(in)     :: nglobal
  integer, intent(in)     :: desc(NDEL), desc_tmp(NDEL)
  real(dp), intent(inout) :: matrix(:, :)
  real(dp), intent(inout) :: matrix_tmp(:, :)
  !=====
  integer                :: mlocal, nlocal
  integer                :: iglobal, jglobal, ilocal, jlocal
  !=====

#if !defined(HAVE_SCALAPACK)

  select case(uplo)
  case('L')
    do jglobal=1, nglobal
      do iglobal=jglobal+1, nglobal
        matrix(jglobal, iglobal) = matrix(iglobal, jglobal)
      end do
    end do

  case('U')
    do iglobal=1, nglobal
      do jglobal=iglobal+1, nglobal
        matrix(jglobal, iglobal) = matrix(iglobal, jglobal)
      end do
    end do

  case default
    if( uplo /= 'L' .AND. uplo /= 'U' ) then
      call die('symmetrize_matrix_sca: argument uplo should be L or U')
    end if
  end select

#else

  mlocal = SIZE( matrix , DIM=1 )
  nlocal = SIZE( matrix , DIM=2 )

  select case(uplo)
  case('L')
    ! Symmetrize M (lower triangular matrix)
    ! by adding M^T (upper triangular)
    ! be careful about the diagonal terms
    do jlocal=1, nlocal
      jglobal = colindex_local_to_global(desc, jlocal)
      do ilocal=1, mlocal
        iglobal = rowindex_local_to_global(desc, ilocal)

        ! Half the diagonal and erase the upper triangle
        if( iglobal == jglobal ) then
          matrix(ilocal, jlocal) = matrix(ilocal, jlocal) * 0.5_dp
        else if( iglobal < jglobal ) then
          matrix(ilocal, jlocal) = 0.0_dp
        end if

      end do
    end do

  case('U')
    ! Symmetrize M (upper triangular matrix)
    ! by adding M^T (lower triangular)
    ! be careful about the diagonal terms
    do jlocal=1, nlocal
      jglobal = colindex_local_to_global(desc, jlocal)
      do ilocal=1, mlocal
        iglobal = rowindex_local_to_global(desc, ilocal)

        ! Half the diagonal and erase the upper triangle
        if( iglobal == jglobal ) then
          matrix(ilocal, jlocal) = matrix(ilocal, jlocal) * 0.5_dp
        else if( iglobal > jglobal ) then
          matrix(ilocal, jlocal) = 0.0_dp
        end if

      end do
    end do

  case default
    if( uplo /= 'L' .AND. uplo /= 'U' ) then
      call die('symmetrize_matrix_sca: argument uplo should be L or U')
    end if
  end select

  call PDLACPY('A', nglobal, nglobal, matrix, 1, 1, desc, matrix_tmp, 1, 1, desc_tmp)
  call PDGEADD('T', nglobal, nglobal, 1.d0, matrix_tmp, 1, 1, desc, 1.d0, matrix, 1, 1, desc)

#endif


end subroutine symmetrize_matrix_sca


!=========================================================================
subroutine invert_sca(desc, matrix, matrix_inv)

  integer, intent(in)   :: desc(NDEL)
  real(dp), intent(in)  :: matrix(:, :)
  real(dp), intent(out) :: matrix_inv(:, :)
  !=====
  real(dp), allocatable :: work(:)
  integer , allocatable :: iwork(:)
  integer , allocatable :: ipiv(:)
  integer  :: cntxt
  integer  :: nprow, npcol, iprow, ipcol
  integer  :: mlocal, nlocal
  integer  :: nmat
  integer  :: info
  integer  :: lwork, liwork
  !=====

#if defined(HAVE_SCALAPACK)
  cntxt = desc(CTXT_)
  call BLACS_GRIDINFO(cntxt, nprow, npcol, iprow, ipcol)

  if( nprow * npcol > 1 ) then

    if( iprow >= 0 ) then

      nmat = desc(M_)
      mlocal = SIZE( matrix , DIM=1 )
      nlocal = SIZE( matrix , DIM=2 )
      matrix_inv(:, :) = matrix(:, :)

      allocate(ipiv(block_row+mlocal))

      call PDGETRF(nmat, nmat, matrix_inv, 1, 1, desc, ipiv, info)

      if(info/=0) call die('FAILURE in PDGETRF')

      ! Query
      allocate(work(1), iwork(1))
      lwork  = -1
      liwork = -1
      call PDGETRI(nmat, matrix_inv, 1, 1, desc, ipiv, work, lwork, iwork, liwork, info )
      if(info/=0) call die('FAILURE in PDGETRI')

      lwork  = NINT(work(1))
      liwork = iwork(1)
      deallocate(work, iwork)
      allocate(work(lwork), iwork(liwork))
      call PDGETRI(nmat, matrix_inv, 1, 1, desc, ipiv, work, lwork, iwork, liwork, info )
      if(info/=0) call die('FAILURE in PDGETRI')

      deallocate(ipiv)
      deallocate(work, iwork)

    end if

  else
    call invert(matrix, matrix_inv)
  end if

#else

  call invert(matrix, matrix_inv)

#endif

end subroutine invert_sca


!=========================================================================
subroutine invert_chol_sca(desc, matrix)

  integer, intent(in)     :: desc(NDEL)
  real(dp), intent(inout) :: matrix(:, :)
  !=====
  integer  :: cntxt
  integer  :: nprow, npcol, iprow, ipcol
  integer  :: nmat
  integer  :: info
  !=====

#if defined(HAVE_SCALAPACK)
  cntxt = desc(CTXT_)
  call BLACS_GRIDINFO(cntxt, nprow, npcol, iprow, ipcol)

  if( nprow * npcol > 1 ) then

    if( iprow < nprow .AND. ipcol < npcol ) then

      nmat = desc(M_)

      call PDPOTRF('L', nmat, matrix, 1, 1, desc, info)
      if( info /=0 ) call die('FAILURE in PDPOTRF')

      call PDPOTRI('L', nmat, matrix, 1, 1, desc, info)
      if( info /=0 ) call die('FAILURE in PDPOTRI')

    end if

  else
#endif

    nmat = SIZE(matrix, DIM=1)
    call DPOTRF('L', nmat, matrix, nmat, info)
    if( info /=0 ) call die('FAILURE in DPOTRF')
    call DPOTRI('L', nmat, matrix, nmat, info)
    if( info /=0 ) call die('FAILURE in DPOTRI')

#if defined(HAVE_SCALAPACK)
  end if
#endif

end subroutine invert_chol_sca


!=========================================================================
subroutine init_scalapack()

  !=====
  !=====

#if defined(HAVE_SCALAPACK)

  ! Get iproc_sca and nproc_sca
  call BLACS_PINFO( iproc_sca, nproc_sca )

  ! Set nprow, npcol

  ! Squared division of tasks
  nprow_sd = INT(SQRT(REAL(nproc_sca, dp)))
  npcol_sd = nproc_sca / nprow_sd
  do while( npcol_sd <= nproc_sca .AND. nprow_sd >= 1 )
    ! Found a correct distribution
    if( nprow_sd * npcol_sd == nproc_sca ) exit
    npcol_sd = npcol_sd + 1
    nprow_sd = nproc_sca / npcol_sd
  end do

  if( npcol_sd / nprow_sd > 8 ) then
    call issue_warning('SCALAPACK distribution of processors is much rectangular. ' &
                      // 'This may affect the performance. Try to change the number of processors')
  end if

  call BLACS_GET( 0, 0, cntxt_sd )
  call BLACS_GRIDINIT( cntxt_sd, 'R', nprow_sd, npcol_sd )
  call BLACS_GRIDINFO( cntxt_sd, nprow_sd, npcol_sd, iprow_sd, ipcol_sd )

  ! Row-only division of tasks
  nprow_rd = nproc_sca
  npcol_rd = 1
  call BLACS_GET( -1, 0, cntxt_rd )
  call BLACS_GRIDINIT( cntxt_rd, 'R', nprow_rd, npcol_rd )
  call BLACS_GRIDINFO( cntxt_rd, nprow_rd, npcol_rd, iprow_rd, ipcol_rd )

  ! Column-only division of tasks
  nprow_cd = 1
  npcol_cd = nproc_sca
  call BLACS_GET( -1, 0, cntxt_cd )
  call BLACS_GRIDINIT( cntxt_cd, 'R', nprow_cd, npcol_cd )
  call BLACS_GRIDINFO( cntxt_cd, nprow_cd, npcol_cd, iprow_cd, ipcol_cd )

#else
  ! If SCALAPACK is not present, fill the variable with fake values
  nprow_sd = 1
  npcol_sd = 1
  iprow_sd = 0
  ipcol_sd = 0
  cntxt_3center = 1
  nprow_3center = 1
  npcol_3center = 1
  ipcol_3center = 0
  iprow_3center = 0
#endif

end subroutine init_scalapack


!=========================================================================
subroutine init_scalapack_other(nbf, eri3_nprow, eri3_npcol)

  integer, intent(in)  :: nbf
  integer, intent(in)  :: eri3_nprow, eri3_npcol
  !=====
  integer :: ier=0
  integer :: color
  integer             :: iproc_auxil
  integer, allocatable :: usermap(:)
  !=====

#if defined(HAVE_SCALAPACK)

  !
  ! Create the SCALAPACK context cntxt_eri3_ao and cntxt_eri3_mo
  ! that precisely matches the MPI_COMMUNICATOR auxil%comm
  !
  call BLACS_GET( -1, 0, cntxt_eri3_ao )
  call BLACS_GET( -1, 0, cntxt_eri3_mo )

  if( world%rank /= iproc_sca ) then
    call die('init_mpi_other_communicators: coding is valid only if SCALAPACK and MPI order the procs in the same manner')
  end if

  allocate(usermap(auxil%nproc))
  do iproc_auxil=0, auxil%nproc-1
    usermap(iproc_auxil+1) = iproc_auxil * poorman%nproc
  end do
  call BLACS_GRIDMAP(cntxt_eri3_ao, usermap, 1          , 1, auxil%nproc)
  call BLACS_GRIDMAP(cntxt_eri3_mo, usermap, auxil%nproc, auxil%nproc, 1)
  deallocate(usermap)

  ! Create a SCALAPACK context for the master only
  call BLACS_GET( -1, 0, cntxt_master)
  call BLACS_GRIDMAP(cntxt_master, [0], 1, 1, 1)

  call BLACS_GRIDINFO(cntxt_eri3_ao, nprow_eri3_ao, npcol_eri3_ao, iprow_eri3_ao, ipcol_eri3_ao)
  call poorman%max(nprow_eri3_ao)
  call poorman%max(npcol_eri3_ao)
  call poorman%max(iprow_eri3_ao)
  call poorman%max(ipcol_eri3_ao)

  call BLACS_GRIDINFO(cntxt_eri3_mo, nprow_eri3_mo, npcol_eri3_mo, iprow_eri3_mo, ipcol_eri3_mo)
  call poorman%max(nprow_eri3_mo)
  call poorman%max(npcol_eri3_mo)
  call poorman%max(iprow_eri3_mo)
  call poorman%max(ipcol_eri3_mo)

  ! 3center integrals distribution
  if( eri3_nprow * eri3_npcol == nproc_sca ) then
    nprow_3center = eri3_nprow
    npcol_3center = eri3_npcol
    call BLACS_GET( -1, 0, cntxt_3center )
    call BLACS_GRIDINIT( cntxt_3center, 'R', nprow_3center, npcol_3center )
    call BLACS_GRIDINFO( cntxt_3center, nprow_3center, npcol_3center, iprow_3center, ipcol_3center )
  else
    ! Else just copy the auxil distribution
    if( eri3_nprow * eri3_npcol /= 1 ) &
      call issue_warning('eri3 distribution was not consistent with the number of MPI tasks. MOLGW will override user selection')
    cntxt_3center = cntxt_eri3_ao
    nprow_3center = nprow_eri3_ao
    npcol_3center = npcol_eri3_ao
    iprow_3center = iprow_eri3_ao
    ipcol_3center = ipcol_eri3_ao
  end if

#else

  ! If SCALAPACK is not present, fill the variable with fake values
  cntxt_3center = 1
  nprow_3center = 1
  npcol_3center = 1
  ipcol_3center = 0
  iprow_3center = 0

  cntxt_eri3_ao = 1
  nprow_eri3_ao = 1
  npcol_eri3_ao = 1
  iprow_eri3_ao = 0
  ipcol_eri3_ao = 0

  cntxt_eri3_mo = 1
  nprow_eri3_mo = 1
  npcol_eri3_mo = 1
  iprow_eri3_mo = 0
  ipcol_eri3_mo = 0

#endif




end subroutine init_scalapack_other


!=========================================================================
function row_block_size(mglobal, iprow, nprow)

  integer, intent(in) :: mglobal, iprow, nprow
  integer            :: row_block_size
  !=====

#if defined(HAVE_SCALAPACK)
  row_block_size = NUMROC(mglobal, block_row, iprow, first_row, nprow)
#else
  row_block_size = mglobal
#endif

end function row_block_size


!=========================================================================
function col_block_size(nglobal, ipcol, npcol)

  integer, intent(in) :: nglobal, ipcol, npcol
  integer            :: col_block_size
  !=====

#if defined(HAVE_SCALAPACK)
  col_block_size = NUMROC(nglobal, block_col, ipcol, first_col, npcol)
#else
  col_block_size = nglobal
#endif

end function col_block_size


!=========================================================================
function rowindex_global_to_local_distrib(distribution, iglobal) result(ilocal)
  character(len=1), intent(in) :: distribution
  integer, intent(in)          :: iglobal
  integer                     :: ilocal
  !=====
  !=====
  !
  ! returns the local index if this is proc in charge
  ! else returns 0

#if defined(HAVE_SCALAPACK)
  select case(distribution)
  case('S')
    if( iprow_sd == INDXG2P(iglobal, block_row, 0, first_row, nprow_sd) ) then
      ilocal = INDXG2L(iglobal, block_row, 0, first_row, nprow_sd)
    else
      ilocal = 0
    end if
  case('R')
    if( iprow_rd == INDXG2P(iglobal, block_row, 0, first_row, nprow_rd) ) then
      ilocal = INDXG2L(iglobal, block_row, 0, first_row, nprow_rd)
    else
      ilocal = 0
    end if
  case('C')
    if( iprow_cd == INDXG2P(iglobal, block_row, 0, first_row, nprow_cd) ) then
      ilocal = INDXG2L(iglobal, block_row, 0, first_row, nprow_cd)
    else
      ilocal = 0
    end if
  case default
    write(stdout, *) 'SCALAPACK distribution type does not exist', distribution
    call die('BUG')
  end select
#else
  ilocal = iglobal
#endif

end function rowindex_global_to_local_distrib


!=========================================================================
function colindex_global_to_local_distrib(distribution, jglobal) result(jlocal)
  character(len=1), intent(in) :: distribution
  integer, intent(in)          :: jglobal
  integer                     :: jlocal
  !=====
  !=====
  !
  ! returns the local index if this is proc in charge
  ! else returns 0

#if defined(HAVE_SCALAPACK)
  select case(distribution)
  case('S')
    if( ipcol_sd == INDXG2P(jglobal, block_col, 0, first_col, npcol_sd) ) then
      jlocal = INDXG2L(jglobal, block_col, 0, first_col, npcol_sd)
    else
      jlocal = 0
    end if
  case('R')
    if( ipcol_rd == INDXG2P(jglobal, block_col, 0, first_col, npcol_rd) ) then
      jlocal = INDXG2L(jglobal, block_col, 0, first_col, npcol_rd)
    else
      jlocal = 0
    end if
  case('C')
    if( ipcol_cd == INDXG2P(jglobal, block_col, 0, first_col, npcol_cd) ) then
      jlocal = INDXG2L(jglobal, block_col, 0, first_col, npcol_cd)
    else
      jlocal = 0
    end if
  case default
    write(stdout, *) 'SCALAPACK distribution type does not exist', distribution
    call die('BUG')
  end select
#else
  jlocal = jglobal
#endif

end function colindex_global_to_local_distrib


!=========================================================================
function rowindex_local_to_global_distrib(distribution, ilocal) result(iglobal)
  character(len=1), intent(in) :: distribution
  integer, intent(in)          :: ilocal
  integer                     :: iglobal
  !=====
  !=====

#if defined(HAVE_SCALAPACK)
  select case(distribution)
  case('S')
    iglobal = INDXL2G(ilocal, block_row, iprow_sd, first_row, nprow_sd)
  case('R')
    iglobal = INDXL2G(ilocal, block_row, iprow_rd, first_row, nprow_rd)
  case('C')
    iglobal = INDXL2G(ilocal, block_row, iprow_cd, first_row, nprow_cd)
  case default
    write(stdout, *) 'SCALAPACK distribution type does not exist', distribution
    call die('BUG')
  end select
#else
  iglobal = ilocal
#endif

end function rowindex_local_to_global_distrib


!=========================================================================
function rowindex_local_to_global_procindex(iprow, nprow, ilocal) result(iglobal)
  integer, intent(in)          :: iprow, nprow, ilocal
  integer                     :: iglobal
  !=====
  !=====

#if defined(HAVE_SCALAPACK)
  iglobal = INDXL2G(ilocal, block_row, iprow, first_row, nprow)
#else
  iglobal = ilocal
#endif

end function rowindex_local_to_global_procindex


!=========================================================================
function rowindex_local_to_global_descriptor(desc, ilocal) result(iglobal)
  integer, intent(in)          :: desc(NDEL), ilocal
  integer                     :: iglobal
  !=====
#if defined(HAVE_SCALAPACK)
  integer          :: iprow, ipcol, nprow, npcol
#endif
  !=====

#if defined(HAVE_SCALAPACK)
  call BLACS_GRIDINFO(desc(CTXT_), nprow, npcol, iprow, ipcol)
  iglobal = INDXL2G(ilocal, desc(MB_), iprow, desc(RSRC_), nprow)
#else
  iglobal = ilocal
#endif

end function rowindex_local_to_global_descriptor


!=========================================================================
function rowindex_global_to_local_descriptor(desc, iglobal) result(ilocal)
  integer, intent(in)          :: desc(NDEL), iglobal
  integer                     :: ilocal
  !=====
#if defined(HAVE_SCALAPACK)
  integer          :: iprow, ipcol, nprow, npcol
#endif
  !=====

#if defined(HAVE_SCALAPACK)
  call BLACS_GRIDINFO(desc(CTXT_), nprow, npcol, iprow, ipcol)
  if( iprow == INDXG2P(iglobal, desc(MB_), 0, desc(RSRC_), nprow) ) then
    ilocal = INDXG2L(iglobal, desc(MB_), 0, desc(RSRC_), nprow)
  else
    ilocal = 0
  end if
#else
  ilocal = iglobal
#endif

end function rowindex_global_to_local_descriptor


!=========================================================================
function colindex_local_to_global_distrib(distribution, jlocal) result(jglobal)
  character(len=1), intent(in) :: distribution
  integer, intent(in)          :: jlocal
  integer                     :: jglobal
  !=====
  !=====

#if defined(HAVE_SCALAPACK)
  select case(distribution)
  case('S')
    jglobal = INDXL2G(jlocal, block_col, ipcol_sd, first_col, npcol_sd)
  case('R')
    jglobal = INDXL2G(jlocal, block_col, ipcol_rd, first_col, npcol_rd)
  case('C')
    jglobal = INDXL2G(jlocal, block_col, ipcol_cd, first_col, npcol_cd)
  case default
    write(stdout, *) 'SCALAPACK distribution type does not exist', distribution
    call die('BUG')
  end select
#else
  jglobal = jlocal
#endif

end function colindex_local_to_global_distrib


!=========================================================================
function colindex_local_to_global_procindex(ipcol, npcol, jlocal) result(jglobal)
  integer, intent(in)          :: ipcol, npcol, jlocal
  integer                     :: jglobal
  !=====
  !=====

#if defined(HAVE_SCALAPACK)
  jglobal = INDXL2G(jlocal, block_col, ipcol, first_col, npcol)
#else
  jglobal = jlocal
#endif

end function colindex_local_to_global_procindex


!=========================================================================
function colindex_local_to_global_descriptor(desc, jlocal) result(jglobal)
  integer, intent(in)          :: desc(NDEL), jlocal
  integer                     :: jglobal
  !=====
#if defined(HAVE_SCALAPACK)
  integer          :: iprow, ipcol, nprow, npcol
#endif
  !=====

#if defined(HAVE_SCALAPACK)
  call BLACS_GRIDINFO(desc(CTXT_), nprow, npcol, iprow, ipcol)
  jglobal = INDXL2G(jlocal, desc(NB_), ipcol, desc(CSRC_), npcol)
#else
  jglobal = jlocal
#endif

end function colindex_local_to_global_descriptor


!=========================================================================
function colindex_global_to_local_descriptor(desc, jglobal) result(jlocal)
  integer, intent(in)          :: desc(NDEL), jglobal
  integer                     :: jlocal
  !=====
#if defined(HAVE_SCALAPACK)
  integer          :: iprow, ipcol, nprow, npcol
#endif
  !=====

#if defined(HAVE_SCALAPACK)
  call BLACS_GRIDINFO(desc(CTXT_), nprow, npcol, iprow, ipcol)
  if( ipcol == INDXG2P(jglobal, desc(NB_), 0, desc(CSRC_), npcol) ) then
    jlocal = INDXG2L(jglobal, desc(NB_), 0, desc(CSRC_), npcol)
  else
    jlocal = 0
  end if
#else
  jlocal = jglobal
#endif

end function colindex_global_to_local_descriptor


!=========================================================================
subroutine set_auxil_block_size(block_size_max)
  integer, intent(in) :: block_size_max
  !=====
  !=====

  if( block_size_max < 1 ) then
    NB_eri3_ao = 1

  else
    NB_eri3_ao = 2**( FLOOR( LOG(REAL(block_size_max, dp)) / LOG( 2.0_dp ) ) )
    NB_eri3_ao = MIN(NB_eri3_ao, block_row)

  end if

  write(stdout, '(/1x, a, i4)') 'SCALAPACK block size for auxiliary basis: ', NB_eri3_ao
  MB_eri3_ao = NB_eri3_ao
  MB_eri3_mo = NB_eri3_ao
  NB_eri3_mo = NB_eri3_ao

  ! If not parallelization on rows (pair index), then enforce the same block size
  if( nprow_3center == nprow_eri3_ao ) then
    MB_3center = MB_eri3_ao
    NB_3center = NB_eri3_ao
  end if

end subroutine set_auxil_block_size


!=========================================================================
subroutine finish_scalapack()
  !=====

#if defined(HAVE_SCALAPACK)
  call BLACS_GRIDEXIT( cntxt_sd )
  call BLACS_GRIDEXIT( cntxt_cd )
  call BLACS_GRIDEXIT( cntxt_rd )
  call BLACS_GRIDEXIT( cntxt_3center )
  if( cntxt_eri3_ao >= 0 ) call BLACS_GRIDEXIT( cntxt_eri3_ao )
  if( cntxt_eri3_mo >= 0 ) call BLACS_GRIDEXIT( cntxt_eri3_mo )
  call BLACS_EXIT( 0 )
#endif

end subroutine finish_scalapack


!=========================================================================
subroutine diagonalize_davidson_sca(tolerance, desch, ham, neig, eigval, desc_vec, eigvec)

  real(dp), intent(in)  :: tolerance
  real(dp), intent(in)  :: ham(:, :)
  integer, intent(in)   :: desch(NDEL), desc_vec(NDEL)
  integer, intent(in)   :: neig
  real(dp), intent(out) :: eigval(:)
  real(dp), intent(out) :: eigvec(:, :)
  !=====
  integer              :: ncycle
  integer              :: mmat, imat
  integer              :: mm, mm_max
  integer              :: ieig, icycle
  real(dp), allocatable :: bb(:, :), atilde(:, :), ab(:, :), qq(:, :)
  real(dp), allocatable :: lambda(:), alphavec(:, :)
  real(dp)             :: residual_norm, norm2_i
  integer              :: desc_bb(NDEL)
  integer              :: mbb, nbb
  integer              :: desc_qq(NDEL)
  integer              :: mqq, nqq
  integer              :: desc_at(NDEL)
  integer              :: mat, nat
  integer              :: info
  integer              :: ilocal, jlocal, iglobal, jglobal
  real(dp), allocatable :: ham_diag(:)
  !=====

#if defined(HAVE_SCALAPACK)
  write(stdout, '(/, 1x, a, i5)') 'Davidson diago for eigenvector count: ', neig

  eigval(:) = 0.0_dp

  mmat = desch(M_)
  allocate(ham_diag(mmat))

  !
  ! Broadcast the diagonal of H to all procs
  ham_diag(:) = 0.0_dp
  do jlocal=1, SIZE(ham, DIM=2)
    jglobal = colindex_local_to_global(desch, jlocal)
    do ilocal=1, SIZE(ham, DIM=1)
      iglobal = rowindex_local_to_global(desch, ilocal)

      if( iglobal == jglobal ) ham_diag(iglobal) = ham(ilocal, jlocal)
    end do
  end do
  call world%sum(ham_diag)

  ncycle = 30
  mm     = neig
  mm_max = mm * ncycle
  if( mm_max > mmat ) then
    ncycle = mmat / neig
    mm_max = mm * ncycle
  end if

  mbb = NUMROC(mmat  , block_row, iprow_sd, first_row, nprow_sd)
  nbb = NUMROC(mm_max, block_col, ipcol_sd, first_col, npcol_sd)
  call DESCINIT(desc_bb, mmat, mm_max, block_row, block_col, first_row, first_col, cntxt_sd, MAX(1, mbb), info)

  allocate(bb(mbb, nbb))
  allocate(ab(mbb, nbb))

  mqq = NUMROC(mmat, block_row, iprow_sd, first_row, nprow_sd)
  nqq = NUMROC(neig, block_col, ipcol_sd, first_col, npcol_sd)
  call DESCINIT(desc_qq, mmat, neig, block_row, block_col, first_row, first_col, cntxt_sd, MAX(1, mqq), info)
  allocate(qq(mqq, nqq))



  !
  ! Initialize with stupid coefficients
  ! bb(:, 1:neig) = 0.01_dp
  ! forall(ieig=1:neig)
  !   bb(ieig, ieig) = 1.0_dp
  ! end forall
  bb(:, :) = 0.01_dp
  do jlocal=1, nbb
    jglobal = colindex_local_to_global(desc_bb, jlocal)
    do ilocal=1, mbb
      iglobal = rowindex_local_to_global(desc_bb, ilocal)
      bb(ilocal, jlocal) = MIN( EXP( -REAL(iglobal, dp) ) , 0.1_dp )
      if( iglobal == jglobal ) bb(ilocal, jlocal) = 1.0_dp
    end do
  end do
  call orthogonalize_sca(desc_bb, 1, neig, bb)


  ! ab(:, 1:neig) = MATMUL( ham(:, :) , bb(:, 1:neig) )
  call PDGEMM('N', 'N', mmat, neig, mmat, 1.0_dp, ham, 1, 1, desch, bb, 1, 1, desc_bb, 0.0_dp, ab, 1, 1, desc_bb)


  do icycle=1, ncycle

    mm = icycle * neig
    allocate(lambda(mm))

    mat = NUMROC(mm, block_row, iprow_sd, first_row, nprow_sd)
    nat = NUMROC(mm, block_col, ipcol_sd, first_col, npcol_sd)
    call DESCINIT(desc_at, mm, mm, block_row, block_col, first_row, first_col, cntxt_sd, MAX(1, mat), info)
    allocate(atilde(mat, nat), alphavec(mat, nat))

    !atilde(1:mm, 1:mm) = MATMUL( TRANSPOSE(bb(:, 1:mm)) , ab(:, 1:mm) )
    call PDGEMM('T', 'N', mm, mm, mmat, 1.0_dp, bb, 1, 1, desc_bb, ab, 1, 1, desc_bb, 0.0_dp, atilde, 1, 1, desc_at)


    call diagonalize_sca(' ', atilde, desc_at, lambda, alphavec, desc_at)

    deallocate(atilde)

    !write(stdout, *) 'icycle', icycle, lambda(1:mm)

    ! qq = bb * alphavec
    call PDGEMM('N', 'N', mmat, neig, mm, 1.0_dp, bb, 1, 1, desc_bb, alphavec, 1, 1, desc_at, 0.0_dp, qq, 1, 1, desc_qq)
    eigvec(:, :) = qq(:, :)
    eigval(1:neig) = lambda(1:neig)
    ! qq = qq * Lambda
    do ieig=1, neig
      call PDSCAL(mmat, lambda(ieig), qq, 1, ieig, desc_qq, 1)
    end do


    ! qq = ab * alphavec - lambda * bb * alphavec
    call PDGEMM('N', 'N', mmat, neig, mm, 1.0_dp, ab, 1, 1, desc_bb, alphavec, 1, 1, desc_at, -1.0_dp, qq, 1, 1, desc_qq)


    deallocate(alphavec)
    !   residual_norm = 0.0_dp
    !   do ieig=1, neig
    !
    !     qq(:, ieig) = MATMUL( ab(:, 1:mm) ,  alphavec(1:mm, ieig) ) &
    !                   - lambda(ieig) * MATMUL( bb(:, 1:mm) , alphavec(1:mm, ieig) )
    !
    !     residual_norm = MAX( residual_norm , NORM2(qq(:, ieig)) )
    !   end do

    residual_norm = 0.0_dp
    do ieig=1, neig
      norm2_i = 0.0_dp
      call PDNRM2(mmat, norm2_i, qq, 1, ieig, desc_qq, 1)
      residual_norm = MAX( residual_norm , norm2_i )
    end do
    call world%max(residual_norm)


    write(stdout, '(1x, a, i4, 1x, i4, 1x, es12.4, 1x, f18.8)') 'Cycle, Subspace dim, Max residual norm, Electronic energy: ', &
                                                      icycle, mm, residual_norm, lambda(1)

    !
    ! Convergence reached... or not
    if( icycle == ncycle .OR. residual_norm < tolerance ) then
      exit
    end if


    !
    ! New trial vectors
    !
    !   forall(imat=1:nmat, ieig=1:neig)
    !     bb(imat, mm+ieig) = qq(imat, ieig) / ( lambda(ieig) - ham(imat, imat) )
    !   end forall
    do jlocal=1, nqq
      jglobal = colindex_local_to_global(desc_qq, jlocal)
      do ilocal=1, mqq
        iglobal = rowindex_local_to_global(desc_qq, ilocal)
        qq(ilocal, jlocal) = qq(ilocal, jlocal) / ( lambda(jglobal) - ham_diag(iglobal) )
      end do
    end do


    call PDGEMR2D(mmat, neig, qq, 1, 1, desc_qq, bb, 1, mm+1, desc_bb, cntxt_sd)

    call orthogonalize_sca(desc_bb, mm+1, mm+neig, bb)

    !ab(:, mm+1:mm+neig) = MATMUL( ham(:, :) , bb(:, mm+1:mm+neig) )
    call PDGEMM('N', 'N', mmat, neig, mmat, 1.0_dp, ham, 1, 1, desch, bb, 1, mm+1, desc_bb, 0.0_dp, ab, 1, mm+1, desc_bb)



    deallocate(lambda)


  end do ! icycle

  if( ALLOCATED(lambda) ) deallocate(lambda)
  deallocate(ab, qq, bb, ham_diag)

#else
  call die('diagonalize_davidson_sca: should not be called when not compiled with HAVE_SCALAPACK')
#endif

end subroutine diagonalize_davidson_sca


!=========================================================================
subroutine orthogonalize_sca(desc_vec, mvec_ortho, nvec_ortho, vec)
  !=====
  integer, intent(in)     :: desc_vec(NDEL)
  integer, intent(in)     :: mvec_ortho, nvec_ortho
  real(dp), intent(inout) :: vec(:, :)
  !=====
  integer :: ii, ivec, jvec, mglobal
  real(dp) :: dot_prod_ij
  real(dp) :: norm_i
  !=====

#if defined(HAVE_SCALAPACK)
  mglobal = desc_vec(M_)

  do ivec=mvec_ortho, nvec_ortho
    ! Orthogonalize to previous vectors
    do jvec=1, ivec-1
      call PDDOT(mglobal, dot_prod_ij, vec, 1, ivec, desc_vec, 1, vec, 1, jvec, desc_vec, 1)

      !     vec(:, ivec) = vec(:, ivec) - vec(:, jvec) * DOT_PRODUCT( vec(:, ivec) , vec(:, jvec) )
      call PDAXPY(mglobal, -dot_prod_ij, vec, 1, jvec, desc_vec, 1, vec, 1, ivec, desc_vec, 1)

    end do

    ! Normalize
    ! vec(:, ivec) = vec(:, ivec) / NORM2( vec(:, ivec) )
    call PDNRM2(mglobal, norm_i, vec, 1, ivec, desc_vec, 1)
    call PDSCAL(mglobal, 1.0_dp/norm_i, vec, 1, ivec, desc_vec, 1)

  end do

#else
  call die('diagonalize_davidson_sca: should not be called when not compiled with HAVE_SCALAPACK')
#endif

end subroutine orthogonalize_sca


!=========================================================================
subroutine select_nprow_npcol(scalapack_block_min, mmat, nmat, nprow, npcol)

  integer, intent(in)  :: scalapack_block_min, mmat, nmat
  integer, intent(out) :: nprow, npcol
  !=====
  integer :: max_dim
  !=====

  max_dim = MAX(mmat, nmat)

  ! If mmat ~ nmat (within some tolerance, then use a square distribution!
  if( ABS( REAL(mmat-nmat, dp) ) / REAL(max_dim, dp) < 0.50_dp ) then

    nprow = MIN( FLOOR(SQRT(REAL(nproc_sca, dp))) , max_dim / scalapack_block_min )
    nprow = MAX(nprow, 1)
    npcol = MIN( FLOOR(SQRT(REAL(nproc_sca, dp))) , max_dim / scalapack_block_min )
    npcol = MAX(npcol, 1)

  else if( nmat < mmat ) then

    npcol = nmat / scalapack_block_min
    npcol = MAX(npcol, 1)
    nprow = MIN( nproc_sca / npcol , mmat / scalapack_block_min )
    nprow = MAX(nprow, 1)

  else

    nprow = mmat / scalapack_block_min
    nprow = MAX(nprow, 1)
    npcol = MIN( nproc_sca / nprow , nmat / scalapack_block_min )
    npcol = MAX(npcol, 1)

  end if


  if( nprow * npcol > nproc_sca ) call die('select_nprow_npcol: forbidden SCALAPACK grid')

end subroutine select_nprow_npcol


!=========================================================================
end module m_scalapack
!=========================================================================
