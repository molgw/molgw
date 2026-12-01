!=========================================================================
! This file is part of MOLGW.
! Author: Fabien Bruneval
!
! This modules contains
! the MPI information and MPI basic functions
!
!=========================================================================
#include "molgw.h"
module m_mpi
  use m_definitions
  use m_warning, only: die
  use m_mpi_tools
#if defined(HAVE_MPI)
  use mpi
#endif


  implicit none

  logical, parameter :: parallel_grid      = .TRUE.
  logical, parameter :: parallel_auxil     = .TRUE.

  !===================================================
  ! MPI distribution
  !  Example: poorman%nproc = 2 x  auxil%nproc = 8  = world%nproc = 16
  !
  ! world%comm
  !
  ! auxil%rank         0 |  1 |  2 |     |  7
  ! poorman%rank       ---------------------------
  !      0             0 |  2 |  4 | ... | 14 |-> auxil%comm
  !      1             1 |  3 |  5 | ... | 15 |-> auxil%comm
  !                  ---------------------------
  !                    | |    |    | ... |  | |
  !                    v                    v
  !                 poorman%comm           poorman%comm
  !===================================================


  integer, protected :: rank_iomaster = 0
  logical, protected :: is_iomaster = .TRUE.

  integer, private :: ngrid_mpi

  integer, allocatable, private :: task_proc(:)
  integer, allocatable, private :: ntask_proc(:)
  integer, allocatable, private :: task_number(:)

  integer, allocatable, private :: task_grid_proc(:)    ! index of the processor working for this grid point
  integer, allocatable, private :: ntask_grid_proc(:)   ! number of grid points for each procressor
  integer, allocatable, private :: task_grid_number(:)  ! local index of the grid point

  ! All the MPI communicators are here:
  type(mpi_communicator), protected :: world
  type(mpi_communicator), protected :: auxil
  type(mpi_communicator), protected :: poorman
  type(mpi_communicator), protected :: grid


contains


!=========================================================================
subroutine init_mpi_world()

  !=====
  integer :: dummy, ierror
  !=====

#if defined(HAVE_MPI)
  call MPI_INIT(ierror)

  call world%init(MPI_COMM_WORLD)
#else
  call world%init(dummy)
#endif

  if( world%rank /= rank_iomaster ) then
    is_iomaster = .FALSE.
#if defined(DEBUG)
    call set_standard_output(2000+world%rank)
#else
    close(stdout)
    open(unit=stdout, file='/dev/null')
#endif
  end if

end subroutine init_mpi_world


!=========================================================================
subroutine init_mpi_other_communicators(mpi_poorman_)

  logical, intent(in) :: mpi_poorman_
  !=====
  integer :: color
  integer :: ier
  !=====

#if defined(HAVE_MPI)

  if( mpi_poorman_ ) then
    poorman%nproc = world%nproc
  else
    poorman%nproc = 1
  end if

  !
  ! Set up grid communicator
  !
  call grid%init(world%comm)

  !
  ! Set up auxil communicator
  !
  auxil%nproc = world%nproc / poorman%nproc

  color = MODULO( world%rank , poorman%nproc )
  call MPI_COMM_SPLIT(world%comm, color, world%rank, auxil%comm, ier);

  call auxil%init(auxil%comm)

  if( auxil%nproc /= world%nproc / poorman%nproc ) then
    write(stdout, *) world%rank, color, auxil%nproc, world%nproc, poorman%nproc
    call die('Problem in init_mpi')
  end if

  !
  ! Set up poorman communicator
  !
  poorman%nproc = world%nproc / auxil%nproc

  color = world%rank / poorman%nproc
  call MPI_COMM_SPLIT(world%comm, color, world%rank, poorman%comm, ier);

  call poorman%init(poorman%comm)


#else
  poorman%rank  = 0
  poorman%nproc = 1
  auxil%nproc = 1
  auxil%rank  = 0
  grid%nproc  = 1
  grid%rank   = 0
#endif


#if defined(HAVE_MPI)
  write(stdout, '(/,a)')       ' ==== MPI info'
  write(stdout, '(a50,1x,i6)')  'Number of proc:', world%nproc
  write(stdout, '(a50,1x,i6)')  'grid%nproc:    ', grid%nproc
  write(stdout, '(a50,1x,i6)')  'auxil%nproc:   ', auxil%nproc
  write(stdout, '(a50,1x,i6)')  'poorman%nproc:   ', poorman%nproc
  write(stdout, '(a50,1x,i6)')  'Master proc is:', rank_iomaster
  write(stdout, '(a50,6x,l1)') 'Parallelize auxiliary basis:', parallel_auxil
  write(stdout, '(a50,6x,l1)')  'Parallelize XC grid points:', parallel_grid
#if defined(HAVE_SCALAPACK)
  write(stdout, '(a50,6x,l1)')               'Use SCALAPACK:', .TRUE.
#else
  write(stdout, '(a50,6x,l1)')               'Use SCALAPACK:', .FALSE.
#endif
  write(stdout, '(/)')
#endif

end subroutine init_mpi_other_communicators


!=========================================================================
! Split world into sub-communicators: the ranks with the same color share comm, ordered as in world
subroutine split_world_communicator(color, comm)
  integer, intent(in)  :: color
  integer, intent(out) :: comm
  !=====
  integer :: ier
  !=====

#if defined(HAVE_MPI)
  call MPI_COMM_SPLIT(world%comm, color, world%rank, comm, ier)
#else
  comm = world%comm
#endif

end subroutine split_world_communicator


!=========================================================================
subroutine free_communicator(comm)
  integer, intent(inout) :: comm
  !=====
  integer :: ier
  !=====

#if defined(HAVE_MPI)
  call MPI_COMM_FREE(comm, ier)
#endif

end subroutine free_communicator


!=========================================================================
subroutine finish_mpi()
  integer :: ier
  !=====

  if(ALLOCATED(task_proc))   deallocate(task_proc)
  if(ALLOCATED(ntask_proc))  deallocate(ntask_proc)
  if(ALLOCATED(task_number)) deallocate(task_number)

  if(ALLOCATED(task_grid_proc))   deallocate(task_grid_proc)
  if(ALLOCATED(ntask_grid_proc))  deallocate(ntask_grid_proc)
  if(ALLOCATED(task_grid_number)) deallocate(task_grid_number)

#if defined(HAVE_MPI)
  call MPI_FINALIZE(ier)
#endif

end subroutine finish_mpi


!=========================================================================
subroutine init_dft_grid_distribution(ngrid)
  integer, intent(inout) :: ngrid
  !=====

  ngrid_mpi = ngrid

  if( grid%nproc > 1 .AND. parallel_grid ) then
    write(stdout, '(/,a)') ' Initializing the distribution of the quadrature grid points'
  end if

  call distribute_grid_workload()

  ngrid = ntask_grid_proc(grid%rank)

end subroutine init_dft_grid_distribution


!=========================================================================
subroutine destroy_dft_grid_distribution()
  !=====

  if( ALLOCATED(task_grid_proc) )   deallocate(task_grid_proc)
  if( ALLOCATED(ntask_grid_proc) )  deallocate(ntask_grid_proc)
  if( ALLOCATED(task_grid_number) ) deallocate(task_grid_number)

end subroutine destroy_dft_grid_distribution


!=========================================================================
function is_my_grid_task(igrid)
  integer, intent(in) :: igrid
  logical            :: is_my_grid_task
  !=====

  is_my_grid_task = ( grid%rank  == task_grid_proc(igrid) )

end function is_my_grid_task


!=========================================================================
subroutine distribute_grid_workload()
  !=====
  integer            :: igrid, iproc_local
  integer            :: igrid_current
  integer            :: max_grid_per_proc
  !=====


  allocate(task_grid_proc(ngrid_mpi))
  allocate(ntask_grid_proc(0:grid%nproc-1))
  allocate(task_grid_number(ngrid_mpi))

  if( parallel_grid) then

    write(stdout, '(/,a)') ' Distributing the grid among procs'

    ntask_grid_proc(:) = 0
    max_grid_per_proc = CEILING( DBLE(ngrid_mpi)/DBLE(grid%nproc) )
    write(stdout, *) 'Maximum number of grid points for a single proc', max_grid_per_proc

    iproc_local=0
    do igrid=1, ngrid_mpi

      iproc_local = MODULO(igrid-1, grid%nproc)

      !
      ! A simple check to avoid unexpected surprises
      if( iproc_local < 0 .OR. iproc_local >= grid%nproc ) then
        call die('error in the distribution')
      end if

      task_grid_proc(igrid)        = iproc_local
      ntask_grid_proc(iproc_local) = ntask_grid_proc(iproc_local) + 1

    end do

    task_grid_number(:)=0
    igrid_current=0
    do igrid=1, ngrid_mpi
      if( grid%rank == task_grid_proc(igrid) ) then
        igrid_current = igrid_current + 1
        task_grid_number(igrid) = igrid_current
      end if
    end do

  else
    !
    ! if parallel_grid is false,
    ! faking the code with trivial values
    ntask_grid_proc(:) = ngrid_mpi
    task_grid_proc(:)  = grid%rank
    do igrid=1, ngrid_mpi
      task_grid_number(igrid) = igrid
    end do

  end if


end subroutine distribute_grid_workload



!=========================================================================
end module m_mpi
!=========================================================================
