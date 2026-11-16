!=========================================================================
! This file is part of MOLGW.
! Author: Fabien Bruneval
!
! This file contains
! the static SRG self-energy (Marie and Loos, JCTC 19, 3943 (2023)) used in SRG_QSGW
!
!=========================================================================
#include "molgw.h"
module m_gw_selfenergy_srg
  use m_definitions
  use m_mpi
  use m_memory
  use m_timing
  use m_inputparam
  use m_warning, only: issue_warning
  use m_spectral_function
  use m_eri_ao_mo
  use m_selfenergy_tools
  use m_srg_contour_tools
  use m_numerical_tools, only: coeffs_gausslegint

  implicit none

  ! Continued-fraction coefficients of all pairs for one r, stored without padding:
  ! the blocks of pair ip are c(:, off(ip)+1:off(ip+1))
  type srg_coef_store
    integer, allocatable  :: off(:)
    real(dp), allocatable :: c(:, :)
  end type

contains


!=========================================================================
function srg_kernel(aa, bb, flow) result(kernel)

  real(dp), intent(in) :: aa, bb, flow
  real(dp)             :: kernel
  !=====
  real(dp) :: xx
  !=====

  ! K_s(a, b) = (a + b) s phi(x) with x = (a^2 + b^2) s  and  phi(x) = (1 - exp(-x)) / x
  xx = (aa**2 + bb**2) * flow
  if( xx < 1.0e-6_dp ) then
    kernel = (aa + bb) * flow * (1.0_dp - 0.5_dp * xx + xx**2 / 6.0_dp)
  else
    kernel = (aa + bb) * flow * (1.0_dp - EXP(-xx)) / xx
  end if

end function srg_kernel


!=========================================================================
function srg_gfunc(dd, flow) result(gval)
  real(dp), intent(in) :: dd, flow
  real(dp)             :: gval
  !=====
  real(dp) :: uarg
  !=====

  uarg = 2.0_dp * flow * dd**2
  if( uarg < 1.0e-6_dp ) then
    gval = 2.0_dp * flow * ( 1.0_dp - uarg / 2.0_dp + uarg**2 / 6.0_dp )
  else
    gval = ( 1.0_dp - EXP(-uarg) ) / dd**2
  end if

end function srg_gfunc


!=========================================================================
subroutine gw_selfenergy_srg_qs(occupation, energy, c_matrix, s_matrix, wpol, selfenergy_ao, z_factor)

  real(dp), intent(in)                :: occupation(:, :), energy(:, :)
  real(dp), intent(in)                :: c_matrix(:, :, :)
  real(dp), intent(in)                :: s_matrix(:, :)
  type(spectral_function), intent(in) :: wpol
  real(dp), intent(out)               :: selfenergy_ao(:, :, :)
  real(dp), intent(out), optional     :: z_factor(:)
  !=====
  integer               :: nstate
  integer               :: pstate, qstate, istate
  integer               :: ispin, spole
  real(dp), allocatable :: w_s(:, :), selfenergy_mo(:, :, :), zsum(:)
  real(dp)              :: fact_full_i, fact_empty_i
  real(dp)              :: delta_full_p, delta_full_q, delta_empty_p, delta_empty_q
  !=====

  call timer_gw_self%start()

  nstate = SIZE(energy, DIM=1)

  write(stdout, '(/,1x,a,f12.4)') 'Perform a QP self-consistent SRG-GW calculation from the RPA poles, s (Ha^-2) = ', srg_s

  if( has_auxil_basis ) then
    call calculate_eri_3center_mo(c_matrix, nsemin, nsemax, ncore_G+1, nvirtual_G-1, timing=timer_aomo_gw)
  end if

  call clean_allocate('Temporary array', w_s, 1, wpol%npole_reso, nsemin, nsemax)

  allocate(selfenergy_mo(nstate, nstate, nspin), zsum(nstate))
  selfenergy_mo(:, :, :) = 0.0_dp
  zsum(:) = 0.0_dp

  do ispin=1, nspin
    do istate=ncore_G+1, nvirtual_G-1 !INNER LOOP of G

      if( MODULO( istate - (ncore_G+1) , poorman%nproc) /= poorman%rank ) cycle

      call srg_prepare_ws(istate, ispin, wpol, w_s)

      fact_full_i  = occupation(istate, ispin) / spin_fact
      fact_empty_i = (spin_fact - occupation(istate, ispin)) / spin_fact

      do spole=1, wpol%npole_reso

        if( MODULO( spole - 1 , auxil%nproc ) /= auxil%rank ) cycle

        !$OMP PARALLEL PRIVATE(delta_full_p, delta_full_q, delta_empty_p, delta_empty_q)
        !$OMP DO COLLAPSE(2)
        do qstate=nsemin, nsemax
          do pstate=nsemin, nsemax
            ! Poles of Sigma_c: e_i - Omega (occupied part) and e_i + Omega (empty part)
            delta_full_p  = energy(pstate, ispin) - energy(istate, ispin) + wpol%pole(spole)
            delta_full_q  = energy(qstate, ispin) - energy(istate, ispin) + wpol%pole(spole)
            delta_empty_p = energy(pstate, ispin) - energy(istate, ispin) - wpol%pole(spole)
            delta_empty_q = energy(qstate, ispin) - energy(istate, ispin) - wpol%pole(spole)

            selfenergy_mo(pstate, qstate, ispin) = selfenergy_mo(pstate, qstate, ispin) &
                      + w_s(spole, pstate) * w_s(spole, qstate)                          &
                        * (   fact_full_i  * srg_kernel(delta_full_p , delta_full_q , srg_s) &
                            + fact_empty_i * srg_kernel(delta_empty_p, delta_empty_q, srg_s) )
          end do
        end do
        !$OMP END DO
        !$OMP END PARALLEL

        ! 1/Z_p = 1 + sum w_s^2 g_s(Delta_p), g_s(D) = (1 - exp(-2 s D^2)) / D^2
        if( ispin == 1 ) then
          do pstate=nsemin, nsemax
            delta_full_p  = energy(pstate, ispin) - energy(istate, ispin) + wpol%pole(spole)
            delta_empty_p = energy(pstate, ispin) - energy(istate, ispin) - wpol%pole(spole)
            zsum(pstate) = zsum(pstate) + w_s(spole, pstate)**2 &
                      * (   fact_full_i  * srg_gfunc(delta_full_p , srg_s) &
                          + fact_empty_i * srg_gfunc(delta_empty_p, srg_s) )
          end do
        end if

      end do !spole

    end do !istate
  end do !ispin

  ! Sum up the contribution from different poles (= different procs)
  call world%sum(selfenergy_mo)
  call world%sum(zsum)
  if( PRESENT(z_factor) ) z_factor(:) = 1.0_dp / ( 1.0_dp + zsum(:) )

  call clean_deallocate('Temporary array', w_s)

  ! Kotani's hermitianization trick
  call apply_qs_approximation(s_matrix, c_matrix, selfenergy_mo, selfenergy_ao)

  if( has_auxil_basis ) call destroy_eri_3center_mo()

  call timer_gw_self%stop()

end subroutine gw_selfenergy_srg_qs


!=========================================================================
subroutine srg_prepare_ws(istate, ispin, wpol, w_s)

  integer, intent(in)                 :: istate, ispin
  type(spectral_function), intent(in) :: wpol
  real(dp), intent(inout)             :: w_s(:, :)
  !=====
  integer :: pstate, ipstate
  !=====

  if( .NOT. has_auxil_basis ) then
    !$OMP PARALLEL
    !$OMP DO PRIVATE(ipstate)
    do pstate=nsemin, nsemax
      ipstate = index_prodstate(istate, pstate) + (ispin-1) * index_prodstate(nvirtual_W-1, nvirtual_W-1)
      w_s(:, pstate) = wpol%w_s(ipstate, :)
    end do
    !$OMP END DO
    !$OMP END PARALLEL
  else
    ! Transform (sqrt(v) * chi * sqrt(v)) into (v * chi * v)
    w_s(:, nsemin:nsemax) = MATMUL( TRANSPOSE(wpol%w_s(:, :)), eri_3center_mo(:, nsemin:nsemax, istate, ispin) )
    call auxil%sum(w_s)
  end if

end subroutine srg_prepare_ws

!=========================================================================
subroutine gw_selfenergy_srg_contour_qs(occupation, energy, c_matrix, s_matrix, selfenergy_ao, en_rpa, en_gm, z_factor)

  real(dp), intent(in)                :: occupation(:, :), energy(:, :)
  real(dp), intent(in)                :: c_matrix(:, :, :)
  real(dp), intent(in)                :: s_matrix(:, :)
  real(dp), intent(out)               :: selfenergy_ao(:, :, :)
  real(dp), intent(out)               :: en_rpa, en_gm
  real(dp), intent(out)               :: z_factor(:)
  !=====
  integer, parameter    :: NTEST=600
  real(dp), parameter   :: ROW_WINDOW=0.1_dp
  integer, parameter    :: WBATCH_ELEMENTS=2**26 ! complex elements of W exchanged per MPI round
  integer               :: nact, i1, ic0, nc
  integer, parameter    :: NNODES_MAX=3000000
  integer, parameter    :: NODE_CHUNK=256
  integer               :: nodeblock
  complex(dp)           :: fv(NODE_CHUNK)
  integer               :: nstate, nocc, nvirt, ntrans, npair
  integer               :: nfreq, nrow, nref, iref, kfreq, nnodes, nref_loc, jloc, nref_loc_max, nbatch, nround, iround, jfirst, jlast
  integer               :: pstate, qstate, rstate, istate, astate, itrans, ipair, jnode, inode, nblock, ir_loc, nr_loc, nb
  real(dp)              :: tiny_w
  integer               :: irow, nrowfull
  logical, allocatable  :: keeprow(:)
  real(dp)              :: mu, gap, delta, omin, omax, rpool, dstep, wglobal
  real(dp)              :: t0, t1, t2, t3, t4
  complex(dp)           :: dlt, gz
  real(dp), allocatable :: ee(:), wk(:), omtest(:), pinv(:, :), bt(:, :)
  real(dp), allocatable :: de(:), docc(:), xnode(:), wnode(:), stpair(:), zsum(:), selfenergy_mo(:, :, :)
  complex(dp), allocatable :: omref(:), wref(:, :, :), wloc(:, :, :), fref(:), znode(:), sig(:, :), zk(:, :), aa(:)
  type(srg_coef_store), allocatable :: cstore(:)
  real(dp), allocatable :: ctmp(:, :, :)
  integer, allocatable  :: nblk(:, :)
  !=====

  call timer_gw_self%start()

  if( nspin /= 1 ) call die('SRG_QSGW with srg_method=CONTOUR is only implemented for spin-restricted calculations')
  if( .NOT. has_auxil_basis ) call die('SRG_QSGW with srg_method=CONTOUR requires an auxiliary basis')
  if( nauxil_global /= nauxil_local ) call die('SRG_QSGW with srg_method=CONTOUR: distributed auxiliary basis not implemented, use mpi_poorman=yes with several MPI tasks')

  nstate = SIZE(energy, DIM=1)
  if( ncore_G /= 0 .OR. get_ncore_w() /= 0 .OR. nvirtual_G /= nstate+1 .OR. MIN(nvirtualw, nstate+1) /= nstate+1 ) &
    call die('SRG_QSGW with srg_method=CONTOUR: frozen core and removed virtuals not implemented')
  nocc   = nhomo_G
  nvirt  = nstate - nocc
  ntrans = nocc * nvirt
  npair  = nstate * (nstate + 1) / 2

  write(stdout, '(/,1x,a,f12.4)') 'Perform a QP self-consistent SRG-GW calculation from imaginary-axis data, s (Ha^-2) = ', srg_s

  ! Energies relative to the middle of the HOMO-LUMO gap
  allocate(ee(nstate))
  mu  = 0.5_dp * ( energy(nocc, 1) + energy(nocc+1, 1) )
  ee(:) = energy(:, 1) - mu
  gap = energy(nocc+1, 1) - energy(nocc, 1)

  delta = 1.0_dp / SQRT(srg_s)
  omin  = 0.5_dp * gap
  omax  = 1.3_dp * ( MAXVAL(ee) - MINVAL(ee) )
  rpool = 1.2_dp * omax
  tiny_w = 1.0e-9_dp
  dstep = MIN(srg_dfac * delta, srg_dmax)

  nfreq = srg_nomega
  call srg_read_grid(srg_grid_file, nfreq, wk)
  nrow = INT(rpool / dstep)
  ! Keep only the row points within a window of a frequency |(e_p+e_q)/2 - e_r| that the residue terms need
  allocate(keeprow(nrow))
  call srg_select_row(nstate, ee, dstep, ROW_WINDOW, nrow, keeprow)
  nrowfull = nrow
  nrow = COUNT(keeprow)
  nref = nfreq + nrow

  write(stdout, '(1x,a,f12.5)')    'Contour height delta = 1/sqrt(s)               : ', delta
  write(stdout, '(1x,a,2(1x,f12.5))') 'Window for the poles of W [Omin,Omax]          : ', omin, omax
  write(stdout, '(1x,a,i8)')       'Imaginary frequencies                          : ', nfreq
  write(stdout, '(1x,a,i8)')       'W reference points on the row Im(w)=delta      : ', nrow

  call SYSTEM_CLOCK_WALL(t0)

  ! Quadrature weights setup
  allocate(omtest(NTEST), pinv(nfreq, NTEST))
  call srg_lsq_setup(wk, omin, omax, omtest, pinv)

  ! Reference frequencies: imaginary axis, then a row at height delta
  allocate(omref(nref))
  do kfreq=1, nfreq
    omref(kfreq) = CMPLX(0.0_dp, wk(kfreq), KIND=dp)
  end do
  iref = 0
  do irow=1, nrowfull
    if( .NOT. keeprow(irow) ) cycle
    iref = iref + 1
    omref(nfreq+iref) = CMPLX(dstep * irow, delta, KIND=dp)
  end do

  ! 3-center integrals (P|p q) with sqrt(v) included
  call calculate_eri_3center_mo(c_matrix, 1, nstate, 1, nstate, timing=timer_aomo_gw)

  allocate(bt(nauxil_global, ntrans), de(ntrans), docc(ntrans))
  itrans = 0
  do istate=1, nocc
    do astate=nocc+1, nstate
      itrans = itrans + 1
      bt(:, itrans) = eri_3center_mo(:, istate, astate, 1)
      de(itrans)    = ee(astate) - ee(istate)
      docc(itrans)  = occupation(istate, 1) - occupation(astate, 1)
    end do
  end do

  ! W_{pq;r}(omega) = sum_PQ (P|pr) Wtilde_PQ(omega) (Q|rq) at all reference frequencies
  ! Each rank computes a subset of frequencies, then receives all frequencies for its own subset of r
  nr_loc   = (nstate - world%rank + world%nproc - 1) / world%nproc
  nref_loc = (nref - world%rank + world%nproc - 1) / world%nproc
  nref_loc_max = (nref + world%nproc - 1) / world%nproc
  call clean_allocate('W at reference frequencies', wref, npair, nref, MAX(1, nr_loc))
  if( world%nproc == 1 ) then
    ! A single rank holds all the frequencies and all the r states: W is computed in place
    do iref=1, nref
      call srg_wref_one_frequency(omref(iref), bt, de, docc, wref(:, iref, :))
    end do
  else
    ! W is computed and exchanged by batches of local frequencies: bounded buffers and MPI counts
    if( 2_int8 * npair * nstate >= 2_int8**31 ) call die('SRG_QSGW CONTOUR: too many orbital pairs for the MPI redistribution of W')
    nbatch = MAX(1, MIN(nref_loc_max, WBATCH_ELEMENTS / (npair * nstate)))
    nround = (nref_loc_max + nbatch - 1) / nbatch
    allocate(wloc(npair, nbatch, nstate))
    do iround=1, nround
      jfirst = (iround - 1) * nbatch + 1
      jlast  = MIN(iround * nbatch, nref_loc)
      do jloc=jfirst, jlast
        iref = world%rank + 1 + (jloc - 1) * world%nproc
        call srg_wref_one_frequency(omref(iref), bt, de, docc, wloc(:, jloc-jfirst+1, :))
      end do
      call srg_redistribute_wref(npair, nref, nstate, nbatch, iround, wloc, wref)
    end do
    deallocate(wloc)
  end if
  call srg_imag_axis_energies(bt, de, docc, en_rpa, en_gm)
  deallocate(bt, de, docc)
  wglobal = MAXVAL(ABS(wref))
  call world%max(wglobal)
  call SYSTEM_CLOCK_WALL(t1)
  write(stdout, '(1x,a,f10.3,a)') 'Time for W at the reference frequencies: ', t1 - t0, ' s'

  ! Continued-fraction fits of W_{pq;r}(w), distributed over r
  allocate(cstore(MAX(1, nr_loc)), nblk(npair, MAX(1, nr_loc)), ctmp(5, srg_nblock_max, npair))
  nblk(:, :) = 0
  ir_loc = 0
  do rstate=1, nstate
    if( MODULO(rstate-1, world%nproc) /= world%rank ) cycle
    ir_loc = ir_loc + 1
    !$OMP PARALLEL PRIVATE(fref)
    allocate(fref(nref))
    !$OMP DO SCHEDULE(DYNAMIC)
    do ipair=1, npair
      fref(:) = wref(ipair, :, ir_loc)
      if( MAXVAL(ABS(fref)) < tiny_w * wglobal ) cycle
      call srg_ac_coeff(nref, omref, fref, srg_nblock_max, nblk(ipair, ir_loc), ctmp(:, :, ipair))
    end do
    !$OMP END DO
    deallocate(fref)
    !$OMP END PARALLEL

    ! Store the blocks of this r without padding
    allocate(cstore(ir_loc)%off(npair+1))
    cstore(ir_loc)%off(1) = 0
    do ipair=1, npair
      cstore(ir_loc)%off(ipair+1) = cstore(ir_loc)%off(ipair) + nblk(ipair, ir_loc)
    end do
    allocate(cstore(ir_loc)%c(5, MAX(1, cstore(ir_loc)%off(npair+1))))
    !$OMP PARALLEL DO
    do ipair=1, npair
      if( nblk(ipair, ir_loc) == 0 ) cycle
      cstore(ir_loc)%c(:, cstore(ir_loc)%off(ipair)+1:cstore(ir_loc)%off(ipair+1)) = ctmp(:, 1:nblk(ipair, ir_loc), ipair)
    end do
    !$OMP END PARALLEL DO
  end do
  deallocate(ctmp)
  call SYSTEM_CLOCK_WALL(t2)
  if( COUNT(nblk >= srg_nblock_max) > 0 ) &
    call issue_warning('SRG contour: some continued-fraction fits reached srg_nblock_max, W elements are truncated: increase srg_nblock_max')
  write(stdout, '(1x,a,f10.3,a,i6,a,i8)') 'Time for the continued-fraction fits: ', t2 - t1, ' s; max number of blocks: ', MAXVAL(nblk), ' fitted elements: ', COUNT(nblk > 0)

  ! Contour nodes
  allocate(xnode(NNODES_MAX), wnode(NNODES_MAX))
  call srg_contour_nodes(nstate, ee, srg_s, delta, omax, NNODES_MAX, nnodes, xnode, wnode)
  write(stdout, '(1x,a,i8)') 'Contour nodes: ', nnodes

  ! Contour integral, by blocks of nodes
  allocate(stpair(npair), zsum(nstate))
  stpair(:) = 0.0_dp
  zsum(:)   = 0.0_dp
  nodeblock = MAX(64, MIN(2048, INT( 1.5e8_dp / ( 16.0_dp * REAL(npair, dp) ) )))
  allocate(znode(nodeblock), sig(npair, nodeblock), zk(nfreq, nodeblock), aa(nodeblock))

  do jnode=1, nnodes, nodeblock
    nb = MIN(nodeblock, nnodes - jnode + 1)
    do inode=1, nb
      znode(inode) = CMPLX(xnode(jnode+inode-1), delta, KIND=dp)
    end do
    sig(:, 1:nb) = (0.0_dp, 0.0_dp)

    ir_loc = 0
    do rstate=1, nstate
      if( MODULO(rstate-1, world%nproc) /= world%rank ) cycle
      ir_loc = ir_loc + 1

      aa(1:nb) = znode(1:nb) - ee(rstate)
      call srg_lsq_weights(pinv, omtest, aa(1:nb), zk(:, 1:nb))

      ! Imaginary-axis quadrature: sig(pq, node) += sum_k W_pq;r(i w_k) z_k(a)
      call ZGEMM('N', 'N', npair, nb, nfreq, (1.0_dp, 0.0_dp), wref(1, 1, ir_loc), npair, zk, nfreq, &
                 (1.0_dp, 0.0_dp), sig, npair)

      ! Residue terms when the quadrature gives the wrong denominator: contiguous nodes since x increases
      if( rstate <= nocc ) then
        nact = COUNT( REAL(aa(1:nb), dp) < 0.0_dp )
        i1 = 1
      else
        nact = COUNT( REAL(aa(1:nb), dp) >= 0.0_dp )
        i1 = nb - nact + 1
      end if
      if( nact > 0 ) then
        !$OMP PARALLEL DO PRIVATE(fv, ic0, nc) SCHEDULE(STATIC)
        do ipair=1, npair
          if( nblk(ipair, ir_loc) == 0 ) cycle
          ! Chunks of nodes small enough to stay in the cache
          do ic0=0, nact-1, NODE_CHUNK
            nc = MIN(NODE_CHUNK, nact - ic0)
            call srg_ac_eval_nodes(nblk(ipair, ir_loc), cstore(ir_loc)%c(1, cstore(ir_loc)%off(ipair)+1), nc, aa(i1+ic0:i1+ic0+nc-1), fv)
            if( rstate <= nocc ) then
              sig(ipair, i1+ic0:i1+ic0+nc-1) = sig(ipair, i1+ic0:i1+ic0+nc-1) - fv(1:nc)
            else
              sig(ipair, i1+ic0:i1+ic0+nc-1) = sig(ipair, i1+ic0:i1+ic0+nc-1) + fv(1:nc)
            end if
          end do
        end do
        !$OMP END PARALLEL DO
      end if
    end do

    ! St_pq -= (1/pi) Im [ K_s(e_p - z, e_q - z) Sigma_c,pq(z) ] w
    !$OMP PARALLEL DO PRIVATE(pstate, qstate, inode, dlt, gz) SCHEDULE(STATIC)
    do ipair=1, npair
      qstate = INT( ( 1.0_dp + SQRT(1.0_dp + 8.0_dp * REAL(ipair-1, dp)) ) / 2.0_dp )
      pstate = ipair - qstate * (qstate - 1) / 2
      if( pstate > qstate ) then
        qstate = qstate + 1
        pstate = ipair - qstate * (qstate - 1) / 2
      end if
      do inode=1, nb
        stpair(ipair) = stpair(ipair) &
             - AIMAG( srg_kernel_cmplx(ee(pstate)-znode(inode), ee(qstate)-znode(inode), srg_s) * sig(ipair, inode) ) &
               * wnode(jnode+inode-1) / pi
      end do
      ! Z: 1/Z_p = 1 - (1/pi) Im int g_s(e_p - z) Sigma_c,pp(z) dz, g_s(D) = (1 - exp(-2 s D^2)) / D^2
      if( pstate == qstate ) then
        do inode=1, nb
          dlt  = ee(pstate) - znode(inode)
          if( ABS(dlt) < 1.0e-3_dp ) then
            gz = 2.0_dp * srg_s * ( 1.0_dp - srg_s * dlt**2 + 2.0_dp * srg_s**2 * dlt**4 / 3.0_dp )
          else
            gz = ( 1.0_dp - EXP(-2.0_dp * srg_s * dlt**2) ) / dlt**2
          end if
          zsum(pstate) = zsum(pstate) - AIMAG( gz * sig(ipair, inode) ) * wnode(jnode+inode-1) / pi
        end do
      end if
    end do
    !$OMP END PARALLEL DO
  end do
  call world%sum(stpair)
  call world%sum(zsum)
  z_factor(:) = 1.0_dp / ( 1.0_dp + zsum(:) )

  allocate(selfenergy_mo(nstate, nstate, nspin))
  selfenergy_mo(:, :, :) = 0.0_dp
  do qstate=1, nstate
    do pstate=1, qstate
      ipair = pstate + qstate * (qstate - 1) / 2
      selfenergy_mo(pstate, qstate, 1) = stpair(ipair)
      selfenergy_mo(qstate, pstate, 1) = stpair(ipair)
    end do
  end do

  call SYSTEM_CLOCK_WALL(t3)
  write(stdout, '(1x,a,f10.3,a)') 'Time for the contour integral: ', t3 - t2, ' s'

  call clean_deallocate('W at reference frequencies', wref)
  call destroy_eri_3center_mo()

  ! Kotani's hermitianization trick
  call apply_qs_approximation(s_matrix, c_matrix, selfenergy_mo, selfenergy_ao)

  call timer_gw_self%stop()

end subroutine gw_selfenergy_srg_contour_qs


!=========================================================================
subroutine srg_redistribute_wref(npair, nref, nstate, nbatch, iround, wloc, wref)
  integer, intent(in)        :: npair, nref, nstate, nbatch, iround
  complex(dp), intent(in)    :: wloc(:, :, :)
  complex(dp), intent(inout) :: wref(:, :, :)
  !=====
  integer               :: nproc, irank, rstate, jb, jloc, ir_loc, iref, nref_me, nr_me, nb_me
  integer               :: ipos, jpos, nref_p, nr_q, nb_p
  integer, allocatable  :: scount(:), sdispl(:), rcount(:), rdispl(:)
  real(dp), allocatable :: sbuf(:), rbuf(:)
  !=====

  ! Exchange the frequencies (iround-1)*nbatch+1 : iround*nbatch of every rank: all the pairs for the r states of the receiver
  nproc   = world%nproc
  nref_me = (nref - world%rank + nproc - 1) / nproc
  nr_me   = (nstate - world%rank + nproc - 1) / nproc
  nb_me   = MAX(0, MIN(iround * nbatch, nref_me) - (iround - 1) * nbatch)
  allocate(scount(nproc), sdispl(nproc), rcount(nproc), rdispl(nproc))
  do irank=0, nproc-1
    nr_q   = (nstate - irank + nproc - 1) / nproc
    nref_p = (nref - irank + nproc - 1) / nproc
    nb_p   = MAX(0, MIN(iround * nbatch, nref_p) - (iround - 1) * nbatch)
    scount(irank+1) = 2 * npair * nb_me * nr_q
    rcount(irank+1) = 2 * npair * nb_p * nr_me
  end do
  sdispl(1) = 0
  rdispl(1) = 0
  do irank=2, nproc
    sdispl(irank) = sdispl(irank-1) + scount(irank-1)
    rdispl(irank) = rdispl(irank-1) + rcount(irank-1)
  end do
  allocate(sbuf(SUM(scount)), rbuf(SUM(rcount)))

  ! Pack: for each destination rank, its r states, then my frequencies of this round, then pairs
  do irank=0, nproc-1
    ipos = sdispl(irank+1)
    do rstate=irank+1, nstate, nproc
      do jb=1, nb_me
        sbuf(ipos+1:ipos+2*npair:2) = REAL(wloc(:, jb, rstate), dp)
        sbuf(ipos+2:ipos+2*npair:2) = AIMAG(wloc(:, jb, rstate))
        ipos = ipos + 2 * npair
      end do
    end do
  end do

  call world%alltoallv(sbuf, scount, sdispl, rbuf, rcount, rdispl)
  deallocate(sbuf)

  ! Unpack: from each source rank, my r states, then its frequencies of this round, then pairs
  do irank=0, nproc-1
    jpos = rdispl(irank+1)
    nref_p = (nref - irank + nproc - 1) / nproc
    nb_p   = MAX(0, MIN(iround * nbatch, nref_p) - (iround - 1) * nbatch)
    do ir_loc=1, nr_me
      do jb=1, nb_p
        jloc = (iround - 1) * nbatch + jb
        iref = irank + 1 + (jloc - 1) * nproc
        wref(:, iref, ir_loc) = CMPLX(rbuf(jpos+1:jpos+2*npair:2), rbuf(jpos+2:jpos+2*npair:2), KIND=dp)
        jpos = jpos + 2 * npair
      end do
    end do
  end do
  deallocate(rbuf, scount, sdispl, rcount, rdispl)

end subroutine srg_redistribute_wref


!=========================================================================
subroutine srg_imag_axis_energies(bt, de, docc, en_rpa, en_gm)
  real(dp), intent(in)  :: bt(:, :), de(:), docc(:)
  real(dp), intent(out) :: en_rpa, en_gm
  !=====
  integer, parameter    :: NQUAD=32
  real(dp), parameter   :: OMEGA0=1.0_dp
  integer               :: naux, ntrans, iquad, itrans, iaux, info
  real(dp)              :: tt(NQUAD), wt(NQUAD), omega, weight, ff, trx, trw, logdet, sum_rpa, sum_gm
  real(dp), allocatable :: atmp(:, :), xx(:, :), wmat(:, :)
  !=====

  naux   = SIZE(bt, DIM=1)
  ntrans = SIZE(bt, DIM=2)
  call coeffs_gausslegint(0.0_dp, 1.0_dp, tt, wt, NQUAD)
  allocate(atmp(naux, ntrans), xx(naux, naux), wmat(naux, naux))
  sum_rpa = 0.0_dp
  sum_gm  = 0.0_dp
  do iquad=1, NQUAD
    if( MODULO(iquad-1, world%nproc) /= world%rank ) cycle
    omega  = OMEGA0 * tt(iquad) / ( 1.0_dp - tt(iquad) )
    weight = wt(iquad) * OMEGA0 / ( 1.0_dp - tt(iquad) )**2
    do itrans=1, ntrans
      ff = -2.0_dp * docc(itrans) * de(itrans) / ( omega**2 + de(itrans)**2 )
      atmp(:, itrans) = bt(:, itrans) * ff
    end do
    call DGEMM('N', 'T', naux, naux, ntrans, 1.0_dp, atmp, naux, bt, naux, 0.0_dp, xx, naux)
    trx = 0.0_dp
    do iaux=1, naux
      trx = trx + xx(iaux, iaux)
    end do
    wmat(:, :) = xx(:, :)
    xx(:, :) = -xx(:, :)
    do iaux=1, naux
      xx(iaux, iaux) = xx(iaux, iaux) + 1.0_dp
    end do
    call DPOSV('L', naux, naux, xx, naux, wmat, naux, info)
    if( info /= 0 ) call die('srg_imag_axis_energies: Cholesky failed')
    trw    = 0.0_dp
    logdet = 0.0_dp
    do iaux=1, naux
      trw    = trw + wmat(iaux, iaux)
      logdet = logdet + 2.0_dp * LOG(xx(iaux, iaux))
    end do
    sum_rpa = sum_rpa + weight * ( logdet + trx )
    sum_gm  = sum_gm  - weight * ( trw - trx )
  end do
  call world%sum(sum_rpa)
  call world%sum(sum_gm)
  en_rpa = sum_rpa / (2.0_dp * pi)
  en_gm  = sum_gm / (2.0_dp * pi)
  deallocate(atmp, xx, wmat)

end subroutine srg_imag_axis_energies


!=========================================================================
subroutine srg_wref_one_frequency(omega, bt, de, docc, wpq)

  complex(dp), intent(in)  :: omega
  real(dp), intent(in)     :: bt(:, :)
  real(dp), intent(in)     :: de(:), docc(:)
  complex(dp), intent(out) :: wpq(:, :)
  !=====
  integer                  :: naux, ntrans, nstate, itrans, iaux, jaux, pstate, qstate, rstate, ipair, info
  integer                  :: nchunk, rfirst, nr, ir
  logical                  :: is_imag
  complex(dp)              :: ff
  real(dp), allocatable    :: atmp(:, :), xre(:, :), xim(:, :), yre(:, :), yim(:, :), wre(:, :), wim(:, :)
  real(dp), allocatable    :: wtmp_re(:, :), wtmp_im(:, :)
  complex(dp), allocatable :: mc(:, :)
  integer, allocatable     :: ipiv(:)
  !=====

  naux   = SIZE(bt, DIM=1)
  ntrans = SIZE(bt, DIM=2)
  nstate = SIZE(eri_3center_mo, DIM=2)
  is_imag = ABS(REAL(omega, dp)) < 1.0e-14_dp

  allocate(atmp(naux, ntrans), xre(naux, naux))

  ! X = v^1/2 chi0 v^1/2 = sum_t B_t f_t B_t^T with f_t = 2 docc de / (omega^2 - de^2)
  do itrans=1, ntrans
    ff = 2.0_dp * docc(itrans) * de(itrans) / ( omega**2 - de(itrans)**2 )
    atmp(:, itrans) = bt(:, itrans) * REAL(ff, dp)
  end do
  call DGEMM('N', 'T', naux, naux, ntrans, 1.0_dp, atmp, naux, bt, naux, 0.0_dp, xre, naux)

  allocate(wre(naux, naux), wim(naux, naux))
  if( is_imag ) then
    ! (1 - X) is symmetric positive definite on the imaginary axis
    wre(:, :) = xre(:, :)
    xre(:, :) = -xre(:, :)
    do iaux=1, naux
      xre(iaux, iaux) = xre(iaux, iaux) + 1.0_dp
    end do
    call DPOSV('L', naux, naux, xre, naux, wre, naux, info)
    if( info /= 0 ) call die('srg_wref_one_frequency: Cholesky failed')
    wim(:, :) = 0.0_dp
  else
    allocate(xim(naux, naux))
    do itrans=1, ntrans
      ff = 2.0_dp * docc(itrans) * de(itrans) / ( omega**2 - de(itrans)**2 )
      atmp(:, itrans) = bt(:, itrans) * AIMAG(ff)
    end do
    call DGEMM('N', 'T', naux, naux, ntrans, 1.0_dp, atmp, naux, bt, naux, 0.0_dp, xim, naux)
    allocate(mc(naux, naux), ipiv(naux))
    ! Solve (1 - X) W = X with X complex symmetric
    do jaux=1, naux
      do iaux=1, naux
        mc(iaux, jaux) = -CMPLX(xre(iaux, jaux), xim(iaux, jaux), KIND=dp)
      end do
      mc(jaux, jaux) = mc(jaux, jaux) + 1.0_dp
    end do
    block
      complex(dp), allocatable :: rhs(:, :)
      allocate(rhs(naux, naux))
      rhs(:, :) = CMPLX(xre(:, :), xim(:, :), KIND=dp)
      call ZGESV(naux, naux, mc, naux, ipiv, rhs, naux, info)
      if( info /= 0 ) call die('srg_wref_one_frequency: complex solve failed')
      wre(:, :) = REAL(rhs(:, :), dp)
      wim(:, :) = AIMAG(rhs(:, :))
      deallocate(rhs)
    end block
    deallocate(mc, ipiv, xim)
  end if
  deallocate(atmp, xre)

  ! Contraction with the 3-center integrals: W_{pq;r} = sum_PQ B(P,p,r) Wt(P,Q) B(Q,q,r)
  ! The product Wt B is done for chunks of r at once
  nchunk = MAX(1, MIN(nstate, INT( 2.0e7_dp / REAL(naux, dp) / REAL(nstate, dp) )))
  allocate(yre(naux, nstate*nchunk), yim(naux, nstate*nchunk), wtmp_re(nstate, nstate), wtmp_im(nstate, nstate))
  do rfirst=1, nstate, nchunk
    nr = MIN(nchunk, nstate - rfirst + 1)
    call DGEMM('N', 'N', naux, nstate*nr, naux, 1.0_dp, wre, naux, eri_3center_mo(1, 1, rfirst, 1), naux, 0.0_dp, yre, naux)
    if( .NOT. is_imag ) &
      call DGEMM('N', 'N', naux, nstate*nr, naux, 1.0_dp, wim, naux, eri_3center_mo(1, 1, rfirst, 1), naux, 0.0_dp, yim, naux)
    do ir=1, nr
      rstate = rfirst + ir - 1
      call DGEMM('T', 'N', nstate, nstate, naux, 1.0_dp, eri_3center_mo(1, 1, rstate, 1), naux, yre(1, (ir-1)*nstate+1), naux, &
                 0.0_dp, wtmp_re, nstate)
      if( is_imag ) then
        wtmp_im(:, :) = 0.0_dp
      else
        call DGEMM('T', 'N', nstate, nstate, naux, 1.0_dp, eri_3center_mo(1, 1, rstate, 1), naux, yim(1, (ir-1)*nstate+1), naux, &
                   0.0_dp, wtmp_im, nstate)
      end if
      do qstate=1, nstate
        do pstate=1, qstate
          ipair = pstate + qstate * (qstate - 1) / 2
          wpq(ipair, rstate) = CMPLX(wtmp_re(pstate, qstate), wtmp_im(pstate, qstate), KIND=dp)
        end do
      end do
    end do
  end do
  deallocate(wre, wim, yre, yim, wtmp_re, wtmp_im)

end subroutine srg_wref_one_frequency


!=========================================================================
subroutine srg_select_row(nstate, ee, dstep, window, nrow, keeprow)

  integer, intent(in)   :: nstate, nrow
  real(dp), intent(in)  :: ee(:), dstep, window
  logical, intent(out)  :: keeprow(nrow)
  !=====
  integer  :: pstate, qstate, rstate, ilo, ihi, ncell
  real(dp) :: omega
  !=====

  ! Frequencies needed by the residue terms are |(e_p+e_q)/2 - e_r|, row point i sits at i * dstep
  keeprow(:) = .FALSE.
  ncell = INT( window / dstep ) + 1
  do rstate=1, nstate
    do qstate=1, nstate
      do pstate=1, qstate
        omega = ABS( 0.5_dp * (ee(pstate) + ee(qstate)) - ee(rstate) )
        ilo = MAX(1, INT( omega / dstep ) - ncell + 1)
        ihi = MIN(nrow, INT( omega / dstep ) + ncell)
        if( ilo <= ihi ) keeprow(ilo:ihi) = .TRUE.
      end do
    end do
  end do

end subroutine srg_select_row


!=========================================================================
subroutine SYSTEM_CLOCK_WALL(tt)
  real(dp), intent(out) :: tt
  !=====
  integer(kind=8) :: count_now, count_rate
  !=====

  call SYSTEM_CLOCK(count_now, count_rate)
  tt = REAL(count_now, dp) / REAL(count_rate, dp)

end subroutine SYSTEM_CLOCK_WALL


end module m_gw_selfenergy_srg
