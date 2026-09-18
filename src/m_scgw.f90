!=========================================================================
! This file is part of MOLGW.
! Author: Fabien Bruneval
!
! This file contains
! the finite-temperature, fully self-consistent GW method (scGW), solved
! in the fixed restricted molecular-orbital basis of the reference mean
! field (HF or global hybrid; "G_HF" below denotes that reference G),
! formulated in terms of dG = G - G_HF and using the intermediate
! representation (IR) with
! sparse sampling (sparse-ir library, see m_sparse_ir_tools) for all
! imaginary-time / Matsubara storage and transforms.
!
! Restrictions of this first implementation:
!   * restricted closed-shell reference only (nspin=1)
!   * HF or global-hybrid starting point (no range-separated hybrids)
!   * MPI poorman
!
! Conventions (spatial orbitals, restricted / closed shell)
! -----------------------------------------------------------------------
! G(tau)      = -<T c(tau) c^+(0)>,  tau in (0,beta),  G(tau+beta) = -G(tau)
! G_HF,p(tau) = -(1-f_p) e^{-(eps_p-mu) tau},   f = Fermi function
! G_HF,p(iw_n)= 1 / (iw_n + mu - eps_p)
! RI integrals: (pq|rs) = sum_P B[P,p,q] B[P,r,s]  (Coulomb metric absorbed
!               in B; B is exactly eri_3center_mo_t(p,q,P,:) from m_eri_ao_mo)
! Pi_PQ(tau)  = -2 sum_{pqrs} B_Ppq G_qr(tau) G_sp(beta-tau) B_Qrs
!               (spin-summed RPA bubble; G(-tau) = -G(beta-tau) supplies
!               the sign)
! Wc(inu)     = (1 - Pi(inu))^{-1} Pi(inu)      ("dressed" W_c = v^1/2...v^1/2)
! Sigma_c(tau)= - sum_{PQ,rs} B_Ppr G_rs(tau) Wc_PQ(tau) B_Qsq  (per spin)
! Dyson (solved for dG directly, keeps the exact 1/(iw)^2 tail):
!   dG(iw) = [1 - G_HF(iw) M(iw)]^{-1} G_HF(iw) M(iw) G_HF(iw),
!   M(iw)  = (Sigma_x - Vxc) + dF + Sigma_c(iw)
!   Sigma_x - Vxc = <p| F[gamma0] - H_ref |q>: the static correction from the
!            reference (generalized KS) Hamiltonian H_ref to the full-exchange
!            Fock operator F[gamma0] of the reference density gamma0 (exactly
!            zero for an HF reference); dF = F[gamma] - F[gamma0] = veff[gamma - gamma0]
! Density:  gamma = -2 G(tau -> beta^-) = diag(2 f(energy-mu)) - 2 dG(beta)
! Energy:   E = E_nuc + Tr[h gamma] + 1/2 Tr[gamma veff(gamma)] + Ec_GM
!   Ec_GM = (1/beta) sum_n Tr[Sigma_c(iw_n) G(iw_n)]
!         = -sum_l p_l Tr[S_l G_l]   (IR coefficients; p_l = parity of u_l
!                                     under tau -> beta - tau)
! Optional Luttinger-Ward diagnostic (scgw_lw='yes'), see scgw_lw_energy:
!   Omega = E_nuc - Tr ln[-G^{-1}] - Tr[Sigma G] + Phi_Hx[G] + Phi_c[G]
!   Phi_c = 1/(2 beta) sum_nu Tr[ ln(1 - Pi(inu)) + Pi(inu) ]
!   E_LW  = Omega + mu N   (the T*S term is dropped)
!
! Every physical tau/Matsubara-dependent quantity (G, Pi, Wc, Sigma_c, and
! their IR coefficients) is stored with its two MO/auxiliary indices FIRST
! and the sampling/IR-coefficient index LAST: array(:,:,ipoint). Since
! Fortran is column-major (the first index is the fastest-varying one),
! a fixed-ipoint section is then a genuinely contiguous submatrix, usable
! directly by DGEMM with no copy -- the same convention as eri_3center_mo_t
! in m_eri_ao_mo. Only the raw sparse-ir sampling-point arrays (tauf, taub,
! iwf, ...) and the u_l(tau) evaluation matrices from sir_eval_u (which
! follow spir_funcs_batch_eval's own fixed (point,func) layout) keep the
! point axis first.
!
!=========================================================================
#include "molgw.h"
module m_scgw
  use m_definitions
  use m_warning
#if defined(HAVE_SPARSE_IR)
  use, intrinsic :: ISO_C_BINDING
  use m_timing
  use m_memory, only: clean_allocate, clean_deallocate
  use m_mpi, only: world, poorman, is_iomaster
  use m_inputparam, only: nspin, has_auxil_basis, calc_type, mpi_poorman_, print_density_matrix_, spin_fact, &
                           scgw_beta, scgw_ir_eps, scgw_wmax_fact, scgw_maxiter, scgw_mixing, scgw_e_tol, &
                           ieta, nomega_sigma, step_sigma, selfenergy_state_range, scgw_diis_history, print_yaml_, unit_yaml, &
                           scgw_lw_
  use m_linear_algebra, only: invert, diagonalize, diagonalize_wo_vectors
  use m_numerical_tools, only: pade
  use m_hamiltonian_tools, only: h_ao_to_mo, p_mo_to_ao
  use m_eri_ao_mo, only: eri_3center_mo_t, calculate_eri_3center_mo_t, destroy_eri_3center_mo_t
  use m_scalapack, only: NUMROC, NDEL, INDXL2G, first_row, first_col
  use m_sparse_ir_tools
#endif

  implicit none
  private


#if defined(HAVE_SPARSE_IR)
  logical, parameter  :: scgw_verbosity=.FALSE.
  integer, parameter  :: MAXBISSECTIONS  = 100       ! max number of bissections to enforce the number of electrons
  real(dp), parameter :: scgw_mu_xtol   = 1.0e-7_dp ! chemical-potential bisection tolerance

  ! Dedicated BLACS context, private to this module: a 1 x world%nproc
  ! "column-only" process grid with block size 1, set up by
  ! scgw_init_blacs_grid(). Kept separate from m_scalapack's own shared
  ! cntxt_cd (never used in this module) so that scGW's column
  ! distribution (all world%nproc tasks, matching poorman) never depends
  ! on how the rest of MOLGW happens to have set up its own SCALAPACK
  ! grids.
  integer :: cntxt_scgw
  integer :: nprow_scgw, npcol_scgw, iprow_scgw, ipcol_scgw

  ! DIIS (Pulay) history for the scGW fixed-point iteration x -> F(x), with
  ! x = (dF, Sigma_c(iw)). Every stored input x_i comes with its residual
  ! r_i = F(x_i) - x_i. Circular buffer of nhist_max slots; nstored counts
  ! how many iterations were pushed since the last (re)start.
  type scgw_diis_t
    integer                  :: nhist_max = 0
    integer                  :: nstored   = 0
    real(dp), allocatable    :: df_in(:, :, :)      ! nstate x nstate x nhist_max
    real(dp), allocatable    :: df_res(:, :, :)     ! nstate x nstate x nhist_max
    complex(dp), allocatable :: sc_in(:, :, :, :)   ! nstate x nstate x nwf x nhist_max
    complex(dp), allocatable :: sc_res(:, :, :, :)  ! nstate x nstate x nwf x nhist_max
  end type scgw_diis_t
#endif

  public :: calculate_scgw

contains


#if defined(HAVE_SPARSE_IR)
!=========================================================================
! Full scGW implementation: only compiled in when MOLGW is built with
! sparse-ir support (SPARSEIR_ROOT set and -DHAVE_SPARSE_IR in CPPFLAGS,
! see my_machine.arch and src/Makefile). Otherwise, the trivial call-die
! stub at the bottom of this file (#else branch) is compiled instead, so
! that MOLGW as a whole never requires libsparse_ir_capi to be installed
! unless scGW is actually going to be used.
!=========================================================================
subroutine calculate_scgw(occupation, energy, c_matrix, &
                          hamiltonian_kinetic, hamiltonian_nucleus, hamiltonian_fock, nuc_nuc, escgw)
  real(dp), intent(in)  :: occupation(:, :), energy(:, :)
  real(dp), intent(in)  :: c_matrix(:, :, :)
  real(dp), intent(in)  :: hamiltonian_kinetic(:, :), hamiltonian_nucleus(:, :)
  real(dp), intent(in)  :: hamiltonian_fock(:, :, :)   ! Fock operator with FULL exchange, built from the reference density
  real(dp), intent(in)  :: nuc_nuc
  real(dp), intent(out) :: escgw
  !=====
  ! molecule / reference HF
  integer               :: nbf, nstate, naux, nocc
  real(dp), allocatable :: h_ao_core(:, :), h_mo3(:, :, :)
  real(dp), allocatable :: h_mo(:, :), p_matrix_mo_hf0(:, :), p_matrix_mo(:, :)
  real(dp), allocatable :: df(:, :), veff_gamma(:, :), veff_dgamma(:, :), conv(:, :)
  real(dp), allocatable :: sx_m_vxc(:, :), dstat(:, :)
  real(dp)              :: nelec, e_hf, e_tot, e_old, ec, ds, decay, ekin, enuc
  integer               :: pstate, istate, iscf, ibisect, iw
  logical               :: converged
  !
  ! IR bases and sparse sampling grids
  real(dp)                :: wmax
  type(C_PTR)             :: kernel, sve, basis_f, basis_b, funcs_uf, funcs_ub
  type(C_PTR)             :: samp_tauf, samp_matsuf, samp_taub, samp_matsub
  integer(C_INT)          :: status, lf, lb, ntauf, ntauf_local, ntaub, nwf, nwb, nwb_local
  real(dp), allocatable   :: tauf(:), taub(:), betataub(:), betataub_safe(:), betataub_sign(:)
  integer(C_INT64_T), allocatable :: nfidx(:), nbidx(:)
  complex(dp), allocatable :: iwf(:), iwb(:)
  real(dp), allocatable    :: uf_tauf(:, :), uf_taub(:, :), uf_taubr(:, :), uf_beta(:), ub_tauf(:, :)
  real(dp), allocatable    :: uf_beta_mat(:, :)
  real(dp)                 :: beta_pt(1)
  real(dp), allocatable    :: par(:)
  real(dp), allocatable    :: ub_zero(:, :)
  real(dp)                 :: omega_lw, phi_c, e_lw
  !
  ! self-consistency loop working arrays: all (n2,n2,npts) -- see the
  ! module header for why.
  complex(dp), allocatable :: sc_iw(:, :, :), sc_iw_new(:, :, :)
  real(dp), allocatable    :: cf(:, :, :), dgam(:, :)
  real(dp), allocatable    :: gtf(:, :, :), gtb(:, :, :), gtbr(:, :, :)
  real(dp), allocatable    :: ghf_tauf(:, :), ghf_taub(:, :), ghf_taubr(:, :)
  real(dp), allocatable    :: pi_iv(:, :, :)
  real(dp), allocatable    :: wc_tf(:, :, :)
  real(dp)                :: mu, mu_lo, mu_hi, f_lo, f_hi, f_mid
  type(scgw_diis_t)       :: diis
  !=====

  write(stdout, '(/,1x,a)') '=================================================='
  write(stdout, '(1x,a)')   'Finite-temperature self-consistent GW (scGW)'
  write(stdout, '(1x,a)')   'IR / sparse-ir formulation, restricted HF or global-hybrid reference'
  write(stdout, '(1x,a,/)') '=================================================='

  if( nspin /= 1 ) call die('calculate_scgw: scGW is only implemented for nspin=1 (restricted, closed-shell)')
  if( .NOT. has_auxil_basis ) call die('calculate_scgw: scGW requires an auxiliary basis (RI approximation)')
  if( calc_type%need_exchange_lr ) then
    call die('calculate_scgw: scGW is not implemented for range-separated hybrid starting points')
  end if
  ! scGW parallelizes exclusively via the poorman MPI scheme (round-robin
  ! independent tau/frequency loops + poorman%sum reductions); without
  ! mpi_poorman='yes', poorman%nproc stays 1 for every task (see
  ! init_mpi_other_communicators in m_mpi.f90), so every MPI task would
  ! silently redundantly repeat the exact same full calculation instead of
  ! sharing the work.
  if( world%nproc > 1 .AND. .NOT. mpi_poorman_ ) then
    call die('calculate_scgw: scGW only parallelizes over MPI tasks via the poorman scheme; ' // &
             'set mpi_poorman=''yes'' when running with more than one MPI task')
  end if

  ! Initialize BLACS/Scalapack context
  call scgw_init_blacs_grid()

  call timer_scgw%start()

  !
  ! 1. molecule and reference HF
  !
  nbf    = SIZE(c_matrix, DIM=1)
  nstate = SIZE(c_matrix, DIM=2)

  nocc = 0
  do istate=1, nstate
    if( occupation(istate, 1) > completely_empty ) nocc = istate
  end do
  nelec = SUM(occupation(:, :))

  allocate(h_ao_core(nbf, nbf), h_mo3(nstate, nstate, 1), h_mo(nstate, nstate))
  h_ao_core(:, :) = hamiltonian_kinetic(:, :) + hamiltonian_nucleus(:, :)
  call h_ao_to_mo(c_matrix, h_ao_core, h_mo3)
  h_mo(:, :) = h_mo3(:, :, 1)

  !
  ! Static correction Sigma_x - Vxc = <p| F[gamma0] - H_ref |q> from the reference
  ! Hamiltonian to the full-exchange Fock operator of the reference density
  ! (H_ref is diagonal in its own MOs: <p|H_ref|q> = egks_p delta_pq).
  ! Identically zero for an HF reference.
  !
  allocate(sx_m_vxc(nstate, nstate), dstat(nstate, nstate))
  call h_ao_to_mo(c_matrix, hamiltonian_fock(:, :, 1), h_mo3)
  sx_m_vxc(:, :) = h_mo3(:, :, 1)
  do istate=1, nstate
    sx_m_vxc(istate, istate) = sx_m_vxc(istate, istate) - energy(istate, 1)
  end do
  deallocate(h_ao_core, h_mo3)

  allocate(p_matrix_mo_hf0(nstate, nstate))
  p_matrix_mo_hf0(:, :) = 0.0_dp
  do istate=1, nstate
    p_matrix_mo_hf0(istate, istate) = occupation(istate, 1)
  end do

  write(stdout, '(1x,a,i6,4x,a,i6,4x,a,f10.4)') 'nmo = ', nstate, 'nocc = ', nocc, 'gap (eV) = ', &
                                                 (energy(MIN(nocc+1, nstate), 1) - energy(MAX(nocc, 1), 1)) * Ha_eV

  call timer_scgw_setup%start()

  !
  ! 2. density-fitted MO integrals B[P,p,q] (exactly eri_3center_mo_t(p,q,P,:),
  !    stored with the auxiliary index LAST for contiguous (nstate,nstate)
  !    submatrices -- see the eri_3center_mo_t declaration in m_eri_ao_mo)
  !
  call calculate_eri_3center_mo_t(c_matrix, 1, nstate, 1, nstate, only_one_spin=.TRUE.)
  naux = SIZE(eri_3center_mo_t, DIM=3)
  write(stdout, '(1x,a,i6)') 'RI: naux = ', naux

  !
  ! 3. IR bases and sparse sampling grids
  !
  wmax = scgw_wmax_fact * ( MAXVAL(energy(:, 1)) - MINVAL(energy(:, 1)) )

  kernel = spir_logistic_kernel_new(scgw_beta*wmax, status)
  call sparseir_check(status, 'spir_logistic_kernel_new')

  sve = spir_sve_result_new(kernel, scgw_ir_eps, -1_C_INT, -1_C_INT, IR_TWORK_AUTO, status)
  call sparseir_check(status, 'spir_sve_result_new')

  basis_f = spir_basis_new(IR_STATISTICS_FERMIONIC, scgw_beta, wmax, scgw_ir_eps, kernel, sve, -1_C_INT, status)
  call sparseir_check(status, 'spir_basis_new (fermionic)')
  basis_b = spir_basis_new(IR_STATISTICS_BOSONIC, scgw_beta, wmax, scgw_ir_eps, kernel, sve, -1_C_INT, status)
  call sparseir_check(status, 'spir_basis_new (bosonic)')

  status = spir_basis_get_size(basis_f, lf)
  call sparseir_check(status, 'spir_basis_get_size (fermionic)')
  status = spir_basis_get_size(basis_b, lb)
  call sparseir_check(status, 'spir_basis_get_size (bosonic)')

  funcs_uf = spir_basis_get_u(basis_f, status)
  call sparseir_check(status, 'spir_basis_get_u (fermionic)')
  funcs_ub = spir_basis_get_u(basis_b, status)
  call sparseir_check(status, 'spir_basis_get_u (bosonic)')

  ! library-recommended (default) sparse sampling points
  status = spir_basis_get_n_default_taus(basis_f, ntauf)
  call sparseir_check(status, 'n_default_taus (fermionic)')
  allocate(tauf(ntauf))
  status = spir_basis_get_default_taus(basis_f, tauf)
  call sparseir_check(status, 'default_taus (fermionic)')

  status = spir_basis_get_n_default_taus(basis_b, ntaub)
  call sparseir_check(status, 'n_default_taus (bosonic)')
  allocate(taub(ntaub), betataub(ntaub), betataub_safe(ntaub), betataub_sign(ntaub))
  status = spir_basis_get_default_taus(basis_b, taub)
  call sparseir_check(status, 'default_taus (bosonic)')
  ! taub lies in [-beta,beta], so betataub = beta - taub lies in [0,2*beta]:
  ! reduce it to the fundamental domain (with its fermionic sign) before
  ! handing it to spir_funcs_batch_eval, which only accepts [-beta,beta].
  betataub(:) = scgw_beta - taub(:)
  call scgw_reduce_tau_fermionic(betataub, betataub_safe, betataub_sign)

  status = spir_basis_get_n_default_matsus(basis_f, .FALSE._C_BOOL, nwf)
  call sparseir_check(status, 'n_default_matsus (fermionic)')
  allocate(nfidx(nwf), iwf(nwf))
  status = spir_basis_get_default_matsus(basis_f, .FALSE._C_BOOL, nfidx)
  call sparseir_check(status, 'default_matsus (fermionic)')
  iwf(:) = CMPLX(0.0_dp, pi*REAL(nfidx(:), dp)/scgw_beta, dp)

  status = spir_basis_get_n_default_matsus(basis_b, .FALSE._C_BOOL, nwb)
  call sparseir_check(status, 'n_default_matsus (bosonic)')
  allocate(nbidx(nwb), iwb(nwb))
  status = spir_basis_get_default_matsus(basis_b, .FALSE._C_BOOL, nbidx)
  call sparseir_check(status, 'default_matsus (bosonic)')
  iwb(:) = CMPLX(0.0_dp, pi*REAL(nbidx(:), dp)/scgw_beta, dp)

  samp_tauf   = spir_tau_sampling_new(basis_f, ntauf, tauf, status)
  call sparseir_check(status, 'spir_tau_sampling_new (fermionic)')
  samp_matsuf = spir_matsu_sampling_new(basis_f, .FALSE._C_BOOL, nwf, nfidx, status)
  call sparseir_check(status, 'spir_matsu_sampling_new (fermionic)')
  samp_taub   = spir_tau_sampling_new(basis_b, ntaub, taub, status)
  call sparseir_check(status, 'spir_tau_sampling_new (bosonic)')
  samp_matsub = spir_matsu_sampling_new(basis_b, .FALSE._C_BOOL, nwb, nbidx, status)
  call sparseir_check(status, 'spir_matsu_sampling_new (bosonic)')

  write(stdout, '(1x,a,i4)') 'Number of fermionic times:       ', ntauf
  write(stdout, '(1x,a,i4)') 'Number of bosonic times:         ', ntaub
  write(stdout, '(1x,a,i4)') 'Number of fermionic frequencies: ', nwf
  write(stdout, '(1x,a,i4)') 'Number of bosonic frequencies:   ', nwb

  write(stdout, '(/,1x,a)') 'Fermionic Matsubara frequencies i*omega_n = i*pi*n/beta (Ha):'
  do iw=1, nwf
    write(stdout, '(5x,a,i8,4x,a,f14.4)') 'n = ', nfidx(iw), 'omega_n = ', iwf(iw)%im
  end do

  write(stdout, '(/,1x,a)') 'Bosonic Matsubara frequencies i*nu_n = i*pi*n/beta (Ha):'
  do iw=1, nwb
    write(stdout, '(5x,a,i8,4x,a,f14.4)') 'n = ', nbidx(iw), 'nu_n    = ', iwb(iw)%im
  end do
  write(stdout, *)

  ! basis functions u_l evaluated on the various tau grids.
  ! NOTE: spir_funcs_batch_eval, unlike the spir_sampling_* fit/eval family,
  ! returns COLUMN_MAJOR output as (point, func) and NOT (func, point): the
  ! sampling-point axis comes first. sir_eval_u below follows that layout.
  allocate(uf_tauf(ntauf, lf), uf_taub(ntaub, lf), uf_taubr(ntaub, lf), uf_beta(lf), ub_tauf(ntauf, lb))
  call sir_eval_u(funcs_uf, tauf, uf_tauf)
  call sir_eval_u(funcs_uf, taub, uf_taub)
  call sir_eval_u(funcs_uf, betataub_safe, uf_taubr)
  uf_taubr(:, :) = uf_taubr(:, :) * SPREAD(betataub_sign(:), DIM=2, NCOPIES=lf)
  call sir_eval_u(funcs_ub, tauf, ub_tauf)

  allocate(uf_beta_mat(1, lf))
  beta_pt(1) = scgw_beta
  call sir_eval_u(funcs_uf, beta_pt, uf_beta_mat)
  uf_beta(:) = uf_beta_mat(1, :)
  deallocate(uf_beta_mat)

  ! parity p_l of u_l under tau -> beta - tau (needed for the GM energy)
  allocate(par(lf))
  call scgw_compute_parity(funcs_uf, par)

  ! bosonic u_l(tau=0), only needed by the Luttinger-Ward Phi_c
  if( scgw_lw_ ) then
    allocate(ub_zero(1, lb))
    beta_pt(1) = 0.0_dp
    call sir_eval_u(funcs_ub, beta_pt, ub_zero)
  end if

  write(stdout, '(1x,a,f8.1,4x,a,i0,4x,a,i0)') 'IR: Lambda = ', scgw_beta * wmax, 'L_F = ', lf, 'L_B = ', lb

  call timer_scgw_setup%stop()

  !
  ! 4. allocate the self-consistency loop working arrays
  !
  allocate(df(nstate, nstate), p_matrix_mo(nstate, nstate), veff_gamma(nstate, nstate), veff_dgamma(nstate, nstate))
  allocate(conv(nstate, nstate))
  allocate(dgam(nstate, nstate))
  allocate(ghf_tauf(ntauf, nstate), ghf_taub(ntaub, nstate), ghf_taubr(ntaub, nstate))

  ! The large (n2, n2, npts)-shaped working arrays are memory-tracked with
  ! clean_allocate/clean_deallocate: unlike the small nstate x nstate or
  ! naux x naux matrices above, their footprint scales with the IR-basis
  ! size and the number of tau/Matsubara sampling points, and can become
  ! significant for larger molecules or tighter scgw_ir_eps.
  call clean_allocate('scGW dG(iw)', sc_iw, nstate, nstate, nwf)
  call clean_allocate('scGW dG(iw) new', sc_iw_new, nstate, nstate, nwf)
  call clean_allocate('scGW dG IR coefficients', cf, nstate, nstate, lf)
  call clean_allocate('scGW G(tau_F)', gtf, nstate, nstate, ntauf)
  call clean_allocate('scGW G(tau_B)', gtb, nstate, nstate, ntaub)
  call clean_allocate('scGW G(beta-tau_B)', gtbr, nstate, nstate, ntaub)
  nwb_local = scgw_numroc(nwb)
  call clean_allocate('scGW Pi(inu)', pi_iv, naux, naux, MAX(nwb_local, 1))  ! distributed by nwb
  ntauf_local = scgw_numroc(ntauf)
  call clean_allocate('scGW Wc(tau_F)', wc_tf, naux, naux, MAX(ntauf_local, 1))  ! distributed by ntauf


  df(:, :)    = 0.0_dp
  sc_iw(:, :, :) = (0.0_dp, 0.0_dp)
  call scgw_diis_init(diis, scgw_diis_history, nstate, nwf)
  cf(:, :, :) = 0.0_dp
  dgam(:, :)  = 0.0_dp
  ! static part of M: Sigma_x - Vxc plus the mixed Hartree-Fock update dF
  dstat(:, :) = df(:, :) + sx_m_vxc(:, :)

  call scgw_veff_mo(eri_3center_mo_t(:, :, :, 1), p_matrix_mo_hf0, veff_gamma)
  e_hf = nuc_nuc + scgw_trace_matmul(h_mo, p_matrix_mo_hf0) + 0.5_dp*scgw_trace_matmul(veff_gamma, p_matrix_mo_hf0)
  write(stdout, '(1x,a,f16.8,/)') 'Reference energy (HF functional of the reference density) (Ha): ', e_hf
  e_old = e_hf
  e_tot = e_hf

  !
  ! 5. self-consistency loop
  !
  converged = .FALSE.
  do iscf=1, scgw_maxiter

    call timer_scgw_dyson%start()

    !
    ! chemical potential: Tr gamma = nelec (smooth at finite T), by bisection
    ! (cf, dgam are updated as a side effect of every scgw_nelec_residual()
    ! call)
    !
    mu_lo = MINVAL(energy(:, 1)) - 2.0_dp
    mu_hi = MAXVAL(energy(:, 1)) + 2.0_dp
    f_lo = scgw_nelec_residual(mu_lo, energy, iwf, dstat, sc_iw, samp_matsuf, uf_beta, nelec, cf, dgam)
    f_hi = scgw_nelec_residual(mu_hi, energy, iwf, dstat, sc_iw, samp_matsuf, uf_beta, nelec, cf, dgam)
    if( f_lo * f_hi > 0.0_dp ) call die('calculate_scgw: chemical potential search interval does not bracket a root')
    do ibisect=1, MAXBISSECTIONS
      mu = 0.5_dp * (mu_lo + mu_hi)
      f_mid = scgw_nelec_residual(mu, energy, iwf, dstat, sc_iw, samp_matsuf, uf_beta, nelec, cf, dgam)
      if( f_lo * f_mid <= 0.0_dp ) then
        mu_hi = mu
        f_hi  = f_mid
      else
        mu_lo = mu
        f_lo  = f_mid
      end if
      if( ABS(mu_hi - mu_lo) < scgw_mu_xtol ) exit
    end do

    p_matrix_mo(:, :) = 0.0_dp
    do pstate=1, nstate
      p_matrix_mo(pstate, pstate) = spin_fact * scgw_fermi(energy(pstate, 1)-mu)
    end do
    p_matrix_mo(:, :) = p_matrix_mo(:, :) + dgam(:, :)

    !
    ! static (Hartree + exchange) update, exact in the correlated density
    !
    call scgw_veff_mo(eri_3center_mo_t(:, :, :, 1), p_matrix_mo - p_matrix_mo_hf0, veff_dgamma)

    !
    ! G on the tau grids: G = G_HF + dG
    !
    call scgw_g_hf_tau(tauf, mu, energy, ghf_tauf)
    call scgw_g_hf_tau(taub, mu, energy, ghf_taub)
    call scgw_g_hf_tau(betataub, mu, energy, ghf_taubr)
    call scgw_tau_from_coeffs(uf_tauf, cf, gtf)
    call scgw_tau_from_coeffs(uf_taub, cf, gtb)
    call scgw_tau_from_coeffs(uf_taubr, cf, gtbr)
    do pstate=1, nstate
      gtf(pstate, pstate, :)  = gtf(pstate, pstate, :)  + ghf_tauf(:, pstate)
      gtb(pstate, pstate, :)  = gtb(pstate, pstate, :)  + ghf_taub(:, pstate)
      gtbr(pstate, pstate, :) = gtbr(pstate, pstate, :) + ghf_taubr(:, pstate)
    end do

    call timer_scgw_dyson%stop()

    !
    ! Polarizability Pi(tau_B), transform to bosonic i*nu
    !
    call scgw_polarizability_tau(eri_3center_mo_t(:, :, :, 1), gtb, gtbr, basis_b, samp_taub, samp_matsub, pi_iv)

    !
    ! Screened interaction Wc(inu) = (1-Pi)^{-1} Pi, back to tau
    ! SCALAPACK distribution of nwb (inside)
    !
    call scgw_screened_w_tau(pi_iv, samp_matsub, ub_tauf, wc_tf)


    !
    ! Self-energy Sigma_c(tau_F) = -G(tau) Wc(tau), to iw
    !
    call scgw_selfenergy_tau(eri_3center_mo_t(:, :, :, 1), gtf, wc_tf, samp_tauf, samp_matsuf, par, sc_iw_new, ec, conv)

    !
    ! Luttinger-Ward functional (optional diagnostic): must be evaluated
    ! with the INPUT (dstat, sc_iw) that generated G, i.e. before mixing
    !
    if( scgw_lw_ ) then
      call scgw_lw_energy(mu, energy, h_mo, dstat, sc_iw, iwf, p_matrix_mo, gtf, pi_iv, &
                          samp_tauf, samp_matsuf, samp_matsub, uf_beta, ub_zero, par, omega_lw, phi_c)
    end if

    ! Change in sigma(iw) 
    ds = MAXVAL(ABS(sc_iw_new(:, :, :) - sc_iw(:, :, :)))
    ! Joint update of the static part dF and of sigma(iw): both outputs
    ! (veff_dgamma, sc_iw_new) depend only on the input (df, sc_iw) of this
    ! iteration, so they are mixed together (DIIS, or linear mixing if
    ! scgw_diis_history <= 1)
    call scgw_diis_mix(diis, df, veff_dgamma, sc_iw, sc_iw_new)
    dstat(:, :) = df(:, :) + sx_m_vxc(:, :)

    call timer_scgw_energy%start()

    call scgw_veff_mo(eri_3center_mo_t(:, :, :, 1), p_matrix_mo, veff_gamma)
    e_tot = nuc_nuc + scgw_trace_matmul(h_mo, p_matrix_mo) + 0.5_dp * scgw_trace_matmul(veff_gamma, p_matrix_mo) + ec

    decay = MAXVAL(ABS(cf(:, :, lf))) / MAX(MAXVAL(ABS(cf(:, :, 1))), 1.0e-300_dp)

    call timer_scgw_energy%stop()

    write(stdout, '(1x,a,i3,2x,a,f16.8,2x,a,f14.6,2x,a,f10.4,2x,a,es10.2,2x,a,es10.2)') &
      'scGW it=', iscf, 'E total(Ha):', e_tot, 'Ec (Ha):', ec, 'mu (eV):', mu * Ha_eV, '|dSigma|=', ds, 'IR-decay=', decay
    if( scgw_lw_ ) then
      ! Phi_Hx[G] = 1/2 Tr[gamma veff(gamma)] and mu N complete Omega + mu N
      e_lw = omega_lw + nuc_nuc + 0.5_dp * scgw_trace_matmul(veff_gamma, p_matrix_mo) + mu * nelec
      write(stdout, '(1x,a,i3,2x,a,f16.8,2x,a,f14.6,2x,a,es12.4)') &
        'scGW it=', iscf, 'E LW   (Ha):', e_lw, 'Phi_c (Ha):', phi_c, 'E GM - E LW (Ha):', e_tot - e_lw
    end if

    if( ABS(e_tot - e_old) < scgw_e_tol ) then
      converged = .TRUE.
      write(stdout, '(1x,a,/)') 'scGW cycle converged.'
      exit
    end if
    e_old = e_tot

  end do

  deallocate(h_mo)

  if( .NOT. converged ) call issue_warning('calculate_scgw: scGW cycle did NOT converge within scgw_maxiter iterations')

  write(stdout, '(1x,a,f16.8)')   'HF energy with input density matrix (Ha): ', e_hf
  write(stdout, '(1x,a,f16.8)')   'HF energy with scGW  density matrix (Ha): ', e_tot - ec
  write(stdout, '(1x,a,f16.8)')   'GM correlation     (Ha): ', ec
  write(stdout, '(1x,a,f16.8,/)') 'scGW total energy  (Ha): ', e_tot
  if( scgw_lw_ ) then
    write(stdout, '(1x,a,f16.8)')   'LW Phi_c           (Ha): ', phi_c
    write(stdout, '(1x,a,f16.8,/)') 'scGW LW energy     (Ha): ', e_lw
  end if

  if( print_yaml_ .AND. is_iomaster ) then

    allocate(h_ao_core(nbf, nbf), h_mo3(nstate, nstate, 1), h_mo(nstate, nstate))
    h_ao_core(:, :) = hamiltonian_kinetic(:, :)
    call h_ao_to_mo(c_matrix, h_ao_core, h_mo3)
    h_mo(:, :) = h_mo3(:, :, 1)
    ekin = scgw_trace_matmul(h_mo, p_matrix_mo)
    h_ao_core(:, :) = hamiltonian_nucleus(:, :)
    call h_ao_to_mo(c_matrix, h_ao_core, h_mo3)
    h_mo(:, :) = h_mo3(:, :, 1)
    enuc = scgw_trace_matmul(h_mo, p_matrix_mo)
    deallocate(h_ao_core, h_mo3, h_mo)

    if( converged ) then
      write(unit_yaml, '(/,a)') 'scgw is converged: True'
    else
      write(unit_yaml, '(/,a)') 'scgw is converged: False'
    end if
    write(unit_yaml, '(/,a)') 'scgw energy:'
    write(unit_yaml, '(4x,a)')            'unit: Ha'
    write(unit_yaml, '(4x,a,1x,es18.10)') 'total:               ', e_tot
    write(unit_yaml, '(4x,a,1x,es18.10)') 'total exx:           ', e_tot - ec
    write(unit_yaml, '(4x,a,1x,es18.10)') 'nucleus-nucleus:     ', nuc_nuc
    write(unit_yaml, '(4x,a,1x,es18.10)') 'kinetic:             ', ekin
    write(unit_yaml, '(4x,a,1x,es18.10)') 'electron-nucleus:    ', enuc
    write(unit_yaml, '(4x,a,1x,es18.10)') 'hartree+exchange:    ', e_tot - ec  - nuc_nuc - ekin - enuc
    write(unit_yaml, '(4x,a,1x,es18.10)') 'gm correlation:      ', ec
    if( scgw_lw_ ) then
      write(unit_yaml, '(4x,a,1x,es18.10)') 'luttinger-ward:      ', e_lw
      write(unit_yaml, '(4x,a,1x,es18.10)') 'lw phi_c:            ', phi_c
    end if
  end if

  !
  ! Post-processing uses quantities that are mutually consistent with the
  ! last Green's function G_n: gamma_n (p_matrix_mo), Sigma_c[G_n]
  ! (sc_iw_new, conv) and the static part F[gamma_n] - H_ref
  ! (veff_dgamma + sx_m_vxc) -- NOT the mixed/extrapolated next input
  ! (df, sc_iw), which may differ noticeably from them under DIIS
  !
  dstat(:, :) = veff_dgamma(:, :) + sx_m_vxc(:, :)
  call scgw_ekt(p_matrix_mo, dstat, energy, conv)

  call scgw_analytic_continuation(sc_iw_new, iwf, dstat, energy, mu, nocc)

  escgw = e_tot

  if( print_density_matrix_ ) then
    call scgw_dump_density_matrix(c_matrix, p_matrix_mo)
  end if

  !
  ! cleanup
  !
  call destroy_eri_3center_mo_t()

  call clean_deallocate('scGW dG(iw)', sc_iw)
  call clean_deallocate('scGW dG(iw) new', sc_iw_new)
  call scgw_diis_destroy(diis)
  call clean_deallocate('scGW dG IR coefficients', cf)
  call clean_deallocate('scGW G(tau_F)', gtf)
  call clean_deallocate('scGW G(tau_B)', gtb)
  call clean_deallocate('scGW G(beta-tau_B)', gtbr)
  call clean_deallocate('scGW Pi(inu)', pi_iv)
  call clean_deallocate('scGW Wc(tau_F)', wc_tf)
  if( ALLOCATED(ub_zero) ) deallocate(ub_zero)

  call spir_funcs_release(funcs_uf)
  call spir_funcs_release(funcs_ub)
  call spir_sampling_release(samp_tauf)
  call spir_sampling_release(samp_matsuf)
  call spir_sampling_release(samp_taub)
  call spir_sampling_release(samp_matsub)
  call spir_basis_release(basis_f)
  call spir_basis_release(basis_b)
  call spir_sve_result_release(sve)
  call spir_kernel_release(kernel)

  call scgw_destroy_blacs_grid()
  call timer_scgw%stop()

end subroutine calculate_scgw


!=========================================================================
! Luttinger-Ward functional of the Green's function G generated by the
! input self-energy (static part dstat, dynamic part Sigma_c = sc_iw):
!   G^{-1}(iw) = iw + mu - F - Sigma_c(iw),  F = diag(energy) + dstat
! (F - h is the full static self-energy on top of the core Hamiltonian h).
! With G_F = (iw + mu - F)^{-1}, the ln-term is split into an analytic part
! Omega_F and L(iw) = ln det[1 - G_F Sigma_c(iw)] = O(1/w^2) (no convergence
! factor). Since L(-iw) = L(iw)^*, the full Matsubara sum only needs the
! branch-free Re L = ln|det(iw + mu - F - Sigma_c)| - sum_p ln|iw + mu - eps_F,p|,
! a legitimate fermionic function, summed through its IR coefficients:
! (1/beta) sum_n f(iw_n) = -f(beta^-).
! Returned (spin-summed):
!   omega_part = Omega_F - 2/beta sum_n L - Tr[(F-h) gamma]
!                - 2/beta sum_n Tr[Sigma_c G] + Phi_c
! so that Omega = E_nuc + omega_part + 1/2 Tr[gamma veff(gamma)].
! Phi_c = 1/(2 beta) sum_nu Tr[ln(1-Pi) + Pi] is summed through its bosonic
! IR coefficients: (1/beta) sum_nu f(inu) = f(tau=0).
!=========================================================================
subroutine scgw_lw_energy(mu, energy, h_mo, dstat, sc_iw, iwf, p_matrix_mo, gtf, pi_iv, &
                          samp_tauf, samp_matsuf, samp_matsub, uf_beta, ub_zero, par, omega_part, phi_c)
  real(dp), intent(in)     :: mu
  real(dp), intent(in)     :: energy(:, :)
  real(dp), intent(in)     :: h_mo(:, :)
  real(dp), intent(in)     :: dstat(:, :)
  complex(dp), intent(in)  :: sc_iw(:, :, :)
  complex(dp), intent(in)  :: iwf(:)
  real(dp), intent(in)     :: p_matrix_mo(:, :)
  real(dp), intent(in)     :: gtf(:, :, :)
  real(dp), intent(in)     :: pi_iv(:, :, :)   ! naux x naux x nwb_local
  type(C_PTR), intent(in)  :: samp_tauf, samp_matsuf, samp_matsub
  real(dp), intent(in)     :: uf_beta(:)
  real(dp), intent(in)     :: ub_zero(:, :)    ! 1 x lb
  real(dp), intent(in)     :: par(:)
  real(dp), intent(out)    :: omega_part
  real(dp), intent(out)    :: phi_c
  !=====
  integer                  :: nstate, nwf, lf, lb, naux, nwb, nwb_local
  integer                  :: iw, iwb, iwb_local, pstate, iaux, il, info
  integer(C_INT)           :: status
  integer, allocatable     :: ipiv(:)
  real(dp)                 :: omega_f, sum_l, tr_sigc_g, tr_stat
  real(dp), allocatable    :: f_mat(:, :), eps_f(:)
  real(dp), allocatable    :: lndet(:), coef_1(:, :, :)
  real(dp), allocatable    :: cs_in(:, :, :), cg(:, :, :)
  real(dp), allocatable    :: amat_aux(:, :), phi_iv(:)
  complex(dp), allocatable :: amat(:, :), val_1(:, :, :)
  !=====

  call timer_scgw_lw%start()

  nstate = SIZE(energy, DIM=1)
  nwf    = SIZE(iwf)
  lf     = SIZE(par)
  lb     = SIZE(ub_zero, DIM=2)
  naux   = SIZE(pi_iv, DIM=1)

  !
  ! Static part: F = diag(energy) + dstat and its eigenvalues eps_F
  !
  allocate(f_mat(nstate, nstate), eps_f(nstate))
  f_mat(:, :) = dstat(:, :)
  do pstate=1, nstate
    f_mat(pstate, pstate) = f_mat(pstate, pstate) + energy(pstate, 1)
  end do
  ! Tr[(F - h) gamma]
  tr_stat = scgw_trace_matmul(f_mat - h_mo, p_matrix_mo)

  allocate(amat_aux(nstate, nstate))
  amat_aux(:, :) = f_mat(:, :)
  call diagonalize_wo_vectors(' ', amat_aux, eps_f)
  deallocate(amat_aux)

  omega_f = -spin_fact / scgw_beta * SUM(scgw_logaddexp0(-scgw_beta * (eps_f(:) - mu)))

  !
  ! Re L(iw_n) = ln|det(iw + mu - F - Sigma_c)| - sum_p ln|iw + mu - eps_F,p|
  !
  allocate(lndet(nwf), amat(nstate, nstate), ipiv(nstate))
  lndet(:) = 0.0_dp
  do iw=1, nwf
    if( MODULO(iw-1, poorman%nproc) /= poorman%rank ) cycle
    amat(:, :) = -f_mat(:, :) - sc_iw(:, :, iw)
    do pstate=1, nstate
      amat(pstate, pstate) = amat(pstate, pstate) + iwf(iw) + mu
    end do
    call ZGETRF(nstate, nstate, amat, nstate, ipiv, info)
    if( info < 0 ) call die('scgw_lw_energy: ZGETRF failed')
    do pstate=1, nstate
      lndet(iw) = lndet(iw) + LOG(ABS(amat(pstate, pstate))) - LOG(ABS(iwf(iw) + mu - eps_f(pstate)))
    end do
  end do
  call poorman%sum(lndet)
  deallocate(amat, ipiv, f_mat, eps_f)

  allocate(val_1(1, 1, nwf), coef_1(1, 1, lf))
  val_1(1, 1, :) = CMPLX(lndet(:), 0.0_dp, dp)
  call sir_fit_zd(samp_matsuf, val_1, coef_1)
  ! (1/beta) sum_n Re L(iw_n) = -L(beta^-)
  sum_l = -DOT_PRODUCT(uf_beta(:), coef_1(1, 1, :))
  deallocate(val_1, coef_1, lndet)

  !
  ! (1/beta) sum_n Tr[Sigma_c^in(iw_n) G(iw_n)] = -sum_l p_l Tr[S_l G_l]
  ! (with the INPUT Sigma_c, unlike the Galitskii-Migdal ec)
  !
  allocate(cs_in(nstate, nstate, lf), cg(nstate, nstate, lf))
  call sir_fit_zd(samp_matsuf, sc_iw, cs_in)
  call sir_fit_dd(samp_tauf, gtf, cg)
  tr_sigc_g = 0.0_dp
  do il=1, lf
    tr_sigc_g = tr_sigc_g - par(il) * SUM(cs_in(:, :, il) * TRANSPOSE(cg(:, :, il)))
  end do
  deallocate(cs_in, cg)

  !
  ! Phi_c: f(inu) = ln det(1 - Pi(inu)) + Tr[Pi(inu)] (real, even in nu),
  ! pi_iv is memory-distributed by nwb over cntxt_scgw
  !
  status = spir_sampling_get_npoints(samp_matsub, nwb)
  call sparseir_check(status, 'spir_sampling_get_npoints (bosonic)')
  nwb_local = scgw_numroc(nwb)

  allocate(phi_iv(nwb), amat_aux(naux, naux), ipiv(naux))
  phi_iv(:) = 0.0_dp
  do iwb_local=1, nwb_local
    iwb = scgw_indxl2g(iwb_local)
    amat_aux(:, :) = -pi_iv(:, :, iwb_local)
    do iaux=1, naux
      amat_aux(iaux, iaux) = amat_aux(iaux, iaux) + 1.0_dp
      phi_iv(iwb) = phi_iv(iwb) + pi_iv(iaux, iaux, iwb_local)
    end do
    call DGETRF(naux, naux, amat_aux, naux, ipiv, info)
    if( info /= 0 ) call die('scgw_lw_energy: DGETRF failed on 1 - Pi')
    do iaux=1, naux
      phi_iv(iwb) = phi_iv(iwb) + LOG(ABS(amat_aux(iaux, iaux)))
    end do
  end do
  call world%sum(phi_iv)
  deallocate(amat_aux, ipiv)

  allocate(val_1(1, 1, nwb), coef_1(1, 1, lb))
  val_1(1, 1, :) = CMPLX(phi_iv(:), 0.0_dp, dp)
  call sir_fit_zd(samp_matsub, val_1, coef_1)
  phi_c = 0.5_dp * DOT_PRODUCT(ub_zero(1, :), coef_1(1, 1, :))
  deallocate(val_1, coef_1, phi_iv)

  omega_part = omega_f - spin_fact * sum_l - tr_stat - spin_fact * tr_sigc_g + phi_c

  call timer_scgw_lw%stop()

end subroutine scgw_lw_energy


!=========================================================================
! DIIS (Pulay) mixing for the scGW fixed-point iteration x -> F(x), with
! x = (dF, Sigma_c(iw)) and F(x) = (veff[gamma - gamma0], Sigma_c^new(iw)).
!
! Given the stored inputs x_i and residuals r_i = F(x_i) - x_i, the
! coefficients c_i minimize |sum_i c_i r_i|^2 under sum_i c_i = 1, with the
! real inner product
!   <r_i|r_j> = sum_pq dF_res,i dF_res,j + sum_pq,w Re[ conjg(S_res,i) S_res,j ]
! (real coefficients preserve Sigma_c(-iw) = Sigma_c(iw)^*), and the next
! input is the damped extrapolation
!   x_new = sum_i c_i ( x_i + scgw_mixing * r_i ).
! With a single stored vector this is exactly linear mixing. If the DIIS
! linear system is singular, the step falls back to linear mixing on the
! newest vector and the history is restarted.
!=========================================================================
subroutine scgw_diis_init(diis, nhist_max, nstate, nwf)
  type(scgw_diis_t), intent(inout) :: diis
  integer, intent(in)              :: nhist_max, nstate, nwf
  !=====

  diis%nhist_max = MAX(nhist_max, 1)
  diis%nstored   = 0
  if( diis%nhist_max == 1 ) then
    write(stdout, '(1x,a,f8.4)') 'scGW mixing: linear, scgw_mixing = ', scgw_mixing
    return
  end if

  write(stdout, '(1x,a,i3,a,f8.4)') 'scGW mixing: DIIS with history ', diis%nhist_max, &
                                    ', damping scgw_mixing = ', scgw_mixing
  call clean_allocate('scGW DIIS dF inputs', diis%df_in, nstate, nstate, diis%nhist_max)
  call clean_allocate('scGW DIIS dF residuals', diis%df_res, nstate, nstate, diis%nhist_max)
  call clean_allocate('scGW DIIS Sigma_c inputs', diis%sc_in, nstate, nstate, nwf, diis%nhist_max)
  call clean_allocate('scGW DIIS Sigma_c residuals', diis%sc_res, nstate, nstate, nwf, diis%nhist_max)

end subroutine scgw_diis_init


!=========================================================================
subroutine scgw_diis_mix(diis, df, df_out, sc_iw, sc_iw_out)
  type(scgw_diis_t), intent(inout) :: diis
  real(dp), intent(inout)          :: df(:, :)         ! in: current input, out: next input
  real(dp), intent(in)             :: df_out(:, :)     ! F(x) for the static part
  complex(dp), intent(inout)       :: sc_iw(:, :, :)   ! in: current input, out: next input
  complex(dp), intent(in)          :: sc_iw_out(:, :, :)
  !=====
  integer                  :: nhist, islot, ihist, jhist, info, iwf, nwf
  integer, allocatable     :: ipiv(:)
  real(dp), allocatable    :: amat(:, :), coeff(:), weights(:)
  real(dp)                 :: bscale
  !=====

  nwf = SIZE(diis%sc_res, DIM=3)

  !
  ! Empirical weights for DIIS
  ! index 0 stands for df: change in the Fock operator
  ! indices 1 to nwf stands for Sigma_c(iwf)
  allocate(weights(0:nwf))
  !weights(0) = 2.0_dp
  !do iwf=1, nwf
  !  weights(iwf) = 1.0_dp / SQRT(REAL(iwf, dp))
  !end do
  ! I have not found any simple and reliable scheme so far.
  ! Let it be equal weights
  weights(:) = 1.0_dp
  weights(:) = weights(:) / SUM(weights)

  !
  ! Plain linear mixing
  !
  if( diis%nhist_max <= 1 ) then
    df(:, :)       = (1.0_dp - scgw_mixing) * df(:, :)    + scgw_mixing * df_out(:, :)
    sc_iw(:, :, :) = (1.0_dp - scgw_mixing) * sc_iw(:, :, :) + scgw_mixing * sc_iw_out(:, :, :)
    return
  end if

  !
  ! Push the current (input, residual) pair into the circular buffer
  !
  islot = MODULO(diis%nstored, diis%nhist_max) + 1
  diis%df_in(:, :, islot)     = df(:, :)
  diis%df_res(:, :, islot)    = df_out(:, :) - df(:, :)
  diis%sc_in(:, :, :, islot)  = sc_iw(:, :, :)
  diis%sc_res(:, :, :, islot) = sc_iw_out(:, :, :) - sc_iw(:, :, :)
  diis%nstored = diis%nstored + 1
  nhist = MIN(diis%nstored, diis%nhist_max)

  !
  ! DIIS equations: [ B  1 ] [ c      ]   [ 0 ]
  !                 [ 1  0 ] [ lambda ] = [ 1 ]
  ! B is rescaled by its largest diagonal element to keep the system
  ! well balanced against the unit constraint row/column
  !
  allocate(amat(nhist+1, nhist+1), coeff(nhist+1), ipiv(nhist+1))
  amat(:, :) = 0.0_dp
  do jhist=1, nhist
    do ihist=1, jhist
      amat(ihist, jhist) = SUM( diis%df_res(:, :, ihist) * diis%df_res(:, :, jhist) ) * weights(0)
      ! loop over frequencies: only nstate x nstate temporaries
      do iwf=1, nwf
        amat(ihist, jhist) = amat(ihist, jhist) &
                           + SUM( REAL( CONJG(diis%sc_res(:, :, iwf, ihist)) * diis%sc_res(:, :, iwf, jhist), dp ) ) * weights(iwf)
      end do
      amat(jhist, ihist) = amat(ihist, jhist)
    end do
  end do
  bscale = 0.0_dp
  do ihist=1, nhist
    bscale = MAX(bscale, amat(ihist, ihist))
  end do
  if( bscale > 0.0_dp ) amat(1:nhist, 1:nhist) = amat(1:nhist, 1:nhist) / bscale
  amat(1:nhist, nhist+1) = 1.0_dp
  amat(nhist+1, 1:nhist) = 1.0_dp
  coeff(:)       = 0.0_dp
  coeff(nhist+1) = 1.0_dp

  call DGESV(nhist+1, 1, amat, nhist+1, ipiv, coeff, nhist+1, info)

  if( info /= 0 .OR. bscale <= 0.0_dp ) then
    ! Singular DIIS system: linear mixing on the newest vector, restart the history
    call issue_warning('scgw_diis_mix: singular DIIS system, falling back to linear mixing and restarting the history')
    ! (islot <= nhist always: it is the slot that was just written)
    coeff(:)     = 0.0_dp
    coeff(islot) = 1.0_dp
    diis%nstored = 0
  else
    write(stdout, '(1x,a,*(1x,f10.5))') 'scGW DIIS coefficients:', coeff(1:nhist)
  end if

  !
  ! Damped extrapolation: x_new = sum_i c_i ( x_i + mixing * r_i )
  !
  df(:, :)       = 0.0_dp
  sc_iw(:, :, :) = (0.0_dp, 0.0_dp)
  do ihist=1, nhist
    if( ABS(coeff(ihist)) < TINY(1.0_dp) ) cycle
    df(:, :)       = df(:, :) + coeff(ihist) * ( diis%df_in(:, :, ihist) + scgw_mixing * diis%df_res(:, :, ihist) )
    sc_iw(:, :, :) = sc_iw(:, :, :) &
                     + coeff(ihist) * ( diis%sc_in(:, :, :, ihist) + scgw_mixing * diis%sc_res(:, :, :, ihist) )
  end do

  deallocate(amat, coeff, ipiv)

end subroutine scgw_diis_mix


!=========================================================================
subroutine scgw_diis_destroy(diis)
  type(scgw_diis_t), intent(inout) :: diis
  !=====

  if( ALLOCATED(diis%df_in) )  call clean_deallocate('scGW DIIS dF inputs', diis%df_in)
  if( ALLOCATED(diis%df_res) ) call clean_deallocate('scGW DIIS dF residuals', diis%df_res)
  if( ALLOCATED(diis%sc_in) )  call clean_deallocate('scGW DIIS Sigma_c inputs', diis%sc_in)
  if( ALLOCATED(diis%sc_res) ) call clean_deallocate('scGW DIIS Sigma_c residuals', diis%sc_res)
  diis%nhist_max = 0
  diis%nstored   = 0

end subroutine scgw_diis_destroy


!=========================================================================
! Write down the DENSITY_MATRIX file that contains the complete p_matrix on the AO basis
subroutine scgw_dump_density_matrix(c_matrix, p_matrix_mo)

  real(dp), intent(in) :: c_matrix(:, :, :), p_matrix_mo(:, :)
  !=====
  integer :: nstate, nbf
  real(dp), allocatable :: p_matrix_ao(:, :, :)
  integer :: file_density_matrix, pqspin
  !=====

  nbf = SIZE(c_matrix, DIM=1)
  nstate = SIZE(c_matrix, DIM=2)

  if( is_iomaster ) then

    allocate(p_matrix_ao(nbf, nbf, nspin))
    call p_mo_to_ao(c_matrix, RESHAPE(p_matrix_mo, [nstate, nstate, 1]), p_matrix_ao)


    write(stdout, '(1x,a)') 'Write DENSITY_MATRIX file'
    open(newunit=file_density_matrix, file='DENSITY_MATRIX', form='unformatted', action='write')
    do pqspin=1, nspin
      write(file_density_matrix) p_matrix_ao(:, :, pqspin)
    end do
    close(file_density_matrix)

    deallocate(p_matrix_ao)
  end if

end subroutine scgw_dump_density_matrix


!=========================================================================
! Fermi-Dirac occupation number 1/(e^{beta x}+1), stable form.
!=========================================================================
elemental function scgw_fermi(x) result(f)
  real(dp), intent(in) :: x
  real(dp)             :: f
  !=====

  f = 0.5_dp*(1.0_dp - TANH(0.5_dp*scgw_beta*x))

end function scgw_fermi


!=========================================================================
! Stable log(1+e^y) = logaddexp(0,y)
!=========================================================================
elemental function scgw_logaddexp0(y) result(f)
  real(dp), intent(in) :: y
  real(dp)             :: f
  !=====

  f = MAX(0.0_dp, y) + LOG(1.0_dp + EXP(-ABS(y)))

end function scgw_logaddexp0


!=========================================================================
! sparse-ir's default sampling points are not restricted to the fundamental
! domain [0,beta]: they may lie anywhere in [-beta,beta] (chosen there for
! sampling-matrix conditioning), and a beta-tau reflection of such a point
! may in turn land as far as [0,2*beta]. spir_funcs_batch_eval transparently
! handles a single period step (i.e. any input already within [-beta,beta]),
! but every *fermionic* analytic quantity computed in this module (G_HF, see
! scgw_g_hf_tau below) must apply the corresponding antiperiodic extension
! G(tau) = -G(tau +/- beta) itself. This reduces any tau in [-beta,2*beta]
! back to the fundamental domain [0,beta] and returns the accompanying
! fermionic sign; bosonic quantities are periodic and never need this.
!=========================================================================
elemental subroutine scgw_reduce_tau_fermionic(tau, tau_r, tau_sign)
  real(dp), intent(in)  :: tau
  real(dp), intent(out) :: tau_r
  real(dp), intent(out) :: tau_sign
  !=====

  if( tau < 0.0_dp ) then
    tau_r    = tau + scgw_beta
    tau_sign = -1.0_dp
  else if( tau > scgw_beta ) then
    tau_r    = tau - scgw_beta
    tau_sign = -1.0_dp
  else
    tau_r    = tau
    tau_sign = 1.0_dp
  end if

end subroutine scgw_reduce_tau_fermionic


!=========================================================================
! Diagonal G_HF,p(tau) = -(1-f_p) e^{-(eps_p-mu) tau}, tau in [0,beta].
! Exponent -x*t - log(1+e^{-beta x}) is <= 0 for both signs of x: stable.
! tau itself may lie anywhere in [-beta,2*beta] (see scgw_reduce_tau_fermionic).
! NOTE: gtau keeps the plain (point,state) layout, not (n2,n2,npts): it is
! only ever used as a diagonal correction added to the reconstructed G, not
! sliced per tau point for a matrix operation.
!=========================================================================
subroutine scgw_g_hf_tau(tau, mu, energy, gtau)
  real(dp), intent(in)  :: tau(:), mu, energy(:, :)
  real(dp), intent(out) :: gtau(:, :)
  !=====
  integer  :: ntau, nstate
  integer  :: itau, pstate
  real(dp) :: x
  real(dp) :: tau_r(SIZE(tau)), tau_sign(SIZE(tau))
  !=====

  ntau   = SIZE(tau)
  nstate = SIZE(energy, DIM=1)

  call scgw_reduce_tau_fermionic(tau, tau_r, tau_sign)

  do pstate=1, nstate
    x = energy(pstate, 1) - mu
    do itau=1, ntau
      gtau(itau, pstate) = tau_sign(itau) * ( -EXP( -x*tau_r(itau) - scgw_logaddexp0(-scgw_beta*x) ) )
    end do
  end do

end subroutine scgw_g_hf_tau


!=========================================================================
! dG(iw) on the sparse fermionic Matsubara frequencies, at chemical
! potential mu_try, with the current dF and Sigma_c(iw).
!=========================================================================
subroutine scgw_solve_dyson_at_mu(mu_try, energy, iwf, df, sc_iw, dg_iw)
  real(dp), intent(in)     :: mu_try
  real(dp), intent(in)     :: energy(:, :)
  complex(dp), intent(in)  :: iwf(:)
  real(dp), intent(in)     :: df(:, :)
  complex(dp), intent(in)  :: sc_iw(:, :, :)
  complex(dp), intent(out) :: dg_iw(:, :, :)
  !=====
  integer     :: nstate, nwf
  complex(dp), allocatable :: g0(:), mmat(:, :), g0m(:, :)
  complex(dp), allocatable :: amat(:, :), ainv(:, :), rhs(:, :)
  integer     :: iw, ip, iq
  !=====

  nstate = SIZE(energy, DIM=1)
  nwf    = SIZE(iwf)

  allocate(g0(nstate), mmat(nstate, nstate), g0m(nstate, nstate))
  allocate(amat(nstate, nstate), ainv(nstate, nstate), rhs(nstate, nstate))

  call timer_scgw_dyson_linalg%start()

  dg_iw(:, :, :) = (0.0_dp, 0.0_dp)

  do iw=1, nwf
    if( MODULO(iw-1, poorman%nproc) /= poorman%rank ) cycle
    do ip=1, nstate
      g0(ip) = (1.0_dp, 0.0_dp) / ( iwf(iw) + mu_try - energy(ip, 1) )
    end do
    mmat(:, :) = df(:, :) + sc_iw(:, :, iw)
    do iq=1, nstate
      do ip=1, nstate
        g0m(ip, iq) = g0(ip) * mmat(ip, iq)
      end do
    end do
    amat(:, :) = -g0m(:, :)
    do ip=1, nstate
      amat(ip, ip) = amat(ip, ip) + (1.0_dp, 0.0_dp)
    end do
    call invert(amat, ainv)
    do iq=1, nstate
      rhs(:, iq) = g0m(:, iq)*g0(iq)
    end do
    !dg_iw(:, :, iw) = MATMUL(ainv, rhs)
    call ZGEMM('N', 'N', nstate, nstate, nstate, (1.0d0, 0.0d0), &
               ainv, nstate, rhs, nstate, (0.0d0, 0.0d0), amat, nstate)
    dg_iw(:, :, iw) = amat
  end do
  call timer_scgw_dyson_linalg%stop()

  call timer_scgw_dyson_reduction%start()
  call poorman%sum(dg_iw)
  call timer_scgw_dyson_reduction%stop()

end subroutine scgw_solve_dyson_at_mu


!=========================================================================
! residual of Tr[gamma(mu)] - nelec_target ; updates cf and dgam (IR
! coefficients of dG and the resulting dgamma) as a side effect, so that
! after a bisection search converges, cf and dgam are consistent with the
! returned mu without any extra evaluation.
!=========================================================================
function scgw_nelec_residual(mu_try, energy, iwf, df, sc_iw, samp_matsuf, uf_beta, nelec_target, cf, dgam) result(resid)
  real(dp), intent(in)    :: mu_try
  real(dp), intent(in)    :: energy(:, :)
  complex(dp), intent(in) :: iwf(:)
  real(dp), intent(in)    :: df(:, :)
  complex(dp), intent(in) :: sc_iw(:, :, :)
  type(C_PTR), intent(in) :: samp_matsuf
  real(dp), intent(in)    :: uf_beta(:)
  real(dp), intent(in)    :: nelec_target
  real(dp), intent(inout) :: cf(:, :, :)
  real(dp), intent(inout) :: dgam(:, :)
  real(dp)                :: resid
  !=====
  integer                  :: nstate
  complex(dp), allocatable :: dg_iw(:, :, :)
  integer                  :: ip, iq
  !=====

  nstate = SIZE(energy, DIM=1)
  allocate(dg_iw(nstate, nstate, SIZE(iwf)))

  call scgw_solve_dyson_at_mu(mu_try, energy, iwf, df, sc_iw, dg_iw)
  call sir_fit_zd(samp_matsuf, dg_iw, cf)

  do iq=1, nstate
    do ip=1, nstate
      dgam(ip, iq) = - spin_fact * DOT_PRODUCT(uf_beta(:), cf(ip, iq, :))
    end do
  end do

  resid = spin_fact * SUM(scgw_fermi(energy(:, 1) - mu_try))
  do ip=1, nstate
    resid = resid + dgam(ip, ip)
  end do
  resid = resid - nelec_target

end function scgw_nelec_residual


!=========================================================================
! J[dm] - 1/2 K[dm] in the MO basis from RI integrals B (dm spin-summed)
!=========================================================================
subroutine scgw_veff_mo(eri3moP, dm, veff)
  real(dp), intent(in), contiguous :: eri3moP(:, :, :)
  real(dp), intent(in)  :: dm(:, :)
  real(dp), intent(out) :: veff(:, :)
  !=====
  integer               :: naux, nstate
  real(dp), allocatable :: vaux(:), kmat(:, :), tmp(:, :)
  integer               :: iaux, pstate, qstate
  !=====

  call timer_scgw_veff%start()

  nstate = SIZE(eri3moP, 1)
  naux   = SIZE(eri3moP, 3)

  allocate(vaux(naux), kmat(nstate, nstate), tmp(nstate, nstate))

  do iaux=1, naux
    vaux(iaux) = SUM( eri3moP(:, :, iaux) * dm(:, :) )
  end do

  do qstate=1, nstate
    do pstate=1, nstate
      veff(pstate, qstate) = DOT_PRODUCT(eri3moP(pstate, qstate, :), vaux(:))
    end do
  end do

  kmat(:, :) = 0.0_dp
  do iaux=1, naux
    tmp(:, :)  = MATMUL(eri3moP(:, :, iaux), dm(:, :))
    kmat(:, :) = kmat(:, :) + MATMUL(tmp, eri3moP(:, :, iaux))
  end do

  veff(:, :) = veff(:, :) - 0.5_dp*kmat(:, :)

  call timer_scgw_veff%stop()

end subroutine scgw_veff_mo


!=========================================================================
! Tr[A @ B] = sum_pq A(p,q) B(q,p)
!=========================================================================
function scgw_trace_matmul(amat, bmat) result(tr)
  real(dp), intent(in) :: amat(:, :), bmat(:, :)
  real(dp)             :: tr
  !=====

  tr = SUM( amat(:, :) * TRANSPOSE(bmat(:, :)) )

end function scgw_trace_matmul


!=========================================================================
! Set up cntxt_scgw: a 1 x world%nproc "column-only" BLACS process grid
! (block size 1, all world%nproc tasks, matching poorman's convention),
! private to this module.
!=========================================================================
subroutine scgw_init_blacs_grid()
  !=====

#if defined(HAVE_SCALAPACK)
  call BLACS_GET( -1, 0, cntxt_scgw )
  call BLACS_GRIDINIT( cntxt_scgw, 'R', 1, world%nproc )
  call BLACS_GRIDINFO( cntxt_scgw, nprow_scgw, npcol_scgw, iprow_scgw, ipcol_scgw )
#else
  cntxt_scgw   = 1
  nprow_scgw   = 1
  npcol_scgw   = 1
  iprow_scgw   = 0
  ipcol_scgw   = 0
#endif

end subroutine scgw_init_blacs_grid


!=========================================================================
! Free cntxt_scgw (the reverse of scgw_init_blacs_grid()). When compiled
! without SCALAPACK, this is a no-op: no real BLACS grid was ever created
! in that case.
!=========================================================================
subroutine scgw_destroy_blacs_grid()
  !=====

#if defined(HAVE_SCALAPACK)
  call BLACS_GRIDEXIT( cntxt_scgw )
#endif

end subroutine scgw_destroy_blacs_grid


!=========================================================================
function scgw_numroc(nglobal) result(nlocal)
  integer, intent(in) :: nglobal
  !=====
  integer :: nlocal
  !=====

  nlocal = NUMROC(nglobal, 1, ipcol_scgw, first_col, npcol_scgw)

end function scgw_numroc


!=========================================================================
function scgw_indxl2g(ilocal) result(iglobal)
  integer, intent(in) :: ilocal
  !=====
  integer :: iglobal
  !=====

  iglobal = INDXL2G(ilocal, 1, ipcol_scgw, first_col, npcol_scgw)

end function scgw_indxl2g


!=========================================================================
! Redistribute a matrix from (n1,n2), distributed one-column-per-process
! round-robin over this module's own "column-only" process grid (cntxt_scgw:
! nprow_scgw=1, npcol_scgw=world%nproc), into its transpose (n2,n1),
! distributed the same way. array_in is the LOCAL slice
! array_in(n1,n2_local) of the GLOBAL (n1,n2) matrix, where n2_local is
! the number of columns this task owns out of the global n2
! (n2_local = scgw_numroc(n2)); array_out comes back as the LOCAL slice
! array_out(n2,n1_local) of the GLOBAL (n2,n1) transpose
! (n1_local = scgw_numroc(n1)), and it is the caller's job to allocate
! array_in/array_out to those local sizes using scgw_numroc the same way,
! exactly as for any other column-distributed scGW array).
!
! This hides the SCALAPACK bookkeeping (DESCINIT + PDTRAN) needed to move
! data between tasks -- unlike a poorman reduction, PDTRAN performs a
! genuine, memory-scalable redistribution: no task ever holds a copy of
! the full global matrix, only its own local slice, before or after the
! call. When compiled without SCALAPACK, or when running on a single
! column task, it falls back to a plain local TRANSPOSE.
!=========================================================================
subroutine scgw_transpose_columns(n1, n2, array_in, array_out)
  integer, intent(in)               :: n1, n2
  real(dp), intent(in), contiguous  :: array_in(:,  :)
  real(dp), intent(out), contiguous :: array_out(:, :)
  !=====
#if defined(HAVE_SCALAPACK)
  integer :: desc_in(NDEL), desc_out(NDEL), info
#endif
  !=====

  if( SIZE(array_in, 1) /= n1 .OR. SIZE(array_out, 1) /= n2 ) then
    call die('scgw_transpose_columns: n1/n2 inconsistent with the local array shapes')
  end if

#if defined(HAVE_SCALAPACK)
  if( npcol_scgw > 1 ) then
    call DESCINIT(desc_in,  n1, n2, 1, 1, first_row, first_col, cntxt_scgw, n1, info)
    call DESCINIT(desc_out, n2, n1, 1, 1, first_row, first_col, cntxt_scgw, n2, info)
    call PDTRAN(n2, n1, 1.0_dp, array_in, 1, 1, desc_in, 0.0_dp, array_out, 1, 1, desc_out)
  else
#endif
    array_out(:, :) = TRANSPOSE(array_in(:, :))
#if defined(HAVE_SCALAPACK)
  end if
#endif

end subroutine scgw_transpose_columns


!=========================================================================
! values(p,q,t) = sum_l umat(t,l) * coeffs(p,q,l)
! (reconstruct a tau-dependent matrix quantity from its IR coefficients)
! umat follows the (point, func) layout of sir_eval_u/spir_funcs_batch_eval;
! coeffs and values follow this module's (n2,n2,npts) convention.
!=========================================================================
subroutine scgw_tau_from_coeffs(umat, coeffs, values)
  real(dp), intent(in)  :: umat(:, :)
  real(dp), intent(in)  :: coeffs(:, :, :)
  real(dp), intent(out) :: values(:, :, :)
  !=====
  integer :: lsize, npts, n2
  !=====

  npts  = SIZE(umat, DIM=1)
  lsize = SIZE(umat, DIM=2)
  n2    = SIZE(coeffs, DIM=1)

  call timer_scgw_tau_from_coeffs%start()
  ! values_flat(n2*n2,npts) = coeffs_flat(n2*n2,lsize) @ umat(npts,lsize)**T
  call DGEMM('N', 'T', n2*n2, npts, lsize, 1.0_dp, &
             coeffs, n2*n2, umat, npts, &
             0.0_dp, values, n2*n2)
  call timer_scgw_tau_from_coeffs%stop()

end subroutine scgw_tau_from_coeffs


!=========================================================================
! Pi_PQ(tau) = -2 sum_{pqrs} (pq|P) G_qr(tau) G_sp(beta-tau) (rs|Q)
!=========================================================================
subroutine scgw_polarizability_tau(eri3moP, gtb, gtbr, basis_b, samp_taub, samp_matsub, pi_iv)
  real(dp), intent(in)     :: eri3moP(:, :, :)
  real(dp), intent(in)     :: gtb(:, :, :)
  real(dp), intent(in)     :: gtbr(:, :, :)
  type(C_PTR), intent(in)  :: basis_b
  type(C_PTR), intent(in)  :: samp_taub
  type(C_PTR), intent(in)  :: samp_matsub
  real(dp), intent(out)    :: pi_iv(:, :, :) ! naux x naux x nwb_local (local share, cntxt_scgw)
  !=====
  integer                  :: naux, naux2, nstate, nstate2, ntaub, lb, nwb
  integer                  :: ntaub_local, naux2_local, nwb_local
  integer                  :: itau, itau_local, iaux
  integer(C_INT)           :: status, dims2(2)
  real(dp), allocatable    :: dmat(:, :), emat(:, :)
  real(dp), allocatable    :: e_all(:, :)
  real(dp), allocatable    :: pi_tau_ntaub_local(:, :)    ! (naux2, ntaub_local)
  real(dp), allocatable    :: pi_tau_batch_local(:, :)    ! (ntaub, naux2_local)
  real(dp), allocatable    :: pi_coeffs_batch_local(:, :) ! (lb, naux2_local)
  complex(dp), allocatable :: pi_iv_batch_local_z(:, :)   ! (nwb, naux2_local), complex view for eval_dz
  real(dp), allocatable    :: pi_iv_batch_local(:, :)     ! (nwb, naux2_local)
  real(dp), allocatable    :: pi_iv_nwb_local(:, :)       ! (naux2, nwb_local)
  !=====

  call timer_scgw_polarizability%start()

  nstate = SIZE(gtb, 1)
  naux   = SIZE(eri3moP, 3)
  naux2  = naux * naux
  ntaub  = SIZE(gtb, 3)
  nstate2 = nstate * nstate

  status = spir_basis_get_size(basis_b, lb)
  call sparseir_check(status, 'spir_basis_get_size (bosonic)')
  status = spir_sampling_get_npoints(samp_matsub, nwb)
  call sparseir_check(status, 'spir_sampling_get_npoints (bosonic)')

  ntaub_local = scgw_numroc(ntaub)
  naux2_local = scgw_numroc(naux2)
  nwb_local   = scgw_numroc(nwb)

  allocate(dmat(nstate, nstate), emat(nstate, nstate))
  allocate(e_all(naux, nstate2))

  !
  ! 1. Pi(tau_B) = -2 sum_{pqrs} B_Ppq G_qr(tau) G_sp(beta-tau) B_Qrs,
  !    distributed by ntaub
  !
  call timer_scgw_pol_dgemm%start()
  call clean_allocate('pi_tau_ntaub_local', pi_tau_ntaub_local, naux2, MAX(ntaub_local, 1), verbose=scgw_verbosity)
  do itau_local=1, ntaub_local
    itau = scgw_indxl2g(itau_local)
    do iaux=1, naux
      ! dmat(p,r) = sum_q eri3moP(p,q,iaux) gtb(q,r,itau)
      call DGEMM('N', 'N', nstate, nstate, nstate, 1.0_dp, &
                 eri3moP(:, :, iaux), nstate, gtb(:, :, itau), nstate, &
                 0.0_dp, dmat, nstate)
      ! emat(r,s) = sum_p dmat(p,r) gtbr(s,p,itau) = dmat**T @ gtbr(:,:,itau)**T
      call DGEMM('T', 'T', nstate, nstate, nstate, 1.0_dp, &
                 dmat, nstate, gtbr(:, :, itau), nstate, &
                 0.0_dp, emat, nstate)
      e_all(iaux, :) = RESHAPE(emat, [nstate2])
    end do
    ! pi_tau(P,Q,itau) = -2 sum_pq e_all(P,pq) eri3moP(pq,Q) = -2 e_all @ eri3moP
    call DGEMM('N', 'N', naux, naux, nstate2, -2.0_dp, &
               e_all, naux, eri3moP(:, :, :), nstate2, &
               0.0_dp, pi_tau_ntaub_local(:, itau_local), naux)
  end do
  call timer_scgw_pol_dgemm%stop()

  !
  ! 2. Redistribute from "distributed by ntaub" to "distributed by the
  !    (naux,naux) batch"
  !
  call clean_allocate('pi_tau_batch_local', pi_tau_batch_local, ntaub, MAX(naux2_local, 1), verbose=scgw_verbosity)
  call timer_scgw_pol_transpose%start()
  call scgw_transpose_columns(naux2, ntaub, pi_tau_ntaub_local, pi_tau_batch_local)
  call timer_scgw_pol_transpose%stop()
  call clean_deallocate('pi_tau_ntaub_local', pi_tau_ntaub_local, verbose=scgw_verbosity)

  !
  ! 3. Fit: IR coefficients of pi_tau, distributed by the batch (each task
  !    fits only its own naux2_local columns)
  !
  call timer_scgw_pol_sparseir%start()

  call clean_allocate('pi_coeffs_batch_local', pi_coeffs_batch_local, lb, MAX(naux2_local, 1), verbose=scgw_verbosity)
  if( naux2_local > 0 ) then
    dims2(:) = [INT(ntaub, C_INT), INT(naux2_local, C_INT)]
    status = spir_sampling_fit_dd(samp_taub, C_NULL_PTR, IR_ORDER_COLUMN_MAJOR, 2_C_INT, dims2, 0_C_INT, &
                                   pi_tau_batch_local, pi_coeffs_batch_local)
    call sparseir_check(status, 'spir_sampling_fit_dd (batch-local)')
  end if
  call clean_deallocate('pi_tau_batch_local', pi_tau_batch_local, verbose=scgw_verbosity)

  !
  ! 4. Eval: Pi(i*nu), still distributed by the batch (each task evaluates
  !    only its own naux2_local columns, at every nwb point) -- the eval_dz
  !    output must be complex (Matsubara evaluation, see plan_scgw.md item
  !    41), so pi_iv_batch_local_z is a short-lived, batch-sized temporary:
  !    its real part is taken right away into pi_iv_batch_local.
  !
  call clean_allocate('pi_iv_batch_local_z', pi_iv_batch_local_z, nwb, MAX(naux2_local, 1), verbose=scgw_verbosity)
  if( naux2_local > 0 ) then
    dims2(:) = [INT(lb, C_INT), INT(naux2_local, C_INT)]
    status = spir_sampling_eval_dz(samp_matsub, C_NULL_PTR, IR_ORDER_COLUMN_MAJOR, 2_C_INT, dims2, 0_C_INT, &
                                    pi_coeffs_batch_local, pi_iv_batch_local_z)
    call sparseir_check(status, 'spir_sampling_eval_dz (batch-local)')
  end if
  call clean_deallocate('pi_coeffs_batch_local', pi_coeffs_batch_local, verbose=scgw_verbosity)

  call clean_allocate('pi_iv_batch_local', pi_iv_batch_local, nwb, MAX(naux2_local, 1), verbose=scgw_verbosity)
  pi_iv_batch_local(:, :) = pi_iv_batch_local_z(:, :)%re
  call clean_deallocate('pi_iv_batch_local_z', pi_iv_batch_local_z, verbose=scgw_verbosity)

  call timer_scgw_pol_sparseir%stop()
  !
  ! 5. Redistribute from "distributed by the batch" back to "distributed by
  !    nwb" -- the shape pi_iv is expected in by every caller.
  !
  call clean_allocate('pi_iv_nwb_local', pi_iv_nwb_local, naux2, MAX(nwb_local, 1), verbose=scgw_verbosity)
  call timer_scgw_pol_transpose%start()
  call scgw_transpose_columns(nwb, naux2, pi_iv_batch_local, pi_iv_nwb_local)
  call timer_scgw_pol_transpose%stop()
  call clean_deallocate('pi_iv_batch_local', pi_iv_batch_local, verbose=scgw_verbosity)

  pi_iv(:, :, :) = RESHAPE(pi_iv_nwb_local, SHAPE(pi_iv))

  call clean_deallocate('pi_iv_nwb_local', pi_iv_nwb_local, verbose=scgw_verbosity)

  call timer_scgw_polarizability%stop()

end subroutine scgw_polarizability_tau


!=========================================================================
! Screened interaction Wc(inu) = (1-Pi(inu))^{-1} Pi(inu), back to tau_F.
! Input: pi_iv(naux, naux, nwb_local), memory-distributed by nwb
! Output: wc_tf(naux, naux, ntauf_local), memory-distributed by ntauf
!=========================================================================
subroutine scgw_screened_w_tau(pi_iv, samp_matsub, ub_tauf, wc_tf)
  real(dp), intent(in)     :: pi_iv(:, :, :) ! naux x naux x nwb_local
  type(C_PTR), intent(in)  :: samp_matsub
  real(dp), intent(in)     :: ub_tauf(:, :)        ! ntauf x lb
  real(dp), intent(out)    :: wc_tf(:, :, :)       ! naux x naux x ntauf_local
  !=====
  integer                  :: naux, naux2, nwb, lb, ntauf
  integer                  :: nwb_local, naux2_local, ntauf_local
  integer                  :: iaux, iwb_local
  real(dp), allocatable    :: wc_iv(:, :)
  real(dp), allocatable    :: amat_aux(:, :), ainv_aux(:, :)
  real(dp), allocatable    :: wc_iv_nwb_local(:, :)       ! (naux2, nwb_local)
  real(dp), allocatable    :: wc_iv_batch_local(:, :)     ! (nwb, naux2_local)
  complex(dp), allocatable :: wc_iv_batch_local_z(:, :)   ! complex view for the fit call
  real(dp), allocatable    :: wc_coeffs_batch_local(:, :) ! (lb, naux2_local)
  real(dp), allocatable    :: wc_tf_batch_local(:, :)     ! (ntauf, naux2_local)
  real(dp), allocatable    :: wc_tf_ntauf_local(:, :)     ! (naux2, ntauf_local)
  integer(C_INT)           :: dims2(2), status
  !=====

  call timer_scgw_screened_w%start()

  naux  = SIZE(pi_iv, DIM=1)
  ntauf = SIZE(ub_tauf, DIM=1)
  lb    = SIZE(ub_tauf, DIM=2)
  naux2 = naux * naux

  status = spir_sampling_get_npoints(samp_matsub, nwb)
  call sparseir_check(status, 'spir_sampling_get_npoints (bosonic)')

  allocate(wc_iv(naux, naux))
  allocate(amat_aux(naux, naux), ainv_aux(naux, naux))

  !
  ! 1. Wc(inu) = (1-Pi(inu))^{-1} Pi(inu), distributed by nwb
  !
  nwb_local = scgw_numroc(nwb)
  call clean_allocate('wc_iv_nwb_local', wc_iv_nwb_local, naux2, MAX(nwb_local, 1), verbose=scgw_verbosity)

  call timer_scgw_wc_linalg%start()
  do iwb_local=1, nwb_local
    amat_aux(:, :) = -pi_iv(:, :, iwb_local)
    do iaux=1, naux
      amat_aux(iaux, iaux) = amat_aux(iaux, iaux) + 1.0_dp
    end do
    call invert(amat_aux, ainv_aux)
    ! Transpose the first matrix, since it is symmetric anyway
    call DGEMM('T', 'N', naux, naux, naux, 1.0d0, ainv_aux, naux, pi_iv(:, :, iwb_local), naux, &
               0.0d0, wc_iv_nwb_local(:, iwb_local), naux)
  end do
  call timer_scgw_wc_linalg%stop()

  !
  ! 2. Redistribute Wc(inu) from "distributed by nwb" to "distributed by
  !    the (naux,naux) batch"
  !
  naux2_local = scgw_numroc(naux2)
  call clean_allocate('wc_iv_batch_local', wc_iv_batch_local, nwb, MAX(naux2_local, 1), verbose=scgw_verbosity)
  call timer_scgw_wc_transpose%start()
  call scgw_transpose_columns(naux2, nwb, wc_iv_nwb_local, wc_iv_batch_local)
  call timer_scgw_wc_transpose%stop()
  call clean_deallocate('wc_iv_nwb_local', wc_iv_nwb_local, verbose=scgw_verbosity)

  !
  ! 3. Fit: IR coefficients of Wc(tau_B), distributed by the batch
  !    (each task fits only its own naux2_local columns; 
  !
  call timer_scgw_wc_sparseir%start()
  call clean_allocate('wc_iv_batch_local_z', wc_iv_batch_local_z, nwb, MAX(naux2_local, 1), verbose=scgw_verbosity)
  wc_iv_batch_local_z(:, :) = wc_iv_batch_local(:, :)
  call clean_deallocate('wc_iv_batch_local', wc_iv_batch_local, verbose=scgw_verbosity)

  call clean_allocate('wc_coeffs_batch_local', wc_coeffs_batch_local, lb, MAX(naux2_local, 1), verbose=scgw_verbosity)
  if( naux2_local > 0 ) then
    dims2(:) = [INT(nwb, C_INT), INT(naux2_local, C_INT)]
    ! spir_sampling_fit_zd arguments:
    ! IR_ORDER_COLUMN_MAJOR, 2_C_INT, [nwb, naux2_local] 
    !    describes the input data layout: fortran order, 2 dimensions, nwb x naux2_local
    ! target_dim=0_C_INT tells spir to transform the 1st dimension (here contains the nwb frequencies)
    status = spir_sampling_fit_zd(samp_matsub, C_NULL_PTR, IR_ORDER_COLUMN_MAJOR, 2_C_INT, dims2, 0_C_INT, &
                                   wc_iv_batch_local_z, wc_coeffs_batch_local)
    call sparseir_check(status, 'spir_sampling_fit_zd (batch-local)')
  end if
  call clean_deallocate('wc_iv_batch_local_z', wc_iv_batch_local_z, verbose=scgw_verbosity)
  call timer_scgw_wc_sparseir%stop()

  !
  ! 4. Reconstruct Wc(tau_F), still distributed by the batch 
  !
  call timer_scgw_wc_linalg%start()
  call clean_allocate('wc_tf_batch_local', wc_tf_batch_local, ntauf, MAX(naux2_local, 1), verbose=scgw_verbosity)
  ! wc_tf_batch_local = ub_tauf @ wc_coeffs_batch_local
  call DGEMM('N', 'N', ntauf, naux2_local, lb, 1.0_dp, &
             ub_tauf, ntauf, wc_coeffs_batch_local, lb, &
             0.0_dp, wc_tf_batch_local, ntauf)
  call timer_scgw_wc_linalg%stop()
  call clean_deallocate('wc_coeffs_batch_local', wc_coeffs_batch_local, verbose=scgw_verbosity)

  !
  ! 5. Redistribute from "distributed by the batch" to "distributed by
  !    ntauf" -- the shape wc_tf is expected in by every caller.
  !
  ntauf_local = scgw_numroc(ntauf)
  call clean_allocate('wc_tf_ntauf_local', wc_tf_ntauf_local, naux2, MAX(ntauf_local, 1), verbose=scgw_verbosity)
  call timer_scgw_wc_transpose%start()
  call scgw_transpose_columns(ntauf, naux2, wc_tf_batch_local, wc_tf_ntauf_local)
  call timer_scgw_wc_transpose%stop()
  call clean_deallocate('wc_tf_batch_local', wc_tf_batch_local, verbose=scgw_verbosity)

  wc_tf(:, :, :) = RESHAPE(wc_tf_ntauf_local, SHAPE(wc_tf))

  call clean_deallocate('wc_tf_ntauf_local', wc_tf_ntauf_local, verbose=scgw_verbosity)

  call timer_scgw_screened_w%stop()

end subroutine scgw_screened_w_tau


!=========================================================================
! Sigma_c(tau_F) = - sum_{PQ,rs} (pr|P) G_rs(tau) Wc_PQ(tau) (sq|Q)
! transformed to fermionic IR coefficients cs and back to i*w (sc_iw_new).
! Also evaluates the Galitskii-Migdal correlation energy
!   Ec = - sum_l par(l) Tr[cs(:,:,l) cg(:,:,l)] = -Tr[conv]
! and the (Sigma_c * G)(beta) convolution matrix conv = sum_l par(l) cs(:,:,l)
! cg(:,:,l) itself (same parity trick, kept un-traced): scgw_ekt() reuses it
! as-is, so cs and cg stay purely internal to this routine.
!=========================================================================
subroutine scgw_selfenergy_tau(eri3moP, gtf, wc_tf, samp_tauf, samp_matsuf, par, sc_iw_new, ec, conv)
  real(dp), intent(in)     :: eri3moP(:, :, :)
  real(dp), intent(in)     :: gtf(:, :, :)
  real(dp), intent(in)     :: wc_tf(:, :, :)
  type(C_PTR), intent(in)  :: samp_tauf
  type(C_PTR), intent(in)  :: samp_matsuf
  real(dp), intent(in)     :: par(:)
  complex(dp), intent(out) :: sc_iw_new(:, :, :)
  real(dp), intent(out)    :: ec
  real(dp), intent(out)    :: conv(:, :)
  !=====
  integer                  :: naux, nstate, ntauf, ntauf_local, lf
  real(dp), allocatable    :: tmat(:, :), umat(:, :)
  real(dp), allocatable    :: t_flat(:, :), u_flat(:, :)
  real(dp), allocatable    :: sc_t(:, :, :), cs(:, :, :), cg(:, :, :)
  integer                  :: itau, itau_local, iaux, il
  !=====

  call timer_scgw_selfenergy%start()

  nstate = SIZE(gtf, 1)
  naux   = SIZE(wc_tf, 1)
  ntauf  = SIZE(gtf, 3)
  ntauf_local = SIZE(wc_tf, 3)
  lf     = SIZE(par)

  allocate(tmat(nstate, nstate), umat(nstate, nstate))
  allocate(t_flat(naux, nstate*nstate), u_flat(naux, nstate*nstate))
  allocate(sc_t(nstate, nstate, ntauf))
  allocate(cs(nstate, nstate, lf), cg(nstate, nstate, lf))

  ! wc_tf is memory-distributed by ntauf over cntxt_scgw
  sc_t(:, :, :) = 0.0_dp

  call timer_scgw_self_linalg%start()
  do itau_local=1, ntauf_local
    itau = scgw_indxl2g(itau_local)
    do iaux=1, naux
      ! T(P,p,s) = sum_r eri3moP(p,r,P) gtf(r,s,itau)
      call DGEMM('N', 'N', nstate, nstate, nstate, 1.0_dp, &
                 eri3moP(:, :, iaux), nstate, gtf(:, :, itau), nstate, &
                 0.0_dp, tmat, nstate)
      t_flat(iaux, :) = RESHAPE(tmat, [nstate*nstate])
    end do

    ! U(Q,p,s) = sum_P Wc_tF(P,Q,itau) T(P,p,s) = Wc_tF(:,:,itau)**T @ T_flat
    ! This is the largest DGEMM of all
    ! Scaling: naux**2 * nstate**2
    ! Consider: low-rank approximation with a diago of wc_tf?
    call DGEMM('T', 'N', naux, nstate*nstate, naux, 1.0_dp, &
               wc_tf(:, :, itau_local), naux, t_flat, naux, &
               0.0_dp, u_flat, naux)

    ! Sc_t(p,q,itau) = -sum_{Q,s} U(Q,p,s) eri3moP(s,q,Q)
    ! (sc_t(:,:,itau) is already zero from the whole-array init above, ready
    ! for this beta=1.0 accumulation over iaux)
    do iaux=1, naux
      umat(:, :) = RESHAPE(u_flat(iaux, :), [nstate, nstate])
      call DGEMM('N', 'N', nstate, nstate, nstate, -1.0_dp, &
                 umat, nstate, eri3moP(:, :, iaux), nstate, &
                 1.0_dp, sc_t(:, :, itau), nstate)
    end do
  end do
  call timer_scgw_self_linalg%stop()

  call timer_scgw_self_reduction%start()
  call world%sum(sc_t)
  call timer_scgw_self_reduction%stop()


  call timer_scgw_self_sparseir%start()
  call sir_fit_dd(samp_tauf, sc_t, cs)
  call sir_eval_dz(samp_matsuf, cs, sc_iw_new)

  call sir_fit_dd(samp_tauf, gtf, cg)
  call timer_scgw_self_sparseir%stop()

  !
  ! (Sigma_c * G)(beta) = sum_l par(l) cs(:,:,l) @ cg(:,:,l), and the
  ! Galitskii-Migdal energy Ec = -Tr[conv] (same parity trick)
  !
  conv(:, :) = 0.0_dp
  do il=1, lf
    call DGEMM('N', 'N', nstate, nstate, nstate, par(il), &
               cs(:, :, il), nstate, cg(:, :, il), nstate, &
               1.0_dp, conv, nstate)
  end do
  ec = 0.0_dp
  do il=1, nstate
    ec = ec - conv(il, il)
  end do

  call timer_scgw_selfenergy%stop()

end subroutine scgw_selfenergy_tau


!=========================================================================
! Extended Koopmans' Theorem (EKT) ionization potential and electron
! affinity, entirely from imaginary-axis data (no analytic continuation).
! The equation of motion of G at tau -> beta^- gives the exact hole matrix
!   Vh_pq = <c_p^+ [H, c_q]> = -[F gamma_s]_pq + (Sigma_c * G)(beta)_pq
! with gamma_s = gamma/2 (per spin), F = diag(energy) + df the correlated Fock
! (df = full static part Sigma_x - Vxc + dF, see calculate_scgw), and
! the convolution (Sigma_c * G)(beta) = sum_l par(l) cs(:,:,l) cg(:,:,l)
! (the same parity trick as the Galitskii-Migdal energy, already computed
! as conv by scgw_selfenergy_tau). The generalized eigenproblem
! Vh c = lambda gamma_s c gives lambda_k = IP_k (HF limit: Sigma_c=0,
! F=diag(energy) => lambda_p = -eps_p, Koopmans). gamma_s is near-singular
! (empty MOs), so it is canonically orthogonalized first, keeping only the
! eigenvectors of gamma_s whose eigenvalue exceeds EKT_OCC_THRESH.
!
! The particle branch (tau -> 0^+) gives the exact attachment matrix
!   Vp = +F(1-gamma_s) + (Sigma_c * G)(beta)
! with the SAME conv (by fermionic antiperiodicity), metric (1-gamma_s):
! its lowest eigenvalue is the LUMO quasiparticle level (HF limit: Koopmans
! virtual orbital energies).
!=========================================================================
subroutine scgw_ekt(p_matrix_mo, df, energy, conv)
  real(dp), intent(in) :: p_matrix_mo(:, :)
  real(dp), intent(in) :: df(:, :)
  real(dp), intent(in) :: energy(:, :)
  real(dp), intent(in) :: conv(:, :)
  !=====
  real(dp), parameter   :: EKT_OCC_THRESH = 1.0e-6_dp
  integer               :: nstate, istate, nkeep, istart, ikeep
  real(dp), allocatable :: gamma_s(:, :), f_full(:, :), metric(:, :)
  real(dp), allocatable :: vmat(:, :), n_k(:), u_mat(:, :)
  real(dp), allocatable :: xmat(:, :), tmp(:, :), v_reduced(:, :), branch_eig(:)
  real(dp)              :: ehomo, elumo
  !=====

  nstate = SIZE(p_matrix_mo, 1)

  allocate(gamma_s(nstate, nstate), f_full(nstate, nstate))
  gamma_s(:, :) = p_matrix_mo(:, :) / spin_fact
  f_full(:, :) = df(:, :)
  do istate=1, nstate
    f_full(istate, istate) = f_full(istate, istate) + energy(istate, 1)
  end do

  !
  ! Hole branch: metric = gamma_s, Vh = symmetrized(-F_full @ gamma_s + conv)
  !
  allocate(vmat(nstate, nstate), metric(nstate, nstate))
  call DGEMM('N', 'N', nstate, nstate, nstate, -1.0_dp, f_full, nstate, gamma_s, nstate, 0.0_dp, vmat, nstate)
  vmat(:, :) = vmat(:, :) + conv(:, :)
  vmat(:, :) = 0.5_dp * (vmat(:, :) + TRANSPOSE(vmat(:, :)))
  metric(:, :) = gamma_s(:, :)

  allocate(n_k(nstate), u_mat(nstate, nstate))
  call diagonalize(' ', metric, n_k, u_mat)
  nkeep = COUNT(n_k(:) > EKT_OCC_THRESH)
  istart = nstate - nkeep + 1
  allocate(xmat(nstate, nkeep))
  do ikeep=1, nkeep
    xmat(:, ikeep) = u_mat(:, istart+ikeep-1) / SQRT(n_k(istart+ikeep-1))
  end do

  allocate(tmp(nstate, nkeep), v_reduced(nkeep, nkeep), branch_eig(nkeep))
  call DGEMM('N', 'N', nstate, nkeep, nstate, 1.0_dp, vmat, nstate, xmat, nstate, 0.0_dp, tmp, nstate)
  call DGEMM('T', 'N', nkeep, nkeep, nstate, 1.0_dp, xmat, nstate, tmp, nstate, 0.0_dp, v_reduced, nkeep)
  call diagonalize_wo_vectors(' ', v_reduced, branch_eig)
  ehomo = -branch_eig(1)
  deallocate(n_k, u_mat, xmat, tmp, v_reduced, branch_eig)

  !
  ! Particle branch: metric = 1-gamma_s, Vp = symmetrized(F_full @ (1-gamma_s) + conv)
  !
  metric(:, :) = -gamma_s(:, :)
  do istate=1, nstate
    metric(istate, istate) = metric(istate, istate) + 1.0_dp
  end do
  call DGEMM('N', 'N', nstate, nstate, nstate, 1.0_dp, f_full, nstate, metric, nstate, 0.0_dp, vmat, nstate)
  vmat(:, :) = vmat(:, :) + conv(:, :)
  vmat(:, :) = 0.5_dp * (vmat(:, :) + TRANSPOSE(vmat(:, :)))

  allocate(n_k(nstate), u_mat(nstate, nstate))
  call diagonalize(' ', metric, n_k, u_mat)
  nkeep = COUNT(n_k(:) > EKT_OCC_THRESH)
  istart = nstate - nkeep + 1
  allocate(xmat(nstate, nkeep))
  do ikeep=1, nkeep
    xmat(:, ikeep) = u_mat(:, istart+ikeep-1) / SQRT(n_k(istart+ikeep-1))
  end do

  allocate(tmp(nstate, nkeep), v_reduced(nkeep, nkeep), branch_eig(nkeep))
  call DGEMM('N', 'N', nstate, nkeep, nstate, 1.0_dp, vmat, nstate, xmat, nstate, 0.0_dp, tmp, nstate)
  call DGEMM('T', 'N', nkeep, nkeep, nstate, 1.0_dp, xmat, nstate, tmp, nstate, 0.0_dp, v_reduced, nkeep)
  call diagonalize_wo_vectors(' ', v_reduced, branch_eig)
  elumo = branch_eig(1)
  deallocate(n_k, u_mat, xmat, tmp, v_reduced, branch_eig)

  write(stdout, '(1x,a)') 'Extended Koopmans Theorem (EKT) @ scGW'
  write(stdout, '(3x,a,f12.6,a)') 'scGW EKT HOMO energy   (eV): ', ehomo * Ha_eV
  write(stdout, '(3x,a,f12.6,a)') 'scGW EKT LUMO energy   (eV): ', elumo * Ha_eV
  write(stdout, '(3x,a,f12.6,a)') 'scGW EKT HOMO-LUMO gap (eV): ', (elumo - ehomo) * Ha_eV


end subroutine scgw_ekt


!=========================================================================
! Quasiparticle energies from the converged scGW self-energy by analytic
! continuation to the real axis, for the states p in
! [HOMO-selfenergy_state_range, HOMO+selfenergy_state_range]. The HOMO (LUMO)
! energy is the highest (lowest) QP energy among the calculated occupied
! (empty) states.
!
! The DIAGONAL Sigma_c,pp(iw_n) is fitted on the sparse
! fermionic Matsubara grid with a Pade (Thiele continued-fraction)
! approximant -- MOLGW's own pade() from m_numerical_tools, the same
! machinery as its imaginary-frequency GW flavors -- and evaluated on a real
! frequency scan around the mean-field starting guess, where the diagonal
! quasiparticle equation
!   E_p = eps_p + df_pp + Re Sigma_c,pp(E_p - mu)
! (df = full static part Sigma_x - Vxc + dF of the reference mean field)
! is solved graphically (the frequency argument of Sigma_c is measured from
! mu, exactly as in the Dyson equation
! G(iw) = [iw + mu - energy - df - Sigma_c(iw)]^{-1} of scgw_solve_dyson_at_mu;
! the solution with the largest spectral weight Z is kept).
!
! Sigma_c is continued rather than dG because its Matsubara data are smooth
! and pole-free near the real axis, whereas dG has its poles precisely at the
! QP energies being sought, which makes a Pade fit unstable there. Only the
! NPADE_MAX lowest-|w_n| sampling points are used: Thiele's recursion is
! ill-conditioned with many points spanning a huge frequency range. The scan
! window (+-nomega_sigma*step_sigma) and the ieta broadening reuse the
! standard MOLGW input variables of the GW self-energy.
!=========================================================================
subroutine scgw_analytic_continuation(sc_iw, iwf, df, energy, mu, nocc)
  complex(dp), intent(in) :: sc_iw(:, :, :)   ! nstate x nstate x nwf
  complex(dp), intent(in) :: iwf(:)
  real(dp), intent(in)    :: df(:, :)
  real(dp), intent(in)    :: energy(:, :)
  real(dp), intent(in)    :: mu
  integer, intent(in)     :: nocc
  !=====
  integer, parameter       :: NPADE_MAX = 16
  integer                  :: nstate, nwf, npade, iw, jw, iomega, pstate
  integer                  :: nsemin, nsemax, ihomo, ilumo
  logical, allocatable     :: used(:)
  complex(dp), allocatable :: z_in(:), f_in(:)
  real(dp), allocatable    :: omega(:), lhs(:), rhs(:)
  real(dp), allocatable    :: e_qp(:), z_qp(:)
  real(dp)                 :: e_start, sign_eta
  complex(dp)              :: sigma_z
  character(len=6)         :: char6
  !=====

  nstate = SIZE(energy, DIM=1)
  nwf    = SIZE(iwf)

  ! States to treat: HOMO-selfenergy_state_range to HOMO+selfenergy_state_range
  nsemin = MAX(1, nocc - selfenergy_state_range)
  nsemax = MIN(nstate, nocc + selfenergy_state_range)
  if( nsemin > nsemax ) return

  !
  ! Pade input: the npade lowest-|w_n| Matsubara points (both signs, so that
  ! Sigma(-iw) = Sigma(iw)^* is built into the fit), kept in grid order
  !
  npade = MIN(NPADE_MAX, nwf)
  allocate(used(nwf))
  used(:) = .FALSE.
  do jw=1, npade
    iw = MINLOC(ABS(iwf(:)%im), DIM=1, MASK=.NOT. used(:))
    used(iw) = .TRUE.
  end do
  allocate(z_in(npade), f_in(npade))

  allocate(omega(-nomega_sigma:nomega_sigma), lhs(-nomega_sigma:nomega_sigma), rhs(-nomega_sigma:nomega_sigma))
  allocate(e_qp(nsemin:nsemax), z_qp(nsemin:nsemax))

  write(stdout, '(/,1x,a)') 'Quasiparticle energies from the analytic continuation of Sigma_c @ scGW'
  write(stdout, '(1x,a,i4,a,i4,a)') 'Pade fit on ', npade, ' Matsubara frequencies out of ', nwf, ' (the lowest |omega_n|)'
  write(stdout, '(1x,a,f8.3,a,f8.3,a,es10.2)') 'Real-frequency scan: +-', nomega_sigma*step_sigma, &
                                               ' Ha around the starting guess, step ', step_sigma, ' Ha, eta = ', ieta%im
  write(stdout, '(1x,a,f12.6)') 'Chemical potential mu (eV): ', mu * Ha_eV
  write(stdout, '(1x,a)') 'Assume diagonal Sigma_c in the HF MO basis'
  write(stdout, '(1x,a,i4,a,i4)') 'Calculate state range from ', nsemin, ' to ', nsemax

  do pstate=nsemin, nsemax

    jw = 0
    do iw=1, nwf
      if( .NOT. used(iw) ) cycle
      jw = jw + 1
      z_in(jw) = iwf(iw)
      f_in(jw) = sc_iw(pstate, pstate, iw)
    end do

    ! Starting guess (relative to mu): the correlated static level eps_p + df_pp
    e_start = energy(pstate, 1) + df(pstate, pstate) - mu

    !
    ! QP equation on the scan grid: lhs = E (absolute), rhs = eps_p + df_pp + Re Sigma_c,pp(E-mu)
    ! ieta sign follows MOLGW's convention: -ieta above mu, +ieta below
    !
    do iomega=-nomega_sigma, nomega_sigma
      omega(iomega) = e_start + step_sigma * iomega
      sign_eta = -SIGN(1.0_dp, omega(iomega))
      lhs(iomega) = omega(iomega) + mu
      sigma_z     = pade(z_in, f_in, CMPLX(omega(iomega), 0.0_dp, dp) + sign_eta * ieta)
      rhs(iomega) = energy(pstate, 1) + df(pstate, pstate) + sigma_z%re
    end do

    call scgw_find_fixed_point(lhs, rhs, e_qp(pstate), z_qp(pstate))

    if( z_qp(pstate) < 0.0_dp ) then
      ! No graphical solution in the window: fall back to Sigma_c at the starting guess
      write(char6, '(i6)') pstate
      call issue_warning('scgw_analytic_continuation: no graphical QP solution for state ' // TRIM(ADJUSTL(char6)) &
                         // ' in the scanned range. Increase nomega_sigma or step_sigma.')
      e_qp(pstate) = rhs(0)
      z_qp(pstate) = 1.0_dp
    else if(  z_qp(pstate) < 0.6_dp ) then
      write(char6, '(i6)') pstate
      call issue_warning('scgw_analytic_continuation: low QP weight for state: ' // TRIM(ADJUSTL(char6)))
    end if
  end do

  !
  ! HOMO: highest QP energy among the calculated occupied states
  ! LUMO: lowest QP energy among the calculated empty states
  !
  ihomo = 0
  ilumo = 0
  if( nsemin <= nocc ) ihomo = MAXLOC(e_qp(nsemin:MIN(nocc, nsemax)), DIM=1) + nsemin - 1
  if( nsemax > nocc )  ilumo = MINLOC(e_qp(MAX(nocc+1, nsemin):nsemax), DIM=1) + MAX(nocc+1, nsemin) - 1

  write(stdout, '(/,1x,a)') 'state     E_gKS (eV)  Fock[G] (eV)      E_QP (eV)         Z'
  do pstate=nsemin, nsemax
    write(stdout, '(1x,i5,3(3x,f12.6),3x,f8.4)') pstate, &
      energy(pstate, 1) * Ha_eV, (energy(pstate, 1) + df(pstate, pstate)) * Ha_eV, &
      e_qp(pstate) * Ha_eV, z_qp(pstate)
  end do
  write(stdout, *)
  if( ihomo > 0 ) &
    write(stdout, '(3x,a,f12.6,a,i5,a)') 'scGW AC HOMO energy   (eV): ', e_qp(ihomo) * Ha_eV, '   (state', ihomo, ')'
  if( ilumo > 0 ) &
    write(stdout, '(3x,a,f12.6,a,i5,a)') 'scGW AC LUMO energy   (eV): ', e_qp(ilumo) * Ha_eV, '   (state', ilumo, ')'
  if( ihomo > 0 .AND. ilumo > 0 ) &
    write(stdout, '(3x,a,f12.6,a)') 'scGW AC HOMO-LUMO gap (eV): ', (e_qp(ilumo) - e_qp(ihomo)) * Ha_eV
  write(stdout, *)


  if( print_yaml_ .AND. is_iomaster ) then
    write(unit_yaml, '(/,a)') 'scgw ac energies:'
    write(unit_yaml, '(4x,a)') 'unit: eV'
    write(unit_yaml, '(4x,a)') 'spin channel 1:'
    do pstate=nsemin, nsemax
      write(char6, '(i6)') pstate
      write(unit_yaml, '(8x,a6,a,1x,es18.8)') ADJUSTL(char6), ':', e_qp(pstate) * Ha_eV
    end do
  end if

  deallocate(used, z_in, f_in, omega, lhs, rhs, e_qp, z_qp)

end subroutine scgw_analytic_continuation


!=========================================================================
! Graphical solution of the fixed-point equation x = f(x) on a grid:
! scan for sign changes of g(x) = f(x) - x, estimate the root by linear
! interpolation and its spectral weight Z = 1/(1 - f'(x)); return the
! solution with the largest Z (z_fixed < 0 signals that none was found).
! Same algorithm as find_fixed_point in m_selfenergy_tools, re-implemented
! here because that module sits at a later build level than m_scgw.
!=========================================================================
subroutine scgw_find_fixed_point(xx, fx, e_fixed, z_fixed)
  real(dp), intent(in)  :: xx(:), fx(:)
  real(dp), intent(out) :: e_fixed, z_fixed
  !=====
  integer  :: nx, ix
  real(dp) :: gx(SIZE(xx))
  real(dp) :: fprime, z_zero
  !=====

  nx = SIZE(xx)
  z_fixed = -1.0_dp
  e_fixed =  0.0_dp

  gx(:) = fx(:) - xx(:)

  do ix=1, nx-1
    if( gx(ix) * gx(ix+1) < 0.0_dp ) then
      fprime = ( fx(ix+1) - fx(ix) ) / ( xx(ix+1) - xx(ix) )
      z_zero = 1.0_dp / ( 1.0_dp - fprime )
      ! Z should lie in ]0,1]: discard unphysical crossings
      if( z_zero < 1.0e-5_dp ) cycle
      if( z_zero > z_fixed ) then
        z_fixed = z_zero
        e_fixed = xx(ix) - gx(ix) / ( ( gx(ix+1) - gx(ix) ) / ( xx(ix+1) - xx(ix) ) )
      end if
    end if
  end do

end subroutine scgw_find_fixed_point


!=========================================================================
! Thin wrappers around the m_sparse_ir_tools C-API bindings.
!=========================================================================
subroutine sir_eval_u(funcs, xpts, umat)
  type(C_PTR), intent(in)           :: funcs
  real(dp), intent(in), contiguous  :: xpts(:)
  real(dp), intent(out), contiguous :: umat(:, :)
  !=====
  integer(C_INT) :: status
  !=====

  call timer_scgw_sparseir%start()
  status = spir_funcs_batch_eval(funcs, IR_ORDER_COLUMN_MAJOR, INT(SIZE(xpts), C_INT), xpts, umat)
  call timer_scgw_sparseir%stop()
  call sparseir_check(status, 'spir_funcs_batch_eval')

end subroutine sir_eval_u


!=========================================================================
! Parity p_l of the fermionic IR basis functions u_l under tau -> beta-tau,
! needed by the Galitskii-Migdal energy formula (Ec = -sum_l p_l Tr[S_l G_l]).
! The kernel symmetry K(beta-tau,omega) = K(tau,-omega) guarantees u_l has a
! definite, alternating parity, but rather than assume a library-internal
! l-indexing convention (e.g. par(l) = (-1)**(l-1)), measure it directly:
! evaluate u_l at 3 probe points tau and their mirrors beta-tau, and take the
! rounded ratio at whichever of the 3 points has the largest |u_l(tau)| (this
! avoids dividing by a near-zero value at a node of a highly oscillatory
! high-l function).
!=========================================================================
subroutine scgw_compute_parity(funcs, par)
  type(C_PTR), intent(in) :: funcs
  real(dp), intent(out)   :: par(:)
  !=====
  integer                 :: lf, il, idx_par
  real(dp)                :: tt(3), btt(3)
  real(dp), allocatable   :: num_l(:, :), den_l(:, :)
  !=====

  lf = SIZE(par)

  tt(:)  = scgw_beta * [0.17_dp, 0.29_dp, 0.41_dp]
  btt(:) = scgw_beta - tt(:)

  allocate(num_l(3, lf), den_l(3, lf))
  call sir_eval_u(funcs, btt, num_l)
  call sir_eval_u(funcs, tt, den_l)
  do il=1, lf
    idx_par = MAXLOC(ABS(den_l(:, il)), DIM=1)
    par(il) = ANINT(num_l(idx_par, il)/den_l(idx_par, il))

    ! It looks like parity is always par(l) = (-1)**(l-1)
    ! but Claude does not trust this and prefer to check it manually
    ! Let me check that Claude is right:
    if( ABS( par(il) - (-1)**(il-1) ) > 1.0e-10_dp ) then
      call die('scgw_compute_parity: parity is not as expected')
    end if
  end do
  deallocate(num_l, den_l)


end subroutine scgw_compute_parity


!=========================================================================
subroutine sir_fit_dd(sampling, values, coeffs)
  type(C_PTR), intent(in)           :: sampling
  real(dp), intent(in), contiguous  :: values(:, :, :)
  real(dp), intent(out), contiguous :: coeffs(:, :, :)
  !=====
  integer(C_INT) :: dims(3), status
  !=====

  dims(:) = [INT(SIZE(values, 1), C_INT), INT(SIZE(values, 2), C_INT), INT(SIZE(values, 3), C_INT)]
  call timer_scgw_sparseir%start()
  status = spir_sampling_fit_dd(sampling, C_NULL_PTR, IR_ORDER_COLUMN_MAJOR, 3_C_INT, dims, 2_C_INT, values, coeffs)
  call timer_scgw_sparseir%stop()
  call sparseir_check(status, 'spir_sampling_fit_dd')

end subroutine sir_fit_dd


!=========================================================================
! Attempt to "poorman"-parallelize this
subroutine sir_fit_zd(sampling, values, coeffs)
  type(C_PTR), intent(in)              :: sampling
  complex(dp), intent(in), contiguous  :: values(:, :, :)
  real(dp), intent(out), contiguous    :: coeffs(:, :, :)
  !=====
  integer(C_INT) :: dims(3), status
  integer        :: n2, npts, lsize
  integer        :: nq_base, nq_rem, nq_chunk, q_lo, q_hi
  complex(dp), allocatable :: values_chunk(:, :, :)
  real(dp), allocatable    :: coeffs_chunk(:, :, :)
  !=====

  call timer_scgw_sparseir%start()
  if( poorman%nproc == 1 ) then
    ! serial fast path: skip the chunk copy-in/copy-out machinery below
    dims(:) = [INT(SIZE(values, 1), C_INT), INT(SIZE(values, 2), C_INT), INT(SIZE(values, 3), C_INT)]
    status = spir_sampling_fit_zd(sampling, C_NULL_PTR, IR_ORDER_COLUMN_MAJOR, 3_C_INT, dims, 2_C_INT, values, coeffs)
    call sparseir_check(status, 'spir_sampling_fit_zd')

  else

    n2    = SIZE(values, 1)
    npts  = SIZE(values, 3)
    lsize = SIZE(coeffs, 3)

    nq_base = n2 / poorman%nproc
    nq_rem  = MODULO(n2, poorman%nproc)
    if( poorman%rank < nq_rem ) then
      nq_chunk = nq_base + 1
      q_lo     = poorman%rank*nq_chunk + 1
    else
      nq_chunk = nq_base
      q_lo     = nq_rem*(nq_base+1) + (poorman%rank-nq_rem)*nq_base + 1
    end if
    q_hi = q_lo + nq_chunk - 1

    coeffs(:, :, :) = 0.0_dp

    if( nq_chunk > 0 ) then
      allocate(values_chunk(n2, nq_chunk, npts), coeffs_chunk(n2, nq_chunk, lsize))
      values_chunk(:, :, :) = values(:, q_lo:q_hi, :)

      dims(:) = [INT(n2, C_INT), INT(nq_chunk, C_INT), INT(npts, C_INT)]
      status = spir_sampling_fit_zd(sampling, C_NULL_PTR, IR_ORDER_COLUMN_MAJOR, 3_C_INT, dims, 2_C_INT, &
                                     values_chunk, coeffs_chunk)
      call sparseir_check(status, 'spir_sampling_fit_zd')

      coeffs(:, q_lo:q_hi, :) = coeffs_chunk(:, :, :)
      deallocate(values_chunk, coeffs_chunk)
    end if

    call poorman%sum(coeffs)
  end if
  call timer_scgw_sparseir%stop()

end subroutine sir_fit_zd


!=========================================================================
subroutine sir_eval_dz(sampling, coeffs, values)
  type(C_PTR), intent(in)              :: sampling
  real(dp), intent(in), contiguous     :: coeffs(:, :, :)
  complex(dp), intent(out), contiguous :: values(:, :, :)
  !=====
  integer(C_INT) :: dims(3), status
  !=====

  dims(:) = [INT(SIZE(coeffs, 1), C_INT), INT(SIZE(coeffs, 2), C_INT), INT(SIZE(coeffs, 3), C_INT)]
  call timer_scgw_sparseir%start()
  status = spir_sampling_eval_dz(sampling, C_NULL_PTR, IR_ORDER_COLUMN_MAJOR, 3_C_INT, dims, 2_C_INT, coeffs, values)
  call timer_scgw_sparseir%stop()
  call sparseir_check(status, 'spir_sampling_eval_dz')

end subroutine sir_eval_dz

#else

!=========================================================================
! MOLGW was compiled without sparse-ir support: SPARSEIR_ROOT was not set
! and/or -DHAVE_SPARSE_IR was not added to CPPFLAGS (see my_machine.arch and
! src/Makefile). This minimal stub is compiled in that case instead of the
! real implementation above, so that MOLGW as a whole links cleanly with no
! dependency whatsoever on sparse-ir-rs; any attempt to actually run scGW
! (postscf='SCGW') then fails cleanly through call die() below.
!=========================================================================
subroutine calculate_scgw(occupation, energy, c_matrix, &
                          hamiltonian_kinetic, hamiltonian_nucleus, hamiltonian_fock, nuc_nuc, escgw)
  real(dp), intent(in)  :: occupation(:, :), energy(:, :)
  real(dp), intent(in)  :: c_matrix(:, :, :)
  real(dp), intent(in)  :: hamiltonian_kinetic(:, :), hamiltonian_nucleus(:, :)
  real(dp), intent(in)  :: hamiltonian_fock(:, :, :)
  real(dp), intent(in)  :: nuc_nuc
  real(dp), intent(out) :: escgw
  !=====

  escgw = 0.0_dp
  call die('calculate_scgw: MOLGW was compiled without sparse-ir support. ' // &
           'Set SPARSEIR_ROOT to a sparse-ir-rs checkout and add -DHAVE_SPARSE_IR ' // &
           'to CPPFLAGS in my_machine.arch, then recompile, to enable postscf=SCGW.')

end subroutine calculate_scgw

#endif

end module m_scgw
!=========================================================================
