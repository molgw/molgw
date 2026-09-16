# implementation of self-consistent GW in MOLGW

File `scgw_dg_v1.py` provides a valid and tested implementation of scGW using finite temperature formalism
based on pyscf and sparse-ir libraries

Goal:
translate the python code into MOLGW fortran routines.

Instructions:
Do not write text in this file.
Just tickmark the items when they are done

Plan

- [x] create a module `m_sparse_ir_tools.f90` following the spirit of `m_libxc_tools.f90` that contains all the interfaces to call the C API of sparce-ir using `ISO_C_BINDING`
I don't want to fortran bindings.
- [x] adapt the Makefile so to be able to link with MOLGW with sparse-ir and compile `m_sparse_ir_tools.f90`
- [x] create a new file `m_scgw.f90` that contains a routine `calculate_scgw()` that implements the scGW loop, mimicing the python code.
Limit the code the restricted HF starting point `nspin=1`, `scf='HF'`.
Do not treat MPI or OPENMP parallelism at this stage. Only consider 1 core.
- [x] turn the hardcoded scGW parameters (`scgw_beta`, `scgw_ir_eps`, `scgw_wmax_fact`, `scgw_maxiter`, `scgw_mix`, `scgw_e_tol`, `scgw_s_tol`) into input variables in `input_variables.yaml` and regenerate the automatic files with `utils/input_variables.py`
- [x] insert call to `calculate_scgw()` in the main molgw.f90 when input variable is set to `postscf='SCGW'`
- [x] create three test files for He atom, LiH and CO molecules running scgw in serial in cc-pVDZ basis.
Add them to the test suite.  Check that the MOLGW implementation gives the same result as `scgw_dg_v1.py`
- [x] define new timers with the methods from `m_timing.f90` to evaluate the hotspots of the scGW calculations, define a overall timer of the complete scGW calculations in routine `calculate_scgw()`
- [x] create new AO->MO transform routine and array `eri_3center_mo_t` with order nstate x nstate x naux x nspin. Create the corresponding destroy routine to deallocate.
- [x] in m_scgw, replace the use of eri_3center_mo with eri_3center_mo_t. Check that the 3 scgw tests pass, ask for my permission to commit
- [x] in m_scgw.f90 avoid the function/routines inside routines with "contains". Move them out. Remove dimensions in calls with they can be obtained in the routine with SIZE()
- [x] restructure gtf, gtb, gtbr, sc_t, pi_tau, pi_iv, wc_iv, wc_tf, cf, cs, cg, sc_iw, sc_iw_new to (n2,n2,npts).  Check that the 3 scgw tests pass, ask for my permission to commit
- [x] code should compile without library sparse-ir. Add a preprocessing #if defined(HAVE_SPARSE_IR) encapsulating the complete routine in m_scgw.f90. If not defined, exit from scGW with `call die`. Create an output in m_io/header to output the linkage with sparse-ir. Create a "requirement" HAVE_SPARSE_IR in the test suite so to skip the scGW tests if not compiled with sparse-ir.
- [x] add more precise timers in m_scgw.f90 to obtain sub-timings for the calls to sparse-ir and DGEMM and inverse
- [x] use methods clean_allocate and clean_deallocate to monitor memory for large arrays in m_scgw.f90. Monitor those with 3 indices.
- [x] propose a plan to use poorman MPI parallelism to distribute the workload among MPI tasks in particular around the inversions in Dyson and in polarizability
- [x] distribute the `itau` loop in `scgw_polarizability_tau` over `poorman` MPI tasks (round-robin via MODULO, zero pi_tau on every rank first, one `poorman%sum(pi_tau)` after the loop). Check that the 3 scgw tests pass at NP=1, NP=2 and NP=4, ask for my permission to commit
- [x] distribute the `itau` loop in `scgw_selfenergy_tau` over `poorman` MPI tasks the same way (one `poorman%sum(sc_t)` after the loop). Check that the 3 scgw tests pass at NP=1, NP=2 and NP=4, ask for my permission to commit
- [x] distribute the `iwb` loop (screened interaction Wc = (1-Pi)^-1 Pi) in `calculate_scgw` over `poorman` MPI tasks (one `poorman%sum(wc_iv_cmplx)` after the loop). Check that the 3 scgw tests pass at NP=1, NP=2 and NP=4, ask for my permission to commit
- [x] distribute the `iw` loop in `scgw_solve_dyson_at_mu` over `poorman` MPI tasks (one `poorman%sum(dg_iw)` after the loop). Check that the 3 scgw tests pass at NP=1, NP=2 and NP=4, ask for my permission to commit
- [x] in m_scgw.f90, prepare a helper routine to hide SCALAPACK data transposition.
The purpose is to be to redistribute arrays like (n1, nwb) that are distributed on columns into (nwb, n1) that are also distributed on columns.
- [x] extract from calculate_scgw routine the part enclosed by timer timer_scgw_screened_w. Make it an independant subroutine.
- [x] use scalapack transposition to distribute workload and memory inside the new routine scgw_screened_w_tau. Input and output are NOT meant to be distributed, just the intermediate quantities, like wc_coeffs wc_iv_cmplx
- [x] move calls to timer_scgw_polarizability%start/stop, sir_fit_dd and sir_eval_dz inside scgw_polarizability_tau. Make pi_tau and pi_coeffs internal arrays of scgw_polarizability_tau.
- [x] move calls to timer_scgw_selfenergy, sir_fit_dd, sir_eval_dz inside scgw_selfenergy_tau. Make sc_t and cs internal arrays of scgw_selfenergy_tau.
- [x] make ec calculation (Galitski-Migdal correlation energy) internal in scgw_selfenergy_tau. cs is to be made internal too.
- [x] inject the code of sir_fit_dd and sir_eval_dz in scgw_polarizability_tau to make it tunable.
- [x] purpose is to memory distribute pi_iv_cmplx over the last index nwb using the internal SCALAPACK cntxt cntxt_sgw.
In scgw_polarizability_tau, do not introduce full sized arrays. pi_tau, pi_coeffs should be local copies. Do scalapack transpositions as in scgw_screened_w_tau to distribute over naux2 index when calling spir_sampling_fit_dd and spir_sampling_eval_dz.
Eliminate pi_iv_cmplx_full. Transform pi_iv_cmplx into a real-valued array pi_iv_real everywhere in the module.
- [x] last large array is wc_tf. Use ntauf_local instead of ntauf for the last index. Modify scgw_screened_w_tau and scgw_selfenergy_tau routines accordingly
- [x] remove the self-consistent check on scgw_s_tol, remove this input variable
- [x] in a new version of the python script scgw_dg_v5.py, there is a section 7 that implements the search of HOMO and LUMO energies with extended Koopman's theorem. Translate this in the m_scgw.f90 with a new routine named scgw_ekt()
- [x] in a new subroutine inside m_scgw.f90, code an analytic continuation strategy based on sigmac or deltaG (up to you), to evaluate the HOMO and LUMO energies. Output them.
- [x] current code is restricted to HF mean-field input, generalize it to any global hybrid functional (no range separation). Don't forget the Vxc expectation values in Dyson equation. Remove the hard stop on scf='HF'
- [x] implement DIIS mixing in scgw. Do not reuse the routines in m_scf.f90. Create new internal routines in scgw. Create input variable scgw_diis_history (default=3).
- [x] in m_scgw.f90, print scGW total energy, and scGW AC HOMO and LUMO into the main yaml output file.
- [x] in scgw_analytic_continuation, eliminate the "nlevel" logics. Do the pade fitting and continuation for all those MO whose index is in between homo-selfenergy_state_range and homo+selfenergy state_range. Output all those states in the yaml file and in the stdout. Determine HOMO energy by finding the maximal scGW energy for occupied MO that are calculated and not by its index. Determine LUMO energy in the analogous manner using the minium energy of the calculated states
