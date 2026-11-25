# TODO

This file lists low-priority enhancements and cleanups that may or may not be done in the future.
It is only a memo: do not work on these items unless explicitly asked.

## Genuine-RI exchange (`setup_exchange_genuine_ri`, `setup_exchange_genuine_ri_cmplx`)

- Genuine-RI exchange, reduce Y slices to their owner only (`src/m_hamiltonian_twobodies.f90`,
  loop over `iproc` in `setup_exchange_genuine_ri` and `setup_exchange_genuine_ri_cmplx`).
  1. Measure first: on a large genuine-RI case (nbf ~ 1000, naux ~ 3000, >= 16 ranks), time the
     `world%sum` calls of the loop (barrier before each, summed over `iproc` and spins) against
     the whole routine. Continue only if the sums take more than ~30%.
  2. Add an optional `root` to `mpic_sum_dp`/`mpic_sum_cdp` (`src/m_mpi_tools.f90`): absent ->
     MPI_ALLREDUCE as now; present -> MPI_REDUCE with MPI_IN_PLACE on the root and a small dummy
     receive buffer elsewhere (no aliasing). Use `root=iproc` in both branches of the loop.
  3. Check: nh3_genuine_ri_hf.in and h_in_he_rt_hf_genuine.in with --np 1/2/3
     (--mpirun "mpirun --oversubscribe"), then the full `make test NP=4`.

