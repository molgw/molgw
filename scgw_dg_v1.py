#!/usr/bin/env python
"""
scgw_dg.py -- Prototype: fully self-consistent finite-temperature GW for
closed-shell molecules, in the (fixed) HF MO basis, formulated in terms of
    dG = G - G_HF
and using the intermediate representation (IR) with sparse sampling
(sparse-ir library) for all imaginary-time / Matsubara storage & transforms.

Dependencies:  pip install pyscf sparse-ir

Conventions (spatial orbitals, restricted / closed shell)
---------------------------------------------------------
G(tau)   = -<T c(tau) c^+(0)>,  tau in (0,beta),  G(tau+beta) = -G(tau)
G_HF,p(tau)  = -(1-f_p) e^{-(eps_p-mu) tau},   f = Fermi function
G_HF,p(iw_n) = 1 / (iw_n + mu - eps_p)
RI integrals: (pq|rs) = sum_P B[P,p,q] B[P,r,s]   (Coulomb metric absorbed in B)
Pi_PQ(tau)   = -2 sum_{pqrs} B_Ppq G_qr(tau) G_sp(beta-tau) B_Qrs   (spin-summed
               RPA bubble; note G(-tau) = -G(beta-tau) supplies the sign)
Wc(inu)      = (1 - Pi(inu))^{-1} Pi(inu)          ("dressed" W_c = v^{1/2}...v^{1/2})
Sigma_c(tau) = - sum_{PQ,rs} B_Ppr G_rs(tau) Wc_PQ(tau) B_Qsq       (per spin)
Dyson (solved for dG directly, keeps exact 1/(iw)^2 tail):
    dG(iw) = [1 - G_HF(iw) M(iw)]^{-1} G_HF(iw) M(iw) G_HF(iw),
    M(iw)  = dF + Sigma_c(iw),   dF = F[gamma] - F_HF = veff[gamma - gamma_HF]
Density:  gamma = -2 G(tau -> beta^-)  =  diag(2 f(eps-mu)) - 2 dG(beta)
Energy:   E = E_nuc + Tr[h gamma] + 1/2 Tr[gamma veff(gamma)] + Ec_GM
    Ec_GM = (1/beta) sum_n Tr[Sigma_c(iw_n) G(iw_n)]
          = -int_0^beta dtau Tr[Sigma_c(tau) G(beta-tau)]
          = -sum_l p_l Tr[S_l G_l]     (IR coefficients; p_l = parity of u_l
                                        under tau -> beta - tau)
"""

import numpy as np
from scipy.optimize import brentq
from pyscf import gto, scf, df, lib
import sparse_ir

# =============================== parameters ================================
#ATOM      = "O 0 0 0; H 0 0.757 0.587; H 0 -0.757 0.587"
ATOM      = "Li 0. 0. 0.; H 0. 0. 1.2"
BASIS     = "cc-pvqz"
BETA      = 100.0          # 1/Ha; effectively T=0 as long as beta*gap >> 1
IR_EPS    = 1e-7           # IR basis accuracy
WMAX_FACT = 3.0            # wmax = WMAX_FACT * (spectral spread of HF)
MAXITER   = 60
MIX       = 0.4            # linear mixing of Sigma_c and dF
E_TOL     = 1e-8
S_TOL     = 1e-6           # keep S_TOL >~ 10*IR_EPS: the Sigma residual
                           # bottoms out at the IR/sparse-sampling accuracy

# ====================== 1. Molecule and reference HF =======================
mol = gto.M(atom=ATOM, basis=BASIS, verbose=0)
mf  = scf.RHF(mol).run()
C, eps = mf.mo_coeff, mf.mo_energy
nmo, nocc, nelec = len(eps), mol.nelectron // 2, mol.nelectron
h_mo  = C.T @ mf.get_hcore() @ C
E_nuc = mol.energy_nuc()
gamma_hf0 = np.diag([2.0]*nocc + [0.0]*(nmo-nocc))
idx = np.arange(nmo)
print(f"RHF: E = {mf.e_tot:.8f} Ha | nmo = {nmo} | gap = {eps[nocc]-eps[nocc-1]:.3f} Ha")

# =============== 2. Density-fitted MO integrals B[P,p,q] ===================
mydf = df.DF(mol, auxbasis=df.addons.make_auxbasis(mol)).build()
naux = mydf.get_naoaux()
B, p0 = np.empty((naux, nmo, nmo)), 0
for chunk in mydf.loop():
    b = lib.unpack_tril(chunk)
    B[p0:p0+b.shape[0]] = np.einsum('Pmn,mp,nq->Ppq', b, C, C, optimize=True)
    p0 += b.shape[0]
print(f"RI:  naux = {naux}")

# ================= 3. IR bases and sparse sampling grids ===================
wmax = WMAX_FACT * (eps.max() - eps.min())
bset = sparse_ir.FiniteTempBasisSet(BETA, wmax, eps=IR_EPS)
bF, bB = bset.basis_f, bset.basis_b
stF, swF = bset.smpl_tau_f, bset.smpl_wn_f     # fermionic samplings
stB, swB = bset.smpl_tau_b, bset.smpl_wn_b     # bosonic samplings
tauF, tauB = stF.sampling_points, stB.sampling_points
iwF = 1j*np.pi*swF.sampling_points/BETA        # fermionic i*omega_n values
UF_tauF  = bF.u(tauF)                          # (L_F, ntF)
UF_tauB  = bF.u(tauB)
UF_tauBr = bF.u(BETA - tauB)
UF_beta  = bF.u(np.array([BETA]))[:, 0]
UB_tauF  = bB.u(tauF)                          # bosonic u_l at fermionic taus
# parity p_l of u_l under tau -> beta - tau (needed for the GM energy)
tt   = BETA*np.array([0.17, 0.29, 0.41])
num, den = bF.u(BETA-tt), bF.u(tt)
par  = np.array([np.round(num[l, np.argmax(abs(den[l]))]/den[l, np.argmax(abs(den[l]))])
                 for l in range(bF.size)])
assert np.all(np.abs(par) == 1.0)
print(f"IR:  Lambda = {BETA*wmax:.0f} | L_F = {bF.size} | L_B = {bB.size}")

# ========================= 4. building blocks ==============================
def fermi(x):
    return 0.5*(1.0 - np.tanh(0.5*BETA*x))            # 1/(e^{beta x}+1), stable

def g_hf_tau(tau, mu):
    """Diagonal G_HF,p(tau) = -(1-f_p) e^{-(eps_p-mu) tau}, tau in [0,beta].
    Exponent -x*t - log(1+e^{-beta x}) is <= 0 for both signs of x: stable."""
    x, t = eps - mu, np.asarray(tau)[:, None]
    return -np.exp(-x*t - np.logaddexp(0.0, -BETA*x))

def solve_dyson(mu, dF, Sc_iw):
    """dG(iw) on the sparse fermionic frequencies."""
    g0 = 1.0/(iwF[:, None] + mu - eps)                    # (nw, nmo) diagonal
    dG = np.empty((len(iwF), nmo, nmo), complex)
    I  = np.eye(nmo)
    for k in range(len(iwF)):
        M   = dF + Sc_iw[k]
        G0M = g0[k][:, None]*M                            # diag(g0) @ M
        dG[k] = np.linalg.solve(I - G0M, G0M * g0[k][None, :])
    return dG

def dG_coeffs_and_dgamma(dG_iw):
    cF = swF.fit(dG_iw, axis=0).real                      # IR coeffs (real)
    return cF, -2.0*np.einsum('l,lpq->pq', UF_beta, cF)   # dgamma = -2 dG(beta)

def nelec_of_mu(mu, dF, Sc_iw):
    _, dgam = dG_coeffs_and_dgamma(solve_dyson(mu, dF, Sc_iw))
    return 2*fermi(eps-mu).sum() + np.trace(dgam)

def veff_mo(dm):
    """J[dm] - 1/2 K[dm] in the MO basis from RI (dm spin-summed)."""
    J = np.einsum('Ppq,P->pq', B, np.einsum('Prs,rs->P', B, dm))
    K = np.einsum('Ppr,rs,Psq->pq', B, dm, B, optimize=True)
    return J - 0.5*K

# ========================= 5. self-consistency loop ========================
Sc_iw = np.zeros((len(iwF), nmo, nmo), complex)
dF    = np.zeros((nmo, nmo))
E_old, mu = mf.e_tot, 0.5*(eps[nocc-1] + eps[nocc])

for it in range(1, MAXITER+1):
    # ---- chemical potential: Tr gamma = nelec (smooth at finite T) --------
    mu = brentq(lambda m: nelec_of_mu(m, dF, Sc_iw) - nelec,
                eps.min()-2.0, eps.max()+2.0, xtol=1e-11)
    dG_iw = solve_dyson(mu, dF, Sc_iw)
    cF, dgam = dG_coeffs_and_dgamma(dG_iw)
    gamma = np.diag(2*fermi(eps-mu)) + dgam

    # ---- static (Hartree + exchange) update, exact in the corr. density --
    dF = (1-MIX)*dF + MIX*veff_mo(gamma - gamma_hf0)

    # ---- G on the tau grids: G = G_HF + dG --------------------------------
    GtF  = np.einsum('lt,lpq->tpq', UF_tauF,  cF); GtF [:, idx, idx] += g_hf_tau(tauF, mu)
    GtB  = np.einsum('lt,lpq->tpq', UF_tauB,  cF); GtB [:, idx, idx] += g_hf_tau(tauB, mu)
    GtBr = np.einsum('lt,lpq->tpq', UF_tauBr, cF); GtBr[:, idx, idx] += g_hf_tau(BETA-tauB, mu)

    # ---- polarizability Pi(tau_B), transform to bosonic i*nu --------------
    Pi = np.empty((len(tauB), naux, naux))
    for k in range(len(tauB)):
        D     = np.einsum('Ppq,qr->Ppr', B, GtB[k],  optimize=True)
        E_    = np.einsum('Ppr,sp->Prs', D, GtBr[k], optimize=True)
        Pi[k] = -2.0*np.einsum('Prs,Qrs->PQ', E_, B,  optimize=True)
    Pi_iv = swB.evaluate(stB.fit(Pi, axis=0), axis=0).real

    # ---- screened interaction Wc(inu) = (1-Pi)^{-1} Pi, back to tau -------
    Wc_iv = np.empty_like(Pi_iv)
    Iaux  = np.eye(naux)
    for k in range(Pi_iv.shape[0]):
        Wc_iv[k] = np.linalg.solve(Iaux - Pi_iv[k], Pi_iv[k])
    Wc_tF = np.einsum('lt,lPQ->tPQ', UB_tauF, swB.fit(Wc_iv, axis=0).real)

    # ---- self-energy Sigma_c(tau_F) = -G(tau) Wc(tau), to iw --------------
    Sc_t = np.empty((len(tauF), nmo, nmo))
    for k in range(len(tauF)):
        T       = np.einsum('Ppr,rs->Pps', B, GtF[k],   optimize=True)
        U       = np.einsum('PQ,Pps->Qps', Wc_tF[k], T, optimize=True)
        Sc_t[k] = -np.einsum('Qps,Qsq->pq', U, B,       optimize=True)
    cS        = stF.fit(Sc_t, axis=0)
    Sc_iw_new = swF.evaluate(cS, axis=0)
    dS        = np.max(np.abs(Sc_iw_new - Sc_iw))
    Sc_iw     = (1-MIX)*Sc_iw + MIX*Sc_iw_new

    # ---- Galitskii-Migdal energy ------------------------------------------
    cG    = stF.fit(GtF, axis=0)                       # IR coeffs of full G
    Ec    = -np.einsum('l,lpq,lqp->', par, cS, cG)
    E_tot = (E_nuc + np.einsum('pq,qp->', h_mo, gamma)
             + 0.5*np.einsum('pq,qp->', veff_mo(gamma), gamma) + Ec)

    decay = np.max(np.abs(cF[-1]))/max(np.max(np.abs(cF[0])), 1e-300)
    print(f"it {it:2d}  E = {E_tot:.8f}  Ec = {Ec:.6f}  mu = {mu:.4f}  "
          f"Tr dgam = {np.trace(dgam):+.2e}  |dSigma| = {dS:.2e}  IR-decay = {decay:.1e}")
    if abs(E_tot - E_old) < E_TOL and dS < S_TOL:
        print("Converged.")
        break
    E_old = E_tot

print(f"\nscGW total energy : {E_tot:.8f} Ha")
print(f"HF total energy   : {mf.e_tot:.8f} Ha")
print(f"GM correlation    : {Ec:.8f} Ha")
n_occ = np.linalg.eigvalsh(gamma)[::-1]
print("nat-orb occupations (top 8):", np.array2string(n_occ[:8], precision=4))
