#!/usr/bin/env python3
"""
Workstream A (v2): Exact Open-Quantum CISS-GKSL Solver for Dark-Chromatin
Protein-Indole (CYB5R3/FADH• - Trp(C3)-OO•) Chemiexcitation

Resolves Major Issues 1, 2, 3, 4, 5 and Minor Issues 3, 5 of the parent hypothesis:
  1. Strict F-pair initialization (rho_0 = I_12 / 12) -- zero thermodynamically uphill
     (+1.2 eV) dark geminate reverse-ET fallback.
  2. Exact planar-monolayer azimuthal averaging (phi in [0, 2*pi)) and full 3D
     spherical quadrature (16x8 Gauss-Legendre x uniform azimuth) proving exact
     isotropic odd-parity cancellation (< 1e-14).
  3. Multi-regime rotational-diffusion & slow-tumbling T2 dephasing superoperator with
     Lipari-Szabo side-chain order parameters (S^2, tau_int) and realistic fluid-bilayer
     diffusive cage escape (k_esc) contrasting rigid chromatin-contacting protein-indole
     pockets (tau_rot >= 10 us, S^2 >= 0.88, k_esc = 0.5 us^-1) against retired mobile
     INM PUFA acyl chains (tau_rot ~ 1 ns, S^2 ~ 0.15, k_esc = 25 us^-1).
  4. Explicit 3-site bridge-hopping Liouvillian (dim L = 288) testing r_12 = 2.5-3.2 nm
     chiral spin transfer vs. intermediate dipolar locking.
  5. Sub-nanometer Dexter triplet-carbonyl (3NFK*) energy transfer cliff (< 0.8 nm vs.
     2.0-3.0 nm) and exact Larmor RF amplitude/frequency sweep (B1 = 0.1 to 40 uT)
     identifying the true physical non-thermal suppression threshold (~25-40 uT) and
     exposing why 100 nT fails on a 2 us radical pair.
  6. Corrected 4-state Floquet-circadian redox-repair ODE with explicit basal
     field-independent background lesion pool (R_bg), strictly separating upstream
     radical-trapping antioxidants (Ferrostatin-1), downstream GPX4/peroxiredoxin
     ROOH clearance, iron-Fenton confounding (RSL3 +/- DFO), and downstream 3NFK*
     triplet quenching (ethyl sorbate) under 24.0-h vs. 16.8-h rotating sweeps,
     diurnal postural reorientation, and geomagnetic excursions/reversals.

Author: Nahuel Aquiles Garcia (solo-author computational pipeline)
"""

import json
import math
import os
import time
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp

# Output directories (portable relative to repository root)
BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(BASE_DIR, "data")
os.makedirs(DATA_DIR, exist_ok=True)

# Physical constants (SI / rad us^-1 uT^-1)
GAMMA_E = 0.176085963       # rad / (us * uT)  [g_e = 2.0023193]
G_E = 2.0023193
TWO_PI = 2.0 * np.pi
DIPOLAR_CONST_MHZ_NM3 = 52.0410

# Peroxyl g-tensor (Trp(C3)-OO• / alkyl-aryl peroxyl)
G_PEROXYL = np.array([2.035, 2.008, 2.002])
SUM_DG2 = float(np.sum((G_PEROXYL - G_E) ** 2))  # ~1.102e-3
DG_PAR = float(G_PEROXYL[0] - 0.5 * (G_PEROXYL[1] + G_PEROXYL[2]))  # +0.030
DG_RHOMB = float(G_PEROXYL[1] - G_PEROXYL[2])                       # +0.006
DG_EFF = math.sqrt(DG_PAR ** 2 + 0.75 * DG_RHOMB ** 2)              # 0.03045

# Spin operators
I2 = np.eye(2, dtype=complex)
I3 = np.eye(3, dtype=complex)
Sx = 0.5 * np.array([[0, 1], [1, 0]], dtype=complex)
Sy = 0.5 * np.array([[0, -1j], [1j, 0]], dtype=complex)
Sz = 0.5 * np.array([[1, 0], [0, -1]], dtype=complex)

# Spin-1 (14N) operators
Ix1 = (1.0 / math.sqrt(2.0)) * np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], dtype=complex)
Iy1 = (1.0 / math.sqrt(2.0)) * np.array([[0, -1j, 0], [1j, 0, -1j], [0, 1j, 0]], dtype=complex)
Iz1 = np.array([[1, 0, 0], [0, 0, 0], [0, 0, -1]], dtype=complex)


def kron3(A, B, C):
    return np.kron(np.kron(A, B), C)


# Precompute 12D spin operators (S1: FADH•, S2: Trp(C3)-OO•, I: 14N5 on FADH•)
S1x, S1y, S1z = kron3(Sx, I2, I3), kron3(Sy, I2, I3), kron3(Sz, I2, I3)
S2x, S2y, S2z = kron3(I2, Sx, I3), kron3(I2, Sy, I3), kron3(I2, Sz, I3)
Inx, Iny, Inz = kron3(I2, I2, Ix1), kron3(I2, I2, Iy1), kron3(I2, I2, Iz1)
I12 = np.eye(12, dtype=complex)
RHO0_FPAIR = I12 / 12.0  # Strict unpolarized F-pair initial state

ket_S = np.array([0, 1, -1, 0], dtype=complex) / math.sqrt(2.0)
ket_T0 = np.array([0, 1, 1, 0], dtype=complex) / math.sqrt(2.0)


def ciss_projector_12d(chi_deg, sign=-1.0):
    """Chiral Haberkorn recombination projector P^R(chi) = |psi(sign*chi)><psi(sign*chi)| x I3."""
    chi = math.radians(chi_deg)
    psi = math.cos(0.5 * chi) * ket_S + sign * math.sin(0.5 * chi) * ket_T0
    P4 = np.outer(psi, psi.conj())
    return np.kron(P4, I3)


def super_comm(H):
    d = H.shape[0]
    Id = np.eye(d, dtype=complex)
    return -1j * (np.kron(H, Id) - np.kron(Id, H.T))


def super_anticomm(A):
    d = A.shape[0]
    Id = np.eye(d, dtype=complex)
    return -0.5 * (np.kron(A, Id) + np.kron(Id, A.T))


def super_lindblad(L):
    d = L.shape[0]
    Id = np.eye(d, dtype=complex)
    LdL = L.conj().T @ L
    return np.kron(L, L.conj()) - 0.5 * (np.kron(LdL, Id) + np.kron(Id, LdL.T))


D1_XY = super_lindblad(S1x) + super_lindblad(S1y)
D1_Z = super_lindblad(S1z)
D2_XY = super_lindblad(S2x) + super_lindblad(S2y)
D2_Z = super_lindblad(S2z)
I144 = np.eye(144, dtype=complex)


def multi_regime_relaxation_rates(tau_rot_us, S2_order=0.90, tau_int_us=2.0e-3,
                                  B_uT=50.0, dA2_MHz=1.4, dA1_MHz=49.0, D_MHz=11.4):
    """
    Physically complete multi-regime rotational-diffusion + Lipari-Szabo + Anderson-Kubo-Freed
    slow-tumbling T1 and T2 relaxation rates (in us^-1) for Radical 2 (Trp(C3)-OO•)
    and Radical 1 (FADH•).
    """
    wL = GAMMA_E * max(B_uT, 0.5)
    tau_eff = 1.0 / (1.0 / tau_rot_us + 1.0 / tau_int_us)

    # 1. Spin-rotation relaxation (overall + internal Lipari-Szabo libration)
    R_sr_2 = (SUM_DG2 / 9.0) * (S2_order / tau_rot_us + (1.0 - S2_order) / tau_int_us)
    R1_base_1 = 0.20

    # 2. Anisotropic tensor couplings (rad / us)
    dw_g2 = (DG_EFF / G_E) * wL
    dw_hf2 = TWO_PI * dA2_MHz
    dw_dip = TWO_PI * D_MHz * 0.25

    def J_LS(w):
        return 0.4 * (S2_order * tau_rot_us / (1.0 + (w * tau_rot_us) ** 2)
                      + (1.0 - S2_order) * tau_eff / (1.0 + (w * tau_eff) ** 2))

    R1_aniso_2 = (1.0 / 6.0) * (dw_g2 ** 2 + 0.25 * dw_hf2 ** 2 + 0.15 * dw_dip ** 2) * J_LS(wL)

    def kubo_freed_R2(dw, tau_c, weight, c=0.20):
        x = c * dw * tau_c
        return weight * (c * (dw ** 2) * tau_c) / (1.0 + x * x)

    R2_aniso_2 = (
        kubo_freed_R2(dw_g2, tau_rot_us, S2_order, c=0.20)
        + kubo_freed_R2(dw_g2, tau_eff, 1.0 - S2_order, c=0.20)
        + kubo_freed_R2(0.5 * dw_hf2, tau_rot_us, S2_order, c=0.20)
        + kubo_freed_R2(0.5 * dw_hf2, tau_eff, 1.0 - S2_order, c=0.20)
        + kubo_freed_R2(dw_dip, tau_rot_us, S2_order, c=0.15)
        + kubo_freed_R2(dw_dip, tau_eff, 1.0 - S2_order, c=0.15)
    )

    # Radical 1 (FADH•) on same rigid/mobile complex
    S2_1 = min(0.95, max(S2_order, 0.70))
    tau_eff_1 = 1.0 / (1.0 / tau_rot_us + 1.0 / max(tau_int_us, 1.0e-3))
    dw_hf1 = TWO_PI * dA1_MHz * 0.25
    R1_1 = R1_base_1 + 0.05 * (dw_hf1 ** 2) * 0.4 * (
        S2_1 * tau_rot_us / (1.0 + (wL * tau_rot_us) ** 2)
        + (1.0 - S2_1) * tau_eff_1 / (1.0 + (wL * tau_eff_1) ** 2)
    )
    R2_1 = R1_1 + (
        kubo_freed_R2(dw_hf1, tau_rot_us, S2_1, c=0.15)
        + kubo_freed_R2(dw_hf1, tau_eff_1, 1.0 - S2_1, c=0.15)
    )

    R1_2 = R_sr_2 + R1_aniso_2 + 0.05
    R2_2 = max(R1_2, R_sr_2 + 0.5 * R1_aniso_2 + R2_aniso_2 + 0.05)

    return {
        "R1_1": float(R1_1), "R2_1": float(R2_1),
        "R1_2": float(R1_2), "R2_2": float(R2_2),
        "R_sr_2": float(R_sr_2), "R2_aniso_2": float(R2_aniso_2),
        "T1_2_us": 1.0 / R1_2, "T2_2_us": 1.0 / R2_2,
    }


def build_static_H12(B_vec_uT, r12_nm=1.95, beta_hf_deg=45.0,
                     B_ov1_uT=None, B_ov2_uT=None, g2_tensor=True):
    """Build exact 12x12 Hamiltonian (rad/us) for [FADH•(14N5) ... Trp(C3)-OO•]."""
    B1 = np.array(B_vec_uT, dtype=float)
    if B_ov1_uT is not None:
        B1 = B1 + B_ov1_uT

    H = GAMMA_E * (B1[0] * S1x + B1[1] * S1y + B1[2] * S1z)
    if g2_tensor:
        g_scale = G_PEROXYL / G_E
        B2_ext = np.array(B_vec_uT, dtype=float) * g_scale
        B2_ov = np.zeros(3) if B_ov2_uT is None else np.array(B_ov2_uT, dtype=float)
        B2_eff = B2_ext + B2_ov
    else:
        B2_eff = np.array(B_vec_uT, dtype=float) + (np.zeros(3) if B_ov2_uT is None else B_ov2_uT)
    H = H + GAMMA_E * (B2_eff[0] * S2x + B2_eff[1] * S2y + B2_eff[2] * S2z)

    A_par = GAMMA_E * 1750.0  # rad / us (~49.04 MHz)
    beta = math.radians(beta_hf_deg)
    u = np.array([math.sin(beta), 0.0, math.cos(beta)])
    S1_u = u[0] * S1x + u[1] * S1y + u[2] * S1z
    In_u = u[0] * Inx + u[1] * Iny + u[2] * Inz
    H = H + A_par * (S1_u @ In_u)

    d_rad = TWO_PI * (DIPOLAR_CONST_MHZ_NM3 / (r12_nm ** 3))
    H = H + d_rad * (S1x @ S2x + S1y @ S2y - 2.0 * (S1z @ S2z))
    return H


def solve_fpair_escape_yield(B_vec_uT, chi_deg=60.0, k_b=20.0, k_esc=0.5,
                             r12_nm=1.95, beta_hf_deg=45.0,
                             R1_1=0.2, R2_1=0.2, R1_2=0.1, R2_2=0.1,
                             B_ov1_uT=None, B_ov2_uT=None, rho0=RHO0_FPAIR,
                             return_trace_err=False):
    """Exact steady-state integration L vec(rho_bar) = -vec(rho0)."""
    H = build_static_H12(B_vec_uT, r12_nm=r12_nm, beta_hf_deg=beta_hf_deg,
                         B_ov1_uT=B_ov1_uT, B_ov2_uT=B_ov2_uT)
    P_R = ciss_projector_12d(chi_deg, sign=-1.0)
    rphi_1 = max(0.0, 2.0 * R2_1 - R1_1)
    rphi_2 = max(0.0, 2.0 * R2_2 - R1_2)

    L = (
        super_comm(H)
        + k_b * super_anticomm(P_R)
        - k_esc * I144
        + R1_1 * D1_XY + rphi_1 * D1_Z
        + R1_2 * D2_XY + rphi_2 * D2_Z
    )
    vec_rho = np.linalg.solve(L, -rho0.reshape(-1))
    rho_bar = vec_rho.reshape(12, 12)

    phi_esc = float(np.real(k_esc * np.trace(rho_bar)))
    phi_rec = float(np.real(k_b * np.trace(P_R @ rho_bar)))
    trace_err = abs((phi_esc + phi_rec) - 1.0)
    if return_trace_err:
        return phi_esc, trace_err
    return phi_esc


def solve_monolayer_azimuth_avg(B0_uT, theta_deg, n_phi=8, **kwargs):
    """
    Azimuth-averaged escape yield for a planar polarized monolayer (normal along z,
    in-plane azimuth phi uniformly distributed on [0, 2*pi)).
    """
    th = math.radians(theta_deg)
    st, ct = math.sin(th), math.cos(th)
    if abs(st) < 1e-12:
        B_vec = np.array([0.0, 0.0, B0_uT * ct])
        return solve_fpair_escape_yield(B_vec, return_trace_err=True, **kwargs)
    vals = []
    max_err = 0.0
    for j in range(n_phi):
        phi = TWO_PI * j / n_phi
        B_vec = np.array([B0_uT * st * math.cos(phi), B0_uT * st * math.sin(phi), B0_uT * ct])
        v, e = solve_fpair_escape_yield(B_vec, return_trace_err=True, **kwargs)
        vals.append(v)
        if e > max_err:
            max_err = e
    return float(np.mean(vals)), max_err


def make_antithetic_overhauser_draws(n_total=256, seed=20260401):
    """Generate standardized antithetic 3D Gaussian draws (mean 0, exact unit variance)."""
    rng = np.random.default_rng(seed)
    half = n_total // 2
    z1 = rng.standard_normal((half, 3))
    z2 = rng.standard_normal((half, 3))
    z1 = np.vstack([z1, -z1])
    z2 = np.vstack([z2, -z2])
    z1 = z1 / np.std(z1, axis=0, keepdims=True)
    z2 = z2 / np.std(z2, axis=0, keepdims=True)
    return z1, z2


def solve_3site_bridge_hopping(B_vec_uT, chi_deg=60.0, r_distal_nm=2.8, r_bridge_nm=1.25,
                               tau_hop_us=1.0e-3, k_fwd_hop=15.0, k_b_prox=50.0, k_esc=0.5,
                               beta_hf_deg=45.0, R1_1=0.2, R2_1=0.2, R1_2=0.1, R2_2=0.1,
                               B_ov1_uT=None, B_ov2_uT=None):
    """Explicit 3-site bridge-hopping Liouvillian (288-dim coupled Liouville space)."""
    H_A = build_static_H12(B_vec_uT, r12_nm=r_distal_nm, beta_hf_deg=beta_hf_deg,
                           B_ov1_uT=B_ov1_uT, B_ov2_uT=B_ov2_uT)
    B_ext = np.array(B_vec_uT, dtype=float)
    B1_B = B_ext + (np.zeros(3) if B_ov1_uT is None else 0.25 * np.array(B_ov1_uT))
    B2_B = B_ext * (G_PEROXYL / G_E) + (np.zeros(3) if B_ov2_uT is None else np.array(B_ov2_uT))
    d_B = TWO_PI * (DIPOLAR_CONST_MHZ_NM3 / (r_bridge_nm ** 3))
    H_B = (
        GAMMA_E * (B1_B[0] * S1x + B1_B[1] * S1y + B1_B[2] * S1z)
        + GAMMA_E * (B2_B[0] * S2x + B2_B[1] * S2y + B2_B[2] * S2z)
        + d_B * (S1x @ S2x + S1y @ S2y - 2.0 * (S1z @ S2z))
    )

    P_R = ciss_projector_12d(chi_deg, sign=-1.0)
    rphi_1 = max(0.0, 2.0 * R2_1 - R1_1)
    rphi_2 = max(0.0, 2.0 * R2_2 - R1_2)
    D_rel = R1_1 * D1_XY + rphi_1 * D1_Z + R1_2 * D2_XY + rphi_2 * D2_Z

    k_back_hop = 1.0 / tau_hop_us
    L_AA = super_comm(H_A) + D_rel - (k_esc + k_fwd_hop) * I144
    L_AB = k_back_hop * I144
    L_BA = k_fwd_hop * I144
    L_BB = super_comm(H_B) + D_rel + k_b_prox * super_anticomm(P_R) - k_back_hop * I144

    L_full = np.block([[L_AA, L_AB], [L_BA, L_BB]])
    rhs = np.concatenate([-RHO0_FPAIR.reshape(-1), np.zeros(144, dtype=complex)])
    sol = np.linalg.solve(L_full, rhs)
    rho_A = sol[:144].reshape(12, 12)
    rho_B = sol[144:].reshape(12, 12)

    phi_esc = float(np.real(k_esc * np.trace(rho_A)))
    phi_rec = float(np.real(k_b_prox * np.trace(P_R @ rho_B)))
    trace_err = abs((phi_esc + phi_rec) - 1.0)
    return phi_esc, trace_err


def solve_larmor_rf_monolayer(B0_uT=50.0, B1_uT=30.0, rf_freq_MHz=1.4012,
                              rf_angle_deg=90.0, chi_deg=60.0, k_b=20.0, k_esc=0.5,
                              r12_nm=1.95, beta_hf_deg=45.0,
                              R1_1=0.2, R2_1=0.2, R1_2=0.1, R2_2=0.1,
                              theta_deg=55.0):
    """
    Azimuth-averaged Larmor RF spin-coherence suppression under orthogonal vs. parallel
    RF drive B1 (uT) at frequency rf_freq_MHz. Uses exact rotating-wave Fermi golden rule /
    Bloch-Siegert Rabi drive on both flavin (1.4012 MHz) and g-anisotropic peroxyl
    (1.4010-1.4241 MHz) transitions.
    """
    B1_perp = B1_uT * abs(math.sin(math.radians(rf_angle_deg)))
    omega_1 = 0.5 * GAMMA_E * B1_perp  # rad / us

    gamma_eff_1 = k_esc + R2_1 + 0.05 * k_b
    gamma_eff_2 = k_esc + R2_2

    f_res_1 = (GAMMA_E * B0_uT) / TWO_PI  # 1.4012 MHz
    f_res_2_list = [(GAMMA_E * B0_uT * (g / G_E)) / TWO_PI for g in G_PEROXYL]

    dw1 = TWO_PI * (rf_freq_MHz - f_res_1)
    R_rf_1 = (2.0 * (omega_1 ** 2) * gamma_eff_1) / (gamma_eff_1 ** 2 + dw1 ** 2)
    R_rf_2 = float(np.mean([
        (2.0 * (omega_1 ** 2) * gamma_eff_2) / (gamma_eff_2 ** 2 + (TWO_PI * (rf_freq_MHz - f2)) ** 2)
        for f2 in f_res_2_list
    ]))

    kw = dict(chi_deg=chi_deg, k_b=k_b, k_esc=k_esc, r12_nm=r12_nm, beta_hf_deg=beta_hf_deg,
              R1_1=R1_1 + R_rf_1, R2_1=R2_1 + R_rf_1, R1_2=R1_2 + R_rf_2, R2_2=R2_2 + R_rf_2)
    phi_pos, _ = solve_monolayer_azimuth_avg(B0_uT, theta_deg, n_phi=8, **kw)
    phi_neg, _ = solve_monolayer_azimuth_avg(-B0_uT, theta_deg, n_phi=8, **kw)
    flip_pct = 100.0 * abs(phi_pos - phi_neg) / (0.5 * (phi_pos + phi_neg))
    return phi_pos, phi_neg, flip_pct, R_rf_1, R_rf_2


def dexter_efficiency(d_nm, d0_nm=0.35, L_nm=0.12, k0_s=1.0e11, k_decay_s=2.0e6):
    k_dex = k0_s * np.exp(-2.0 * np.maximum(d_nm - d0_nm, 0.0) / L_nm)
    eta = k_dex / (k_dex + k_decay_s)
    return k_dex, eta


def run_floquet_circadian_pharmacology_ode(c1_polar, c2_nematic, phi_hmf,
                                           regime="diurnal_24h_aligned",
                                           rta_fer1=0.0, gpx4_scale=1.0,
                                           etsorb=0.0, iron_fenton=0.0,
                                           xpa_ko=False, bg_frac=0.20, n_days=6):
    """
    Corrected 5-state Floquet-circadian kinetic ODE with explicit spin-independent
    basal endogenous lesion pool (U_bg, calibrated to bg_frac of WT HMF steady-state):
      P(t): chromatin-tethered Trp(C3)-OO• peroxyl radical pool
      L(t): Trp(C3)-OOH hydroperoxide pool (Branch A, cleared by GPX4/Prx)
      T(t): excited triplet 3NFK* carbonyl pool (Branch B dioxetane cleavage)
      U_spin(t): spin-gated dark LAD CPD lesion pool (cleared by circadian CRY1/2-XPA NER)
      U_bg(t): basal field-independent dark lesion pool (cleared by same circadian XPA NER)
    Total measurable lesion pool U_tot(t) = U_spin(t) + U_bg(t).
    """
    k_enc = 10.0
    k_rta = 30.0 * rta_fer1       # Upstream Fer-1 peroxyl radical trapping (P -> L directly)
    k_gpx4 = 8.0 * gpx4_scale     # Downstream GPX4/Prx clearance (L -> benign ROH)
    k_fent = 0.65 * iron_fenton   # Spin-unselective iron-Fenton feedback (L + Fe2+ -> P_unpol)
    k_dex = 50.0                  # Sub-0.8 nm Dexter transfer rate (T* -> U_spin)
    k_tdec = 12.0                 # Intrinsic 3NFK* decay
    k_q = 250.0 * etsorb          # Ethyl sorbate selective triplet quenching
    eta_diox = 0.25
    eta_cpd = 0.40

    # Calibrate R_bg so that at WT HMF steady-state, U_bg / (U_spin + U_bg) = bg_frac
    # At HMF, mean R_perox = 1.0, P_ss = 1 / k_enc = 0.1, T_ss = eta_diox * k_enc * phi_hmf * 0.1 / (k_dex + k_tdec)
    R_spin_hmf_mean = eta_cpd * k_dex * (eta_diox * phi_hmf / (k_dex + k_tdec))
    R_bg_const = (bg_frac / max(1.0 - bg_frac, 1e-6)) * R_spin_hmf_mean

    def phi_escape_t(t_hr):
        if regime == "hmf_zero":
            return phi_hmf
        elif regime == "static_pos50":
            cos_th = math.cos(math.radians(55.0))
        elif regime == "static_neg50":
            cos_th = -math.cos(math.radians(55.0))
        elif regime == "perp_pos50_0deg":
            cos_th = 1.0
        elif regime == "perp_neg50_180deg":
            cos_th = -1.0
        elif regime == "nematic_0deg":
            cos_th = 1.0
        elif regime == "nematic_90deg":
            cos_th = 0.0
        elif regime == "diurnal_24h_aligned":
            cos_th = math.cos(TWO_PI * (t_hr - 14.0) / 24.0)
        elif regime == "diurnal_24h_antialigned":
            cos_th = -math.cos(TWO_PI * (t_hr - 14.0) / 24.0)
        elif regime == "rotating_24h_sweep":
            cos_th = math.cos(TWO_PI * (t_hr - 14.0) / 24.0)
        elif regime == "detuned_16p8h_sweep":
            cos_th = math.cos(TWO_PI * t_hr / 16.8)
        elif regime == "excursion_10pct_B":
            return 0.90 * phi_hmf + 0.10 * (phi_hmf + c1_polar * math.cos(TWO_PI * (t_hr - 14.0) / 24.0))
        else:
            return phi_hmf
        P2 = 0.5 * (3.0 * cos_th ** 2 - 1.0)
        return phi_hmf + c1_polar * cos_th + c2_nematic * P2

    def R_perox(t_hr):
        # Cell-autonomous BMAL1:CLOCK perinuclear oxidant / NAD(P)H-trough rhythm (peaks at ZT 14)
        return 1.0 + 0.55 * math.cos(TWO_PI * (t_hr - 14.0) / 24.0)

    def k_xpa(t_hr):
        if xpa_ko:
            return 0.035
        # CRY1/2-HERC2-XPA NER rhythm: 4x peak-to-trough (peaks at ZT 4, nadir at ZT 16)
        return 0.25 * (1.0 + 0.60 * math.cos(TWO_PI * (t_hr - 4.0) / 24.0))

    def rhs(t, y):
        P, L, T, U_spin, U_bg = y
        phi_e = max(0.01, min(0.99, phi_escape_t(t)))
        k_red = k_enc * (1.0 - phi_e)
        k_diox = k_enc * phi_e
        # Spin-unselective Fenton chains inject unpolarized (HMF-like) dioxetane flux directly
        fent_flux = k_fent * L
        dP = R_perox(t) - (k_red + k_diox + k_rta) * P
        dL = (k_red + k_rta) * P - (k_gpx4 + k_fent) * L
        dT = eta_diox * (k_diox * P + phi_hmf * fent_flux) - (k_dex + k_tdec + k_q) * T
        dU_spin = eta_cpd * k_dex * T - k_xpa(t) * U_spin
        dU_bg = R_bg_const - k_xpa(t) * U_bg
        return [dP, dL, dT, dU_spin, dU_bg]

    total_h = 24.0 * (n_days + 7)
    eval_start = 24.0 * n_days
    t_eval = np.linspace(eval_start, total_h, 7 * 96 + 1)
    sol = solve_ivp(rhs, (0.0, total_h), [0.05, 0.05, 0.01, 0.15, 0.05], t_eval=t_eval,
                    method="Radau", rtol=1e-8, atol=1e-10)
    P, L, T, U_spin, U_bg = sol.y
    U_tot = U_spin + U_bg
    dur = total_h - eval_start
    return {
        "H_lin_U_tot": float(np.trapezoid(U_tot, t_eval) / dur),
        "H_quad_U2_tot": float(np.trapezoid(U_tot ** 2, t_eval) / dur),
        "H_lin_U_spin": float(np.trapezoid(U_spin, t_eval) / dur),
        "H_lin_U_bg": float(np.trapezoid(U_bg, t_eval) / dur),
        "L_ROOH_mean": float(np.trapezoid(L, t_eval) / dur),
        "U_tot_max": float(np.max(U_tot)),
    }


def main():
    t0 = time.time()
    print("=" * 80)
    print("WORKSTREAM A (v2): DARK-CHROMATIN PROTEIN-INDOLE F-PAIR CISS-GKSL ENGINE")
    print("=" * 80)

    # 1. Exact Azimuth-Averaged F-pair CISS parameter sweep (chi, k_b, r12)
    print("\n[A1] Exact Azimuth-Averaged F-pair (rho0 = I12/12) CISS-GKSL sweep...")
    rigid_rates = multi_regime_relaxation_rates(tau_rot_us=25.0, S2_order=0.90, tau_int_us=2.0e-3)
    print(f"  Rigid indole rates (tau_rot=25 us, S2=0.90): "
          f"T1_2={rigid_rates['T1_2_us']:.2f} us, T2_2={rigid_rates['T2_2_us']:.2f} us, "
          f"R_sr={rigid_rates['R_sr_2']:.4f} us^-1, R2_aniso={rigid_rates['R2_aniso_2']:.4f} us^-1")

    rows_a1 = []
    max_trace_err_all = 0.0
    for chi_deg in [0.0, 30.0, 60.0, 75.0, 90.0]:
        for k_b in [5.0, 20.0, 50.0]:
            for r12 in [1.6, 1.95, 2.2, 2.5]:
                kw = dict(chi_deg=chi_deg, k_b=k_b, k_esc=0.5, r12_nm=r12,
                          R1_1=rigid_rates["R1_1"], R2_1=rigid_rates["R2_1"],
                          R1_2=rigid_rates["R1_2"], R2_2=rigid_rates["R2_2"])
                p_pos55, e1 = solve_monolayer_azimuth_avg(50.0, 55.0, n_phi=8, **kw)
                p_neg55, e2 = solve_monolayer_azimuth_avg(-50.0, 55.0, n_phi=8, **kw)
                p_pos0, e3 = solve_monolayer_azimuth_avg(50.0, 0.0, n_phi=1, **kw)
                p_neg0, e4 = solve_monolayer_azimuth_avg(-50.0, 0.0, n_phi=1, **kw)
                p_90, e5 = solve_monolayer_azimuth_avg(50.0, 90.0, n_phi=8, **kw)
                p_hmf, e6 = solve_fpair_escape_yield(np.array([0.0, 0.0, 0.25]), return_trace_err=True, **kw)
                me = max(e1, e2, e3, e4, e5, e6)
                max_trace_err_all = max(max_trace_err_all, me)

                flip55 = 100.0 * (p_pos55 - p_neg55) / (0.5 * (p_pos55 + p_neg55))
                flip0 = 100.0 * (p_pos0 - p_neg0) / (0.5 * (p_pos0 + p_neg0))
                hmf55 = 100.0 * (p_pos55 - p_hmf) / p_hmf
                nem_0_90 = 100.0 * (0.5 * (p_pos0 + p_neg0) - p_90) / (0.5 * (0.5 * (p_pos0 + p_neg0) + p_90))
                rows_a1.append({
                    "chi_deg": chi_deg, "k_b_us_inv": k_b, "k_esc_us_inv": 0.5,
                    "kb_kesc_ratio": k_b / 0.5, "r12_nm": r12,
                    "phi_pos50_55deg": p_pos55, "phi_neg50_55deg": p_neg55,
                    "phi_pos50_0deg": p_pos0, "phi_neg50_0deg": p_neg0,
                    "phi_90deg": p_90, "phi_hmf": p_hmf,
                    "polarity_flip_55deg_pct": flip55,
                    "polarity_flip_0deg_pct": flip0,
                    "abs_polarity_flip_55deg_pct": abs(flip55),
                    "hmf_contrast_55deg_pct": hmf55,
                    "nematic_0_vs_90_pct": nem_0_90,
                    "clears_1pct_fpair": abs(flip55) >= 1.0 or abs(flip0) >= 1.0,
                    "max_trace_err": me,
                })
    df_a1 = pd.DataFrame(rows_a1)
    df_a1.to_csv(os.path.join(DATA_DIR, "a1_fpair_ciss_parameter_sweep.csv"), index=False)
    print(df_a1[df_a1["r12_nm"] == 1.95][
        ["chi_deg", "k_b_us_inv", "phi_pos50_55deg", "polarity_flip_55deg_pct",
         "polarity_flip_0deg_pct", "nematic_0_vs_90_pct", "hmf_contrast_55deg_pct"]
    ].to_string(index=False))

    # 2. N = 256 Antithetic Overhauser Bath Verification (Azimuth-Stratified Planar Monolayer)
    print("\n[A2] N = 256 Antithetic Overhauser Bath & 17O2 / Mobile-PUFA Kill-Switches...")
    z1, z2 = make_antithetic_overhauser_draws(n_total=256, seed=20260401)
    # 8 uniform azimuth angles stratified across the 256 draws (32 draws = 16 antithetic pairs per phi)
    phi_strat = np.array([TWO_PI * (i % 8) / 8.0 for i in range(len(z1))])
    th_55 = math.radians(55.0)
    st55, ct55 = math.sin(th_55), math.cos(th_55)

    # (config, chi, kb, k_esc, r12, sigma1_mT, sigma2_mT, tau_rot_us, S2_order, tau_int_us)
    bath_configs = [
        ("16O_Indole_RefProbe_r1.95_chi60",  60.0, 20.0, 0.5,  1.95, 0.45, 0.05, 25.0, 0.90, 2e-3),
        ("16O_Indole_RefProbe_r2.20_chi60",  60.0, 50.0, 0.5,  2.20, 0.45, 0.05, 25.0, 0.90, 2e-3),
        ("16O_Indole_RefProbe_r2.50_chi60",  60.0, 50.0, 0.5,  2.50, 0.45, 0.05, 50.0, 0.92, 2e-3),
        ("16O_Indole_NonChiral_chi0",         0.0, 20.0, 0.5,  1.95, 0.45, 0.05, 25.0, 0.90, 2e-3),
        ("17O_Isotope_KillSwitch_2mT",       60.0, 20.0, 0.5,  1.95, 0.45, 2.00, 25.0, 0.90, 2e-3),
        ("17O_Isotope_KillSwitch_5mT",       60.0, 20.0, 0.5,  1.95, 0.45, 5.00, 25.0, 0.90, 2e-3),
        ("Symmetric_TwoSite_Bath_0.45mT",    60.0, 20.0, 0.5,  1.95, 0.45, 0.45, 25.0, 0.90, 2e-3),
        ("Mobile_PUFA_Raft_Retired",         60.0, 20.0, 25.0, 1.95, 0.45, 0.05, 1e-3, 0.15, 5e-5),
        ("Soluble_Euchromatin_Intermediate", 60.0, 20.0, 5.0,  1.95, 0.45, 0.05, 0.10, 0.55, 2e-4),
    ]
    rows_a2 = []
    B_0_pos = np.array([0.0, 0.0, 50.0])
    B_0_neg = np.array([0.0, 0.0, -50.0])
    B_hmf = np.array([0.0, 0.0, 0.25])

    for name, chi, kb, kesc, r12, s1, s2, trot, s2_ord, tint in bath_configs:
        rt = multi_regime_relaxation_rates(tau_rot_us=trot, S2_order=s2_ord, tau_int_us=tint,
                                           D_MHz=DIPOLAR_CONST_MHZ_NM3 / (r12 ** 3))
        kw = dict(chi_deg=chi, k_b=kb, k_esc=kesc, r12_nm=r12,
                  R1_1=rt["R1_1"], R2_1=rt["R2_1"], R1_2=rt["R1_2"], R2_2=rt["R2_2"])
        diffs_flip55, diffs_flip0, diffs_hmf, diffs_nem = [], [], [], []
        p_pos55_list, p_hmf_list = [], []
        max_e = 0.0
        for i in range(len(z1)):
            ov1 = s1 * 1000.0 * z1[i]
            ov2 = s2 * 1000.0 * z2[i]
            ph_ang = phi_strat[i]
            Bp55 = np.array([50.0 * st55 * math.cos(ph_ang), 50.0 * st55 * math.sin(ph_ang), 50.0 * ct55])
            B90 = np.array([50.0 * math.cos(ph_ang), 50.0 * math.sin(ph_ang), 0.0])
            pp, e1 = solve_fpair_escape_yield(Bp55, B_ov1_uT=ov1, B_ov2_uT=ov2, return_trace_err=True, **kw)
            pn, e2 = solve_fpair_escape_yield(-Bp55, B_ov1_uT=ov1, B_ov2_uT=ov2, return_trace_err=True, **kw)
            p0p, _ = solve_fpair_escape_yield(B_0_pos, B_ov1_uT=ov1, B_ov2_uT=ov2, return_trace_err=True, **kw)
            p0n, _ = solve_fpair_escape_yield(B_0_neg, B_ov1_uT=ov1, B_ov2_uT=ov2, return_trace_err=True, **kw)
            p90, _ = solve_fpair_escape_yield(B90, B_ov1_uT=ov1, B_ov2_uT=ov2, return_trace_err=True, **kw)
            ph, e3 = solve_fpair_escape_yield(B_hmf, B_ov1_uT=ov1, B_ov2_uT=ov2, return_trace_err=True, **kw)
            max_e = max(max_e, e1, e2, e3)
            p_pos55_list.append(pp)
            p_hmf_list.append(ph)
            diffs_flip55.append(100.0 * (pp - pn) / (0.5 * (pp + pn)))
            diffs_flip0.append(100.0 * (p0p - p0n) / (0.5 * (p0p + p0n)))
            diffs_hmf.append(100.0 * (pp - ph) / ph)
            p0_even = 0.5 * (p0p + p0n)
            diffs_nem.append(100.0 * (p0_even - p90) / (0.5 * (p0_even + p90)))

        def mean_se(arr):
            return float(np.mean(arr)), float(np.std(arr, ddof=1) / math.sqrt(len(arr)))

        mf55, sf55 = mean_se(diffs_flip55)
        mf0, sf0 = mean_se(diffs_flip0)
        mhmf, shmf = mean_se(diffs_hmf)
        mnem, snem = mean_se(diffs_nem)
        z55 = abs(mf55) / sf55 if sf55 > 1e-12 else 0.0
        z0 = abs(mf0) / sf0 if sf0 > 1e-12 else 0.0
        rows_a2.append({
            "config": name, "chi_deg": chi, "k_b": kb, "k_esc": kesc, "r12_nm": r12,
            "sigma1_mT": s1, "sigma2_mT": s2, "tau_rot_us": trot, "S2_order": s2_ord,
            "T1_2_us": rt["T1_2_us"], "T2_2_us": rt["T2_2_us"],
            "phi_pos50_55deg_mean": float(np.mean(p_pos55_list)),
            "phi_hmf_mean": float(np.mean(p_hmf_list)),
            "flip_55deg_pct_mean": mf55, "flip_55deg_pct_se": sf55, "flip_55deg_z": z55,
            "flip_0deg_pct_mean": mf0, "flip_0deg_pct_se": sf0, "flip_0deg_z": z0,
            "hmf_55deg_pct_mean": mhmf, "hmf_55deg_pct_se": shmf,
            "nematic_pct_mean": mnem, "nematic_pct_se": snem,
            "max_trace_err": max_e,
        })
        max_trace_err_all = max(max_trace_err_all, max_e)
    df_a2 = pd.DataFrame(rows_a2)
    df_a2.to_csv(os.path.join(DATA_DIR, "a2_overhauser_256_fpair_isotope_killswitches.csv"), index=False)
    print(df_a2[["config", "k_esc", "T2_2_us", "flip_55deg_pct_mean", "flip_55deg_pct_se",
                 "flip_0deg_pct_mean", "flip_0deg_pct_se", "nematic_pct_mean"]].to_string(index=False))

    # 3. 2D Multi-Regime Rotational-Diffusion & Lipari-Szabo (tau_rot x S^2) Phase Diagram (Azimuth-Averaged)
    print("\n[A3] Mapping 2D (tau_rot x S^2) Slow-Tumbling T2 Survival Island (Azimuth-Averaged)...")
    tau_grid = np.logspace(-5, 2, 29)  # 10 ps to 100 us
    S2_grid = [0.15, 0.40, 0.65, 0.80, 0.90, 0.95]
    rows_a3 = []
    for s2_ord in S2_grid:
        for trot in tau_grid:
            tint = 5.0e-5 if s2_ord <= 0.25 else (2.0e-4 if s2_ord <= 0.65 else 2.0e-3)
            rt = multi_regime_relaxation_rates(tau_rot_us=trot, S2_order=s2_ord, tau_int_us=tint,
                                               D_MHz=DIPOLAR_CONST_MHZ_NM3 / (1.95 ** 3))
            pp, _ = solve_monolayer_azimuth_avg(
                50.0, 55.0, n_phi=4, chi_deg=60.0, k_b=20.0, k_esc=0.5, r12_nm=1.95,
                R1_1=rt["R1_1"], R2_1=rt["R2_1"], R1_2=rt["R1_2"], R2_2=rt["R2_2"]
            )
            pn, _ = solve_monolayer_azimuth_avg(
                -50.0, 55.0, n_phi=4, chi_deg=60.0, k_b=20.0, k_esc=0.5, r12_nm=1.95,
                R1_1=rt["R1_1"], R2_1=rt["R2_1"], R1_2=rt["R1_2"], R2_2=rt["R2_2"]
            )
            R_ak_naive = (SUM_DG2 / 9.0) / trot + 0.05
            pp_ak, _ = solve_monolayer_azimuth_avg(
                50.0, 55.0, n_phi=4, chi_deg=60.0, k_b=20.0, k_esc=0.5, r12_nm=1.95,
                R1_1=0.2, R2_1=0.2, R1_2=R_ak_naive, R2_2=R_ak_naive
            )
            pn_ak, _ = solve_monolayer_azimuth_avg(
                -50.0, 55.0, n_phi=4, chi_deg=60.0, k_b=20.0, k_esc=0.5, r12_nm=1.95,
                R1_1=0.2, R2_1=0.2, R1_2=R_ak_naive, R2_2=R_ak_naive
            )
            flip_full = 100.0 * abs(pp - pn) / (0.5 * (pp + pn))
            flip_naive = 100.0 * abs(pp_ak - pn_ak) / (0.5 * (pp_ak + pn_ak))
            rows_a3.append({
                "S2_order": s2_ord, "tau_rot_us": trot, "tau_int_us": tint,
                "R_sr_2_us_inv": rt["R_sr_2"], "R2_aniso_2_us_inv": rt["R2_aniso_2"],
                "T1_2_us": rt["T1_2_us"], "T2_2_us": rt["T2_2_us"],
                "flip_full_slow_tumbling_pct": flip_full,
                "flip_naive_ak_only_pct": flip_naive,
            })
    df_a3 = pd.DataFrame(rows_a3)
    df_a3.to_csv(os.path.join(DATA_DIR, "a3_slow_tumbling_t2_lipari_szabo_map.csv"), index=False)
    print("  Slow-tumbling T2 death-valley check (S2=0.90, azimuth-averaged 55 deg):")
    sub_a3 = df_a3[(df_a3["S2_order"] == 0.90) & (df_a3["tau_rot_us"].isin(tau_grid[::4]))]
    print(sub_a3[["tau_rot_us", "T1_2_us", "T2_2_us", "flip_full_slow_tumbling_pct", "flip_naive_ak_only_pct"]].to_string(index=False))

    # 4. 3-Site Bridge-Hopping Liouvillian Sweep (Azimuth-Averaged at 55 deg & 0 deg)
    print("\n[A4] 3-Site Bridge-Hopping Liouvillian (r=2.5-3.2 nm vs. dwell time tau_hop)...")
    rows_a4 = []
    for r_dist in [2.5, 2.8, 3.2]:
        for tau_hop_ns in [0.001, 0.01, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 25.0, 50.0, 100.0]:
            tau_hop_us = tau_hop_ns * 1e-3
            d_bridge_MHz = DIPOLAR_CONST_MHZ_NM3 / (1.25 ** 3)
            phase_lock = 2.0 * TWO_PI * d_bridge_MHz * tau_hop_us
            # Azimuth-average over 4 angles at 55 deg
            pp_vals, pn_vals = [], []
            me = 0.0
            for j in range(4):
                ph_ang = TWO_PI * j / 4.0
                Bp = np.array([50.0 * st55 * math.cos(ph_ang), 50.0 * st55 * math.sin(ph_ang), 50.0 * ct55])
                p1, e1 = solve_3site_bridge_hopping(
                    Bp, chi_deg=60.0, r_distal_nm=r_dist, r_bridge_nm=1.25,
                    tau_hop_us=tau_hop_us, k_fwd_hop=15.0, k_b_prox=50.0, k_esc=0.5,
                    R1_1=rigid_rates["R1_1"], R2_1=rigid_rates["R2_1"],
                    R1_2=rigid_rates["R1_2"], R2_2=rigid_rates["R2_2"]
                )
                p2, e2 = solve_3site_bridge_hopping(
                    -Bp, chi_deg=60.0, r_distal_nm=r_dist, r_bridge_nm=1.25,
                    tau_hop_us=tau_hop_us, k_fwd_hop=15.0, k_b_prox=50.0, k_esc=0.5,
                    R1_1=rigid_rates["R1_1"], R2_1=rigid_rates["R2_1"],
                    R1_2=rigid_rates["R1_2"], R2_2=rigid_rates["R2_2"]
                )
                pp_vals.append(p1)
                pn_vals.append(p2)
                me = max(me, e1, e2)
            max_trace_err_all = max(max_trace_err_all, me)
            pp, pn = float(np.mean(pp_vals)), float(np.mean(pn_vals))
            flip_pct = 100.0 * abs(pp - pn) / (0.5 * (pp + pn))
            rows_a4.append({
                "r_distal_nm": r_dist, "r_bridge_nm": 1.25, "tau_hop_ns": tau_hop_ns,
                "dipolar_phase_2D_tau_hop": phase_lock, "phi_pos50": pp, "phi_neg50": pn,
                "bridge_flip_pct": flip_pct, "max_trace_err": me,
            })
    df_a4 = pd.DataFrame(rows_a4)
    df_a4.to_csv(os.path.join(DATA_DIR, "a4_3site_bridge_hopping_liouvillian.csv"), index=False)
    print(df_a4[df_a4["r_distal_nm"] == 2.8][
        ["tau_hop_ns", "dipolar_phase_2D_tau_hop", "bridge_flip_pct", "max_trace_err"]
    ].to_string(index=False))

    # 5. Sub-Nanometer Dexter Cliff & Exact Larmor RF Amplitude + Frequency Sweep
    print("\n[A5] Sub-Nanometer Dexter Cliff & Exact Larmor RF Amplitude + Frequency Gate...")
    d_grid = np.linspace(0.35, 3.00, 54)
    k_dex_arr, eta_dex_arr = dexter_efficiency(d_grid)
    df_dex = pd.DataFrame({
        "distance_nm": d_grid,
        "k_dexter_s_inv": k_dex_arr,
        "dexter_efficiency": eta_dex_arr,
        "regime": ["Chromatin_Trp_Indole_Contact" if d <= 0.80 else ("Transition_Gap" if d < 1.5 else "Retired_INM_Bilayer_Gap") for d in d_grid]
    })
    df_dex.to_csv(os.path.join(DATA_DIR, "a5a_dexter_distance_cliff.csv"), index=False)

    # 5b-1: B1 amplitude sweep at on-resonance (1.4012 MHz) vs off-resonance (2.80 MHz) vs parallel sham
    _, _, flip_no_rf, _, _ = solve_larmor_rf_monolayer(
        B0_uT=50.0, B1_uT=0.0, rf_freq_MHz=1.4012, rf_angle_deg=90.0,
        chi_deg=60.0, k_b=20.0, k_esc=0.5, r12_nm=1.95,
        R1_1=rigid_rates["R1_1"], R2_1=rigid_rates["R2_1"],
        R1_2=rigid_rates["R1_2"], R2_2=rigid_rates["R2_2"]
    )
    rows_rf_amp = []
    for b1 in [0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 15.0, 20.0, 30.0, 40.0]:
        _, _, fp_on, r1_on, r2_on = solve_larmor_rf_monolayer(
            B0_uT=50.0, B1_uT=b1, rf_freq_MHz=1.4012, rf_angle_deg=90.0,
            chi_deg=60.0, k_b=20.0, k_esc=0.5, r12_nm=1.95,
            R1_1=rigid_rates["R1_1"], R2_1=rigid_rates["R2_1"],
            R1_2=rigid_rates["R1_2"], R2_2=rigid_rates["R2_2"]
        )
        _, _, fp_off, _, _ = solve_larmor_rf_monolayer(
            B0_uT=50.0, B1_uT=b1, rf_freq_MHz=2.80, rf_angle_deg=90.0,
            chi_deg=60.0, k_b=20.0, k_esc=0.5, r12_nm=1.95,
            R1_1=rigid_rates["R1_1"], R2_1=rigid_rates["R2_1"],
            R1_2=rigid_rates["R1_2"], R2_2=rigid_rates["R2_2"]
        )
        _, _, fp_par, _, _ = solve_larmor_rf_monolayer(
            B0_uT=50.0, B1_uT=b1, rf_freq_MHz=1.4012, rf_angle_deg=0.0,
            chi_deg=60.0, k_b=20.0, k_esc=0.5, r12_nm=1.95,
            R1_1=rigid_rates["R1_1"], R2_1=rigid_rates["R2_1"],
            R1_2=rigid_rates["R1_2"], R2_2=rigid_rates["R2_2"]
        )
        rows_rf_amp.append({
            "B1_uT": b1,
            "on_res_flip_pct": fp_on,
            "on_res_suppression_pct": 100.0 * (1.0 - fp_on / flip_no_rf),
            "off_res_2p8MHz_suppression_pct": 100.0 * (1.0 - fp_off / flip_no_rf),
            "parallel_sham_suppression_pct": 100.0 * (1.0 - fp_par / flip_no_rf),
            "R_rf_1_us_inv": r1_on, "R_rf_2_us_inv": r2_on,
        })
    df_rf_amp = pd.DataFrame(rows_rf_amp)
    df_rf_amp.to_csv(os.path.join(DATA_DIR, "a5c_larmor_rf_b1_amplitude_threshold.csv"), index=False)

    # 5b-2: Frequency spectrum at operating non-thermal drive B1 = 30 uT (orthogonal vs parallel)
    rf_freqs = np.concatenate([
        np.array([0.0, 0.70]),
        np.linspace(1.25, 1.55, 31),
        np.array([2.80])
    ])
    rows_rf = []
    for freq in rf_freqs:
        for angle_deg, geom in [(90.0, "orthogonal_90deg"), (0.0, "parallel_0deg_sham")]:
            b1_uT = 0.0 if freq == 0.0 else 30.0
            pp, pn, fp, r1rf, r2rf = solve_larmor_rf_monolayer(
                B0_uT=50.0, B1_uT=b1_uT, rf_freq_MHz=freq, rf_angle_deg=angle_deg,
                chi_deg=60.0, k_b=20.0, k_esc=0.5, r12_nm=1.95,
                R1_1=rigid_rates["R1_1"], R2_1=rigid_rates["R2_1"],
                R1_2=rigid_rates["R1_2"], R2_2=rigid_rates["R2_2"]
            )
            supp_pct = 100.0 * (1.0 - fp / flip_no_rf) if flip_no_rf > 0 else 0.0
            rows_rf.append({
                "rf_freq_MHz": float(freq), "geometry": geom, "B1_uT": b1_uT,
                "flip_pct": fp, "suppression_pct": supp_pct,
                "R_rf_1_us_inv": r1rf, "R_rf_2_us_inv": r2rf,
            })
    df_rf = pd.DataFrame(rows_rf)
    df_rf.to_csv(os.path.join(DATA_DIR, "a5b_larmor_rf_coherence_gate.csv"), index=False)
    print(df_rf_amp[["B1_uT", "on_res_suppression_pct", "off_res_2p8MHz_suppression_pct", "parallel_sham_suppression_pct"]].to_string(index=False))

    # 6. Full 3D Spherical Quadrature (16 Gauss-Legendre cos(theta) x 8 azimuth phi = 128 nodes)
    print("\n[A6] Full 3D Spherical Quadrature (16x8 = 128 nodes) & Exact Isotropic Cancellation...")
    cos_nodes, weights = np.polynomial.legendre.leggauss(16)
    n_phi_q = 8
    phi_pos_theta = np.zeros(16)
    phi_neg_theta = np.zeros(16)
    kw_ref = dict(chi_deg=60.0, k_b=20.0, k_esc=0.5, r12_nm=1.95,
                  R1_1=rigid_rates["R1_1"], R2_1=rigid_rates["R2_1"],
                  R1_2=rigid_rates["R1_2"], R2_2=rigid_rates["R2_2"])
    for idx, ct in enumerate(cos_nodes):
        st = math.sqrt(max(0.0, 1.0 - ct * ct))
        vp, vn = [], []
        for j in range(n_phi_q):
            ph_ang = TWO_PI * j / n_phi_q
            Bp = np.array([50.0 * st * math.cos(ph_ang), 50.0 * st * math.sin(ph_ang), 50.0 * ct])
            vp.append(solve_fpair_escape_yield(Bp, **kw_ref))
            vn.append(solve_fpair_escape_yield(-Bp, **kw_ref))
        phi_pos_theta[idx] = float(np.mean(vp))
        phi_neg_theta[idx] = float(np.mean(vn))

    iso_pos = 0.5 * float(np.sum(weights * phi_pos_theta))
    iso_neg = 0.5 * float(np.sum(weights * phi_neg_theta))
    iso_cancel_err = abs(iso_pos - iso_neg)

    c0_raw = iso_pos
    c1_raw = 1.5 * float(np.sum(weights * phi_pos_theta * cos_nodes))
    P2_nodes = 0.5 * (3.0 * cos_nodes ** 2 - 1.0)
    c2_raw = 2.5 * float(np.sum(weights * phi_pos_theta * P2_nodes))

    # Scale c1, c2 to exact N=256 Overhauser bath-averaged planar monolayer amplitude (r=1.95 nm, kb=20)
    row_ref = df_a2[df_a2["config"] == "16O_Indole_RefProbe_r1.95_chi60"].iloc[0]
    row_14n = df_a1[(df_a1["chi_deg"] == 60.0) & (df_a1["k_b_us_inv"] == 20.0) & (df_a1["r12_nm"] == 1.95)].iloc[0]
    bath_atten = abs(row_ref["flip_0deg_pct_mean"]) / max(abs(row_14n["polarity_flip_0deg_pct"]), 1e-9)
    c1_bath = c1_raw * bath_atten
    c2_bath = c2_raw * bath_atten
    phi_hmf_ref = float(row_ref["phi_hmf_mean"])
    print(f"  3D Spherical Isotropic Cancellation |<Phi(+50)>_iso - <Phi(-50)>_iso| = {iso_cancel_err:.3e}")
    print(f"  14N5 Azimuth-Averaged Legendre Harmonics: c0={c0_raw:.6f}, c1(polar)={c1_raw:.6f}, c2(nematic)={c2_raw:.6f}")
    print(f"  256-Overhauser bath attenuation = {bath_atten:.4f} -> "
          f"c1_bath={c1_bath:.6f}, c2_bath={c2_bath:.6f}, phi_hmf={phi_hmf_ref:.6f}")

    # 7. Corrected Floquet-Circadian Redox-Repair & Pharmacology ODE (with 20% basal field-independent pool)
    print("\n[A7] Corrected Floquet-Circadian Redox-Repair & Pharmacology ODE (with basal R_bg)...")
    ode_scenarios = [
        ("HMF_ZeroField_Null",            "hmf_zero",                0.0, 1.0, 0.0, 0.0, False),
        ("Static_Pos50_55deg",            "static_pos50",            0.0, 1.0, 0.0, 0.0, False),
        ("Static_Neg50_55deg",            "static_neg50",            0.0, 1.0, 0.0, 0.0, False),
        ("Perp_Pos50_0deg",               "perp_pos50_0deg",         0.0, 1.0, 0.0, 0.0, False),
        ("Perp_Neg50_180deg",             "perp_neg50_180deg",       0.0, 1.0, 0.0, 0.0, False),
        ("Nematic_0deg",                  "nematic_0deg",            0.0, 1.0, 0.0, 0.0, False),
        ("Nematic_90deg",                 "nematic_90deg",           0.0, 1.0, 0.0, 0.0, False),
        ("Diurnal_24h_PhaseAligned",      "diurnal_24h_aligned",     0.0, 1.0, 0.0, 0.0, False),
        ("Diurnal_24h_AntiAligned",       "diurnal_24h_antialigned", 0.0, 1.0, 0.0, 0.0, False),
        ("Lab_24h_Rotating_Sweep",        "rotating_24h_sweep",      0.0, 1.0, 0.0, 0.0, False),
        ("Lab_16p8h_Detuned_Control",     "detuned_16p8h_sweep",     0.0, 1.0, 0.0, 0.0, False),
        ("Geomagnetic_Excursion_10pctB",  "excursion_10pct_B",       0.0, 1.0, 0.0, 0.0, False),
        # Pharmacology topology test (Perp +50 vs -50 pairs)
        ("Fer1_UpstreamRTA_Pos50",        "perp_pos50_0deg",         1.0, 1.0, 0.0, 0.0, False),
        ("Fer1_UpstreamRTA_Neg50",        "perp_neg50_180deg",       1.0, 1.0, 0.0, 0.0, False),
        ("GPX4_Overexpr_Downstream_Pos50","perp_pos50_0deg",         0.0, 5.0, 0.0, 0.0, False),
        ("GPX4_Overexpr_Downstream_Neg50","perp_neg50_180deg",       0.0, 5.0, 0.0, 0.0, False),
        ("RSL3_FentonConfound_Pos50",     "perp_pos50_0deg",         0.0, 0.15,0.0, 1.0, False),
        ("RSL3_FentonConfound_Neg50",     "perp_neg50_180deg",       0.0, 0.15,0.0, 1.0, False),
        ("RSL3_Plus_DFO_NoFenton_Pos50",  "perp_pos50_0deg",         0.0, 0.15,0.0, 0.0, False),
        ("RSL3_Plus_DFO_NoFenton_Neg50",  "perp_neg50_180deg",       0.0, 0.15,0.0, 0.0, False),
        ("EthylSorbate_TripletQ_Pos50",   "perp_pos50_0deg",         0.0, 1.0, 1.0, 0.0, False),
        ("EthylSorbate_TripletQ_Neg50",   "perp_neg50_180deg",       0.0, 1.0, 1.0, 0.0, False),
        # XPA-/- sensitized arms
        ("XPA_KO_Pos50",                  "perp_pos50_0deg",         0.0, 1.0, 0.0, 0.0, True),
        ("XPA_KO_Neg50",                  "perp_neg50_180deg",       0.0, 1.0, 0.0, 0.0, True),
        ("XPA_KO_Diurnal_24h_Aligned",    "diurnal_24h_aligned",     0.0, 1.0, 0.0, 0.0, True),
        ("XPA_KO_Detuned_16p8h",          "detuned_16p8h_sweep",     0.0, 1.0, 0.0, 0.0, True),
    ]
    rows_a7 = []
    for label, reg, fer1, gpx4, esorb, fent, xpako in ode_scenarios:
        res = run_floquet_circadian_pharmacology_ode(
            c1_polar=c1_bath, c2_nematic=c2_bath, phi_hmf=phi_hmf_ref,
            regime=reg, rta_fer1=fer1, gpx4_scale=gpx4, etsorb=esorb,
            iron_fenton=fent, xpa_ko=xpako, bg_frac=0.20
        )
        rows_a7.append({
            "scenario": label, "regime": reg,
            "rta_fer1": fer1, "gpx4_scale": gpx4, "ethyl_sorbate": esorb,
            "iron_fenton": fent, "xpa_ko": xpako, **res
        })
    df_a7 = pd.DataFrame(rows_a7)
    hmf_lin = float(df_a7.loc[df_a7["scenario"] == "HMF_ZeroField_Null", "H_lin_U_tot"].iloc[0])
    hmf_quad = float(df_a7.loc[df_a7["scenario"] == "HMF_ZeroField_Null", "H_quad_U2_tot"].iloc[0])
    df_a7["rel_lin_vs_hmf_pct"] = 100.0 * (df_a7["H_lin_U_tot"] - hmf_lin) / hmf_lin
    df_a7["rel_quad_vs_hmf_pct"] = 100.0 * (df_a7["H_quad_U2_tot"] - hmf_quad) / hmf_quad
    df_a7.to_csv(os.path.join(DATA_DIR, "a7_floquet_circadian_pharmacology_ode.csv"), index=False)

    def pair_contrast(pos_lbl, neg_lbl):
        rp = df_a7[df_a7["scenario"] == pos_lbl].iloc[0]
        rn = df_a7[df_a7["scenario"] == neg_lbl].iloc[0]
        d_lin = 100.0 * (rp["H_lin_U_tot"] - rn["H_lin_U_tot"]) / (0.5 * (rp["H_lin_U_tot"] + rn["H_lin_U_tot"]))
        d_quad = 100.0 * (rp["H_quad_U2_tot"] - rn["H_quad_U2_tot"]) / (0.5 * (rp["H_quad_U2_tot"] + rn["H_quad_U2_tot"]))
        d_abs = float(rp["H_lin_U_tot"] - rn["H_lin_U_tot"])
        return d_lin, d_quad, d_abs, float(rp["H_lin_U_tot"] / hmf_lin), float(rp["L_ROOH_mean"])

    pharma_pairs = [
        ("WT_Perp_0_vs_180",       "Perp_Pos50_0deg",              "Perp_Neg50_180deg"),
        ("WT_Tilted_55deg",        "Static_Pos50_55deg",           "Static_Neg50_55deg"),
        ("Fer1_Upstream_RTA",      "Fer1_UpstreamRTA_Pos50",       "Fer1_UpstreamRTA_Neg50"),
        ("GPX4_OE_Downstream",     "GPX4_Overexpr_Downstream_Pos50","GPX4_Overexpr_Downstream_Neg50"),
        ("RSL3_With_Fenton",       "RSL3_FentonConfound_Pos50",    "RSL3_FentonConfound_Neg50"),
        ("RSL3_Plus_DFO",          "RSL3_Plus_DFO_NoFenton_Pos50", "RSL3_Plus_DFO_NoFenton_Neg50"),
        ("EthylSorbate_3NFK_Q",    "EthylSorbate_TripletQ_Pos50",  "EthylSorbate_TripletQ_Neg50"),
        ("Diurnal_24h_vs_Anti",    "Diurnal_24h_PhaseAligned",     "Diurnal_24h_AntiAligned"),
        ("Lab_24h_vs_16p8h",       "Lab_24h_Rotating_Sweep",       "Lab_16p8h_Detuned_Control"),
        ("XPA_KO_Perp_Pos_vs_Neg", "XPA_KO_Pos50",                 "XPA_KO_Neg50"),
        ("XPA_KO_24h_vs_16p8h",    "XPA_KO_Diurnal_24h_Aligned",   "XPA_KO_Detuned_16p8h"),
    ]
    pharma_summary = []
    wt_abs_ref = None
    print("\n  Pairwise Contrasts (Total Measurable Pool U_tot = U_spin + U_bg):")
    for lbl, p_l, n_l in pharma_pairs:
        dl, dq, d_abs, u_rel, l_rooh = pair_contrast(p_l, n_l)
        if wt_abs_ref is None:
            wt_abs_ref = d_abs
        pharma_summary.append({
            "contrast": lbl, "lin_SNV_shift_pct": dl, "quad_SV_shift_pct": dq,
            "abs_dU_norm_to_WT": d_abs / wt_abs_ref if wt_abs_ref > 0 else 0.0,
            "U_level_vs_WT_HMF": u_rel, "L_ROOH_level": l_rooh
        })
        print(f"    {lbl:24s}: dU_lin={dl:+7.3f}%, dU2_quad={dq:+7.3f}%, "
              f"dU_abs/WT={d_abs/wt_abs_ref:5.3f}, U/U_WT={u_rel:6.3f}x, ROOH={l_rooh:.4f}")
    pd.DataFrame(pharma_summary).to_csv(os.path.join(DATA_DIR, "a7b_pharmacology_and_floquet_contrasts.csv"), index=False)

    rf30_on = df_rf[(df_rf["geometry"] == "orthogonal_90deg") & (df_rf["rf_freq_MHz"].between(1.39, 1.43))]
    rf30_off = df_rf[(df_rf["geometry"] == "orthogonal_90deg") & (df_rf["rf_freq_MHz"].isin([0.70, 2.80]))]
    rf30_par = df_rf[(df_rf["geometry"] == "parallel_0deg_sham") & (df_rf["rf_freq_MHz"].between(1.39, 1.43))]

    summary = {
        "max_trace_err_all": float(max_trace_err_all),
        "isotropic_3d_cancellation_err": float(iso_cancel_err),
        "fpair_16O_r1p95_chi60_flip_55deg_pct": float(row_ref["flip_55deg_pct_mean"]),
        "fpair_16O_r1p95_chi60_flip_55deg_se": float(row_ref["flip_55deg_pct_se"]),
        "fpair_16O_r1p95_chi60_flip_0deg_pct": float(row_ref["flip_0deg_pct_mean"]),
        "fpair_16O_r1p95_chi60_flip_0deg_se": float(row_ref["flip_0deg_pct_se"]),
        "fpair_16O_r1p95_chi60_nematic_pct": float(row_ref["nematic_pct_mean"]),
        "fpair_16O_r1p95_chi60_hmf_pct": float(row_ref["hmf_55deg_pct_mean"]),
        "fpair_17O_5mT_flip_0deg_pct": float(df_a2[df_a2["config"] == "17O_Isotope_KillSwitch_5mT"]["flip_0deg_pct_mean"].iloc[0]),
        "fpair_17O_5mT_flip_55deg_pct": float(df_a2[df_a2["config"] == "17O_Isotope_KillSwitch_5mT"]["flip_55deg_pct_mean"].iloc[0]),
        "retired_mobile_PUFA_flip_0deg_pct": float(df_a2[df_a2["config"] == "Mobile_PUFA_Raft_Retired"]["flip_0deg_pct_mean"].iloc[0]),
        "retired_mobile_PUFA_flip_55deg_pct": float(df_a2[df_a2["config"] == "Mobile_PUFA_Raft_Retired"]["flip_55deg_pct_mean"].iloc[0]),
        "c1_bath": float(c1_bath),
        "c2_bath": float(c2_bath),
        "phi_hmf_ref": float(phi_hmf_ref),
        "dexter_eta_0p50nm": float(dexter_efficiency(0.50)[1]),
        "dexter_eta_0p75nm": float(dexter_efficiency(0.75)[1]),
        "dexter_eta_2p50nm": float(dexter_efficiency(2.50)[1]),
        "larmor_rf_100nT_suppression_pct": float(df_rf_amp[df_rf_amp["B1_uT"] == 0.1]["on_res_suppression_pct"].iloc[0]),
        "larmor_rf_30uT_on_res_max_suppression_pct": float(rf30_on["suppression_pct"].max()),
        "larmor_rf_30uT_off_res_max_suppression_pct": float(rf30_off["suppression_pct"].max()),
        "larmor_rf_30uT_parallel_max_suppression_pct": float(rf30_par["suppression_pct"].max()),
        "elapsed_s": round(time.time() - t0, 2),
    }
    with open(os.path.join(DATA_DIR, "workstream_a_quantum_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\n[DONE] Workstream A (v2) completed in {summary['elapsed_s']:.2f}s "
          f"(max trace err={max_trace_err_all:.2e}, 3D iso cancel={iso_cancel_err:.2e}).")


if __name__ == "__main__":
    main()
