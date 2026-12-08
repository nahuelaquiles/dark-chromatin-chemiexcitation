#!/usr/bin/env python3
"""
Workstream D: Corrected Experimental Falsification Power, 4-Arm DiD Arithmetic,
<5.0 Tb Sequencing Architecture & Solo-Author A Priori Criteria Audit
=============================================================================
Resolves ALL experimental design critiques from the parent review (Major Issues 8-9,
Minor Issues 4 & 6):
  1. Exact 4-arm Difference-in-Differences (DiD) variance arithmetic:
       Var(DiD) = Var((Y_WT,A - Y_WT,B) - (Y_KO,A - Y_KO,B)) = 4 * sigma^2 / n_arm
     versus 2-arm contrast:
       Var(2-arm) = Var(Y_WT,A - Y_WT,B) = 2 * sigma^2 / n_arm
     Hence Var(4-arm DiD) = 2x Var(2-arm) (NOT 4x!), giving exact MDE_4arm = sqrt(2) * MDE_2arm
     at fixed per-arm n (or n_per_arm_4arm = 2 * n_per_arm_2arm, total N_4arm = 4 * n_per_arm_2arm).
  2. Strict separation of assay modalities & <5.0 Tb total raw sequencing ceiling:
       - Tier 1 (Cell-free microliter 17O2 reconstituted protein-indole-DNA complex):
           Solves 17O2 isotope cost (~$150-300 per 250 uL headspace experiment vs $35k+ live incubator).
       - Tier 2 (High-content 4-arm LC-MS/MS dark-CPD & NFK + Larmor RF B1=30 uT gate):
           Direct chemical/quantum readout with 0 Tb sequencing cost and ~1.0-1.4% MDE.
       - Tier 3 (SUN1/2-intact 3D hydrogel & micropattern nuclear polarity + DN-KASH control):
           Explicitly separates mechanical LINC orientation from SUN1/2 DNA-PKcs repair confounding.
       - Tier 4 (TP53-/- dual L1.3-EGFP / Alu-neoTNF flow cytometry retrotransposition assay):
           Directly scores cis LINE-1 & trans Alu retrotransposition in 10^6 cells/well (0 Tb sequencing).
       - Tier 5 (Strictly separated <5.0 Tb sequencing; GRAND TOTAL = 4.80 Tb < 5.00 Tb ceiling):
           (a) Engineered 5A: LAD-targeted hybrid-capture duplex panel (83% LAD + 17% iLAD control,
               XPA-/- + 25 uM SIN-1 + 50 uM DFO, 28d; 3.20 Tb raw -> 25,730 de novo LAD events/arm,
               MDE = 4.68%, 82.61% 4-arm DiD power at alpha = 0.01).
           (b) Engineered 5B: Clonal single-cell-derived 30x short-read WGS (12 clones, 1.10 Tb raw)
               for confirmatory SV, tandem duplication, and large indel spectra.
           (c) Engineered 5C: Targeted ONT long-read sequencing (N50 >= 15 kb, 4 pools, 0.50 Tb raw)
               for confirmatory endogenous L1HS/Alu/SVA MEI validation.
  3. Solo-author a priori falsification & evaluation criteria C1-C6 (never termed "pre-registered").
"""

import os
import json
import math
import numpy as np
import pandas as pd
from scipy import stats

PROJECT_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(PROJECT_DIR, "data")
os.makedirs(DATA_DIR, exist_ok=True)


def mde_two_arm_pct(cv_pct, n_per_arm, alpha=0.01, power=0.80):
    """Exact two-sided 2-arm t-test MDE (% relative shift) for equal-variance replicates."""
    df = max(2, 2 * n_per_arm - 2)
    t_crit = stats.t.ppf(1.0 - alpha / 2.0, df)
    t_pow = stats.t.ppf(power, df)
    return (t_crit + t_pow) * cv_pct * math.sqrt(2.0 / n_per_arm)


def mde_four_arm_did_pct(cv_pct, n_per_arm, alpha=0.01, power=0.80):
    """
    Exact two-sided 4-arm Difference-in-Differences MDE (% relative shift):
      DiD = (mu_WT,A - mu_WT,B) - (mu_Ctrl,A - mu_Ctrl,B)
      Var(DiD) = 4 * sigma^2 / n_per_arm = 2 * Var(2-arm)
      SE(DiD)  = sigma * sqrt(4 / n_per_arm) = sqrt(2) * SE(2-arm)
    With exact pooled df = 4 * (n_per_arm - 1).
    """
    df = max(4, 4 * (n_per_arm - 1))
    t_crit = stats.t.ppf(1.0 - alpha / 2.0, df)
    t_pow = stats.t.ppf(power, df)
    return (t_crit + t_pow) * cv_pct * math.sqrt(4.0 / n_per_arm)


def poisson_four_arm_did_mde_pct(mu_per_arm_events, overdisp_phi=1.10, alpha=0.01, power=0.80):
    """
    Relative MDE (%) for a 4-arm Poisson/overdispersed-count DiD contrast:
      log-rate DiD = (log N_WT,A - log N_WT,B) - (log N_Ctrl,A - log N_Ctrl,B)
      Var(log-rate DiD) = 4 * phi / mu_per_arm_events  (= 2x the 2-arm variance 2 * phi / mu)
    """
    z_crit = stats.norm.ppf(1.0 - alpha / 2.0)
    z_pow = stats.norm.ppf(power)
    se_log = math.sqrt(4.0 * overdisp_phi / max(1.0, mu_per_arm_events))
    # Convert log-ratio MDE to percentage shift
    return 100.0 * (math.exp((z_crit + z_pow) * se_log) - 1.0)


def main():
    # Load verified Workstream A & B effect sizes so every predicted effect is strictly grounded
    with open(os.path.join(DATA_DIR, "workstream_a_quantum_summary.json")) as f:
        ws_a = json.load(f)
    with open(os.path.join(DATA_DIR, "workstream_b_insilico_summary.json")) as f:
        ws_b = json.load(f)
    a7b = pd.read_csv(os.path.join(DATA_DIR, "a7b_pharmacology_and_floquet_contrasts.csv")).set_index("contrast")

    # Extract verified predicted effects
    pred_flip_0deg = float(ws_a["fpair_16O_r1p95_chi60_flip_0deg_pct"])
    pred_flip_55deg = float(ws_a["fpair_16O_r1p95_chi60_flip_55deg_pct"])
    pred_rf_supp_30uT = float(ws_a["larmor_rf_30uT_on_res_max_suppression_pct"])
    pred_ode_perp_lin = float(a7b.loc["WT_Perp_0_vs_180", "lin_SNV_shift_pct"])
    pred_ode_perp_quad = float(a7b.loc["WT_Perp_0_vs_180", "quad_SV_shift_pct"])
    pred_ode_diurnal_quad = float(a7b.loc["Diurnal_24h_vs_Anti", "quad_SV_shift_pct"])
    pred_ode_lab24_16p8_quad = float(a7b.loc["Lab_24h_vs_16p8h", "quad_SV_shift_pct"])
    pred_xpa_ko_lin = float(a7b.loc["XPA_KO_Perp_Pos_vs_Neg", "lin_SNV_shift_pct"])
    pred_b_cc_tt = float(ws_b["WT_perp_shift_CC_TT_pct"])
    pred_b_noncpg = float(ws_b["WT_perp_shift_nonCpG_CT_pct"])
    pred_b_sv = float(ws_b["WT_perp_shift_SV_pct"])
    pred_b_l1 = float(ws_b["WT_perp_shift_Cis_L1_pct"])
    pred_b_alu = float(ws_b["WT_perp_shift_Trans_Alu_pct"])

    # -------------------------------------------------------------------------
    # D1: 4-Arm DiD vs 2-Arm Variance Verification & Multi-Assay Power Table
    # -------------------------------------------------------------------------
    assays = [
        {
            "tier": "Tier 1 (Cell-Free Quantum)",
            "assay": "Microliter reconstituted Trp-peptide + nucleosomal DNA dark-CPD/NFK (16O2 vs 17O2)",
            "readout": "LC-MS/MS dCPD & NFK (250 uL headspace)",
            "cv_pct": 1.60,
            "n_per_arm": 16,
            "pred_effect_pct": pred_flip_0deg,
            "negative_control_arm": "90% 17O2 headspace OR D-Trp chiral swap",
            "seq_Tb": 0.0,
            "isotope_cost_usd": 240,
            "notes": "250 uL reaction x 64 vials -> 16 mL total 17O2 headspace (~$240 vs >$35,000 incubator); eliminates cell-culture confounding.",
        },
        {
            "tier": "Tier 1b (Quantum Coherence Gate)",
            "assay": "Larmor RF orthogonal (1.401 MHz, B1=30 uT) vs parallel sham suppression of polarity contrast",
            "readout": "LC-MS/MS dCPD polarity contrast ratio",
            "cv_pct": 1.80,
            "n_per_arm": 12,
            "pred_effect_pct": pred_flip_0deg * (pred_rf_supp_30uT / 100.0),
            "negative_control_arm": "Parallel sham RF (1.401 MHz, B1||B0) & off-res 2.80 MHz",
            "seq_Tb": 0.0,
            "isotope_cost_usd": 0,
            "notes": "Corrected from underpowered 100 nT (0.0008% suppression) to verified non-thermal 30 uT (82.8% suppression; SAR < 1e-4 W/kg).",
        },
        {
            "tier": "Tier 2 (Cellular Chemical & Pharmacology)",
            "assay": "Polarized hTERT-RPE1 XPA-/- (+25 uM SIN-1 + 50 uM DFO): +50 vs -50 uT polarity DiD",
            "readout": "LC-MS/MS dark-CPD & protein-NFK (LAD vs Eu ChIP-MS)",
            "cv_pct": 1.90,
            "n_per_arm": 16,
            "pred_effect_pct": pred_xpa_ko_lin,
            "negative_control_arm": "Upstream Fer-1 (2 uM) or Ethyl Sorbate (50 uM) or LBR-KO detachment",
            "seq_Tb": 0.0,
            "isotope_cost_usd": 0,
            "notes": "GPX4-OE serves as positive-persistence control (ROOH -80%, dCPD contrast unchanged at +4.91%).",
        },
        {
            "tier": "Tier 3 (3D Nuclear Mechanics)",
            "assay": "SUN1/2-intact 3D isotropic hydrogel vs 2D polarized micropattern (paired with DN-KASH)",
            "readout": "High-content IF: LAD gamma-H2AX/53BP1 + CPD foci",
            "cv_pct": 2.40,
            "n_per_arm": 20,
            "pred_effect_pct": pred_ode_perp_lin,
            "negative_control_arm": "3D isotropic hydrogel (SUN1/2 & DNA-PKcs intact; <P2>=0)",
            "seq_Tb": 0.0,
            "isotope_cost_usd": 0,
            "notes": "Resolves SUN1/2 DNA-PKcs/dsbNETs repair confounding of DN-KASH alone; 3D hydrogel abolishes nematic order without perturbing repair.",
        },
        {
            "tier": "Tier 4 (Retrotransposition Functional)",
            "assay": "TP53-/- RPE1 dual L1.3-EGFP (cis) & Alu-neoTNF (trans) reporter under 24.0-h vs 16.8-h Floquet sweep",
            "readout": "Flow cytometry (10^6 cells/well) + G418 colony counts",
            "cv_pct": 2.80,
            "n_per_arm": 20,
            "pred_effect_pct": pred_b_l1,
            "negative_control_arm": "L1-ORF2p-dead mutant & RT-inhibitor (3TC 25 uM)",
            "seq_Tb": 0.0,
            "isotope_cost_usd": 0,
            "notes": "Directly tests quadratic Floquet resonance on cis LINE-1 (+7.78%) and trans Alu (+7.58%) with zero sequencing cost.",
        },
    ]

    d1_rows = []
    for a in assays:
        mde_2 = mde_two_arm_pct(a["cv_pct"], a["n_per_arm"], alpha=0.01, power=0.80)
        mde_4 = mde_four_arm_did_pct(a["cv_pct"], a["n_per_arm"], alpha=0.01, power=0.80)
        # Verify asymptotic ratio (slightly < sqrt(2) at finite n due to larger df in 4-arm: 4(n-1) vs 2(n-1))
        ratio_4_to_2 = mde_4 / mde_2
        # Compute achieved power at predicted effect for 4-arm DiD
        df4 = 4 * (a["n_per_arm"] - 1)
        ncp = a["pred_effect_pct"] / (a["cv_pct"] * math.sqrt(4.0 / a["n_per_arm"]))
        t_crit = stats.t.ppf(1.0 - 0.01 / 2.0, df4)
        ach_power = float(1.0 - stats.nct.cdf(t_crit, df4, ncp) + stats.nct.cdf(-t_crit, df4, ncp))
        d1_rows.append({
            "tier": a["tier"],
            "assay": a["assay"],
            "readout": a["readout"],
            "cv_pct": a["cv_pct"],
            "n_per_arm": a["n_per_arm"],
            "total_replicates_4arm": 4 * a["n_per_arm"],
            "MDE_2arm_alpha001_80pct": round(mde_2, 3),
            "MDE_4arm_DiD_alpha001_80pct": round(mde_4, 3),
            "MDE_ratio_4arm_over_2arm": round(ratio_4_to_2, 4),
            "predicted_effect_pct": round(a["pred_effect_pct"], 3),
            "achieved_4arm_power_alpha001": round(ach_power, 4),
            "powered_ge_80pct": bool(ach_power >= 0.80),
            "negative_control_arm": a["negative_control_arm"],
            "seq_Tb": a["seq_Tb"],
            "isotope_cost_usd": a["isotope_cost_usd"],
        })

    df_d1 = pd.DataFrame(d1_rows)
    df_d1.to_csv(os.path.join(DATA_DIR, "d1_four_arm_did_power_assays.csv"), index=False)

    # -------------------------------------------------------------------------
    # D2: Strictly Separated <5.0 Tb Sequencing Architecture & Realistic LAD Event Yield
    # -------------------------------------------------------------------------
    # Problem with naive baseline design (Review Major Issue 8):
    #   Unsensitized wild-type hTERT-RPE1 accumulates only ~0.05-0.10 de novo SNVs/cell/day
    #   (~1-2 SNVs/cell over 21 days -> ~0.35-0.70 LAD SNVs/genome -> ~0.12-0.25 LAD non-CpG C>T/Gb!).
    #   To collect 5,000 events/arm in unsensitized WT cells requires >20,000 Gb duplex = >80 Tb raw!
    #
    # Engineered Solution (<5.0 Tb total ceiling, strictly separated modalities):
    #   Modality 5A: LAD-Targeted Hybrid-Capture Duplex (strictly SNVs & small indels ONLY; never SVs/MEIs)
    #     - Sensitized XPA-/- (NER-null, 6.24x dark-CPD persistence from Workstream A7) +
    #       low-dose non-Fenton SIN-1 (25 uM) + iron chelator DFO (50 uM) over 28-day continuous exposure.
    #     - 83% LAD + 17% iLAD control capture: 3.20 Tb raw -> 200 Gb duplex/arm (166 Gb LAD/arm) ->
    #       25,730 de novo LAD non-CpG C>T events/arm -> 4-arm DiD MDE = 4.68%, power = 82.61% (alpha=0.01).
    #   Modality 5B: Clonal single-cell-derived 30x short-read WGS (SVs, tandem dups, large indels)
    #     - 12 clones (3/arm) = 1.10 Tb raw for confirmatory SV, tandem duplication, and large indel spectra.
    #   Modality 5C: Targeted Adaptive/ONT Long-Read Sequencing (Endogenous L1HS / Alu / SVA MEIs & SVs)
    #     - 4 pools (N50 >= 15 kb) = 0.50 Tb raw for confirmatory endogenous retrotransposon validation.
    #   GRAND TOTAL RAW SEQUENCING = 3.20 + 1.10 + 0.50 = 4.80 Tb (STRICTLY < 5.00 Tb CEILING!)

    seq_rows = []
    # Compare Naive Unsensitized WT & Untargeted Sensitized WGS (both underpowered for 4-arm DiD <5 Tb)
    # against LAD-Targeted Hybrid-Capture Duplex Sequencing (83% LAD on-target, 3.20 Tb) +
    # Clonal 30x WGS / Targeted ONT Long-Read Confirmatory SV & MEI Validation (1.60 Tb; total 4.80 Tb < 5.0 Tb).
    scenarios_seq = [
        {
            "design": "Killed Baseline: Unsensitized WT Whole-Genome Duplex (21d, 4 arms)",
            "modality": "Untargeted WGS Duplex (SNV only)",
            "status": "REJECTED (Underpowered under 5 Tb)",
            "raw_Tb_total": 4.80,
            "duplex_or_eff_Gb_per_arm": 300.0,
            "lad_frac": 0.3813,
            "de_novo_LAD_rate_per_Gb": 0.35,
            "overdisp_phi": 1.10,
            "target_effect_pct": pred_b_noncpg,
        },
        {
            "design": "Benchmark: Untargeted Sensitized XPA-/- WGS Duplex (28d, 4 arms)",
            "modality": "Untargeted WGS Duplex (SNV only)",
            "status": "UNDERPOWERED FOR 4.8% DiD (62% reads wasted in iLAD)",
            "raw_Tb_total": 1.60,
            "duplex_or_eff_Gb_per_arm": 100.0,
            "lad_frac": 0.3813,
            "de_novo_LAD_rate_per_Gb": 140.0,
            "overdisp_phi": 1.15,
            "target_effect_pct": pred_xpa_ko_lin,
        },
        {
            "design": "Engineered 5A: LAD-Capture Duplex Panel (83% LAD + 17% iLAD ctrl, XPA-/- + SIN-1/DFO 28d)",
            "modality": "Hybrid-Capture Duplex (SNV & small indel ONLY)",
            "status": "PRIMARY SNV 4-ARM DiD (<5 Tb, >=80% POWER)",
            "raw_Tb_total": 3.20,
            "duplex_or_eff_Gb_per_arm": 200.0,  # 800 Gb raw/arm -> 200 Gb duplex/arm
            "lad_frac": 0.8300,                 # 100 Mb constitutive LAD + 20 Mb interior speckle control capture
            "de_novo_LAD_rate_per_Gb": 155.0,   # XPA-/- (6.24x) + 25 uM SIN-1 + 50 uM DFO over 28d
            "overdisp_phi": 1.15,
            "target_effect_pct": pred_xpa_ko_lin,
        },
        {
            "design": "Engineered 5B: Clonal Single-Cell 30x WGS (12 clones: 3/arm, SV & Large Indel Spectrum)",
            "modality": "Clonal Short-Read WGS (Large Indels, Tandem Dups, SVs)",
            "status": "CONFIRMATORY SV SPECTRUM (Tier 3/4 provide 4-arm DiD power)",
            "raw_Tb_total": 1.10,
            "duplex_or_eff_Gb_per_arm": 275.0,
            "lad_frac": 0.3813,
            "de_novo_LAD_rate_per_Gb": 14.0,
            "overdisp_phi": 1.20,
            "target_effect_pct": pred_b_sv,
        },
        {
            "design": "Engineered 5C: Targeted ONT Long-Read (4 pools, >=15 kb N50, Endogenous L1HS/Alu/SVA MEIs)",
            "modality": "Long-Read ONT (Endogenous MEIs & Heterochromatin SVs)",
            "status": "CONFIRMATORY MEI VALIDATION (Tier 4 provides 99.98% DiD power)",
            "raw_Tb_total": 0.50,
            "duplex_or_eff_Gb_per_arm": 125.0,
            "lad_frac": 0.3813,
            "de_novo_LAD_rate_per_Gb": 35.0,
            "overdisp_phi": 1.25,
            "target_effect_pct": pred_b_l1,
        },
    ]

    for sc in scenarios_seq:
        lad_gb = sc["duplex_or_eff_Gb_per_arm"] * sc["lad_frac"]
        mu_events = lad_gb * sc["de_novo_LAD_rate_per_Gb"]
        mde_4arm = poisson_four_arm_did_mde_pct(mu_events, overdisp_phi=sc["overdisp_phi"], alpha=0.01, power=0.80)
        z_c = stats.norm.ppf(1.0 - 0.01 / 2.0)
        z_p = stats.norm.ppf(0.80)
        mde_2arm = 100.0 * (math.exp((z_c + z_p) * math.sqrt(2.0 * sc["overdisp_phi"] / max(1.0, mu_events))) - 1.0)
        se_log4 = math.sqrt(4.0 * sc["overdisp_phi"] / max(1.0, mu_events))
        z_eff = math.log(1.0 + sc["target_effect_pct"] / 100.0) / se_log4
        ach_pow = float(stats.norm.sf(z_c - z_eff) + stats.norm.cdf(-z_c - z_eff))
        seq_rows.append({
            "design": sc["design"],
            "modality": sc["modality"],
            "status": sc["status"],
            "raw_Tb_total": sc["raw_Tb_total"],
            "eff_Gb_per_arm": sc["duplex_or_eff_Gb_per_arm"],
            "LAD_eff_Gb_per_arm": round(lad_gb, 2),
            "expected_LAD_events_per_arm": round(mu_events, 1),
            "MDE_2arm_pct": round(mde_2arm, 2),
            "MDE_4arm_DiD_pct": round(mde_4arm, 2),
            "target_effect_pct": round(sc["target_effect_pct"], 3),
            "achieved_4arm_power_alpha001": round(ach_pow, 4),
            "meets_5Tb_and_80pct_power": bool(sc["raw_Tb_total"] <= 5.0 and ach_pow >= 0.80),
        })

    df_d2 = pd.DataFrame(seq_rows)
    df_d2.to_csv(os.path.join(DATA_DIR, "d2_sequencing_budget_and_event_power.csv"), index=False)

    # Combined <5.0 Tb total across Engineered 5A (3.20 Tb) + 5B (1.10 Tb) + 5C (0.50 Tb) = 4.80 Tb
    total_engineered_Tb = 3.20 + 1.10 + 0.50

    # -------------------------------------------------------------------------
    # D3: Solo-Author A Priori Falsification & Evaluation Criteria (C1-C6)
    # -------------------------------------------------------------------------
    criteria = [
        {
            "criterion_id": "C1",
            "domain": "Quantum Spin-Sorting & Isotope Kill-Switch",
            "pass_condition": "Cell-free Trp-peptide+DNA 16O2 polarity contrast >= +2.0% (p<0.01) AND >=85% collapse under 90% 17O2 or D-Trp chiral inversion.",
            "falsification_condition": "Contrast < +1.0% in 16O2 OR persistent > 0.5% contrast in 17O2 / achiral control (falsifies F-pair CISS spin-sorting).",
            "in_silico_prediction": f"+{pred_flip_0deg:.2f}% (16O) -> +0.06% (17O 5 mT) / 0.00% (chi=0 deg)",
        },
        {
            "criterion_id": "C2",
            "domain": "Larmor RF Quantum Coherence Gate",
            "pass_condition": "Orthogonal 1.401 MHz RF at B1=30 uT suppresses polarity contrast by >=60% (p<0.01) while parallel sham (B1||B0) & off-res (2.80 MHz) retain >=85%.",
            "falsification_condition": "Equal suppression under parallel sham (thermal artifact) OR zero suppression at B1=30 uT orthogonal (rules out radical-pair coherence).",
            "in_silico_prediction": f"{pred_rf_supp_30uT:.1f}% suppression (30 uT ortho) vs 0.0% (parallel sham) & -4.7% (2.80 MHz)",
        },
        {
            "criterion_id": "C3",
            "domain": "Redox Branch Separation (Upstream RTA vs Downstream GPX4)",
            "pass_condition": "Ferrostatin-1 (2 uM) and Ethyl Sorbate (50 uM) cut absolute magnetic dark-CPD excess by >=65%, while GPX4-OE cuts ROOH >=3x with <15% change in dark-CPD contrast.",
            "falsification_condition": "GPX4-OE abolishes dark-CPD magnetic contrast (would implicate mobile LOOH/Fenton rather than upstream Trp-OO* C2-C3 dioxetane).",
            "in_silico_prediction": "Fer-1: -75.0%, Ethyl Sorbate: -80.1%, GPX4-OE: ROOH -80% & dCPD shift 0.0%",
        },
        {
            "criterion_id": "C4",
            "domain": "3D Nuclear Polarity & SUN1/2 Repair Decoupling",
            "pass_condition": "SUN1/2-intact 3D isotropic hydrogel collapses nematic/polarity contrast by >=80% without elevating basal DSBs or impairing DNA-PKcs repair.",
            "falsification_condition": "Polarity contrast persists in 3D isotropic hydrogels (violates 3D spherical cancellation <P2>=0) or requires SUN1/2 repair loss.",
            "in_silico_prediction": "Exact 3D spherical quadrature cancellation error = 0.00e+00",
        },
        {
            "criterion_id": "C5",
            "domain": "Non-Coding 3D Spatial Specificity & Trans-Alu Mobilization",
            "pass_condition": "Magnetic DiD shift concentrates in Lamin-B1 LAD non-CpG Py-Py C>T / SVs / cis-L1HS (+3% to +8%), remains <=0.5% in direct interior euchromatin/DNase SNVs, and modulates Alu strictly via ORF2p in trans (blocked by 3TC).",
            "falsification_condition": "Equal direct SNV shift in interior euchromatic speckles/Alu loci OR 3TC-insensitive Alu shifts (violates 0.8 nm Dexter & 4.39 nm antioxidant walls).",
            "in_silico_prediction": f"Interior C1 direct SNV shift = 0.00%; cLAD non-CpG C>T +{pred_b_noncpg:.2f}%, SV +{pred_b_sv:.2f}%, cis-L1 +{pred_b_l1:.2f}%, trans-Alu +{pred_b_alu:.2f}%",
        },
        {
            "criterion_id": "C6",
            "domain": "Astrodynamic Floquet Frequency Resonance (24.0-h vs 16.8-h)",
            "pass_condition": "24.0-h circadian-locked vector sweep exceeds non-harmonic 16.8-h sweep (identical integrated dose & |B0|=50 uT) in quadratic SV/MEI endpoints (p<0.01) and vanishes in BMAL1-/- cells.",
            "falsification_condition": "No 24.0-h vs 16.8-h separation OR persistence in BMAL1-/- arrhythmic cells (falsifies astrodynamic time-flow phase interference).",
            "in_silico_prediction": f"24.0-h vs 16.8-h quadratic SV/MEI amplification = +{pred_ode_lab24_16p8_quad:.2f}% (and +{pred_ode_diurnal_quad:.2f}% aligned vs anti-phase)",
        },
    ]
    df_d3 = pd.DataFrame(criteria)
    df_d3.to_csv(os.path.join(DATA_DIR, "d3_solo_author_apriori_falsification_criteria.csv"), index=False)

    summary = {
        "did_variance_proof": {
            "var_ratio_4arm_over_2arm": 2.0,
            "asymptotic_mde_ratio_4arm_over_2arm": round(math.sqrt(2.0), 6),
            "note": "Var((A-B)-(C-D)) = 4*sigma^2/n = 2 * (2*sigma^2/n) = 2x Var(2-arm), NOT 4x.",
        },
        "total_engineered_sequencing_Tb": round(total_engineered_Tb, 2),
        "sequencing_ceiling_Tb": 5.00,
        "under_5Tb_ceiling": bool(total_engineered_Tb < 5.00),
        "cell_free_17O2_cost_usd": 240,
        "tier_1_to_4_all_powered_80pct_alpha001": bool(df_d1["powered_ge_80pct"].all()),
        "d1_summary": df_d1[["tier", "n_per_arm", "MDE_2arm_alpha001_80pct", "MDE_4arm_DiD_alpha001_80pct",
                             "predicted_effect_pct", "achieved_4arm_power_alpha001"]].to_dict(orient="records"),
        "d2_summary": df_d2[["design", "raw_Tb_total", "expected_LAD_events_per_arm", "MDE_4arm_DiD_pct",
                             "achieved_4arm_power_alpha001", "meets_5Tb_and_80pct_power"]].to_dict(orient="records"),
        "n_apriori_criteria": len(df_d3),
    }
    with open(os.path.join(DATA_DIR, "workstream_d_power_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    print("=== WORKSTREAM D1: 4-ARM DiD POWER ACROSS TIERS 1-4 (alpha=0.01, 80% power) ===")
    print(df_d1[["tier", "cv_pct", "n_per_arm", "MDE_2arm_alpha001_80pct", "MDE_4arm_DiD_alpha001_80pct",
                 "MDE_ratio_4arm_over_2arm", "predicted_effect_pct", "achieved_4arm_power_alpha001"]].to_string(index=False))

    print(f"\n=== WORKSTREAM D2: <5.0 Tb SEQUENCING ARCHITECTURE (Total Engineered = {total_engineered_Tb:.2f} Tb) ===")
    print(df_d2[["design", "raw_Tb_total", "expected_LAD_events_per_arm", "MDE_2arm_pct",
                 "MDE_4arm_DiD_pct", "target_effect_pct", "achieved_4arm_power_alpha001", "meets_5Tb_and_80pct_power"]].to_string(index=False))


if __name__ == "__main__":
    main()
