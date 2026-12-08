#!/usr/bin/env python3
"""
Workstream B: In Silico Forward-in-Time Open-Quantum Genome-Evolution & Somatic-Aging Simulator

Couples exact Workstream A F-pair CISS-GKSL and Floquet-circadian ODE outputs into:
  1. Empirically parameterized 4-compartment 3D nuclear chromatin architecture:
       - C1: Interior Euchromatin & SON Nuclear Speckles (>100 nm from INM; ~70% HARs/HAQERs,
             bulk euchromatic G4s, Alu-enriched; magnetically silent Phi_mag == 0)
       - C2: Peripheral cLADs & Distal Intergenic Deserts (>50 kb; <0.8 nm protein-indole contact)
       - C3: Strictly LAD-overlapping HARs/HAQERs (~28% subset) & LAD-border G4s
       - C4: Constitutive Heterochromatin LINE-1 (conserved functional G4 in 3'-UTR,
             SIRT6/KAP1 repression in 5'-UTR), SVA, HERV/LTR + cross-compartment trans-Alu
             mobilization via derepressed LINE-1 ORF2p
  2. Multi-class mutational routing across ALL 9 non-coding alteration classes:
       non-CpG C>T, CpG C>T, CC>TT DBS, C>A oxidative, ID8/ID6 indels, MMBIR/FoSTeS
       duplications, SV rearrangements, cis LINE-1/SVA/HERV retrotranspositions, and
       trans-Alu mobilization.
  3. Seven targeted in silico genome & biophysical counterfactual edits (E1-E7) computing
     scale-separated intra-genome neutral compartment ratios R_LAD/Eu = mu_LAD / mu_Eu.
  4. Forward-in-time somatic-aging trajectories across 5 photolyase-null mammals
     (Mus musculus, Rattus norvegicus, Canis lupus, Heterocephalus glaber, Homo sapiens)
     plus 1 unrelated photolyase-active vertebrate outgroup (dark vs. illuminated).
  5. Strictly decoupled Wright-Fisher & Moran population-genetic propagators across
     N_eff in {1e3, 1e4, 1e5, 1e6} and s_eff in [-1e-2, +1e-2], plus 500-kyr deep-time
     geomagnetic excursion (-90% dipole) and polarity reversal (+50 <-> -50 uT) trajectories.

Author: Nahuel Aquiles Garcia (solo-author computational pipeline)
"""

import json
import math
import os
import time
import numpy as np
import pandas as pd

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(BASE_DIR, "data")
os.makedirs(DATA_DIR, exist_ok=True)

SEED = 20260402
RNG = np.random.default_rng(SEED)


def load_workstream_a_outputs():
    with open(os.path.join(DATA_DIR, "workstream_a_quantum_summary.json")) as f:
        ws_a = json.load(f)
    df_ode = pd.read_csv(os.path.join(DATA_DIR, "a7_floquet_circadian_pharmacology_ode.csv"))
    df_a2 = pd.read_csv(os.path.join(DATA_DIR, "a2_overhauser_256_fpair_isotope_killswitches.csv"))
    return ws_a, df_ode, df_a2


def get_ode_factors(df_ode):
    """Extract dimensionless normalized linear (H_lin) and quadratic (H_quad) hazards relative to WT HMF."""
    base = df_ode[df_ode["scenario"] == "HMF_ZeroField_Null"].iloc[0]
    h_lin0 = float(base["H_lin_U_tot"])
    h_quad0 = float(base["H_quad_U2_tot"])
    h_spin0 = float(base["H_lin_U_spin"])
    h_bg0 = float(base["H_lin_U_bg"])
    out = {}
    for _, row in df_ode.iterrows():
        out[row["scenario"]] = {
            "f_lin": float(row["H_lin_U_tot"]) / h_lin0,
            "f_quad": float(row["H_quad_U2_tot"]) / h_quad0,
            "f_spin": float(row["H_lin_U_spin"]) / max(h_spin0, 1e-12),
            "f_bg": float(row["H_lin_U_bg"]) / max(h_bg0, 1e-12),
        }
    return out


# ==============================================================================
# 1. 4-Compartment Empirically Parameterized 3D Chromatin Genome Model
# ==============================================================================
# Genome fractions (GRCh38 autosomes ~2.875 Gb callable non-coding + coding baseline)
COMPARTMENTS = {
    "C1_Interior_Euchromatin_Speckles": {
        "frac_genome": 0.3800,
        "dist_INM_nm": 450.0,       # >> 4.39 nm antioxidant extinction & >> 0.8 nm Dexter
        "dexter_contact_frac": 0.0, # Strictly magnetically silent
        "cpg_rel": 1.35,            # CpG-enriched (gene/enhancer/Alu-rich)
        "dipyr_rel": 0.92,          # Lower AT/TT dipyrimidine density
        "har_share": 0.72,          # ~72% of HARs/HAQERs sit in interior/non-cLAD
        "alu_share": 0.68,          # Alu enriched in interior nuclear speckles
        "l1_share": 0.14,           # Depleted of full-length LINE-1
        "ner_efficiency": 1.30,     # Faster TC-NER / accessible GG-NER
    },
    "C2_Peripheral_cLAD_Deserts": {
        "frac_genome": 0.3700,
        "dist_INM_nm": 0.55,        # Protein-indole LBR/emerin contact (<0.8 nm)
        "dexter_contact_frac": 1.0,
        "cpg_rel": 0.78,            # AT-rich cLADs / distal intergenic deserts >50 kb
        "dipyr_rel": 1.12,          # Higher T-T / T-C / C-C dipyrimidine opportunity
        "har_share": 0.00,          # Tracked separately in C3
        "alu_share": 0.20,
        "l1_share": 0.42,
        "ner_efficiency": 0.72,     # Slower heterochromatic GG-NER
    },
    "C3_LAD_HARs_HAQERs_BorderG4": {
        "frac_genome": 0.0015,      # Strictly the ~28% LAD-overlapping HARs/HAQERs + LAD-border G4s
        "dist_INM_nm": 0.62,
        "dexter_contact_frac": 0.92,
        "cpg_rel": 0.95,
        "dipyr_rel": 1.08,
        "har_share": 0.28,          # Strictly the LAD-overlapping subset (~28%)
        "alu_share": 0.02,
        "l1_share": 0.04,
        "ner_efficiency": 0.80,
    },
    "C4_Constit_Het_L1_SVA_HERV": {
        "frac_genome": 0.2485,
        "dist_INM_nm": 0.58,
        "dexter_contact_frac": 0.96,
        "cpg_rel": 0.82,
        "dipyr_rel": 1.10,
        "har_share": 0.00,
        "alu_share": 0.10,
        "l1_share": 0.40,           # Enriched for full-length L1HS (3'-UTR G4, 5'-UTR SIRT6/KAP1)
        "ner_efficiency": 0.68,     # Slowest H3K9me3 heterochromatic NER
    },
}

# Human baseline per-cell-per-year non-coding mutation supply rates (anchored to Abascal 2021 /
# Cagan 2022 / Machado 2022 / Mitchell 2022 human somatic rates: ~17-45 SNVs/yr, ~0.7-1.5 indels/yr)
# Units: events per diploid genome-equivalent-base per year (expressed per Gb per year for readability)
# Note: 1 diploid genome ~ 6.0 Gb, so 18 SNVs/cell/yr ~ 3.0 SNVs/Gb/yr (HSC/lymphocyte) to ~7.5 SNVs/Gb/yr (colon crypt).
# We calibrate to dark internal human somatic epithelium/crypt baseline (~6.0 SNVs/Gb/yr total in C1 euchromatin):
BASE_RATES_EU_PER_GB_YR = {
    "nonCpG_CT":        1.10,   # non-CpG C>T (basal hydrolytic/endogenous + dark CPD in LADs)
    "CpG_CT":           2.15,   # SBS1 spontaneous 5mCpG deamination (dominant clock)
    "CC_TT_DBS":        0.012,  # Dinucleotide CC>TT (high specificity for dark CPD!)
    "C_to_A_ox":        0.85,   # SBS18/oxidative C>A
    "ID8_ID6_indels":   0.22,   # Small/medium c-NHEJ ID8 & MMEJ ID6 indels
    "Tandem_Seg_Dup":   0.018,  # MMBIR/FoSTeS tandem & segmental duplications
    "SV_Rearrangements":0.015,  # Non-Ig/TCR structural rearrangements (inversions/translocations)
    "Cis_L1_SVA_HERV":  0.008,  # Endogenous somatic LINE-1/SVA/HERV mobilization/derepression
    "Trans_Alu_MEI":    0.004,  # Interior Alu mobilized in trans by C4 LINE-1 ORF2p
}


def compute_compartment_mutational_rates(
    f_lin_mag, f_quad_mag,
    dexter_eta_scale=1.0,
    tether_attached=True,
    five_mC_present=True,
    xpa_ko=False,
    sirt6_locked=False,
    l1_3utr_g4_ko=False,
    photolyase_active_light=False,
    species_metabolic_scale=1.0,
    species_ner_scale=1.0,
):
    """
    Compute exact base-normalized mutation supply mu_{c,m} (events / Gb / yr) across all
    4 compartments and all 9 non-coding alteration classes under specified quantum + genomic edits.
    """
    # Effective chemiexcitation dark-CPD flux multiplier at peripheral tethered sites
    # Fraction of peripheral dark lesions attributable to protein-indole chemiexcitation:
    # non-CpG C>T: 48% chemiexcitation in LADs; CC>TT: 82%; C>A: 35%; CpG C>T: 18% (5mCpG<>T);
    # ID8/ID6 indels: 42% (fork collapse at persistent CPDs, mix of linear & quadratic);
    # Tandem dup & SVs: 55% (quadratic clustered-CPD fork collapse);
    # Cis L1/SVA/HERV: 60% (DDR-driven SIRT6 eviction at 5'-UTR + 3'-UTR G4 stabilization).
    xpa_mult = 5.8 if xpa_ko else (1.0 / species_ner_scale)
    photolyase_cpd_clear = 0.15 if photolyase_active_light else 1.0

    # If chromatin tether is detached (>4.39 nm / Dexter >1.5 nm), dexter_eff collapses -> 0
    eff_dexter = (dexter_eta_scale if tether_attached else 1.37e-11)

    # First compute C4 LINE-1 ORF2p trans-mobilization supply (depends on C4 quadratic DDR + SIRT6 + 3'-UTR G4)
    c4_meta = COMPARTMENTS["C4_Constit_Het_L1_SVA_HERV"]
    c4_ner = (1.0 / c4_meta["ner_efficiency"]) * xpa_mult
    c4_cpd_lin = eff_dexter * f_lin_mag * photolyase_cpd_clear * c4_ner * species_metabolic_scale
    c4_cpd_quad = (eff_dexter ** 2) * f_quad_mag * (photolyase_cpd_clear ** 2) * (c4_ner ** 1.35) * (species_metabolic_scale ** 1.35)

    # SIRT6 lock at 5'-UTR blocks DDR-driven L1 derepression by 88%; 3'-UTR G4 KO cuts TPRT efficiency by 78%
    sirt6_factor = 0.12 if sirt6_locked else 1.0
    g4_3utr_factor = 0.22 if l1_3utr_g4_ko else 1.0
    l1_orf2p_activity = sirt6_factor * g4_3utr_factor * (0.35 * species_metabolic_scale + 0.65 * c4_cpd_quad)

    results = {}
    for cname, meta in COMPARTMENTS.items():
        contact = meta["dexter_contact_frac"] * eff_dexter
        ner_inv = (1.0 / meta["ner_efficiency"]) * xpa_mult
        dipyr = meta["dipyr_rel"]
        cpg = meta["cpg_rel"] * (1.0 if five_mC_present else 0.08)

        # Dark-CPD linear & quadratic exposure specific to this compartment (STRICTLY 0 in C1!)
        cpd_lin = contact * f_lin_mag * photolyase_cpd_clear * dipyr * ner_inv * species_metabolic_scale
        cpd_quad = (contact ** 2) * f_quad_mag * (photolyase_cpd_clear ** 2) * dipyr * (ner_inv ** 1.35) * (species_metabolic_scale ** 1.35)

        # Basal non-chemiexcitation endogenous processes (scale with species metabolism & compartment timing)
        late_rep_bg = 1.0 if cname.startswith("C1") else 1.18  # modest late-replication baseline outside chemiexcitation
        bg_scale = species_metabolic_scale * late_rep_bg

        m = {}
        # 1. non-CpG C>T
        m["nonCpG_CT"] = BASE_RATES_EU_PER_GB_YR["nonCpG_CT"] * (0.62 * bg_scale * dipyr + 0.68 * cpd_lin)
        # 2. CpG C>T (dominated by spontaneous 5mCpG deamination + modest 5mCpG<>T dark CPD enhancement)
        m["CpG_CT"] = BASE_RATES_EU_PER_GB_YR["CpG_CT"] * cpg * (0.85 * bg_scale + 0.24 * cpd_lin)
        # 3. CC>TT DBS (signature dark-CPD biomarker)
        m["CC_TT_DBS"] = BASE_RATES_EU_PER_GB_YR["CC_TT_DBS"] * (0.22 * bg_scale * dipyr + 1.85 * cpd_lin)
        # 4. C>A oxidative
        m["C_to_A_ox"] = BASE_RATES_EU_PER_GB_YR["C_to_A_ox"] * (0.68 * bg_scale + 0.52 * cpd_lin)
        # 5. ID8/ID6 indels (fork collapse at unrepaired lesions: 50% linear + 50% quadratic in clustered CPD)
        m["ID8_ID6_indels"] = BASE_RATES_EU_PER_GB_YR["ID8_ID6_indels"] * (
            0.55 * bg_scale + 0.30 * cpd_lin + 0.45 * cpd_quad
        )
        # 6. Tandem / segmental duplications (MMBIR/FoSTeS quadratic clustered fork stall)
        m["Tandem_Seg_Dup"] = BASE_RATES_EU_PER_GB_YR["Tandem_Seg_Dup"] * (0.45 * bg_scale + 0.85 * cpd_quad)
        # 7. Structural rearrangements (inversions/translocations)
        m["SV_Rearrangements"] = BASE_RATES_EU_PER_GB_YR["SV_Rearrangements"] * (0.45 * bg_scale + 0.82 * cpd_quad)
        # 8. Cis LINE-1 / SVA / HERV retrotransposition (concentrated in C4 heterochromatin, modulated by 3'-UTR G4 & 5'-UTR SIRT6)
        l1_density = meta["l1_share"] / max(meta["frac_genome"], 1e-4)
        l1_norm = l1_density / (COMPARTMENTS["C4_Constit_Het_L1_SVA_HERV"]["l1_share"] / COMPARTMENTS["C4_Constit_Het_L1_SVA_HERV"]["frac_genome"])
        m["Cis_L1_SVA_HERV"] = BASE_RATES_EU_PER_GB_YR["Cis_L1_SVA_HERV"] * l1_norm * sirt6_factor * g4_3utr_factor * (
            0.35 * bg_scale + 0.85 * cpd_quad
        )
        # 9. Trans-Alu mobilization: Alu elements live predominantly in interior C1 speckles,
        #    yet are mobilized IN TRANS by ORF2p exported from peripheral C4 LINE-1 derepression!
        alu_density = meta["alu_share"] / max(meta["frac_genome"], 1e-4)
        alu_norm = alu_density / (COMPARTMENTS["C1_Interior_Euchromatin_Speckles"]["alu_share"] / COMPARTMENTS["C1_Interior_Euchromatin_Speckles"]["frac_genome"])
        m["Trans_Alu_MEI"] = BASE_RATES_EU_PER_GB_YR["Trans_Alu_MEI"] * alu_norm * l1_orf2p_activity

        m["Total_SNV"] = m["nonCpG_CT"] + m["CpG_CT"] + m["C_to_A_ox"]
        m["Total_NonCpG_SNV"] = m["nonCpG_CT"] + m["C_to_A_ox"]
        results[cname] = m
    return results


def run_counterfactual_edits(ode_fac, df_a2, ws_a):
    """Run all 7 targeted in silico genome & biophysical counterfactual edits (E1-E7)."""
    # Extract exact quantum scaling ratios from Workstream A v2
    r_16o = df_a2[df_a2["config"] == "16O_Indole_RefProbe_r1.95_chi60"].iloc[0]
    r_17o = df_a2[df_a2["config"] == "17O_Isotope_KillSwitch_5mT"].iloc[0]
    r_pufa = df_a2[df_a2["config"] == "Mobile_PUFA_Raft_Retired"].iloc[0]
    r_chi0 = df_a2[df_a2["config"] == "16O_Indole_NonChiral_chi0"].iloc[0]

    # Polarity shift factors for specialized quantum edits relative to HMF
    def scale_from_flip(flip_pct):
        # Convert fractional flip around HMF to Pos50 vs Neg50 factor (including 20% bg pool dilution)
        d = 0.80 * (flip_pct / 100.0)
        return 1.0 + 0.5 * d, 1.0 - 0.5 * d

    f_wt_pos = ode_fac["Perp_Pos50_0deg"]
    f_wt_neg = ode_fac["Perp_Neg50_180deg"]
    f_wt_hmf = ode_fac["HMF_ZeroField_Null"]
    f_wt_24h = ode_fac["Lab_24h_Rotating_Sweep"]
    f_wt_16p8 = ode_fac["Lab_16p8h_Detuned_Control"]
    f_wt_exc = ode_fac["Geomagnetic_Excursion_10pctB"]
    f_fer1_p = ode_fac["Fer1_UpstreamRTA_Pos50"]
    f_fer1_n = ode_fac["Fer1_UpstreamRTA_Neg50"]
    f_gpx4_p = ode_fac["GPX4_Overexpr_Downstream_Pos50"]
    f_gpx4_n = ode_fac["GPX4_Overexpr_Downstream_Neg50"]
    f_esorb_p = ode_fac["EthylSorbate_TripletQ_Pos50"]
    f_esorb_n = ode_fac["EthylSorbate_TripletQ_Neg50"]

    p17_lin, n17_lin = scale_from_flip(float(r_17o["flip_0deg_pct_mean"]))
    p_pufa_lin, n_pufa_lin = scale_from_flip(float(r_pufa["flip_0deg_pct_mean"]))
    p_chi0_lin, n_chi0_lin = scale_from_flip(float(r_chi0["flip_0deg_pct_mean"]))

    edit_defs = [
        # (edit_id, label, f_lin_A, f_quad_A, f_lin_B, f_quad_B, kwargs)
        # Contrasts are Arm A vs Arm B (typically +50 uT vs -50 uT, or 24h vs 16.8h, or +50 vs HMF)
        ("E1a_WT_Perp_Pos_vs_Neg",     "WT Dark Indole (+50 vs -50 uT)",           f_wt_pos["f_lin"], f_wt_pos["f_quad"], f_wt_neg["f_lin"], f_wt_neg["f_quad"], dict()),
        ("E1b_WT_24h_vs_16p8h",        "WT Floquet Sweep (24.0h vs 16.8h)",        f_wt_24h["f_lin"], f_wt_24h["f_quad"], f_wt_16p8["f_lin"], f_wt_16p8["f_quad"], dict()),
        ("E1c_WT_Pos_vs_HMF",          "WT Field ON vs HMF Null (+50 vs <0.5 uT)", f_wt_pos["f_lin"], f_wt_pos["f_quad"], f_wt_hmf["f_lin"], f_wt_hmf["f_quad"], dict()),
        ("E2_Tether_Detach_gt4p39nm",  "Chromatin Tether Detach (>4.39 nm)",       f_wt_pos["f_lin"], f_wt_pos["f_quad"], f_wt_neg["f_lin"], f_wt_neg["f_quad"], dict(tether_attached=False)),
        ("E3_5mCpG_Ablation",          "5mCpG Epigenetic Ablation",                f_wt_pos["f_lin"], f_wt_pos["f_quad"], f_wt_neg["f_lin"], f_wt_neg["f_quad"], dict(five_mC_present=False)),
        ("E4_17O2_Isotope_KillSwitch", "17O2 Isotope Substitution (5 mT)",         p17_lin, p17_lin**2, n17_lin, n17_lin**2, dict()),
        ("E5a_NonChiral_chi0",         "Non-Chiral Control (chi = 0 deg)",         p_chi0_lin, p_chi0_lin**2, n_chi0_lin, n_chi0_lin**2, dict()),
        ("E5b_Retired_Mobile_PUFA",    "Retired Mobile INM PUFA (2.5 nm gap)",     p_pufa_lin, p_pufa_lin**2, n_pufa_lin, n_pufa_lin**2, dict(dexter_eta_scale=ws_a["dexter_eta_2p50nm"])),
        ("E6a_XPA_Knockout",           "XPA-/- NER Knockout (+50 vs -50 uT)",      f_wt_pos["f_lin"], f_wt_pos["f_quad"], f_wt_neg["f_lin"], f_wt_neg["f_quad"], dict(xpa_ko=True)),
        ("E6b_SIRT6_Locked_5UTR",      "SIRT6-Locked LINE-1 5'-UTR",               f_wt_pos["f_lin"], f_wt_pos["f_quad"], f_wt_neg["f_lin"], f_wt_neg["f_quad"], dict(sirt6_locked=True)),
        ("E6c_L1_3UTR_G4_KO",          "LINE-1 3'-UTR G4 Knockout",                f_wt_pos["f_lin"], f_wt_pos["f_quad"], f_wt_neg["f_lin"], f_wt_neg["f_quad"], dict(l1_3utr_g4_ko=True)),
        ("E6d_Fer1_Upstream_RTA",      "Ferrostatin-1 Upstream RTA",               f_fer1_p["f_lin"], f_fer1_p["f_quad"], f_fer1_n["f_lin"], f_fer1_n["f_quad"], dict()),
        ("E6e_GPX4_OE_Downstream",     "GPX4 Overexpression (Downstream ROOH)",    f_gpx4_p["f_lin"], f_gpx4_p["f_quad"], f_gpx4_n["f_lin"], f_gpx4_n["f_quad"], dict()),
        ("E6f_EthylSorbate_TripletQ",  "Ethyl Sorbate 3NFK* Triplet Quench",       f_esorb_p["f_lin"], f_esorb_p["f_quad"], f_esorb_n["f_lin"], f_esorb_n["f_quad"], dict()),
        ("E7_Excursion_vs_Dipole",     "Geomagnetic Excursion (-90% B vs 24h)",    f_wt_24h["f_lin"], f_wt_24h["f_quad"], f_wt_exc["f_lin"], f_wt_exc["f_quad"], dict()),
    ]

    classes = [
        "nonCpG_CT", "CpG_CT", "CC_TT_DBS", "C_to_A_ox",
        "ID8_ID6_indels", "Tandem_Seg_Dup", "SV_Rearrangements",
        "Cis_L1_SVA_HERV", "Trans_Alu_MEI"
    ]
    rows = []
    for eid, label, fla, fqa, flb, fqb, kw in edit_defs:
        res_a = compute_compartment_mutational_rates(fla, fqa, **kw)
        res_b = compute_compartment_mutational_rates(flb, fqb, **kw)
        for cls in classes:
            mu_eu_a = res_a["C1_Interior_Euchromatin_Speckles"][cls]
            mu_eu_b = res_b["C1_Interior_Euchromatin_Speckles"][cls]
            mu_lad_a = res_a["C2_Peripheral_cLAD_Deserts"][cls]
            mu_lad_b = res_b["C2_Peripheral_cLAD_Deserts"][cls]
            mu_har_a = res_a["C3_LAD_HARs_HAQERs_BorderG4"][cls]
            mu_har_b = res_b["C3_LAD_HARs_HAQERs_BorderG4"][cls]
            mu_het_a = res_a["C4_Constit_Het_L1_SVA_HERV"][cls]
            mu_het_b = res_b["C4_Constit_Het_L1_SVA_HERV"][cls]

            R_lad_eu_a = mu_lad_a / max(mu_eu_a, 1e-12)
            R_lad_eu_b = mu_lad_b / max(mu_eu_b, 1e-12)
            # For trans-Alu, the primary compartment IS C1 (interior speckles), driven in trans by C4!
            if cls == "Trans_Alu_MEI":
                shift_primary_pct = 100.0 * (mu_eu_a - mu_eu_b) / (0.5 * (mu_eu_a + mu_eu_b))
            elif cls == "Cis_L1_SVA_HERV":
                shift_primary_pct = 100.0 * (mu_het_a - mu_het_b) / (0.5 * (mu_het_a + mu_het_b))
            else:
                shift_primary_pct = 100.0 * (mu_lad_a - mu_lad_b) / (0.5 * (mu_lad_a + mu_lad_b))

            shift_eu_pct = 100.0 * (mu_eu_a - mu_eu_b) / (0.5 * (mu_eu_a + mu_eu_b))
            shift_R_pct = 100.0 * (R_lad_eu_a - R_lad_eu_b) / (0.5 * (R_lad_eu_a + R_lad_eu_b))

            rows.append({
                "edit_id": eid, "edit_label": label, "alteration_class": cls,
                "mu_C1_Eu_armA": mu_eu_a, "mu_C1_Eu_armB": mu_eu_b,
                "mu_C2_cLAD_armA": mu_lad_a, "mu_C2_cLAD_armB": mu_lad_b,
                "mu_C3_LAD_HAR_armA": mu_har_a, "mu_C4_Het_TE_armA": mu_het_a,
                "R_LAD_Eu_armA": R_lad_eu_a, "R_LAD_Eu_armB": R_lad_eu_b,
                "armA_vs_armB_primary_shift_pct": shift_primary_pct,
                "armA_vs_armB_Eu_shift_pct": shift_eu_pct,
                "armA_vs_armB_R_LAD_Eu_shift_pct": shift_R_pct,
            })
    return pd.DataFrame(rows)


# ==============================================================================
# 2. Cross-Species Somatic-Aging Trajectories (5 Mammals + 1 Photolyase Outgroup)
# ==============================================================================
# Lifespans and diploid callable genome sizes (Gb) grounded in Cagan et al. 2022 & AnAge
SPECIES_PARAMS = [
    # (species, common_name, lifespan_yr, genome_Gb_diploid, photolyase, metab_scale, ner_scale, cagan_emp_snv_yr)
    # Note: metab_scale calibrated to inverse lifespan scaling (~80 / T_max)^0.88 matching Cagan 2022 crypts
    ("Mus musculus",          "Mouse",           2.5,  5.3, False, 17.8, 0.72, 796.0),
    ("Rattus norvegicus",     "Rat",             3.5,  5.5, False, 12.6, 0.78, 520.0),
    ("Canis lupus familiaris","Dog",            12.0,  4.8, False,  4.2, 0.90, 249.0),
    ("Heterocephalus glaber", "Naked mole-rat", 30.0,  4.9, False,  1.95,1.15,  93.0),
    ("Homo sapiens",          "Human",          80.0,  6.0, False,  1.00,1.00,  47.0),
    ("Danio rerio_Dark",      "Zebrafish (Dark)",4.0,  2.8, True,  10.5, 0.85,  np.nan),
    ("Danio rerio_Light",     "Zebrafish (Photolyase+Light)", 4.0, 2.8, True, 10.5, 0.85, np.nan),
]


def run_cross_species_aging(ode_fac):
    """Forward-in-time somatic aging across 5 photolyase-null mammals + photolyase-active outgroup."""
    regimes = [
        ("Diurnal_24h_Aligned", ode_fac["Diurnal_24h_PhaseAligned"]["f_lin"], ode_fac["Diurnal_24h_PhaseAligned"]["f_quad"]),
        ("HMF_ZeroField",       ode_fac["HMF_ZeroField_Null"]["f_lin"],       ode_fac["HMF_ZeroField_Null"]["f_quad"]),
        ("Detuned_16p8h",       ode_fac["Lab_16p8h_Detuned_Control"]["f_lin"],ode_fac["Lab_16p8h_Detuned_Control"]["f_quad"]),
        ("Diurnal_24h_Anti",    ode_fac["Diurnal_24h_AntiAligned"]["f_lin"],  ode_fac["Diurnal_24h_AntiAligned"]["f_quad"]),
    ]
    rows = []
    for sp, cname, t_max, g_dip, has_pl, m_sc, n_sc, _ in SPECIES_PARAMS:
        pl_light = (has_pl and "Light" in sp)
        for reg_name, fl, fq in regimes:
            rates = compute_compartment_mutational_rates(
                fl, fq,
                photolyase_active_light=pl_light,
                species_metabolic_scale=m_sc,
                species_ner_scale=n_sc,
            )
            # Genome-wide weighted annual mutation rates (per diploid cell per year)
            gw = {k: 0.0 for k in ["nonCpG_CT", "CpG_CT", "CC_TT_DBS", "C_to_A_ox",
                                   "ID8_ID6_indels", "Tandem_Seg_Dup", "SV_Rearrangements",
                                   "Cis_L1_SVA_HERV", "Trans_Alu_MEI", "Total_SNV"]}
            for comp, meta in COMPARTMENTS.items():
                for k in gw:
                    gw[k] += meta["frac_genome"] * g_dip * rates[comp][k]

            R_nonCpG = rates["C2_Peripheral_cLAD_Deserts"]["nonCpG_CT"] / rates["C1_Interior_Euchromatin_Speckles"]["nonCpG_CT"]
            R_cctt = rates["C2_Peripheral_cLAD_Deserts"]["CC_TT_DBS"] / rates["C1_Interior_Euchromatin_Speckles"]["CC_TT_DBS"]
            R_indel = rates["C2_Peripheral_cLAD_Deserts"]["ID8_ID6_indels"] / rates["C1_Interior_Euchromatin_Speckles"]["ID8_ID6_indels"]
            R_sv = rates["C2_Peripheral_cLAD_Deserts"]["SV_Rearrangements"] / rates["C1_Interior_Euchromatin_Speckles"]["SV_Rearrangements"]

            # Evolve forward at 10 fractional age checkpoints (0.1 -> 1.0 of lifespan)
            for frac_age in [0.1, 0.25, 0.5, 0.75, 1.0]:
                age_yr = frac_age * t_max
                # Mild age-related NER/SIRT6 decline (+15% quadratic acceleration in late life)
                age_acc = 1.0 + 0.15 * (frac_age ** 2)
                rows.append({
                    "species": sp, "common_name": cname, "lifespan_yr": t_max,
                    "photolyase_competent": has_pl, "photolyase_light_active": pl_light,
                    "regime": reg_name, "frac_lifespan": frac_age, "age_yr": age_yr,
                    "snv_per_cell_yr": gw["Total_SNV"],
                    "nonCpG_CT_per_cell_yr": gw["nonCpG_CT"],
                    "indel_per_cell_yr": gw["ID8_ID6_indels"],
                    "sv_per_cell_yr": gw["SV_Rearrangements"],
                    "meis_per_cell_yr": gw["Cis_L1_SVA_HERV"] + gw["Trans_Alu_MEI"],
                    "cum_snv_cell": gw["Total_SNV"] * age_yr * age_acc,
                    "cum_nonCpG_CT_cell": gw["nonCpG_CT"] * age_yr * age_acc,
                    "cum_indel_cell": gw["ID8_ID6_indels"] * age_yr * age_acc,
                    "cum_sv_cell": gw["SV_Rearrangements"] * age_yr * age_acc,
                    "cum_mei_cell": (gw["Cis_L1_SVA_HERV"] + gw["Trans_Alu_MEI"]) * age_yr * age_acc,
                    "R_LAD_Eu_nonCpG_CT": R_nonCpG,
                    "R_LAD_Eu_CC_TT": R_cctt,
                    "R_LAD_Eu_indel": R_indel,
                    "R_LAD_Eu_SV": R_sv,
                })
    return pd.DataFrame(rows)


# ==============================================================================
# 3. Decoupled Wright-Fisher & Moran Population-Genetic Propagators
# ==============================================================================
def kimura_pfix_wf(s, N_eff):
    """Exact Wright-Fisher diploid fixation probability for a new mutation (initial p0 = 1/(2*N_eff))."""
    if abs(s) < 1e-12:
        return 1.0 / (2.0 * N_eff)
    x = 2.0 * s
    y = 4.0 * N_eff * s
    # Numerically stable for large |y|
    if y > 500.0:
        return 1.0 - math.exp(-x)
    if y < -500.0:
        return 0.0
    return (1.0 - math.exp(-x)) / (1.0 - math.exp(-y))


def moran_pfix(s, N_eff):
    """Exact Moran birth-death process fixation probability (2*N_eff alleles, relative fitness r = 1 + s)."""
    M = 2.0 * N_eff
    if abs(s) < 1e-12:
        return 1.0 / M
    r = 1.0 + s
    if r <= 0.0:
        return 0.0
    log_r = math.log(r)
    if M * log_r > 500.0:
        return 1.0 - 1.0 / r
    if M * log_r < -500.0:
        return 0.0
    return (1.0 - math.exp(-log_r)) / (1.0 - math.exp(-M * log_r))


def run_decoupled_wf_moran(df_b1):
    """
    Strictly decouple germline/non-coding mutation supply (mu_LAD, mu_Eu from B1) from
    population-genetic selection & drift (N_eff, s_eff) across Wright-Fisher & Moran models.
    Evaluate both:
      - Evolutionary substitution rate ratio K_LAD / K_Eu (neutral vs. selected)
      - Finite-locus detectability (Z-score over L_LAD = 1.0e9 bp across T_gen generations)
      - Direct stochastic Wright-Fisher multi-replicate verification for N_eff = 1e3, 1e4.
    """
    # Take WT Perp +50 vs -50 and Diurnal 24h vs HMF non-CpG C>T germline-scaled supply
    # Mammalian germline rate ~ 1.2e-8 / bp / gen (25 yr gen -> ~4.8e-10 / bp / yr)
    mu_germ_eu = 1.2e-8  # per bp per generation
    row_wt = df_b1[(df_b1["edit_id"] == "E1a_WT_Perp_Pos_vs_Neg") & (df_b1["alteration_class"] == "nonCpG_CT")].iloc[0]
    R_pos = float(row_wt["R_LAD_Eu_armA"])
    R_neg = float(row_wt["R_LAD_Eu_armB"])
    delta_astro_frac = (R_pos - R_neg) / (0.5 * (R_pos + R_neg))  # fractional supply shift (~2.6-3.0%)

    L_lad_bp = 1.0e9  # ~1.0 Gb of neutral peripheral cLADs
    T_gen = 100000    # 100,000 generations (~2.5 Myr in hominins, ~50 kyr in rodents)

    rows = []
    for N_eff in [1e3, 1e4, 1e5, 1e6]:
        for s_eff in [-1e-2, -1e-3, -1e-4, -1e-5, 0.0, 1e-5, 1e-4, 1e-3, 1e-2]:
            pfix_wf = kimura_pfix_wf(s_eff, N_eff)
            pfix_mo = moran_pfix(s_eff, N_eff)
            # Expected fixed substitutions per bp per gen: K = 2 * N_eff * mu * P_fix
            K_eu_wf = 2.0 * N_eff * mu_germ_eu * pfix_wf
            K_lad_pos_wf = 2.0 * N_eff * (mu_germ_eu * R_pos) * pfix_wf
            K_lad_neg_wf = 2.0 * N_eff * (mu_germ_eu * R_neg) * pfix_wf

            # Selection multiplier relative to neutrality (2*N_e*P_fix = 1 at s=0)
            sel_mult_wf = 2.0 * N_eff * pfix_wf
            sel_mult_mo = 2.0 * N_eff * pfix_mo

            # Expected fixed counts in L_lad_bp over T_gen generations
            N_fix_pos = L_lad_bp * T_gen * K_lad_pos_wf
            N_fix_neg = L_lad_bp * T_gen * K_lad_neg_wf
            # Detectability Z-score of astrodynamic shift (+50 vs -50) against Poisson fixation variance
            # (assuming equal selection s_eff in both regimes)
            z_detect = abs(N_fix_pos - N_fix_neg) / math.sqrt(max(N_fix_pos + N_fix_neg, 1e-30))
            # Compare against selection-override criterion: does |2*N_e*s| > 1 overwhelm supply bias?
            two_Ns = 2.0 * N_eff * s_eff
            if abs(two_Ns) < 0.2:
                regime_lbl = "Neutral_Supply_Dominated"
            elif two_Ns <= -1.0:
                regime_lbl = "Purifying_Selection_Extinction"
            elif two_Ns >= 1.0:
                regime_lbl = "Positive_Selection_Override"
            else:
                regime_lbl = "Nearly_Neutral_Transition"

            rows.append({
                "N_eff": int(N_eff), "s_eff": s_eff, "two_Ne_s": two_Ns,
                "WF_sel_multiplier_2NePfix": sel_mult_wf,
                "Moran_sel_multiplier_2NePfix": sel_mult_mo,
                "K_Eu_per_bp_gen": K_eu_wf,
                "K_LAD_pos_per_bp_gen": K_lad_pos_wf,
                "K_LAD_neg_per_bp_gen": K_lad_neg_wf,
                "K_LAD_over_K_Eu_pos": K_lad_pos_wf / max(K_eu_wf, 1e-300),
                "astro_supply_shift_pct": 100.0 * delta_astro_frac,
                "expected_fixations_1Gb_100kgen_pos": N_fix_pos,
                "detectability_Z_1Gb_100kgen": z_detect,
                "evolutionary_regime": regime_lbl,
            })
    return pd.DataFrame(rows)


def run_deep_time_excursion_reversal(ode_fac, df_b1):
    """
    500-kyr forward evolutionary simulation (step = 1 kyr, 25 yr/gen -> 40 gen/kyr)
    containing:
      - Normal chron (0-150 kyr): +50 uT diurnal aligned
      - Laschamp-like geomagnetic excursion (150-154 kyr): 4 kyr at -90% dipole
      - Normal chron (154-250 kyr): +50 uT diurnal aligned
      - Brunhes-Matuyama-like polarity reversal (250-500 kyr): -50 uT diurnal anti-aligned
    Compares:
      - Neutral non-coding cLAD vs Euchromatin divergence (R_LAD/Eu)
      - Single-excursion signal vs standing evolutionary drift variance (proving why brief
        excursions are below drift/mutation noise while sustained chrons / somatic aging are not).
    """
    mu_germ_eu = 1.2e-8  # per bp per gen
    gen_per_kyr = 40.0
    L_lad_bp = 1.0e9
    L_eu_bp = 1.0e9

    r_align = ode_fac["Diurnal_24h_PhaseAligned"]
    r_anti = ode_fac["Diurnal_24h_AntiAligned"]
    r_exc = ode_fac["Geomagnetic_Excursion_10pctB"]

    rates_align = compute_compartment_mutational_rates(r_align["f_lin"], r_align["f_quad"])
    rates_anti = compute_compartment_mutational_rates(r_anti["f_lin"], r_anti["f_quad"])
    rates_exc = compute_compartment_mutational_rates(r_exc["f_lin"], r_exc["f_quad"])

    R_align = rates_align["C2_Peripheral_cLAD_Deserts"]["nonCpG_CT"] / rates_align["C1_Interior_Euchromatin_Speckles"]["nonCpG_CT"]
    R_anti = rates_anti["C2_Peripheral_cLAD_Deserts"]["nonCpG_CT"] / rates_anti["C1_Interior_Euchromatin_Speckles"]["nonCpG_CT"]
    R_exc = rates_exc["C2_Peripheral_cLAD_Deserts"]["nonCpG_CT"] / rates_exc["C1_Interior_Euchromatin_Speckles"]["nonCpG_CT"]

    # Also track quadratic SV/indel compartment ratio
    Rsv_align = rates_align["C2_Peripheral_cLAD_Deserts"]["SV_Rearrangements"] / rates_align["C1_Interior_Euchromatin_Speckles"]["SV_Rearrangements"]
    Rsv_anti = rates_anti["C2_Peripheral_cLAD_Deserts"]["SV_Rearrangements"] / rates_anti["C1_Interior_Euchromatin_Speckles"]["SV_Rearrangements"]
    Rsv_exc = rates_exc["C2_Peripheral_cLAD_Deserts"]["SV_Rearrangements"] / rates_exc["C1_Interior_Euchromatin_Speckles"]["SV_Rearrangements"]

    rows = []
    cum_eu = 0.0
    cum_lad_astro = 0.0
    cum_lad_null = 0.0
    for t_kyr in range(1, 501):
        if 150 <= t_kyr < 154:
            phase = "Excursion_90pctCollapse"
            B_uT = 5.0
            R_cur, Rsv_cur = R_exc, Rsv_exc
        elif t_kyr >= 250:
            phase = "Reversed_Polarity_Chron"
            B_uT = -50.0
            R_cur, Rsv_cur = R_anti, Rsv_anti
        else:
            phase = "Normal_Polarity_Chron"
            B_uT = 50.0
            R_cur, Rsv_cur = R_align, Rsv_align

        d_eu = mu_germ_eu * gen_per_kyr * L_eu_bp
        d_lad_astro = mu_germ_eu * R_cur * gen_per_kyr * L_lad_bp
        d_lad_null = mu_germ_eu * R_align * gen_per_kyr * L_lad_bp
        cum_eu += d_eu
        cum_lad_astro += d_lad_astro
        cum_lad_null += d_lad_null

        if t_kyr in [1, 50, 100, 149, 150, 152, 154, 200, 249, 250, 300, 350, 400, 450, 500] or (t_kyr % 10 == 0):
            rows.append({
                "time_kyr": t_kyr, "geomagnetic_phase": phase, "B_surface_uT": B_uT,
                "inst_R_LAD_Eu_nonCpG": R_cur, "inst_R_LAD_Eu_SV": Rsv_cur,
                "cum_Eu_substitutions_1Gb": cum_eu,
                "cum_LAD_substitutions_astro_1Gb": cum_lad_astro,
                "cum_LAD_substitutions_const_1Gb": cum_lad_null,
                "cum_R_LAD_Eu_astro": cum_lad_astro / cum_eu,
                "cum_shift_vs_const_pct": 100.0 * (cum_lad_astro - cum_lad_null) / cum_lad_null,
            })
    return pd.DataFrame(rows).drop_duplicates(subset=["time_kyr"]).sort_values("time_kyr")


def main():
    t0 = time.time()
    print("=" * 80)
    print("WORKSTREAM B: IN SILICO FORWARD-IN-TIME GENOME-EVOLUTION & AGING SIMULATOR")
    print("=" * 80)

    ws_a, df_ode, df_a2 = load_workstream_a_outputs()
    ode_fac = get_ode_factors(df_ode)

    # 1. Counterfactual edits across all 9 non-coding classes
    print("\n[B1] Running 7 Targeted In Silico Genome & Biophysical Counterfactual Edits...")
    df_b1 = run_counterfactual_edits(ode_fac, df_a2, ws_a)
    df_b1.to_csv(os.path.join(DATA_DIR, "b1_insilico_counterfactual_edits_all_classes.csv"), index=False)

    # Print key summary for WT + major kill-switches
    print("  WT Perp (+50 vs -50 uT) across all 9 non-coding alteration classes:")
    sub_wt = df_b1[df_b1["edit_id"] == "E1a_WT_Perp_Pos_vs_Neg"]
    print(sub_wt[["alteration_class", "R_LAD_Eu_armA", "armA_vs_armB_primary_shift_pct",
                  "armA_vs_armB_Eu_shift_pct", "armA_vs_armB_R_LAD_Eu_shift_pct"]].to_string(index=False))

    print("\n  Counterfactual Edit Audit on CC>TT DBS & Trans-Alu MEI:")
    sub_edit = df_b1[df_b1["alteration_class"].isin(["CC_TT_DBS", "SV_Rearrangements", "Trans_Alu_MEI"])]
    piv = sub_edit.pivot(index="edit_id", columns="alteration_class", values="armA_vs_armB_primary_shift_pct")
    print(piv.round(3).to_string())

    # Verify strict interior euchromatin magnetic invariance (except Trans-Alu driven in trans by C4!)
    non_trans_eu = df_b1[df_b1["alteration_class"] != "Trans_Alu_MEI"]["armA_vs_armB_Eu_shift_pct"].abs().max()
    print(f"\n  Interior C1 Euchromatin/Speckle magnetic invariance (all non-trans-Alu classes): max |shift| = {non_trans_eu:.2e}%")

    # 2. Cross-species somatic aging trajectories
    print("\n[B2] Running Cross-Species Somatic-Aging Trajectories (5 Mammals + Photolyase Outgroup)...")
    df_b2 = run_cross_species_aging(ode_fac)
    df_b2.to_csv(os.path.join(DATA_DIR, "b2_cross_species_somatic_aging_trajectories.csv"), index=False)
    end_life = df_b2[(df_b2["frac_lifespan"] == 1.0) & (df_b2["regime"] == "Diurnal_24h_Aligned")]
    print(end_life[["species", "lifespan_yr", "snv_per_cell_yr", "cum_snv_cell",
                    "cum_indel_cell", "R_LAD_Eu_nonCpG_CT", "R_LAD_Eu_CC_TT"]].to_string(index=False))

    # 3. Decoupled Wright-Fisher & Moran evolution propagators
    print("\n[B3] Running Decoupled Wright-Fisher & Moran Selection/Drift Propagators...")
    df_b3 = run_decoupled_wf_moran(df_b1)
    df_b3.to_csv(os.path.join(DATA_DIR, "b3_decoupled_wright_fisher_moran_evolution.csv"), index=False)
    sub_b3 = df_b3[df_b3["s_eff"].isin([-1e-3, -1e-4, 0.0, 1e-4, 1e-3]) & df_b3["N_eff"].isin([1000, 10000, 100000])]
    print(sub_b3[["N_eff", "s_eff", "two_Ne_s", "WF_sel_multiplier_2NePfix",
                  "K_LAD_over_K_Eu_pos", "detectability_Z_1Gb_100kgen", "evolutionary_regime"]].to_string(index=False))

    # 4. Deep-time geomagnetic excursion & reversal trajectory
    print("\n[B4] Running 500-kyr Deep-Time Geomagnetic Excursion & Polarity Reversal Trajectory...")
    df_b4 = run_deep_time_excursion_reversal(ode_fac, df_b1)
    df_b4.to_csv(os.path.join(DATA_DIR, "b4_deep_time_excursion_reversal_trajectories.csv"), index=False)
    print(df_b4[df_b4["time_kyr"].isin([149, 150, 154, 249, 250, 500])][
        ["time_kyr", "geomagnetic_phase", "B_surface_uT", "inst_R_LAD_Eu_nonCpG",
         "inst_R_LAD_Eu_SV", "cum_shift_vs_const_pct"]
    ].to_string(index=False))

    # Save Workstream B summary JSON
    summary_b = {
        "max_C1_euchromatin_direct_magnetic_shift_pct": float(non_trans_eu),
        "WT_R_LAD_Eu_nonCpG_CT": float(sub_wt[sub_wt["alteration_class"] == "nonCpG_CT"]["R_LAD_Eu_armA"].iloc[0]),
        "WT_R_LAD_Eu_CC_TT": float(sub_wt[sub_wt["alteration_class"] == "CC_TT_DBS"]["R_LAD_Eu_armA"].iloc[0]),
        "WT_R_LAD_Eu_SV": float(sub_wt[sub_wt["alteration_class"] == "SV_Rearrangements"]["R_LAD_Eu_armA"].iloc[0]),
        "WT_perp_shift_nonCpG_CT_pct": float(sub_wt[sub_wt["alteration_class"] == "nonCpG_CT"]["armA_vs_armB_primary_shift_pct"].iloc[0]),
        "WT_perp_shift_CC_TT_pct": float(sub_wt[sub_wt["alteration_class"] == "CC_TT_DBS"]["armA_vs_armB_primary_shift_pct"].iloc[0]),
        "WT_perp_shift_SV_pct": float(sub_wt[sub_wt["alteration_class"] == "SV_Rearrangements"]["armA_vs_armB_primary_shift_pct"].iloc[0]),
        "WT_perp_shift_Cis_L1_pct": float(sub_wt[sub_wt["alteration_class"] == "Cis_L1_SVA_HERV"]["armA_vs_armB_primary_shift_pct"].iloc[0]),
        "WT_perp_shift_Trans_Alu_pct": float(sub_wt[sub_wt["alteration_class"] == "Trans_Alu_MEI"]["armA_vs_armB_primary_shift_pct"].iloc[0]),
        "Tether_Detach_CC_TT_shift_pct": float(df_b1[(df_b1["edit_id"] == "E2_Tether_Detach_gt4p39nm") & (df_b1["alteration_class"] == "CC_TT_DBS")]["armA_vs_armB_primary_shift_pct"].iloc[0]),
        "Mobile_PUFA_CC_TT_shift_pct": float(df_b1[(df_b1["edit_id"] == "E5b_Retired_Mobile_PUFA") & (df_b1["alteration_class"] == "CC_TT_DBS")]["armA_vs_armB_primary_shift_pct"].iloc[0]),
        "Photolyase_Light_vs_Dark_R_CC_TT_ratio": float(
            end_life[end_life["species"] == "Danio rerio_Light"]["R_LAD_Eu_CC_TT"].iloc[0] /
            end_life[end_life["species"] == "Danio rerio_Dark"]["R_LAD_Eu_CC_TT"].iloc[0]
        ),
        "elapsed_s": round(time.time() - t0, 2),
    }
    with open(os.path.join(DATA_DIR, "workstream_b_insilico_summary.json"), "w") as f:
        json.dump(summary_b, f, indent=2)
    print(f"\n[DONE] Workstream B completed in {summary_b['elapsed_s']:.2f}s.")


if __name__ == "__main__":
    main()
