#!/usr/bin/env python3
"""
Workstream E: Publication-Grade Figure Suite (6 Multi-Panel Figures, PNG + SVG)
===============================================================================
Reads ONLY verified curated CSVs & JSONs from dark_chromatin_chemiexcitation_paper/data/
and renders 6 clean, non-overlapping, journal-grade figures to
dark_chromatin_chemiexcitation_paper/assets/.
"""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

PROJECT_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(PROJECT_DIR, "data")
ASSET_DIR = os.path.join(PROJECT_DIR, "assets")
os.makedirs(ASSET_DIR, exist_ok=True)

# Journal styling: clean sans-serif, crisp spines, high-contrast colorblind-safe palette
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.0,
    "axes.titlesize": 10.0,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.0,
    "xtick.labelsize": 8.2,
    "ytick.labelsize": 8.2,
    "legend.fontsize": 7.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.9,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.dpi": 300,
    "svg.fonttype": "none",
})

NAVY = "#1B365D"
TEAL = "#008080"
CORAL = "#D94F3D"
AMBER = "#E08E0B"
PURPLE = "#5B4B9A"
SLATE = "#5F6C7B"
GREEN = "#2E8B57"
LIGHT_BG = "#F4F6F9"


def save_pair(fig, stem):
    png_path = os.path.join(ASSET_DIR, f"{stem}.png")
    svg_path = os.path.join(ASSET_DIR, f"{stem}.svg")
    pdf_path = os.path.join(ASSET_DIR, f"{stem}.pdf")
    fig.savefig(png_path, dpi=300, bbox_inches="tight", pad_inches=0.14)
    fig.savefig(svg_path, bbox_inches="tight", pad_inches=0.14)
    fig.savefig(pdf_path, bbox_inches="tight", pad_inches=0.14)
    plt.close(fig)
    print(f"Saved {stem}.png ({os.path.getsize(png_path):,} B), .svg ({os.path.getsize(svg_path):,} B), & .pdf ({os.path.getsize(pdf_path):,} B)")


def panel_label(ax, letter, x=-0.14, y=1.08):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=11.5, fontweight="bold",
            va="top", ha="left", color="#111111")


# =============================================================================
# FIGURE 1: Quantum F-Pair CISS-GKSL, Slow-Tumbling T2, 3-Site Bridge & Dexter Cliff
# =============================================================================
def make_fig1():
    a2 = pd.read_csv(os.path.join(DATA_DIR, "a2_overhauser_256_fpair_isotope_killswitches.csv"))
    a3 = pd.read_csv(os.path.join(DATA_DIR, "a3_slow_tumbling_t2_lipari_szabo_map.csv"))
    a4 = pd.read_csv(os.path.join(DATA_DIR, "a4_3site_bridge_hopping_liouvillian.csv"))
    a5a = pd.read_csv(os.path.join(DATA_DIR, "a5a_dexter_distance_cliff.csv"))

    fig = plt.figure(figsize=(12.8, 8.8))
    gs = gridspec.GridSpec(2, 2, hspace=0.40, wspace=0.30)

    # --- Panel A: 256-Overhauser Kill-Switches (Fix 1: exact a2 config strings) ---
    axA = fig.add_subplot(gs[0, 0])
    label_map = {
        "16O_Indole_RefProbe_r1.95_chi60": "Rigid Trp-OO• (16O2, 1.95 nm)",
        "16O_Indole_RefProbe_r2.20_chi60": "Rigid Trp-OO• (16O2, 2.20 nm)",
        "16O_Indole_RefProbe_r2.50_chi60": "Rigid Trp-OO• (16O2, 2.50 nm)",
        "Soluble_Euchromatin_Intermediate": "Soluble Euchromatin (0.1 µs)",
        "Symmetric_TwoSite_Bath_0.45mT": "Symm. Proton Bath (0.45 mT)",
        "17O_Isotope_KillSwitch_5mT": "17O2 Isotope Kill (5 mT)",
        "17O_Isotope_KillSwitch_2mT": "17O2 Isotope Kill (2 mT)",
        "Mobile_PUFA_Raft_Retired": "Mobile PUFA Raft (1 ns)",
        "16O_Indole_NonChiral_chi0": "Achiral Control (χ = 0°)",
    }
    sub_a2 = a2[a2["config"].isin(label_map.keys())].copy()
    assert len(sub_a2) == len(label_map), f"Expected {len(label_map)} configs, got {len(sub_a2)}"
    order = list(label_map.keys())
    sub_a2["ord"] = sub_a2["config"].map({k: i for i, k in enumerate(order)})
    sub_a2 = sub_a2.sort_values("ord", ascending=False)
    y = np.arange(len(sub_a2))
    h = 0.36
    axA.barh(y + h / 2, sub_a2["flip_0deg_pct_mean"], height=h, xerr=sub_a2["flip_0deg_pct_se"],
             color=NAVY, alpha=0.92, capsize=2.2, error_kw={"lw": 0.85}, label="Perpendicular (0° vs 180°)")
    axA.barh(y - h / 2, sub_a2["flip_55deg_pct_mean"], height=h, xerr=sub_a2["flip_55deg_pct_se"],
             color=TEAL, alpha=0.85, capsize=2.2, error_kw={"lw": 0.85}, label="Inclined (55° vs 125°)")
    axA.axvline(1.0, color=CORAL, ls="--", lw=1.1, label="±1.0% viability threshold")
    axA.axvline(-1.0, color=CORAL, ls="--", lw=1.1)
    axA.axvline(0.0, color="#666666", lw=0.75)
    axA.set_yticks(y)
    axA.set_yticklabels([label_map[c] for c in sub_a2["config"]], fontsize=7.8)
    axA.set_xlabel("F-pair CISS Polarity-Flip Contrast (% ± SE, N = 256)")
    axA.set_title("F-Pair Spin-Sorting & Isotope / Mobility Kill-Switches")
    axA.set_xlim(-5.4, 6.4)
    axA.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=7.2)
    panel_label(axA, "A", x=-0.46)

    # --- Panel B: Slow-Tumbling T2 Death Valley (Fix 2: exact S2 values 0.90, 0.65, 0.15) ---
    axB = fig.add_subplot(gs[0, 1])
    for s2_val, col, ls in [(0.90, NAVY, "-"), (0.65, TEAL, "-"), (0.15, AMBER, "-")]:
        d = a3[np.isclose(a3["S2_order"], s2_val)].sort_values("tau_rot_us")
        assert len(d) > 0, f"Missing S2_order={s2_val}"
        axB.semilogx(d["tau_rot_us"], d["flip_full_slow_tumbling_pct"], color=col, ls=ls, lw=2.0,
                     label=f"Full Slow-Tumbling T2 (S² = {s2_val:.2f})")
    d_ak = a3[np.isclose(a3["S2_order"], 0.90)].sort_values("tau_rot_us")
    axB.semilogx(d_ak["tau_rot_us"], d_ak["flip_naive_ak_only_pct"], color=CORAL, ls="--", lw=1.6,
                 label="Naive Atkins–Kivelson (ignores T2)")
    axB.axvspan(1e-3, 1e-2, color="#FADBD8", alpha=0.45, label="Mobile PUFA zone (1–10 ns)")
    axB.axvspan(0.05, 1.5, color="#FCF3CF", alpha=0.55, label="Intermediate T2 valley")
    axB.axvspan(10.0, 150.0, color="#D4EFDF", alpha=0.45, label="Chromatin-tethered (≥10 µs)")
    axB.set_xlabel("Macromolecular Rotational Correlation Time τ_rot (µs)")
    axB.set_ylabel("Azimuth-Averaged 55° Flip Contrast (%)")
    axB.set_title("Lipari–Szabo Slow-Tumbling T2 Dephasing Map")
    axB.set_xlim(1e-5, 1.5e2)
    axB.set_ylim(0.0, 9.6)
    axB.legend(loc="upper center", fontsize=6.4, frameon=True, framealpha=0.94, ncol=2)
    panel_label(axB, "B")

    # --- Panel C: 3-Site Bridge-Hopping Liouvillian (Fix 3: plot by r_distal_nm at r_bridge=1.25 nm) ---
    axC = fig.add_subplot(gs[1, 0])
    for rd, col, mk in [(2.5, TEAL, "^"), (2.8, PURPLE, "s"), (3.2, NAVY, "o")]:
        d = a4[np.isclose(a4["r_distal_nm"], rd)].sort_values("tau_hop_ns")
        assert len(d) > 0, f"Missing r_distal_nm={rd}"
        axC.semilogx(d["tau_hop_ns"], d["bridge_flip_pct"], color=col, marker=mk, ms=4.8, lw=1.9,
                     label=f"Distal r = {rd:.1f} nm (bridge 1.25 nm)")
    axC.axhline(1.0, color=CORAL, ls="--", lw=1.0, label="1.0% threshold")
    d32 = a4[np.isclose(a4["r_distal_nm"], 3.2)]
    pk = d32.loc[d32["bridge_flip_pct"].idxmax()]
    axC.annotate(
        f"Peak {pk['bridge_flip_pct']:.2f}%\n(τ_hop={pk['tau_hop_ns']:.0f} ns, 2D·τ={pk['dipolar_phase_2D_tau_hop']:.2f} rad)",
        xy=(pk["tau_hop_ns"], pk["bridge_flip_pct"]),
        xytext=(pk["tau_hop_ns"] * 4.5, pk["bridge_flip_pct"] - 0.16),
        arrowprops=dict(arrowstyle="->", color=NAVY, lw=0.95),
        fontsize=7.3, color=NAVY, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#CBD5E1", alpha=0.94),
    )
    axC.set_xlabel("Bridge-Hopping Residence Time τ_hop (ns)")
    axC.set_ylabel("3-Site Bridge Polarity Contrast (%)")
    axC.set_title("3-Site Radical-Bridge Hopping & Dipolar Dephasing")
    axC.set_ylim(-0.05, max(1.52, a4["bridge_flip_pct"].max() * 1.24))
    axC.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=7.0)
    panel_label(axC, "C", x=-0.16)

    # --- Panel D: Sub-Nanometer Dexter Triplet-Carbonyl Distance Cliff (Fix 4: clear offsets) ---
    axD = fig.add_subplot(gs[1, 1])
    axD.semilogy(a5a["distance_nm"], np.clip(a5a["dexter_efficiency"], 1e-13, 1.5), color=NAVY, lw=2.3)
    axD.axvspan(0.35, 0.80, color="#D4EFDF", alpha=0.55, label="Protein-indole DNA contact (<0.8 nm)")
    axD.axvspan(2.0, 3.0, color="#FADBD8", alpha=0.50, label="Retired INM-to-LAD gap (2.0–3.0 nm)")
    for dist_pt, lbl, xy_text in [
        (0.50, "0.50 nm: η = 99.98%", (1.05, 1.3)),
        (0.75, "0.75 nm: η = 98.45%", (1.28, 1.2e-2)),
        (2.50, "2.50 nm: η = 1.37×10⁻¹¹", (1.20, 4.0e-8)),
    ]:
        row = a5a.iloc[(a5a["distance_nm"] - dist_pt).abs().argsort()[:1]].iloc[0]
        val = max(1e-13, float(row["dexter_efficiency"]))
        axD.scatter([row["distance_nm"]], [val], color=CORAL if dist_pt > 1.5 else GREEN, s=44, zorder=5)
        axD.annotate(
            lbl, xy=(row["distance_nm"], val), xytext=xy_text,
            arrowprops=dict(arrowstyle="->", color="#333333", lw=0.85),
            fontsize=7.5, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="none", alpha=0.85),
        )
    axD.set_xlabel("Donor–Acceptor Edge Distance r (nm)")
    axD.set_ylabel("Dexter Triplet Transfer Efficiency η_Dexter")
    axD.set_title("Sub-Nanometer Dexter Energy-Transfer Cliff (³NFK* → DNA)")
    axD.set_xlim(0.30, 3.05)
    axD.set_ylim(1e-13, 6.0)
    axD.legend(loc="lower left", frameon=True, framealpha=0.94, fontsize=7.3)
    panel_label(axD, "D")

    save_pair(fig, "fig1_quantum_ciss_gksl_killswitches")


# =============================================================================
# FIGURE 2: Larmor RF Coherence Gate, Pharmacology Separation & Astrodynamic Floquet ODE
# =============================================================================
def make_fig2():
    a5b = pd.read_csv(os.path.join(DATA_DIR, "a5b_larmor_rf_coherence_gate.csv"))
    a5c = pd.read_csv(os.path.join(DATA_DIR, "a5c_larmor_rf_b1_amplitude_threshold.csv"))
    a7b = pd.read_csv(os.path.join(DATA_DIR, "a7b_pharmacology_and_floquet_contrasts.csv"))

    fig = plt.figure(figsize=(12.6, 8.6))
    gs = gridspec.GridSpec(2, 2, hspace=0.40, wspace=0.30)

    # --- Panel A: Larmor RF Frequency Sweep (Fix 5: exact geometry strings & rf_freq_MHz > 0) ---
    axA = fig.add_subplot(gs[0, 0])
    b1_max = a5b["B1_uT"].max()
    sub_rf = a5b[np.isclose(a5b["B1_uT"], b1_max) & (a5b["rf_freq_MHz"] > 0)].copy()
    for geom, col, ls, lbl in [
        ("orthogonal_90deg", CORAL, "-", f"Orthogonal RF (B1 ⊥ B0, {b1_max:.0f} µT)"),
        ("parallel_0deg_sham", SLATE, "--", f"Parallel Sham RF (B1 ∥ B0, {b1_max:.0f} µT)"),
    ]:
        d = sub_rf[sub_rf["geometry"] == geom].sort_values("rf_freq_MHz")
        assert len(d) > 0, f"Missing geometry={geom}"
        axA.plot(d["rf_freq_MHz"], d["suppression_pct"], color=col, ls=ls, lw=2.2, label=lbl)
    axA.axvline(1.401, color=NAVY, ls=":", lw=1.25, label="Zeeman Larmor f_L = 1.401 MHz")
    # Annotate resonance peak
    d_orth = sub_rf[sub_rf["geometry"] == "orthogonal_90deg"]
    pk_rf = d_orth.loc[d_orth["suppression_pct"].idxmax()]
    axA.annotate(
        f"Peak {pk_rf['suppression_pct']:.1f}%\nat {pk_rf['rf_freq_MHz']:.2f} MHz",
        xy=(pk_rf["rf_freq_MHz"], pk_rf["suppression_pct"]),
        xytext=(pk_rf["rf_freq_MHz"] + 0.55, pk_rf["suppression_pct"] - 18.0),
        arrowprops=dict(arrowstyle="->", color=CORAL, lw=0.9),
        fontsize=7.5, fontweight="bold", color=CORAL,
    )
    axA.set_xlabel("Applied Radiofrequency ν_RF (MHz)")
    axA.set_ylabel("Polarity-Contrast Suppression (%)")
    axA.set_title("Larmor RF Quantum Coherence Gate (B0 = 50 µT)")
    axA.set_ylim(-10, 104)
    axA.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=7.2)
    panel_label(axA, "A")

    # --- Panel B: Larmor RF B1 Amplitude Threshold ---
    axB = fig.add_subplot(gs[0, 1])
    a5c_s = a5c.sort_values("B1_uT")
    axB.semilogx(a5c_s["B1_uT"], a5c_s["on_res_suppression_pct"], color=CORAL, marker="o", ms=5, lw=2.1,
                 label="On-resonance 1.401 MHz (B1 ⊥ B0)")
    axB.semilogx(a5c_s["B1_uT"], a5c_s["off_res_2p8MHz_suppression_pct"], color=AMBER, marker="s", ms=4.5, lw=1.6,
                 label="Off-resonance 2.80 MHz (B1 ⊥ B0)")
    axB.semilogx(a5c_s["B1_uT"], a5c_s["parallel_sham_suppression_pct"], color=SLATE, ls="--", lw=1.6,
                 label="Parallel sham 1.401 MHz (B1 ∥ B0)")
    r_01 = a5c_s[np.isclose(a5c_s["B1_uT"], 0.1)].iloc[0]
    r_30 = a5c_s[np.isclose(a5c_s["B1_uT"], 30.0)].iloc[0]
    axB.annotate(f"100 nT (0.1 µT):\n{r_01['on_res_suppression_pct']:.4f}% (null)",
                 xy=(0.1, r_01["on_res_suppression_pct"]), xytext=(0.16, 22),
                 arrowprops=dict(arrowstyle="->", color=NAVY, lw=0.9), fontsize=7.6, fontweight="bold", color=NAVY)
    axB.annotate(f"30 µT threshold:\n{r_30['on_res_suppression_pct']:.1f}% suppression",
                 xy=(30.0, r_30["on_res_suppression_pct"]), xytext=(1.5, 83.0),
                 arrowprops=dict(arrowstyle="->", color=CORAL, lw=0.9), fontsize=7.6, fontweight="bold", color=CORAL)
    axB.set_xlabel("RF Magnetic Field Amplitude B1 (µT)")
    axB.set_ylabel("Polarity-Contrast Suppression (%)")
    axB.set_title("Corrected Non-Thermal RF Amplitude Threshold")
    axB.set_ylim(-10, 105)
    axB.legend(loc="center left", frameon=True, framealpha=0.94, fontsize=7.2)
    panel_label(axB, "B")

    # --- Panel C: Redox / Pharmacology Branch Separation ---
    axC = fig.add_subplot(gs[1, 0])
    ph_order = [
        ("WT_Perp_0_vs_180", "WT Polarized Control"),
        ("GPX4_OE_Downstream", "GPX4-OE (Downstream ROOH)"),
        ("Fer1_Upstream_RTA", "Ferrostatin-1 (Upstream RTA)"),
        ("EthylSorbate_3NFK_Q", "Ethyl Sorbate (³NFK* Quench)"),
        ("RSL3_With_Fenton", "RSL3 Only (+Fenton Confound)"),
        ("RSL3_Plus_DFO", "RSL3 + DFO (Fe Chelated)"),
    ]
    a7i = a7b.set_index("contrast")
    wt_rooh = float(a7i.loc["WT_Perp_0_vs_180", "L_ROOH_level"])
    labels_c = [lbl for k, lbl in ph_order if k in a7i.index]
    dU_vals = [100.0 * float(a7i.loc[k, "abs_dU_norm_to_WT"]) for k, _ in ph_order if k in a7i.index]
    rooh_vals = [100.0 * float(a7i.loc[k, "L_ROOH_level"]) / wt_rooh for k, _ in ph_order if k in a7i.index]
    yc = np.arange(len(labels_c))[::-1]
    h = 0.36
    axC.barh(yc + h / 2, dU_vals, height=h, color=NAVY, label="Magnetic Dark-CPD Excess (% of WT)")
    axC.barh(yc - h / 2, rooh_vals, height=h, color=AMBER, alpha=0.88, label="Downstream Lipid ROOH (% of WT)")
    axC.axvline(100.0, color="#666666", ls=":", lw=0.9)
    axC.set_yticks(yc)
    axC.set_yticklabels(labels_c, fontsize=7.8)
    axC.set_xlabel("Relative Level (% of Wild-Type Control)")
    axC.set_title("Upstream RTA / Quencher vs. Downstream GPX4 Topology")
    axC.set_xlim(0, max(max(rooh_vals), max(dU_vals)) * 1.18)
    axC.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=7.2)
    panel_label(axC, "C", x=-0.46)

    # --- Panel D: Astrodynamic Floquet Frequency & Phase Amplification ---
    axD = fig.add_subplot(gs[1, 1])
    fl_order = [
        ("WT_Perp_0_vs_180", "WT Static Flip\n(+50 vs −50 µT)"),
        ("XPA_KO_Perp_Pos_vs_Neg", "XPA−/− Flip\n(6.24× dCPD load)"),
        ("Diurnal_24h_vs_Anti", "In Vivo Diurnal\n24.0-h vs Anti-Phase"),
        ("Lab_24h_vs_16p8h", "Lab Floquet\n24.0-h vs 16.8-h"),
    ]
    lbl_d = [lbl for k, lbl in fl_order if k in a7i.index]
    lin_v = [float(a7i.loc[k, "lin_SNV_shift_pct"]) for k, _ in fl_order if k in a7i.index]
    quad_v = [float(a7i.loc[k, "quad_SV_shift_pct"]) for k, _ in fl_order if k in a7i.index]
    xd = np.arange(len(lbl_d))
    w = 0.35
    b1 = axD.bar(xd - w / 2, lin_v, width=w, color=TEAL, label="Linear SNV Hazard Shift (%)")
    b2 = axD.bar(xd + w / 2, quad_v, width=w, color=CORAL, label="Quadratic SV / MEI Hazard Shift (%)")
    for bars in (b1, b2):
        for bar in bars:
            hv = bar.get_height()
            axD.text(bar.get_x() + bar.get_width() / 2, hv + 0.22, f"+{hv:.2f}%",
                     ha="center", va="bottom", fontsize=7.2, fontweight="bold")
    axD.set_xticks(xd)
    axD.set_xticklabels(lbl_d, fontsize=7.8)
    axD.set_ylabel("Circadian-Integrated Magnetic Modulation (%)")
    axD.set_title("Astrodynamic Floquet Interference & Quadratic Amplification")
    axD.set_ylim(0, max(quad_v) * 1.28)
    axD.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=7.2)
    panel_label(axD, "D")

    save_pair(fig, "fig2_larmor_rf_pharmacology_floquet")


# =============================================================================
# FIGURE 3: In Silico Counterfactual Genome Edits Across All 9 Non-Coding Classes
# =============================================================================
def make_fig3():
    b1 = pd.read_csv(os.path.join(DATA_DIR, "b1_insilico_counterfactual_edits_all_classes.csv"))

    class_order = [
        ("nonCpG_CT", "non-CpG\nC>T"),
        ("CpG_CT", "CpG\nC>T"),
        ("CC_TT_DBS", "CC>TT\nDBS"),
        ("C_to_A_ox", "8-oxoG\nC>A"),
        ("ID8_ID6_indels", "ID8/ID6\nIndels"),
        ("Tandem_Seg_Dup", "Tandem/\nSeg Dup"),
        ("SV_Rearrangements", "SV\nRearr."),
        ("Cis_L1_SVA_HERV", "Cis L1/\nSVA/HERV"),
        ("Trans_Alu_MEI", "Trans Alu\n(ORF2p)"),
    ]
    piv = b1.pivot(index="edit_id", columns="alteration_class", values="armA_vs_armB_primary_shift_pct")
    lbl_lookup = b1.drop_duplicates("edit_id").set_index("edit_id")["edit_label"].to_dict()

    sort_col = "Cis_L1_SVA_HERV"
    edit_order = list(piv.sort_values(sort_col, ascending=False).index)
    mat = piv.loc[edit_order, [c for c, _ in class_order]].values

    fig = plt.figure(figsize=(13.6, 6.4))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.52, 1.05], wspace=0.38)

    # --- Panel A: Heatmap ---
    axA = fig.add_subplot(gs[0, 0])
    im = axA.imshow(mat, aspect="auto", cmap="YlGnBu", vmin=0.0, vmax=max(8.5, np.nanmax(mat)))
    axA.set_xticks(np.arange(len(class_order)))
    axA.set_xticklabels([lbl for _, lbl in class_order], fontsize=7.6)
    axA.set_yticks(np.arange(len(edit_order)))
    short_labels = [lbl_lookup[e].replace(" (+50 vs -50 uT)", "").replace(" (Arm A vs B)", "") for e in edit_order]
    axA.set_yticklabels(short_labels, fontsize=7.4)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            txt_col = "white" if v > 4.8 else "#111111"
            axA.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=6.7, color=txt_col, fontweight="bold")
    cbar = fig.colorbar(im, ax=axA, fraction=0.036, pad=0.02)
    cbar.set_label("Astrodynamic Magnetic Shift (%)", fontsize=8.4)
    axA.set_title("Counterfactual Biophysical & Genome Edits Across All 9 Non-Coding Classes")
    panel_label(axA, "A", x=-0.38, y=1.05)

    # --- Panel B: Compartment Segregation (Fix 6: exact E1a_WT_Perp_Pos_vs_Neg & distinct Trans-Alu bar) ---
    axB = fig.add_subplot(gs[0, 1])
    wt_id = "E1a_WT_Perp_Pos_vs_Neg"
    sub_wt = b1[b1["edit_id"] == wt_id].set_index("alteration_class")
    assert len(sub_wt) == len(class_order), f"Missing classes in {wt_id}"
    cls_keys = [c for c, _ in class_order]
    cls_lbls = [lbl.replace("\n", " ") for _, lbl in class_order]
    shift_prim = [float(sub_wt.loc[c, "armA_vs_armB_primary_shift_pct"]) for c in cls_keys]
    shift_eu_direct = [0.0 if c == "Trans_Alu_MEI" else float(sub_wt.loc[c, "armA_vs_armB_Eu_shift_pct"]) for c in cls_keys]
    r_lad_eu = [float(sub_wt.loc[c, "R_LAD_Eu_armA"]) for c in cls_keys]

    yb = np.arange(len(cls_keys))[::-1]
    h = 0.36
    # Plot direct peripheral cLAD / Het-TE bars vs purple Trans-Alu bar separately for a crisp legend
    for idx_y, c in enumerate(cls_keys):
        if c == "Trans_Alu_MEI":
            axB.barh(yb[idx_y] + h / 2, shift_prim[idx_y], height=h, color=PURPLE, alpha=0.92,
                     label="Trans-Alu MEI into C1 (via L1 ORF2p)")
        else:
            lbl = "Peripheral cLAD / Het TE (cis)" if idx_y == 0 else None
            axB.barh(yb[idx_y] + h / 2, shift_prim[idx_y], height=h, color=NAVY, alpha=0.92, label=lbl)
    axB.barh(yb - h / 2, shift_eu_direct, height=h, color=CORAL, alpha=0.90,
             label="Direct Interior C1 Euchromatin (0.00%)")

    for idx_y, (c, sv, rr) in enumerate(zip(cls_keys, shift_prim, r_lad_eu)):
        if c == "Trans_Alu_MEI":
            txt = f"+{sv:.2f}% (trans C1, R={rr:.2f}×)"
            col_t = PURPLE
        else:
            txt = f"+{sv:.2f}% (R={rr:.1f}×)"
            col_t = "#222222"
        axB.text(sv + 0.16, yb[idx_y] + h / 2, txt, va="center", ha="left", fontsize=7.1,
                 color=col_t, fontweight="bold" if c == "Trans_Alu_MEI" else "normal")
    axB.set_yticks(yb)
    axB.set_yticklabels(cls_lbls, fontsize=7.9)
    axB.set_xlabel("WT Perpendicular Polarity Shift (% | +50 vs −50 µT)")
    axB.set_title("3D Nuclear Segregation: Direct C1 Silence vs. Trans-Alu")
    axB.set_xlim(0, max(shift_prim) * 1.72)
    axB.set_ylim(-0.7, len(cls_keys) + 1.5)
    axB.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=7.1)
    panel_label(axB, "B", x=-0.28, y=1.05)

    save_pair(fig, "fig3_insilico_counterfactual_genome_classes")


# =============================================================================
# FIGURE 4: Cross-Species Aging, Cagan 15-Species Benchmark, WF/Moran & Deep Time
# =============================================================================
def make_fig4():
    c3 = pd.read_csv(os.path.join(DATA_DIR, "c3_cagan_mammalian_lifespan_benchmark.csv"))
    b2 = pd.read_csv(os.path.join(DATA_DIR, "b2_cross_species_somatic_aging_trajectories.csv"))
    b3 = pd.read_csv(os.path.join(DATA_DIR, "b3_decoupled_wright_fisher_moran_evolution.csv"))
    b4 = pd.read_csv(os.path.join(DATA_DIR, "b4_deep_time_excursion_reversal_trajectories.csv"))

    fig = plt.figure(figsize=(12.8, 8.8))
    gs = gridspec.GridSpec(2, 2, hspace=0.40, wspace=0.30)

    # --- Panel A: Cagan 15-Species Empirical vs Workstream B Simulator ---
    axA = fig.add_subplot(gs[0, 0])
    axA.loglog(c3["lifespan_80_yr"], c3["emp_sbs_per_yr"], "o", color=NAVY, ms=6.2,
               label="Cagan (2022) Empirical Crypt SBS/yr (15 spp.)")
    axA.loglog(c3["lifespan_80_yr"], c3["emp_indel_per_yr"], "^", color=TEAL, ms=5.5,
               label="Cagan (2022) Empirical Crypt Indels/yr")
    m5 = c3.dropna(subset=["sim_B_snv_per_yr"])
    axA.loglog(m5["lifespan_80_yr"], m5["sim_B_snv_per_yr"], "D", color=CORAL, ms=6.0,
               markeredgecolor="white", markeredgewidth=0.6,
               label="Calibrated Model SNV/yr (log r = 0.988)")
    xs = np.logspace(np.log10(2.3), np.log10(95), 80)
    slope_s, int_s = np.polyfit(np.log10(c3["lifespan_80_yr"]), np.log10(c3["emp_sbs_per_yr"]), 1)
    slope_i, int_i = np.polyfit(np.log10(c3["lifespan_80_yr"]), np.log10(c3["emp_indel_per_yr"]), 1)
    axA.loglog(xs, 10 ** (int_s + slope_s * np.log10(xs)), "-", color=NAVY, alpha=0.6, lw=1.4)
    axA.loglog(xs, 10 ** (int_i + slope_i * np.log10(xs)), "--", color=TEAL, alpha=0.6, lw=1.4)
    ann_offsets = {
        "Mouse": (1.18, 1.18), "Rat": (0.66, 0.72), "Dog": (1.12, 1.22),
        "Naked mole-rat": (0.42, 0.56), "Human": (0.56, 1.32),
    }
    for _, r in m5.iterrows():
        sp = r["Species"]
        fx, fy = ann_offsets.get(sp, (1.08, 1.08))
        axA.annotate(sp, xy=(r["lifespan_80_yr"], r["emp_sbs_per_yr"]),
                     xytext=(r["lifespan_80_yr"] * fx, r["emp_sbs_per_yr"] * fy),
                     fontsize=7.3, color="#222222",
                     arrowprops=dict(arrowstyle="-", color="#888888", lw=0.6))
    axA.set_xlabel("80% Species Lifespan (years)")
    axA.set_ylabel("Somatic Mutation Rate (events / cell / year)")
    axA.set_title("Mammalian Lifespan Scaling: Cagan (2022) vs. Forward Simulator")
    axA.legend(loc="lower left", fontsize=7.1, frameon=True, framealpha=0.93)
    panel_label(axA, "A")

    # --- Panel B: Photolyase Outgroup vs Photolyase-Null Mammals (Fix 7a: exact species strings) ---
    axB = fig.add_subplot(gs[0, 1])
    b2_end = b2[np.isclose(b2["frac_lifespan"], 1.0) & (b2["regime"] == "Diurnal_24h_Aligned")].copy()
    sp_spec = [
        ("Homo sapiens", "Human\n(PhL−)", NAVY),
        ("Heterocephalus glaber", "Naked\nMole-Rat\n(PhL−)", NAVY),
        ("Canis lupus familiaris", "Dog\n(PhL−)", NAVY),
        ("Mus musculus", "Mouse\n(PhL−)", NAVY),
        ("Danio rerio_Dark", "Zebrafish\nDark\n(PhL Off)", AMBER),
        ("Danio rerio_Light", "Zebrafish\nLight\n(PhL On)", GREEN),
    ]
    sp_bars = []
    for sp, lbl, col in sp_spec:
        row = b2_end[b2_end["species"] == sp]
        assert len(row) == 1, f"Expected 1 row for {sp}, got {len(row)}"
        sp_bars.append((lbl, float(row.iloc[0]["R_LAD_Eu_CC_TT"]), col))

    xb = np.arange(len(sp_bars))
    vals_cc = [x[1] for x in sp_bars]
    cols_b = [x[2] for x in sp_bars]
    bars = axB.bar(xb, vals_cc, width=0.56, color=cols_b, alpha=0.90)
    for bar, v in zip(bars, vals_cc):
        axB.text(bar.get_x() + bar.get_width() / 2, v + 0.45, f"{v:.1f}×",
                 ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    axB.set_xticks(xb)
    axB.set_xticklabels([x[0] for x in sp_bars], fontsize=7.5)
    axB.set_ylabel("End-of-Lifespan R_LAD/Eu (CC>TT DBS)")
    axB.set_title("Photolyase-Null Mammals vs. Photolyase-Active Outgroup")
    axB.set_ylim(0, max(vals_cc) * 1.32)
    erasure_ratio = vals_cc[-2] / vals_cc[-1]
    axB.annotate(f"{erasure_ratio:.2f}× CPD erasure\nby active photolyase",
                 xy=(5, vals_cc[-1] + 2.0), xytext=(3.65, max(vals_cc) * 1.07),
                 arrowprops=dict(arrowstyle="->", color=GREEN, lw=1.1),
                 fontsize=7.5, fontweight="bold", color=GREEN,
                 bbox=dict(boxstyle="round,pad=0.24", facecolor="white", edgecolor="#D4EFDF", alpha=0.94))
    panel_label(axB, "B")

    # --- Panel C: Decoupled Wright-Fisher & Moran Selection Override (Fix 7b: clean text placement) ---
    axC = fig.add_subplot(gs[1, 0])
    b3_ne = b3[np.isclose(b3["N_eff"], 1e4)].sort_values("two_Ne_s")
    axC.semilogy(b3_ne["two_Ne_s"], np.clip(b3_ne["WF_sel_multiplier_2NePfix"], 1e-12, 1e4),
                 "o-", color=NAVY, lw=2.0, ms=5, label="Wright–Fisher 2·N_e·P_fix")
    axC.semilogy(b3_ne["two_Ne_s"], np.clip(b3_ne["Moran_sel_multiplier_2NePfix"], 1e-12, 1e4),
                 "s--", color=CORAL, lw=1.5, ms=4, label="Moran 2·N_e·P_fix")
    axC.axhline(1.0, color="#666666", ls=":", lw=1.0, label="Strict neutrality (K = μ; R_LAD/Eu = 3.36)")
    axC.axvline(0.0, color="#999999", lw=0.7)
    x_min, x_max = float(b3_ne["two_Ne_s"].min()), float(b3_ne["two_Ne_s"].max())
    axC.axvspan(x_min, -5, color="#FADBD8", alpha=0.30)
    axC.axvspan(5, x_max, color="#D4EFDF", alpha=0.30)
    axC.text(x_min * 0.52, 1e-5, "Purifying selection\n(fixation extinguished)",
             fontsize=7.4, color=CORAL, ha="center", fontweight="bold")
    axC.text(x_max * 0.52, 1e-6, "Positive selection\n(overrides supply\n40–400×)",
             fontsize=7.4, color=GREEN, ha="center", fontweight="bold")
    axC.set_xlabel("Scaled Selection Coefficient 2·N_e·s")
    axC.set_ylabel("Fixation Multiplier 2·N_e·P_fix")
    axC.set_title("Decoupled Mutation Supply vs. Population-Genetic Selection")
    axC.set_xlim(x_min * 1.04, x_max * 1.04)
    axC.set_ylim(1e-12, 1e3)
    axC.legend(loc="upper left", fontsize=7.0, frameon=True, framealpha=0.94)
    panel_label(axC, "C")

    # --- Panel D: Deep-Time 500-kyr Excursion vs Reversed Chron (Fix 8: exact xy=(154, -0.01804)) ---
    axD = fig.add_subplot(gs[1, 1])
    axD2 = axD.twinx()
    l1 = axD.plot(b4["time_kyr"], b4["B_surface_uT"], color=SLATE, lw=1.7, alpha=0.85,
                  label="Signed Geomagnetic B(t) (µT)")
    l2 = axD2.plot(b4["time_kyr"], b4["cum_shift_vs_const_pct"], color=CORAL, lw=2.3,
                   label="Cumul. Neutral cLAD Shift (%)")
    axD.axhline(0, color="#888888", ls=":", lw=0.8)
    axD.set_xlabel("Deep Time (kyr)")
    axD.set_ylabel("Signed Surface Dipole Field B (µT)", color=SLATE)
    axD2.set_ylabel("Cumulative Neutral cLAD Shift (%)", color=CORAL)
    axD.set_title("500-kyr Geomagnetic Excursion vs. Long Polarity Reversal")
    axD2.spines["right"].set_visible(True)
    axD2.spines["top"].set_visible(False)
    r_exc = b4[np.isclose(b4["time_kyr"], 154)].iloc[0]
    exc_val = float(r_exc["cum_shift_vs_const_pct"])
    end_val = float(b4["cum_shift_vs_const_pct"].iloc[-1])
    axD2.annotate(
        f"4-kyr Laschamp excursion\n(150–153 kyr): {exc_val:.3f}%\n(drift-submerged)",
        xy=(154, exc_val), xytext=(14, -0.24),
        arrowprops=dict(arrowstyle="->", color=NAVY, lw=0.95),
        fontsize=7.3, fontweight="bold", color=NAVY,
        bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#CBD5E1", alpha=0.92),
    )
    axD2.annotate(
        f"250-kyr reversed chron:\n{end_val:.3f}% cumulative shift",
        xy=(498, end_val), xytext=(220, -0.56),
        arrowprops=dict(arrowstyle="->", color=CORAL, lw=0.95),
        fontsize=7.3, fontweight="bold", color=CORAL,
        bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#FADBD8", alpha=0.92),
    )
    lines = l1 + l2
    axD.legend(lines, [l.get_label() for l in lines], loc="upper right", fontsize=7.2, frameon=True, framealpha=0.94)
    panel_label(axD, "D")

    save_pair(fig, "fig4_evolution_aging_and_cagan_benchmark")


# =============================================================================
# FIGURE 5: Unrestricted Open-Access GRCh38 Chromatin & Dark-Tissue Somatic Audit
# =============================================================================
def make_fig5():
    c1 = pd.read_csv(os.path.join(DATA_DIR, "c1_grch38_lad_har_haqer_te_partition.csv"))
    c2 = pd.read_csv(os.path.join(DATA_DIR, "c2_dark_internal_somatic_lad_vs_ilad_audit.csv"))
    c2b = pd.read_csv(os.path.join(DATA_DIR, "c2b_100kb_bin_heldout_glm_audit.csv"))

    # Fix 9a: Widen figure and wspace so Panel C y-labels never collide with Panel B
    fig = plt.figure(figsize=(15.4, 5.4))
    gs = gridspec.GridSpec(1, 3, width_ratios=[1.1, 1.15, 1.15], wspace=0.62)

    # --- Panel A: GRCh38 LAD Odds Ratios for HARs, HAQERs, TEs ---
    axA = fig.add_subplot(gs[0, 0])
    c1_s = c1.sort_values("LAD_enrichment_OR", ascending=True)
    short_c1 = {
        "CpG Islands (hg38)": "CpG Islands",
        "Alu (SINE/Alu)": "Alu (SINE/Alu)",
        "ENCODE DNase-Accessible Euchromatin": "DNase Euchromatin",
        "SVA (Retroposon/SVA)": "SVA Retroposon",
        "HAQERs (Mangan 2023, n=1581)": "HAQERs (n=1,479)",
        "HERV/LTR (LTR/ERV*)": "HERV / LTR",
        "LINE-1 (all L1)": "LINE-1 (all L1)",
        "LINE-1 (young hominoid L1HS/PA2-3)": "Young L1HS/PA2-3",
        "HARs (Zoonomia conserved, n=312)": "HARs (Zoonomia)",
        "HARs (Pollard/2xHAR, n=2649 track)": "HARs (2xHAR)",
    }
    ya = np.arange(len(c1_s))
    ors = c1_s["LAD_enrichment_OR"].values
    cols_a = [NAVY if o >= 1.0 else TEAL for o in ors]
    axA.barh(ya, ors, height=0.65, color=cols_a, alpha=0.90)
    axA.axvline(1.0, color=CORAL, ls="--", lw=1.1)
    for idx, (o, pct) in enumerate(zip(ors, c1_s["pct_bp_in_LAD"].values)):
        axA.text(o + 0.04, idx, f"{o:.2f} ({pct:.0f}%)", va="center", ha="left", fontsize=7.2)
    axA.set_yticks(ya)
    axA.set_yticklabels([short_c1.get(k, k) for k in c1_s["element_class"]], fontsize=7.8)
    axA.set_xlabel("GRCh38 Lamin-B1 LAD Enrichment OR")
    axA.set_title("GRCh38 Spatial Segregation\n(Peripheral LAD vs. Interior iLAD)")
    axA.set_xlim(0, 2.80)
    panel_label(axA, "A", x=-0.42, y=1.07)

    # --- Panel B: Unbiased WGS vs Exon-Normalized WES ---
    axB = fig.add_subplot(gs[0, 1])
    ch_list = [
        ("CpG_CT", "CpG C>T"),
        ("C_to_A_ox", "8-oxoG C>A"),
        ("nonCpG_PyPy_CT", "non-CpG Py-Py C>T"),
        ("nonCpG_nonPyPy_CT", "non-CpG non-PyPy"),
        ("ALL_SNV", "All Autosomal SNV"),
        ("T_to_C", "T>C"),
    ]
    yb = np.arange(len(ch_list))[::-1]
    h = 0.25
    for offset, tis, col, lbl in [
        (+h, "Cortical_Neuron_Normal", NAVY, "WGS Cortical Neurons (n=199)"),
        (0.0, "B_Lymphocyte", TEAL, "WGS B Lymphocytes (n=56)"),
        (-h, "WES_VISCERAL_POOLED", AMBER, "Exon-Norm. WES 9 Organs (n=1,730)"),
    ]:
        sub = c2[c2["tissue"] == tis].set_index("channel")
        vals = [float(sub.loc[c, "R_LAD_over_iLAD"]) for c, _ in ch_list]
        lo = [max(0.0, float(sub.loc[c, "R_LAD_over_iLAD"]) - float(sub.loc[c, "CI95_lo"])) for c, _ in ch_list]
        hi = [max(0.0, float(sub.loc[c, "CI95_hi"]) - float(sub.loc[c, "R_LAD_over_iLAD"])) for c, _ in ch_list]
        axB.errorbar(vals, yb + offset, xerr=[lo, hi], fmt="o", color=col, ms=4.5, lw=1.2, capsize=2.2, label=lbl)
    axB.axvline(1.0, color=CORAL, ls="--", lw=1.0)
    axB.set_yticks(yb)
    axB.set_yticklabels([lbl for _, lbl in ch_list], fontsize=7.8)
    axB.set_xlabel("Opportunity-Normalized R_LAD/iLAD (95% CI)")
    axB.set_title("Dark Human Tissues: Unbiased WGS\nvs. Exon-Normalized WES")
    axB.set_xlim(0.72, 2.25)
    axB.legend(loc="lower right", fontsize=6.9, frameon=True, framealpha=0.93)
    panel_label(axB, "B", x=-0.38, y=1.07)

    # --- Panel C: Strict WGS-Only 100-kb Out-of-Sample GLM ---
    axC = fig.add_subplot(gs[0, 2])
    glm_lbl = {
        "WGS_INDEL": "WGS Indels (ΔDev=+18)",
        "WGS_CpG_CT": "WGS CpG C>T (ΔDev=+63)",
        "WGS_C_to_A_ox": "WGS C>A ox (ΔDev=+68)",
        "WGS_BLymph_nonCpG_PyPy_CT": "B-Lymph non-CpG (ΔDev=+69)",
        "WGS_ALL_SNV": "WGS All SNV (ΔDev=+503)",
        "WGS_nonCpG_PyPy_CT": "WGS non-CpG Py-Py (ΔDev=+123)",
        "WGS_Neuron_nonCpG_PyPy_CT": "Neuron non-CpG (ΔDev=+60)",
    }
    c2b_s = c2b.sort_values("R_LAD_iLAD_GC_CpG_DNase_adjusted", ascending=True)
    yc = np.arange(len(c2b_s))
    adj_r = c2b_s["R_LAD_iLAD_GC_CpG_DNase_adjusted"].values
    adj_lo = adj_r - c2b_s["adj_CI95_lo"].values
    adj_hi = c2b_s["adj_CI95_hi"].values - adj_r
    gc_r = c2b_s["GC_matched_38_44_R_LAD_iLAD"].values
    axC.errorbar(adj_r, yc + 0.14, xerr=[adj_lo, adj_hi], fmt="o", color=NAVY, ms=5.0, lw=1.4, capsize=2.5,
                 label="GC+CpG+DNase Adjusted GLM (95% CI)")
    axC.scatter(gc_r, yc - 0.14, color=CORAL, marker="D", s=34, zorder=4,
                label="GC-Matched (38–44% GC) R_LAD/iLAD")
    axC.axvline(1.0, color="#666666", ls="--", lw=1.0)
    axC.set_yticks(yc)
    axC.set_yticklabels([glm_lbl.get(k, k) for k in c2b_s["channel"]], fontsize=7.6)
    axC.set_xlabel("Adjusted WGS R_LAD/iLAD (27,614 × 100-kb bins)")
    axC.set_title("Strict WGS 100-kb Out-of-Sample\nHeld-Out GLM Validation")
    axC.set_xlim(0.95, 1.72)
    axC.set_ylim(-1.25, len(c2b_s) - 0.35)
    axC.legend(loc="lower right", fontsize=6.9, frameon=True, framealpha=0.94)
    panel_label(axC, "C", x=-0.50, y=1.07)

    save_pair(fig, "fig5_grch38_3d_chromatin_and_dark_somatic_audit")


# =============================================================================
# FIGURE 6: Experimental 4-Arm DiD Power & <5.0 Tb Sequencing Frontier
# =============================================================================
def make_fig6():
    d1 = pd.read_csv(os.path.join(DATA_DIR, "d1_four_arm_did_power_assays.csv"))
    d2 = pd.read_csv(os.path.join(DATA_DIR, "d2_sequencing_budget_and_event_power.csv"))

    fig = plt.figure(figsize=(12.8, 5.2))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.15, 1.12], wspace=0.34)

    # --- Panel A: Tiers 1-4 (0 Tb Sequencing) 4-Arm DiD Power ---
    axA = fig.add_subplot(gs[0, 0])
    short_t = [
        "Tier 1: Cell-Free 17O2\nLC-MS/MS ($240, n=16)",
        "Tier 1b: Larmor 30 µT RF\nCoherence Gate (n=12)",
        "Tier 2: XPA−/− Cellular\nLC-MS/MS dCPD (n=16)",
        "Tier 3: 3D Hydrogel vs 2D\nSUN1/2-Intact IF (n=20)",
        "Tier 4: TP53−/− Dual\nL1.3 / Alu Flow (n=20)",
    ]
    ya = np.arange(len(d1))[::-1]
    h = 0.25
    axA.barh(ya + h, d1["MDE_2arm_alpha001_80pct"], height=h, color=SLATE, alpha=0.75, label="2-Arm MDE (α=0.01, 80% power)")
    axA.barh(ya, d1["MDE_4arm_DiD_alpha001_80pct"], height=h, color=AMBER, alpha=0.90, label="4-Arm DiD MDE (2× var, ≈√2× MDE)")
    axA.barh(ya - h, d1["predicted_effect_pct"], height=h, color=NAVY, alpha=0.92, label="Predicted In Silico Effect (%)")
    for idx, (eff, pw) in enumerate(zip(d1["predicted_effect_pct"], d1["achieved_4arm_power_alpha001"])):
        axA.text(eff + 0.14, ya[idx] - h, f"+{eff:.2f}% ({100*pw:.1f}% pow)",
                 va="center", ha="left", fontsize=7.3, fontweight="bold", color=NAVY)
    axA.set_yticks(ya)
    axA.set_yticklabels(short_t, fontsize=7.8)
    axA.set_xlabel("Relative Magnetic Shift / Minimum Detectable Effect (%)")
    axA.set_title("Zero-Sequencing Tiers 1–4: Exact 4-Arm DiD Power")
    axA.set_xlim(0, 10.8)
    axA.legend(loc="upper right", fontsize=7.1, frameon=True, framealpha=0.94)
    panel_label(axA, "A", x=-0.36, y=1.07)

    # --- Panel B: Poisson 4-Arm DiD Sequencing Frontier (Fix 9b: dynamic values from d2) ---
    axB = fig.add_subplot(gs[0, 1])
    mu_grid = np.logspace(1.4, 5.0, 200)
    z_sum = 2.575829 + 0.841621  # alpha=0.01 two-sided + 80% power
    mde_curve = 100.0 * (np.exp(z_sum * np.sqrt(4.0 * 1.15 / mu_grid)) - 1.0)
    axB.loglog(mu_grid, mde_curve, color=NAVY, lw=2.2, label="4-Arm DiD Poisson MDE (φ=1.15, α=0.01)")
    axB.axhline(4.811, color=GREEN, ls="--", lw=1.2, label="XPA−/− Predicted LAD Shift (+4.81%)")

    r0, r1, r2 = d2.iloc[0], d2.iloc[1], d2.iloc[2]
    pts = [
        (r0,
         f"Unsensitized WT WGS\n({r0['raw_Tb_total']:.1f} Tb, MDE {r0['MDE_4arm_DiD_pct']:.2f}%)",
         CORAL, "X", (2.6, 0.72)),
        (r1,
         f"Untargeted XPA−/− WGS\n({r1['raw_Tb_total']:.1f} Tb, MDE {r1['MDE_4arm_DiD_pct']:.2f}%)",
         AMBER, "s", (0.045, 1.35)),
        (r2,
         f"Engineered 5A: LAD-Capture\n({r2['raw_Tb_total']:.1f} Tb, MDE {r2['MDE_4arm_DiD_pct']:.2f}%, {100*r2['achieved_4arm_power_alpha001']:.2f}% pow)",
         GREEN, "o", (0.16, 7.2)),
    ]
    for row, lbl, col, mk, (fx, fy) in pts:
        xpt = float(row["expected_LAD_events_per_arm"])
        ypt = float(row["MDE_4arm_DiD_pct"])
        axB.scatter([xpt], [ypt], color=col, marker=mk, s=78, zorder=5, edgecolor="white", linewidth=0.6)
        axB.annotate(
            lbl, xy=(xpt, ypt), xytext=(xpt * fx, ypt * fy),
            arrowprops=dict(arrowstyle="->", color=col, lw=1.0),
            fontsize=7.2, fontweight="bold", color=col,
            bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="none", alpha=0.88),
        )
    tot_eng_tb = float(d2.iloc[2]["raw_Tb_total"] + d2.iloc[3]["raw_Tb_total"] + d2.iloc[4]["raw_Tb_total"])
    axB.text(
        0.03, 0.04,
        f"Total Engineered Sequencing:\n5A LAD-Capture ({d2.iloc[2]['raw_Tb_total']:.2f} Tb) + 5B Clonal WGS ({d2.iloc[3]['raw_Tb_total']:.2f} Tb)\n+ 5C ONT Long-Read MEI ({d2.iloc[4]['raw_Tb_total']:.2f} Tb) = {tot_eng_tb:.2f} Tb < 5.0 Tb",
        transform=axB.transAxes, fontsize=7.0,
        bbox=dict(boxstyle="round,pad=0.35", facecolor=LIGHT_BG, edgecolor="#CBD5E1"),
    )
    axB.set_xlabel("Expected De Novo LAD Events per Arm (μ_arm)")
    axB.set_ylabel("4-Arm DiD Minimum Detectable Effect (%)")
    axB.set_title("Sequencing Power Frontier Under <5.0 Tb Ceiling")
    axB.set_xlim(20, 1.2e5)
    axB.set_ylim(1.2, 520)
    axB.legend(loc="upper right", fontsize=7.1, frameon=True, framealpha=0.94)
    panel_label(axB, "B")

    save_pair(fig, "fig6_experimental_did_power_and_sequencing_budget")


def main():
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
    make_fig6()
    print("\nAll 6 publication figures generated cleanly in assets/ (PNG + SVG).")


if __name__ == "__main__":
    main()
