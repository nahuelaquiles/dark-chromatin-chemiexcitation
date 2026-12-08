# Supplementary Information and Extended Methods

**Title:** Spin-Sorted Dark Chromatin Chemiexcitation Couples Astrodynamic Time Flow to Non-Coding Genomic Variation in Living Mammals  
**Author:** Nahuel Aquiles Garcia (Independent Researcher)  
**Public Code, Data, and Wet-Lab SOP Repository:** [https://github.com/nahuelaquiles/dark-chromatin-chemiexcitation](https://github.com/nahuelaquiles/dark-chromatin-chemiexcitation)

---

## S1. Extended Mathematical Derivations and Numerical Verification

- **12-D Hilbert Space & F-Pair Initialization (`scripts/01_quantum_indole_ciss_gksl_solver.py`, seed `20260401`):** Tensor-product space $\mathcal{H}_{S_1}(2) \otimes \mathcal{H}_{S_2}(2) \otimes \mathcal{H}_{I}(3) = 12$ ($^{14}\mathrm{N}_5$ spin $I=1$ on $\mathrm{FADH}^\bullet$, $\mathbf{g}_2 = [2.035, 2.008, 2.002]$ on $\mathrm{Trp(C3)\text{-}OO}^\bullet$), initialized strictly to $\hat{\rho}_0 = \mathbb{I}_{12}/12$ (zero uphill reverse-ET fallback).
- **144-D Liouvillian Inversion & Trace Conservation:** $\mathcal{L}\operatorname{vec}(\bar{\rho}) = -\operatorname{vec}(\hat{\rho}_0)$ satisfies $\Phi_{\mathrm{esc}} + \Phi_{\mathrm{rec}} = 1$ with $\max |\mathrm{Tr}\,\bar{\rho}_{\mathrm{tot}} - 1| = 1.332 \times 10^{-14}$.
- **3D Spherical Quadrature Cancellation:** $16 \times 8$ Gauss–Legendre $\times$ uniform azimuth (128-node) quadrature confirms exact odd-parity cancellation ($\mathrm{error} = 0.00$) in unoriented 3D ensembles.
- **Lipari–Szabo & Anderson–Kubo–Freed Slow-Tumbling Relaxation:** Full spectral density $J_{\mathrm{LS}}(\omega)$ plus Kubo–Freed transverse dephasing $R_{2,\mathrm{KF}}(\Delta\omega, \tau_c, w; c) = w c \Delta\omega^2 \tau_c / [1 + (c \Delta\omega \tau_c)^2]$ across $g$-anisotropy, hyperfine, and dipolar channels.
- **Coupled 288-D 3-Site Bridge-Hopping Liouvillian:** Block matrix pairing distal ($2.5\text{--}3.2\,\mathrm{nm}$) and proximal ($1.25\,\mathrm{nm}$) 144-D blocks across $\tau_{\mathrm{hop}} \in [0.001, 100]\,\mathrm{ns}$ ($k_{\mathrm{fwd}} = 15.0, k_{b,\mathrm{prox}} = 50.0, k_{\mathrm{esc}} = 0.5\,\mu\mathrm{s}^{-1}$).
- **Exact 4-Arm DiD Variance & Overdispersed Poisson Power:** $\mathrm{Var}(\widehat{\Delta}_{\mathrm{DiD}}) = 4\sigma^2/n = 2\,\mathrm{Var}(\widehat{\Delta}_{\mathrm{2arm}})$ ($\sqrt{2} = 1.4142\times$ asymptotic MDE ratio; finite-$df$ $1.362\text{--}1.385\times$ at $\alpha = 0.01$); Tier 5 overdispersed Poisson ($\phi = 1.15$) yields $3.20 + 1.10 + 0.50 = 4.80\,\mathrm{Tb} < 5.0\,\mathrm{Tb}$.

## S2. Complete Parameter and Constant Reference Tables (Tables S1–S4)

See `Supplementary_Information.pdf` for fully typeset Tables S1–S4 detailing all Workstream A constants/ODE rates, Workstream B 4-compartment nuclear architecture parameters and baseline rates, Workstream B 6-species metabolic-allometry calibration parameters, and Workstream D assay/sequencing design assumptions.

## S3. Extended Numerical Results Tables (Tables S5–S8)

- **Table S5 (`data/a3_slow_tumbling_t2_lipari_szabo_map.csv`):** Complete Lipari–Szabo slow-tumbling $T_2$ valley ($0.144\text{--}0.170\,\mu\mathrm{s}$ at $\tau_{\mathrm{rot}} = 0.562\,\mu\mathrm{s}$; contrast minimum $3.01\%\text{--}3.48\%$ at $0.100\,\mu\mathrm{s}$) and rigid chromatin recovery ($5.13\%\text{--}6.01\%$ at $\tau_{\mathrm{rot}} = 10\text{--}100\,\mu\mathrm{s}$) across all six $S^2 \in [0.15, 0.95]$ levels.
- **Table S6 (`data/b1_insilico_counterfactual_edits_all_classes.csv`):** Full 15-edit $\times$ 9-class counterfactual shift matrix confirming $0.000\%$ direct C1 euchromatin shift across every edit.
- **Table S7 (`data/c3_cagan_mammalian_lifespan_benchmark.csv`):** Full 15-species mammalian colonic-crypt empirical benchmark ($n = 204$ crypts; Cagan et al. 2022 *Nature*) alongside Workstream B calibrated trajectories.
- **Table S8 (`data/b3_decoupled_wright_fisher_moran_evolution.csv` & `data/b4_deep_time_excursion_reversal_trajectories.csv`):** Decoupled Wright–Fisher and Moran fixation propagators ($N_{\mathrm{eff}} \in \{10^3, 10^4, 10^5, 10^6\}$) plus 500-kyr Laschamp excursion ($-0.0180\%$ peak at $154\,\mathrm{kyr}$, $-0.0112\%$ at $249\,\mathrm{kyr}$) and 250-kyr reversed polarity chron ($-0.6016\%$ at $500\,\mathrm{kyr}$).

## S4. Reproducibility Protocol

```bash
git clone https://github.com/nahuelaquiles/dark-chromatin-chemiexcitation.git
cd dark-chromatin-chemiexcitation
pip install -r requirements.txt
python3 reproduce_all.py
```

Reproduces all Workstream A, B, D, and E CSVs, JSON summaries, and all 6 publication PNG+SVG figure pairs deterministically bit-for-bit in $<2\,\mathrm{min}$.

## S5. Summary of the Turnkey Tier 1 Cell-Free $^{17}\mathrm{O}_2$ Wet-Lab SOP

Full 9-page turnkey benchtop protocol with commercial vendor catalog numbers, URLs, gas-manifold instructions (\$240 $^{17}\mathrm{O}_2$ budget), Merritt/Helmholtz coil specifications, LC-MS/MS MRM transitions, blinding workflow, and C1/C2 statistical pass/falsification gates is provided in `Tier1_CellFree_17O2_Chemiexcitation_SOP.pdf`.
