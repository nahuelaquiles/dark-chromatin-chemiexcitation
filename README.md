# Spin-Sorted Dark Chromatin Chemiexcitation Couples Astrodynamic Time Flow to Non-Coding Genomic Variation in Living Mammals

**Author:** Nahuel Aquiles Garcia (Independent Researcher)  
**Framework:** Solo-author biophysical, computational, empirical, and experimental-design upgrade of *PLoS ONE* (2026), DOI: [`10.1371/journal.pone.0344520`](https://doi.org/10.1371/journal.pone.0344520).

---

## Plain-Language Summary

Every living mammalian cell sits inside Earth's weak geomagnetic field ($\approx 50\,\mu\mathrm{T}$) while its internal circadian clock cycles redox chemistry and DNA repair on a 24-hour schedule. Standard biophysics correctly notes that weak geomagnetic fields carry far too little thermal energy to directly bend or mutate DNA. This repository provides the complete open-source physics solvers, genome-evolution simulations, open-access mammalian chromatin analyses, statistical power audits, publication figures, and turnkey laboratory Standard Operating Procedure (SOP) testing a non-thermal alternative: **open-quantum spin sorting inside dark chemical reactions occurring directly at the nuclear periphery**.

Specifically, when tryptophan residues on rigid chromatin-tethering proteins at the nuclear lamina react with molecular oxygen ($^{16}\mathrm{O}_2$), they form transient chiral radical pairs whose spin alignment is modulated by Earth's magnetic field polarity ($+4.84\% \pm 0.56\%$ contrast across 256 nuclear-spin realizations). When these pairs recombine, they release UV-equivalent triplet energy in total darkness ($^3\mathrm{NFK}^*$) that transfers across sub-nanometer distances ($<0.8\,\mathrm{nm}$) into neighboring peripheral DNA, biasing non-coding mutational pathways while leaving nuclear-interior euchromatin untouched ($0.00\%$). Critically, replacing spinless $^{16}\mathrm{O}_2$ with nuclear-spin-active $^{17}\mathrm{O}_2$ scrambles spin coherence and collapses the magnetic contrast by $98.7\%$—enabling a decisive, **\$240 microliter cell-free falsification test** (`Tier1_CellFree_17O2_Chemiexcitation_SOP.pdf`).

---

## Repository Contents

| Path | Description |
| :--- | :--- |
| `dark_chromatin_chemiexcitation_manuscript.pdf` / `.tex` / `.md` | Final journal-ready manuscript (PDF, LaTeX source, Markdown) and `references.bib`. |
| `Supplementary_Information.pdf` / `.tex` / `.md` | Standalone Supplementary Information & Extended Methods (complete derivations, parameter tables, script-to-figure provenance map). |
| `Tier1_CellFree_17O2_Chemiexcitation_SOP.pdf` / `.tex` / `.md` | Turnkey 9-page wet-lab Standard Operating Procedure for the \$240 microliter $^{17}\mathrm{O}_2$ cell-free LC-MS/MS falsification assay. |
| `scripts/01_quantum_indole_ciss_gksl_solver.py` | **Workstream A** (seed `20260401`): Exact 12-D F-pair CISS–GKSL / Haberkorn Liouvillian, 256-configuration Overhauser ensemble, Lipari–Szabo slow-tumbling $T_1/T_2$ map, 288-D 3-site radical-bridge hopping solver, Dexter transfer cliff, Redfield–Floquet Larmor RF coherence gate, and 5-state circadian BMAL1:CLOCK / CRY1/2–XPA Floquet ODE. |
| `scripts/02_insilico_genome_evolution_aging_sim.py` | **Workstream B** (seed `20260402`): 4-compartment 9-class forward-in-time non-coding genome simulator (15 counterfactual edits), 5-mammal + zebrafish photolyase-outgroup somatic aging trajectories, decoupled Wright–Fisher & Moran fixation propagators, and 500-kyr excursion vs. polarity-reversal trajectories. |
| `scripts/03_open_mammalian_chromatin_audit.py` | **Workstream C1 & C3** (seed `20260403`): Exact GRCh38 Lamin-B1 LAD liftOver & spatial partition (HARs, HAQERs, CpG islands, ENCODE DNase, RepeatMasker TEs) and 15-species Cagan et al. (2022) mammalian colonic-crypt scaling audit. |
| `scripts/03b_modality_stratified_c2_update.py` | **Workstream C2** (seed `20260403`): Strict WGS vs. exon-normalized WES dark human somatic mutation audit (1,985 samples across 11 internal tissues, Zenodo 20558289) and 27,614 $\times$ 100-kb bin 5-fold chromosome-held-out Poisson GLM. |
| `scripts/04_experimental_power_and_did_audit.py` | **Workstream D**: Exact 4-arm Difference-in-Differences ($2\times$ variance, $\sqrt{2}\times$ asymptotic MDE) power calculator for zero-sequencing Tiers 1–4 and $<5.0\,\mathrm{Tb}$ (`4.80 Tb`) Tier 5 sequencing, plus *a priori* pass/falsification criteria C1–C6. |
| `scripts/05_generate_publication_figures.py` | **Workstream E**: Generates all 6 multi-panel publication figures (`assets/fig1_*.png/.svg` through `assets/fig6_*.png/.svg`) strictly from curated `data/*.csv` tables. |
| `data/` | All 20 curated CSV tables (`a1`–`a7b`, `b1`–`b4`, `c1`–`c3`, `d1`–`d3`) and 4 summary JSON provenance manifests. |
| `assets/` | All 6 publication figures in 300-DPI PNG and vector SVG formats. |
| `reproduce_all.py` | One-command deterministic reproduction runner. |

---

## Quick-Start Reproduction

### 1. Install Dependencies
```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

### 2. Reproduce All Physics, Evolution, Power Audits, and Publication Figures (~90 seconds)
```bash
python3 reproduce_all.py
```
This deterministically re-executes Workstreams A, B, D, and E using fixed random seeds (`20260401`, `20260402`), regenerating all `data/a*.csv`, `data/b*.csv`, `data/d*.csv`, summary JSONs, and `assets/fig1`–`fig6` (`.png` + `.svg`).

### 3. Optional: Re-Run Unrestricted Open-Access Mammalian Genomics Audit (Workstream C)
Workstream C uses exclusively unrestricted public datasets (UCSC Genome Browser `hg19`/`hg38` tracks, Zenodo deposit `20558289`, and Cagan et al. 2022 *Nature* open supplementary tables). Precomputed outputs (`data/c1_*.csv`–`data/c3_*.csv`) are included in this repository. To recompute from raw open files:
```bash
export OPEN_DATA_DIR=/path/to/open_data
python3 reproduce_all.py --include-open-genomics
```

---

## Script-to-Figure & Table Provenance Map

| Manuscript Element | Generating Script | Curated Data File(s) |
| :--- | :--- | :--- |
| Figure 1 & Table 2 | `01_quantum_indole_ciss_gksl_solver.py` + `05_generate_publication_figures.py` | `a1`–`a5a` CSVs |
| Figure 2 | `01_quantum_indole_ciss_gksl_solver.py` + `05_generate_publication_figures.py` | `a5b`, `a5c`, `a7`, `a7b` CSVs |
| Figure 3 & Table 3 | `02_insilico_genome_evolution_aging_sim.py` + `05_generate_publication_figures.py` | `b1` CSV |
| Figure 4 | `02_insilico_genome_evolution_aging_sim.py`, `03_open_mammalian_chromatin_audit.py`, `05_generate_publication_figures.py` | `b2`, `b3`, `b4`, `c3` CSVs |
| Figure 5, Tables 4–5 | `03_open_mammalian_chromatin_audit.py`, `03b_modality_stratified_c2_update.py`, `05_generate_publication_figures.py` | `c1`, `c2`, `c2b` CSVs |
| Figure 6, Tables 6–7 | `04_experimental_power_and_did_audit.py` + `05_generate_publication_figures.py` | `d1`, `d2`, `d3` CSVs |

---

## License

Code and documentation are released under the **MIT License** (see `LICENSE`). All empirical datasets analyzed in Workstream C remain subject to their respective open-access public repository terms (UCSC Genome Browser, Zenodo 20558289, and Cagan et al. 2022 *Nature*).
