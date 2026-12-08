# STANDARD OPERATING PROCEDURE (SOP)
## Tier 1 Cell-Free $^{17}\text{O}_2$ Peroxyl Chemiexcitation & $\pm 50\,\mu\text{T}$ Magnetic Polarity-Flip Assay (with Optional Tier 1b $1.401\text{ MHz}$ RF Gate)

---

### Document Control & Metadata

| Field | Value |
| :--- | :--- |
| **SOP Identifier** | `SOP-DCQ-T1-v1.0` |
| **Protocol Type** | Turnkey End-to-End Wet-Lab & Analytical SOP (Zero-Ambiguity Execution Manual) |
| **Principal Investigator** | Nahuel Aquiles Garcia |
| **Associated Manuscript** | *Dark-Chromatin Peroxyl Chemiexcitation as an Open-Quantum-Biological Mechanism for Weak Magnetic-Field Modulation of Non-Coding DNA Damage* (upgrading *PLoS ONE* 2026, DOI: `10.1371/journal.pone.0344520`) |
| **Experimental Tier** | **Tier 1 (Cell-Free Quantum Spin-Sorting & Isotope Kill-Switch)** + **Optional Tier 1b ($1.401\text{ MHz}$ Larmor RF Coherence Gate)** |
| **Core Sample Size** | $n = 16$ independent replicates/arm $\times 4$ arms = **64 core runs** (plus built-in controls; optional Tier 1b: $n = 12$/arm = 48 runs) |
| **Target Analytical Precision** | Technical coefficient of variation $\text{CV} \le 1.6\%$ (Stage 1A gate $\le 2.0\%$) |
| **Statistical Power ($\alpha = 0.01$)** | 4-arm DiD MDE $= 2.806\%$ vs. predicted $+4.837\%$ (**99.95% power**); Tier 1b MDE $= 3.681\%$ vs. $+4.008\%$ (**87.17% power**) |
| **Isotope Gas Budget** | **$\approx \$240$ USD** for $^{17}\text{O}_2$ ($250\,\mu\text{L}$ headspace $\times 32$ isotope runs $\approx 16\text{ mL}$ consumed + manifold purge $< 0.1\text{ L}$) |
| **Geographic Compatibility** | Global suppliers (US, Argentina, Europe, Australia); dual readout paths (LC-MS/MS primary OR Anti-CPD ELISA + DBAS chemiluminescence) |

---

## 1. Introduction: Scientific Context & Why This Experiment Is Designed This Way

*This opening section provides the Principal Investigator's full scientific context so that every lab director, postdoc, technician, or CRO analyst understands **why** this experiment is being run, **what** physical mechanism is being tested, and **why** each seemingly strict bench constraint (flat horizontal chips, total darkness, $^{17}\text{O}_2$, DTPA, double-blinding) is essential and cannot be substituted.*

### 1.1 Background & The Big Scientific Question
Every organism on Earth replicates and repairs its DNA inside Earth's weak geomagnetic field ($\approx 50\,\mu\text{T}$). Under classical thermodynamics, a $50\,\mu\text{T}$ magnetic field is roughly a million times weaker than thermal energy ($k_B T$) at body temperature and should have zero direct effect on chemical bond breaking or DNA mutation. However, in **quantum spin chemistry**, a weak magnetic field can measurably steer chemical product yields *without* supplying thermal energy by altering singlet–triplet spin interconversion inside transient **spin-correlated radical pairs** (the same physical mechanism established for avian magnetoreception; Hore & Mouritsen, *Annu. Rev. Biophys.* 2016, DOI `10.1146/annurev-biophys-032116-094545`), especially when enhanced by **Chirality-Induced Spin Selectivity (CISS)** along rigid helical biomolecules (Eckvahl et al., *Science* 2023, DOI `10.1126/science.adj5328`; Bloom et al., *Chem. Rev.* 2024, DOI `10.1021/acs.chemrev.3c00661`; Smith et al., *AVS Quantum Sci.* 2025, DOI `10.1116/5.0277712`).

In parallel, photobiology and redox chemistry have established **dark chemiexcitation** (Brash & Gonçalves, *Photochem. Photobiol.* 2023, DOI `10.1111/php.13781`; Gonçalves et al., *ACS Chem. Biol.* 2023, DOI `10.1021/acschembio.2c00787`): when reactive oxidants generate indole/tryptophan radicals in the presence of molecular oxygen ($\text{O}_2$), peroxyl-radical recombination (`Trp-OO•`) forms unstable **C2–C3 dioxetanes** that cleave thermally in **total darkness** into electronically excited triplet carbonyls (specifically **N'-formylkynurenine, NFK**). When these excited triplet donors lie within $< 0.8\text{ nm}$ of DNA, they transfer triplet energy directly to adjacent pyrimidine bases (`T–T`), producing classic UV-type **cyclobutane pyrimidine dimers ("dark CPDs") without a single photon of UV light**.

Building on Nahuel Aquiles Garcia's open-quantum evolutionary framework (*PLoS ONE* 2026, DOI `10.1371/journal.pone.0344520`) and its companion quantitative manuscript, our theoretical simulations predict that when chiral tryptophan $\alpha$-helices are **rigidly anchored and uniaxially oriented** against DNA (mimicking peripheral lamina-associated heterochromatin inside the cell nucleus), the dark-chemiexcitation peroxyl radical pair (`F-pair`) becomes sensitive to the **polarity ($+50\,\mu\text{T}$ vs. $-50\,\mu\text{T}$)** of an Earth-strength magnetic field:
- Under normal **$^{16}\text{O}_2$** (nuclear spin $I = 0$), flipping $+50\,\mu\text{T} \leftrightarrow -50\,\mu\text{T}$ along the chiral helix axis is predicted to shift dark-CPD/NFK yield by **`+4.84%`**.
- Replacing $^{16}\text{O}_2$ with **$^{17}\text{O}_2$** (nuclear spin $I = 5/2$, which introduces strong hyperfine spin scrambling) is predicted to **collapse that polarity contrast by $\ge 85\%$ (down to `+0.06%`)**, while swapping the all-L peptide for its mirror-image all-D enantiomer (`Peptide-D`) inverts the polarity sign under identical chemistry.

### 1.2 Why Every Specific Requirement in This Protocol Matters (Do Not Substitute Shortcuts)
Technicians naturally optimize protocols for convenience. In this experiment, five specific constraints are **physically load-bearing**—taking an ordinary wet-lab shortcut will unintentionally erase the signal or create a false positive:

| Protocol Requirement | Why We Designed It This Exact Way (Physical Rationale) | What Goes Wrong If Skipped / Substituted |
| :--- | :--- | :--- |
| **1. Cell-Free Microliter Vials (Before Any Cell/Animal Work)** | Living cells have circadian DNA repair, variable antioxidants, and high biological noise. A cell-free reconstituted assay isolates pure spin chemistry cleanly, achieves `CV <= 1.6%` (`99.95%` power), and uses only `16 mL` ($\approx \$240$) of $^{17}\text{O}_2$ as a decisive **Go/No-Go gate** before investing in cellular or sequencing tiers. | Skipping straight to cells or animals requires orders-of-magnitude higher cost and cannot distinguish pure spin physics from cellular stress/repair confounding. |
| **2. Flat Horizontal Planar Chips (`Au-SAM` or Flat `Maleimide`), NOT Free Trp or Floating Beads** | Polarity-sensitive CISS spin sorting scales with $\hat{\mathbf{h}} \cdot \hat{\mathbf{B}}_0$ (alignment of the chiral helix axis with vertical $\pm B_z$). Rigid planar grafting stops molecular tumbling ($\tau_{\text{rot}} \to \infty$) AND locks all helices upright along $+\hat{\mathbf{z}}$. | Free Trp tumbles in $\sim 50\text{ ps}$ (averages effect to `0.00%`). Floating *spherical* beads stop tumbling but orient isotropically over $4\pi$ steradians ($\langle \cos\theta \rangle = 0, \langle P_2 \rangle = 0$), mathematically canceling $+50$ vs. $-50\,\mu\text{T}$! |
| **3. 4-Arm DiD (`±50 µT` $\times$ $^{16}\text{O}_2$/$^{17}\text{O}_2$) + Bifilar Sham + Double-Blinding** | Weak-field biology has a long history of false positives caused by tiny $0.2^\circ\text{C}$ coil-heating drifts or unconscious operator bias. Any thermal or electrical artifact affects $^{16}\text{O}_2$ and $^{17}\text{O}_2$ identically and cancels out in the Difference-in-Differences ($\Delta_{\text{DiD}}$) interaction. | Running only `+50 µT` vs. `coil-off` without $^{17}\text{O}_2$, bifilar sham, and blinding is unpublishable because skeptics will rightly attribute a 3–5% shift to Joule heating or drift. |
| **4. Total Darkness (`> 620 nm` Red LED) + `100 µM` DTPA + No HEPES with SIN-1** | Ambient fluorescent light contains trace UV that generates photo-CPDs; trace Fe/Cu drives non-spin-selective Fenton oxidation; HEPES reacts chemically with SIN-1 to produce $\text{H}_2\text{O}_2$ instead of peroxynitrite. | Even 5 seconds of overhead room light floods the DNA with UV-CPDs; omitting DTPA adds noisy iron-catalyzed background; using HEPES with SIN-1 kills peroxynitrite yield. |
| **5. Mandatory Stage 1A Pre-Gate (Air/$^{16}\text{O}_2$ Only) Before Opening $^{17}\text{O}_2$** | Proves your lab's DNA recovery, oxidant kinetics, `S/N >= 10`, `CV <= 2.0%`, and sorbate quenching (`>= 70%`) using cheap air/$^{16}\text{O}_2$ first. | Opening the $^{17}\text{O}_2$ cylinder before troubleshooting assay CV or dark blanks risks wasting expensive isotope gas on a failed pilot. |

### 1.3 Pre-Registered Scientific Neutrality (What Constitutes a Successful Execution)
**Important note to the executing lab, technician, or CRO:** This experiment is a **pre-registered, falsifiable scientific test**. There is **zero expectation or preference** to "force" a positive result. Both outcomes are equally valuable and directly publishable:
- A **PASS** (reproducible $\ge +2.0\%$ polarity contrast in $^{16}\text{O}_2$, $p < 0.01$, collapsing $\ge 85\%$ in $^{17}\text{O}_2$ / `Peptide-D`) corroborates Criterion `C1` and unlocks Tier 1b (`1.401 MHz` RF gate) and cellular Tier 2.
- A **CLEAN FALSIFICATION** (passing all quality-control gates `QC-1` through `QC-8` with verified dark-CPD production and $\text{CV} \le 1.6\%$, yet observing $< +1.0\%$ polarity contrast or no $^{17}\text{O}_2$ collapse) cleanly falsifies the cell-free F-pair CISS spin-sorting hypothesis and saves years of downstream cellular/sequencing work.

Your job as the executing team is strictly **impeccable technical execution, unbroken double-blinding, complete telemetry logging, and transparent delivery of all raw data**.

---

## 2. Executive Objective & Experimental Architecture

### 2.1 Operational Summary (At-a-Glance)
This experiment tests whether a weak Earth-strength static magnetic field ($\pm 50\,\mu\text{T}$, comparable to the geomagnetic field) alters the yield of **light-independent ("dark") cyclobutane pyrimidine dimers (dCPDs)** and **N'-formylkynurenine (NFK)** formed when **rigid, uniaxially oriented chiral L-tryptophan (L-Trp) $\alpha$-helical peptides** undergo oxidative peroxyl-radical chemiexcitation (`Trp-OO•` $\to$ C2–C3 dioxetane $\to$ triplet excited carbonyl $\to$ Dexter triplet energy transfer to adjacent DNA pyrimidines) in **complete darkness**.

To prove the effect is genuinely a **spin-selective radical-pair / chirality-induced spin selectivity (CISS)** phenomenon rather than a thermal, electrical, or chemical artifact, the experiment uses a **double-blinded 4-arm Difference-in-Differences (DiD)** design with two decisive physical switches:
1. **Magnetic Polarity Flip ($+50\,\mu\text{T}$ vs. $-50\,\mu\text{T}$):** Reversing the vertical field vector relative to the upright planar chiral peptide axis ($\hat{\mathbf{h}} \parallel +\hat{\mathbf{z}}$) must produce a reproducible yield shift ($\ge +2.0\%$, predicted $+4.84\%$) under normal $^{16}\text{O}_2$ (nuclear spin $I = 0$).
2. **Nuclear-Spin Isotope Kill-Switch ($^{16}\text{O}_2 \to\, ^{17}\text{O}_2$) and/or Chiral Enantiomer Swap (`L-Trp` $\to$ `D-Trp`):** Replacing $^{16}\text{O}_2$ ($I=0$) with $^{17}\text{O}_2$ ($I=5/2$, strong hyperfine coupling that scrambles radical-pair spin coherence) must **collapse** the $\pm 50\,\mu\text{T}$ contrast by $\ge 85\%$ (predicted $+4.84\% \to +0.06\%$). Replacing the all-L peptide with its mirror-image all-D enantiomer (`Peptide-D`) must invert or abolish the polarity sign under identical chemistry.

### 2.2 The Four Non-Negotiable Physical Rules (Failure to Follow Invalidates the Run)
1. **ABSOLUTE DARKNESS:** Even 5 seconds of overhead fluorescent or daylight exposure generates UV-induced CPDs that overwhelm the dark-CPD signal. Perform all DNA-handling, oxidant-addition, incubation, and DNA-recovery steps in a **darkroom under dim red LED safelight ($> 620\text{ nm}$, $< 1\text{ lux}$)** using amber glass vials and aluminum-foil light baffles.
2. **UNIAXIAL PLANAR IMMOBILIZATION (NO TUMBLING, NO SPHERICAL CANCELLATION):** Free tryptophan in solution tumbles in picoseconds ($\tau_{\text{rot}} \sim 50\text{ ps}$) and averages the magnetic effect to `0.00%`. Likewise, peptides randomly grafted onto floating *spherical* beads average isotropically over $4\pi$ steradians ($\langle \cos\theta \rangle = 0, \langle P_2 \rangle = 0$), canceling the $\pm 50\,\mu\text{T}$ polarity flip. Therefore, the active test arms MUST use a **flat planar substrate** (either a flat Au-coated glass chip with a C-terminal Cys self-assembled monolayer [SAM] OR a flat-bottom Maleimide-activated well) resting **strictly horizontal** so the chiral helix axis $\hat{\mathbf{h}}$ aligns along vertical $+\hat{\mathbf{z}}$, parallel/antiparallel to $\pm B_z$.
3. **ZERO FERROMAGNETIC HARDWARE & STRICT METAL CHELATION:** No steel racks, iron screws, magnetic stir bars, or steel forceps may enter within $1.5\text{ m}$ of the Helmholtz coils. All reaction buffers MUST contain **$100\,\mu\text{M}$ DTPA** (metal chelator) in Chelex/Milli-Q water ($18.2\text{ M}\Omega\cdot\text{cm}$) to suppress free-iron Fenton chemistry. **NEVER use HEPES buffer if using SIN-1** (HEPES reacts with SIN-1 to generate $\text{H}_2\text{O}_2$ instead of peroxynitrite; strictly use phosphate buffer, pH 7.4).
4. **STAGE 1A PRE-GATE BEFORE OPENING $^{17}\text{O}_2$:** Do **NOT** open or pierce the $^{17}\text{O}_2$ cylinder until **Stage 1A (Air / $^{16}\text{O}_2$ validation)** passes all QC gates (`S/N >= 10`, `CV <= 2.0%`, sorbate quenching `>= 70%`).

### 2.3 Core 4-Arm DiD Matrix & Mandatory Built-In Controls

#### Table 2.1 — Tier 1 Core 4-Arm Difference-in-Differences Matrix ($N = 64$ Core Runs)

| Arm ID | Peptide Surface (Planar Horizontal) | Headspace Gas ($250\,\mu\text{L}$) | Static Field $\mathbf{B}_0$ (Vertical $z$-Axis) | Replicates ($n$) | Predicted Behavior |
| :--- | :--- | :--- | :--- | :---: | :--- |
| **Arm A** | Rigid planar `Peptide-L` (all-L $\alpha$-helix) | $100\%\,^{16}\text{O}_2$ (UHP) | **$+50.0 \pm 0.5\,\mu\text{T}$** ($+\hat{\mathbf{z}}$, parallel) | **16** | High dark-CPD/NFK reference polarity |
| **Arm B** | Rigid planar `Peptide-L` (all-L $\alpha$-helix) | $100\%\,^{16}\text{O}_2$ (UHP) | **$-50.0 \pm 0.5\,\mu\text{T}$** ($-\hat{\mathbf{z}}$, antiparallel) | **16** | Reduced yield vs. Arm A (contrast $\approx +4.84\%$) |
| **Arm C** | Rigid planar `Peptide-L` (all-L $\alpha$-helix) | $70\text{–}90\%\,^{17}\text{O}_2$ (CIL) | **$+50.0 \pm 0.5\,\mu\text{T}$** ($+\hat{\mathbf{z}}$) | **16** | Hyperfine-scrambled baseline |
| **Arm D** | Rigid planar `Peptide-L` (all-L $\alpha$-helix) | $70\text{–}90\%\,^{17}\text{O}_2$ (CIL) | **$-50.0 \pm 0.5\,\mu\text{T}$** ($-\hat{\mathbf{z}}$) | **16** | Matches Arm C (contrast collapses $\ge 85\%$, $\approx +0.06\%$) |

> **Chiral Enantiomer Companion Swap (Recommended Parallel/Confirmatory Arms C2/D2, $n = 8$ each):** Repeat Arms A & B using $100\%\,^{16}\text{O}_2$ and planar **`Peptide-D`** (all-D mirror enantiomer) at $+50\,\mu\text{T}$ vs. $-50\,\mu\text{T}$. This requires **$0$ $^{17}\text{O}_2$ gas** and independently verifies chiral spin-sorting by flipping the sign of $(Y_{+50} - Y_{-50})$.

#### Table 2.2 — Mandatory Specificity & Artifact Controls (Run Alongside Core Blocks)

| Control ID | Condition | Purpose / Artifact Ruled Out | Replicates ($n$) | Expected Outcome |
| :--- | :--- | :--- | :---: | :--- |
| **CTRL-SHAM** | Planar `Peptide-L` + $^{16}\text{O}_2$ + **Antiparallel Bifilar Coil** (identical DC current $I$, net $|B| < 0.3\,\mu\text{T}$) | Rules out coil Joule heating, vibration, and electromagnetic power-supply pickup | 8 | Yield intermediate between A & B; $\Delta T < 0.1^\circ\text{C}$ |
| **CTRL-QUENCH** | Planar `Peptide-L` + $^{16}\text{O}_2$ + $+50\,\mu\text{T}$ + **$1.5\text{ mM}$ Potassium Sorbate** | Confirms CPDs arise via triplet excited carbonyls (chemiexcitation), not ground-state oxidation | 6 | $\ge 70\%$ reduction in dark-CPD & DBAS signal |
| **CTRL-MOBILE** | **Free soluble N-acetyl-L-tryptophan** ($500\,\mu\text{M}$) + $^{16}\text{O}_2$ at $+50$ vs. $-50\,\mu\text{T}$ | Confirms fast rotational tumbling ($\tau_{\text{rot}} \sim 50\text{ ps}$) abolishes magnetic contrast | 6/polarity | Contrast $\approx 0.00\%$ ($< 0.5\%$) |
| **CTRL-PUFA** | **Mobile linoleic acid** ($500\,\mu\text{M}$ dispersion) + $^{16}\text{O}_2$ at $+50$ vs. $-50\,\mu\text{T}$ | Confirms retired mobile PUFA pathway yields null magnetic contrast (predicted $+0.010\%$) | 4/polarity | Contrast $< 0.5\%$ |
| **CTRL-SPHERE** | `Peptide-L` grafted on **spherical NHS-agarose beads** + $^{16}\text{O}_2$ at $+50$ vs. $-50\,\mu\text{T}$ | Confirms rigid immobilization without uniaxial planar orientation cancels via $4\pi$ spherical averaging | 4/polarity | Contrast $< 0.5\%$ |
| **CTRL-ANOXIC** | Planar `Peptide-L` + **$100\%\text{ UHP N}_2$** + $+50\,\mu\text{T}$ + oxidant | Confirms molecular $\text{O}_2$ is required for peroxyl-dioxetane chemiexcitation | 4 | $\ge 85\%$ reduction in dark-CPD & NFK |
| **CTRL-BLANK** | Planar `Peptide-L` + DNA + buffer + $^{16}\text{O}_2$ (**no oxidant**, complete dark) | Quantifies background DNA CPD contamination from handling/light leaks | 6 | Below LOD or $< 5\%$ of Arm A signal |

#### Table 2.3 — Optional Tier 1b Quantum Coherence Gate ($1.401\text{ MHz}$ Larmor RF, $N = 48$ Runs)
*Execute ONLY after Tier 1 passes Criterion C1. Uses $100\%\,^{16}\text{O}_2$ exclusively ($0$ additional $^{17}\text{O}_2$ cost).*

| Arm ID | Static Field $\mathbf{B}_0$ | Applied RF Field $\mathbf{B}_1$ | Replicates ($n$) | Predicted Polarity Contrast Retention |
| :--- | :--- | :--- | :---: | :--- |
| **1b-ORTHO (+ / -)** | $+50\,\mu\text{T}$ vs. $-50\,\mu\text{T}$ | **$1.401\text{ MHz}$, $B_1 = 30.0\,\mu\text{T}$ peak, strictly orthogonal ($B_1 \perp B_0$)** | 12 (+), 12 (-) | **$\ge 60\%$ suppression** (predicted $82.9\%$ suppression) |
| **1b-PAR-SHAM (+ / -)** | $+50\,\mu\text{T}$ vs. $-50\,\mu\text{T}$ | **$1.401\text{ MHz}$, $B_1 = 30.0\,\mu\text{T}$ peak, strictly parallel ($B_1 \parallel B_0$)** | 12 (+), 12 (-) | **$\ge 85\%$ retained** (predicted $0.0\%$ suppression; rules out RF heating) |
| **1b-OFFRES (+ / -)** | $+50\,\mu\text{T}$ vs. $-50\,\mu\text{T}$ | **$2.800\text{ MHz}$ (off-resonance), $B_1 = 30.0\,\mu\text{T}$ peak, orthogonal** | 6 (+), 6 (-) | **$\ge 85\%$ retained** (predicted $-4.7\%$ change) |

---

## 3. Safety, Dark-Room Discipline & Contamination Controls

1. **Compressed Oxygen ($^{16}\text{O}_2$ and $^{17}\text{O}_2$) — GHS03 Oxidizer Hazard:**
   - $^{17}\text{O}_2$ (`CIL OLM-213-70-PK`, CAS `67321-81-7`) is pure pressurized oxygen gas (**may cause or intensify fire; oxidizer; gas under pressure**).
   - Use **ONLY oxygen-cleaned, oil-free brass or stainless-steel micro-regulators** and PTFE tubing. NEVER apply hydrocarbon grease, lubricants, or organic solvents near cylinder fittings. Secure the lecture bottle upright in a fume hood away from sparks, open flames, and heat sources.
   - *International Logistics Note (Argentina / Australia / EU):* $^{17}\text{O}_2$ is classified as Dangerous Goods (Class 2.2 / Sub-risk 5.1 Oxidizer) for airfreight. Order **4–8 weeks ahead** through Cambridge Isotope Laboratories' regional distributor (or request a `0.1 L` low-pressure lecture bottle / break-seal glass flask to minimize hazmat surcharges).
2. **Oxidants & Chemical Hazards:**
   - **Hydrogen Peroxide 30% (`Sigma 216763`)**: Strong oxidizer and corrosive; wear nitrile gloves, lab coat, and splash goggles; store at `2–8 °C`.
   - **Stabilized Peroxynitrite (`EMD Millipore 516620`, alternative oxidant)**: Supplied in caustic `~1.2 M NaOH`, stored at `-80 °C`; thaw on ice only, never refreeze more than once, wear face/eye protection.
   - **SIN-1 (`Cayman 82220` / `Sigma M5793`)**: Vasodilator / nitrosative stress agent; handle powder in fume hood; store desiccated at `-20 °C`.
   - **DBAS (`sc-210717`) & DMSO (`Sigma D8418`)**: Handle with nitrile gloves; dispose of brominated aromatics in halogenated organic waste.
3. **Strict Dark-Room Protocol:**
   - All steps from DNA thawing through oxidant quenching and DNA recovery MUST occur in a light-tight darkroom (windows blacked out, LED instrument indicators taped over with black electrical tape).
   - Illumination permitted ONLY via a **narrow-band red LED headlamp/safelight ($\lambda > 620\text{ nm}$, $< 1\text{ lux}$ at bench surface)**.
   - The Helmholtz coil assembly MUST sit inside a light-tight black anodized aluminum/cardboard/cloth baffle (non-magnetic) or opaque dark box.
   - Perform the UVC (`254 nm`) positive-control standard curve irradiation in a **physically separate room** using separate pipettes so zero stray UV photons can ever reach experimental samples.
4. **Ferromagnetic Exclusion Zone:**
   - Verify the reaction bench is **wood, granite, or aluminum** (NO steel benchtop or steel under-frame within $1.5\text{ m}$).
   - Remove all magnetic stirrers, metal scissor jacks, ring stands, centrifuges, and steel tools from a $1.5\text{ m}$ radius. Use **plastic, ceramic, or PTFE forceps** exclusively to handle gold chips and vials.

---

## 4. Complete Bill of Materials (BOM) & Verified Vendor Links

> Every catalog number and URL below has been verified against live manufacturer/vendor pages. Any lab in the US, Argentina, Europe, or Australia can order directly from these global suppliers (Sigma-Aldrich/Merck operates local branches in US, AR, AU, EU; Thermo Fisher, Agilent, IDT, GenScript, Cosmo Bio, Cayman, Hamilton, and CIL ship globally or via authorized regional distributors).

### 4.1 Core Reagents, Peptides, DNA, Gases & Standards

| # | Item | Specification / Role | Qty Needed | Vendor | Verified Catalog # | CAS # | Direct Purchase Link |
| :-: | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| R1 | **Oxygen-17 Gas ($^{17}\text{O}_2$)** | **70 atom % $^{17}\text{O}_2$** (yields $91\%$ labeled $\text{O}_2$ molecules; request custom 90% quote if desired; $0.1\text{ L}$ lecture bottle) | $0.1\text{ L}$ (1 bottle) | Cambridge Isotope Labs (CIL) | `OLM-213-70-PK` | `67321-81-7` | https://isotope.com/gases/oxygen-17o2-olm-213-70 |
| R2 | **Ultra-High-Purity $^{16}\text{O}_2$ & $\text{N}_2$** | Grade 5.0 ($\ge 99.999\%$), oil-free | 1 small cylinder each | Local gas supplier (Airgas / Linde / BOC / Air Liquide) | Local Grade 5.0 UHP | `7782-44-7` / `7727-37-9` | *Source locally (standard laboratory UHP gas)* |
| R3 | **Custom `Peptide-L` (Active Chiral Helix)** | `Ac-WAAAAKAAAWAAAKAAAAGGC-NH2` (21 aa, all-L, $\ge 95\%$ HPLC, acetate/HCl salt, MS verified) | $10\text{ mg}$ | GenScript (or equivalent ISO-9001 peptide synthesizer) | Custom Synthesis | N/A | https://www.genscript.com/en-US/services/peptide/peptide |
| R4 | **Custom `Peptide-D` (Mirror Enantiomer Control)** | `Ac-(dW)(dA)4(dK)(dA)3(dW)(dA)3(dK)(dA)4GG(dC)-NH2` (21 aa, all-D, $\ge 95\%$ HPLC, acetate/HCl salt) | $10\text{ mg}$ | GenScript | Custom Synthesis | N/A | https://www.genscript.com/en-US/services/peptide/peptide |
| R5 | **DNA Target A (Preferred Uniform Target): `oligo(dT)150`** | 150-nt homopolymeric thymidine Ultramer DNA oligo (maximizes `T<>T` CPD signal & simplifies LC-MS/ELISA) | $20\text{ nmol}$ (PAGE/HPLC purified) | Integrated DNA Technologies (IDT) | Custom Ultramer DNA | N/A | https://www.idtdna.com/pages/products/custom-dna-rna/dna-oligos/ultramer-dna-oligos |
| R6 | **DNA Target B (Natural dsDNA Alternative): Calf Thymus DNA** | Type I fibrous sodium salt, natural genomic dsDNA | $100\text{ mg}$ | Sigma-Aldrich (Merck) | `D1501` | `73049-39-5` | https://www.sigmaaldrich.com/US/en/product/sigma/d1501 |
| R7 | **Horseradish Peroxidase (HRP) — Primary Initiator** | Type VI, essentially salt-free lyophilized powder | $1\text{ kU}$ (`P8375-1KU`) | Sigma-Aldrich (Merck) | `P8375` | `9003-99-0` | https://www.sigmaaldrich.com/US/en/product/sigma/p8375 |
| R8 | **Hydrogen Peroxide 30% — Primary Co-Substrate** | 30 wt.% in $\text{H}_2\text{O}$ ($\approx 9.8\text{ M}$), ACS reagent | $100\text{ mL}$ (`216763-100ML`) | Sigma-Aldrich (Merck) | `216763` | `7722-84-1` | https://www.sigmaaldrich.com/US/en/product/sigald/216763 |
| R9 | **SIN-1 Chloride — Alternative Chemical Oxidant** | Peroxynitrite ($\text{ONOO}^-$) generator (MUST use phosphate buffer, NEVER HEPES) | $10\text{ mg}$ | Cayman Chemical *(or Sigma `M5793`)* | `82220` | `16142-27-1` | https://www.caymanchem.com/product/82220/sin-1-chloride |
| R10 | **Stabilized Peroxynitrite — Optional Bolus Oxidant** | Liquid biological oxidizing agent in NaOH (Calbiochem) | 1 set (`516620-1SET`) | EMD Millipore / Sigma-Aldrich | `516620` | `14042-01-4` | https://www.sigmaaldrich.com/US/en/product/mm/516620 |
| R11 | **DTPA (Metal Chelator — Mandatory)** | Diethylenetriaminepentaacetic acid, $\ge 99\%$ (blocks Fenton Fe/Cu chemistry) | $5\text{ g}$ (`D6518-5G`) | Sigma-Aldrich (Merck) | `D6518` | `67-43-6` | https://www.sigmaaldrich.com/US/en/product/sial/d6518 |
| R12 | **PBS Tablets (pH 7.4 Buffer Base)** | $10\text{ mM}$ phosphate, $137\text{ mM NaCl}$, $2.7\text{ mM KCl}$, pH 7.4 (1 tablet / $200\text{ mL}$ Milli-Q) | 50 tablets (`P4417-50TAB`) | Sigma-Aldrich (Merck) | `P4417` | N/A | https://www.sigmaaldrich.com/FR/en/product/sigma/p4417 *(order via regional Sigma site)* |
| R13 | **DBAS (Triplet Chemiluminescence Enhancer)** | Sodium 9,10-dibromoanthracene-2-sulfonate (MW `438.07`) | $100\text{ mg}$ | Santa Cruz Biotechnology | `sc-210717` | `87796-18-7` | https://www.scbt.com/p/9-10-dibromoanthracene-2-sulfonic-acid-sodium-salt-87796-18-7 |
| R14 | **Potassium Sorbate (Water-Soluble Triplet Quencher)** | *trans,trans*-2,4-Hexadienoic acid potassium salt, $99\%$ | $250\text{ g}$ (`359769-250G`) | Sigma-Aldrich (Merck) | `359769` | `24634-61-5` | https://www.sigmaaldrich.com/US/en/product/aldrich/359769 |
| R15 | **Sorbic Acid (Alternative Triplet Quencher)** | $\ge 99.0\%$ anhydrous (dissolve in ethanol/DMSO) | $100\text{ g}$ | Sigma-Aldrich (Merck) | `S1626` | `110-44-1` | https://www.sigmaaldrich.com/US/en/product/sigma/s1626 |
| R16 | **N-Acetyl-L-tryptophan (Soluble Tumbling Control)** | Mobile aqueous L-Trp control ($\tau_{\text{rot}} \sim 50\text{ ps}$) | $5\text{ g}$ | Sigma-Aldrich (Merck) | `A6376` | `1218-34-4` | https://www.sigmaaldrich.com/US/en/product/sigma/a6376 |
| R17 | **L-Tryptophan & D-Tryptophan (Free Enantiomer Controls)** | Reagent grade $\ge 98\%$ HPLC (for LC-MS / circular dichroism checks) | $1\text{ g}$ each | Sigma-Aldrich (Merck) | `T0254` (L) / `T9753` (D) | `73-22-3` / `153-94-6` | https://www.sigmaaldrich.com/US/en/product/sial/t0254 and https://www.sigmaaldrich.com/ES/en/product/sigma/t9753 |
| R18 | **Linoleic Acid (Mobile PUFA Control)** | $\ge 98\%$, retired mobile lipid-peroxyl negative control | $500\text{ mg}$ (`L1376-500MG`) | Sigma-Aldrich (Merck) | `L1376` | `60-33-3` | https://www.sigmaaldrich.com/US/en/product/sigma/l1376 |
| R19 | **DMSO (Molecular Biology Grade)** | Solvent for stock controls/sorbic acid | $50\text{ mL}$ (`D8418-50ML`) | Sigma-Aldrich (Merck) | `D8418` | `67-68-5` | https://www.sigmaaldrich.com/US/en/product/sigma/d8418 |
| R20 | **N'-Formylkynurenine (NFK) Analytical Standard** | Certified Reference Material / analytical standard for LC-MS/MS calibration (MW `236.22`) | $10\text{–}25\text{ mg}$ | Sigma-Aldrich *(or SCBT / LGC TRC)* | `PHR8908` *(alt: `TRC-F700490`)* | `1022-31-7` | https://www.sigmaaldrich.com/CH/en/product/sial/phr8908 *(alt: https://www.scbt.com/p/nprime-formylkynurenine-1022-31-7)* |
| R21 | **Anti-CPD ELISA Kit (Readout B — Turnkey Alternative to LC-MS)** | High Sensitivity CPD ELISA Kit (utilizes mAb clone `TDM-2`, 96 tests/kit) | 2 kits (covers 64 core + controls + standards) | Cosmo Bio USA / Cosmo Bio Japan | `NM-MA-K003` (Ver. 2) or Ver. 3 | N/A | https://www.cosmobiousa.com/products/high-sensitivity-cpd-cyclobutane-pyrimidine-dimer-elisa-kit-ver-3 |
| R22 | **Anti-CPD mAb Clone `TDM-2` (Standalone Option)** | Purified monoclonal antibody for custom ELISA (validated on ssDNA TT/TC/CT/CC CPDs) | 1 vial | Cosmo Bio USA | `CAC-NM-DND-001` | N/A | https://www.cosmobiousa.com/products/anti-cpds-mab-clone-tdm-2 |
| R23 | **Standard Molecular-Biology Auxiliary Reagents** | 200-proof anhydrous ethanol, TCEP-HCl (`1 mM`), Catalase (bovine liver, for $\text{H}_2\text{O}_2$ quench), L-cysteine (`10 mM`), NaCl (`5 M`), Milli-Q water ($18.2\text{ M}\Omega\cdot\text{cm}$); plus Nuclease P1, Phosphodiesterase I & Alkaline Phosphatase *(only if running Readout A LC-MS/MS)* | Lab stock | Sigma-Aldrich / Thermo Fisher | Standard molecular-biology grade | Standard | *Standard stocked laboratory reagents* |

---

### 4.2 Planar & Spherical Substrates and Gas-Tight Consumables

| # | Item | Specification / Role | Qty Needed | Vendor | Verified Catalog # | Direct Purchase Link |
| :-: | :--- | :--- | :--- | :--- | :--- | :--- |
| C1 | **Gold-Coated Glass Slides (Primary Planar Substrate)** | $99.999\%$ Au, $1000\text{ \AA}$ ($100\text{ nm}$) Au on Ti adhesion layer, $75 \times 25 \times 0.7\text{ mm}$; dice into $6 \times 6\text{ mm}$ chips (1 slide $\approx 48\text{–}75$ chips) | 1 pack (5 slides) | Sigma-Aldrich (Merck) | `643246` (`643246-5EA`) | https://www.sigmaaldrich.com/AU/en/product/aldrich/643246 *(available US/EU/AR/AU)* |
| C2 | **Maleimide-Activated 8-Well Strip Plates (No-Cut Planar Alternative)** | Flat-bottom breakaway strip wells pre-activated for direct C-terminal Cys thiol coupling (no slide dicing required) | 1 pack (5 plates) | Thermo Scientific Pierce | `15150` (Clear) *(or `15152` White)* | https://www.thermofisher.com/order/catalog/product/15150 |
| C3 | **NHS-Activated Agarose Resin (Spherical Isotropic Control)** | Dry beaded agarose resin for `CTRL-SPHERE` ($4\pi$ spherical averaging control) | $1\text{ g}$ | Thermo Scientific Pierce | `26196` | https://www.thermofisher.com/order/catalog/product/26196 |
| C4 | **2 mL Amber Deactivated Screw-Top Glass Vials** | Light-blocking Type 1 borosilicate, deactivated for MS; holds $6 \times 6\text{ mm}$ chip + PTFE volume-reducer spacer | 200 vials (2 packs of 100) | Agilent Technologies | `5183-4433` *(or `5188-6592` with $300\,\mu\text{L}$ fixed insert)* | https://www.agilent.com/en/product/vials-sample-containment/what-is-a-vial/autosampler-vials-selection-guide and https://www.agilent.com/store/en_US/Prod-5188-6592/5188-6592 |
| C5 | **9 mm Certified PTFE/Silicone Screw Caps** | Gas-tight pierceable septa (non-preslit! **Do NOT use pre-slit septa** for gas retention) | 200 caps (2 packs of 100) | Agilent Technologies | `5182-0720` *(or `5182-0717`)* | https://www.agilent.com/store/en_US/Prod-5182-0720/5182-0720 and https://www.agilent.com/store/en_US/Prod-5182-0717/5182-0717 |
| C6 | **250 µL Gastight Glass Syringe (Headspace Gas Transfer)** | Hamilton 1700 Series #1725, PTFE plunger tip, leak-free seal for exact $^{17}\text{O}_2$ & $^{16}\text{O}_2$ dosing (buy 2: one dedicated to $^{16}\text{O}_2$, one to $^{17}\text{O}_2$) | 2 syringes | Hamilton Company | `81165` (Removable Needle) *(or `81120` Luer Lock)* | https://www.hamiltoncompany.com/syringes/81165 and https://www.hamiltoncompany.com/syringes/81120 |
| C7 | **96-Well Solid White Luminescence Microplates** | Flat-bottom low-background polystyrene plates (for DBAS Readout C & Stage 1A screening) | 1 bag (20 plates) | Corning Life Sciences | `3917` | https://ecatalog.corning.com/life-sciences/b2c/US/en/Microplates/Assay-Microplates/96-Well-Microplates/Corning%C2%AE-96-well-Solid-Black-and-White-Polystyrene-Microplates/p/3917 |
| C8 | **Non-Magnetic PTFE Cylindrical Spacers (Headspace Volume Reducers)** | $9.0\text{ mm}$ OD $\times 18\text{ mm}$ height solid virgin PTFE rods (cuts internal vial volume from $1.8\text{ mL}$ down to **$500\,\mu\text{L}$** = $250\,\mu\text{L}$ liquid + $250\,\mu\text{L}$ headspace) | 100 rods (reusable after ethanol/water wash) | Local plastics/machining shop (virgin PTFE rod stock, $9\text{ mm}$ OD) | Custom cut from 9 mm virgin PTFE rod | *Standard McMaster-Carr / local PTFE stock* |
| C9 | **Non-Magnetic Consumables** | Ceramic or PTFE-tipped wafer forceps; amber 1.5 mL microcentrifuge tubes; 25G venting needles; PTFE micro-tubing; acrylic vial rack; diamond glass scribe (for dicing Au slides) | Standard kit | VWR / Fisher / Local Lab Supply | Standard non-magnetic lab consumables | *Verify ZERO attraction to a neodymium test magnet before use* |

---

### 4.3 Magnetic Exposure, Shielding, RF & Thermal Control Hardware

| # | Item | Specification / Role | Qty | Vendor | Verified Model / Cat # | Direct Purchase Link |
| :-: | :--- | :--- | :-: | :--- | :--- | :--- |
| H1 | **Helmholtz Coil Pair ($300\text{ mm}$ Diameter)** | Generates highly uniform ($< 1\%$ inhomogeneity across central $60\text{ mm}$ zone) vertical $\pm 50\,\mu\text{T}$ field. *Note: Can be purchased or wound identically in-house with bifilar double-wrapped enameled copper wire (22 AWG) on an acrylic frame to enable instant active/antiparallel sham switching!* | 1 pair (or 2 pairs for parallel runs) | 3B Scientific *(or custom bifilar acrylic Helmholtz)* | `1000906` (`U8481500`) | https://www.3bscientific.com/us/helmholtz-coil-pair-300-mm-diameter-1000906-u8481500-3b-scientific,p_880_2008.html |
| H2 | **3-Axis Fluxgate Magnetometer (Nanotesla Precision)** | Calibrates and logs $B_x, B_y, B_z$ with $\le 0.1\,\mu\text{T}$ accuracy (Hall probes are NOT sensitive enough for $50\,\mu\text{T}$!) | 1 unit | Stefan Mayer Instruments *(or Bartington Instruments)* | `FLC3-70` *(alt: `Mag-03` / `Mag-13`)* | https://www.stefan-mayer.com/en/products/magnetometers-and-sensors/magnetic-field-sensor-flc3-70.html *(alt: https://www.bartington.com/products/mag-03/)* |
| H3 | **Mu-Metal Passive Magnetic Shielding Enclosure** | Perfection-annealed MuMETAL® foil ($0.203\text{ mm}$ / $0.008\text{ in}$) wrapped in 2 concentric layers around a non-magnetic cylinder OR pre-fabricated MuMETAL® shielding can with lid (attenuates ambient geomagnetic & 50/60 Hz stray fields to $< 0.2\,\mu\text{T}$). *Alternative if no Mu-metal:* 3-axis orthogonal Helmholtz active cancellation cage controlled via the fluxgate sensor. | 1 enclosure ($\ge 380\text{ mm}$ ID to house $300\text{ mm}$ coils) | Magnetic Shield Corporation | MuMETAL® Perfection Annealed Foil / Cans & Lids | https://www.magnetic-shield.com/mumetal-perfection-annealed-foil/ and https://www.magnetic-shield.com/mumetal-cans-lids-round-and-rectangular/ |
| H4 | **Low-Ripple Programmable DC Power Supply** | Constant-current mode, ripple $< 350\,\mu\text{V}_{\text{rms}}$, 3-channel (drives Helmholtz coils stably without AC ripple) | 1 unit | RIGOL Technologies | `DP832` (DP800 Series) | https://www.rigolna.com/products/dc-power-loads/dp800/ |
| H5 | **Double-Blinding Polarity Switch Box** | Passive aluminum enclosure containing a DPDT polarity-reversal switch + bifilar sham bypass switch, labeled ONLY with blind codes (`X`, `Y`, `Z`) set by the Blinding Officer | 1 box | Assemble locally ($< \$30$ electronics parts) | Custom DPDT + $1\,\Omega$ precision current-sense shunt | *Keep $> 1.5\text{ m}$ from coils via twisted-pair cable* |
| H6 | **Non-Magnetic Temperature Control Stage ($37.0 \pm 0.2^\circ\text{C}$)** | Closed-loop acrylic water-jacketed vial block fed by silicone tubing from an external circulating water bath located $> 2\text{ m}$ away (zero electric heater/motor near coils!) + non-magnetic Pt100 / fiber-optic temperature probe | 1 stage | External circulating water bath + machined acrylic manifold | Standard lab water bath + acrylic block | *Verify zero magnetic perturbation with fluxgate before use* |
| H7 | **Arbitrary Waveform Generator *(Optional — Tier 1b Only)*** | Generates ultra-clean $1.401\text{ MHz}$ & $2.800\text{ MHz}$ sine waves to drive a small orthogonal RF Helmholtz pair ($B_1 = 30\,\mu\text{T}$) | 1 unit | SIGLENT Technologies | `SDG1032X` (up to 30–60 MHz) | https://siglentna.com/product/sdg1032x/ |

### 4.4 Analytical & Core Lab Equipment (Standard University / CRO Facility)
- **Readout A (Primary Manuscript Readout):** UHPLC–Triple Quadrupole LC-MS/MS system (C18 reversed-phase column, ESI source) capable of quantifying `dT<>pT` dinucleotide and `N'-formylkynurenine`.
- **Readout B (Accessible Bench Alternative):** Standard 96-well ELISA absorbance microplate reader (`450 nm` / `492 nm`), heating block (`100 °C` for DNA denaturation), ice bath, and multichannel pipettes.
- **Readout C (Kinetic Triplet Check):** Photon-counting luminometer or high-sensitivity microplate luminometer (for DBAS `430 nm` chemiluminescence).
- **General:** UV-Vis spectrophotometer / NanoDrop (for exact `240 nm` $\text{H}_2\text{O}_2$, `260 nm` DNA, `403 nm` HRP, and `302 nm` $\text{ONOO}^-$ concentration checks), analytical microbalance, calibrated pipettes (`2–1000 µL`), `-80 °C` freezer, vortexer/orbital shaker, UVC `254 nm` crosslinker/lamp (kept in a **separate room** exclusively for external ELISA calibration standards).

### 4.5 Budget Transparency Summary (Why the Isotope Gas Is $\approx \$240$ USD)
- **Incremental Isotope Cost (Manuscript Table D1):** Because each reaction uses a `250 µL` headspace inside a PTFE-reduced vial, 32 $^{17}\text{O}_2$ runs consume only **`16 mL`** of $^{17}\text{O}_2$ gas ($< 0.1\text{ L}$ including regulator flushing), costing **$\approx \$240$ USD** for the $^{17}\text{O}_2$ fill (excluding regional hazmat airfreight).
- **Total First-Time Consumables (Existing Lab with LC-MS/ELISA & Helmholtz Access):** Typically **$\$1,800\text{–}\$3,500$ USD** (custom L/D peptides $\approx \$500$, IDT `oligo(dT)150` $\approx \$200$, gold slides + vials + syringes $\approx \$500$, HRP/DTPA/DBAS/sorbate/controls $\approx \$400$, $^{17}\text{O}_2$ gas + shipping $\approx \$240\text{–}\$600$, 2 Cosmo Bio CPD ELISA kits $\approx \$1,200$ if not using in-house LC-MS/MS).
- **Magnetic Hardware (One-Time Capital if Not Already Available in a Physics Department):** $\approx \$1,500\text{–}\$3,500$ USD (Helmholtz pair + Rigol DC supply + Stefan Mayer `FLC3-70` + Mu-metal foil).

---

## 5. Magnetic Field Setup, Shielding, Calibration & Blinding Protocol

### 5.1 Chamber Assembly & Axis Definition
1. Define the laboratory coordinate frame strictly on the acrylic sample holder using permanent ink:
   - **$+\hat{\mathbf{z}}$ (UPWARD):** Perpendicular to the flat horizontal surface of the gold chips, pointing from the gold surface **upward** along the peptide $\alpha$-helix axis into the aqueous solution.
   - **$x\text{–}y$ plane (HORIZONTAL):** Parallel to the flat chip surface (verify level with a non-magnetic spirit bubble level to within $\pm 1^\circ$).
2. Mount the $300\text{ mm}$ Helmholtz coil pair (`3B Scientific 1000906` or custom bifilar pair) with its axis oriented **vertically ($z$-axis)**, coil separation $d = R = 150.0\text{ mm}$, centered inside the Mu-metal shielding cylinder (or centered inside a 3-axis active geomagnetic cancellation cage).
3. **Bifilar Antiparallel Sham Winding (Strongly Recommended):** If winding custom coils (or adding an identical twin coil pair), wind two insulated 22 AWG enameled copper wires **side-by-side simultaneously** (bifilar winding) around each circular acrylic former ($N$ turns per strand).
   - **Active Mode (`+50 µT` or `-50 µT`):** Connect the two strands in **series-aiding** (currents flow in the same direction $\to$ magnetic fields add).
   - **Sham Mode (`0 µT`, `CTRL-SHAM`):** Connect the two strands in **series-opposing** (currents flow in opposite directions $\to$ magnetic fields cancel to $< 0.3\,\mu\text{T}$ while **electrical resistance, power dissipation $I^2R$, and Joule heating remain 100.0% identical**!).
   - *If using the commercial 3B Scientific `1000906` coils without rewinding:* Wire the upper and lower coils in **anti-Helmholtz (opposing) polarity** only for a quick check, OR better, place an identical non-inductive ceramic resistor of matching wattage in the coil housing during `0 µT` runs so thermal dissipation matches within $\pm 0.1^\circ\text{C}$. (Bifilar winding is the gold standard.)
4. Place the water-jacketed acrylic vial block (holding up to 8 vials symmetrically within a $50\text{ mm}$ central diameter where field uniformity is $> 99\%$) at the exact geometric center $(x=0, y=0, z=0)$ of the Helmholtz pair. Route water-bath tubing and twisted-pair DC power cables out through small apertures in the shield to equipment placed **$> 2.0\text{ m}$ away**.

### 5.2 Fluxgate Magnetometer Calibration (Mandatory Before Every Run Block)
1. Turn ON the circulating water bath (`37.0 °C`) and allow `30 min` for thermal equilibration.
2. Place the **3-axis fluxgate probe (`FLC3-70` or `Mag-03`)** sequentially at all 8 vial positions inside the central sample zone with coils **OFF** (`0 mA`):
   - **Acceptance Gate:** Residual shielded ambient field MUST satisfy $|B_x|, |B_y|, |B_z| \le 0.5\,\mu\text{T}$ (target $< 0.2\,\mu\text{T}$). If using active cancellation instead of Mu-metal, adjust the outer $x, y, z$ cancellation coils until all 3 axes read $0.0 \pm 0.2\,\mu\text{T}$.
3. Energize the vertical Helmholtz coil in constant-current mode (`Rigol DP832`) to set:
   - **State `+50 µT`:** $B_z = +50.0 \pm 0.5\,\mu\text{T}$, $|B_x|, |B_y| < 0.5\,\mu\text{T}$ across all 8 vial slots. Record exact current $I_{+50}$ (mA).
   - **State `-50 µT`:** Reverse current via DPDT switch; verify $B_z = -50.0 \pm 0.5\,\mu\text{T}$, $|B_x|, |B_y| < 0.5\,\mu\text{T}$. Record exact current $I_{-50}$ (mA).
   - **State `SHAM`:** Switch to antiparallel bifilar mode at exact current $|I_{+50}|$; verify $|B_x|, |B_y|, |B_z| < 0.3\,\mu\text{T}$ across all 8 slots.
4. **Helmholtz Reference Equation (for sanity-checking your coil constant):**
   $$B_z = \left(\frac{4}{5}\right)^{3/2} \frac{\mu_0 N I}{R} \approx 0.89918\,\mu\text{T}\cdot\text{m}/(\text{A}\cdot\text{turn}) \times \frac{N I}{R}$$
   For example, with $R = 0.15\text{ m}$ and $N = 100$ turns per coil, $I \approx 83.4\text{ mA}$ produces $B_z = 50.0\,\mu\text{T}$ with negligible heat dissipation ($< 50\text{ mW}$).
5. **Thermal Verification:** Log internal sample-slot temperature with a non-magnetic thermistor/fiber-optic probe for `90 min` under `+50 µT`, `-50 µT`, and `SHAM` states. All three states MUST remain at **`37.0 ± 0.2 °C`** with `< 0.1 °C` difference between states.

### 5.3 Optional Tier 1b RF Coil Calibration ($1.401\text{ MHz}$)
1. Mount a secondary small orthogonal Helmholtz pair (radius $50\text{ mm}$, 5 turns/coil of litz/copper wire, axis along $\hat{\mathbf{x}} \perp \hat{\mathbf{z}}$) around the sample block.
2. Drive via `Siglent SDG1032X` in CW sine mode at **`1.4010 MHz`** (the exact free-electron Larmor frequency $\nu_L = \frac{g_e \mu_B B_0}{h} = 28.02495\text{ GHz/T} \times 50.0\,\mu\text{T} = 1.4012\text{ MHz}$) with a $50\,\Omega$ non-inductive series terminator.
3. Measure peak RF amplitude at the sample center using a calibrated 1-turn shielded pick-up loop ($A = 1.0\text{ cm}^2$) connected to an oscilloscope ($V_{\text{peak}} = 2\pi f N A B_{1,\text{peak}}$; at $f = 1.401\text{ MHz}$, $B_1 = 30.0\,\mu\text{T}$ induces $V_{\text{peak}} = 26.4\text{ mV}$ across a $1\text{ cm}^2$ single loop).
4. For the **Parallel Sham (`1b-PAR-SHAM`)**, rotate the identical RF coil $90^\circ$ so $\mathbf{B}_1 \parallel \mathbf{B}_0$ ($\hat{\mathbf{z}}$-axis) at identical amplitude ($30.0\,\mu\text{T}$) and frequency (`1.401 MHz`). For **Off-Resonance (`1b-OFFRES`)**, keep $\mathbf{B}_1 \perp \mathbf{B}_0$ at $B_1 = 30.0\,\mu\text{T}$ and tune frequency to **`2.8000 MHz`**.

### 5.4 Double-Blinding Protocol (Mandatory for Stage 1B)
1. **Before Stage 1B begins**, a **Blinding Officer** (a lab member NOT running the pipetting or analytical assay) performs two actions:
   - Assigns random 3-letter hardware codes (`MODE-P`, `MODE-Q`, `MODE-R`) to the physical switch positions (`+50 µT`, `-50 µT`, `SHAM`) and covers the polarity wiring inside the switch box with tamper-evident tape.
   - Generates a randomized block schedule across **8 sequential experimental blocks** (8 vials/block $\times 8$ blocks = 64 core runs, with each block containing balanced vials from $^{16}\text{O}_2$ and $^{17}\text{O}_2$ and alternating masked field states) plus blind 6-character sample IDs (`DCQ-001` through `DCQ-110`).
2. The bench technician AND the LC-MS/ELISA analyst see **ONLY** the blind sample IDs and blind mode codes.
3. The Blinding Officer stores the master key (`06_blinding_key_SEALED.csv`) in a password-protected archive and **MUST NOT open or share it** until the Principal Investigator confirms receipt of all frozen, quality-checked raw data files (`01`–`05`).

---

## 6. Stock Solution & Planar Substrate Preparation

### 6.1 Buffer & Reagent Stock Recipes (Prepare in Chelated Milli-Q Water)

1. **Chelated Reaction Buffer (`PBS-DTPA`, pH $7.40 \pm 0.05$):**
   - Dissolve 1 tablet of PBS (`Sigma P4417`) in $190\text{ mL}$ Milli-Q water ($18.2\text{ M}\Omega\cdot\text{cm}$).
   - Add $200\,\mu\text{L}$ of $100\text{ mM}$ DTPA stock (prepared by dissolving `Sigma D6518` in Milli-Q water with dropwise $1\text{ M NaOH}$ to pH 7.4) to reach **`100 µM DTPA` final**.
   - Adjust pH precisely to **`7.40 ± 0.05`** using trace-metal-free HCl/NaOH; bring to $200\text{ mL}$ and filter through a $0.22\,\mu\text{m}$ PES syringe filter. Store at `4 °C` in polypropylene (discard after 2 weeks).
2. **Peptide Coupling Stocks (`Peptide-L` & `Peptide-D`, `1.0 mM`):**
   - Reconstitute lyophilized `Ac-WAAAAKAAAWAAAKAAAAGGC-NH2` (MW $\approx 1969\text{ Da}$) in degassed $50\%\text{ (v/v)}$ anhydrous ethanol / `PBS-DTPA` containing **`1.0 mM` TCEP** (reduces any disulfide dimers to free C-terminal `-SH`) to `1.0 mM` ($1.97\text{ mg/mL}$).
   - Verify exact concentration by UV absorbance at $280\text{ nm}$ (2 Trp residues $\implies \varepsilon_{280} = 11{,}000\text{ M}^{-1}\text{cm}^{-1}$). Aliquot in amber tubes and store at `-80 °C`.
3. **DNA Target Stock (`oligo(dT)150` OR Calf Thymus DNA):**
   - **Option A — Preferred (`IDT oligo(dT)150`):** Reconstitute in `PBS-DTPA` (pH 7.4) to `1.0 mg/mL` ($\approx 22\,\mu\text{M}$ strand / $3.3\text{ mM}$ thymidine nucleotide), verified by NanoDrop `A260` ($1\text{ A}_{260} \approx 33\,\mu\text{g/mL}$ ssDNA). Working concentration in reaction: **`40 µg/mL`** (`10 µg` DNA per `250 µL` reaction — plenty for both LC-MS/MS and ELISA!).
   - **Option B — Natural dsDNA (`Sigma D1501` Calf Thymus DNA):** Dissolve at `2.0 mg/mL` in `PBS-DTPA` by **gentle overnight end-over-end rotation at `4 °C`** (NEVER sonicate or vigorously vortex, which shears DNA). Verify `A260/A280` is `1.80–1.95`. Working concentration: **`40 µg/mL`** (`10 µg` per `250 µL` reaction).
   - *Dark Rule:* Wrap all DNA stock tubes in aluminum foil immediately and store at `-20 °C` in single-use aliquots.
4. **Initiator Option 1 (Primary Recommended — Steady-State Enzymatic `HRP + H2O2`):**
   - **HRP Stock (`100 µM`):** Dissolve `Sigma P8375` in cold `PBS-DTPA` (pH 7.4). Measure exact heme concentration at `403 nm` ($\varepsilon_{403} = 102\text{ mM}^{-1}\text{cm}^{-1}$). Aliquot and store at `-20 °C`. Working concentration in reaction: **`2.0 µM`**.
   - **$\text{H}_2\text{O}_2$ Working Stock (`25 mM`):** Prepare **FRESH DAILY** by diluting `Sigma 216763` (30%, $\approx 9.8\text{ M}$) in cold Milli-Q water. Measure exact concentration spectrophotometrically at **`240 nm`** ($\varepsilon_{240} = 43.6\text{ M}^{-1}\text{cm}^{-1}$; a `25 mM` solution gives $A_{240} = 1.090$ in a $1\text{ cm}$ quartz cuvette). Keep on ice in amber tube.
5. **Initiator Option 2 (Alternative Chemical Oxidant — `SIN-1` OR Stabilized `ONOO-`):**
   - **SIN-1 (`Cayman 82220`, `25 mM` stock):** Dissolve powder in ice-cold **`10 mM HCl`** (acid stabilizes SIN-1 against premature decomposition) immediately before use. Working concentration: **`500 µM`** (`5 µL` injected into `250 µL` `PBS-DTPA` pH 7.4; verify final pH stays `7.35–7.45`). **NEVER use HEPES buffer!**
   - **Stabilized $\text{ONOO}^-$ (`EMD Millipore 516620`, optional bolus):** Thaw aliquot on ice; dilute `1:100` in cold `0.1 M NaOH` and measure exact concentration at **`302 nm`** ($\varepsilon_{302} = 1670\text{ M}^{-1}\text{cm}^{-1}$). Deliver as 5 bolus injections of `100 µM` every `5 min` with matching pH neutralization check (`PBS` strength increased to `50 mM` phosphate if using alkaline $\text{ONOO}^-$).
6. **Auxiliary Control & Readout Stocks:**
   - **Potassium Sorbate (`Sigma 359769`, `150 mM`):** Dissolve $225.3\text{ mg}$ in $10\text{ mL}$ `PBS-DTPA`. Working concentration: **`1.5 mM`** (`2.5 µL` per `250 µL`).
   - **DBAS (`sc-210717`, `10 mM`):** Dissolve $4.38\text{ mg}$ in $1.0\text{ mL}$ Milli-Q water (sonicate gently if needed; wrap in foil). Working concentration for Readout C: **`200 µM`–`1.0 mM`**.
   - **N-Acetyl-L-tryptophan (`Sigma A6376`, `10 mM`):** Dissolve in `PBS-DTPA`. Working concentration for `CTRL-MOBILE`: **`500 µM`**.
   - **Linoleic Acid (`Sigma L1376`, `50 mM`):** Dissolve in degassed ethanol (`CTRL-PUFA` working concentration: **`500 µM`**, $1\%$ final ethanol; match $1\%$ ethanol in paired control if comparing directly).
   - **Reaction Quench Cocktail (`25×`):** `50 mM` potassium sorbate + `12,500 U/mL` bovine liver catalase + `250 mM` L-methionine in `PBS-DTPA` (prepared fresh on ice; `10 µL` added to `250 µL` reaction immediately terminates $\text{H}_2\text{O}_2$, triplet carbonyls, and residual peroxides).

### 6.2 Planar Chiral Peptide Monolayer Immobilization (Choose Route A or Route B)

#### Route A (Primary Gold Standard — Planar Gold-Chip Thiol SAM, `Sigma 643246`)
1. **Chip Dicing:** Wearing nitrile gloves, scribe the uncoated glass back of a `Sigma 643246` gold-coated microscope slide (`75 × 25 mm`) with a diamond scribe into exact **`6.0 mm × 6.0 mm` square chips** ($\ge 48$ chips/slide). Never touch the gold face; handle strictly by the edges with PTFE/ceramic forceps.
2. **Surface Cleaning (No Piranha Required):** Sonicate chips sequentially for `5 min` each in: (i) acetone, (ii) isopropanol, (iii) 200-proof anhydrous ethanol, then rinse thoroughly with Milli-Q water and dry under a gentle stream of UHP $\text{N}_2$. If a UV-ozone cleaner is available, treat for `10 min` followed by a `20 min` immersion in 200-proof ethanol to reduce any surface gold oxide back to metallic `Au(0)`.
3. **Self-Assembled Monolayer (SAM) Formation:**
   - Dilute `Peptide-L` (or `Peptide-D` for enantiomer control) to **`100 µM`** in degassed $50\%$ ethanol / `PBS-DTPA` (`+ 0.5 mM` TCEP).
   - Place cleaned chips gold-side-up in glass Petri dishes or 48-well polypropylene plates, cover each chip with `200 µL` peptide solution, flush headspace briefly with $\text{N}_2$, wrap tightly in Parafilm and aluminum foil, and incubate **`16–18 hours` at `22 °C`** (room temperature, stationary).
4. **Rinsing & Verification:**
   - Remove chips with PTFE forceps, rinse gently `3×` with $50\%$ ethanol/water, then `3×` with `PBS-DTPA` (never let chips dry out completely once hydrated if using immediately; or dry gently with $\text{N}_2$ and store under $\text{N}_2$ at `4 °C` in the dark for up to 72 h).
   - **Quick Surface QC (2 sacrificial chips per batch):** Confirm peptide grafting via (a) **water contact angle** (bare cleaned Au $< 30^\circ$; peptide-coated Au shifts reproducibly to $45\text{–}65^\circ$) and/or (b) **BCA / Micro-Bradford or Trp fluorescence wash test** confirming zero unbound peptide leaches into the final rinse buffer.

#### Route B (Zero-Cutting Bench Alternative — `Thermo Pierce 15150` Maleimide Strip Wells)
*Use if the lab prefers zero glass dicing.*
1. Wash `Pierce 15150` Maleimide-activated flat-bottom strip wells `3×` with `200 µL` `PBS-DTPA` (pH `7.2`).
2. Add `100 µL` of **`50 µM`** `Peptide-L` (or `Peptide-D`) in `PBS-DTPA` (`+ 0.5 mM` TCEP, pH `7.2`) per well. Incubate **`2 hours` at `22 °C`** in darkness on a gentle orbital shaker (`100 rpm`).
3. Aspirate and wash `3×` with `200 µL` `PBS-DTPA`.
4. Quench unreacted maleimide sites by adding `200 µL` of **`10 mM` L-cysteine** in `PBS-DTPA` for `1 hour` at `22 °C`. Wash `5×` with `200 µL` `PBS-DTPA`.
5. Break apart individual flat-bottom wells (or trim cleanly) and seat each well flat at the bottom of a gas-tight reaction vial (or clamp a gas-tight PTFE/silicone septum mat over each 8-well strip) so the coated bottom remains strictly horizontal ($+\hat{\mathbf{z}}$).

#### Spherical Geometric Control Preparation (`CTRL-SPHERE`, `Thermo Pierce 26196`)
- Hydrate `100 mg` dry `Pierce NHS-Activated Agarose` (`26196`) in `1.0 mL` `PBS-DTPA` (pH `7.4`) containing `200 µM` of free-amine `Peptide-L` (ordered without N-terminal acetylation, OR couple `Peptide-L` via its two Lys $\varepsilon$-amines), rotate end-over-end `2 h` at `22 °C`, quench with `1 M` Tris-HCl (pH `7.4`, `30 min`), and wash `5×` with `PBS-DTPA`. Dispense `25 µL` settled bead slurry per `250 µL` reaction.

---

## 7. Microliter Headspace Assembly & Zero-Waste $^{17}\text{O}_2$ Equilibration

### 7.1 Vial Assembly (`250 µL` Liquid + `250 µL` Gas Headspace = `500 µL` Free Volume)
1. **Work under dim red safelight (`> 620 nm`) from this step onward.**
2. Insert one clean, dry **non-magnetic virgin PTFE spacer cylinder** ($9.0\text{ mm}$ OD $\times 18\text{ mm}$ H, flat top face) into the bottom of each labeled `2 mL` amber glass screw vial (`Agilent 5183-4433`). Verify with water calibration on 3 test vials that the remaining empty volume above the PTFE spacer is **`500 ± 15 µL`**.
3. Using **PTFE/ceramic forceps**, place ONE `Peptide-L` (or `Peptide-D`) `6 × 6 mm` gold chip **gold-side UP and strictly flat** on top of the PTFE spacer.
4. Pipette **`240 µL`** of chilled reaction master mix (`PBS-DTPA` pH 7.4 + **`40 µg/mL` DNA** + **`2.0 µM` HRP** [or buffer only if using SIN-1]; plus `1.5 mM` potassium sorbate ONLY in `CTRL-QUENCH` vials) gently down the glass wall so the chip stays flat and submerged. *(Final volume becomes `250 µL` once `10 µL` total oxidant is injected.)*
5. Seal each vial tightly with a **new, unpierced 9 mm PTFE/silicone septum screw cap (`Agilent 5182-0720`)**.

### 7.2 Step-by-Step Headspace Gas Purge & $^{17}\text{O}_2$ Loading
*Total $^{17}\text{O}_2$ gas budget: `0.50 mL` per isotope vial $\times 32$ vials = **`16.0 mL`** actual gas consumed ($< 0.1\text{ L}$ including dead-space flushing).*

1. **Step 1 — Anoxic $\text{N}_2$ Strip (All Vials):**
   - Connect a UHP $\text{N}_2$ line (low pressure, `2–3 psi`, regulated to `10 mL/min`) to a 25G stainless/PTFE inlet needle.
   - Pierce the septum of each vial with BOTH the $\text{N}_2$ inlet needle (tip positioned in the headspace, `3 mm` above the liquid surface — do NOT bubble violently or dislodge the chip!) and a 25G vent needle.
   - Purge gently for **`90 seconds`** (replaces headspace $> 50\times$ and strips dissolved atmospheric $^{16}\text{O}_2$ to `< 0.2 mg/L`).
   - Remove the **vent needle FIRST**, then remove the $\text{N}_2$ inlet needle `1 second` later (leaves slight positive $\text{N}_2$ pressure so ambient air cannot leak in).
   - *`CTRL-ANOXIC` vials stop here — proceed straight to Section 8.*
2. **Step 2 — $^{16}\text{O}_2$ or $^{17}\text{O}_2$ Charging (Zero-Waste Gastight Syringe Method):**
   - Fit the $^{17}\text{O}_2$ lecture bottle (`OLM-213-70-PK`) with an oil-free micro-regulator terminating in a **zero-dead-volume septum sampling port** (pressurized to only `3–5 psi` above ambient). Use a **dedicated** `250 µL` Hamilton #1725 gastight syringe (`PN 81165`) labeled `17O2 ONLY` (and a separate `#1725` syringe labeled `16O2 ONLY` for Arms A & B).
   - Flush the syringe barrel `2×` with `250 µL` of target gas before drawing.
   - **Injection 1 (Headspace Displacement):** Insert a 25G vent needle into the vial septum, slowly inject `250 µL` of $^{16}\text{O}_2$ (Arms A/B) or $^{17}\text{O}_2$ (Arms C/D) directly into the `250 µL` headspace over `10 s`, then withdraw the syringe. Repeat a second `250 µL` flush with the vent needle in place (`500 µL` total = $2\times$ headspace exchange $\implies > 86\%$ pure $\text{O}_2$ replacement).
   - **Final Pressurization Seal:** Remove the vent needle FIRST, inject a final `50 µL` top-off (`+0.2 atm` slight overpressure to guarantee zero inward air leakage), and withdraw the gastight syringe cleanly.
   - *(Optional Ultra-High Purity Variant: If a Schlenk vacuum/gas manifold is available, perform 3 gentle freeze-pump-thaw cycles on the buffer prior to assembly or evacuate the headspace briefly to `50 mbar` and backfill to `1.05 atm` directly from the $^{17}\text{O}_2$ manifold—reducing $\text{O}_2$ purity uncertainty to `< 1%` while consuming `< 25 mL` total $^{17}\text{O}_2$.)*
3. **Step 3 — Dissolved-Gas Equilibration:**
   - Place the sealed amber vials upright in the acrylic holder and rock gently (`60 rpm`, strictly horizontal without tipping chips) for **`10 minutes` at `37.0 °C`** in darkness so dissolved $\text{O}_2$ equilibrates with the $1\text{ atm}$ headspace (`[O2]aq ≈ 1.0 mM`).
4. **Record CoA Isotopic Enrichment:** Copy the exact lot number and certified $^{17}\text{O}$ atom-% (`70%` or `90%`) from the CIL Certificate of Analysis into `01_run_metadata_log.csv`. *(Note: at `70%` atom enrichment, $1 - 0.30^2 = \mathbf{91.0\%}$ of $\text{O}_2$ molecules contain at least one $I = 5/2$ $^{17}\text{O}$ nucleus; at `90%`, $1 - 0.10^2 = \mathbf{99.0\%}$.)*

---

## 8. Chronological Bench Execution Protocol (Stage 1A $\to$ Stage 1B)

### 8.1 Stage 1A — Mandatory Pre-Gate Validation (Air / $^{16}\text{O}_2$ Only; DO NOT Open $^{17}\text{O}_2$)
Run 1 pilot day (`22` vials total, **zero $^{17}\text{O}_2$ consumed**):
- `4×` Arm A (`Peptide-L` + $^{16}\text{O}_2$ + `+50 µT`)
- `4×` Arm B (`Peptide-L` + $^{16}\text{O}_2$ + `-50 µT`)
- `4×` `CTRL-SHAM` (`Peptide-L` + $^{16}\text{O}_2$ + `0 µT` bifilar sham)
- `4×` `CTRL-QUENCH` (`Peptide-L` + $^{16}\text{O}_2$ + `+50 µT` + `1.5 mM` potassium sorbate)
- `3×` `CTRL-BLANK` (no oxidant, dark)
- `3×` DBAS Kinetic Check vials (`+ 200 µM` DBAS for real-time photon counting)

**GO / NO-GO GATE TO PROCEED TO STAGE 1B:**
- [ ] Dark-CPD (or DBAS AUC) signal in Arm A is **$\ge 10\times$** `CTRL-BLANK` (`S/N >= 10`).
- [ ] Within-arm replicate **$\text{CV} \le 2.0\%$** (target $\le 1.6\%$).
- [ ] `CTRL-QUENCH` (`1.5 mM` sorbate) suppresses signal by **$\ge 70\%$**.
- [ ] Temperature across all field modes stayed within **`37.0 ± 0.2 °C`** ($\Delta T < 0.1^\circ\text{C}$).
- *If ANY gate fails, STOP and consult Section 10 (Troubleshooting) before touching the $^{17}\text{O}_2$ cylinder!*

### 8.2 Stage 1B — Full Double-Blinded Production Run (8 Sequential Blocks $\times$ 8 Vials = 64 Core Runs + Controls)

Execute each 8-vial block strictly following this minute-by-minute schedule under dim red safelight:

| Elapsed Time | Action | Critical Check |
| :--- | :--- | :--- |
| **`t = -15 min`** | Blinding Officer sets switch box to the block's masked mode (`MODE-P`, `MODE-Q`, or `MODE-R`) and confirms current stability on `Rigol DP832`. Confirm water-jacketed acrylic block temperature = **`37.0 ± 0.2 °C`**. | Log start timestamp, block ID, masked mode code, and current (mA). |
| **`t = -10 min`** | Place the 8 gas-equilibrated amber vials upright in slots `1–8` of the central acrylic block inside the dark Helmholtz enclosure. Close the light-tight lid. | Verify every chip sits **flat face-up** before closing lid. |
| **`t = 0 min`** | **Initiation Injection #1:** Working quickly under dim red safelight (opening only the small syringe port, keeping coil energized!), pierce each septum with a calibrated `10 µL` Hamilton syringe and inject **`2.5 µL` of fresh `25 mM` $\text{H}_2\text{O}_2$** (`250 µM` final per pulse). Gently swirl block horizontally for `3 s` (do NOT invert). Close light-tight lid. *(Alternative SIN-1 route: inject single `5.0 µL` of `25 mM` SIN-1 in `10 mM` HCl [`500 µM` final], then skip injections #2–#4 and incubate `120 min` uninterrupted.)* | Wipe syringe needle with Milli-Q water between vials; inject `2.5 µL` `PBS-DTPA` into `CTRL-BLANK` vials. |
| **`t = 15 min`** | **Initiation Injection #2 (`HRP/H2O2` route):** Inject **`2.5 µL` of `25 mM` $\text{H}_2\text{O}_2$** into each active vial; close lid. | Maintain coil power continuously. |
| **`t = 30 min`** | **Initiation Injection #3 (`HRP/H2O2` route):** Inject **`2.5 µL` of `25 mM` $\text{H}_2\text{O}_2$**; close lid. | Check temperature readout (`37.0 ± 0.2 °C`). |
| **`t = 45 min`** | **Initiation Injection #4 (`HRP/H2O2` route):** Inject **`2.5 µL` of `25 mM` $\text{H}_2\text{O}_2$** (`1.0 mM` cumulative $\text{H}_2\text{O}_2$); close lid. | Incubate undisturbed for final `45 min` to allow slow dioxetane thermolysis & triplet transfer to complete. |
| **`t = 90 min`** *(or `120 min` for SIN-1)* | **Termination / Quench:** Inject **`10 µL` of `25×` Reaction Quench Cocktail** (`50 mM` sorbate + `12,500 U/mL` catalase + `250 mM` methionine) through the septum of each vial. Swirl gently `5 s`, wait `2 min` in darkness, then power down coil and remove vials into a chilled (`4 °C`) aluminum-foil-wrapped rack. | Log exact end time and end temperature. |
| **`t = 95 min`** | **DNA & NFK Recovery (Strictly in Darkness):** Uncap vials under red safelight. Pipette `220 µL` supernatant into a pre-labeled amber `1.5 mL` microcentrifuge tube (`Tube-DNA`). Add **`100 µL` of `0.5 M NaCl` in `PBS-DTPA`** onto the gold chip, incubate `5 min` at RT with gentle tapping to desorb electrostatically tethered DNA, and pool this `100 µL` wash into `Tube-DNA` (`320 µL` total). *(Reserve `50 µL` aliquot of supernatant into `Tube-NFK` if quantifying soluble/cleaved NFK; alternatively digest/elute chip-bound peptide for LC-MS NFK.)* | Keep all tubes foil-wrapped on ice; snap-freeze at `-80 °C` if not analyzing same day. |
| **`t = 110 min`** | **DNA Cleanup (Mandatory Before ELISA or LC-MS):** Add `32 µL` (`0.1 vol`) `3 M` sodium acetate (pH 5.2) + `880 µL` (`2.5 vol`) ice-cold `100%` ethanol (`+ 1 µL` glycogen carrier if using `oligo(dT)150`), incubate `-20 °C` for `30 min`, centrifuge `16,000 × g` for `15 min` at `4 °C`, wash pellet `2×` with cold `70%` ethanol, air-dry `5 min` in darkness, and resuspend in **`50 µL` Milli-Q water** (quantify recovery by NanoDrop `A260`; expect `70–90%` recovery, i.e., `140–180 ng/µL`). | Store resuspended DNA in amber tubes at `-80 °C` until randomized analytical batching. |

---

## 9. Standardized Analytical Readout Protocols

> **Which Readout Should the Lab Use?**
> - **Best (Primary Manuscript Readout):** Run **Readout A (LC-MS/MS)** for absolute `dT<>pT` CPD and `NFK` quantification (achieves `< 1.6%` technical CV).
> - **Turnkey Bench Alternative (Any Molecular Biology Lab Worldwide):** Run **Readout B (Cosmo Bio `TDM-2` High-Sensitivity CPD ELISA)** paired with **Readout C (DBAS Triplet Chemiluminescence)** during Stage 1A.
> - **Critical Analytical Rule:** Randomize the injection/well order across ALL 4 arms within the same LC-MS batch or same ELISA plate so instrument drift cannot confound arm comparisons. Measure every sample in **technical duplicate** and average them into one biological replicate value per vial!

### 9.1 Readout A — LC-MS/MS Quantification of cis-syn `T<>T` Dark CPDs & `NFK` (Primary)
1. **Enzymatic Hydrolysis of Recovered DNA (`5.0 µg` per vial) to Nucleosides + `dT<>pT` Dinucleotide:**
   - Adjust `5.0 µg` purified DNA (`~30 µL`) to `50 µL` containing `30 mM` sodium acetate (pH `5.5`), `1 mM ZnSO4`, and **`2 U` Nuclease P1**; incubate **`2 hours` at `37 °C`** in darkness.
   - Add `10 µL` of `0.5 M` Tris-HCl (pH `8.5`), `10 mM MgCl2`, **`0.01 U` Phosphodiesterase I (snake venom)**, and **`2 U` Alkaline Phosphatase**; incubate **`2 hours` at `37 °C`** in darkness. *(Note: Because the cyclobutane ring links adjacent thymidines covalently, Nuclease P1 + phosphatase cleaves normal DNA to mononucleosides `dT`, `dA`, `dC`, `dG` while leaving the CPD intact as the `dT<>pT` dinucleotide monophosphate, formula $\text{C}_{20}\text{H}_{27}\text{N}_4\text{O}_{12}\text{P}$, exact mass `546.136 Da`.)*
   - Pass hydrolysate through a `3 kDa` molecular-weight cutoff ultrafiltration spin filter (`14,000 × g`, `10 min`) to remove enzymes; transfer filtrate to amber LC-MS autosampler vials (`Agilent 5188-6592`).
2. **Calibration Standards & Normalization:**
   - **CPD Standard Curve:** Prepare a 6-point serial dilution of UVC-irradiated `oligo(dT)150` (`0, 1, 5, 10, 25, 50 J/m²` at `254 nm` in a separate room, hydrolyzed identically) to establish linearity ($R^2 \ge 0.995$) and optimize MRM transitions locally on the facility's triple-quadrupole instrument (C18 column, `2 mM` ammonium formate / acetonitrile gradient).
   - **Internal Normalization:** Measure undamaged `2'-deoxythymidine (dT)` simultaneously via UV detector (`260 nm`) inline ahead of the MS source. Report primary endpoint as **`dCPD_per_1e6_dT`** (or calibrated relative `dT<>pT / dT` area ratio).
   - **NFK Co-Quantification:** Spike authentic **N'-formylkynurenine (`Sigma PHR8908` / `CAS 1022-31-7`, formula $\text{C}_{11}\text{H}_{12}\text{N}_2\text{O}_4$, exact mass `236.080 Da`)** into blank matrix across `1 nM – 10 µM` to construct a 6-point calibration curve and quantify NFK (and Trp conversion ratio `NFK / Trp`) from the digested/eluted peptide fraction.

### 9.2 Readout B — High-Sensitivity Anti-CPD (`TDM-2`) ELISA (Accessible Worldwide Alternative)
Follow the verified Cosmo Bio `NM-MA-K003` (Ver. 2 / Ver. 3) / `CAC-NM-DND-001` protocol verbatim:
1. **Strict DNA Concentration Normalization:** Dilute every purified DNA sample in PBS to **exact `0.4 µg/mL`** (or `2.0 µg/mL` if using `oligo(dT)150`, verified in duplicate on NanoDrop/Qubit so input DNA mass varies `< 1%` across wells!).
2. **Mandatory Thermal Denaturation (Critical for `TDM-2` Binding):** Heat DNA aliquots at **`100 °C` for `10 minutes`** on a dry heating block, then immediately snap-cool in a **crushed-ice bath for `15 minutes`** (keeps DNA single-stranded so `TDM-2` accesses every CPD epitope).
3. **UVC Positive-Control Calibration Curve (Mandatory on EVERY 96-Well Plate):** Prepare 6 standards (`0, 0.5, 1.0, 2.5, 5.0, 10.0 J/m²` UVC `254 nm` on the exact same DNA batch in a separate room), denatured identically, in duplicate on every plate.
4. **Plate Coating & Immunodetection:**
   - Pre-coat 96-well ELISA plates with protamine sulfate (included in `NM-MA-K003` kit), pipette **`50 µL/well`** (`20 ng` DNA/well) in **technical duplicate** across randomized well positions (include Arms A, B, C, D equally on the SAME plate!), and dry completely overnight at `37 °C` in darkness.
   - Wash `5×` with `150 µL/well` PBS-T (`0.05%` Tween-20). Block with `150 µL/well` `2%` FBS/PBS (`30 min`, `37 °C`).
   - Add `100 µL/well` **Anti-CPD mAb `TDM-2` (`1:100` kit working dilution)**; incubate `30 min` at `37 °C`. Wash `5×` with PBS-T.
   - Add `100 µL/well` **Biotin-Goat anti-mouse IgG (`1:1000`)**; incubate `30 min` at `37 °C`. Wash `5×` with PBS-T.
   - Add `100 µL/well` **HRP-Streptavidin (`1:10,000`)**; incubate `30 min` at `37 °C`. Wash `5×` with PBS-T and `1×` with citrate-phosphate buffer (pH `5.0`).
   - Add `100 µL/well` OPD/$\text{H}_2\text{O}_2$ substrate (or kit TMB substrate); incubate `30 min` at `37 °C` in darkness. Stop with `50 µL/well` `2 M H2SO4` and immediately read absorbance at **`492 nm`** (OPD) or **`450 nm`** (TMB).
5. **Quantification:** Fit the plate's UVC standard curve (4-parameter logistic or linear regression in the unsaturated range `A492 = 0.05–1.5`, $R^2 \ge 0.99$) and convert every well's absorbance to **`CPD_UVC_equiv_J_m2`**.

### 9.3 Readout C — DBAS Triplet-Sensitized Chemiluminescence Kinetics (Immediate Triplet Confirmation)
1. Prepare reactions identically to Sections 7–8, adding **`200 µM` to `1.0 mM` DBAS (`sc-210717`)** to the buffer prior to oxidant injection (DNA omitted or retained; white `Corning 3917` microplates for air-equilibrated Stage 1A screening, or clear-bottom amber-masked vials coupled to a cooled PMT photon counter for headspace runs).
2. Immediately upon $\text{H}_2\text{O}_2$ (or SIN-1) addition, record photon counts continuously at **`1 s` integration intervals for `90 minutes`** at `37.0 °C` in total darkness (emission peak $\sim 430\text{ nm}$).
3. Subtract the mean buffer+DBAS dark count rate and integrate total luminescence **`DBAS_AUC_counts`** from $t = 0$ to $t = 90\text{ min}$. Confirm that `1.5 mM` potassium sorbate (`CTRL-QUENCH`) quenches `DBAS_AUC_counts` by `>= 70%`.

---

## 10. Quality Control Gates & Troubleshooting Matrix

### 10.1 Mandatory Run-Level QC Checklist (Must Be Logged in Delivery Package)

| QC Gate | Metric | Pass Criterion | Action if Failed |
| :--- | :--- | :--- | :--- |
| **QC-1** | Dark Blank Background (`CTRL-BLANK`) | $< 5\%$ of Arm A mean (`S/N >= 10`) | Reject block; audit darkroom for light leaks & verify DNA stock wasn't UV-exposed |
| **QC-2** | Technical Precision (Duplicate CV) | Duplicate CV $\le 1.6\%$ (Stage 1A $\le 2.0\%$) | Check pipetting precision, DNA normalization (`A260`), and LC-MS/ELISA plate uniformity |
| **QC-3** | Thermal Matching Across Field States | $37.0 \pm 0.2^\circ\text{C}$; $|\bar{T}_{+50} - \bar{T}_{-50}| < 0.1^\circ\text{C}$ | Increase water-bath flow rate; verify bifilar coil symmetry; repeat block |
| **QC-4** | Static Magnetic Field Accuracy | $|B_z \mp 50.0| \le 0.5\,\mu\text{T}$; $|B_x|, |B_y| < 0.5\,\mu\text{T}$ | Re-zero shield/cancellation coils; check for nearby ferromagnetic objects |
| **QC-5** | Sham Coil Residual Field | $|B_{\text{total}}| < 0.3\,\mu\text{T}$ at full current $I_{+50}$ | Inspect bifilar coil connections for asymmetric lead loops |
| **QC-6** | Triplet Mechanism Verification (`CTRL-QUENCH`) | $\ge 70\%$ signal suppression with `1.5 mM` sorbate | Verify oxidant chemistry (check $\text{H}_2\text{O}_2$ `A240` & DTPA chelation) |
| **QC-7** | Standard Curve Linearity | $R^2 \ge 0.990$ across calibration range | Re-run calibration plate/batch before reporting unknown concentrations |
| **QC-8** | Blinding Integrity | `06_blinding_key_SEALED.csv` unopened until PI receipt | Document any accidental unblinding explicitly; do NOT silently exclude runs |

### 10.2 Practical Troubleshooting Guide

| Observed Problem | Most Likely Cause | Immediate Fix |
| :--- | :--- | :--- |
| **High CPDs in `CTRL-BLANK` (no oxidant)** | Stray fluorescent/daylight exposure during DNA prep or drying | Test fresh foil-wrapped DNA aliquot; tape all instrument LEDs; work strictly under `> 620 nm` red LED |
| **Weak or Zero Dark-CPD Signal in Stage 1A** | (a) Using HEPES with SIN-1; (b) degraded $\text{H}_2\text{O}_2$ or HRP; (c) DNA didn't desorb from cationic peptide chip | (a) Switch strictly to `PBS-DTPA`; (b) verify $\text{H}_2\text{O}_2$ at `240 nm` & HRP at `403 nm`; (c) verify DNA recovery by NanoDrop `A260` after `0.5 M NaCl` wash |
| **High Replicate-to-Replicate CV ($> 2.5\%$)** | Uneven gold chip SAM density, chipped/tilted gold chips, or uneven DNA loading onto ELISA plate | Inspect chips visually for flat orientation; normalize every sample to exact `A260` before ELISA/LC-MS; switch to `oligo(dT)150` (lower viscosity than CT-DNA) |
| **Apparent Signal in `CTRL-SHAM` Equal to `+50 µT`** | Thermal heating artifact OR ferromagnetic contamination in rack/pipette | Measure temperature inside vial with fiber-optic probe; replace metallic stand with acrylic; verify bifilar winding |
| **No Magnetic Difference in Both $^{16}\text{O}_2$ AND $^{17}\text{O}_2$** | (a) Free peptide leached off chip into solution; (b) chips flipped/tilted; (c) genuine scientific falsification of C1! | First check peptide immobilization (contact angle & rinse absorbance) and `CTRL-QUENCH`; if all QC-1 through QC-8 PASS, **report the clean negative result faithfully** — a clean falsification is equally publishable! |

---

## 11. Required Data Delivery Package (Exact File & CSV Schema)

Transmit one compressed archive named **`Tier1_Delivery_<LabID>_<YYYYMMDD>.zip`** containing files `01` through `05` FIRST. Transmit **`06_blinding_key_SEALED.csv`** in a **separate email/message ONLY after the Principal Investigator confirms receipt** of the blinded data package.

### 11.1 Required Directory Structure
```text
Tier1_Delivery_<LabID>_<YYYYMMDD>.zip
├── 01_run_metadata_log.csv
├── 02_primary_readout_results.csv
├── 03_magnetic_temperature_telemetry.csv
├── 04_raw_instrument_exports/
│   ├── lcms_raw_peak_areas.csv          (if Readout A)
│   ├── elisa_plate1_raw_A492.csv        (if Readout B)
│   ├── elisa_plate2_raw_A492.csv        (if Readout B)
│   └── dbas_kinetic_traces/             (if Readout C: one CSV per vial)
├── 05_coa_and_bench_photos/
│   ├── CIL_17O2_CoA.pdf                 (showing exact 17O atom-%)
│   ├── Peptide_L_and_D_HPLC_MS_CoA.pdf
│   ├── coil_setup_photo_with_axes.jpg
│   └── lab_deviations_notes.txt         (even if "None")
└── [SENT SEPARATELY AFTER PI RECEIPT]: 06_blinding_key_SEALED.csv
```

### 11.2 Exact Column Schema — `01_run_metadata_log.csv` (Blinded)
*UTF-8 CSV, comma-separated, decimal point `.`, missing values written as `NA` (never blank).*

```csv
sample_id,stage,block_id,slot_num,run_date_iso,operator_initials,substrate_route,peptide_code,dna_type,dna_ug_recovered,initiator_type,gas_code,mode_code,rf_code,temp_start_C,temp_end_C,incubation_min,chip_flat_verified,qc_flag,notes
DCQ-001,1B,B01,1,2026-06-15,JM,Au_Chip_SAM,PEP_ALPHA,oligo_dT150,8.42,HRP_H2O2,GAS_1,MODE_P,NONE,37.02,37.05,90,YES,PASS,None
DCQ-002,1B,B01,2,2026-06-15,JM,Au_Chip_SAM,PEP_ALPHA,oligo_dT150,8.38,HRP_H2O2,GAS_2,MODE_P,NONE,37.02,37.05,90,YES,PASS,None
```

### 11.3 Exact Column Schema — `02_primary_readout_results.csv` (Blinded)
*Include all columns; put `NA` for readout modalities not executed.*

```csv
sample_id,assay_batch_id,readout_primary,lcms_dCPD_rep1,lcms_dCPD_rep2,lcms_dCPD_mean,lcms_dCPD_unit,lcms_NFK_mean_uM,elisa_A492_rep1,elisa_A492_rep2,elisa_CPD_UVC_equiv_Jm2,elisa_std_R2,dbas_AUC_counts,tech_cv_pct,analyst_qc_flag
DCQ-001,LCMS_01,LCMS_dCPD,14.82,14.96,14.89,dCPD_per_1e6_dT,1.42,NA,NA,NA,NA,NA,0.67,PASS
DCQ-002,LCMS_01,LCMS_dCPD,14.15,14.27,14.21,dCPD_per_1e6_dT,1.35,NA,NA,NA,NA,NA,0.60,PASS
```

### 11.4 Exact Column Schema — `03_magnetic_temperature_telemetry.csv`
```csv
block_id,mode_code,timestamp_iso,slot_num,Bx_uT,By_uT,Bz_uT,B_total_uT,coil_current_mA,rf_freq_MHz,rf_B1_peak_uT,temp_C,magnetometer_model
B01,MODE_P,2026-06-15T10:00:00Z,1,0.12,-0.08,50.04,50.04,83.42,0.0,0.0,37.02,FLC3-70
```

### 11.5 Exact Column Schema — `06_blinding_key_SEALED.csv` (Held by Blinding Officer Until Unblinding)
```csv
sample_id,true_arm,true_peptide,true_gas,gas_17O_atom_pct,true_B0_uT,true_coil_mode,true_rf_condition
DCQ-001,Arm_A,Peptide_L,16O2,0.038,50.0,ACTIVE_POS,NONE
DCQ-002,Arm_C,Peptide_L,17O2,70.2,50.0,ACTIVE_POS,NONE
```

---

## 12. Pre-Registered Statistical Formula & Pass/Falsification Scorecard

### 12.1 Primary 4-Arm Difference-in-Differences (DiD) Calculation
Once unblinded, let $Y_{i}$ denote the primary dark-CPD readout for each independent replicate $i = 1, \dots, n$ ($n = 16$) in Arms **A** ($^{16}\text{O}_2, +50\,\mu\text{T}$), **B** ($^{16}\text{O}_2, -50\,\mu\text{T}$), **C** ($^{17}\text{O}_2, +50\,\mu\text{T}$), and **D** ($^{17}\text{O}_2, -50\,\mu\text{T}$).

1. **Within-Isotope Polarity Contrasts (%):**
   $$C_{16\text{O}} = 100 \times \frac{\bar{Y}_A - \bar{Y}_B}{\tfrac{1}{2}(\bar{Y}_A + \bar{Y}_B)}, \qquad C_{17\text{O}} = 100 \times \frac{\bar{Y}_C - \bar{Y}_D}{\tfrac{1}{2}(\bar{Y}_C + \bar{Y}_D)}$$
2. **4-Arm Difference-in-Differences (DiD) Interaction Estimator:**
   $$\Delta_{\text{DiD}} = C_{16\text{O}} - C_{17\text{O}}, \qquad \text{Collapse Fraction (\%)} = 100 \times \left(1 - \frac{C_{17\text{O}}}{C_{16\text{O}}}\right)$$
3. **Exact Inference:** Fit the pre-registered OLS/Welch two-way interaction model $\ln(Y_i) = \beta_0 + \beta_1 \mathbf{1}_{\text{Pos}} + \beta_2 \mathbf{1}_{^{16}\text{O}_2} + \beta_3 (\mathbf{1}_{\text{Pos}} \times \mathbf{1}_{^{16}\text{O}_2}) + \gamma_{\text{block}} + \varepsilon_i$ (two-sided test on $\beta_3$, $\alpha = 0.01$, $df = 4(n-1) = 60$, reporting $99\%$ confidence interval and exact $p$-value). Because $\text{Var}\big((A-B)-(C-D)\big) = 4\sigma^2/n = 2\times(2\sigma^2/n)$, the 4-arm DiD MDE at $\alpha = 0.01$ and $80\%$ power is **`2.806%`** (asymptotic ratio $\sqrt{2} = 1.4142\times$ the 2-arm MDE of `2.039%`), giving **`99.95%` power** to detect the predicted `+4.837%` effect.

### 12.2 Pre-Registered Pass / Falsification Scorecard (Verbatim from Manuscript Table D3)

| Criterion | Domain | **PASS Condition** | **FALSIFICATION Condition** | *In Silico* Prediction |
| :---: | :--- | :--- | :--- | :--- |
| **C1** | Quantum Spin-Sorting & Isotope Kill-Switch (Tier 1) | Cell-free Trp-peptide + DNA $^{16}\text{O}_2$ polarity contrast **$\ge +2.0\%$ ($p < 0.01$)** AND **$\ge 85\%$ collapse** under $^{17}\text{O}_2$ or D-Trp chiral inversion. | Contrast **$< +1.0\%$** in $^{16}\text{O}_2$ OR persistent **$> 0.5\%$** contrast in $^{17}\text{O}_2$ / achiral control (falsifies F-pair CISS spin-sorting). | `+4.84%` ($^{16}\text{O}$) $\to$ `+0.06%` ($^{17}\text{O}$, `5 mT`) / `0.00%` ($\chi = 0^\circ$) |
| **C2** | Larmor RF Quantum Coherence Gate (Optional Tier 1b) | Orthogonal `1.401 MHz` RF at $B_1 = 30\,\mu\text{T}$ suppresses polarity contrast by **$\ge 60\%$ ($p < 0.01$)** while parallel sham ($B_1 \parallel B_0$) & off-res (`2.80 MHz`) retain **$\ge 85\%$**. | Equal suppression under parallel sham (thermal artifact) OR zero suppression at $B_1 = 30\,\mu\text{T}$ orthogonal (rules out radical-pair coherence). | `82.9%` suppression (`30 µT` ortho) vs. `0.0%` (parallel sham) & `-4.7%` (`2.80 MHz`) |

---

## Appendix A: Printable Bench Run Sheet (Fill In Per Block)

| Field | Entry |
| :--- | :--- |
| **Lab ID / Institution / Date** | `________________________` / `YYYY-MM-DD` |
| **Bench Operator / Blinding Officer** | `________________________` / `________________________` |
| **Block ID (`B01–B08`) & Masked Mode (`MODE_P/Q/R`)** | `________` / `________` |
| **Substrate Route & Lot #** | `[ ] Au-Chip SAM (643246)` `[ ] Maleimide (15150)` Lot: `________` |
| **$^{17}\text{O}_2$ Lot # & CoA Atom-%** | Lot: `________________` Atom-%: `______ %` |
| **Fluxgate Pre-Run Reading (Slot 1 & Slot 8)** | $B_x$: `_____` $B_y$: `_____` $B_z$: `_____ µT` \| Current: `_____ mA` |
| **Temperature (`t=0` / `t=45` / `t=90 min`)** | `_____ °C` / `_____ °C` / `_____ °C` *(must stay `37.0 ± 0.2 °C`)* |
| **All 8 Chips Verified Flat Face-Up?** | `[ ] YES` `[ ] NO (specify slot & flag in CSV)` |
| **Darkroom Red Safelight Only? Zero Light Leaks?** | `[ ] YES` `[ ] Deviation logged` |
| **Initiator Calibration Check** | $\text{H}_2\text{O}_2$ $A_{240}$ = `______` (`mM`: `____`) \| HRP $A_{403}$ = `______` |

---

## Appendix B: Turnkey Python QC & 4-Arm DiD Analysis Script

Save as `analyze_tier1_results.py` and execute after unblinding (`python3 analyze_tier1_results.py`) to compute all QC checks, the 4-arm DiD statistic, 99% confidence interval, exact $p$-value, and Criterion `C1` verdict automatically.

```python
#!/usr/bin/env python3
"""
Turnkey QC & Pre-Registered 4-Arm DiD Analysis Script for SOP-DCQ-T1-v1.0.
Usage:
    python3 analyze_tier1_results.py \
        --meta 01_run_metadata_log.csv \
        --readout 02_primary_readout_results.csv \
        --key 06_blinding_key_SEALED.csv \
        --col lcms_dCPD_mean
"""
import argparse
import numpy as np
import pandas as pd
from scipy import stats


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--meta", required=True)
    ap.add_argument("--readout", required=True)
    ap.add_argument("--key", required=True)
    ap.add_argument("--col", default="lcms_dCPD_mean",
                    help="Primary readout column (lcms_dCPD_mean, elisa_CPD_UVC_equiv_Jm2, or dbas_AUC_counts)")
    args = ap.parse_args()

    meta = pd.read_csv(args.meta)
    ro = pd.read_csv(args.readout)
    key = pd.read_csv(args.key)

    df = meta.merge(ro, on="sample_id").merge(key, on="sample_id")
    df = df[(df["qc_flag"] == "PASS") & (df["analyst_qc_flag"] == "PASS")].copy()
    df[args.col] = pd.to_numeric(df[args.col], errors="coerce")
    df = df.dropna(subset=[args.col])

    # Summarize all arms and controls
    print("=== ARM & CONTROL SUMMARY ===")
    summary = df.groupby("true_arm")[args.col].agg(["count", "mean", "std"])
    summary["cv_pct"] = 100.0 * summary["std"] / summary["mean"]
    print(summary.to_string())

    # Extract core 4 arms
    arms = {k: df.loc[df["true_arm"] == k, args.col].to_numpy()
            for k in ["Arm_A", "Arm_B", "Arm_C", "Arm_D"]}
    for k, v in arms.items():
        if len(v) < 2:
            raise ValueError(f"Insufficient valid replicates in {k}: n={len(v)}")

    # Percentage polarity contrasts
    mA, mB, mC, mD = [np.mean(arms[k]) for k in ["Arm_A", "Arm_B", "Arm_C", "Arm_D"]]
    c16 = 100.0 * (mA - mB) / (0.5 * (mA + mB))
    c17 = 100.0 * (mC - mD) / (0.5 * (mC + mD))
    did_pct = c16 - c17
    collapse_pct = 100.0 * (1.0 - c17 / c16) if abs(c16) > 1e-9 else np.nan

    # Exact log-scale 4-arm DiD t-test (Welch / Satterthwaite df)
    lA, lB, lC, lD = [np.log(arms[k]) for k in ["Arm_A", "Arm_B", "Arm_C", "Arm_D"]]
    diff_log = (np.mean(lA) - np.mean(lB)) - (np.mean(lC) - np.mean(lD))
    vars_n = [np.var(x, ddof=1) / len(x) for x in (lA, lB, lC, lD)]
    se_log = np.sqrt(sum(vars_n))
    df_welch = (sum(vars_n) ** 2) / sum((v ** 2) / (len(x) - 1) for v, x in zip(vars_n, (lA, lB, lC, lD)))
    t_stat = diff_log / se_log
    p_val = 2.0 * stats.t.sf(abs(t_stat), df_welch)
    t_crit_99 = stats.t.ppf(0.995, df_welch)
    ci99_lo = 100.0 * (np.exp(diff_log - t_crit_99 * se_log) - 1.0)
    ci99_hi = 100.0 * (np.exp(diff_log + t_crit_99 * se_log) - 1.0)

    # Also test 16O2 polarity contrast alone
    se16 = np.sqrt(vars_n[0] + vars_n[1])
    df16 = ((vars_n[0] + vars_n[1]) ** 2) / ((vars_n[0] ** 2)/(len(lA)-1) + (vars_n[1] ** 2)/(len(lB)-1))
    p_16 = 2.0 * stats.t.sf(abs((np.mean(lA) - np.mean(lB)) / se16), df16)

    print("\n=== PRE-REGISTERED 4-ARM DiD RESULTS (CRITERION C1) ===")
    print(f"16O2 Polarity Contrast (Arm A vs B): {c16:+.3f}%  (two-sided p = {p_16:.4e})")
    print(f"17O2 Polarity Contrast (Arm C vs D): {c17:+.3f}%")
    print(f"4-Arm DiD Interaction (C16 - C17):   {did_pct:+.3f}%  (99% CI: [{ci99_lo:+.3f}%, {ci99_hi:+.3f}%])")
    print(f"Isotope Kill-Switch Collapse:        {collapse_pct:.2f}%")
    print(f"Welch t = {t_stat:.4f}, df = {df_welch:.2f}, two-sided p = {p_val:.4e}")

    # Verdict per pre-registered Criterion C1
    if (c16 >= 2.0) and (p_16 < 0.01) and (p_val < 0.01) and (collapse_pct >= 85.0):
        verdict = "PASS (Criterion C1 CORROBORATED: quantum spin-sorting & 17O2 kill-switch confirmed)"
    elif (c16 < 1.0) or (abs(c17) > 0.5):
        verdict = "FALSIFIED (Criterion C1 FALSIFIED per pre-registered thresholds)"
    else:
        verdict = "INCONCLUSIVE / INTERMEDIATE (Does not meet strict C1 pass or falsification boundary)"
    print(f"PRE-REGISTERED VERDICT: {verdict}")


if __name__ == "__main__":
    main()
```
