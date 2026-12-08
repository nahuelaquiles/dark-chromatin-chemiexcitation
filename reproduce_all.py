#!/usr/bin/env python3
"""
One-Command Reproducibility Runner
==================================
Reproduces all computational physics, in silico genome-evolution, statistical
power, and figure-generation workstreams for:

  Garcia, N. A. (2026). "Spin-Sorted Dark Chromatin Chemiexcitation Couples
  Astrodynamic Time Flow to Non-Coding Genomic Variation in Living Mammals."

Default mode (~90 s on standard desktop CPU):
  - Workstream A: scripts/01_quantum_indole_ciss_gksl_solver.py      (seed 20260401)
  - Workstream B: scripts/02_insilico_genome_evolution_aging_sim.py  (seed 20260402)
  - Workstream D: scripts/04_experimental_power_and_did_audit.py
  - Workstream E: scripts/05_generate_publication_figures.py

Optional flag `--include-open-genomics`:
  - Workstream C: scripts/03_open_mammalian_chromatin_audit.py       (seed 20260403)
  - Workstream C2: scripts/03b_modality_stratified_c2_update.py      (seed 20260403)
  Requires open-access UCSC GRCh38, Zenodo 20558289, and Cagan et al. (2022)
  tables in `./open_data/` (or `$OPEN_DATA_DIR`). Precomputed Workstream C
  tables are already committed under `data/c*.csv` so default execution
  reproduces all 6 figures offline.
"""

import argparse
import os
import subprocess
import sys
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent
SCRIPTS_DIR = REPO_ROOT / "scripts"


def run_step(script_name: str, extra_args=None) -> None:
    cmd = [sys.executable, "-u", str(SCRIPTS_DIR / script_name)]
    if extra_args:
        cmd.extend(extra_args)
    print(f"\n{'=' * 72}\nRunning: {' '.join(cmd)}\n{'=' * 72}", flush=True)
    t0 = time.time()
    res = subprocess.run(cmd, cwd=str(REPO_ROOT))
    elapsed = time.time() - t0
    if res.returncode != 0:
        sys.exit(f"[FAILED] {script_name} exited with status {res.returncode} after {elapsed:.1f}s")
    print(f"[OK] {script_name} finished in {elapsed:.1f}s", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description="Reproduce all computational results and figures.")
    parser.add_argument(
        "--include-open-genomics",
        action="store_true",
        help="Also re-run Workstream C open-access GRCh38/Zenodo/Cagan audits (requires network/open_data).",
    )
    args = parser.parse_args()

    t_start = time.time()
    run_step("01_quantum_indole_ciss_gksl_solver.py")
    run_step("02_insilico_genome_evolution_aging_sim.py")
    if args.include_open_genomics:
        run_step("03_open_mammalian_chromatin_audit.py")
        run_step("03b_modality_stratified_c2_update.py", ["--reuse-c1-c3"])
    run_step("04_experimental_power_and_did_audit.py")
    run_step("05_generate_publication_figures.py")
    print(f"\nAll selected pipelines completed cleanly in {time.time() - t_start:.1f}s.")


if __name__ == "__main__":
    main()
