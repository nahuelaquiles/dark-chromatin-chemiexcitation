#!/usr/bin/env python3
"""
Workstream C: Unrestricted Open-Access Comparative Mammalian & GRCh38 3D Chromatin Audit
========================================================================================
Solo-Author Project: Nahuel Aquiles Garcia (Dark-Chromatin Open-Quantum Chemiexcitation)

Strictly unrestricted open-access data (zero controlled-access cohorts; zero avian/retail samples):
  - C1: Exact GRCh38 LiftOver of human Lamin-B1 LADs (Guelen et al. / UCSC hg19->hg38 chain)
        and genome-wide spatial partition of HARs (har2649, hars312), HAQERs (haqers),
        CpG islands, ENCODE DNase-accessible euchromatin, and GRCh38 RepeatMasker TEs
        (LINE-1, Alu, SVA, HERV/LTR).
  - C2: Exact GRCh38 trinucleotide- and opportunity-normalized LAD vs. interior iLAD audit
        across 11 normal human dark internal tissues (Zenodo 20558289: Li et al. 2021 9 visceral
        organs; Zhang et al. 2019 normal B lymphocytes; Miller et al. 2022 neurotypical control
        cortical neurons, strictly excluding AD Braak V/VI cases), plus 100-kb bin out-of-sample
        held-out Poisson/NB GLM deviance evaluation controlling for GC%, CpG density, and DNase
        open chromatin.
  - C3: 15-species mammalian colonic crypt lifespan & mutational signature benchmark
        (Cagan et al. 2022 Nature, MOESM7 + MOESM9 + MOESM10, n=206 age-resolved crypts)
        against Workstream B forward-in-time in silico trajectories.
"""

import os
import sys
import gc
import io
import json
import gzip
import zlib
import math
import time
import bisect
import zipfile
import socket
import urllib.request
from collections import defaultdict, Counter

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm

socket.setdefaulttimeout(45)

PROJECT_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(PROJECT_DIR, "data")
OPEN_DIR = os.environ.get("OPEN_DATA_DIR", os.path.join(PROJECT_DIR, "open_data"))
os.makedirs(DATA_DIR, exist_ok=True)
os.makedirs(OPEN_DIR, exist_ok=True)

AUTOSOMES = [f"chr{i}" for i in range(1, 23)]
AUTO_SET = set(AUTOSOMES)
RNG = np.random.default_rng(20260403)


# =============================================================================
# Helper: Robust chunked HTTP download / stream (avoids HTTP 413 >34MB caps)
# =============================================================================
def fetch_url_chunked(url, chunk_size=16 * 1024 * 1024, max_retries=3):
    """Fetch binary URL using HTTP Range chunks if > chunk_size, else single GET."""
    # Probe total length via 1-byte Range request
    total_len = None
    for attempt in range(max_retries):
        try:
            req = urllib.request.Request(
                url, headers={"User-Agent": "Mozilla/5.0", "Range": "bytes=0-0"}
            )
            with urllib.request.urlopen(req, timeout=30) as r:
                cr = r.headers.get("Content-Range")
                if cr and "/" in cr:
                    total_len = int(cr.split("/")[-1])
                break
        except Exception as e:
            if attempt == max_retries - 1:
                raise
            time.sleep(1.5 * (attempt + 1))

    if total_len is None or total_len <= chunk_size:
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=45) as r:
            return r.read()

    buf = bytearray()
    pos = 0
    while pos < total_len:
        end = min(pos + chunk_size - 1, total_len - 1)
        for attempt in range(max_retries):
            try:
                req = urllib.request.Request(
                    url, headers={"User-Agent": "Mozilla/5.0", "Range": f"bytes={pos}-{end}"}
                )
                with urllib.request.urlopen(req, timeout=45) as r:
                    part = r.read()
                buf.extend(part)
                pos += len(part)
                break
            except Exception as e:
                if attempt == max_retries - 1:
                    raise
                time.sleep(2.0 * (attempt + 1))
    return bytes(buf)


# =============================================================================
# Exact UCSC Chain LiftOver (hg19 -> hg38) for BED intervals
# =============================================================================
def load_ucsc_chain(chain_gz_path):
    """Load UCSC over.chain.gz into per-target-chrom sorted chain blocks."""
    chains = defaultdict(list)
    with gzip.open(chain_gz_path, "rt") as f:
        cur = None
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            if line.startswith("chain "):
                p = line.split()
                score = int(p[1])
                tName, tSize, tStrand, tStart, tEnd = p[2], int(p[3]), p[4], int(p[5]), int(p[6])
                qName, qSize, qStrand, qStart, qEnd = p[7], int(p[8]), p[9], int(p[10]), int(p[11])
                if tName not in AUTO_SET or qName not in AUTO_SET:
                    cur = None
                    continue
                cur = {
                    "score": score,
                    "tName": tName, "tStart": tStart, "tEnd": tEnd,
                    "qName": qName, "qSize": qSize, "qStrand": qStrand,
                    "qStart": qStart, "qEnd": qEnd,
                    "tPos": tStart, "qPos": qStart,
                    "blocks": [],
                }
                chains[tName].append(cur)
            elif cur is not None:
                p = line.split()
                size = int(p[0])
                dt = int(p[1]) if len(p) > 1 else 0
                dq = int(p[2]) if len(p) > 2 else 0
                t0, t1 = cur["tPos"], cur["tPos"] + size
                q0, q1 = cur["qPos"], cur["qPos"] + size
                if cur["qStrand"] == "+":
                    cur["blocks"].append((t0, t1, q0, q1, "+"))
                else:
                    # On '-' strand, UCSC chain coordinates are relative to reverse-complement
                    rq0 = cur["qSize"] - q1
                    rq1 = cur["qSize"] - q0
                    cur["blocks"].append((t0, t1, rq0, rq1, "-"))
                cur["tPos"] = t1 + dt
                cur["qPos"] = q1 + dq
    # Sort chains by descending score (highest-scoring chain takes precedence as in UCSC liftOver)
    for c in chains:
        chains[c].sort(key=lambda x: -x["score"])
    return chains


def liftover_intervals(intervals_by_chrom, chains):
    """Project hg19 intervals through highest-scoring hg19->hg38 chain blocks and merge."""
    lifted = defaultdict(list)
    n_in = 0
    n_mapped = 0
    bp_in = 0
    bp_out = 0
    for chrom, ivs in intervals_by_chrom.items():
        if chrom not in AUTO_SET:
            continue
        c_list = chains.get(chrom, [])
        for s, e in ivs:
            n_in += 1
            bp_in += (e - s)
            # Collect mapped pieces from chains overlapping [s, e)
            pieces = []
            for ch in c_list:
                if ch["tEnd"] <= s or ch["tStart"] >= e:
                    continue
                if ch["qName"] != chrom:
                    continue
                # Binary search blocks
                blks = ch["blocks"]
                lo, hi = 0, len(blks)
                while lo < hi:
                    mid = (lo + hi) // 2
                    if blks[mid][1] <= s:
                        lo = mid + 1
                    else:
                        hi = mid
                for i in range(lo, len(blks)):
                    t0, t1, q0, q1, st = blks[i]
                    if t0 >= e:
                        break
                    ov0 = max(s, t0)
                    ov1 = min(e, t1)
                    if ov1 > ov0:
                        if st == "+":
                            mq0 = q0 + (ov0 - t0)
                            mq1 = q0 + (ov1 - t0)
                        else:
                            mq0 = q1 - (ov1 - t0)
                            mq1 = q1 - (ov0 - t0)
                        pieces.append((mq0, mq1))
                if pieces:
                    # Highest-scoring chain covering majority of interval
                    break
            if pieces:
                pieces.sort()
                # Merge internal chain gaps <= 50 kb (standard LAD domain continuity)
                ms, me = pieces[0]
                for ps, pe in pieces[1:]:
                    if ps <= me + 50000:
                        me = max(me, pe)
                    else:
                        lifted[chrom].append((ms, me))
                        ms, me = ps, pe
                lifted[chrom].append((ms, me))
                n_mapped += 1
    # Final sort & merge overlapping LAD intervals on hg38
    merged = {}
    for chrom in AUTOSOMES:
        ivs = sorted(lifted.get(chrom, []))
        m = []
        for s, e in ivs:
            if m and s <= m[-1][1]:
                m[-1] = (m[-1][0], max(m[-1][1], e))
            else:
                m.append((s, e))
        merged[chrom] = m
        bp_out += sum(e - s for s, e in m)
    return merged, {"n_in": n_in, "n_mapped": n_mapped, "bp_in": bp_in, "bp_out": bp_out}


def merge_intervals(ivs):
    if not ivs:
        return []
    ivs = sorted(ivs)
    out = [ivs[0]]
    for s, e in ivs[1:]:
        if s <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


def build_interval_index(intervals_by_chrom):
    idx = {}
    for c, ivs in intervals_by_chrom.items():
        starts = [x[0] for x in ivs]
        ends = [x[1] for x in ivs]
        idx[c] = (starts, ends)
    return idx


def point_in_intervals(chrom, pos0, idx):
    """Check if 0-based position lies in sorted non-overlapping intervals."""
    if chrom not in idx:
        return False
    starts, ends = idx[chrom]
    i = bisect.bisect_right(starts, pos0) - 1
    return i >= 0 and pos0 < ends[i]


def overlap_bp_with_intervals(s, e, starts, ends):
    """Exact overlap bp of [s, e) with sorted non-overlapping intervals."""
    if not starts or e <= s:
        return 0
    i = bisect.bisect_right(starts, s) - 1
    if i < 0:
        i = 0
    ov = 0
    n = len(starts)
    while i < n and starts[i] < e:
        if ends[i] > s:
            ov += min(e, ends[i]) - max(s, starts[i])
        i += 1
    return ov


# =============================================================================
# MODULE C1: GRCh38 LAD LiftOver + HAR / HAQER / CpG / DNase / RepeatMasker Audit
# =============================================================================
def run_module_c1():
    print("\n" + "=" * 78)
    print("MODULE C1: GRCh38 Lamin-B1 LAD LiftOver & HAR/HAQER/TE Spatial Partition")
    print("=" * 78)

    # 1. Load hg38 chromosome lengths
    chrom_len = {}
    with gzip.open(os.path.join(OPEN_DIR, "hg38_chromInfo.txt.gz"), "rt") as f:
        for line in f:
            p = line.strip().split("\t")
            if p[0] in AUTO_SET:
                chrom_len[p[0]] = int(p[1])
    total_auto_bp = sum(chrom_len.values())
    print(f"GRCh38 autosomal length (chr1-22): {total_auto_bp:,} bp")

    # 2. Load hg19 Lamin-B1 LADs & lift to hg38
    hg19_lads = defaultdict(list)
    with gzip.open(os.path.join(OPEN_DIR, "hg19_laminB1Lads.txt.gz"), "rt") as f:
        for line in f:
            p = line.strip().split("\t")
            if len(p) >= 4 and p[1] in AUTO_SET:
                hg19_lads[p[1]].append((int(p[2]), int(p[3])))
    chains = load_ucsc_chain(os.path.join(OPEN_DIR, "hg19ToHg38.over.chain.gz"))
    hg38_lads, lift_stats = liftover_intervals(hg19_lads, chains)
    del chains
    gc.collect()
    lad_idx = build_interval_index(hg38_lads)
    lad_bp_total = lift_stats["bp_out"]
    lad_frac_genome = lad_bp_total / total_auto_bp
    n_lads_hg38 = sum(len(v) for v in hg38_lads.values())
    print(f"Lifted hg19->hg38 Lamin-B1 LADs: {lift_stats['n_mapped']}/{lift_stats['n_in']} mapped -> "
          f"{n_lads_hg38} merged hg38 intervals, {lad_bp_total:,} bp ({100*lad_frac_genome:.2f}% of autosomes)")

    # 3. Load hg38 CpG islands & ENCODE DNase clusters
    cpg_ivs = defaultdict(list)
    with gzip.open(os.path.join(OPEN_DIR, "hg38_cpgIslandExt.txt.gz"), "rt") as f:
        for line in f:
            p = line.strip().split("\t")
            if p[1] in AUTO_SET:
                cpg_ivs[p[1]].append((int(p[2]), int(p[3])))
    for c in cpg_ivs:
        cpg_ivs[c] = merge_intervals(cpg_ivs[c])

    dnase_ivs = defaultdict(list)
    with gzip.open(os.path.join(OPEN_DIR, "hg38_wgEncodeRegDnaseClustered.txt.gz"), "rt") as f:
        for line in f:
            p = line.strip().split("\t")
            if p[1] in AUTO_SET:
                dnase_ivs[p[1]].append((int(p[2]), int(p[3])))
    for c in dnase_ivs:
        dnase_ivs[c] = merge_intervals(dnase_ivs[c])
    dnase_idx = build_interval_index(dnase_ivs)

    # 4. Evaluate HARs, HAQERs, CpG islands, DNase clusters in LAD vs iLAD
    rows = []

    def eval_element_list(name, elem_by_chrom, source_label):
        n_tot = n_lad = n_ilad_dnase = 0
        bp_tot = bp_lad = 0
        for c, ivs in elem_by_chrom.items():
            if c not in AUTO_SET:
                continue
            starts, ends = lad_idx[c]
            d_starts, d_ends = dnase_idx.get(c, ([], []))
            for s, e in ivs:
                length = max(1, e - s)
                ov_lad = overlap_bp_with_intervals(s, e, starts, ends)
                ov_dnase = overlap_bp_with_intervals(s, e, d_starts, d_ends)
                n_tot += 1
                bp_tot += length
                bp_lad += ov_lad
                if ov_lad >= 0.5 * length:
                    n_lad += 1
                elif ov_dnase > 0:
                    n_ilad_dnase += 1
        frac_n_lad = n_lad / n_tot if n_tot else np.nan
        frac_bp_lad = bp_lad / bp_tot if bp_tot else np.nan
        # Binomial test vs autosomal LAD bp fraction
        binom_p = stats.binomtest(n_lad, n_tot, p=lad_frac_genome).pvalue if n_tot else np.nan
        # Odds ratio vs genome baseline (LAD vs iLAD)
        odds_ratio = (frac_bp_lad / max(1e-12, 1.0 - frac_bp_lad)) / (lad_frac_genome / (1.0 - lad_frac_genome))
        rows.append({
            "element_class": name,
            "source": source_label,
            "n_elements_autosomal": n_tot,
            "n_in_LAD": n_lad,
            "n_in_iLAD": n_tot - n_lad,
            "n_in_iLAD_DNase_open": n_ilad_dnase,
            "pct_elements_in_LAD": round(100.0 * frac_n_lad, 2),
            "pct_elements_in_iLAD": round(100.0 * (1.0 - frac_n_lad), 2),
            "total_bp": bp_tot,
            "lad_bp": bp_lad,
            "pct_bp_in_LAD": round(100.0 * frac_bp_lad, 2),
            "expected_genome_LAD_pct": round(100.0 * lad_frac_genome, 2),
            "LAD_enrichment_OR": round(odds_ratio, 4),
            "binomial_p_vs_genome": float(binom_p),
        })

    # HAR2649, HARS312, HAQERs
    for label, fn, key, src in [
        ("HARs (Pollard/2xHAR, n=2649 track)", "ucsc_hg38_har2649.json", "har2649", "UCSC hg38 har2649"),
        ("HARs (Zoonomia conserved, n=312)", "ucsc_hg38_hars312.json", "hars312", "UCSC hg38 hars312"),
        ("HAQERs (Mangan 2023, n=1581)", "ucsc_hg38_haqers.json", "haqers", "UCSC hg38 haqers"),
    ]:
        with open(os.path.join(OPEN_DIR, fn)) as f:
            items = json.load(f)[key]
        eb = defaultdict(list)
        for it in items:
            if it["chrom"] in AUTO_SET:
                eb[it["chrom"]].append((int(it["chromStart"]), int(it["chromEnd"])))
        eval_element_list(label, eb, src)

    eval_element_list("CpG Islands (hg38)", cpg_ivs, "UCSC hg38 cpgIslandExt")
    eval_element_list("ENCODE DNase-Accessible Euchromatin", dnase_ivs, "UCSC hg38 wgEncodeRegDnaseClustered")

    # 5. Stream GRCh38 RepeatMasker (hg38.fa.out.gz) via chunked HTTP for exact genome-wide TE partition
    print("Streaming GRCh38 RepeatMasker (hg38.fa.out.gz) for exact autosomal TE partition...")
    t0 = time.time()
    rmsk_url = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.out.gz"
    rmsk_gz = fetch_url_chunked(rmsk_url, chunk_size=20 * 1024 * 1024)
    print(f"  Downloaded hg38.fa.out.gz ({len(rmsk_gz)/1e6:.1f} MB) in {time.time()-t0:.1f}s; parsing...")

    te_stats = defaultdict(lambda: [0, 0, 0, 0, 0])  # [n_tot, n_lad, n_ilad_dnase, bp_tot, bp_lad]
    # Categories: LINE-1 (all), L1HS/L1PA young, Alu (SINE/Alu), SVA (Retroposon/SVA), HERV/LTR (LTR/ERV*)
    with gzip.GzipFile(fileobj=io.BytesIO(rmsk_gz)) as gz:
        for _ in range(3):
            gz.readline()  # 3 header lines
        for bline in gz:
            p = bline.decode("ascii", errors="ignore").split()
            if len(p) < 11:
                continue
            chrom = p[4]
            if chrom not in AUTO_SET:
                continue
            rep_name = p[9]
            rep_cls = p[10]
            cats = []
            if rep_cls == "LINE/L1":
                cats.append("LINE-1 (all L1)")
                if rep_name.startswith("L1HS") or rep_name.startswith("L1PA2") or rep_name.startswith("L1PA3"):
                    cats.append("LINE-1 (young hominoid L1HS/PA2-3)")
            elif rep_cls == "SINE/Alu":
                cats.append("Alu (SINE/Alu)")
            elif rep_cls == "Retroposon/SVA":
                cats.append("SVA (Retroposon/SVA)")
            elif rep_cls.startswith("LTR/ERV"):
                cats.append("HERV/LTR (LTR/ERV*)")
            else:
                continue

            s = int(p[5]) - 1
            e = int(p[6])
            length = max(1, e - s)
            starts, ends = lad_idx[chrom]
            ov_lad = overlap_bp_with_intervals(s, e, starts, ends)
            in_lad = 1 if ov_lad >= 0.5 * length else 0
            in_dnase = 0
            if not in_lad:
                ds, de = dnase_idx.get(chrom, ([], []))
                if overlap_bp_with_intervals(s, e, ds, de) > 0:
                    in_dnase = 1
            for cat in cats:
                st = te_stats[cat]
                st[0] += 1
                st[1] += in_lad
                st[2] += in_dnase
                st[3] += length
                st[4] += ov_lad

    del rmsk_gz
    gc.collect()

    for cat in [
        "LINE-1 (all L1)",
        "LINE-1 (young hominoid L1HS/PA2-3)",
        "HERV/LTR (LTR/ERV*)",
        "SVA (Retroposon/SVA)",
        "Alu (SINE/Alu)",
    ]:
        n_tot, n_lad, n_ilad_dnase, bp_tot, bp_lad = te_stats[cat]
        frac_n = n_lad / n_tot if n_tot else np.nan
        frac_bp = bp_lad / bp_tot if bp_tot else np.nan
        # Chi-square / normal approximation for huge N
        se = math.sqrt(lad_frac_genome * (1.0 - lad_frac_genome) / max(1, n_tot))
        z = (frac_n - lad_frac_genome) / se if n_tot else 0.0
        pval = 2.0 * stats.norm.sf(abs(z))
        odds_ratio = (frac_bp / max(1e-12, 1.0 - frac_bp)) / (lad_frac_genome / (1.0 - lad_frac_genome))
        rows.append({
            "element_class": cat,
            "source": "UCSC hg38 RepeatMasker (hg38.fa.out.gz)",
            "n_elements_autosomal": n_tot,
            "n_in_LAD": n_lad,
            "n_in_iLAD": n_tot - n_lad,
            "n_in_iLAD_DNase_open": n_ilad_dnase,
            "pct_elements_in_LAD": round(100.0 * frac_n, 2),
            "pct_elements_in_iLAD": round(100.0 * (1.0 - frac_n), 2),
            "total_bp": bp_tot,
            "lad_bp": bp_lad,
            "pct_bp_in_LAD": round(100.0 * frac_bp, 2),
            "expected_genome_LAD_pct": round(100.0 * lad_frac_genome, 2),
            "LAD_enrichment_OR": round(odds_ratio, 4),
            "binomial_p_vs_genome": float(pval),
        })

    df_c1 = pd.DataFrame(rows)
    out_c1 = os.path.join(DATA_DIR, "c1_grch38_lad_har_haqer_te_partition.csv")
    df_c1.to_csv(out_c1, index=False)
    print("\nC1 GRCh38 Spatial Partition Summary:")
    print(df_c1[["element_class", "n_elements_autosomal", "pct_elements_in_LAD", "pct_bp_in_LAD",
                 "LAD_enrichment_OR", "binomial_p_vs_genome"]].to_string(index=False))
    return chrom_len, hg38_lads, lad_idx, cpg_ivs, dnase_ivs, dnase_idx, df_c1, lift_stats


# =============================================================================
# MODULE C2: Dark Internal-Tissue Somatic Mutation Audit (GRCh38 Trinucleotide-Normalized)
# =============================================================================
def parse_somatic_vcfs():
    """Load all normal dark human internal-tissue VCFs from Zenodo 20558289 (Datasets 1, 2, 3)."""
    z205 = os.path.join(OPEN_DIR, "zenodo_20558289")
    meta = pd.read_excel(os.path.join(z205, "meta.xlsx"))
    meta_map = dict(zip(meta["sampleID"].astype(str), zip(meta["DonorID"].astype(str), meta["Tissue"].astype(str))))

    # Normalize tissue spelling typos in Li et al. 2021 meta.xlsx
    tissue_norm = {
        "Esophogus": "Esophagus",
        "Duode": "Duodenum",
    }

    # Load Miller et al. 2022 neuron donor diagnoses to STRICTLY EXCLUDE AD cases
    xl_n = pd.ExcelFile(os.path.join(z205, "41586_2022_4640_MOESM3_ESM.xlsx"))
    cases = xl_n.parse("Sample Information").dropna(subset=["Case ID"])
    normal_cases = set(str(int(x)) for x in cases.loc[cases["Diagnosis"] == "Normal", "Case ID"])
    ad_cases = set(str(int(x)) for x in cases.loc[cases["Diagnosis"].astype(str).str.startswith("AD"), "Case ID"])

    # Map Neuron ID -> Case ID from MDA and PTA sheets
    neuron_to_case = {}
    for sh in ["Library and Sequencing (MDA)", "Library and Sequencing (PTA)"]:
        df_s = xl_n.parse(sh)
        df_s["Case ID"] = df_s["Case ID"].ffill()
        for _, r in df_s.iterrows():
            if pd.notna(r.get("Neuron ID")) and pd.notna(r.get("Case ID")):
                try:
                    cid = str(int(float(r["Case ID"])))
                except Exception:
                    cid = str(r["Case ID"])
                neuron_to_case[str(r["Neuron ID"]).strip()] = cid
                if "Prior Neuron ID" in df_s.columns and pd.notna(r.get("Prior Neuron ID")):
                    neuron_to_case[str(r["Prior Neuron ID"]).strip()] = cid

    # Collect variants per chromosome: list of (pos0, ref, alt, tissue, sample_id, donor_id)
    snvs_by_chrom = defaultdict(list)
    indels_by_chrom = defaultdict(list)
    sample_counts = Counter()
    donor_sets = defaultdict(set)
    n_ad_excluded = 0

    # --- Dataset 1: Li et al. 2021 9 normal visceral organs ---
    with zipfile.ZipFile(os.path.join(z205, "Dataset1.zip")) as z:
        vcfs = [n for n in z.namelist() if n.endswith(".vcf") and not n.startswith("__MACOSX") and not os.path.basename(n).startswith("._")]
        for v in vcfs:
            sid = os.path.basename(v).replace(".vcf", "")
            if sid not in meta_map:
                continue
            donor, tissue = meta_map[sid]
            tissue = tissue_norm.get(tissue, tissue)
            sample_counts[tissue] += 1
            donor_sets[tissue].add(donor)
            for line in z.read(v).decode("ascii", errors="ignore").splitlines():
                if not line or line.startswith("#"):
                    continue
                p = line.split("\t")
                if len(p) < 5:
                    continue
                chrom = p[0]
                if chrom not in AUTO_SET:
                    continue
                pos0 = int(p[1]) - 1
                ref, alt = p[3].upper(), p[4].upper()
                if len(ref) == 1 and len(alt) == 1 and ref in "ACGT" and alt in "ACGT":
                    snvs_by_chrom[chrom].append((pos0, ref, alt, tissue, sid, donor))
                else:
                    indels_by_chrom[chrom].append((pos0, ref, alt, tissue, sid, donor))

    # --- Dataset 2: Zhang et al. 2019 normal B lymphocytes ---
    # Avoid duplicate sample calls if both *_SCcaller.vcf and *.vcf exist for same stem
    with zipfile.ZipFile(os.path.join(z205, "Dataset2.zip")) as z:
        vcfs = [n for n in z.namelist() if n.endswith(".vcf") and not n.startswith("__MACOSX") and not os.path.basename(n).startswith("._")]
        # Prefer _SCcaller.vcf when both exist, else include all unique stems
        by_stem = {}
        for v in vcfs:
            bn = os.path.basename(v)
            stem = bn.replace("_SCcaller.vcf", "").replace(".vcf", "")
            if stem not in by_stem or "_SCcaller.vcf" in bn:
                by_stem[stem] = v
        tissue = "B_Lymphocyte"
        for stem, v in by_stem.items():
            donor = stem.split("_")[0]
            sample_counts[tissue] += 1
            donor_sets[tissue].add(donor)
            for line in z.read(v).decode("ascii", errors="ignore").splitlines():
                if not line or line.startswith("#"):
                    continue
                p = line.split("\t")
                if len(p) < 5:
                    continue
                chrom = p[0]
                if chrom not in AUTO_SET:
                    continue
                pos0 = int(p[1]) - 1
                ref, alt = p[3].upper(), p[4].upper()
                if len(ref) == 1 and len(alt) == 1 and ref in "ACGT" and alt in "ACGT":
                    snvs_by_chrom[chrom].append((pos0, ref, alt, tissue, stem, donor))
                else:
                    indels_by_chrom[chrom].append((pos0, ref, alt, tissue, stem, donor))

    # --- Dataset 3: Miller et al. 2022 cortical neurons (Normal Control ONLY, AD strictly excluded) ---
    with zipfile.ZipFile(os.path.join(z205, "Dataset3.zip")) as z:
        vcfs = [n for n in z.namelist() if n.endswith(".vcf") and not n.startswith("__MACOSX") and not os.path.basename(n).startswith("._")]
        for v in vcfs:
            sid = os.path.basename(v).replace(".vcf", "")
            # Identify donor Case ID from table or filename prefix
            cid = neuron_to_case.get(sid)
            if cid is None:
                pref = sid.split("-")[0].split("_")[0]
                for c_try in list(normal_cases) + list(ad_cases):
                    if pref.startswith(c_try):
                        cid = c_try
                        break
            if cid in ad_cases:
                n_ad_excluded += 1
                continue
            if cid not in normal_cases:
                continue
            tissue = "Cortical_Neuron_Normal"
            sample_counts[tissue] += 1
            donor_sets[tissue].add(cid)
            for line in z.read(v).decode("ascii", errors="ignore").splitlines():
                if not line or line.startswith("#"):
                    continue
                p = line.split("\t")
                if len(p) < 5:
                    continue
                chrom = p[0]
                if chrom not in AUTO_SET:
                    continue
                pos0 = int(p[1]) - 1
                ref, alt = p[3].upper(), p[4].upper()
                if len(ref) == 1 and len(alt) == 1 and ref in "ACGT" and alt in "ACGT":
                    snvs_by_chrom[chrom].append((pos0, ref, alt, tissue, sid, cid))
                else:
                    indels_by_chrom[chrom].append((pos0, ref, alt, tissue, sid, cid))

    tot_snv = sum(len(v) for v in snvs_by_chrom.values())
    tot_ind = sum(len(v) for v in indels_by_chrom.values())
    print(f"Parsed {sum(sample_counts.values())} normal dark human WGS samples across {len(sample_counts)} tissues "
          f"(excluded {n_ad_excluded} AD neurons): {tot_snv:,} autosomal SNVs, {tot_ind:,} autosomal indels.")
    for t, cnt in sorted(sample_counts.items()):
        print(f"  {t:24s}: {cnt:4d} samples, {len(donor_sets[t]):3d} donors")
    return snvs_by_chrom, indels_by_chrom, sample_counts, donor_sets, n_ad_excluded


COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}


def classify_snv_context(tri, ref, alt):
    """Classify SNV in pyrimidine representation with exact CpG & dipyrimidine flags."""
    if len(tri) != 3 or any(b not in "ACGT" for b in tri):
        return None
    if ref in "CT":
        t5, tc, t3 = tri[0], tri[1], tri[2]
        p_ref, p_alt = ref, alt
    else:
        t5, tc, t3 = COMP[tri[2]], COMP[tri[1]], COMP[tri[0]]
        p_ref, p_alt = COMP[ref], COMP[alt]
    if tc != p_ref:
        return None  # reference mismatch safety guard
    sub = f"{p_ref}>{p_alt}"
    is_cpg = (p_ref == "C" and t3 == "G")
    is_pypy = (t5 in "CT" or t3 in "CT")
    if sub == "C>T":
        if is_cpg:
            return "CpG_CT"
        elif is_pypy:
            return "nonCpG_PyPy_CT"
        else:
            return "nonCpG_nonPyPy_CT"
    elif sub == "C>A":
        return "C_to_A_ox"
    elif sub == "C>G":
        return "C_to_G"
    elif sub == "T>C":
        return "T_to_C"
    elif sub == "T>A":
        return "T_to_A"
    elif sub == "T>G":
        return "T_to_G"
    return None


def run_module_c2(chrom_len, hg38_lads, lad_idx, dnase_idx):
    print("\n" + "=" * 78)
    print("MODULE C2: GRCh38 Trinucleotide- & Opportunity-Normalized Dark-Tissue Audit")
    print("=" * 78)

    snvs_by_chrom, indels_by_chrom, sample_counts, donor_sets, n_ad_excluded = parse_somatic_vcfs()

    # Global opportunity counters in LAD vs iLAD
    opp = {
        "LAD": defaultdict(int),
        "iLAD": defaultdict(int),
        "iLAD_DNase": defaultdict(int),
    }
    # Per-tissue x per-donor x compartment x channel counts (for donor-cluster bootstrap!)
    # donor_counts[(tissue, donor)][(comp, channel)] += 1
    donor_counts = defaultdict(lambda: defaultdict(int))
    tissue_counts = defaultdict(lambda: defaultdict(int))
    # DBS tandem counts (adjacent SNVs within same sample on same chrom)
    dbs_counts = defaultdict(lambda: defaultdict(int))

    # 100-kb genomic bin records for held-out chromosome-block GLM
    BIN_SIZE = 100_000
    bin_records = []

    t_start = time.time()
    n_ref_match = 0
    n_ref_mismatch = 0

    for chrom in AUTOSOMES:
        url = f"https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/{chrom}.fa.gz"
        gz_bytes = fetch_url_chunked(url, chunk_size=20 * 1024 * 1024)
        # Decompress FASTA into uppercase bytes
        with gzip.GzipFile(fileobj=io.BytesIO(gz_bytes)) as gz:
            lines = [l.strip().upper() for l in gz if not l.startswith(b">")]
        seq = b"".join(lines)
        del gz_bytes, lines
        L = len(seq)

        # Build uint8 numpy view for ultra-fast vectorized opportunity counting
        arr = np.frombuffer(seq, dtype=np.uint8)
        # Boolean masks
        is_A = (arr == 65)
        is_C = (arr == 67)
        is_G = (arr == 71)
        is_T = (arr == 84)
        is_ACGT = is_A | is_C | is_G | is_T
        is_CG = is_C | is_G
        is_AT = is_A | is_T
        is_Py = is_C | is_T
        is_Pu = is_A | is_G

        # LAD & DNase masks
        lad_mask = np.zeros(L, dtype=bool)
        for s, e in hg38_lads.get(chrom, []):
            lad_mask[max(0, s):min(L, e)] = True

        dnase_mask = np.zeros(L, dtype=bool)
        ds, de = dnase_idx.get(chrom, ([], []))
        for s, e in zip(ds, de):
            dnase_mask[max(0, s):min(L, e)] = True
        ilad_mask = ~lad_mask
        ilad_dnase_mask = ilad_mask & dnase_mask

        # Exact CpG and non-CpG dipyrimidine C:G opportunity masks (vectorized, 1..L-2)
        cpg_site = np.zeros(L, dtype=bool)
        cpg_site[:-1] |= (is_C[:-1] & is_G[1:])
        cpg_site[1:] |= (is_G[1:] & is_C[:-1])

        # For C on + strand: dipyrimidine if left is C/T or right is C/T
        # For G on + strand (C on - strand): dipyrimidine if left is A/G or right is A/G
        c_pypy = np.zeros(L, dtype=bool)
        c_pypy[1:-1] = is_C[1:-1] & (~cpg_site[1:-1]) & (is_Py[:-2] | is_Py[2:])
        g_pypy = np.zeros(L, dtype=bool)
        g_pypy[1:-1] = is_G[1:-1] & (~cpg_site[1:-1]) & (is_Pu[:-2] | is_Pu[2:])
        noncpg_pypy_cg = c_pypy | g_pypy
        noncpg_nonpypy_cg = is_CG & (~cpg_site) & (~noncpg_pypy_cg)

        # Accumulate global opportunity
        for comp_name, m in [("LAD", lad_mask), ("iLAD", ilad_mask), ("iLAD_DNase", ilad_dnase_mask)]:
            opp[comp_name]["callable_bp"] += int(np.count_nonzero(is_ACGT & m))
            opp[comp_name]["CG_bp"] += int(np.count_nonzero(is_CG & m))
            opp[comp_name]["AT_bp"] += int(np.count_nonzero(is_AT & m))
            opp[comp_name]["CpG_CG_bp"] += int(np.count_nonzero(cpg_site & m))
            opp[comp_name]["nonCpG_PyPy_CG_bp"] += int(np.count_nonzero(noncpg_pypy_cg & m))
            opp[comp_name]["nonCpG_nonPyPy_CG_bp"] += int(np.count_nonzero(noncpg_nonpypy_cg & m))

        # Per-100kb bin arrays for this chromosome
        n_bins = (L + BIN_SIZE - 1) // BIN_SIZE
        bin_noncpg_pypy_ct = np.zeros(n_bins, dtype=np.int32)
        bin_cpg_ct = np.zeros(n_bins, dtype=np.int32)
        bin_ca_ox = np.zeros(n_bins, dtype=np.int32)
        bin_all_snv = np.zeros(n_bins, dtype=np.int32)
        bin_indels = np.zeros(n_bins, dtype=np.int32)

        # Annotate SNVs on this chromosome
        # Also track per-sample positions for exact tandem CC>TT / PyPy DBS detection
        sample_snvs = defaultdict(list)
        for pos0, ref, alt, tissue, sid, donor in snvs_by_chrom.get(chrom, []):
            if pos0 < 1 or pos0 >= L - 1:
                continue
            tri = seq[pos0 - 1:pos0 + 2].decode("ascii")
            ch = classify_snv_context(tri, ref, alt)
            if ch is None:
                n_ref_mismatch += 1
                continue
            n_ref_match += 1
            in_lad = bool(lad_mask[pos0])
            comp = "LAD" if in_lad else "iLAD"
            in_dnase_ilad = (not in_lad) and bool(dnase_mask[pos0])

            tissue_counts[tissue][(comp, ch)] += 1
            tissue_counts[tissue][(comp, "ALL_SNV")] += 1
            donor_counts[(tissue, donor)][(comp, ch)] += 1
            donor_counts[(tissue, donor)][(comp, "ALL_SNV")] += 1
            if in_dnase_ilad:
                tissue_counts[tissue][("iLAD_DNase", ch)] += 1
                tissue_counts[tissue][("iLAD_DNase", "ALL_SNV")] += 1

            b = pos0 // BIN_SIZE
            bin_all_snv[b] += 1
            if ch == "nonCpG_PyPy_CT":
                bin_noncpg_pypy_ct[b] += 1
            elif ch == "CpG_CT":
                bin_cpg_ct[b] += 1
            elif ch == "C_to_A_ox":
                bin_ca_ox[b] += 1

            sample_snvs[(tissue, sid, donor)].append((pos0, ref, alt, comp))

        # Detect tandem dinucleotide substitutions (CC>TT / GG>AA and any adjacent DBS)
        for (tissue, sid, donor), vlist in sample_snvs.items():
            if len(vlist) < 2:
                continue
            vlist.sort(key=lambda x: x[0])
            for i in range(len(vlist) - 1):
                p1, r1, a1, c1 = vlist[i]
                p2, r2, a2, c2 = vlist[i + 1]
                if p2 == p1 + 1:
                    di_ref = r1 + r2
                    di_alt = a1 + a2
                    dbs_counts[tissue][(c1, "ANY_DBS")] += 1
                    if (di_ref == "CC" and di_alt == "TT") or (di_ref == "GG" and di_alt == "AA"):
                        dbs_counts[tissue][(c1, "CC_TT_DBS")] += 1
                        donor_counts[(tissue, donor)][(c1, "CC_TT_DBS")] += 1

        # Annotate Indels on this chromosome
        for pos0, ref, alt, tissue, sid, donor in indels_by_chrom.get(chrom, []):
            if pos0 < 0 or pos0 >= L:
                continue
            comp = "LAD" if bool(lad_mask[pos0]) else "iLAD"
            tissue_counts[tissue][(comp, "INDEL")] += 1
            donor_counts[(tissue, donor)][(comp, "INDEL")] += 1
            if comp == "iLAD" and bool(dnase_mask[pos0]):
                tissue_counts[tissue][("iLAD_DNase", "INDEL")] += 1
            bin_indels[pos0 // BIN_SIZE] += 1

        # Build 100-kb bin summary rows (keep bins with >= 50,000 callable bp)
        for b in range(n_bins):
            s0 = b * BIN_SIZE
            e0 = min(L, s0 + BIN_SIZE)
            call_bp = int(np.count_nonzero(is_ACGT[s0:e0]))
            if call_bp < 50_000:
                continue
            cg_bp = int(np.count_nonzero(is_CG[s0:e0]))
            cpg_bp = int(np.count_nonzero(cpg_site[s0:e0]))
            pypy_bp = int(np.count_nonzero(noncpg_pypy_cg[s0:e0]))
            lad_bp = int(np.count_nonzero(lad_mask[s0:e0] & is_ACGT[s0:e0]))
            dn_bp = int(np.count_nonzero(dnase_mask[s0:e0] & is_ACGT[s0:e0]))
            bin_records.append({
                "chrom": chrom,
                "bin_start": s0,
                "callable_bp": call_bp,
                "gc_frac": cg_bp / call_bp,
                "cpg_frac": cpg_bp / call_bp,
                "noncpg_pypy_bp": pypy_bp,
                "cpg_bp": cpg_bp,
                "cg_bp": cg_bp,
                "lad_frac": lad_bp / call_bp,
                "dnase_frac": dn_bp / call_bp,
                "n_noncpg_pypy_ct": int(bin_noncpg_pypy_ct[b]),
                "n_cpg_ct": int(bin_cpg_ct[b]),
                "n_ca_ox": int(bin_ca_ox[b]),
                "n_all_snv": int(bin_all_snv[b]),
                "n_indels": int(bin_indels[b]),
            })

        del seq, arr, is_A, is_C, is_G, is_T, is_ACGT, is_CG, is_AT, is_Py, is_Pu
        del lad_mask, dnase_mask, ilad_mask, ilad_dnase_mask, cpg_site, c_pypy, g_pypy, noncpg_pypy_cg, noncpg_nonpypy_cg
        gc.collect()
        print(f"  Processed {chrom:5s} ({L/1e6:5.1f} Mb) | cumulative ref-matched SNVs={n_ref_match:,} ({time.time()-t_start:.1f}s)")

    print(f"Reference alignment QA: {n_ref_match:,} matched GRCh38 ({100*n_ref_match/max(1, n_ref_match+n_ref_mismatch):.2f}%), {n_ref_mismatch} mismatched/skipped.")

    # Compute per-tissue opportunity-normalized LAD / iLAD ratios + donor-cluster bootstrap 95% CIs + BH-FDR
    channel_opp_key = {
        "ALL_SNV": "callable_bp",
        "nonCpG_PyPy_CT": "nonCpG_PyPy_CG_bp",
        "nonCpG_nonPyPy_CT": "nonCpG_nonPyPy_CG_bp",
        "CpG_CT": "CpG_CG_bp",
        "C_to_A_ox": "CG_bp",
        "T_to_C": "AT_bp",
        "T_to_A": "AT_bp",
        "C_to_G": "CG_bp",
        "INDEL": "callable_bp",
    }

    tissues_ordered = sorted(sample_counts.keys()) + ["ALL_DARK_TISSUES_POOLED"]
    # Build pooled counts
    for t in sample_counts:
        for k, v in tissue_counts[t].items():
            tissue_counts["ALL_DARK_TISSUES_POOLED"][k] += v
        for k, v in dbs_counts[t].items():
            dbs_counts["ALL_DARK_TISSUES_POOLED"][k] += v
    for (t, d), dmap in list(donor_counts.items()):
        for k, v in dmap.items():
            donor_counts[("ALL_DARK_TISSUES_POOLED", f"{t}:{d}")][k] += v

    audit_rows = []
    for tissue in tissues_ordered:
        t_donors = [d for (tt, d) in donor_counts.keys() if tt == tissue]
        n_samp = sum(sample_counts.values()) if tissue == "ALL_DARK_TISSUES_POOLED" else sample_counts[tissue]
        n_don = len(t_donors)
        for ch, okey in channel_opp_key.items():
            n_lad = tissue_counts[tissue][("LAD", ch)]
            n_ilad = tissue_counts[tissue][("iLAD", ch)]
            n_dnase = tissue_counts[tissue][("iLAD_DNase", ch)]
            if n_lad + n_ilad < 15:
                continue
            opp_lad = opp["LAD"][okey]
            opp_ilad = opp["iLAD"][okey]
            opp_dn = opp["iLAD_DNase"][okey]
            rate_lad = n_lad / opp_lad
            rate_ilad = n_ilad / opp_ilad
            rate_dn = n_dnase / opp_dn
            rr_lad_ilad = rate_lad / max(1e-18, rate_ilad)
            rr_lad_dnase = rate_lad / max(1e-18, rate_dn)

            # Exact binomial test of n_lad vs expected fraction opp_lad / (opp_lad + opp_ilad)
            p_exp = opp_lad / (opp_lad + opp_ilad)
            pval = float(stats.binomtest(n_lad, n_lad + n_ilad, p=p_exp).pvalue)

            # Donor-cluster bootstrap 95% CI (B=1000)
            if n_don >= 3:
                d_lad = np.array([donor_counts[(tissue, d)][("LAD", ch)] for d in t_donors], dtype=float)
                d_ilad = np.array([donor_counts[(tissue, d)][("iLAD", ch)] for d in t_donors], dtype=float)
                idx_b = RNG.integers(0, n_don, size=(1000, n_don))
                b_lad = d_lad[idx_b].sum(axis=1)
                b_ilad = d_ilad[idx_b].sum(axis=1)
                valid = b_ilad > 0
                if np.any(valid):
                    b_rr = (b_lad[valid] / opp_lad) / (b_ilad[valid] / opp_ilad)
                    ci_lo, ci_hi = float(np.percentile(b_rr, 2.5)), float(np.percentile(b_rr, 97.5))
                else:
                    ci_lo, ci_hi = np.nan, np.nan
            else:
                # Poisson delta CI when <3 donors
                se_log = math.sqrt(1.0 / max(1, n_lad) + 1.0 / max(1, n_ilad))
                ci_lo = rr_lad_ilad * math.exp(-1.96 * se_log)
                ci_hi = rr_lad_ilad * math.exp(1.96 * se_log)

            audit_rows.append({
                "tissue": tissue,
                "n_samples": n_samp,
                "n_donors": n_don,
                "channel": ch,
                "n_LAD": n_lad,
                "n_iLAD": n_ilad,
                "n_iLAD_DNase": n_dnase,
                "opp_LAD_bp": opp_lad,
                "opp_iLAD_bp": opp_ilad,
                "R_LAD_over_iLAD": round(rr_lad_ilad, 4),
                "CI95_lo": round(ci_lo, 4),
                "CI95_hi": round(ci_hi, 4),
                "R_LAD_over_iLAD_DNase": round(rr_lad_dnase, 4),
                "binom_p": pval,
            })

    df_c2 = pd.DataFrame(audit_rows)
    # Benjamini-Hochberg FDR q-value across all tests
    pvals = df_c2["binom_p"].values
    m_tests = len(pvals)
    order = np.argsort(pvals)
    qvals = np.empty(m_tests)
    min_q = 1.0
    for rank_rev in range(m_tests - 1, -1, -1):
        i = order[rank_rev]
        q = pvals[i] * m_tests / (rank_rev + 1)
        min_q = min(min_q, q)
        qvals[i] = min(1.0, min_q)
    df_c2["BH_FDR_q"] = qvals
    out_c2 = os.path.join(DATA_DIR, "c2_dark_internal_somatic_lad_vs_ilad_audit.csv")
    df_c2.to_csv(out_c2, index=False)

    # Print key pooled & per-tissue results
    print("\nC2 Pooled Dark Internal Human Tissues (Opportunity-Normalized LAD / iLAD):")
    pooled = df_c2[df_c2["tissue"] == "ALL_DARK_TISSUES_POOLED"]
    print(pooled[["channel", "n_LAD", "n_iLAD", "R_LAD_over_iLAD", "CI95_lo", "CI95_hi",
                  "R_LAD_over_iLAD_DNase", "BH_FDR_q"]].to_string(index=False))

    # Print tandem DBS summary
    n_cc_lad = dbs_counts["ALL_DARK_TISSUES_POOLED"][("LAD", "CC_TT_DBS")]
    n_cc_ilad = dbs_counts["ALL_DARK_TISSUES_POOLED"][("iLAD", "CC_TT_DBS")]
    n_any_lad = dbs_counts["ALL_DARK_TISSUES_POOLED"][("LAD", "ANY_DBS")]
    n_any_ilad = dbs_counts["ALL_DARK_TISSUES_POOLED"][("iLAD", "ANY_DBS")]
    print(f"Tandem DBS pooled: ANY_DBS LAD={n_any_lad}, iLAD={n_any_ilad} | CC>TT DBS LAD={n_cc_lad}, iLAD={n_cc_ilad}")

    # =========================================================================
    # Out-of-Sample 5-Fold Chromosome-Block Held-Out GLM (100-kb bins)
    # =========================================================================
    df_bins = pd.DataFrame(bin_records)
    print(f"\nRunning 5-fold chromosome-block out-of-sample Poisson GLM across {len(df_bins):,} 100-kb autosomal bins...")
    # Assign chromosomes deterministically to 5 folds (interleaved by chrom number)
    chrom_to_fold = {f"chr{i}": (i - 1) % 5 for i in range(1, 23)}
    df_bins["fold"] = df_bins["chrom"].map(chrom_to_fold)

    glm_rows = []
    for ch_label, y_col, off_col in [
        ("nonCpG_PyPy_CT", "n_noncpg_pypy_ct", "noncpg_pypy_bp"),
        ("CpG_CT", "n_cpg_ct", "cpg_bp"),
        ("C_to_A_ox", "n_ca_ox", "cg_bp"),
        ("ALL_SNV", "n_all_snv", "callable_bp"),
        ("INDEL", "n_indels", "callable_bp"),
    ]:
        sub = df_bins[df_bins[off_col] > 100].copy()
        y = sub[y_col].values.astype(float)
        offset = np.log(sub[off_col].values.astype(float))

        # Standardize covariates
        gc_z = (sub["gc_frac"].values - sub["gc_frac"].mean()) / sub["gc_frac"].std()
        cpg_z = (sub["cpg_frac"].values - sub["cpg_frac"].mean()) / sub["cpg_frac"].std()
        dn_z = (sub["dnase_frac"].values - sub["dnase_frac"].mean()) / sub["dnase_frac"].std()
        lad_x = sub["lad_frac"].values

        X_base = np.column_stack([np.ones(len(sub)), gc_z, gc_z ** 2, cpg_z, dn_z])
        X_full = np.column_stack([X_base, lad_x])

        # Full-data Poisson GLM for exact GC+CpG+DNase-adjusted LAD rate ratio & LRT
        m_base = sm.GLM(y, X_base, family=sm.families.Poisson(), offset=offset).fit()
        m_full = sm.GLM(y, X_full, family=sm.families.Poisson(), offset=offset).fit()
        beta_lad = float(m_full.params[-1])
        se_lad = float(m_full.bse[-1])
        rr_adj = math.exp(beta_lad)
        rr_adj_lo = math.exp(beta_lad - 1.96 * se_lad)
        rr_adj_hi = math.exp(beta_lad + 1.96 * se_lad)
        lrt_stat = 2.0 * (m_full.llf - m_base.llf)
        lrt_p = float(stats.chi2.sf(max(0.0, lrt_stat), df=1))

        # 5-fold chromosome-held-out Poisson deviance
        dev_base_oos = 0.0
        dev_full_oos = 0.0
        for fold in range(5):
            tr = (sub["fold"].values != fold)
            te = ~tr
            mb_f = sm.GLM(y[tr], X_base[tr], family=sm.families.Poisson(), offset=offset[tr]).fit()
            mf_f = sm.GLM(y[tr], X_full[tr], family=sm.families.Poisson(), offset=offset[tr]).fit()
            mu_b = np.clip(mb_f.predict(X_base[te], offset=offset[te]), 1e-12, None)
            mu_f = np.clip(mf_f.predict(X_full[te], offset=offset[te]), 1e-12, None)
            yt = y[te]
            # Exact Poisson deviance: 2 * sum(y * log(y/mu) - (y - mu))
            nz = yt > 0
            dev_base_oos += float(2.0 * (np.sum(yt[nz] * np.log(yt[nz] / mu_b[nz])) - np.sum(yt - mu_b)))
            dev_full_oos += float(2.0 * (np.sum(yt[nz] * np.log(yt[nz] / mu_f[nz])) - np.sum(yt - mu_f)))

        delta_dev_oos = dev_base_oos - dev_full_oos

        # Also check GC-matched LAD vs iLAD within narrow middle GC band [0.38, 0.44]
        mid_gc = sub[(sub["gc_frac"] >= 0.38) & (sub["gc_frac"] <= 0.44)]
        lad_hi = mid_gc[mid_gc["lad_frac"] >= 0.8]
        lad_lo = mid_gc[mid_gc["lad_frac"] <= 0.2]
        r_mid_lad = lad_hi[y_col].sum() / max(1, lad_hi[off_col].sum())
        r_mid_ilad = lad_lo[y_col].sum() / max(1, lad_lo[off_col].sum())
        rr_gc_matched = r_mid_lad / max(1e-18, r_mid_ilad)

        glm_rows.append({
            "channel": ch_label,
            "n_bins_100kb": len(sub),
            "total_events": int(y.sum()),
            "beta_LAD_adjusted": round(beta_lad, 5),
            "se_beta_LAD": round(se_lad, 5),
            "R_LAD_iLAD_GC_CpG_DNase_adjusted": round(rr_adj, 4),
            "adj_CI95_lo": round(rr_adj_lo, 4),
            "adj_CI95_hi": round(rr_adj_hi, 4),
            "LRT_chi2": round(lrt_stat, 2),
            "LRT_p": lrt_p,
            "OOS_dev_base": round(dev_base_oos, 2),
            "OOS_dev_base_plus_LAD": round(dev_full_oos, 2),
            "OOS_delta_Dev": round(delta_dev_oos, 2),
            "GC_matched_38_44_R_LAD_iLAD": round(rr_gc_matched, 4),
        })

    df_c2b = pd.DataFrame(glm_rows)
    out_c2b = os.path.join(DATA_DIR, "c2b_100kb_bin_heldout_glm_audit.csv")
    df_c2b.to_csv(out_c2b, index=False)
    print("\nC2b 100-kb Bin Out-of-Sample GLM (Adjusted for GC%, GC^2, CpG, DNase):")
    print(df_c2b[["channel", "total_events", "R_LAD_iLAD_GC_CpG_DNase_adjusted",
                  "adj_CI95_lo", "adj_CI95_hi", "OOS_delta_Dev", "GC_matched_38_44_R_LAD_iLAD", "LRT_p"]].to_string(index=False))

    return df_c2, df_c2b, opp, dbs_counts, sample_counts, n_ad_excluded


# =============================================================================
# MODULE C3: Comparative 15-Species Mammalian Crypt Benchmark (Cagan et al. 2022)
# =============================================================================
def run_module_c3():
    print("\n" + "=" * 78)
    print("MODULE C3: Comparative 15-Species Mammalian Crypt Benchmark (Cagan et al. 2022)")
    print("=" * 78)

    mo7 = pd.read_excel(os.path.join(OPEN_DIR, "41586_2022_4618_MOESM7_ESM.xlsx"))
    mo9 = pd.read_excel(os.path.join(OPEN_DIR, "41586_2022_4618_MOESM9_ESM.xlsx"))

    # Clean species summary from MOESM7 (exclude Harbour porpoise with NaN age)
    mo7_valid = mo7.dropna(subset=["Age (years)", "Substitution rate per year"]).copy()
    sp_agg = mo7_valid.groupby("Species").agg(
        n_crypts=("Sample", "count"),
        n_individuals=("Individual", "nunique"),
        mean_age_yr=("Age (years)", "mean"),
        mean_genome_Gb=("Analyzable genome size (bp)", lambda x: x.mean() / 1e9),
        emp_sbs_per_yr=("Substitution rate per year", "mean"),
        emp_sbs_se=("Substitution rate per year", "sem"),
        emp_indel_per_yr=("Indel rate per year", "mean"),
        emp_indel_se=("Indel rate per year", "sem"),
        emp_sbs1_per_yr=("SBS1 rate per year", "mean"),
        emp_sbsb_per_yr=("SBSB rate per year", "mean"),
        emp_sbsc_per_yr=("SBSC rate per year", "mean"),
    ).reset_index()

    # Merge MOESM9 life-history data
    lh = mo9[["Species", "Adult mass (g) [AnAge]", "Maximum longevity (y) [AnAge]",
              "Lifespan_80 (y) [Species 360/Human Mortality Database]"]].copy()
    lh.columns = ["Species", "adult_mass_g", "max_longevity_yr", "lifespan_80_yr"]
    df = sp_agg.merge(lh, on="Species", how="inner")

    # End-of-lifespan (Lifespan_80) cumulative burdens
    df["emp_eol_sbs"] = df["emp_sbs_per_yr"] * df["lifespan_80_yr"]
    df["emp_eol_indel"] = df["emp_indel_per_yr"] * df["lifespan_80_yr"]
    df["emp_eol_sbsc_ox"] = df["emp_sbsc_per_yr"] * df["lifespan_80_yr"]
    df["emp_indel_to_sbs_ratio"] = df["emp_indel_per_yr"] / df["emp_sbs_per_yr"]
    df["emp_nonSBS1_frac"] = (df["emp_sbsb_per_yr"] + df["emp_sbsc_per_yr"]) / df["emp_sbs_per_yr"]

    # Join Workstream B forward in silico predictions where species match
    b2_path = os.path.join(DATA_DIR, "b2_cross_species_somatic_aging_trajectories.csv")
    b2 = pd.read_csv(b2_path)
    b2_end = b2[(b2["regime"] == "Diurnal_24h_Aligned") & (b2["frac_lifespan"] == 1.0)].copy()
    name_map = {
        "Mus musculus": "Mouse",
        "Rattus norvegicus": "Rat",
        "Canis lupus familiaris": "Dog",
        "Heterocephalus glaber": "Naked mole-rat",
        "Homo sapiens": "Human",
    }
    b2_end["Species"] = b2_end["species"].map(name_map)
    b2_sub = b2_end[["Species", "snv_per_cell_yr", "indel_per_cell_yr", "cum_snv_cell", "R_LAD_Eu_nonCpG_CT"]].rename(
        columns={
            "snv_per_cell_yr": "sim_B_snv_per_yr",
            "indel_per_cell_yr": "sim_B_indel_per_yr",
            "cum_snv_cell": "sim_B_eol_snv",
            "R_LAD_Eu_nonCpG_CT": "sim_B_R_LAD_Eu_nonCpG",
        }
    )
    df = df.merge(b2_sub, on="Species", how="left")

    # Also compute universal 1/Lifespan_80 zero-intercept & log-log allometric fits across all 15 species
    inv_L = 1.0 / df["lifespan_80_yr"].values
    k_sbs = float(np.sum(inv_L * df["emp_sbs_per_yr"].values) / np.sum(inv_L ** 2))
    k_ind = float(np.sum(inv_L * df["emp_indel_per_yr"].values) / np.sum(inv_L ** 2))
    k_sbsc = float(np.sum(inv_L * df["emp_sbsc_per_yr"].values) / np.sum(inv_L ** 2))

    df["pred_invL_sbs_yr"] = k_sbs * inv_L
    df["pred_invL_indel_yr"] = k_ind * inv_L

    # Log-log allometric scaling
    lx = np.log10(df["lifespan_80_yr"].values)
    ly_sbs = np.log10(df["emp_sbs_per_yr"].values)
    ly_ind = np.log10(df["emp_indel_per_yr"].values)
    ly_sbsc = np.log10(df["emp_sbsc_per_yr"].values)

    reg_sbs = stats.linregress(lx, ly_sbs)
    reg_ind = stats.linregress(lx, ly_ind)
    reg_sbsc = stats.linregress(lx, ly_sbsc)
    r_inv_sbs, p_inv_sbs = stats.pearsonr(inv_L, df["emp_sbs_per_yr"].values)
    r_inv_ind, p_inv_ind = stats.pearsonr(inv_L, df["emp_indel_per_yr"].values)
    r_inv_sbsc, p_inv_sbsc = stats.pearsonr(inv_L, df["emp_sbsc_per_yr"].values)

    # Compare Workstream B simulator vs Cagan 5 matched mammalian species
    matched = df.dropna(subset=["sim_B_snv_per_yr"])
    r_sim_emp, p_sim_emp = stats.pearsonr(np.log10(matched["sim_B_snv_per_yr"]), np.log10(matched["emp_sbs_per_yr"]))
    rho_sim_emp, prho_sim_emp = stats.spearmanr(matched["sim_B_snv_per_yr"], matched["emp_sbs_per_yr"])
    r_sim_ind, p_sim_ind = stats.pearsonr(np.log10(matched["sim_B_indel_per_yr"]), np.log10(matched["emp_indel_per_yr"]))

    df = df.sort_values("lifespan_80_yr")
    out_c3 = os.path.join(DATA_DIR, "c3_cagan_mammalian_lifespan_benchmark.csv")
    df.to_csv(out_c3, index=False)

    print(df[["Species", "n_crypts", "lifespan_80_yr", "emp_sbs_per_yr", "emp_indel_per_yr",
              "emp_sbsc_per_yr", "emp_eol_sbs", "sim_B_snv_per_yr"]].round(2).to_string(index=False))

    c3_metrics = {
        "n_species": int(len(df)),
        "n_crypts_age_resolved": int(df["n_crypts"].sum()),
        "lifespan_80_fold_range": round(float(df["lifespan_80_yr"].max() / df["lifespan_80_yr"].min()), 2),
        "eol_sbs_fold_range": round(float(df["emp_eol_sbs"].max() / df["emp_eol_sbs"].min()), 2),
        "eol_sbs_min": round(float(df["emp_eol_sbs"].min()), 1),
        "eol_sbs_max": round(float(df["emp_eol_sbs"].max()), 1),
        "eol_sbs_median": round(float(df["emp_eol_sbs"].median()), 1),
        "zero_intercept_k_sbs": round(k_sbs, 1),
        "zero_intercept_k_indel": round(k_ind, 1),
        "zero_intercept_k_sbsc_ox": round(k_sbsc, 1),
        "allometric_slope_sbs": round(float(reg_sbs.slope), 4),
        "allometric_r2_sbs": round(float(reg_sbs.rvalue ** 2), 4),
        "allometric_p_sbs": float(reg_sbs.pvalue),
        "allometric_slope_indel": round(float(reg_ind.slope), 4),
        "allometric_r2_indel": round(float(reg_ind.rvalue ** 2), 4),
        "allometric_p_indel": float(reg_ind.pvalue),
        "allometric_slope_sbsc_ox": round(float(reg_sbsc.slope), 4),
        "allometric_r2_sbsc_ox": round(float(reg_sbsc.rvalue ** 2), 4),
        "allometric_p_sbsc_ox": float(reg_sbsc.pvalue),
        "inv_lifespan_r_sbs": round(float(r_inv_sbs), 4),
        "inv_lifespan_r_indel": round(float(r_inv_ind), 4),
        "inv_lifespan_r_sbsc": round(float(r_inv_sbsc), 4),
        "sim_B_vs_Cagan_5sp_log_r_snv": round(float(r_sim_emp), 4),
        "sim_B_vs_Cagan_5sp_log_p_snv": float(p_sim_emp),
        "sim_B_vs_Cagan_5sp_spearman_rho_snv": round(float(rho_sim_emp), 4),
        "sim_B_vs_Cagan_5sp_log_r_indel": round(float(r_sim_ind), 4),
        "sim_B_vs_Cagan_5sp_log_p_indel": float(p_sim_ind),
    }
    print("\nC3 Mammalian Scaling & Simulator Validation Metrics:")
    print(json.dumps(c3_metrics, indent=2))
    return df, c3_metrics


def main():
    t0 = time.time()
    chrom_len, hg38_lads, lad_idx, cpg_ivs, dnase_ivs, dnase_idx, df_c1, lift_stats = run_module_c1()
    df_c2, df_c2b, opp, dbs_counts, sample_counts, n_ad_excluded = run_module_c2(chrom_len, hg38_lads, lad_idx, dnase_idx)
    df_c3, c3_metrics = run_module_c3()

    pooled = df_c2[df_c2["tissue"] == "ALL_DARK_TISSUES_POOLED"].set_index("channel")
    glm_idx = df_c2b.set_index("channel")
    c1_idx = df_c1.set_index("element_class")

    summary = {
        "runtime_s": round(time.time() - t0, 2),
        "quarantine_verification": {
            "controlled_access_used": False,
            "avian_or_retail_samples_used": False,
            "ad_neurons_excluded": int(n_ad_excluded),
            "normal_dark_human_samples": int(sum(sample_counts.values())),
            "normal_dark_human_tissues": int(len(sample_counts)),
        },
        "c1_grch38_spatial_partition": {
            "hg38_lad_bp": int(lift_stats["bp_out"]),
            "hg38_lad_pct_autosomes": round(100.0 * lift_stats["bp_out"] / sum(chrom_len.values()), 2),
            "har2649_pct_in_LAD": float(c1_idx.loc["HARs (Pollard/2xHAR, n=2649 track)", "pct_elements_in_LAD"]),
            "hars312_pct_in_LAD": float(c1_idx.loc["HARs (Zoonomia conserved, n=312)", "pct_elements_in_LAD"]),
            "haqers_pct_in_LAD": float(c1_idx.loc["HAQERs (Mangan 2023, n=1581)", "pct_elements_in_LAD"]),
            "LINE1_all_pct_bp_in_LAD": float(c1_idx.loc["LINE-1 (all L1)", "pct_bp_in_LAD"]),
            "LINE1_all_LAD_OR": float(c1_idx.loc["LINE-1 (all L1)", "LAD_enrichment_OR"]),
            "LINE1_young_LAD_OR": float(c1_idx.loc["LINE-1 (young hominoid L1HS/PA2-3)", "LAD_enrichment_OR"]),
            "Alu_pct_bp_in_LAD": float(c1_idx.loc["Alu (SINE/Alu)", "pct_bp_in_LAD"]),
            "Alu_LAD_OR": float(c1_idx.loc["Alu (SINE/Alu)", "LAD_enrichment_OR"]),
            "SVA_LAD_OR": float(c1_idx.loc["SVA (Retroposon/SVA)", "LAD_enrichment_OR"]),
            "HERV_LTR_LAD_OR": float(c1_idx.loc["HERV/LTR (LTR/ERV*)", "LAD_enrichment_OR"]),
            "DNase_euchromatin_LAD_OR": float(c1_idx.loc["ENCODE DNase-Accessible Euchromatin", "LAD_enrichment_OR"]),
        },
        "c2_pooled_dark_human_lad_vs_ilad": {
            ch: {
                "n_LAD": int(pooled.loc[ch, "n_LAD"]),
                "n_iLAD": int(pooled.loc[ch, "n_iLAD"]),
                "R_LAD_over_iLAD": float(pooled.loc[ch, "R_LAD_over_iLAD"]),
                "CI95": [float(pooled.loc[ch, "CI95_lo"]), float(pooled.loc[ch, "CI95_hi"])],
                "R_LAD_over_iLAD_DNase": float(pooled.loc[ch, "R_LAD_over_iLAD_DNase"]),
                "BH_FDR_q": float(pooled.loc[ch, "BH_FDR_q"]),
            }
            for ch in pooled.index
        },
        "c2_tandem_dbs": {
            "ANY_DBS_LAD": int(dbs_counts["ALL_DARK_TISSUES_POOLED"][("LAD", "ANY_DBS")]),
            "ANY_DBS_iLAD": int(dbs_counts["ALL_DARK_TISSUES_POOLED"][("iLAD", "ANY_DBS")]),
            "CC_TT_DBS_LAD": int(dbs_counts["ALL_DARK_TISSUES_POOLED"][("LAD", "CC_TT_DBS")]),
            "CC_TT_DBS_iLAD": int(dbs_counts["ALL_DARK_TISSUES_POOLED"][("iLAD", "CC_TT_DBS")]),
        },
        "c2b_100kb_glm_heldout": {
            ch: {
                "R_LAD_iLAD_adjusted": float(glm_idx.loc[ch, "R_LAD_iLAD_GC_CpG_DNase_adjusted"]),
                "adj_CI95": [float(glm_idx.loc[ch, "adj_CI95_lo"]), float(glm_idx.loc[ch, "adj_CI95_hi"])],
                "OOS_delta_Dev": float(glm_idx.loc[ch, "OOS_delta_Dev"]),
                "GC_matched_38_44_R": float(glm_idx.loc[ch, "GC_matched_38_44_R_LAD_iLAD"]),
                "LRT_p": float(glm_idx.loc[ch, "LRT_p"]),
            }
            for ch in glm_idx.index
        },
        "c3_cagan_mammalian_benchmark": c3_metrics,
    }
    out_json = os.path.join(DATA_DIR, "workstream_c_empirical_summary.json")
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nWorkstream C complete in {summary['runtime_s']}s. Saved {out_json}.")


if __name__ == "__main__":
    main()
