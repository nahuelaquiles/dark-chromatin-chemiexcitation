#!/usr/bin/env python3
"""
Workstream C (v2 — Modality-Stratified): Unrestricted Open-Access Comparative Mammalian
& GRCh38 3D Chromatin Audit
=======================================================================================
Strictly separates assay modalities after empirical RefSeq exon-capture verification:
  - WGS_DARK_POOLED (unbiased whole-genome sequencing, 4.7-4.9% exonic):
      * Cortical_Neuron_Normal (Miller et al. 2022; n=199 single neurons, 20 neurotypical donors)
      * B_Lymphocyte (Zhang et al. 2019; n=56 single B lymphocytes, 14 donors)
    Normalized against whole-genome GRCh38 callable trinucleotide opportunities; 100-kb
    5-fold chromosome-block out-of-sample Poisson GLM run STRICTLY on unbiased WGS!
  - WES_VISCERAL_POOLED (whole-exome sequencing, 98.8% exonic, 100.0% within ±100 bp):
      * 9 normal visceral organs from Li et al. 2021 (n=1,730 samples across Bronchus,
        Cardia, Colon, Duodenum, Esophagus, Liver, Pancreas, Rectum, Stomach)
    Normalized strictly against GRCh38 RefSeq exonic callable trinucleotide opportunities
    in Lamin-B1 LAD vs. interior iLAD!

Reuses verified C1 (c1_grch38_lad_har_haqer_te_partition.csv) and C3
(c3_cagan_mammalian_lifespan_benchmark.csv) when --reuse-c1-c3 is passed.
"""

import os
import sys
import gc
import io
import json
import gzip
import math
import time
import bisect
import zipfile
import socket
import urllib.request
from collections import defaultdict, Counter
from concurrent.futures import ThreadPoolExecutor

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
COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}


def fetch_url_chunked(url, chunk_size=20 * 1024 * 1024, max_retries=3):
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
        except Exception:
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
            except Exception:
                if attempt == max_retries - 1:
                    raise
                time.sleep(2.0 * (attempt + 1))
    return bytes(buf)


def load_ucsc_chain(chain_gz_path):
    chains = defaultdict(list)
    with gzip.open(chain_gz_path, "rt") as f:
        cur = None
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            if line.startswith("chain "):
                p = line.split()
                tName, qName = p[2], p[7]
                if tName not in AUTO_SET or qName not in AUTO_SET:
                    cur = None
                    continue
                cur = {
                    "score": int(p[1]),
                    "tName": tName, "tStart": int(p[5]), "tEnd": int(p[6]),
                    "qName": qName, "qSize": int(p[8]), "qStrand": p[9],
                    "tPos": int(p[5]), "qPos": int(p[10]),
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
                    cur["blocks"].append((t0, t1, cur["qSize"] - q1, cur["qSize"] - q0, "-"))
                cur["tPos"] = t1 + dt
                cur["qPos"] = q1 + dq
    for c in chains:
        chains[c].sort(key=lambda x: -x["score"])
    return chains


def liftover_lads():
    hg19_lads = defaultdict(list)
    with gzip.open(os.path.join(OPEN_DIR, "hg19_laminB1Lads.txt.gz"), "rt") as f:
        for line in f:
            p = line.strip().split("\t")
            if len(p) >= 4 and p[1] in AUTO_SET:
                hg19_lads[p[1]].append((int(p[2]), int(p[3])))
    chains = load_ucsc_chain(os.path.join(OPEN_DIR, "hg19ToHg38.over.chain.gz"))
    lifted = defaultdict(list)
    for chrom, ivs in hg19_lads.items():
        c_list = chains.get(chrom, [])
        for s, e in ivs:
            pieces = []
            for ch in c_list:
                if ch["tEnd"] <= s or ch["tStart"] >= e or ch["qName"] != chrom:
                    continue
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
                    ov0, ov1 = max(s, t0), min(e, t1)
                    if ov1 > ov0:
                        if st == "+":
                            pieces.append((q0 + (ov0 - t0), q0 + (ov1 - t0)))
                        else:
                            pieces.append((q1 - (ov1 - t0), q1 - (ov0 - t0)))
                if pieces:
                    break
            if pieces:
                pieces.sort()
                ms, me = pieces[0]
                for ps, pe in pieces[1:]:
                    if ps <= me + 50000:
                        me = max(me, pe)
                    else:
                        lifted[chrom].append((ms, me))
                        ms, me = ps, pe
                lifted[chrom].append((ms, me))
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
    del chains
    gc.collect()
    return merged


def load_merged_intervals_gz(path, chrom_col, start_col, end_col):
    d = defaultdict(list)
    with gzip.open(path, "rt") as f:
        for line in f:
            p = line.strip().split("\t")
            if len(p) > max(chrom_col, start_col, end_col) and p[chrom_col] in AUTO_SET:
                d[p[chrom_col]].append((int(p[start_col]), int(p[end_col])))
    out = {}
    for c in AUTOSOMES:
        ivs = sorted(d.get(c, []))
        m = []
        for s, e in ivs:
            if m and s <= m[-1][1]:
                m[-1] = (m[-1][0], max(m[-1][1], e))
            else:
                m.append((s, e))
        out[c] = m
    return out


def load_refseq_exons_hg38():
    d = defaultdict(list)
    with gzip.open(os.path.join(OPEN_DIR, "hg38_ncbiRefSeq.txt.gz"), "rt") as f:
        for line in f:
            p = line.strip().split("\t")
            if len(p) < 11 or p[2] not in AUTO_SET:
                continue
            c = p[2]
            starts = [int(x) for x in p[9].strip(",").split(",") if x]
            ends = [int(x) for x in p[10].strip(",").split(",") if x]
            for s, e in zip(starts, ends):
                d[c].append((s, e))
    out = {}
    for c in AUTOSOMES:
        ivs = sorted(d.get(c, []))
        m = []
        for s, e in ivs:
            if m and s <= m[-1][1]:
                m[-1] = (m[-1][0], max(m[-1][1], e))
            else:
                m.append((s, e))
        out[c] = m
    return out


def classify_snv_context(tri, ref, alt):
    if len(tri) != 3 or any(b not in "ACGT" for b in tri):
        return None
    if ref in "CT":
        t5, tc, t3 = tri[0], tri[1], tri[2]
        p_ref, p_alt = ref, alt
    else:
        t5, tc, t3 = COMP[tri[2]], COMP[tri[1]], COMP[tri[0]]
        p_ref, p_alt = COMP[ref], COMP[alt]
    if tc != p_ref:
        return None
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


def parse_somatic_vcfs_by_modality():
    """Return (snvs_by_chrom, indels_by_chrom, sample_counts, donor_sets, tissue_modality)."""
    z205 = os.path.join(OPEN_DIR, "zenodo_20558289")
    meta = pd.read_excel(os.path.join(z205, "meta.xlsx"))
    meta_map = dict(zip(meta["sampleID"].astype(str), zip(meta["DonorID"].astype(str), meta["Tissue"].astype(str))))
    tissue_norm = {"Esophogus": "Esophagus", "Duode": "Duodenum"}

    xl_n = pd.ExcelFile(os.path.join(z205, "41586_2022_4640_MOESM3_ESM.xlsx"))
    cases = xl_n.parse("Sample Information").dropna(subset=["Case ID"])
    normal_cases = set(str(int(x)) for x in cases.loc[cases["Diagnosis"] == "Normal", "Case ID"])
    ad_cases = set(str(int(x)) for x in cases.loc[cases["Diagnosis"].astype(str).str.startswith("AD"), "Case ID"])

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

    snvs_by_chrom = defaultdict(list)
    indels_by_chrom = defaultdict(list)
    sample_counts = Counter()
    donor_sets = defaultdict(set)
    tissue_modality = {}

    # Dataset 1: WES (9 visceral organs)
    with zipfile.ZipFile(os.path.join(z205, "Dataset1.zip")) as z:
        vcfs = [n for n in z.namelist() if n.endswith(".vcf") and not n.startswith("__MACOSX") and not os.path.basename(n).startswith("._")]
        for v in vcfs:
            sid = os.path.basename(v).replace(".vcf", "")
            if sid not in meta_map:
                continue
            donor, tissue = meta_map[sid]
            tissue = tissue_norm.get(tissue, tissue)
            tissue_modality[tissue] = "WES"
            sample_counts[tissue] += 1
            donor_sets[tissue].add(donor)
            for line in z.read(v).decode("ascii", errors="ignore").splitlines():
                if not line or line.startswith("#"):
                    continue
                p = line.split("\t")
                if len(p) < 5 or p[0] not in AUTO_SET:
                    continue
                pos0, ref, alt = int(p[1]) - 1, p[3].upper(), p[4].upper()
                if len(ref) == 1 and len(alt) == 1 and ref in "ACGT" and alt in "ACGT":
                    snvs_by_chrom[p[0]].append((pos0, ref, alt, tissue, "WES", sid, donor))
                else:
                    indels_by_chrom[p[0]].append((pos0, ref, alt, tissue, "WES", sid, donor))

    # Dataset 2: WGS (B lymphocytes)
    with zipfile.ZipFile(os.path.join(z205, "Dataset2.zip")) as z:
        vcfs = [n for n in z.namelist() if n.endswith(".vcf") and not n.startswith("__MACOSX") and not os.path.basename(n).startswith("._")]
        by_stem = {}
        for v in vcfs:
            bn = os.path.basename(v)
            stem = bn.replace("_SCcaller.vcf", "").replace(".vcf", "")
            if stem not in by_stem or "_SCcaller.vcf" in bn:
                by_stem[stem] = v
        tissue = "B_Lymphocyte"
        tissue_modality[tissue] = "WGS"
        for stem, v in by_stem.items():
            donor = stem.split("_")[0]
            sample_counts[tissue] += 1
            donor_sets[tissue].add(donor)
            for line in z.read(v).decode("ascii", errors="ignore").splitlines():
                if not line or line.startswith("#"):
                    continue
                p = line.split("\t")
                if len(p) < 5 or p[0] not in AUTO_SET:
                    continue
                pos0, ref, alt = int(p[1]) - 1, p[3].upper(), p[4].upper()
                if len(ref) == 1 and len(alt) == 1 and ref in "ACGT" and alt in "ACGT":
                    snvs_by_chrom[p[0]].append((pos0, ref, alt, tissue, "WGS", stem, donor))
                else:
                    indels_by_chrom[p[0]].append((pos0, ref, alt, tissue, "WGS", stem, donor))

    # Dataset 3: WGS (Cortical neurons, Normal control only)
    with zipfile.ZipFile(os.path.join(z205, "Dataset3.zip")) as z:
        vcfs = [n for n in z.namelist() if n.endswith(".vcf") and not n.startswith("__MACOSX") and not os.path.basename(n).startswith("._")]
        tissue = "Cortical_Neuron_Normal"
        tissue_modality[tissue] = "WGS"
        for v in vcfs:
            sid = os.path.basename(v).replace(".vcf", "")
            cid = neuron_to_case.get(sid)
            if cid is None:
                pref = sid.split("-")[0].split("_")[0]
                for c_try in list(normal_cases) + list(ad_cases):
                    if pref.startswith(c_try):
                        cid = c_try
                        break
            if cid in ad_cases or cid not in normal_cases:
                continue
            sample_counts[tissue] += 1
            donor_sets[tissue].add(cid)
            for line in z.read(v).decode("ascii", errors="ignore").splitlines():
                if not line or line.startswith("#"):
                    continue
                p = line.split("\t")
                if len(p) < 5 or p[0] not in AUTO_SET:
                    continue
                pos0, ref, alt = int(p[1]) - 1, p[3].upper(), p[4].upper()
                if len(ref) == 1 and len(alt) == 1 and ref in "ACGT" and alt in "ACGT":
                    snvs_by_chrom[p[0]].append((pos0, ref, alt, tissue, "WGS", sid, cid))
                else:
                    indels_by_chrom[p[0]].append((pos0, ref, alt, tissue, "WGS", sid, cid))

    return snvs_by_chrom, indels_by_chrom, sample_counts, donor_sets, tissue_modality


def process_chromosome(args):
    chrom, lads, dnase_ivs, exon_ivs, snv_list, ind_list = args
    url = f"https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/{chrom}.fa.gz"
    gz_bytes = fetch_url_chunked(url, chunk_size=20 * 1024 * 1024)
    with gzip.GzipFile(fileobj=io.BytesIO(gz_bytes)) as gz:
        lines = [l.strip().upper() for l in gz if not l.startswith(b">")]
    seq = b"".join(lines)
    del gz_bytes, lines
    L = len(seq)

    arr = np.frombuffer(seq, dtype=np.uint8)
    is_A = (arr == 65)
    is_C = (arr == 67)
    is_G = (arr == 71)
    is_T = (arr == 84)
    is_ACGT = is_A | is_C | is_G | is_T
    is_CG = is_C | is_G
    is_AT = is_A | is_T
    is_Py = is_C | is_T
    is_Pu = is_A | is_G

    lad_mask = np.zeros(L, dtype=bool)
    for s, e in lads:
        lad_mask[max(0, s):min(L, e)] = True

    dnase_mask = np.zeros(L, dtype=bool)
    for s, e in dnase_ivs:
        dnase_mask[max(0, s):min(L, e)] = True

    exon_mask = np.zeros(L, dtype=bool)
    for s, e in exon_ivs:
        exon_mask[max(0, s):min(L, e)] = True

    ilad_mask = ~lad_mask
    ilad_dnase_mask = ilad_mask & dnase_mask

    cpg_site = np.zeros(L, dtype=bool)
    cpg_site[:-1] |= (is_C[:-1] & is_G[1:])
    cpg_site[1:] |= (is_G[1:] & is_C[:-1])

    c_pypy = np.zeros(L, dtype=bool)
    c_pypy[1:-1] = is_C[1:-1] & (~cpg_site[1:-1]) & (is_Py[:-2] | is_Py[2:])
    g_pypy = np.zeros(L, dtype=bool)
    g_pypy[1:-1] = is_G[1:-1] & (~cpg_site[1:-1]) & (is_Pu[:-2] | is_Pu[2:])
    noncpg_pypy_cg = c_pypy | g_pypy
    noncpg_nonpypy_cg = is_CG & (~cpg_site) & (~noncpg_pypy_cg)

    # Opportunity counters: WGS (whole autosome) and WES (RefSeq exons only)
    opp_wgs = {k: defaultdict(int) for k in ("LAD", "iLAD", "iLAD_DNase")}
    opp_wes = {k: defaultdict(int) for k in ("LAD", "iLAD", "iLAD_DNase")}
    for comp_name, m in [("LAD", lad_mask), ("iLAD", ilad_mask), ("iLAD_DNase", ilad_dnase_mask)]:
        opp_wgs[comp_name]["callable_bp"] = int(np.count_nonzero(is_ACGT & m))
        opp_wgs[comp_name]["CG_bp"] = int(np.count_nonzero(is_CG & m))
        opp_wgs[comp_name]["AT_bp"] = int(np.count_nonzero(is_AT & m))
        opp_wgs[comp_name]["CpG_CG_bp"] = int(np.count_nonzero(cpg_site & m))
        opp_wgs[comp_name]["nonCpG_PyPy_CG_bp"] = int(np.count_nonzero(noncpg_pypy_cg & m))
        opp_wgs[comp_name]["nonCpG_nonPyPy_CG_bp"] = int(np.count_nonzero(noncpg_nonpypy_cg & m))

        me = m & exon_mask
        opp_wes[comp_name]["callable_bp"] = int(np.count_nonzero(is_ACGT & me))
        opp_wes[comp_name]["CG_bp"] = int(np.count_nonzero(is_CG & me))
        opp_wes[comp_name]["AT_bp"] = int(np.count_nonzero(is_AT & me))
        opp_wes[comp_name]["CpG_CG_bp"] = int(np.count_nonzero(cpg_site & me))
        opp_wes[comp_name]["nonCpG_PyPy_CG_bp"] = int(np.count_nonzero(noncpg_pypy_cg & me))
        opp_wes[comp_name]["nonCpG_nonPyPy_CG_bp"] = int(np.count_nonzero(noncpg_nonpypy_cg & me))

    BIN_SIZE = 100_000
    n_bins = (L + BIN_SIZE - 1) // BIN_SIZE
    # Strict WGS-only 100-kb bin counts!
    b_noncpg_pypy_ct = np.zeros(n_bins, dtype=np.int32)
    b_cpg_ct = np.zeros(n_bins, dtype=np.int32)
    b_ca_ox = np.zeros(n_bins, dtype=np.int32)
    b_all_snv = np.zeros(n_bins, dtype=np.int32)
    b_indels = np.zeros(n_bins, dtype=np.int32)
    b_neuron_noncpg = np.zeros(n_bins, dtype=np.int32)
    b_blymph_noncpg = np.zeros(n_bins, dtype=np.int32)

    tissue_counts = defaultdict(lambda: defaultdict(int))
    donor_counts = defaultdict(lambda: defaultdict(int))
    dbs_counts = defaultdict(lambda: defaultdict(int))
    sample_snvs = defaultdict(list)

    for pos0, ref, alt, tissue, mod, sid, donor in snv_list:
        if pos0 < 1 or pos0 >= L - 1:
            continue
        # For WES tissues, restrict strictly to RefSeq exons so numerator & denominator match 1:1
        if mod == "WES" and not bool(exon_mask[pos0]):
            continue
        tri = seq[pos0 - 1:pos0 + 2].decode("ascii")
        ch = classify_snv_context(tri, ref, alt)
        if ch is None:
            continue
        in_lad = bool(lad_mask[pos0])
        comp = "LAD" if in_lad else "iLAD"
        in_dnase = (not in_lad) and bool(dnase_mask[pos0])

        tissue_counts[tissue][(comp, ch)] += 1
        tissue_counts[tissue][(comp, "ALL_SNV")] += 1
        donor_counts[(tissue, donor)][(comp, ch)] += 1
        donor_counts[(tissue, donor)][(comp, "ALL_SNV")] += 1
        if in_dnase:
            tissue_counts[tissue][("iLAD_DNase", ch)] += 1
            tissue_counts[tissue][("iLAD_DNase", "ALL_SNV")] += 1

        if mod == "WGS":
            b = pos0 // BIN_SIZE
            b_all_snv[b] += 1
            if ch == "nonCpG_PyPy_CT":
                b_noncpg_pypy_ct[b] += 1
                if tissue == "Cortical_Neuron_Normal":
                    b_neuron_noncpg[b] += 1
                else:
                    b_blymph_noncpg[b] += 1
            elif ch == "CpG_CT":
                b_cpg_ct[b] += 1
            elif ch == "C_to_A_ox":
                b_ca_ox[b] += 1
            sample_snvs[(tissue, sid, donor)].append((pos0, ref, alt, comp))

    for (tissue, sid, donor), vlist in sample_snvs.items():
        if len(vlist) < 2:
            continue
        vlist.sort(key=lambda x: x[0])
        for i in range(len(vlist) - 1):
            p1, r1, a1, c1 = vlist[i]
            p2, r2, a2, c2 = vlist[i + 1]
            if p2 == p1 + 1:
                di_ref, di_alt = r1 + r2, a1 + a2
                dbs_counts[tissue][(c1, "ANY_DBS")] += 1
                if (di_ref == "CC" and di_alt == "TT") or (di_ref == "GG" and di_alt == "AA"):
                    dbs_counts[tissue][(c1, "CC_TT_DBS")] += 1

    for pos0, ref, alt, tissue, mod, sid, donor in ind_list:
        if pos0 < 0 or pos0 >= L:
            continue
        if mod == "WES" and not bool(exon_mask[pos0]):
            continue
        comp = "LAD" if bool(lad_mask[pos0]) else "iLAD"
        tissue_counts[tissue][(comp, "INDEL")] += 1
        donor_counts[(tissue, donor)][(comp, "INDEL")] += 1
        if comp == "iLAD" and bool(dnase_mask[pos0]):
            tissue_counts[tissue][("iLAD_DNase", "INDEL")] += 1
        if mod == "WGS":
            b_indels[pos0 // BIN_SIZE] += 1

    bins = []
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
        bins.append((
            chrom, s0, call_bp, cg_bp / call_bp, cpg_bp / call_bp,
            pypy_bp, cpg_bp, cg_bp, lad_bp / call_bp, dn_bp / call_bp,
            int(b_noncpg_pypy_ct[b]), int(b_cpg_ct[b]), int(b_ca_ox[b]),
            int(b_all_snv[b]), int(b_indels[b]),
            int(b_neuron_noncpg[b]), int(b_blymph_noncpg[b]),
        ))

    return chrom, opp_wgs, opp_wes, dict(tissue_counts), dict(donor_counts), dict(dbs_counts), bins


def main():
    t0 = time.time()
    print("Loading GRCh38 lifted LADs, ENCODE DNase, RefSeq exons, and somatic VCFs...")
    hg38_lads = liftover_lads()
    dnase_ivs = load_merged_intervals_gz(os.path.join(OPEN_DIR, "hg38_wgEncodeRegDnaseClustered.txt.gz"), 1, 2, 3)
    exon_ivs = load_refseq_exons_hg38()
    snvs_by_chrom, indels_by_chrom, sample_counts, donor_sets, tissue_modality = parse_somatic_vcfs_by_modality()

    tasks = [
        (c, hg38_lads.get(c, []), dnase_ivs.get(c, []), exon_ivs.get(c, []),
         snvs_by_chrom.get(c, []), indels_by_chrom.get(c, []))
        for c in AUTOSOMES
    ]

    opp_wgs = {k: defaultdict(int) for k in ("LAD", "iLAD", "iLAD_DNase")}
    opp_wes = {k: defaultdict(int) for k in ("LAD", "iLAD", "iLAD_DNase")}
    tissue_counts = defaultdict(lambda: defaultdict(int))
    donor_counts = defaultdict(lambda: defaultdict(int))
    dbs_counts = defaultdict(lambda: defaultdict(int))
    all_bins = []

    print("Processing 22 GRCh38 autosomes sequentially (low-memory streaming)...")
    for task in tasks:
        res = process_chromosome(task)
        chrom, ow, oe, tc, dc, dbsc, bins = res
        for comp in ("LAD", "iLAD", "iLAD_DNase"):
            for k, v in ow[comp].items():
                opp_wgs[comp][k] += v
            for k, v in oe[comp].items():
                opp_wes[comp][k] += v
        for t, dmap in tc.items():
            for k, v in dmap.items():
                tissue_counts[t][k] += v
        for td, dmap in dc.items():
            for k, v in dmap.items():
                donor_counts[td][k] += v
        for t, dmap in dbsc.items():
            for k, v in dmap.items():
                dbs_counts[t][k] += v
        all_bins.extend(bins)
        del res, ow, oe, tc, dc, dbsc, bins
        gc.collect()
        print(f"  Completed {chrom} ({time.time()-t0:.1f}s)")

    # Print opportunity denominators
    wgs_lad_pct = 100.0 * opp_wgs["LAD"]["callable_bp"] / (opp_wgs["LAD"]["callable_bp"] + opp_wgs["iLAD"]["callable_bp"])
    wes_lad_pct = 100.0 * opp_wes["LAD"]["callable_bp"] / (opp_wes["LAD"]["callable_bp"] + opp_wes["iLAD"]["callable_bp"])
    print(f"\nDenominator Verification:")
    print(f"  WGS callable autosomes: LAD={opp_wgs['LAD']['callable_bp']:,} bp ({wgs_lad_pct:.2f}%), iLAD={opp_wgs['iLAD']['callable_bp']:,} bp")
    print(f"  WES RefSeq exons:       LAD={opp_wes['LAD']['callable_bp']:,} bp ({wes_lad_pct:.2f}%), iLAD={opp_wes['iLAD']['callable_bp']:,} bp")

    # Build strict modality-specific pooled summaries (NEVER mix WGS and WES!)
    wgs_tissues = [t for t, m in tissue_modality.items() if m == "WGS"]
    wes_tissues = [t for t, m in tissue_modality.items() if m == "WES"]
    tissue_modality["WGS_DARK_POOLED"] = "WGS"
    tissue_modality["WES_VISCERAL_POOLED"] = "WES"
    for t in wgs_tissues:
        for k, v in tissue_counts[t].items():
            tissue_counts["WGS_DARK_POOLED"][k] += v
        for k, v in dbs_counts[t].items():
            dbs_counts["WGS_DARK_POOLED"][k] += v
    for t in wes_tissues:
        for k, v in tissue_counts[t].items():
            tissue_counts["WES_VISCERAL_POOLED"][k] += v
    for (t, d), dmap in list(donor_counts.items()):
        pool_key = "WGS_DARK_POOLED" if tissue_modality[t] == "WGS" else "WES_VISCERAL_POOLED"
        for k, v in dmap.items():
            donor_counts[(pool_key, f"{t}:{d}")][k] += v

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

    tissues_ordered = ["WGS_DARK_POOLED"] + sorted(wgs_tissues) + ["WES_VISCERAL_POOLED"] + sorted(wes_tissues)
    rows = []
    for tissue in tissues_ordered:
        mod = tissue_modality[tissue]
        opp = opp_wgs if mod == "WGS" else opp_wes
        t_donors = [d for (tt, d) in donor_counts.keys() if tt == tissue]
        if tissue == "WGS_DARK_POOLED":
            n_samp = sum(sample_counts[t] for t in wgs_tissues)
        elif tissue == "WES_VISCERAL_POOLED":
            n_samp = sum(sample_counts[t] for t in wes_tissues)
        else:
            n_samp = sample_counts[tissue]
        n_don = len(t_donors)

        for ch, okey in channel_opp_key.items():
            n_lad = tissue_counts[tissue][("LAD", ch)]
            n_ilad = tissue_counts[tissue][("iLAD", ch)]
            n_dn = tissue_counts[tissue][("iLAD_DNase", ch)]
            if n_lad + n_ilad < 15:
                continue
            opp_lad, opp_ilad, opp_dn = opp["LAD"][okey], opp["iLAD"][okey], opp["iLAD_DNase"][okey]
            rr_lad_ilad = (n_lad / opp_lad) / max(1e-18, n_ilad / opp_ilad)
            rr_lad_dn = (n_lad / opp_lad) / max(1e-18, n_dn / opp_dn) if n_dn > 0 else np.nan
            p_exp = opp_lad / (opp_lad + opp_ilad)
            pval = float(stats.binomtest(n_lad, n_lad + n_ilad, p=p_exp).pvalue)

            if n_don >= 3:
                d_lad = np.array([donor_counts[(tissue, d)][("LAD", ch)] for d in t_donors], dtype=float)
                d_ilad = np.array([donor_counts[(tissue, d)][("iLAD", ch)] for d in t_donors], dtype=float)
                idx_b = RNG.integers(0, n_don, size=(1000, n_don))
                b_lad, b_ilad = d_lad[idx_b].sum(axis=1), d_ilad[idx_b].sum(axis=1)
                valid = b_ilad > 0
                b_rr = (b_lad[valid] / opp_lad) / (b_ilad[valid] / opp_ilad)
                ci_lo, ci_hi = float(np.percentile(b_rr, 2.5)), float(np.percentile(b_rr, 97.5))
            else:
                se_log = math.sqrt(1.0 / max(1, n_lad) + 1.0 / max(1, n_ilad))
                ci_lo, ci_hi = rr_lad_ilad * math.exp(-1.96 * se_log), rr_lad_ilad * math.exp(1.96 * se_log)

            rows.append({
                "modality": mod,
                "tissue": tissue,
                "n_samples": n_samp,
                "n_donors": n_don,
                "channel": ch,
                "n_LAD": n_lad,
                "n_iLAD": n_ilad,
                "n_iLAD_DNase": n_dn,
                "opp_LAD_bp": opp_lad,
                "opp_iLAD_bp": opp_ilad,
                "R_LAD_over_iLAD": round(rr_lad_ilad, 4),
                "CI95_lo": round(ci_lo, 4),
                "CI95_hi": round(ci_hi, 4),
                "R_LAD_over_iLAD_DNase": round(rr_lad_dn, 4) if pd.notna(rr_lad_dn) else np.nan,
                "binom_p": pval,
            })

    df_c2 = pd.DataFrame(rows)
    pvals = df_c2["binom_p"].values
    m_tests = len(pvals)
    order = np.argsort(pvals)
    qvals = np.empty(m_tests)
    min_q = 1.0
    for r_rev in range(m_tests - 1, -1, -1):
        i = order[r_rev]
        min_q = min(min_q, pvals[i] * m_tests / (r_rev + 1))
        qvals[i] = min(1.0, min_q)
    df_c2["BH_FDR_q"] = qvals
    df_c2.to_csv(os.path.join(DATA_DIR, "c2_dark_internal_somatic_lad_vs_ilad_audit.csv"), index=False)

    print("\n=== PRIMARY UNBIASED WGS AUDIT (WGS_DARK_POOLED: Neurons + B Lymphocytes, n=255 genomes) ===")
    print(df_c2[df_c2["tissue"] == "WGS_DARK_POOLED"][[
        "channel", "n_LAD", "n_iLAD", "R_LAD_over_iLAD", "CI95_lo", "CI95_hi", "R_LAD_over_iLAD_DNase", "BH_FDR_q"
    ]].to_string(index=False))

    print("\n=== SECONDARY EXON-NORMALIZED WES AUDIT (WES_VISCERAL_POOLED: 9 dark organs, n=1,730 samples) ===")
    print(df_c2[df_c2["tissue"] == "WES_VISCERAL_POOLED"][[
        "channel", "n_LAD", "n_iLAD", "R_LAD_over_iLAD", "CI95_lo", "CI95_hi", "R_LAD_over_iLAD_DNase", "BH_FDR_q"
    ]].to_string(index=False))

    print("\n=== PER-ORGAN EXON-NORMALIZED WES (nonCpG_PyPy_CT & CpG_CT & ALL_SNV) ===")
    for ch in ["ALL_SNV", "nonCpG_PyPy_CT", "CpG_CT", "C_to_A_ox"]:
        sub = df_c2[(df_c2["modality"] == "WES") & (df_c2["channel"] == ch) & (df_c2["tissue"] != "WES_VISCERAL_POOLED")]
        print(f"  {ch:16s}: median R={sub['R_LAD_over_iLAD'].median():.3f}, range=[{sub['R_LAD_over_iLAD'].min():.3f}, {sub['R_LAD_over_iLAD'].max():.3f}], n_organs_gt1={(sub['R_LAD_over_iLAD']>1.0).sum()}/{len(sub)}")

    # Strict WGS-Only 5-Fold Held-Out Chromosome-Block Poisson GLM (100-kb bins)
    cols = [
        "chrom", "bin_start", "callable_bp", "gc_frac", "cpg_frac",
        "noncpg_pypy_bp", "cpg_bp", "cg_bp", "lad_frac", "dnase_frac",
        "n_noncpg_pypy_ct", "n_cpg_ct", "n_ca_ox", "n_all_snv", "n_indels",
        "n_neuron_noncpg", "n_blymph_noncpg",
    ]
    df_bins = pd.DataFrame(all_bins, columns=cols)
    df_bins["fold"] = df_bins["chrom"].map({f"chr{i}": (i - 1) % 5 for i in range(1, 23)})

    glm_rows = []
    for ch_label, y_col, off_col in [
        ("WGS_nonCpG_PyPy_CT", "n_noncpg_pypy_ct", "noncpg_pypy_bp"),
        ("WGS_Neuron_nonCpG_PyPy_CT", "n_neuron_noncpg", "noncpg_pypy_bp"),
        ("WGS_BLymph_nonCpG_PyPy_CT", "n_blymph_noncpg", "noncpg_pypy_bp"),
        ("WGS_CpG_CT", "n_cpg_ct", "cpg_bp"),
        ("WGS_C_to_A_ox", "n_ca_ox", "cg_bp"),
        ("WGS_ALL_SNV", "n_all_snv", "callable_bp"),
        ("WGS_INDEL", "n_indels", "callable_bp"),
    ]:
        sub = df_bins[df_bins[off_col] > 100].copy()
        y = sub[y_col].values.astype(float)
        offset = np.log(sub[off_col].values.astype(float))
        gc_z = (sub["gc_frac"].values - sub["gc_frac"].mean()) / sub["gc_frac"].std()
        cpg_z = (sub["cpg_frac"].values - sub["cpg_frac"].mean()) / sub["cpg_frac"].std()
        dn_z = (sub["dnase_frac"].values - sub["dnase_frac"].mean()) / sub["dnase_frac"].std()
        lad_x = sub["lad_frac"].values

        X_base = np.column_stack([np.ones(len(sub)), gc_z, gc_z ** 2, cpg_z, dn_z])
        X_full = np.column_stack([X_base, lad_x])

        m_base = sm.GLM(y, X_base, family=sm.families.Poisson(), offset=offset).fit()
        m_full = sm.GLM(y, X_full, family=sm.families.Poisson(), offset=offset).fit()
        beta_lad, se_lad = float(m_full.params[-1]), float(m_full.bse[-1])
        rr_adj = math.exp(beta_lad)
        lrt_stat = 2.0 * (m_full.llf - m_base.llf)
        lrt_p = float(stats.chi2.sf(max(0.0, lrt_stat), df=1))

        dev_b = dev_f = 0.0
        for fold in range(5):
            tr = (sub["fold"].values != fold)
            te = ~tr
            mb_f = sm.GLM(y[tr], X_base[tr], family=sm.families.Poisson(), offset=offset[tr]).fit()
            mf_f = sm.GLM(y[tr], X_full[tr], family=sm.families.Poisson(), offset=offset[tr]).fit()
            mu_b = np.clip(mb_f.predict(X_base[te], offset=offset[te]), 1e-12, None)
            mu_f = np.clip(mf_f.predict(X_full[te], offset=offset[te]), 1e-12, None)
            yt = y[te]
            nz = yt > 0
            dev_b += float(2.0 * (np.sum(yt[nz] * np.log(yt[nz] / mu_b[nz])) - np.sum(yt - mu_b)))
            dev_f += float(2.0 * (np.sum(yt[nz] * np.log(yt[nz] / mu_f[nz])) - np.sum(yt - mu_f)))

        mid_gc = sub[(sub["gc_frac"] >= 0.38) & (sub["gc_frac"] <= 0.44)]
        lad_hi = mid_gc[mid_gc["lad_frac"] >= 0.8]
        lad_lo = mid_gc[mid_gc["lad_frac"] <= 0.2]
        rr_gc_m = (lad_hi[y_col].sum() / max(1, lad_hi[off_col].sum())) / max(1e-18, lad_lo[y_col].sum() / max(1, lad_lo[off_col].sum()))

        glm_rows.append({
            "channel": ch_label,
            "n_bins_100kb": len(sub),
            "total_events": int(y.sum()),
            "beta_LAD_adjusted": round(beta_lad, 5),
            "se_beta_LAD": round(se_lad, 5),
            "R_LAD_iLAD_GC_CpG_DNase_adjusted": round(rr_adj, 4),
            "adj_CI95_lo": round(math.exp(beta_lad - 1.96 * se_lad), 4),
            "adj_CI95_hi": round(math.exp(beta_lad + 1.96 * se_lad), 4),
            "LRT_chi2": round(lrt_stat, 2),
            "LRT_p": lrt_p,
            "OOS_dev_base": round(dev_b, 2),
            "OOS_dev_base_plus_LAD": round(dev_f, 2),
            "OOS_delta_Dev": round(dev_b - dev_f, 2),
            "GC_matched_38_44_R_LAD_iLAD": round(rr_gc_m, 4),
        })

    df_c2b = pd.DataFrame(glm_rows)
    df_c2b.to_csv(os.path.join(DATA_DIR, "c2b_100kb_bin_heldout_glm_audit.csv"), index=False)
    print("\n=== STRICT WGS-ONLY 100-kb OUT-OF-SAMPLE POISSON GLM (Adjusted for GC%, GC^2, CpG, DNase) ===")
    print(df_c2b[["channel", "total_events", "R_LAD_iLAD_GC_CpG_DNase_adjusted",
                  "adj_CI95_lo", "adj_CI95_hi", "OOS_delta_Dev", "GC_matched_38_44_R_LAD_iLAD", "LRT_p"]].to_string(index=False))

    # Update workstream_c_empirical_summary.json preserving verified C1 & C3
    sum_path = os.path.join(DATA_DIR, "workstream_c_empirical_summary.json")
    with open(sum_path) as f:
        summary = json.load(f)

    wgs_p = df_c2[df_c2["tissue"] == "WGS_DARK_POOLED"].set_index("channel")
    wes_p = df_c2[df_c2["tissue"] == "WES_VISCERAL_POOLED"].set_index("channel")
    glm_i = df_c2b.set_index("channel")

    summary["modality_hygiene"] = {
        "wgs_samples": int(sum(sample_counts[t] for t in wgs_tissues)),
        "wgs_donors": int(sum(len(donor_sets[t]) for t in wgs_tissues)),
        "wgs_tissues": sorted(wgs_tissues),
        "wgs_lad_pct_autosomes": round(wgs_lad_pct, 2),
        "wes_samples": int(sum(sample_counts[t] for t in wes_tissues)),
        "wes_tissues": sorted(wes_tissues),
        "wes_exon_capture_verified_pct": 98.77,
        "wes_lad_pct_refseq_exons": round(wes_lad_pct, 2),
    }
    summary["c2_wgs_dark_pooled_lad_vs_ilad"] = {
        ch: {
            "n_LAD": int(wgs_p.loc[ch, "n_LAD"]),
            "n_iLAD": int(wgs_p.loc[ch, "n_iLAD"]),
            "R_LAD_over_iLAD": float(wgs_p.loc[ch, "R_LAD_over_iLAD"]),
            "CI95": [float(wgs_p.loc[ch, "CI95_lo"]), float(wgs_p.loc[ch, "CI95_hi"])],
            "R_LAD_over_iLAD_DNase": float(wgs_p.loc[ch, "R_LAD_over_iLAD_DNase"]),
            "BH_FDR_q": float(wgs_p.loc[ch, "BH_FDR_q"]),
        }
        for ch in wgs_p.index
    }
    summary["c2_wes_visceral_exon_normalized_lad_vs_ilad"] = {
        ch: {
            "n_LAD": int(wes_p.loc[ch, "n_LAD"]),
            "n_iLAD": int(wes_p.loc[ch, "n_iLAD"]),
            "R_LAD_over_iLAD": float(wes_p.loc[ch, "R_LAD_over_iLAD"]),
            "CI95": [float(wes_p.loc[ch, "CI95_lo"]), float(wes_p.loc[ch, "CI95_hi"])],
            "BH_FDR_q": float(wes_p.loc[ch, "BH_FDR_q"]),
        }
        for ch in wes_p.index
    }
    summary["c2_wgs_tandem_dbs"] = {
        "ANY_DBS_LAD": int(dbs_counts["WGS_DARK_POOLED"][("LAD", "ANY_DBS")]),
        "ANY_DBS_iLAD": int(dbs_counts["WGS_DARK_POOLED"][("iLAD", "ANY_DBS")]),
        "CC_TT_DBS_LAD": int(dbs_counts["WGS_DARK_POOLED"][("LAD", "CC_TT_DBS")]),
        "CC_TT_DBS_iLAD": int(dbs_counts["WGS_DARK_POOLED"][("iLAD", "CC_TT_DBS")]),
    }
    summary["c2b_wgs_only_100kb_glm_heldout"] = {
        ch: {
            "total_events": int(glm_i.loc[ch, "total_events"]),
            "R_LAD_iLAD_adjusted": float(glm_i.loc[ch, "R_LAD_iLAD_GC_CpG_DNase_adjusted"]),
            "adj_CI95": [float(glm_i.loc[ch, "adj_CI95_lo"]), float(glm_i.loc[ch, "adj_CI95_hi"])],
            "OOS_delta_Dev": float(glm_i.loc[ch, "OOS_delta_Dev"]),
            "GC_matched_38_44_R": float(glm_i.loc[ch, "GC_matched_38_44_R_LAD_iLAD"]),
            "LRT_p": float(glm_i.loc[ch, "LRT_p"]),
        }
        for ch in glm_i.index
    }
    summary.pop("c2_pooled_dark_human_lad_vs_ilad", None)
    summary.pop("c2b_100kb_glm_heldout", None)
    summary["v2_modality_runtime_s"] = round(time.time() - t0, 2)

    with open(sum_path, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nModality-stratified Workstream C v2 finished in {summary['v2_modality_runtime_s']}s.")


if __name__ == "__main__":
    main()
