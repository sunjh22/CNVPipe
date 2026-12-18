#!/usr/bin/env python3
"""Collect cohort QC, filtering funnel, caller concordance, phenotype metadata,
and annotated CNV tables for the CNVPipe bulk WGS report."""

import argparse
from collections import Counter, defaultdict
from datetime import datetime
import json
import os
import re
import sys

import numpy as np
import pandas as pd

try:
    from version_info import write_provenance_json
except ImportError:
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from version_info import write_provenance_json


HUMAN_CANONICAL = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
RICE_CANONICAL = [f"NC_029{i}.1" for i in range(256, 268)]
ALL_CALLERS = ["smoove", "delly", "cnvkit", "cnvpytor", "mops"]
SIZE_BINS = [
    ("<5 kb", 0, 5_000),
    ("5-20 kb", 5_000, 20_000),
    ("20-100 kb", 20_000, 100_000),
    ("100 kb-1 Mb", 100_000, 1_000_000),
    (">1 Mb", 1_000_000, float("inf")),
]
PATHO_ORDER = [
    "Pathogenic",
    "Likely pathogenic",
    "Uncertain significance",
    "Likely benign",
    "Benign",
]


def _clean_dosage_gene(val):
    if pd.isna(val):
        return ""
    s = str(val).strip()
    if s in ("", "0", "0.0", ".", "NA", "nan", "None"):
        return ""
    return s


def _split_genes(val):
    s = _clean_dosage_gene(val)
    if not s:
        return []
    return [g.strip() for g in re.split(r"[,;]+", s) if g.strip()]


def _natural_chrom_key(chrom):
    c = str(chrom)
    c_clean = c[3:] if c.lower().startswith("chr") else c
    if c_clean.isdigit():
        return (0, int(c_clean), c)
    if c_clean.upper() == "X":
        return (1, 23, c)
    if c_clean.upper() == "Y":
        return (1, 24, c)
    if c_clean.upper() in ("M", "MT"):
        return (1, 25, c)
    m = re.search(r"(\d+)", c)
    return (2, int(m.group(1)) if m else 999999, c)


def load_chrom_sizes(fai_path, species, observed_max=None):
    """Load ordered canonical chromosome sizes from a FASTA .fai or fallback to observed coordinates."""
    fai_sizes = {}
    if fai_path and os.path.isfile(fai_path):
        with open(fai_path, "r") as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                parts = line.split("\t")
                if len(parts) >= 2:
                    fai_sizes[parts[0]] = int(parts[1])

    if fai_sizes:
        if species == "human":
            ordered = [c for c in HUMAN_CANONICAL if c in fai_sizes]
            if not ordered:
                # Handle Ensembl-style 1..22,X,Y
                alt = [str(i) for i in range(1, 23)] + ["X", "Y"]
                ordered = [c for c in alt if c in fai_sizes]
            if ordered:
                return [{"chrom": c, "length": fai_sizes[c]} for c in ordered]
        elif species == "rice":
            ordered = [c for c in RICE_CANONICAL if c in fai_sizes]
            if ordered:
                return [{"chrom": c, "length": fai_sizes[c]} for c in ordered]
        # General fallback: exclude chr*_random/alt/Un, keep top 30 longest sorted naturally
        filtered = [
            (c, l) for c, l in fai_sizes.items()
            if not (c.startswith("chr") and "_" in c)
        ]
        filtered.sort(key=lambda kv: kv[1], reverse=True)
        top = sorted(filtered[:30], key=lambda kv: _natural_chrom_key(kv[0]))
        return [{"chrom": c, "length": l} for c, l in top]

    # Fallback when no .fai is available: infer chromosome spans from observed CNVs
    observed_max = observed_max or {}
    if species == "human" and not observed_max:
        return []
    chroms = sorted(observed_max.keys(), key=_natural_chrom_key)
    return [{"chrom": c, "length": int(observed_max[c])} for c in chroms]


def load_phenotype_table(phenotype_path, sample_names):
    """Load optional sample phenotype/metadata TSV/CSV, returning (records_by_sample, extra_cols)."""
    if not phenotype_path or not os.path.isfile(phenotype_path):
        return {}, []

    with open(phenotype_path, "r", encoding="utf-8-sig") as f:
        first_line = f.readline()
    sep = "\t" if "\t" in first_line else ","
    df = pd.read_csv(phenotype_path, sep=sep, dtype=str, keep_default_na=False)
    df.columns = [c.strip() for c in df.columns]
    if df.empty or len(df.columns) == 0:
        return {}, []

    id_candidates = ("sample", "sample_id", "sampleid", "patientid", "patient_id", "id")
    id_col = None
    for col in df.columns:
        if col.lower() in id_candidates:
            id_col = col
            break
    if id_col is None:
        id_col = df.columns[0]

    extra_cols = [c for c in df.columns if c != id_col]
    sample_set = set(str(s) for s in sample_names)
    records = {}
    for _, row in df.iterrows():
        sid = str(row[id_col]).strip()
        if sid in sample_set:
            records[sid] = {c: str(row[c]).strip() for c in extra_cols}
    return records, extra_cols


def parse_fastp_json(workdir, sample):
    """Parse fastp JSON QC summary for a sample if available."""
    for suffix in (f"{sample}-pe-fastp.json", f"{sample}-se-fastp.json"):
        path = os.path.join(workdir, "cleaned", suffix)
        if os.path.isfile(path):
            try:
                with open(path, "r") as f:
                    data = json.load(f)
                summary = data.get("summary", {})
                before = summary.get("before_filtering", {})
                after = summary.get("after_filtering", {})
                dup = data.get("duplication", {})
                ins = data.get("insert_size", {})
                total_before = int(before.get("total_reads", 0))
                total_after = int(after.get("total_reads", 0))
                return {
                    "sample": sample,
                    "sequencing": summary.get("sequencing", ""),
                    "reads_before": total_before,
                    "reads_after": total_after,
                    "pass_rate_pct": round(100.0 * total_after / total_before, 2) if total_before else 0.0,
                    "bases_after_gb": round(float(after.get("total_bases", 0)) / 1e9, 2),
                    "q20_rate_pct": round(100.0 * float(after.get("q20_rate", 0.0)), 2),
                    "q30_rate_pct": round(100.0 * float(after.get("q30_rate", 0.0)), 2),
                    "gc_content_pct": round(100.0 * float(after.get("gc_content", 0.0)), 2),
                    "duplication_rate_pct": round(100.0 * float(dup.get("rate", 0.0)), 2),
                    "insert_size_peak": int(ins.get("peak", 0)) if ins else 0,
                    "mean_read_len": int(after.get("read1_mean_length", 0)),
                }
            except Exception:
                return None
    return None


def count_bed_records(path):
    """Count non-header, non-empty data lines in a BED/TSV file."""
    if not path or not os.path.isfile(path):
        return None
    cnt = 0
    with open(path, "r") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#") or s.lower().startswith("chrom"):
                continue
            cnt += 1
    return cnt


def count_filtered_columns(path, checks):
    """Count rows in a TSV matching all (col_names, predicate) checks simultaneously."""
    if not path or not os.path.isfile(path):
        return None
    cnt = 0
    col_indices = None
    with open(path, "r") as f:
        for line in f:
            s = line.rstrip("\r\n")
            if not s:
                continue
            parts = s.split("\t")
            if col_indices is None:
                lower = [c.lower() for c in parts]
                col_indices = []
                for col_names, _pred in checks:
                    found = None
                    for candidate in col_names:
                        if candidate.lower() in lower:
                            found = lower.index(candidate.lower())
                            break
                    if found is None:
                        return None
                    col_indices.append(found)
                continue
            ok = True
            for idx, (_names, pred) in zip(col_indices, checks):
                if len(parts) <= idx or not pred(parts[idx]):
                    ok = False
                    break
            if ok:
                cnt += 1
    return cnt


def load_sample_cnvs(workdir, sample, species):
    """Load final CNV table (joined with priority scores for human) for a single sample."""
    is_human = species == "human"
    bed_path = (
        os.path.join(workdir, "res", "CNVPipe", f"{sample}.bed")
        if is_human
        else os.path.join(workdir, "res", "CNVpipe", f"{sample}.bed")
    )
    prio_path = os.path.join(workdir, "res", "CNVPipe", f"{sample}.priority.bed")

    if not os.path.isfile(bed_path):
        return pd.DataFrame()

    df = pd.read_csv(bed_path, sep="\t", dtype=str, keep_default_na=False)
    if df.empty:
        return pd.DataFrame()

    # Standardize column names across human (CNVPipe) and non-human (CNVpipe)
    rename_map = {
        "chromosome": "chrom",
        "accumScore": "AS",
        "dupholdScore": "DS",
        "toolName": "tools",
        "CNVfilter": "cnvfilter",
        "CNVfilteR": "cnvfilter",
    }
    df = df.rename(columns={k: v for k, v in rename_map.items() if k in df.columns})
    df.insert(0, "sample", sample)

    # Numeric conversions
    for col in ("start", "end", "cn", "toolNum"):
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce").fillna(0).astype(int)
    for col in ("AS", "DS", "dhfc", "dhbfc", "dhffc", "gc", "GS", "MS", "NS", "PS"):
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")

    df["size_bp"] = (df["end"] - df["start"]).clip(lower=0)
    if "cnv" in df.columns:
        df["cnv_type"] = df["cnv"].apply(lambda v: "DUP" if str(v).lower().startswith("dup") else "DEL")
    else:
        df["cnv_type"] = df["cn"].apply(lambda c: "DUP" if c > 2 else "DEL")

    if "dosageGene" in df.columns:
        df["dosageGene"] = df["dosageGene"].apply(_clean_dosage_gene)
    else:
        df["dosageGene"] = ""

    if "pathogenicity" not in df.columns:
        df["pathogenicity"] = "N/A"
    if "PS" not in df.columns:
        df["PS"] = np.nan
    for opt_col in ("GS", "MS", "NS"):
        if opt_col not in df.columns:
            df[opt_col] = np.nan
    if "cnvfilter" not in df.columns:
        df["cnvfilter"] = "N/A"

    # Merge priority rank / overall_score for human runs
    if is_human and os.path.isfile(prio_path):
        prio = pd.read_csv(prio_path, sep="\t", dtype=str, keep_default_na=False)
        if not prio.empty and {"chrom", "start", "end", "cn", "overall_score", "priority"}.issubset(prio.columns):
            for c in ("start", "end", "cn"):
                prio[c] = pd.to_numeric(prio[c], errors="coerce").fillna(0).astype(int)
            prio["overall_score"] = pd.to_numeric(prio["overall_score"], errors="coerce")
            prio_dedup = prio[["chrom", "start", "end", "cn", "overall_score", "priority"]].drop_duplicates(
                subset=["chrom", "start", "end", "cn"]
            )
            df = df.merge(prio_dedup, on=["chrom", "start", "end", "cn"], how="left")
    if "overall_score" not in df.columns:
        # Non-human deterministic ranking score from toolNum + DS + AS
        df["overall_score"] = (
            df["toolNum"].astype(float) * 2.0
            + df["DS"].fillna(0.0) / 50.0
            + df["AS"].fillna(0.0) / 100.0
        ).round(3)
    if "priority" not in df.columns:
        df["priority"] = df["toolNum"].apply(lambda t: "*" * min(max(int(t), 1), 5))
    else:
        df["priority"] = df["priority"].fillna("*").replace("", "*")

    df["overall_score"] = pd.to_numeric(df["overall_score"], errors="coerce").fillna(0.0).round(3)
    return df


def load_recurrent_cnvs(workdir):
    """Load res/recurrent/recurrent.bed if present."""
    rec_path = os.path.join(workdir, "res", "recurrent", "recurrent.bed")
    if not os.path.isfile(rec_path):
        return []
    df = pd.read_csv(rec_path, sep="\t", dtype=str, keep_default_na=False)
    if df.empty:
        return []
    df = df.rename(columns={"chromosome": "chrom", "pathoScore": "PS"})
    records = []
    for _, row in df.iterrows():
        start = int(float(row["start"]))
        end = int(float(row["end"]))
        cn = int(float(row["cn"]))
        records.append({
            "chrom": str(row["chrom"]),
            "start": start,
            "end": end,
            "size_bp": max(0, end - start),
            "cn": cn,
            "cnv_type": "DUP" if cn > 2 else "DEL",
            "samples": str(row.get("samples", "")),
            "sampleNum": int(float(row.get("sampleNum", 0))),
            "accumScore": round(float(row.get("accumScore", 0.0)), 1),
            "pathogenicity": str(row.get("pathogenicity", "Uncertain significance")),
            "PS": str(row.get("PS", "0.00")),
            "dosageGene": _clean_dosage_gene(row.get("dosageGene", "")),
        })
    records.sort(key=lambda r: (
        -r["sampleNum"],
        PATHO_ORDER.index(r["pathogenicity"]) if r["pathogenicity"] in PATHO_ORDER else 99,
        -r["accumScore"],
    ))
    return records


def compute_caller_concordance(all_df):
    """Compute UpSet combination counts, per-caller counts, and size-stratified caller stats."""
    combo_counter = Counter()
    caller_counter = Counter()
    size_caller = {label: Counter() for label, _, _ in SIZE_BINS}
    size_type = {label: {"DEL": 0, "DUP": 0} for label, _, _ in SIZE_BINS}

    if all_df.empty:
        return {
            "combinations": [],
            "per_caller": {},
            "size_by_caller": {},
            "size_by_type": size_type,
        }

    for _, row in all_df.iterrows():
        tools_raw = [t.strip().lower() for t in str(row.get("tools", "")).split(",") if t.strip()]
        tools_ordered = [t for t in ALL_CALLERS if t in tools_raw] + [
            t for t in tools_raw if t not in ALL_CALLERS
        ]
        if tools_ordered:
            combo_counter["+".join(tools_ordered)] += 1
            for t in tools_ordered:
                caller_counter[t] += 1

        sz = int(row.get("size_bp", 0))
        ctype = str(row.get("cnv_type", "DEL"))
        for label, lo, hi in SIZE_BINS:
            if lo <= sz < hi:
                size_type[label][ctype] = size_type[label].get(ctype, 0) + 1
                for t in tools_ordered:
                    size_caller[label][t] += 1
                break

    combos = [
        {"combo": k, "tools": k.split("+"), "count": v}
        for k, v in combo_counter.most_common(15)
    ]
    return {
        "combinations": combos,
        "per_caller": {c: caller_counter.get(c, 0) for c in ALL_CALLERS if caller_counter.get(c, 0) > 0},
        "size_by_caller": {
            label: {c: size_caller[label].get(c, 0) for c in ALL_CALLERS}
            for label, _, _ in SIZE_BINS
        },
        "size_by_type": size_type,
    }


def collect_metrics(
    workdir,
    samples,
    controls,
    species="human",
    genome_build="hg38",
    bin_size=1200,
    bam_input=False,
    gatk_snp=False,
    recurrent_enabled=False,
    include_samplot=False,
    fai_path="",
    phenotype_path="",
    out_dir="",
):
    os.makedirs(out_dir, exist_ok=True)

    all_samples = list(samples) + list(controls)
    depth_tier = "high" if bin_size <= 8000 else ("median" if bin_size < 40000 else "low")
    active_callers = (
        ["smoove", "delly", "cnvkit", "cnvpytor", "mops"]
        if bin_size < 40000
        else ["mops", "cnvkit", "cnvpytor"]
    )
    snp_caller = "HaplotypeCaller" if (gatk_snp and bin_size < 4000) else "freeBayes"

    phenotype_map, phenotype_cols = load_phenotype_table(phenotype_path, all_samples)

    # Read QC (fastp JSONs) for both cases and controls
    read_qc = []
    qc_by_sample = {}
    if not bam_input:
        for s in all_samples:
            qc = parse_fastp_json(workdir, s)
            if qc:
                qc["role"] = "control" if s in controls else "sample"
                read_qc.append(qc)
                qc_by_sample[s] = qc

    # Per-sample CNV loading & filtering funnel
    sample_dfs = []
    funnel_rows = []
    sample_summaries = []
    observed_max = defaultdict(int)

    for s in samples:
        df = load_sample_cnvs(workdir, s, species)
        if not df.empty:
            for col in phenotype_cols:
                df[col] = phenotype_map.get(s, {}).get(col, "")
            sample_dfs.append(df)
            for chrom, grp in df.groupby("chrom"):
                m_end = int(grp["end"].max())
                if m_end > observed_max[chrom]:
                    observed_max[chrom] = m_end

        # Filtering funnel counts
        caller_counts = {}
        for tool in ALL_CALLERS:
            c = count_bed_records(os.path.join(workdir, "res", tool, f"{s}.bed"))
            caller_counts[tool] = c if c is not None else 0

        merged_cnt = count_bed_records(os.path.join(workdir, "res", "merge", f"{s}.merged.bed"))
        duphold_pass = count_filtered_columns(
            os.path.join(workdir, "res", "duphold", f"{s}.bed"),
            [(["dupholdScore", "DS"], lambda v: float(v) > 0)],
        )
        cnvfilter_pass = (
            count_filtered_columns(
                os.path.join(workdir, "res", "cnvfilter", f"{s}.bed"),
                [
                    (["dupholdScore", "DS"], lambda v: float(v) > 0),
                    (["CNVfilteR", "CNVfilter", "cnvfilter"], lambda v: v.strip() == "True"),
                ],
            )
            if species == "human"
            else None
        )

        final_cnt = len(df)
        del_cnt = int((df["cnv_type"] == "DEL").sum()) if final_cnt else 0
        dup_cnt = int((df["cnv_type"] == "DUP").sum()) if final_cnt else 0
        total_mb = round(float(df["size_bp"].sum()) / 1e6, 3) if final_cnt else 0.0
        median_kb = round(float(df["size_bp"].median()) / 1e3, 2) if final_cnt else 0.0

        patho_counts = Counter(df["pathogenicity"]) if final_cnt else Counter()
        path_lp = patho_counts.get("Pathogenic", 0) + patho_counts.get("Likely pathogenic", 0)
        high_prio = int(df["priority"].isin(["****", "*****"]).sum()) if final_cnt else 0

        gene_counter = Counter()
        if final_cnt:
            for val in df["dosageGene"]:
                for g in _split_genes(val):
                    gene_counter[g] += 1
        top_genes = [g for g, _ in gene_counter.most_common(6)]

        funnel_row = {
            "sample": s,
            "smoove": caller_counts["smoove"],
            "delly": caller_counts["delly"],
            "cnvkit": caller_counts["cnvkit"],
            "cnvpytor": caller_counts["cnvpytor"],
            "mops": caller_counts["mops"],
            "merged": merged_cnt if merged_cnt is not None else final_cnt,
            "duphold_pass": duphold_pass if duphold_pass is not None else final_cnt,
            "cnvfilter_pass": cnvfilter_pass if cnvfilter_pass is not None else (
                duphold_pass if duphold_pass is not None else final_cnt
            ),
            "final_cnvs": final_cnt,
            "final_del": del_cnt,
            "final_dup": dup_cnt,
            "high_priority": high_prio,
            "pathogenic_lp": path_lp,
        }
        funnel_rows.append(funnel_row)

        qc = qc_by_sample.get(s, {})
        summary_rec = {
            "sample": s,
            "total_cnvs": final_cnt,
            "del_count": del_cnt,
            "dup_count": dup_cnt,
            "median_size_kb": median_kb,
            "total_mb_altered": total_mb,
            "pathogenic": patho_counts.get("Pathogenic", 0),
            "likely_pathogenic": patho_counts.get("Likely pathogenic", 0),
            "vus": patho_counts.get("Uncertain significance", 0),
            "likely_benign": patho_counts.get("Likely benign", 0),
            "benign": patho_counts.get("Benign", 0),
            "high_priority": high_prio,
            "dosage_gene_count": len(gene_counter),
            "top_dosage_genes": ", ".join(top_genes),
            "clean_reads_m": round(qc.get("reads_after", 0) / 1e6, 2) if qc else None,
            "q30_rate_pct": qc.get("q30_rate_pct") if qc else None,
            "gc_content_pct": qc.get("gc_content_pct") if qc else None,
        }
        for col in phenotype_cols:
            summary_rec[col] = phenotype_map.get(s, {}).get(col, "")
        sample_summaries.append(summary_rec)

    all_df = pd.concat(sample_dfs, ignore_index=True) if sample_dfs else pd.DataFrame(
        columns=[
            "sample", "chrom", "start", "end", "size_bp", "cn", "cnv_type",
            "AS", "DS", "dhfc", "dhbfc", "dhffc", "tools", "toolNum", "gc",
            "cnvfilter", "GS", "MS", "NS", "pathogenicity", "PS", "dosageGene",
            "overall_score", "priority",
        ] + phenotype_cols
    )
    if not all_df.empty:
        all_df = all_df.sort_values(
            by=["overall_score", "toolNum", "size_bp"],
            ascending=[False, False, False],
        ).reset_index(drop=True)

    # Cohort-wide KPIs
    total_cnvs = len(all_df)
    all_gene_counter = Counter()
    if total_cnvs:
        for val in all_df["dosageGene"]:
            for g in _split_genes(val):
                all_gene_counter[g] += 1
    all_patho = Counter(all_df["pathogenicity"]) if total_cnvs else Counter()
    per_sample_counts = [r["total_cnvs"] for r in sample_summaries]

    recurrent_records = load_recurrent_cnvs(workdir)
    chrom_sizes = load_chrom_sizes(fai_path, species, observed_max=observed_max)
    concordance = compute_caller_concordance(all_df)

    # Phenotype group stratification summary
    phenotype_summary = []
    if phenotype_cols:
        # Pick primary grouping column (prefer column named phenotype/group/condition/diagnosis, else last extra col)
        group_col = phenotype_cols[0]
        for col in phenotype_cols:
            if col.lower() in ("phenotype", "group", "condition", "diagnosis", "disease", "trait"):
                group_col = col
                break
        grouped = defaultdict(list)
        for rec in sample_summaries:
            grp_val = rec.get(group_col, "") or "Unassigned"
            grouped[grp_val].append(rec)
        for grp_val, recs in sorted(grouped.items()):
            counts = [r["total_cnvs"] for r in recs]
            mbs = [r["total_mb_altered"] for r in recs]
            phenotype_summary.append({
                "group_col": group_col,
                "group": grp_val,
                "n_samples": len(recs),
                "median_cnvs": round(float(np.median(counts)), 1) if counts else 0.0,
                "mean_cnvs": round(float(np.mean(counts)), 1) if counts else 0.0,
                "total_del": sum(r["del_count"] for r in recs),
                "total_dup": sum(r["dup_count"] for r in recs),
                "total_pathogenic_lp": sum(r["pathogenic"] + r["likely_pathogenic"] for r in recs),
                "median_mb_altered": round(float(np.median(mbs)), 3) if mbs else 0.0,
            })

    kpi = {
        "total_samples": len(samples),
        "total_controls": len(controls),
        "total_cnvs": total_cnvs,
        "total_del": int((all_df["cnv_type"] == "DEL").sum()) if total_cnvs else 0,
        "total_dup": int((all_df["cnv_type"] == "DUP").sum()) if total_cnvs else 0,
        "median_cnvs_per_sample": round(float(np.median(per_sample_counts)), 1) if per_sample_counts else 0.0,
        "median_size_kb": round(float(all_df["size_bp"].median()) / 1e3, 2) if total_cnvs else 0.0,
        "pathogenic_count": all_patho.get("Pathogenic", 0),
        "likely_pathogenic_count": all_patho.get("Likely pathogenic", 0),
        "vus_count": all_patho.get("Uncertain significance", 0),
        "likely_benign_count": all_patho.get("Likely benign", 0),
        "benign_count": all_patho.get("Benign", 0),
        "unique_dosage_genes": len(all_gene_counter),
        "top_dosage_genes": [{"gene": g, "count": c} for g, c in all_gene_counter.most_common(12)],
        "recurrent_count": len(recurrent_records),
    }

    provenance = write_provenance_json(os.path.join(out_dir, "software_versions.json"))

    metrics = {
        "run_info": {
            "version": provenance["cnvpipe_version"],
            "generated_at": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
            "species": species,
            "is_human": species == "human",
            "genome_build": genome_build if species == "human" else species,
            "bin_size": int(bin_size),
            "depth_tier": depth_tier,
            "active_callers": active_callers,
            "snp_caller": snp_caller if species == "human" else "N/A",
            "bam_input": bool(bam_input),
            "recurrent_enabled": bool(recurrent_enabled),
            "include_samplot": bool(include_samplot),
            "samples": list(samples),
            "controls": list(controls),
            "phenotype_cols": phenotype_cols,
            "has_phenotype": bool(phenotype_map),
            "has_multiqc": os.path.isfile(os.path.join(workdir, "cleaned", "multiqc-report.html")),
            "provenance": provenance,
        },
        "kpi": kpi,
        "chrom_sizes": chrom_sizes,
        "read_qc": read_qc,
        "filtering_funnel": funnel_rows,
        "caller_concordance": concordance,
        "samples": sample_summaries,
        "phenotype_summary": phenotype_summary,
        "recurrent_cnvs": recurrent_records,
    }

    # Write outputs
    metrics_json = os.path.join(out_dir, "report_metrics.json")
    with open(metrics_json, "w") as f:
        json.dump(metrics, f, indent=2)

    pd.DataFrame(sample_summaries).to_csv(
        os.path.join(out_dir, "cohort_summary.tsv"), sep="\t", index=False
    )
    pd.DataFrame(funnel_rows).to_csv(
        os.path.join(out_dir, "filtering_funnel.tsv"), sep="\t", index=False
    )

    preferred_cols = [
        "sample", "chrom", "start", "end", "size_bp", "cn", "cnv_type",
        "AS", "DS", "dhfc", "dhbfc", "dhffc", "tools", "toolNum", "gc",
        "cnvfilter", "GS", "MS", "NS", "pathogenicity", "PS", "dosageGene",
        "overall_score", "priority",
    ] + phenotype_cols
    export_cols = [c for c in preferred_cols if c in all_df.columns]
    all_df.loc[:, export_cols].to_csv(
        os.path.join(out_dir, "all_cnvs_annotated.tsv"), sep="\t", index=False
    )
    return metrics


def _main_cli():
    parser = argparse.ArgumentParser(description="Collect CNVPipe bulk WGS report metrics and summary tables.")
    parser.add_argument("--workdir", default=".", help="CNVPipe analysis working directory")
    parser.add_argument("--samples", nargs="+", required=True, help="Experiment sample names")
    parser.add_argument("--controls", nargs="*", default=[], help="Control sample names")
    parser.add_argument("--species", default="human")
    parser.add_argument("--genome-build", default="hg38")
    parser.add_argument("--bin-size", type=int, default=1200)
    parser.add_argument("--bam-input", action="store_true")
    parser.add_argument("--gatk-snp", action="store_true")
    parser.add_argument("--recurrent", action="store_true")
    parser.add_argument("--include-samplot", action="store_true")
    parser.add_argument("--fai", default="", help="Path to reference .fai index")
    parser.add_argument("--phenotype", default="", help="Optional phenotype metadata TSV")
    parser.add_argument("--out-dir", default="res/report/tables")
    args = parser.parse_args()

    collect_metrics(
        workdir=args.workdir,
        samples=args.samples,
        controls=args.controls,
        species=args.species,
        genome_build=args.genome_build,
        bin_size=args.bin_size,
        bam_input=args.bam_input,
        gatk_snp=args.gatk_snp,
        recurrent_enabled=args.recurrent,
        include_samplot=args.include_samplot,
        fai_path=args.fai,
        phenotype_path=args.phenotype,
        out_dir=args.out_dir,
    )


if __name__ == "__main__":
    if "snakemake" in globals():
        sm = globals()["snakemake"]
        p = sm.params
        collect_metrics(
            workdir=".",
            samples=list(p.samples),
            controls=list(p.controls),
            species=str(p.species),
            genome_build=str(p.genome_build),
            bin_size=int(p.bin_size),
            bam_input=bool(p.bam_input),
            gatk_snp=bool(p.gatk_snp),
            recurrent_enabled=bool(p.recurrent),
            include_samplot=bool(p.include_samplot),
            fai_path=str(p.fai),
            phenotype_path=str(p.phenotype),
            out_dir=os.path.dirname(sm.output.metrics),
        )
    else:
        _main_cli()
