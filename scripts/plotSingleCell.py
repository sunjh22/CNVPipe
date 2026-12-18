#!/usr/bin/env python3
"""Aggregate single-cell DNA-seq CNV metrics and generate publication-ready figures."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime
import glob
import json
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.colors as mcolors
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import dendrogram, fcluster, linkage, optimal_leaf_ordering
from scipy.spatial.distance import pdist, squareform

try:
    from version_info import write_provenance_json
except ImportError:
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from version_info import write_provenance_json


# ---------------------------------------------------------------------------
# Color Palettes & Plot Styling
# ---------------------------------------------------------------------------

CN_COLORS = [
    "#1d4ed8",  # CN = 0 (homozygous deletion)
    "#60a5fa",  # CN = 1 (hemizygous deletion)
    "#f8fafc",  # CN = 2 (diploid neutral)
    "#fdba74",  # CN = 3 (single gain)
    "#f87171",  # CN = 4 (tetraploid / gain)
    "#dc2626",  # CN = 5 (amplification)
    "#7f1d1d",  # CN >= 6 (high-level amplification)
]
CN_CMAP = mcolors.ListedColormap(CN_COLORS)
CN_NORM = mcolors.BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5, 4.5, 5.5, 6.5], CN_CMAP.N)

CLONE_PALETTE = [
    "#2563eb",  # C1 - Royal Blue
    "#0d9488",  # C2 - Teal
    "#d97706",  # C3 - Amber
    "#dc2626",  # C4 - Crimson
    "#7c3aed",  # C5 - Violet
    "#db2777",  # C6 - Magenta
    "#059669",  # C7 - Emerald
    "#475569",  # C8 - Slate
]

META_PALETTE = [
    "#0ea5e9", "#f97316", "#10b981", "#e11d48", "#8b5cf6",
    "#eab308", "#14b8a6", "#64748b", "#ec4899", "#84cc16",
]

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "axes.edgecolor": "#cbd5e1",
    "axes.linewidth": 0.9,
    "axes.titlesize": 11.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 10,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.5,
    "figure.facecolor": "#ffffff",
    "axes.facecolor": "#ffffff",
    "savefig.facecolor": "#ffffff",
})


# ---------------------------------------------------------------------------
# Helpers & Parsing
# ---------------------------------------------------------------------------

def _chrom_label(raw_chrom):
    s = str(raw_chrom).strip()
    s_nochr = s[3:] if s.lower().startswith("chr") else s
    if s_nochr == "23":
        return "chrX"
    if s_nochr == "24":
        return "chrY"
    if s_nochr.isdigit() or s_nochr in ("X", "Y"):
        return f"chr{s_nochr}"
    return s


def _chrom_short(label):
    return label[3:] if label.startswith("chr") else label


def _extract_cell_id(path, suffixes):
    base = os.path.basename(path)
    for suf in suffixes:
        if base.endswith(suf):
            return base[:-len(suf)]
    return os.path.splitext(base)[0]


def _save_fig(fig, out_png, dpi=200, also_pdf=False):
    os.makedirs(os.path.dirname(os.path.abspath(out_png)), exist_ok=True)
    fig.savefig(out_png, dpi=dpi, bbox_inches="tight", pad_inches=0.14)
    if also_pdf:
        pdf_path = os.path.splitext(out_png)[0] + ".pdf"
        fig.savefig(pdf_path, bbox_inches="tight", pad_inches=0.14)
    plt.close(fig)


def load_stats(stats_files=None, fallback_file=None):
    """Parse per-cell counts/*.stats.txt or legacy medianCount.txt."""
    records = {}
    paths = [p for p in (stats_files or []) if p and os.path.isfile(p)]
    if not paths and fallback_file and os.path.isfile(fallback_file):
        paths = [fallback_file]
    for p in paths:
        with open(p, "r") as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                parts = line.split("\t")
                if len(parts) < 3:
                    continue
                if parts[0].lower() in ("sample", "cell", "cell_id"):
                    continue
                try:
                    total_reads = float(parts[1])
                    median_cnt = float(parts[2])
                except ValueError:
                    continue
                records[parts[0]] = {
                    "total_reads": int(round(total_reads)),
                    "median_bin_count": round(median_cnt, 2),
                }
    return records


def load_ploidy(ploidy_files=None, fallback_file=None):
    """Parse per-cell segment/*.ploidy.txt or legacy ploidyEstimate.txt.

    Handles legacy tie rows (e.g. ``cell  2  3  4  5  0``) by taking column 1 as
    ploidy and the final column as SSE.
    """
    records = {}
    paths = [p for p in (ploidy_files or []) if p and os.path.isfile(p)]
    if not paths and fallback_file and os.path.isfile(fallback_file):
        paths = [fallback_file]
    for p in paths:
        with open(p, "r") as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                parts = line.split("\t")
                if len(parts) < 2:
                    continue
                if parts[0].lower() in ("sample", "cell", "cell_id"):
                    continue
                try:
                    ploidy = float(parts[1])
                    sse = float(parts[-1]) if len(parts) >= 3 else None
                except ValueError:
                    continue
                records[parts[0]] = {
                    "ploidy": round(ploidy, 3),
                    "ploidy_sse": round(sse, 3) if sse is not None else None,
                    "ploidy_tie": len(parts) > 3,
                }
    return records


def load_fastp_qc(fastp_files):
    """Parse optional fastp JSON files for single-cell read QC."""
    qc = {}
    for p in (fastp_files or []):
        if not p or not os.path.isfile(p):
            continue
        cell = _extract_cell_id(p, ["-se-fastp.json", "-pe-fastp.json", ".json"])
        try:
            with open(p, "r") as f:
                d = json.load(f)
            before = d.get("summary", {}).get("before_filtering", {})
            after = d.get("summary", {}).get("after_filtering", {})
            dup = d.get("duplication", {})
            qc[cell] = {
                "raw_reads": int(before.get("total_reads", 0)),
                "clean_reads": int(after.get("total_reads", 0)),
                "q30_rate": round(float(after.get("q30_rate", 0.0)) * 100.0, 2),
                "gc_content": round(float(after.get("gc_content", 0.0)) * 100.0, 2),
                "dup_rate": round(float(dup.get("rate", 0.0)) * 100.0, 2),
            }
        except Exception:
            continue
    return qc


def load_metadata(meta_path, known_cells):
    """Load optional cell metadata TSV (headered or 2-column headerless trait file)."""
    if not meta_path or not os.path.isfile(meta_path):
        return {}, [], ""

    with open(meta_path, "r") as f:
        lines = [ln.rstrip("\r\n") for ln in f if ln.strip()]
    if not lines:
        return {}, [], ""

    first_parts = lines[0].split("\t")
    known_set = set(known_cells)
    # Detect headerless 2-column trait file (e.g. N1.trait.txt)
    if len(first_parts) >= 2 and first_parts[0] in known_set:
        cols = ["group"] + [f"meta_{i}" for i in range(2, len(first_parts))]
        meta = {}
        for ln in lines:
            parts = ln.split("\t")
            if len(parts) >= 2:
                meta[parts[0].strip()] = {
                    cols[j]: parts[j + 1].strip()
                    for j in range(min(len(cols), len(parts) - 1))
                }
        return meta, cols, cols[0]

    df = pd.read_csv(meta_path, sep="\t", dtype=str, keep_default_na=False)
    if df.empty or len(df.columns) < 2:
        return {}, [], ""

    id_col = None
    for cand in df.columns:
        if cand.strip().lower() in ("sample", "cell", "cell_id", "sample_id", "patientid", "id"):
            id_col = cand
            break
    if id_col is None:
        id_col = df.columns[0]

    meta_cols = [c for c in df.columns if c != id_col]
    meta = {}
    for _, row in df.iterrows():
        cid = str(row[id_col]).strip()
        if cid:
            meta[cid] = {c: str(row[c]).strip() for c in meta_cols}

    # Prefer a categorical column with 2..12 unique values as primary group
    group_col = meta_cols[0]
    for c in meta_cols:
        uniq = {v[c] for v in meta.values() if v.get(c)}
        if 2 <= len(uniq) <= 12:
            group_col = c
            break
    return meta, meta_cols, group_col


def compute_cna_file_metrics(args):
    """Compute MAPD, residual noise, and CBS segment/breakpoint counts for one .cna.txt."""
    cell, cna_path = args
    if not cna_path or not os.path.isfile(cna_path):
        return cell, None
    try:
        df = pd.read_csv(cna_path, sep="\t", usecols=["chrom", "count", "lowratio", "seg.mean.LOWESS", "cn"])
    except Exception:
        return cell, None

    if df.empty:
        return cell, None

    # Exclude chrY (24) to match cnaMatrix.txt
    chrom_str = df["chrom"].astype(str).str.replace("^chr", "", regex=True)
    df = df.loc[chrom_str != "24"].copy()
    if df.empty:
        return cell, None

    counts = pd.to_numeric(df["count"], errors="coerce").fillna(0).to_numpy(dtype=float)
    total_cna_reads = float(counts.sum())
    lowratio = pd.to_numeric(df["lowratio"], errors="coerce").fillna(1.0).to_numpy(dtype=float)
    seg_mean = pd.to_numeric(df["seg.mean.LOWESS"], errors="coerce").fillna(1.0).to_numpy(dtype=float)
    chroms = df["chrom"].astype(str).to_numpy()

    same_chr = chroms[1:] == chroms[:-1]
    if total_cna_reads <= 0 or not np.any(same_chr):
        mapd = None
        residual_mad = None
    else:
        log2_r = np.log2(np.clip(lowratio, 1e-3, None))
        diffs = np.abs(log2_r[1:] - log2_r[:-1])[same_chr]
        mapd = float(np.median(diffs)) if len(diffs) else None
        res = np.log2(np.clip(lowratio, 1e-3, None)) - np.log2(np.clip(seg_mean, 1e-3, None))
        residual_mad = float(np.median(np.abs(res))) if len(res) else None

    # CBS segment & breakpoint count
    n_chroms = int(len(np.unique(chroms)))
    seg_changes = int(np.sum((~same_chr) | (np.abs(seg_mean[1:] - seg_mean[:-1]) > 1e-6)))
    n_segments = seg_changes + 1
    n_breakpoints = max(0, n_segments - n_chroms)

    return cell, {
        "mapd": round(mapd, 4) if mapd is not None else None,
        "residual_mad": round(residual_mad, 4) if residual_mad is not None else None,
        "n_segments": n_segments,
        "n_breakpoints": n_breakpoints,
    }


def _compute_silhouette(dist_matrix, labels):
    """Exact mean silhouette coefficient using pure NumPy (no sklearn dependency)."""
    n = len(labels)
    unique_labels = np.unique(labels)
    if len(unique_labels) < 2 or len(unique_labels) >= n:
        return -1.0

    sil = np.zeros(n, dtype=float)
    cluster_indices = {c: np.where(labels == c)[0] for c in unique_labels}
    for i in range(n):
        ci = labels[i]
        same_idx = cluster_indices[ci]
        if len(same_idx) <= 1:
            sil[i] = 0.0
            continue
        a = dist_matrix[i, same_idx].sum() / (len(same_idx) - 1)
        b = np.inf
        for c, idx in cluster_indices.items():
            if c == ci:
                continue
            mean_d = dist_matrix[i, idx].mean()
            if mean_d < b:
                b = mean_d
        denom = max(a, b)
        sil[i] = (b - a) / denom if denom > 0 else 0.0
    return float(np.mean(sil))


def _neighbor_joining(dist_matrix, names):
    """Saitou-Nei Neighbor-Joining tree returning adjacency list & root node index.

    Expects ``names[0]`` to be the diploid outgroup root.
    Returns ``(adj, root_id, node_names)`` where ``adj[u] = [(v, length), ...]``.
    """
    n = len(names)
    if n == 1:
        return {0: []}, 0, {0: names[0]}
    if n == 2:
        d = max(0.0, float(dist_matrix[0, 1]))
        return {0: [(1, d)], 1: [(0, d)]}, 0, {0: names[0], 1: names[1]}

    D = np.array(dist_matrix, dtype=float, copy=True)
    active = list(range(n))
    adj = {i: [] for i in range(n)}
    node_names = {i: names[i] for i in range(n)}
    next_id = n

    while len(active) > 2:
        m = len(active)
        subD = D[np.ix_(active, active)]
        r = subD.sum(axis=1)
        Q = (m - 2) * subD - r[:, None] - r[None, :]
        np.fill_diagonal(Q, np.inf)
        flat_idx = int(np.argmin(Q))
        i_pos, j_pos = divmod(flat_idx, m)
        if i_pos > j_pos:
            i_pos, j_pos = j_pos, i_pos

        u = active[i_pos]
        v = active[j_pos]
        duv = subD[i_pos, j_pos]
        lu = 0.5 * duv + (r[i_pos] - r[j_pos]) / (2.0 * (m - 2))
        lv = duv - lu
        lu = max(0.0, float(lu))
        lv = max(0.0, float(lv))

        w = next_id
        next_id += 1
        adj[w] = [(u, lu), (v, lv)]
        adj[u].append((w, lu))
        adj[v].append((w, lv))

        # Expand D to store new node w
        new_size = next_id
        newD = np.zeros((new_size, new_size), dtype=float)
        newD[:D.shape[0], :D.shape[1]] = D
        for k_pos, k in enumerate(active):
            if k in (u, v):
                continue
            dwk = max(0.0, 0.5 * (subD[i_pos, k_pos] + subD[j_pos, k_pos] - duv))
            newD[w, k] = dwk
            newD[k, w] = dwk
        D = newD

        # Remove j_pos first (larger index), then i_pos
        active.pop(j_pos)
        active.pop(i_pos)
        active.append(w)

    # Connect final 2 active nodes
    u, v = active[0], active[1]
    duv = max(0.0, float(D[u, v]))
    adj[u].append((v, duv))
    adj[v].append((u, duv))
    return adj, 0, node_names


def _linkage_to_tree(Z, names):
    """Convert scipy linkage matrix into rooted tree adjacency structure."""
    n = len(names)
    adj = {i: [] for i in range(n)}
    node_names = {i: names[i] for i in range(n)}
    heights = {i: 0.0 for i in range(n)}
    for idx, row in enumerate(Z):
        u, v, dist, _ = int(row[0]), int(row[1]), float(row[2]), row[3]
        w = n + idx
        h = dist / 2.0
        heights[w] = h
        lu = max(0.0, h - heights[u])
        lv = max(0.0, h - heights[v])
        adj[w] = [(u, lu), (v, lv)]
        adj[u].append((w, lu))
        adj[v].append((w, lv))
    root = n + len(Z) - 1
    return adj, root, node_names


def _tree_to_directed(adj, root):
    """Root an undirected tree at ``root``, returning children dict ``{u: [(v, dist), ...]}``."""
    children = {root: []}
    stack = [(root, -1)]
    while stack:
        u, parent = stack.pop()
        kids = []
        for v, dist in adj.get(u, []):
            if v == parent:
                continue
            kids.append((v, dist))
            children[v] = []
            stack.append((v, u))
        children[u] = kids
    return children


def _to_newick(children, root, node_names):
    """Export rooted tree to Newick string."""
    def _rec(u):
        kids = children.get(u, [])
        if not kids:
            return str(node_names.get(u, f"N{u}"))
        inner = ",".join(f"{_rec(v)}:{d:.5f}" for v, d in kids)
        return f"({inner})"
    return _rec(root) + ";"


def _describe_clone_tag(med_ploidy, med_fga):
    if med_fga < 10.0 and 1.8 <= med_ploidy <= 2.2:
        return "Diploid-like"
    if med_ploidy < 1.85:
        return "Hypodiploid"
    if med_ploidy <= 2.25:
        return "Near-Diploid Altered"
    if med_ploidy <= 2.75:
        return "Hyperdiploid"
    if med_ploidy <= 3.4:
        return "Triploid-like"
    return "High-Ploidy Aneuploid"


def _compute_chrom_blocks(chrom_labels):
    """Return list of dicts: label, short, start_idx, end_idx (exclusive), mid."""
    blocks = []
    if len(chrom_labels) == 0:
        return blocks
    start = 0
    cur = chrom_labels[0]
    for i in range(1, len(chrom_labels)):
        if chrom_labels[i] != cur:
            blocks.append({
                "label": cur,
                "short": _chrom_short(cur),
                "start_idx": start,
                "end_idx": i,
                "mid": 0.5 * (start + i - 1),
            })
            cur = chrom_labels[i]
            start = i
    blocks.append({
        "label": cur,
        "short": _chrom_short(cur),
        "start_idx": start,
        "end_idx": len(chrom_labels),
        "mid": 0.5 * (start + len(chrom_labels) - 1),
    })
    return blocks


# ---------------------------------------------------------------------------
# Plotting Functions
# ---------------------------------------------------------------------------

def plot_cell_qc(cell_df, min_reads, min_median_count, clone_colors, out_png, dpi=200, also_pdf=False):
    """2-panel Cell QC scatter: Reads vs Median Bin Count, and Median Bin Count vs MAPD."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.1))

    reads = cell_df["total_reads"].to_numpy(dtype=float)
    meds = cell_df["median_bin_count"].to_numpy(dtype=float)
    passed = cell_df["qc_pass"].to_numpy(dtype=bool)

    # Panel A: Total Reads vs Median Bin Count (log1p-style symlog handles 0 cleanly)
    x_plot = np.maximum(reads, 1.0)
    y_plot = np.maximum(meds, 0.5)

    # Shaded passing quadrant
    xmax = max(float(x_plot.max()) * 1.8, max(min_reads, 1e5) * 5.0)
    ymax = max(float(y_plot.max()) * 1.8, max(min_median_count, 10.0) * 5.0)
    ax1.axvspan(max(min_reads, 1.0), xmax, ymin=0, ymax=1, color="#ecfdf5", alpha=0.45, zorder=0)
    ax1.axhline(max(min_median_count, 0.5), color="#dc2626", ls="--", lw=1.1, zorder=2,
                label=f"Min median count ({min_median_count:g})")
    ax1.axvline(max(min_reads, 1.0), color="#b91c1c", ls=":", lw=1.2, zorder=2,
                label=f"Min reads ({min_reads/1e6:.2f}M)")

    # Plot passing cells grouped by subclone
    clones = [c for c in sorted(cell_df.loc[passed, "clone"].unique()) if c and c != "QC-Fail"]
    for cl in clones:
        sub = cell_df[(cell_df["qc_pass"]) & (cell_df["clone"] == cl)]
        ax1.scatter(
            np.maximum(sub["total_reads"].to_numpy(dtype=float), 1.0),
            np.maximum(sub["median_bin_count"].to_numpy(dtype=float), 0.5),
            s=40, alpha=0.85, color=clone_colors.get(cl, "#2563eb"),
            edgecolors="#ffffff", linewidths=0.5, label=f"{cl} (n={len(sub)})", zorder=4,
        )

    # Plot QC-failed cells
    failed_df = cell_df[~cell_df["qc_pass"]]
    if not failed_df.empty:
        fx = np.maximum(failed_df["total_reads"].to_numpy(dtype=float), 1.0)
        fy = np.maximum(failed_df["median_bin_count"].to_numpy(dtype=float), 0.5)
        ax1.scatter(
            fx, fy, s=62, marker="X", color="#dc2626", edgecolors="#7f1d1d",
            linewidths=0.6, label=f"QC Fail (n={len(failed_df)})", zorder=5,
        )
        for idx_f, (_, frow) in enumerate(failed_df.head(6).iterrows()):
            ax1.annotate(
                str(frow["cell"]),
                xy=(max(float(frow["total_reads"]), 1.0), max(float(frow["median_bin_count"]), 0.5)),
                xytext=(8, 6 + idx_f * 9), textcoords="offset points",
                fontsize=7.5, color="#991b1b", fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.18", fc="#fef2f2", ec="#fecaca", lw=0.6),
            )

    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(0.5, xmax)
    ax1.set_ylim(0.3, ymax)
    ax1.set_xlabel("Total Mapped Bin Reads (log scale)")
    ax1.set_ylabel("Median Reads per Bin (log scale)")
    ax1.set_title(f"Single-Cell Sequencing Depth & QC ({int(passed.sum())}/{len(cell_df)} Pass)")
    ax1.grid(True, which="major", ls=":", alpha=0.45, color="#cbd5e1")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="upper left", frameon=True, facecolor="#ffffff", edgecolor="#e2e8f0", ncol=2, fontsize=7.8)

    # Panel B: Median Bin Count vs MAPD (amplification noise)
    valid_mapd = cell_df[(cell_df["qc_pass"]) & (cell_df["mapd"].notna())]
    if not valid_mapd.empty:
        for cl in clones:
            sub = valid_mapd[valid_mapd["clone"] == cl]
            if sub.empty:
                continue
            ax2.scatter(
                sub["median_bin_count"].to_numpy(dtype=float),
                sub["mapd"].to_numpy(dtype=float),
                s=42, alpha=0.85, color=clone_colors.get(cl, "#2563eb"),
                edgecolors="#ffffff", linewidths=0.5, label=cl, zorder=4,
            )
        med_mapd = float(valid_mapd["mapd"].median())
        ax2.axhline(med_mapd, color="#334155", ls="--", lw=1.0, label=f"Median MAPD = {med_mapd:.3f}", zorder=2)
        ax2.axhline(0.45, color="#f59e0b", ls=":", lw=1.1, label="High-noise guide (0.45)", zorder=2)

        # Annotate top-3 noisiest cells
        noisy = valid_mapd.nlargest(3, "mapd")
        for _, nrow in noisy.iterrows():
            if float(nrow["mapd"]) > max(med_mapd * 1.35, 0.35):
                ax2.annotate(
                    str(nrow["cell"]),
                    xy=(float(nrow["median_bin_count"]), float(nrow["mapd"])),
                    xytext=(6, 4), textcoords="offset points",
                    fontsize=7.5, color="#475569",
                )
        ax2.set_xlabel("Median Reads per Bin")
        ax2.set_ylabel("MAPD (Median |Δ log₂ Ratio|)")
        ax2.set_title("Bin-to-Bin Amplification Noise (MAPD) vs Depth")
        ax2.grid(True, ls=":", alpha=0.45, color="#cbd5e1")
        ax2.legend(loc="upper right", frameon=True, facecolor="#ffffff", edgecolor="#e2e8f0", fontsize=7.8)
    else:
        ax2.text(0.5, 0.5, "Per-bin .cna.txt files not available\nfor MAPD calculation",
                 ha="center", va="center", transform=ax2.transAxes, color="#64748b", fontsize=10)
        ax2.set_title("Bin-to-Bin Noise (MAPD)")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    fig.tight_layout(w_pad=2.4)
    _save_fig(fig, out_png, dpi=dpi, also_pdf=also_pdf)


def plot_read_qc_sc(cell_df, out_png, dpi=200, also_pdf=False):
    """3-panel fastp read QC summary across single cells (when fastp JSONs exist)."""
    sub = cell_df[cell_df["clean_reads"].notna()].copy()
    if sub.empty:
        return False

    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.2))

    # Panel 1: Clean Reads distribution (Millions)
    ax = axes[0]
    vals = sub["clean_reads"].to_numpy(dtype=float) / 1e6
    ax.hist(vals, bins=min(25, max(8, len(vals) // 4)), color="#2563eb", alpha=0.82, edgecolor="#ffffff")
    ax.axvline(float(np.median(vals)), color="#0f172a", ls="--", lw=1.2,
               label=f"Median: {np.median(vals):.2f}M")
    ax.set_xlabel("Clean Reads per Cell (Millions)")
    ax.set_ylabel("Number of Cells")
    ax.set_title("Clean Read Count Distribution")
    ax.legend(frameon=True, facecolor="#ffffff", edgecolor="#e2e8f0")
    ax.grid(True, axis="y", ls=":", alpha=0.45)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # Panel 2: Q30 Rate (%)
    ax = axes[1]
    q30 = sub["q30_rate"].to_numpy(dtype=float)
    ax.hist(q30, bins=min(20, max(8, len(q30) // 4)), color="#0d9488", alpha=0.82, edgecolor="#ffffff")
    ax.axvline(float(np.median(q30)), color="#0f172a", ls="--", lw=1.2,
               label=f"Median: {np.median(q30):.1f}%")
    ax.set_xlabel("Q30 Base Rate (%)")
    ax.set_ylabel("Number of Cells")
    ax.set_title("Sequencing Quality (Q30%)")
    ax.legend(frameon=True, facecolor="#ffffff", edgecolor="#e2e8f0")
    ax.grid(True, axis="y", ls=":", alpha=0.45)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # Panel 3: GC Content vs Duplication Rate
    ax = axes[2]
    ax.scatter(
        sub["gc_content"].to_numpy(dtype=float),
        sub["dup_rate"].to_numpy(dtype=float),
        s=34, alpha=0.78, color="#d97706", edgecolors="#ffffff", linewidths=0.4,
    )
    ax.set_xlabel("GC Content (%)")
    ax.set_ylabel("Duplication Rate (%)")
    ax.set_title("GC Content vs PCR Duplication Rate")
    ax.grid(True, ls=":", alpha=0.45)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.tight_layout(w_pad=2.0)
    _save_fig(fig, out_png, dpi=dpi, also_pdf=also_pdf)
    return True


def plot_ploidy_diagnostics(cell_df, clone_colors, out_png, dpi=200, also_pdf=False):
    """2-panel Ploidy distribution histogram & Ploidy vs SSE fit quality."""
    passing = cell_df[cell_df["qc_pass"] & cell_df["ploidy"].notna()].copy()
    if passing.empty:
        return False

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 4.8))
    clones = [c for c in sorted(passing["clone"].unique()) if c and c != "QC-Fail"]

    # Panel A: Stacked ploidy histogram by subclone
    p_vals = passing["ploidy"].to_numpy(dtype=float)
    p_min = max(1.0, math.floor(float(p_vals.min()) * 4) / 4.0 - 0.1)
    p_max = min(6.5, math.ceil(float(p_vals.max()) * 4) / 4.0 + 0.1)
    if p_max - p_min < 0.6:
        p_min, p_max = max(1.0, p_min - 0.4), p_max + 0.4
    bins = np.linspace(p_min, p_max, 26)

    data_by_clone = [passing.loc[passing["clone"] == cl, "ploidy"].to_numpy(dtype=float) for cl in clones]
    colors_list = [clone_colors.get(cl, "#2563eb") for cl in clones]
    labels_list = [
        f"{cl} (n={len(arr)}, med={np.median(arr):.2f})"
        for cl, arr in zip(clones, data_by_clone)
    ]
    ax1.hist(data_by_clone, bins=bins, stacked=True, color=colors_list,
             label=labels_list, edgecolor="#ffffff", linewidth=0.5, alpha=0.9)
    ax1.axvline(2.0, color="#334155", ls="--", lw=1.1, label="Diploid (2.0)")
    ax1.set_xlabel("Estimated Cell Ploidy")
    ax1.set_ylabel("Number of Passing Cells")
    ax1.set_title("Estimated Ploidy Distribution by Subclone")
    ax1.grid(True, axis="y", ls=":", alpha=0.45, color="#cbd5e1")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="upper right", frameon=True, facecolor="#ffffff", edgecolor="#e2e8f0", fontsize=8.0)

    # Panel B: Ploidy vs SSE scatter
    sse_df = passing[passing["ploidy_sse"].notna()]
    if not sse_df.empty:
        for cl in clones:
            sub = sse_df[sse_df["clone"] == cl]
            if sub.empty:
                continue
            ax2.scatter(
                sub["ploidy"].to_numpy(dtype=float),
                sub["ploidy_sse"].to_numpy(dtype=float),
                s=44, alpha=0.85, color=clone_colors.get(cl, "#2563eb"),
                edgecolors="#ffffff", linewidths=0.5, label=cl, zorder=4,
            )
        ax2.axvline(2.0, color="#64748b", ls="--", lw=0.9, zorder=1)
        ax2.set_xlabel("Estimated Cell Ploidy")
        ax2.set_ylabel("Integer-CN Fit Error (SSE)")
        ax2.set_title("Ploidy Fit Quality (Least-Squares SSE)")
        ax2.grid(True, ls=":", alpha=0.45, color="#cbd5e1")
        ax2.legend(loc="upper left", frameon=True, facecolor="#ffffff", edgecolor="#e2e8f0", fontsize=8.0)
    else:
        ax2.text(0.5, 0.5, "Ploidy SSE scores not available", ha="center", va="center",
                 transform=ax2.transAxes, color="#64748b")
        ax2.set_title("Ploidy Fit Quality (SSE)")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    fig.tight_layout(w_pad=2.4)
    _save_fig(fig, out_png, dpi=dpi, also_pdf=also_pdf)
    return True


def plot_clustered_heatmap(
    cn_matrix,
    passing_cells,
    cell_df,
    chrom_blocks,
    Z,
    leaf_order,
    clone_colors,
    group_col,
    meta_colors,
    out_png,
    dpi=200,
    also_pdf=True,
):
    """Genome-wide clustered integer-CN heatmap with dendrogram, tracks, and FGA strip."""
    n_cells, n_bins = cn_matrix.shape
    if n_cells == 0 or n_bins == 0:
        return False

    ordered_cells = [passing_cells[i] for i in leaf_order]
    M_ord = np.clip(cn_matrix[leaf_order, :], 0, 6)

    cell_lookup = cell_df.set_index("cell").to_dict(orient="index")
    clones_ord = [cell_lookup[c]["clone"] for c in ordered_cells]
    ploidy_ord = np.array([float(cell_lookup[c].get("ploidy") or 2.0) for c in ordered_cells])
    fga_ord = np.array([float(cell_lookup[c].get("fga_diploid") or 0.0) for c in ordered_cells])

    has_meta = bool(group_col) and any(cell_lookup[c].get("meta_group") for c in ordered_cells)
    has_dendro = Z is not None and n_cells >= 2

    fig_h = max(7.2, min(14.0, 3.6 + 0.072 * n_cells))
    fig = plt.figure(figsize=(16.0, fig_h))

    width_ratios = []
    if has_dendro:
        width_ratios.append(1.45)  # dendrogram
    width_ratios.append(0.28)      # subclone strip
    width_ratios.append(0.28)      # ploidy strip
    if has_meta:
        width_ratios.append(0.28)  # metadata strip
    width_ratios.append(11.5)      # main CN heatmap
    width_ratios.append(1.15)      # FGA % mini barplot

    gs = gridspec.GridSpec(
        4, len(width_ratios),
        height_ratios=[0.36, 10.0, 0.52, 1.25 if has_meta else 0.78],
        width_ratios=width_ratios,
        hspace=0.04,
        wspace=0.07,
    )

    col_idx = 0
    if has_dendro:
        ax_dend = fig.add_subplot(gs[1, col_idx])
        col_idx += 1
    else:
        ax_dend = None

    ax_clone = fig.add_subplot(gs[1, col_idx])
    col_idx += 1
    ax_ploidy = fig.add_subplot(gs[1, col_idx])
    col_idx += 1

    if has_meta:
        ax_meta = fig.add_subplot(gs[1, col_idx])
        col_idx += 1
    else:
        ax_meta = None

    ax_chr = fig.add_subplot(gs[0, col_idx])
    ax_hm = fig.add_subplot(gs[1, col_idx])
    ax_leg = fig.add_subplot(gs[3, :])
    ax_fga = fig.add_subplot(gs[1, col_idx + 1])

    # 1. Left Dendrogram (note: imshow puts row 0 at top, dendrogram puts leaf 0 at bottom -> invert_yaxis)
    if ax_dend is not None:
        dendrogram(
            Z,
            ax=ax_dend,
            orientation="left",
            no_labels=True,
            color_threshold=0,
            above_threshold_color="#334155",
            link_color_func=lambda k: "#334155",
        )
        ax_dend.invert_yaxis()
        ax_dend.set_xticks([])
        ax_dend.set_yticks([])
        for sp in ax_dend.spines.values():
            sp.set_visible(False)

    # 2. Subclone color strip
    clone_rgb = np.array([mcolors.to_rgb(clone_colors.get(c, "#94a3b8")) for c in clones_ord])[:, None, :]
    ax_clone.imshow(clone_rgb, aspect="auto", interpolation="nearest")
    ax_clone.set_xticks([])
    ax_clone.set_yticks([])
    ax_clone.text(0.5, 1.012, "Clone", transform=ax_clone.transAxes,
                  ha="left", va="bottom", rotation=45, fontsize=8.3, fontweight="bold", color="#0f172a")
    for sp in ax_clone.spines.values():
        sp.set_edgecolor("#cbd5e1")
        sp.set_linewidth(0.6)

    # 3. Ploidy continuous strip
    ploidy_cmap = plt.get_cmap("viridis")
    p_norm = mcolors.Normalize(vmin=1.5, vmax=4.2)
    ax_ploidy.imshow(ploidy_ord[:, None], aspect="auto", interpolation="nearest", cmap=ploidy_cmap, norm=p_norm)
    ax_ploidy.set_xticks([])
    ax_ploidy.set_yticks([])
    ax_ploidy.text(0.5, 1.012, "Ploidy", transform=ax_ploidy.transAxes,
                   ha="left", va="bottom", rotation=45, fontsize=8.3, fontweight="bold", color="#0f172a")
    for sp in ax_ploidy.spines.values():
        sp.set_edgecolor("#cbd5e1")
        sp.set_linewidth(0.6)

    # 4. Optional Metadata strip
    if ax_meta is not None:
        meta_vals = [cell_lookup[c].get("meta_group", "") or "Unassigned" for c in ordered_cells]
        meta_rgb = np.array([mcolors.to_rgb(meta_colors.get(v, "#cbd5e1")) for v in meta_vals])[:, None, :]
        ax_meta.imshow(meta_rgb, aspect="auto", interpolation="nearest")
        ax_meta.set_xticks([])
        ax_meta.set_yticks([])
        short_g = group_col[:10] if len(group_col) > 10 else group_col
        ax_meta.text(0.5, 1.012, short_g, transform=ax_meta.transAxes,
                     ha="left", va="bottom", rotation=45, fontsize=8.3, fontweight="bold", color="#0f172a")
        for sp in ax_meta.spines.values():
            sp.set_edgecolor("#cbd5e1")
            sp.set_linewidth(0.6)

    # 5. Top Chromosome Header Bar
    ax_chr.set_xlim(-0.5, n_bins - 0.5)
    ax_chr.set_ylim(0, 1)
    for idx_b, blk in enumerate(chrom_blocks):
        bg = "#1e293b" if idx_b % 2 == 0 else "#475569"
        rect = mpatches.Rectangle(
            (blk["start_idx"] - 0.5, 0), blk["end_idx"] - blk["start_idx"], 1.0,
            facecolor=bg, edgecolor="#ffffff", linewidth=0.5,
        )
        ax_chr.add_patch(rect)
        span_frac = (blk["end_idx"] - blk["start_idx"]) / max(n_bins, 1)
        if span_frac >= 0.014 or len(chrom_blocks) <= 25:
            fs = 7.6 if span_frac >= 0.02 else 6.4
            ax_chr.text(
                blk["mid"], 0.5, blk["short"],
                ha="center", va="center", color="#ffffff", fontsize=fs, fontweight="bold",
            )
    ax_chr.axis("off")

    # 6. Main Integer CN Heatmap
    ax_hm.imshow(M_ord, aspect="auto", interpolation="nearest", cmap=CN_CMAP, norm=CN_NORM)
    for blk in chrom_blocks[1:]:
        ax_hm.axvline(blk["start_idx"] - 0.5, color="#334155", linewidth=0.55, alpha=0.55)

    # Horizontal dashed dividers between clones in leaf order
    for i in range(1, n_cells):
        if clones_ord[i] != clones_ord[i - 1]:
            ax_hm.axhline(i - 0.5, color="#0f172a", linewidth=0.8, alpha=0.65)

    ax_hm.set_xticks([blk["mid"] for blk in chrom_blocks])
    ax_hm.set_xticklabels([blk["short"] for blk in chrom_blocks], fontsize=7.8)
    ax_hm.set_xlabel("Genomic Bins across Chromosomes", fontsize=9.5, labelpad=4)
    ax_hm.set_yticks([])

    # 7. Right FGA (%) bar strip (aligned row-by-row with heatmap)
    y_pos = np.arange(n_cells)
    bar_cols = [clone_colors.get(c, "#2563eb") for c in clones_ord]
    ax_fga.barh(y_pos, fga_ord, height=0.88, color=bar_cols, alpha=0.85, edgecolor="none")
    ax_fga.set_ylim(n_cells - 0.5, -0.5)
    ax_fga.set_xlim(0, 105)
    ax_fga.set_xticks([0, 50, 100])
    ax_fga.set_xticklabels(["0", "50", "100"], fontsize=7.5)
    ax_fga.set_yticks([])
    ax_fga.set_title("FGA %", fontsize=8.5, fontweight="bold", pad=6)
    ax_fga.grid(True, axis="x", ls=":", alpha=0.45, color="#cbd5e1")
    ax_fga.spines["top"].set_visible(False)
    ax_fga.spines["right"].set_visible(False)

    # 8. Bottom unified legend strip (clean non-overlapping rows below x-axis)
    ax_leg.axis("off")
    cn_labels = ["CN=0", "CN=1", "CN=2 (Diploid)", "CN=3", "CN=4", "CN=5", "CN≥6"]
    cn_handles = [
        mpatches.Patch(facecolor=CN_COLORS[i], edgecolor="#94a3b8", linewidth=0.6, label=cn_labels[i])
        for i in range(len(CN_COLORS))
    ]
    leg1 = ax_leg.legend(
        handles=cn_handles, loc="upper left", bbox_to_anchor=(0.0, 0.98),
        ncol=7, frameon=True, facecolor="#f8fafc", edgecolor="#e2e8f0",
        title="Integer Copy Number", title_fontsize=8.2, fontsize=8.0, handlelength=1.2,
    )
    ax_leg.add_artist(leg1)

    unique_clones = sorted(set(clones_ord), key=lambda s: int(s[1:]) if s[1:].isdigit() else 99)
    clone_handles = [
        mpatches.Patch(
            facecolor=clone_colors.get(c, "#2563eb"), edgecolor="#ffffff",
            label=f"{c} (n={clones_ord.count(c)})",
        )
        for c in unique_clones
    ]
    leg2 = ax_leg.legend(
        handles=clone_handles, loc="upper right", bbox_to_anchor=(1.0, 0.98),
        ncol=min(6, len(clone_handles)), frameon=True, facecolor="#f8fafc", edgecolor="#e2e8f0",
        title="Detected Subclones", title_fontsize=8.2, fontsize=8.0, handlelength=1.2,
    )
    ax_leg.add_artist(leg2)

    if has_meta:
        meta_vals_u = sorted(set(cell_lookup[c].get("meta_group", "") or "Unassigned" for c in ordered_cells))
        meta_handles = [
            mpatches.Patch(facecolor=meta_colors.get(m, "#cbd5e1"), edgecolor="#ffffff", label=m)
            for m in meta_vals_u[:8]
        ]
        ax_leg.legend(
            handles=meta_handles, loc="lower center", bbox_to_anchor=(0.5, -0.08),
            ncol=min(6, len(meta_handles)), frameon=True, facecolor="#f8fafc", edgecolor="#e2e8f0",
            title=f"Metadata ({group_col})", title_fontsize=8.0, fontsize=7.9, handlelength=1.2,
        )

    fig.suptitle(
        f"Genome-Wide Single-Cell Integer Copy-Number Heatmap ({n_cells} Passing Cells × {n_bins:,} Bins)",
        fontsize=13, fontweight="bold", y=0.945, color="#0f172a",
    )
    _save_fig(fig, out_png, dpi=dpi, also_pdf=also_pdf)
    return True


def plot_clone_consensus(
    cn_matrix,
    passing_cells,
    cell_df,
    clone_summary,
    chrom_blocks,
    clone_colors,
    out_png,
    dpi=200,
    also_pdf=False,
):
    """Top cohort gain/loss frequency + stacked per-subclone consensus CN profiles."""
    n_cells, n_bins = cn_matrix.shape
    if n_cells == 0 or n_bins == 0:
        return False

    cell_to_idx = {c: i for i, c in enumerate(passing_cells)}
    n_clones = len(clone_summary)
    fig_h = 3.1 + 1.65 * n_clones
    fig, axes = plt.subplots(
        n_clones + 1, 1,
        figsize=(14.5, fig_h),
        sharex=True,
        gridspec_kw={"height_ratios": [1.55] + [1.0] * n_clones, "hspace": 0.14},
    )
    if n_clones == 0:
        axes = [axes]

    x = np.arange(n_bins)

    # Panel 0: Cohort-wide Gain (>2) vs Loss (<2) frequency
    ax0 = axes[0]
    gain_freq = (cn_matrix > 2).mean(axis=0) * 100.0
    loss_freq = (cn_matrix < 2).mean(axis=0) * 100.0
    for idx_b, blk in enumerate(chrom_blocks):
        if idx_b % 2 == 1:
            ax0.axvspan(blk["start_idx"], blk["end_idx"], color="#f1f5f9", alpha=0.65, zorder=0)
    ax0.fill_between(x, 0, gain_freq, color="#ef4444", alpha=0.72, label="Gain (CN > 2)", zorder=3)
    ax0.fill_between(x, 0, -loss_freq, color="#2563eb", alpha=0.72, label="Loss (CN < 2)", zorder=3)
    ax0.axhline(0, color="#334155", lw=0.9, zorder=4)
    ax0.set_ylim(-105, 105)
    ax0.set_yticks([-100, -50, 0, 50, 100])
    ax0.set_yticklabels(["100%", "50%", "0%", "50%", "100%"])
    ax0.set_ylabel("Cohort % Cells\n(Loss ↓ / Gain ↑)", fontsize=9)
    ax0.set_title(
        f"Cohort Alteration Frequency & Subclone Consensus Copy-Number Profiles ({n_cells} Cells)",
        fontsize=12, fontweight="bold", pad=8,
    )
    ax0.legend(loc="upper right", frameon=True, facecolor="#ffffff", edgecolor="#e2e8f0", ncol=2, fontsize=8.2)
    ax0.grid(True, axis="y", ls=":", alpha=0.45, color="#cbd5e1")
    ax0.spines["top"].set_visible(False)
    ax0.spines["right"].set_visible(False)

    # Subclone consensus panels
    for k_idx, cinfo in enumerate(clone_summary):
        ax = axes[k_idx + 1]
        cl = cinfo["clone"]
        sub_cells = cell_df.loc[(cell_df["qc_pass"]) & (cell_df["clone"] == cl), "cell"].tolist()
        sub_idx = [cell_to_idx[c] for c in sub_cells if c in cell_to_idx]
        sub_M = cn_matrix[sub_idx, :]
        med_cn = np.median(sub_M, axis=0)
        q25 = np.percentile(sub_M, 25, axis=0)
        q75 = np.percentile(sub_M, 75, axis=0)

        for idx_b, blk in enumerate(chrom_blocks):
            if idx_b % 2 == 1:
                ax.axvspan(blk["start_idx"], blk["end_idx"], color="#f1f5f9", alpha=0.65, zorder=0)

        col = clone_colors.get(cl, "#2563eb")
        ax.axhline(2.0, color="#94a3b8", ls="--", lw=0.9, zorder=1)
        ax.fill_between(x, np.clip(q25, 0, 6.2), np.clip(q75, 0, 6.2), color=col, alpha=0.22, zorder=2)
        ax.plot(x, np.clip(med_cn, 0, 6.2), color=col, lw=1.45, zorder=3)

        # Highlight regions clearly above/below diploid
        ax.fill_between(x, 2.0, np.clip(med_cn, 0, 6.2), where=(med_cn > 2.2),
                        color="#ef4444", alpha=0.18, zorder=2)
        ax.fill_between(x, 2.0, np.clip(med_cn, 0, 6.2), where=(med_cn < 1.8),
                        color="#2563eb", alpha=0.18, zorder=2)

        ax.set_ylim(-0.2, 6.8)
        ax.set_yticks([0, 1, 2, 3, 4, 5, 6])
        ax.set_yticklabels(["0", "1", "2", "3", "4", "5", "6+"])
        ax.set_ylabel(f"{cl} (n={cinfo['n_cells']})\nPloidy {cinfo['median_ploidy']:.2f}",
                      fontsize=8.5, fontweight="bold", color=col)
        ax.text(
            0.995, 0.95,
            f"{cinfo['clone_tag']} | Med FGA: {cinfo['median_fga']:.1f}%",
            transform=ax.transAxes, ha="right", va="top", fontsize=7.8,
            color="#334155", zorder=8,
            bbox=dict(boxstyle="round,pad=0.22", fc="#ffffff", ec="#cbd5e1", alpha=0.96),
        )
        ax.grid(True, axis="y", ls=":", alpha=0.4, color="#cbd5e1")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    axes[-1].set_xlim(0, n_bins - 1)
    axes[-1].set_xticks([blk["mid"] for blk in chrom_blocks])
    axes[-1].set_xticklabels([blk["short"] for blk in chrom_blocks], fontsize=8.2)
    axes[-1].set_xlabel("Chromosome", fontsize=10)

    _save_fig(fig, out_png, dpi=dpi, also_pdf=also_pdf)
    return True


def plot_clonal_tree_and_pca(
    cn_matrix,
    passing_cells,
    cell_df,
    children,
    root,
    node_names,
    tree_method,
    clone_colors,
    out_png,
    dpi=200,
    also_pdf=True,
):
    """2-panel Clonal Phylogeny (Diploid-rooted NJ/UPGMA) + 2D PCA embedding."""
    n_cells = len(passing_cells)
    if n_cells < 2:
        return False

    cell_lookup = cell_df.set_index("cell").to_dict(orient="index")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 6.2), gridspec_kw={"width_ratios": [1.22, 1.0]})

    # --- Panel A: Rectangular Phylogram rooted at Diploid Outgroup ---
    # Compute x (cumulative branch length from root) and y (leaf ordering)
    x_coord = {root: 0.0}
    y_coord = {}
    leaf_counter = [0]

    # Sort children by subtree size/clone so clades appear visually grouped
    subtree_size = {}
    def _calc_size(u):
        kids = children.get(u, [])
        if not kids:
            subtree_size[u] = 1
            return 1
        s = sum(_calc_size(v) for v, _ in kids)
        subtree_size[u] = s
        return s

    _calc_size(root)

    def _layout(u):
        kids = sorted(children.get(u, []), key=lambda kv: subtree_size.get(kv[0], 1))
        if not kids:
            y_coord[u] = float(leaf_counter[0])
            leaf_counter[0] += 1
            return y_coord[u]
        ys = []
        for v, dist in kids:
            x_coord[v] = x_coord[u] + max(0.0, float(dist))
            ys.append(_layout(v))
        y_coord[u] = 0.5 * (min(ys) + max(ys))
        return y_coord[u]

    _layout(root)

    # Draw edges
    for u, kids in children.items():
        if not kids:
            continue
        ys = [y_coord[v] for v, _ in kids]
        ax1.plot([x_coord[u], x_coord[u]], [min(ys), max(ys)], color="#475569", lw=1.0, zorder=2)
        for v, _ in kids:
            ax1.plot([x_coord[u], x_coord[v]], [y_coord[v], y_coord[v]], color="#475569", lw=1.0, zorder=2)

    # Draw tips
    max_x = max(x_coord.values()) if x_coord else 1.0
    if max_x <= 1e-6:
        max_x = 1.0

    # Mark root
    ax1.scatter([x_coord[root]], [y_coord[root]], s=70, marker="D", color="#0f172a",
                edgecolors="#ffffff", linewidths=0.8, zorder=5)

    present_clones = set()
    for u, name in node_names.items():
        if u == root or children.get(u):
            continue
        info = cell_lookup.get(name, {})
        cl = info.get("clone", "C1")
        col = clone_colors.get(cl, "#2563eb")
        present_clones.add(cl)
        ax1.scatter([x_coord[u]], [y_coord[u]], s=34, color=col, edgecolors="#ffffff",
                    linewidths=0.4, zorder=4)
        if n_cells <= 45:
            ax1.text(x_coord[u] + max_x * 0.015, y_coord[u], name, va="center",
                     fontsize=6.5, color="#334155")

    tree_leg_handles = [
        plt.Line2D([0], [0], marker="D", color="w", markerfacecolor="#0f172a",
                   markersize=7.0, label="Diploid Root (CN=2)")
    ]
    for cl in sorted(present_clones, key=lambda s: int(s[1:]) if s[1:].isdigit() else 99):
        tree_leg_handles.append(
            plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=clone_colors.get(cl, "#2563eb"),
                       markersize=6.2, label=cl)
        )

    ax1.set_xlim(-max_x * 0.05, max_x * (1.22 if n_cells <= 45 else 1.08))
    ax1.set_ylim(-2.5, max(leaf_counter[0] + 1.5, 4.0))
    ax1.set_yticks([])
    ax1.set_xlabel("Evolutionary CN Distance (Mean |ΔCN| per Bin)")
    ax1.set_title(f"Diploid-Rooted Clonal Phylogeny ({tree_method})")
    ax1.grid(True, axis="x", ls=":", alpha=0.45, color="#cbd5e1")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.spines["left"].set_visible(False)
    ax1.legend(handles=tree_leg_handles, loc="upper left", frameon=True,
               facecolor="#ffffff", edgecolor="#e2e8f0", fontsize=8.0)

    # --- Panel B: 2D PCA Embedding of Integer CN Profiles ---
    M_clip = np.clip(cn_matrix.astype(float), 0.0, 8.0)
    M_centered = M_clip - M_clip.mean(axis=0, keepdims=True)
    total_var = float(np.sum(M_centered ** 2))
    if total_var > 1e-8 and n_cells >= 2:
        U, S, _ = np.linalg.svd(M_centered, full_matrices=False)
        pc1 = U[:, 0] * S[0]
        pc2 = U[:, 1] * S[1] if len(S) > 1 else np.zeros(n_cells)
        var1 = (S[0] ** 2) / total_var * 100.0
        var2 = ((S[1] ** 2) / total_var * 100.0) if len(S) > 1 else 0.0
    else:
        pc1 = np.zeros(n_cells)
        pc2 = np.zeros(n_cells)
        var1, var2 = 0.0, 0.0

    clones_arr = np.array([cell_lookup[c]["clone"] for c in passing_cells])
    for cl in sorted(set(clones_arr)):
        mask = clones_arr == cl
        col = clone_colors.get(cl, "#2563eb")
        ax2.scatter(
            pc1[mask], pc2[mask], s=48, alpha=0.86, color=col,
            edgecolors="#ffffff", linewidths=0.5, label=f"{cl} (n={int(mask.sum())})", zorder=4,
        )
        # Clone centroid badge
        cx, cy = float(np.mean(pc1[mask])), float(np.mean(pc2[mask]))
        ax2.scatter([cx], [cy], s=110, marker="*", color=col, edgecolors="#0f172a", linewidths=0.7, zorder=5)
        ax2.annotate(
            cl, xy=(cx, cy), xytext=(7, 5), textcoords="offset points",
            fontsize=8.5, fontweight="bold", color=col,
            bbox=dict(boxstyle="round,pad=0.18", fc="#ffffff", ec=col, lw=0.7, alpha=0.92),
            zorder=6,
        )

    ax2.axhline(0, color="#cbd5e1", lw=0.8, ls="--", zorder=1)
    ax2.axvline(0, color="#cbd5e1", lw=0.8, ls="--", zorder=1)
    ax2.set_xlabel(f"PC1 ({var1:.1f}% variance)")
    ax2.set_ylabel(f"PC2 ({var2:.1f}% variance)")
    ax2.set_title("Single-Cell Copy-Number PCA Subclone Map")
    ax2.grid(True, ls=":", alpha=0.45, color="#cbd5e1")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(loc="best", frameon=True, facecolor="#ffffff", edgecolor="#e2e8f0", fontsize=8.0)

    fig.tight_layout(w_pad=2.2)
    _save_fig(fig, out_png, dpi=dpi, also_pdf=also_pdf)
    return True


def plot_cnv_instability(cell_df, clone_colors, out_png, dpi=200, also_pdf=False):
    """2-panel CNV instability score: ranked FGA waterfall + subclone FGA/breakpoint boxplots."""
    passing = cell_df[cell_df["qc_pass"]].copy()
    if passing.empty:
        return False

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 5.0), gridspec_kw={"width_ratios": [1.25, 1.0]})

    # Panel A: Ranked per-cell FGA (%) waterfall colored by subclone
    ranked = passing.sort_values(["fga_diploid", "aneuploidy_score"], ascending=True).reset_index(drop=True)
    x = np.arange(len(ranked))
    colors = [clone_colors.get(c, "#2563eb") for c in ranked["clone"]]
    ax1.bar(x, ranked["fga_diploid"].to_numpy(dtype=float), width=0.88, color=colors, edgecolor="none", alpha=0.9)

    med_fga = float(ranked["fga_diploid"].median())
    ax1.axhline(med_fga, color="#0f172a", ls="--", lw=1.1, label=f"Cohort median ({med_fga:.1f}%)")
    clones = [c for c in sorted(ranked["clone"].unique()) if c and c != "QC-Fail"]
    handles = [mpatches.Patch(facecolor=clone_colors.get(c, "#2563eb"), label=c) for c in clones]
    handles.append(plt.Line2D([0], [0], color="#0f172a", ls="--", lw=1.1, label=f"Median ({med_fga:.1f}%)"))

    ax1.set_xlim(-0.8, len(ranked) - 0.2)
    ax1.set_ylim(0, 106)
    ax1.set_xlabel(f"Passing Cells Ranked by Genome Altered (n={len(ranked)})")
    ax1.set_ylabel("Fraction of Genome Altered — CN ≠ 2 (%)")
    ax1.set_title("Per-Cell CNV Instability / Aneuploidy Burden")
    ax1.grid(True, axis="y", ls=":", alpha=0.45, color="#cbd5e1")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(handles=handles, loc="upper left", frameon=True, facecolor="#ffffff",
               edgecolor="#e2e8f0", ncol=2, fontsize=8.0)

    # Panel B: Paired subclone FGA & Breakpoint comparison (box + jitter on twin axes or stacked -> side-by-side breakpoints)
    bp_data = [
        passing.loc[passing["clone"] == cl, "n_breakpoints"].fillna(0).to_numpy(dtype=float)
        for cl in clones
    ]
    positions = np.arange(1, len(clones) + 1)
    bp = ax2.boxplot(
        bp_data, positions=positions, widths=0.52, patch_artist=True, showfliers=False,
        medianprops=dict(color="#0f172a", linewidth=1.6),
        whiskerprops=dict(color="#64748b", linewidth=1.0),
        capprops=dict(color="#64748b", linewidth=1.0),
    )
    rng = np.random.default_rng(42)
    for idx_c, (patch, arr, cl) in enumerate(zip(bp["boxes"], bp_data, clones)):
        col = clone_colors.get(cl, "#2563eb")
        patch.set_facecolor(col)
        patch.set_alpha(0.32)
        patch.set_edgecolor(col)
        patch.set_linewidth(1.2)
        jitter = rng.normal(0, 0.08, size=len(arr))
        ax2.scatter(positions[idx_c] + jitter, arr, s=22, color=col, alpha=0.82,
                    edgecolors="#ffffff", linewidths=0.35, zorder=4)

    ax2.set_xticks(positions)
    ax2.set_xticklabels([
        f"{cl}\n(n={len(arr)})" for cl, arr in zip(clones, bp_data)
    ], fontsize=8.5)
    ax2.set_ylabel("CBS Chromosomal Breakpoints per Cell")
    ax2.set_title("Structural Instability (Breakpoints) by Subclone")
    ax2.grid(True, axis="y", ls=":", alpha=0.45, color="#cbd5e1")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    fig.tight_layout(w_pad=2.3)
    _save_fig(fig, out_png, dpi=dpi, also_pdf=also_pdf)
    return True


def _render_single_cell_profile(task):
    """Worker function rendering a crisp 2-track genome-wide single-cell profile."""
    cell = task["cell"]
    cna_path = task["cna_path"]
    cn_vec_fallback = task["cn_vec_fallback"]
    chrom_blocks_fallback = task["chrom_blocks_fallback"]
    meta = task["meta"]
    out_png = task["out_png"]
    dpi = task["dpi"]
    clone_color = task["clone_color"]

    ploidy = float(meta.get("ploidy") or 2.0)

    used_cna_file = False
    if cna_path and os.path.isfile(cna_path):
        try:
            df = pd.read_csv(cna_path, sep="\t", usecols=["chrom", "lowratio", "seg.mean.LOWESS", "cn"])
            chrom_raw = df["chrom"].astype(str).str.replace("^chr", "", regex=True)
            df = df.loc[chrom_raw != "24"].reset_index(drop=True)
            if not df.empty:
                chrom_labels = [_chrom_label(c) for c in df["chrom"].tolist()]
                blocks = _compute_chrom_blocks(chrom_labels)
                bin_cn_est = pd.to_numeric(df["lowratio"], errors="coerce").fillna(1.0).to_numpy(dtype=float) * ploidy
                seg_cn_est = pd.to_numeric(df["seg.mean.LOWESS"], errors="coerce").fillna(1.0).to_numpy(dtype=float) * ploidy
                int_cn = np.round(pd.to_numeric(df["cn"], errors="coerce").fillna(2.0).to_numpy(dtype=float)).astype(int)
                used_cna_file = True
        except Exception:
            used_cna_file = False

    if not used_cna_file:
        int_cn = np.asarray(cn_vec_fallback, dtype=int)
        bin_cn_est = int_cn.astype(float)
        seg_cn_est = int_cn.astype(float)
        blocks = chrom_blocks_fallback

    n_bins = len(int_cn)
    x = np.arange(n_bins)

    fig = plt.figure(figsize=(13.2, 4.35))
    gs = gridspec.GridSpec(2, 1, height_ratios=[4.6, 0.72], hspace=0.06)
    ax_top = fig.add_subplot(gs[0])
    ax_bot = fig.add_subplot(gs[1], sharex=ax_top)

    # Determine adaptive y_max cleanly (at least 6, up to 8 for high-ploidy cells)
    p99 = float(np.percentile(seg_cn_est, 99.5)) if n_bins else 4.0
    y_max = max(6.0, min(8.5, math.ceil(p99 + 1.0)))

    # Alternating chromosome shading
    for idx_b, blk in enumerate(blocks):
        if idx_b % 2 == 1:
            ax_top.axvspan(blk["start_idx"], blk["end_idx"], color="#f1f5f9", alpha=0.72, zorder=0)

    # Integer CN horizontal gridlines
    for cn_line in range(0, int(y_max) + 1):
        if cn_line == 2:
            ax_top.axhline(2.0, color="#64748b", ls="--", lw=0.95, alpha=0.85, zorder=1)
        else:
            ax_top.axhline(float(cn_line), color="#cbd5e1", ls=":", lw=0.7, alpha=0.75, zorder=1)

    if used_cna_file:
        # Subsample scatter slightly only if huge bin count (>25k) to keep PNG razor sharp
        step = 1 if n_bins <= 25000 else max(1, n_bins // 20000)
        xs = x[::step]
        ys = bin_cn_est[::step]
        clipped = ys > (y_max - 0.12)
        in_range = ~clipped
        # Color scatter subtly by alternating chromosome
        ax_top.scatter(
            xs[in_range], np.clip(ys[in_range], 0, y_max),
            s=2.0, color="#64748b", alpha=0.36, linewidths=0, rasterized=True, zorder=2,
        )
        if np.any(clipped):
            ax_top.scatter(
                xs[clipped], np.full(int(np.sum(clipped)), y_max - 0.12),
                s=6.5, marker="^", color="#b91c1c", alpha=0.55, linewidths=0, rasterized=True, zorder=3,
            )

    # Draw CBS segment lines chromosome-by-chromosome so segments never bridge chromosomes
    for blk in blocks:
        s_i, e_i = blk["start_idx"], blk["end_idx"]
        ax_top.plot(
            x[s_i:e_i], np.clip(seg_cn_est[s_i:e_i], 0, y_max - 0.05),
            color="#dc2626", lw=1.75, zorder=4,
        )

    ax_top.set_ylim(-0.25, y_max + 0.15)
    ax_top.set_yticks(list(range(0, int(y_max) + 1)))
    ax_top.set_ylabel("Estimated Copy Number", fontsize=9.5)
    ax_top.tick_params(labelbottom=False)
    ax_top.spines["top"].set_visible(False)
    ax_top.spines["right"].set_visible(False)

    # Compact legend in top right
    leg_handles = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#64748b", markersize=4.5, alpha=0.7, label="Bin ratio × ploidy"),
        plt.Line2D([0], [0], color="#dc2626", lw=1.8, label="CBS segment mean"),
        plt.Line2D([0], [0], color="#64748b", ls="--", lw=1.0, label="Diploid (CN=2)"),
    ]
    ax_top.legend(
        handles=leg_handles, loc="upper right", frameon=True,
        facecolor="#ffffff", edgecolor="#e2e8f0", ncol=3, fontsize=7.6,
    )

    # Title banner
    reads_m = float(meta.get("total_reads", 0)) / 1e6
    med_cnt = float(meta.get("median_bin_count", 0))
    mapd_str = f"{meta['mapd']:.3f}" if meta.get("mapd") is not None else "N/A"
    sse_str = f"{meta['ploidy_sse']:.1f}" if meta.get("ploidy_sse") is not None else "N/A"
    line1 = (
        f"{cell}  |  {meta['clone']} ({meta['clone_tag']})  |  "
        f"Ploidy = {ploidy:.2f} (SSE={sse_str})"
    )
    line2 = (
        f"Reads: {reads_m:.2f}M (Med bin: {med_cnt:.0f})  |  MAPD: {mapd_str}  |  "
        f"FGA: {meta['fga_diploid']:.1f}%  |  Breakpoints: {meta['n_breakpoints']}"
    )
    ax_top.set_title(f"{line1}\n{line2}", loc="left", fontsize=9.8, fontweight="bold", pad=7, color="#0f172a")

    # Bottom track: discrete Integer CN strip
    cn_strip = np.clip(int_cn, 0, 6)[None, :]
    ax_bot.imshow(cn_strip, aspect="auto", interpolation="nearest", cmap=CN_CMAP, norm=CN_NORM,
                  extent=[-0.5, n_bins - 0.5, 0, 1])
    for blk in blocks[1:]:
        ax_bot.axvline(blk["start_idx"] - 0.5, color="#334155", lw=0.6, alpha=0.65)
    ax_bot.set_xlim(-0.5, n_bins - 0.5)
    ax_bot.set_yticks([0.5])
    ax_bot.set_yticklabels(["Int CN"], fontsize=8.0, fontweight="bold", color=clone_color)
    ax_bot.set_xticks([blk["mid"] for blk in blocks])
    ax_bot.set_xticklabels([blk["short"] for blk in blocks], fontsize=8.0)
    ax_bot.set_xlabel("Chromosome", fontsize=9.5, labelpad=3)
    for sp in ax_bot.spines.values():
        sp.set_edgecolor("#94a3b8")
        sp.set_linewidth(0.7)

    _save_fig(fig, out_png, dpi=dpi, also_pdf=False)
    return cell


# ---------------------------------------------------------------------------
# Main Single-Cell Pipeline
# ---------------------------------------------------------------------------

def run_single_cell_report_pipeline(
    cna_matrix_path,
    cna_files=None,
    stats_files=None,
    ploidy_files=None,
    fastp_files=None,
    phenotype_path="",
    out_tables_dir="res/report/tables",
    out_figures_dir="res/report/figures",
    species="human",
    genome_build="hg38",
    ploidy_setting="auto",
    bin_size=220000,
    bam_input=False,
    min_reads=700000,
    min_median_count=35,
    profile_cells=12,
    n_clusters=0,
    dpi=200,
    plot_format="png",
    threads=4,
    workdir=".",
):
    os.makedirs(out_tables_dir, exist_ok=True)
    os.makedirs(out_figures_dir, exist_ok=True)
    also_pdf = str(plot_format).lower() == "pdf"

    # Auto-discover fallback files when running standalone CLI on legacy or modern dirs
    fallback_stats = os.path.join(workdir, "medianCount.txt")
    fallback_ploidy = os.path.join(workdir, "ploidyEstimate.txt")
    if not stats_files:
        cand_stats = sorted(glob.glob(os.path.join(workdir, "counts", "*.stats.txt")))
        if cand_stats:
            stats_files = cand_stats
    if not ploidy_files:
        cand_ploidy = sorted(glob.glob(os.path.join(workdir, "segment", "*.ploidy.txt")))
        if cand_ploidy:
            ploidy_files = cand_ploidy
    if not cna_files:
        cand_cna = sorted(glob.glob(os.path.join(workdir, "segment", "*.cna.txt")))
        if cand_cna:
            cna_files = cand_cna
    if not fastp_files and not bam_input:
        cand_fp = sorted(glob.glob(os.path.join(workdir, "cleaned", "*-fastp.json")))
        if cand_fp:
            fastp_files = cand_fp

    stats_map = load_stats(stats_files=stats_files, fallback_file=fallback_stats)
    ploidy_map = load_ploidy(ploidy_files=ploidy_files, fallback_file=fallback_ploidy)
    fastp_map = load_fastp_qc(fastp_files)

    cna_file_map = {
        _extract_cell_id(p, [".cna.txt"]): p
        for p in (cna_files or []) if p and os.path.isfile(p)
    }

    # 1. Load cnaMatrix.txt
    if not os.path.isfile(cna_matrix_path):
        raise FileNotFoundError(f"cnaMatrix file not found: {cna_matrix_path}")
    mat_df = pd.read_csv(cna_matrix_path, sep="\t", dtype=str)
    if len(mat_df.columns) < 2:
        raise ValueError(f"Invalid cnaMatrix format (expected >=2 columns): {cna_matrix_path}")

    chrom_labels = [_chrom_label(c) for c in mat_df.iloc[:, 0].tolist()]
    bin_positions = pd.to_numeric(mat_df.iloc[:, 1], errors="coerce").fillna(0).astype(int).to_numpy()
    passing_cells = [str(c) for c in mat_df.columns[2:]]
    n_bins = len(mat_df)
    n_passing = len(passing_cells)

    if n_passing > 0 and n_bins > 0:
        cn_matrix = mat_df.iloc[:, 2:].apply(pd.to_numeric, errors="coerce").fillna(2).round().astype(int).to_numpy().T
    else:
        cn_matrix = np.zeros((0, n_bins), dtype=int)

    chrom_blocks = _compute_chrom_blocks(chrom_labels)

    # Collect universe of all cells (passing + failed from stats/ploidy/cna files)
    all_cell_set = set(passing_cells) | set(stats_map.keys()) | set(ploidy_map.keys()) | set(cna_file_map.keys())
    all_cells = sorted(all_cell_set)

    # Load optional cell metadata
    meta_map, meta_cols, group_col = load_metadata(phenotype_path, all_cells)

    # 2. Compute per-cell .cna.txt noise & CBS breakpoint metrics in parallel
    cna_metrics = {}
    cna_tasks = [(c, cna_file_map[c]) for c in all_cells if c in cna_file_map]
    if cna_tasks:
        workers = max(1, min(int(threads), len(cna_tasks)))
        if workers > 1 and len(cna_tasks) >= 8:
            with ProcessPoolExecutor(max_workers=workers) as ex:
                for cid, res in ex.map(compute_cna_file_metrics, cna_tasks):
                    if res is not None:
                        cna_metrics[cid] = res
        else:
            for t in cna_tasks:
                cid, res = compute_cna_file_metrics(t)
                if res is not None:
                    cna_metrics[cid] = res

    # 3. Clustering, Subclone Calling, and Clonal Tree on Passing Cells
    clone_assignments = {}
    Z_opt = None
    leaf_order = list(range(n_passing))
    silhouette_val = None
    tree_children = None
    tree_root = 0
    tree_node_names = {}
    tree_method = "N/A"
    newick_str = ""

    if n_passing == 1:
        clone_assignments[passing_cells[0]] = "C1"
    elif n_passing >= 2:
        M_clip = np.clip(cn_matrix.astype(float), 0.0, 8.0)
        d_l1_cond = pdist(M_clip, metric="cityblock") / max(n_bins, 1)
        d_l1_sq = squareform(d_l1_cond)
        max_dist = float(d_l1_cond.max()) if len(d_l1_cond) else 0.0

        if max_dist <= 1e-8:
            # All passing cells have identical integer CN profiles
            for c in passing_cells:
                clone_assignments[c] = "C1"
            Z_opt = linkage(M_clip, method="ward")
            leaf_order = list(range(n_passing))
        else:
            Z_raw = linkage(M_clip, method="ward")
            if n_passing <= 300:
                try:
                    Z_opt = optimal_leaf_ordering(Z_raw, d_l1_cond)
                except Exception:
                    Z_opt = Z_raw
            else:
                Z_opt = Z_raw
            leaf_order = dendrogram(Z_opt, no_plot=True)["leaves"]

            # Choose optimal cluster count K
            if n_clusters and int(n_clusters) >= 1:
                best_k = min(int(n_clusters), n_passing)
                raw_labels = fcluster(Z_opt, best_k, criterion="maxclust")
                if best_k >= 2 and best_k < n_passing:
                    silhouette_val = round(_compute_silhouette(d_l1_sq, raw_labels), 3)
            elif n_passing < 4:
                best_k = 1
                raw_labels = np.ones(n_passing, dtype=int)
            else:
                max_k = min(8, n_passing - 1)
                best_k = 2
                best_sil = -1.0
                best_lbl = None
                for k in range(2, max_k + 1):
                    lbl = fcluster(Z_opt, k, criterion="maxclust")
                    if len(np.unique(lbl)) < 2:
                        continue
                    s_val = _compute_silhouette(d_l1_sq, lbl)
                    if s_val > best_sil:
                        best_sil = s_val
                        best_k = k
                        best_lbl = lbl
                # Avoid splitting a completely homogeneous diploid population
                fga_all = (cn_matrix != 2).mean(axis=1) * 100.0
                if best_lbl is None or (best_sil < 0.15 and float(np.median(fga_all)) < 5.0):
                    raw_labels = np.ones(n_passing, dtype=int)
                    silhouette_val = None
                else:
                    raw_labels = best_lbl
                    silhouette_val = round(best_sil, 3)

            # Relabel clusters C1..CK ordered by increasing median FGA (then median ploidy)
            cluster_order_keys = []
            for raw_id in np.unique(raw_labels):
                idxs = np.where(raw_labels == raw_id)[0]
                med_fga = float(np.median((cn_matrix[idxs] != 2).mean(axis=1) * 100.0))
                med_pl = float(np.median([
                    ploidy_map.get(passing_cells[i], {}).get("ploidy", float(np.median(cn_matrix[i])))
                    for i in idxs
                ]))
                cluster_order_keys.append((med_fga, med_pl, raw_id))
            cluster_order_keys.sort()
            remap = {raw_id: f"C{rank + 1}" for rank, (_, _, raw_id) in enumerate(cluster_order_keys)}
            for i, c in enumerate(passing_cells):
                clone_assignments[c] = remap[raw_labels[i]]

        # Build Diploid-Rooted Clonal Tree
        diploid_vec = np.full((1, n_bins), 2.0)
        M_with_root = np.vstack([diploid_vec, M_clip])
        tree_names = ["Diploid_Root"] + passing_cells
        d_root_cond = pdist(M_with_root, metric="cityblock") / max(n_bins, 1)
        if n_passing <= 250:
            d_root_sq = squareform(d_root_cond)
            adj, tree_root, tree_node_names = _neighbor_joining(d_root_sq, tree_names)
            tree_children = _tree_to_directed(adj, tree_root)
            tree_method = "Neighbor-Joining"
        else:
            Z_tree = linkage(d_root_cond, method="average")
            adj, tree_root, tree_node_names = _linkage_to_tree(Z_tree, tree_names)
            tree_children = _tree_to_directed(adj, tree_root)
            tree_method = "UPGMA"

        newick_str = _to_newick(tree_children, tree_root, tree_node_names)
        with open(os.path.join(out_tables_dir, "sc_clonal_tree.nwk"), "w") as f:
            f.write(newick_str + "\n")

    # Assign clone colors & metadata colors
    unique_clones = sorted(set(clone_assignments.values()), key=lambda s: int(s[1:]) if s[1:].isdigit() else 99)
    clone_colors = {cl: CLONE_PALETTE[i % len(CLONE_PALETTE)] for i, cl in enumerate(unique_clones)}
    unique_meta = sorted({
        meta_map.get(c, {}).get(group_col, "") or "Unassigned"
        for c in all_cells
    }) if group_col else []
    meta_colors = {m: META_PALETTE[i % len(META_PALETTE)] for i, m in enumerate(unique_meta)}

    # 4. Build Per-Cell Summary Table
    passing_idx_map = {c: i for i, c in enumerate(passing_cells)}
    cell_rows = []
    for cell in all_cells:
        st = stats_map.get(cell, {})
        pl = ploidy_map.get(cell, {})
        cm = cna_metrics.get(cell, {})
        fp = fastp_map.get(cell, {})
        in_matrix = cell in passing_idx_map

        total_reads = st.get("total_reads")
        med_cnt = st.get("median_bin_count")
        if total_reads is None:
            total_reads = int(min_reads + 1) if in_matrix else 0
        if med_cnt is None:
            med_cnt = float(min_median_count + 1) if in_matrix else 0.0

        # Consistency guarantee: cells present in cnaMatrix.txt passed integration QC
        qc_pass = bool(in_matrix)

        ploidy_val = pl.get("ploidy")
        sse_val = pl.get("ploidy_sse")

        if in_matrix:
            vec = cn_matrix[passing_idx_map[cell]]
            mean_cn = round(float(np.mean(vec)), 3)
            median_cn = int(round(float(np.median(vec))))
            if ploidy_val is None:
                ploidy_val = float(median_cn)
            base_pl = max(1, int(round(ploidy_val)))
            fga_diploid = round(float(np.mean(vec != 2) * 100.0), 2)
            fga_ploidy = round(float(np.mean(vec != base_pl) * 100.0), 2)
            pct_gain = round(float(np.mean(vec > 2) * 100.0), 2)
            pct_loss = round(float(np.mean(vec < 2) * 100.0), 2)
            aneup_score = round(float(np.mean(np.abs(vec - 2))), 3)
            if "n_breakpoints" in cm:
                n_seg = cm["n_segments"]
                n_bp = cm["n_breakpoints"]
            else:
                same_chr = np.array([chrom_labels[i] == chrom_labels[i - 1] for i in range(1, n_bins)])
                changes = int(np.sum((~same_chr) | (vec[1:] != vec[:-1]))) if n_bins > 1 else 0
                n_seg = changes + 1
                n_bp = max(0, n_seg - len(chrom_blocks))
            cl_id = clone_assignments.get(cell, "C1")
        else:
            mean_cn = None
            median_cn = None
            fga_diploid = None
            fga_ploidy = None
            pct_gain = None
            pct_loss = None
            aneup_score = None
            n_seg = cm.get("n_segments")
            n_bp = cm.get("n_breakpoints")
            cl_id = "QC-Fail"

        row = {
            "cell": cell,
            "qc_pass": qc_pass,
            "clone": cl_id,
            "clone_tag": "",
            "total_reads": int(total_reads),
            "median_bin_count": round(float(med_cnt), 2),
            "ploidy": round(float(ploidy_val), 3) if ploidy_val is not None else None,
            "ploidy_sse": sse_val,
            "mapd": cm.get("mapd"),
            "residual_mad": cm.get("residual_mad"),
            "mean_cn": mean_cn,
            "median_cn": median_cn,
            "fga_diploid": fga_diploid,
            "fga_ploidy": fga_ploidy,
            "pct_gain": pct_gain,
            "pct_loss": pct_loss,
            "aneuploidy_score": aneup_score,
            "n_segments": n_seg,
            "n_breakpoints": n_bp,
            "clean_reads": fp.get("clean_reads"),
            "q30_rate": fp.get("q30_rate"),
            "gc_content": fp.get("gc_content"),
            "dup_rate": fp.get("dup_rate"),
            "meta_group": meta_map.get(cell, {}).get(group_col, "") if group_col else "",
        }
        cell_rows.append(row)

    cell_df = pd.DataFrame(cell_rows)

    # 5. Subclone Summary & Consensus Altered Segments
    clone_summary = []
    segment_rows = []
    clone_tag_map = {}

    for cl in unique_clones:
        sub_df = cell_df[(cell_df["qc_pass"]) & (cell_df["clone"] == cl)]
        sub_cells = sub_df["cell"].tolist()
        sub_idxs = [passing_idx_map[c] for c in sub_cells]
        sub_M = cn_matrix[sub_idxs, :]
        cons_cn = np.round(np.median(sub_M, axis=0)).astype(int)

        med_pl = round(float(sub_df["ploidy"].dropna().median()), 2) if sub_df["ploidy"].notna().any() else 2.0
        med_fga = round(float(sub_df["fga_diploid"].median()), 1)
        med_bp = int(round(float(sub_df["n_breakpoints"].dropna().median()))) if sub_df["n_breakpoints"].notna().any() else 0
        med_mapd = round(float(sub_df["mapd"].dropna().median()), 3) if sub_df["mapd"].notna().any() else None
        mean_cn_cl = round(float(sub_df["mean_cn"].mean()), 2)
        tag = _describe_clone_tag(med_pl, med_fga)
        clone_tag_map[cl] = tag

        # Identify chromosome-level signature gains/losses (>=35% of chromosome bins altered in consensus)
        sig_gains, sig_losses = [], []
        for blk in chrom_blocks:
            seg_slice = cons_cn[blk["start_idx"]:blk["end_idx"]]
            if len(seg_slice) == 0:
                continue
            if np.mean(seg_slice > 2) >= 0.35:
                sig_gains.append(f"+{blk['short']}")
            elif np.mean(seg_slice < 2) >= 0.35:
                sig_losses.append(f"-{blk['short']}")

        # Extract contiguous altered consensus segments (>= 3 bins)
        bin_step_est = int(bin_size) if bin_size else 220000
        for blk in chrom_blocks:
            s_i, e_i = blk["start_idx"], blk["end_idx"]
            run_start = s_i
            cur_cn = int(cons_cn[s_i])
            for pos_i in range(s_i + 1, e_i + 1):
                val = int(cons_cn[pos_i]) if pos_i < e_i else -999
                if val != cur_cn:
                    n_seg_bins = pos_i - run_start
                    if cur_cn != 2 and n_seg_bins >= 3:
                        seg_start_bp = int(bin_positions[run_start])
                        seg_end_bp = int(bin_positions[pos_i - 1]) + bin_step_est
                        size_mb = round(max(seg_end_bp - seg_start_bp, bin_step_est) / 1e6, 2)
                        if cur_cn == 0:
                            alt_type = "HomDel"
                        elif cur_cn < 2:
                            alt_type = "Loss"
                        elif cur_cn >= 5:
                            alt_type = "Amp"
                        else:
                            alt_type = "Gain"
                        if cur_cn > 2:
                            pct_cells = float(np.mean((sub_M[:, run_start:pos_i] > 2).mean(axis=1) >= 0.5) * 100.0)
                        else:
                            pct_cells = float(np.mean((sub_M[:, run_start:pos_i] < 2).mean(axis=1) >= 0.5) * 100.0)
                        segment_rows.append({
                            "clone": cl,
                            "clone_tag": tag,
                            "chrom": blk["label"],
                            "start": seg_start_bp,
                            "end": seg_end_bp,
                            "size_mb": size_mb,
                            "n_bins": n_seg_bins,
                            "consensus_cn": cur_cn,
                            "alteration": alt_type,
                            "pct_cells": round(pct_cells, 1),
                        })
                    run_start = pos_i
                    cur_cn = val

        # Optional metadata breakdown within clone
        meta_breakdown = ""
        if group_col:
            vc = sub_df["meta_group"].replace("", "Unassigned").value_counts()
            meta_breakdown = ", ".join(f"{k}: {v}" for k, v in vc.items())

        clone_summary.append({
            "clone": cl,
            "clone_tag": tag,
            "color": clone_colors[cl],
            "n_cells": int(len(sub_df)),
            "pct_passing": round(len(sub_df) / max(n_passing, 1) * 100.0, 1),
            "median_ploidy": med_pl,
            "mean_cn": mean_cn_cl,
            "median_fga": med_fga,
            "median_breakpoints": med_bp,
            "median_mapd": med_mapd,
            "top_gains": " ".join(sig_gains[:8]) if sig_gains else "None",
            "top_losses": " ".join(sig_losses[:8]) if sig_losses else "None",
            "meta_breakdown": meta_breakdown,
        })

    cell_df["clone_tag"] = cell_df["clone"].map(lambda c: clone_tag_map.get(c, "Failed QC"))

    # Write structured TSV tables
    cell_summary_tsv = os.path.join(out_tables_dir, "sc_cell_summary.tsv")
    clone_summary_tsv = os.path.join(out_tables_dir, "sc_clone_summary.tsv")
    segments_summary_tsv = os.path.join(out_tables_dir, "sc_segments_summary.tsv")

    cell_df.to_csv(cell_summary_tsv, sep="\t", index=False)
    pd.DataFrame(clone_summary).to_csv(clone_summary_tsv, sep="\t", index=False)
    seg_cols = ["clone", "clone_tag", "chrom", "start", "end", "size_mb", "n_bins", "consensus_cn", "alteration", "pct_cells"]
    pd.DataFrame(segment_rows, columns=seg_cols).to_csv(segments_summary_tsv, sep="\t", index=False)

    # 6. Generate Summary Figures
    manifest = {
        "summary": {},
        "profiles": [],
        "extra_files": {},
    }
    if newick_str:
        manifest["extra_files"]["tree_newick"] = os.path.relpath(
            os.path.join(out_tables_dir, "sc_clonal_tree.nwk"), out_figures_dir
        )

    # Fig 1: Cell QC
    qc_png = os.path.join(out_figures_dir, "sc_cell_qc.png")
    plot_cell_qc(cell_df, min_reads, min_median_count, clone_colors, qc_png, dpi=dpi, also_pdf=also_pdf)
    manifest["summary"]["cell_qc"] = "sc_cell_qc.png"

    # Optional Fig 1b: Fastp Read QC
    if fastp_map:
        rqc_png = os.path.join(out_figures_dir, "sc_read_qc.png")
        if plot_read_qc_sc(cell_df, rqc_png, dpi=dpi, also_pdf=also_pdf):
            manifest["summary"]["read_qc"] = "sc_read_qc.png"

    # Fig 2: Ploidy Diagnostics
    pl_png = os.path.join(out_figures_dir, "sc_ploidy_noise.png")
    if plot_ploidy_diagnostics(cell_df, clone_colors, pl_png, dpi=dpi, also_pdf=also_pdf):
        manifest["summary"]["ploidy_noise"] = "sc_ploidy_noise.png"

    # Fig 3: Genome-Wide Clustered Integer-CN Heatmap (also always export vector PDF)
    if n_passing >= 1 and n_bins >= 1:
        hm_png = os.path.join(out_figures_dir, "sc_heatmap.png")
        if plot_clustered_heatmap(
            cn_matrix, passing_cells, cell_df, chrom_blocks,
            Z_opt, leaf_order, clone_colors, group_col, meta_colors,
            hm_png, dpi=dpi, also_pdf=True,
        ):
            manifest["summary"]["heatmap"] = "sc_heatmap.png"

        # Fig 4: Cohort Alteration Frequency + Subclone Consensus Profiles
        cons_png = os.path.join(out_figures_dir, "sc_clone_consensus.png")
        if plot_clone_consensus(
            cn_matrix, passing_cells, cell_df, clone_summary, chrom_blocks,
            clone_colors, cons_png, dpi=dpi, also_pdf=also_pdf,
        ):
            manifest["summary"]["clone_consensus"] = "sc_clone_consensus.png"

        # Fig 5: Clonal Tree + 2D PCA (also always export vector PDF)
        if n_passing >= 2 and tree_children is not None:
            tree_png = os.path.join(out_figures_dir, "sc_tree.png")
            if plot_clonal_tree_and_pca(
                cn_matrix, passing_cells, cell_df,
                tree_children, tree_root, tree_node_names, tree_method,
                clone_colors, tree_png, dpi=dpi, also_pdf=True,
            ):
                manifest["summary"]["tree_pca"] = "sc_tree.png"

        # Fig 6: CNV Instability Score & Breakpoints
        score_png = os.path.join(out_figures_dir, "sc_cnv_score.png")
        if plot_cnv_instability(cell_df, clone_colors, score_png, dpi=dpi, also_pdf=also_pdf):
            manifest["summary"]["cnv_score"] = "sc_cnv_score.png"

    # 7. Select & Render Representative Single-Cell Genomic Profiles (Stratified across Subclones)
    selected_cells = []
    if n_passing > 0 and int(profile_cells) > 0:
        target_n = min(int(profile_cells), n_passing)
        if n_passing <= target_n:
            selected_cells = list(passing_cells)
        else:
            # First pick the medoid cell of every subclone (closest to clone median profile)
            chosen_set = set()
            per_clone_pool = {}
            for cl in unique_clones:
                sub_cells = cell_df.loc[(cell_df["qc_pass"]) & (cell_df["clone"] == cl), "cell"].tolist()
                sub_idxs = [passing_idx_map[c] for c in sub_cells]
                sub_M = cn_matrix[sub_idxs, :]
                med_vec = np.median(sub_M, axis=0)
                dists = np.mean(np.abs(sub_M - med_vec[None, :]), axis=1)
                order_by_medoid = [sub_cells[i] for i in np.argsort(dists)]
                # Also rank by FGA extremes (highest and lowest FGA inside clone)
                sub_sorted_fga = cell_df.loc[
                    (cell_df["qc_pass"]) & (cell_df["clone"] == cl)
                ].sort_values("fga_diploid", ascending=False)["cell"].tolist()
                per_clone_pool[cl] = (order_by_medoid, sub_sorted_fga)
                if order_by_medoid and len(selected_cells) < target_n:
                    c0 = order_by_medoid[0]
                    selected_cells.append(c0)
                    chosen_set.add(c0)

            # Fill remaining slots round-robin across subclones (alternating high-FGA & medoid-near)
            round_idx = 0
            while len(selected_cells) < target_n:
                added = False
                for cl in unique_clones:
                    if len(selected_cells) >= target_n:
                        break
                    med_list, fga_list = per_clone_pool[cl]
                    cand_list = fga_list if round_idx % 2 == 0 else med_list
                    for cand in cand_list:
                        if cand not in chosen_set:
                            selected_cells.append(cand)
                            chosen_set.add(cand)
                            added = True
                            break
                if not added:
                    break
                round_idx += 1

        # Sort selected cells by clone then descending FGA for tidy gallery display
        cell_lookup = cell_df.set_index("cell").to_dict(orient="index")
        selected_cells.sort(key=lambda c: (cell_lookup[c]["clone"], -(cell_lookup[c]["fga_diploid"] or 0.0)))

        prof_dir = os.path.join(out_figures_dir, "sc_profiles")
        os.makedirs(prof_dir, exist_ok=True)
        tasks = []
        for c in selected_cells:
            meta = cell_lookup[c]
            out_png = os.path.join(prof_dir, f"{c}_profile.png")
            tasks.append({
                "cell": c,
                "cna_path": cna_file_map.get(c, ""),
                "cn_vec_fallback": cn_matrix[passing_idx_map[c]] if c in passing_idx_map else np.array([]),
                "chrom_blocks_fallback": chrom_blocks,
                "meta": meta,
                "out_png": out_png,
                "dpi": dpi,
                "clone_color": clone_colors.get(meta["clone"], "#2563eb"),
            })

        workers = max(1, min(int(threads), len(tasks)))
        if workers > 1 and len(tasks) >= 4:
            with ProcessPoolExecutor(max_workers=workers) as ex:
                list(ex.map(_render_single_cell_profile, tasks))
        else:
            for t in tasks:
                _render_single_cell_profile(t)

        for c in selected_cells:
            meta = cell_lookup[c]
            manifest["profiles"].append({
                "cell": c,
                "clone": meta["clone"],
                "clone_tag": meta["clone_tag"],
                "color": clone_colors.get(meta["clone"], "#2563eb"),
                "ploidy": meta["ploidy"],
                "ploidy_sse": meta["ploidy_sse"],
                "total_reads": meta["total_reads"],
                "median_bin_count": meta["median_bin_count"],
                "mapd": meta["mapd"],
                "fga_diploid": meta["fga_diploid"],
                "n_breakpoints": meta["n_breakpoints"],
                "meta_group": meta["meta_group"],
                "image": f"sc_profiles/{c}_profile.png",
            })

    # 8. Write Metrics JSON & Figures Manifest JSON
    passing_df = cell_df[cell_df["qc_pass"]]
    n_total = len(cell_df)
    n_failed = int((~cell_df["qc_pass"]).sum())

    kpi = {
        "n_cells_total": n_total,
        "n_cells_passing": int(len(passing_df)),
        "n_cells_failed": n_failed,
        "pass_rate_pct": round(len(passing_df) / max(n_total, 1) * 100.0, 1),
        "n_bins": int(n_bins),
        "n_chroms": int(len(chrom_blocks)),
        "n_clones": int(len(clone_summary)),
        "silhouette_score": silhouette_val,
        "median_reads_m": round(float(passing_df["total_reads"].median()) / 1e6, 2) if not passing_df.empty else 0.0,
        "median_bin_count": round(float(passing_df["median_bin_count"].median()), 1) if not passing_df.empty else 0.0,
        "median_ploidy": round(float(passing_df["ploidy"].dropna().median()), 2) if passing_df["ploidy"].notna().any() else None,
        "ploidy_range": (
            f"{passing_df['ploidy'].min():.2f} – {passing_df['ploidy'].max():.2f}"
            if passing_df["ploidy"].notna().any() else "N/A"
        ),
        "median_fga": round(float(passing_df["fga_diploid"].median()), 1) if not passing_df.empty else 0.0,
        "median_mapd": round(float(passing_df["mapd"].dropna().median()), 3) if passing_df["mapd"].notna().any() else None,
        "median_breakpoints": int(round(float(passing_df["n_breakpoints"].dropna().median()))) if passing_df["n_breakpoints"].notna().any() else 0,
        "n_profiles_rendered": int(len(manifest["profiles"])),
        "n_consensus_segments": int(len(segment_rows)),
    }

    provenance = write_provenance_json(os.path.join(out_tables_dir, "software_versions.json"))

    multiqc_path = os.path.join(workdir, "cleaned", "multiqc-report.html")
    run_info = {
        "version": provenance["cnvpipe_version"],
        "mode": "Single-Cell DNA-seq",
        "species": species,
        "genome_build": genome_build,
        "ploidy_setting": str(ploidy_setting),
        "bin_size_kb": round(float(bin_size) / 1000.0, 1) if bin_size else None,
        "bam_input": bool(bam_input),
        "min_reads": int(min_reads),
        "min_median_count": float(min_median_count),
        "tree_method": tree_method,
        "has_fastp": bool(fastp_map),
        "has_multiqc": os.path.isfile(multiqc_path),
        "multiqc_rel": "../../cleaned/multiqc-report.html" if os.path.isfile(multiqc_path) else "",
        "group_col": group_col,
        "meta_cols": meta_cols,
        "generated_at": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
        "provenance": provenance,
    }

    metrics_payload = {
        "run_info": run_info,
        "kpi": kpi,
        "clones": clone_summary,
        "clone_colors": clone_colors,
        "chrom_blocks": chrom_blocks,
    }

    metrics_json = os.path.join(out_tables_dir, "sc_metrics.json")
    manifest_json = os.path.join(out_figures_dir, "sc_figures_manifest.json")
    with open(metrics_json, "w") as f:
        json.dump(metrics_payload, f, indent=2)
    with open(manifest_json, "w") as f:
        json.dump(manifest, f, indent=2)

    print(
        f"[CNVPipe SC] Completed: {kpi['n_cells_passing']}/{n_total} passing cells, "
        f"{kpi['n_clones']} subclones (silhouette={silhouette_val}), "
        f"{len(manifest['summary'])} summary figures + {len(manifest['profiles'])} cell profiles."
    )
    return metrics_json, manifest_json


def _main_cli():
    parser = argparse.ArgumentParser(description="Generate CNVPipe single-cell metrics and publication-ready figures.")
    parser.add_argument("--cna-matrix", required=True, help="Path to cnaMatrix.txt")
    parser.add_argument("--workdir", default=".", help="Analysis working directory (for auto-discovering counts/segment/cleaned)")
    parser.add_argument("--cna-files", nargs="*", default=None, help="Per-cell segment/*.cna.txt files")
    parser.add_argument("--stats-files", nargs="*", default=None, help="Per-cell counts/*.stats.txt files")
    parser.add_argument("--ploidy-files", nargs="*", default=None, help="Per-cell segment/*.ploidy.txt files")
    parser.add_argument("--fastp-files", nargs="*", default=None, help="Optional fastp JSON files")
    parser.add_argument("--phenotype", default="", help="Optional cell metadata/trait TSV file")
    parser.add_argument("--out-tables-dir", default="res/report/tables")
    parser.add_argument("--out-figures-dir", default="res/report/figures")
    parser.add_argument("--species", default="human")
    parser.add_argument("--genome-build", default="hg38")
    parser.add_argument("--ploidy-setting", default="auto")
    parser.add_argument("--bin-size", type=int, default=220000)
    parser.add_argument("--bam-input", action="store_true")
    parser.add_argument("--min-reads", type=float, default=700000)
    parser.add_argument("--min-median-count", type=float, default=35)
    parser.add_argument("--profile-cells", type=int, default=12)
    parser.add_argument("--clusters", type=int, default=0)
    parser.add_argument("--dpi", type=int, default=200)
    parser.add_argument("--plot-format", default="png", choices=["png", "pdf"])
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()

    run_single_cell_report_pipeline(
        cna_matrix_path=args.cna_matrix,
        cna_files=args.cna_files,
        stats_files=args.stats_files,
        ploidy_files=args.ploidy_files,
        fastp_files=args.fastp_files,
        phenotype_path=args.phenotype,
        out_tables_dir=args.out_tables_dir,
        out_figures_dir=args.out_figures_dir,
        species=args.species,
        genome_build=args.genome_build,
        ploidy_setting=args.ploidy_setting,
        bin_size=args.bin_size,
        bam_input=args.bam_input,
        min_reads=args.min_reads,
        min_median_count=args.min_median_count,
        profile_cells=args.profile_cells,
        n_clusters=args.clusters,
        dpi=args.dpi,
        plot_format=args.plot_format,
        threads=args.threads,
        workdir=args.workdir,
    )


if __name__ == "__main__":
    if "snakemake" in globals():
        sm = globals()["snakemake"]
        out_tables_dir = os.path.dirname(os.path.abspath(sm.output.metrics))
        out_figures_dir = os.path.dirname(os.path.abspath(sm.output.manifest))
        run_single_cell_report_pipeline(
            cna_matrix_path=sm.input.cna_matrix,
            cna_files=list(sm.input.cna_files),
            stats_files=list(sm.input.stats),
            ploidy_files=list(sm.input.ploidy),
            fastp_files=list(sm.input.fastp_jsons),
            phenotype_path=str(sm.params.phenotype),
            out_tables_dir=out_tables_dir,
            out_figures_dir=out_figures_dir,
            species=str(sm.params.species),
            genome_build=str(sm.params.genome_build),
            ploidy_setting=str(sm.params.ploidy_setting),
            bin_size=int(sm.params.bin_size),
            bam_input=bool(sm.params.bam_input),
            min_reads=float(sm.params.min_reads),
            min_median_count=float(sm.params.min_median_count),
            profile_cells=int(sm.params.profile_cells),
            n_clusters=int(sm.params.n_clusters),
            dpi=int(sm.params.dpi),
            plot_format=str(sm.params.plot_format),
            threads=int(sm.threads),
            workdir=".",
        )
    else:
        _main_cli()
