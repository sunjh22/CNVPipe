#!/usr/bin/env python3
"""Generate publication-ready static summary figures, genome-wide landscapes,
per-sample karyograms, phenotype comparisons, recurrent CNV matrices, and native
3-track regional evidence plots (Read Depth + SNP BAF + Gene/ClinGen track)
for the CNVPipe bulk WGS report."""

import argparse
from bisect import bisect_left, bisect_right
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import math
import os
import re
import tempfile

# Ensure matplotlib has a writable config/cache directory on read-only HPC homes
if "MPLCONFIGDIR" not in os.environ:
    os.environ["MPLCONFIGDIR"] = tempfile.mkdtemp(prefix="cnvpipe_mpl_")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec
import numpy as np
import pandas as pd

try:
    import pysam
except ImportError:
    pysam = None


# Cohesive scientific palette (colorblind-friendly)
COLORS = {
    "DEL": "#2563EB",
    "DEL_LIGHT": "#93C5FD",
    "DUP": "#DC2626",
    "DUP_LIGHT": "#FCA5A5",
    "CTRL": "#64748B",
    "INK": "#0F172A",
    "MUTED": "#64748B",
    "GRID": "#E2E8F0",
    "BG_ALT": "#F8FAFC",
    "CALLERS": {
        "smoove": "#0EA5E9",
        "delly": "#6366F1",
        "cnvkit": "#10B981",
        "cnvpytor": "#F59E0B",
        "mops": "#EC4899",
    },
    "PATHO": {
        "Pathogenic": "#B91C1C",
        "Likely pathogenic": "#EA580C",
        "Uncertain significance": "#D97706",
        "Likely benign": "#0D9488",
        "Benign": "#64748B",
        "N/A": "#94A3B8",
    },
}

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "axes.edgecolor": "#CBD5E1",
    "axes.linewidth": 0.8,
    "xtick.color": "#334155",
    "ytick.color": "#334155",
    "text.color": "#0F172A",
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
})


def _style_ax(ax, grid_axis="y"):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if grid_axis:
        ax.grid(axis=grid_axis, linestyle="--", alpha=0.45, color="#CBD5E1", linewidth=0.7)
        ax.set_axisbelow(True)


def _save_fig(fig, out_png, dpi=200, also_pdf=False):
    os.makedirs(os.path.dirname(out_png), exist_ok=True)
    fig.savefig(out_png, dpi=dpi, bbox_inches="tight", pad_inches=0.18)
    if also_pdf:
        pdf_path = os.path.splitext(out_png)[0] + ".pdf"
        fig.savefig(pdf_path, bbox_inches="tight", pad_inches=0.18)
    plt.close(fig)


def _fmt_bp(bp):
    bp = int(bp)
    if bp >= 1_000_000:
        return f"{bp / 1e6:.2f} Mb"
    if bp >= 1_000:
        return f"{bp / 1e3:.1f} kb"
    return f"{bp} bp"


def _fmt_coord_mb(pos, _tick=None):
    return f"{pos / 1e6:.2f}"


# =============================================================================
# Fast Genomic Data Accessors (BAM Depth, VCF BAF, RefSeq/ClinGen Genes)
# =============================================================================

class BamDepthReader:
    """Caches open pysam BAM handles for fast binned coverage extraction."""

    def __init__(self, workdir):
        self.workdir = workdir
        self._handles = {}

    def _get_handle(self, sample):
        if sample in self._handles:
            return self._handles[sample]
        if pysam is None or not sample:
            self._handles[sample] = None
            return None
        bam_path = os.path.join(self.workdir, "mapped", f"{sample}.bam")
        bai_path = bam_path + ".bai"
        if not (os.path.isfile(bam_path) and os.path.isfile(bai_path)):
            self._handles[sample] = None
            return None
        try:
            fh = pysam.AlignmentFile(bam_path, "rb")
            self._handles[sample] = fh
            return fh
        except Exception:
            self._handles[sample] = None
            return None

    def close(self):
        for fh in self._handles.values():
            if fh is not None:
                try:
                    fh.close()
                except Exception:
                    pass
        self._handles.clear()

    def binned_normalized_cn(self, sample, chrom, cnv_start, cnv_end, win_start, win_end, n_bins=150):
        """Return (bin_centers, est_cn, raw_depth_median_flank) or (None, None, None)."""
        fh = self._get_handle(sample)
        if fh is None:
            return None, None, None
        if chrom not in fh.references:
            return None, None, None

        win_len = max(1, win_end - win_start)
        edges = np.linspace(win_start, win_end, n_bins + 1, dtype=np.int64)
        centers = (edges[:-1] + edges[1:]) / 2.0
        widths = np.maximum(1, edges[1:] - edges[:-1]).astype(float)

        counts = np.zeros(n_bins, dtype=np.float64)
        if win_len <= 1_500_000:
            # Single fast pass over reads in window
            for read in fh.fetch(chrom, int(win_start), int(win_end)):
                if read.flag & 0xF04:  # unmapped, secondary, qcfail, duplicate, supplementary
                    continue
                pos = read.reference_start
                if win_start <= pos < win_end:
                    idx = int((pos - win_start) * n_bins // win_len)
                    if 0 <= idx < n_bins:
                        counts[idx] += 1.0
            density = counts / widths
        else:
            # Large multi-Mb window: sample fixed 3 kb sub-windows at each bin center for <0.2s speed
            sub_half = 1500
            for i in range(n_bins):
                s = max(0, int(centers[i]) - sub_half)
                e = int(centers[i]) + sub_half
                counts[i] = fh.count(chrom, s, e, read_callback="nofilter")
            density = counts / (2.0 * sub_half)

        flank_mask = (centers < cnv_start) | (centers > cnv_end)
        flank_vals = density[flank_mask]
        pos_flank = flank_vals[flank_vals > 0]
        if len(pos_flank) >= 5:
            baseline = float(np.median(pos_flank))
        else:
            pos_all = density[density > 0]
            baseline = float(np.median(pos_all)) if len(pos_all) else 0.0

        if baseline <= 0:
            return centers, np.zeros(n_bins), 0.0

        est_cn = 2.0 * (density / baseline)
        return centers, est_cn, baseline


class VcfBafReader:
    """Fast SNP BAF extractor supporting both tabix-indexed .vcf.gz and sorted uncompressed .vcf
    via byte-offset binary search (<5 ms per window even on 15 GB FreeBayes VCFs)."""

    def __init__(self, workdir, gatk_snp=False, bin_size=1200):
        self.workdir = workdir
        self.gatk_snp = gatk_snp
        self.bin_size = bin_size
        self._meta = {}  # sample -> dict(path, mode, contig_rank, data_offset, file_size)

    def _locate_vcf(self, sample):
        if sample in self._meta:
            return self._meta[sample]

        candidates = []
        if self.gatk_snp and self.bin_size < 4000:
            candidates.append(os.path.join(self.workdir, "snps", "gatk", f"{sample}.vqsr.vcf.gz"))
            candidates.append(os.path.join(self.workdir, "snps", "freebayes", f"{sample}.snp.vcf"))
        else:
            candidates.append(os.path.join(self.workdir, "snps", "freebayes", f"{sample}.snp.vcf"))
            candidates.append(os.path.join(self.workdir, "snps", "gatk", f"{sample}.vqsr.vcf.gz"))

        for path in candidates:
            if not os.path.isfile(path):
                continue
            if path.endswith(".gz") and os.path.isfile(path + ".tbi") and pysam is not None:
                info = {"path": path, "mode": "tabix"}
                self._meta[sample] = info
                return info
            if not path.endswith(".gz"):
                contig_rank = {}
                data_offset = 0
                with open(path, "rb") as f:
                    while True:
                        pos_before = f.tell()
                        line = f.readline()
                        if not line:
                            data_offset = pos_before
                            break
                        if line.startswith(b"##contig=<ID="):
                            m = re.search(rb"ID=([^,>]+)", line)
                            if m:
                                cid = m.group(1).decode("ascii", errors="ignore")
                                if cid not in contig_rank:
                                    contig_rank[cid] = len(contig_rank)
                        elif line.startswith(b"#CHROM"):
                            data_offset = f.tell()
                            break
                        elif not line.startswith(b"#"):
                            data_offset = pos_before
                            break
                info = {
                    "path": path,
                    "mode": "bsearch",
                    "contig_rank": contig_rank,
                    "data_offset": data_offset,
                    "file_size": os.path.getsize(path),
                }
                self._meta[sample] = info
                return info

        self._meta[sample] = None
        return None

    @staticmethod
    def _parse_baf_from_fields(parts, min_dp=5):
        """Parse (pos, baf, is_pass) from split VCF fields."""
        if len(parts) < 10:
            return None
        filt = parts[6]
        is_pass = filt in ("PASS", ".")
        fmt_keys = parts[8].split(":")
        smp_vals = parts[9].split(":")
        fmt_map = dict(zip(fmt_keys, smp_vals))

        ref_cnt = alt_cnt = None
        if "AD" in fmt_map and fmt_map["AD"] not in (".", ""):
            ad_parts = fmt_map["AD"].split(",")
            if len(ad_parts) >= 2 and ad_parts[0].isdigit() and ad_parts[1].isdigit():
                ref_cnt, alt_cnt = int(ad_parts[0]), int(ad_parts[1])
        if ref_cnt is None and "RO" in fmt_map and "AO" in fmt_map:
            ro_s = fmt_map["RO"].split(",")[0]
            ao_s = fmt_map["AO"].split(",")[0]
            if ro_s.isdigit() and ao_s.isdigit():
                ref_cnt, alt_cnt = int(ro_s), int(ao_s)

        if ref_cnt is None:
            return None
        dp = ref_cnt + alt_cnt
        if dp < min_dp:
            return None
        return int(parts[1]), alt_cnt / float(dp), is_pass

    def extract_baf(self, sample, chrom, win_start, win_end, max_points=3500):
        """Return (positions_np, bafs_np) for PASS SNPs (DP>=5) in [win_start, win_end]."""
        meta = self._locate_vcf(sample)
        if meta is None:
            return None, None

        pass_pts = []
        fallback_pts = []

        if meta["mode"] == "tabix":
            try:
                tbx = pysam.TabixFile(meta["path"])
                if chrom in tbx.contigs:
                    for row in tbx.fetch(chrom, max(0, int(win_start)), int(win_end)):
                        parsed = self._parse_baf_from_fields(row.split("\t"))
                        if parsed is not None:
                            p, b, is_pass = parsed
                            if is_pass:
                                pass_pts.append((p, b))
                            elif len(fallback_pts) < max_points:
                                fallback_pts.append((p, b))
                tbx.close()
            except Exception:
                return None, None
        else:
            contig_rank = meta["contig_rank"]
            if chrom not in contig_rank:
                return None, None
            target_rank = contig_rank[chrom]
            data_offset = meta["data_offset"]
            file_size = meta["file_size"]
            if file_size <= data_offset:
                return np.array([]), np.array([])

            with open(meta["path"], "rb") as f:
                lo, hi = data_offset, file_size
                while hi - lo > 65536:
                    mid = (lo + hi) // 2
                    f.seek(mid)
                    f.readline()  # align to next full line
                    line = f.readline()
                    if not line:
                        hi = mid
                        continue
                    tab1 = line.find(b"\t")
                    if tab1 == -1:
                        hi = mid
                        continue
                    tab2 = line.find(b"\t", tab1 + 1)
                    if tab2 == -1:
                        hi = mid
                        continue
                    c = line[:tab1].decode("ascii", errors="ignore")
                    try:
                        p = int(line[tab1 + 1:tab2])
                    except ValueError:
                        hi = mid
                        continue
                    c_rank = contig_rank.get(c, 10**9)
                    if (c_rank, p) < (target_rank, win_start):
                        lo = mid
                    else:
                        hi = mid

                f.seek(lo)
                if lo > data_offset:
                    f.readline()  # discard partial line
                chrom_bytes = chrom.encode("ascii")
                while True:
                    line = f.readline()
                    if not line:
                        break
                    tab1 = line.find(b"\t")
                    if tab1 == -1:
                        continue
                    c_b = line[:tab1]
                    if c_b != chrom_bytes:
                        c_s = c_b.decode("ascii", errors="ignore")
                        if contig_rank.get(c_s, 10**9) > target_rank:
                            break
                        continue
                    tab2 = line.find(b"\t", tab1 + 1)
                    try:
                        p = int(line[tab1 + 1:tab2])
                    except ValueError:
                        continue
                    if p < win_start:
                        continue
                    if p > win_end:
                        break
                    parts = line.decode("ascii", errors="ignore").rstrip("\r\n").split("\t")
                    parsed = self._parse_baf_from_fields(parts)
                    if parsed is not None:
                        pos_v, baf_v, is_pass = parsed
                        if is_pass:
                            pass_pts.append((pos_v, baf_v))
                        elif len(fallback_pts) < max_points:
                            fallback_pts.append((pos_v, baf_v))

        pts = pass_pts if pass_pts else fallback_pts
        if not pts:
            return np.array([]), np.array([])
        if len(pts) > max_points:
            stride = max(1, len(pts) // max_points)
            pts = pts[::stride]
        arr = np.array(pts, dtype=np.float64)
        return arr[:, 0], arr[:, 1]


class GeneAnnotator:
    """Fast per-chromosome protein-coding gene + ClinGen dosage-sensitive gene index."""

    def __init__(self, abs_path, genome_build="hg38", is_human=True):
        self.by_chrom = {}
        self.dosage_genes = set()
        if not is_human or not abs_path:
            return
        res_dir = os.path.join(abs_path, "resources", "ClassifyCNV", genome_build)
        ref_bed = os.path.join(res_dir, "refGenes.parsed.SelectTranscript.bed")
        if os.path.isfile(ref_bed):
            spans = defaultdict(lambda: [10**12, 0])
            with open(ref_bed, "r") as f:
                for line in f:
                    parts = line.strip().split("\t")
                    if len(parts) < 5 or not parts[3].startswith("NM_"):
                        continue
                    chrom, s, e, gene = parts[0], int(parts[1]), int(parts[2]), parts[4]
                    key = (chrom, gene)
                    if s < spans[key][0]:
                        spans[key][0] = s
                    if e > spans[key][1]:
                        spans[key][1] = e
            grouped = defaultdict(list)
            for (chrom, gene), (s, e) in spans.items():
                grouped[chrom].append((s, e, gene))
            for chrom, ivs in grouped.items():
                ivs.sort()
                starts = [iv[0] for iv in ivs]
                ends = [iv[1] for iv in ivs]
                pmax = []
                rmax = 0
                for e in ends:
                    if e > rmax:
                        rmax = e
                    pmax.append(rmax)
                self.by_chrom[chrom] = (starts, ends, [iv[2] for iv in ivs], pmax)

        for fname in ("ClinGen_haploinsufficiency_gene.bed", "ClinGen_triplosensitivity_gene.bed"):
            p = os.path.join(res_dir, fname)
            if os.path.isfile(p):
                with open(p, "r") as f:
                    for line in f:
                        if not line.startswith("chr"):
                            continue
                        parts = line.strip().split()
                        if len(parts) >= 5 and parts[4] == "3":
                            self.dosage_genes.add(parts[3])

    def query(self, chrom, win_start, win_end):
        entry = self.by_chrom.get(chrom)
        if entry is None:
            return []
        starts, ends, names, pmax = entry
        hi = bisect_left(starts, win_end)
        lo = bisect_right(pmax, win_start, 0, hi)
        res = []
        for i in range(lo, hi):
            if ends[i] > win_start:
                res.append((starts[i], ends[i], names[i]))
        return res


# =============================================================================
# Summary & Cohort Figures
# =============================================================================

def plot_read_qc(metrics, out_png, dpi=200, also_pdf=False):
    qc_list = metrics.get("read_qc", [])
    if not qc_list:
        return None

    large_n = len(qc_list) > 25
    if large_n:
        qc_list = sorted(qc_list, key=lambda q: q["reads_after"], reverse=True)

    samples = [q["sample"] for q in qc_list]
    roles = [q.get("role", "sample") for q in qc_list]
    x = np.arange(len(samples))
    bar_colors = [COLORS["CTRL"] if r == "control" else "#0284C7" for r in roles]

    fig_w = 13.0 if large_n else max(11, len(samples) * 1.15 + 4)
    fig, axes = plt.subplots(1, 3, figsize=(fig_w, 4.1))

    # Panel 1: Clean vs Filtered reads (M)
    after_m = [q["reads_after"] / 1e6 for q in qc_list]
    dropped_m = [max(0, q["reads_before"] - q["reads_after"]) / 1e6 for q in qc_list]
    bw = 0.85 if large_n else 0.62
    axes[0].bar(x, after_m, color=bar_colors, width=bw)
    axes[0].bar(x, dropped_m, bottom=after_m, color="#CBD5E1", width=bw)
    axes[0].set_ylim(0, max([a + b for a, b in zip(after_m, dropped_m)] or [1]) * 1.18)
    axes[0].set_title("Sequencing Reads (fastp)")
    axes[0].set_ylabel("Reads (Millions)")
    if large_n:
        axes[0].set_xticks([])
        axes[0].set_xlabel(f"Samples ranked by clean reads (n={len(samples)})")
    else:
        axes[0].set_xticks(x)
        axes[0].set_xticklabels(samples, rotation=35, ha="right", fontsize=8.5)
    h0 = [mpatches.Patch(color="#0284C7", label="Case (passed)"), mpatches.Patch(color="#CBD5E1", label="Filtered")]
    if "control" in roles:
        h0.insert(1, mpatches.Patch(color=COLORS["CTRL"], label="Control"))
    axes[0].legend(handles=h0, frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=7.5, loc="upper right", ncol=len(h0))
    _style_ax(axes[0])

    # Panel 2: Q30 & Q20 base rates
    q30 = [q["q30_rate_pct"] for q in qc_list]
    q20 = [q["q20_rate_pct"] for q in qc_list]
    w = 0.42 if large_n else 0.35
    axes[1].bar(x - w / 2, q20, width=w, color="#93C5FD", label="Q20 (%)")
    axes[1].bar(x + w / 2, q30, width=w, color="#2563EB", label="Q30 (%)")
    axes[1].axhline(80, color="#DC2626", linestyle="--", linewidth=0.9, alpha=0.75, label="80% ref")
    axes[1].set_ylim(0, 118)
    axes[1].set_yticks([0, 20, 40, 60, 80, 100])
    axes[1].set_title("Base Quality (Post-Trim)")
    axes[1].set_ylabel("Bases (%)")
    if large_n:
        axes[1].set_xticks([])
        axes[1].set_xlabel(f"Samples (n={len(samples)})")
    else:
        axes[1].set_xticks(x)
        axes[1].set_xticklabels(samples, rotation=35, ha="right", fontsize=8.5)
    axes[1].legend(frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=7.5, loc="upper center", ncol=3)
    _style_ax(axes[1])

    # Panel 3: GC% and Duplication%
    gc = [q["gc_content_pct"] for q in qc_list]
    dup = [q["duplication_rate_pct"] for q in qc_list]
    axes[2].bar(x - w / 2, gc, width=w, color="#10B981", label="GC (%)")
    axes[2].bar(x + w / 2, dup, width=w, color="#F59E0B", label="Duplication (%)")
    axes[2].set_ylim(0, max(gc + dup + [50]) * 1.24)
    axes[2].set_title("GC Content & Duplication")
    axes[2].set_ylabel("Percentage (%)")
    if large_n:
        axes[2].set_xticks([])
        axes[2].set_xlabel(f"Samples (n={len(samples)})")
    else:
        axes[2].set_xticks(x)
        axes[2].set_xticklabels(samples, rotation=35, ha="right", fontsize=8.5)
    axes[2].legend(frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=7.5, loc="upper center", ncol=2)
    _style_ax(axes[2])

    fig.tight_layout()
    _save_fig(fig, out_png, dpi=dpi, also_pdf=also_pdf)
    return out_png


def plot_filtering_funnel(metrics, out_png, dpi=200, also_pdf=False):
    funnel = metrics.get("filtering_funnel", [])
    if not funnel:
        return None
    is_human = metrics["run_info"]["is_human"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.4), gridspec_kw={"width_ratios": [1.05, 1.15]})

    # Panel 1: Cohort total funnel stages (log-friendly horizontal bar with retention %)
    if is_human:
        stages = [
            ("Merged (All Callers)", sum(r["merged"] for r in funnel), "#94A3B8"),
            ("Duphold Pass (DS > 0)", sum(r["duphold_pass"] for r in funnel), "#38BDF8"),
            ("+ CNVfilteR (BAF True)", sum(r["cnvfilter_pass"] for r in funnel), "#6366F1"),
            ("+ Consensus (Final)", sum(r["final_cnvs"] for r in funnel), "#0F766E"),
            ("High Priority (4-5*)", sum(r["high_priority"] for r in funnel), "#D97706"),
            ("Pathogenic / LP", sum(r["pathogenic_lp"] for r in funnel), "#B91C1C"),
        ]
    else:
        stages = [
            ("Merged (All Callers)", sum(r["merged"] for r in funnel), "#94A3B8"),
            ("Duphold Pass (DS > 0)", sum(r["duphold_pass"] for r in funnel), "#38BDF8"),
            ("+ Consensus (Final)", sum(r["final_cnvs"] for r in funnel), "#0F766E"),
        ]

    labels = [s[0] for s in stages][::-1]
    vals = [s[1] for s in stages][::-1]
    cols = [s[2] for s in stages][::-1]
    total_merged = max(1, stages[0][1])

    y = np.arange(len(labels))
    ax1.barh(y, vals, color=cols, height=0.62, edgecolor="none")
    ax1.set_yticks(y)
    ax1.set_yticklabels(labels, fontsize=9)
    ax1.set_xlabel("Total Cohort CNV Calls")
    ax1.set_title("CNV Filtering & Prioritization Funnel")
    max_v = max(vals) if vals else 1
    ax1.set_xlim(0, max_v * 1.28 + 1)
    for yi, v in zip(y, vals):
        pct = 100.0 * v / total_merged
        ax1.text(v + max_v * 0.015, yi, f"{v:,} ({pct:.1f}%)", va="center", fontsize=8.5, color="#1E293B")
    _style_ax(ax1, grid_axis="x")

    # Panel 2: Per-sample final CNV burden (DEL vs DUP)
    large_n = len(funnel) > 25
    ordered = sorted(funnel, key=lambda r: r["final_del"] + r["final_dup"], reverse=True) if large_n else funnel
    samples = [r["sample"] for r in ordered]
    dels = [r["final_del"] for r in ordered]
    dups = [r["final_dup"] for r in ordered]
    totals = [a + b for a, b in zip(dels, dups)]
    x = np.arange(len(samples))
    bw = 0.88 if large_n else 0.6
    ax2.bar(x, dels, color=COLORS["DEL"], width=bw, label="Deletion (DEL)")
    ax2.bar(x, dups, bottom=dels, color=COLORS["DUP"], width=bw, label="Duplication (DUP)")
    max_t = max(totals) if totals else 1
    if large_n:
        med_t = float(np.median(totals)) if totals else 0.0
        ax2.axhline(med_t, color="#0F172A", linestyle="--", linewidth=0.9, alpha=0.7, label=f"Median ({med_t:.0f})")
        # Annotate top 5 highest-burden samples
        for xi in range(min(5, len(samples))):
            ax2.annotate(
                f"{samples[xi]} ({totals[xi]:,})",
                xy=(xi, totals[xi]),
                xytext=(xi + len(samples) * 0.05 + xi * len(samples) * 0.025, totals[xi] * (1.03 - xi * 0.03)),
                fontsize=7.3,
                color="#1E293B",
                arrowprops={"arrowstyle": "-", "color": "#64748B", "lw": 0.6},
            )
        ax2.set_xticks([])
        ax2.set_xlabel(f"Samples ranked by CNV burden (n = {len(samples)})")
    else:
        for xi, t in zip(x, totals):
            ax2.text(xi, t + max_t * 0.02, f"{t:,}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
        ax2.set_xticks(x)
        ax2.set_xticklabels(samples, rotation=35, ha="right", fontsize=8.5)
    ax2.set_ylim(0, max_t * 1.18 + 1)
    ax2.set_ylabel("Final High-Confidence CNVs")
    ax2.set_title("Per-Sample Final CNV Burden")
    ax2.legend(frameon=False, fontsize=8.5)
    _style_ax(ax2, grid_axis="y")

    fig.tight_layout()
    _save_fig(fig, out_png, dpi=dpi, also_pdf=also_pdf)
    return out_png


def plot_caller_concordance(metrics, out_png, dpi=200, also_pdf=False):
    conc = metrics.get("caller_concordance", {})
    combos = conc.get("combinations", [])[:12]
    size_by_caller = conc.get("size_by_caller", {})
    if not combos:
        return None

    active_callers = [c for c in ["smoove", "delly", "cnvkit", "cnvpytor", "mops"] if c in conc.get("per_caller", {})]
    if not active_callers:
        active_callers = metrics["run_info"]["active_callers"]

    fig = plt.figure(figsize=(13.2, 5.0))
    gs = GridSpec(2, 2, figure=fig, width_ratios=[1.35, 1.0], height_ratios=[2.2, 1.25], hspace=0.08, wspace=0.28)

    # Left-top: UpSet count bar chart
    ax_bar = fig.add_subplot(gs[0, 0])
    x = np.arange(len(combos))
    counts = [c["count"] for c in combos]
    bar_cols = ["#0F766E" if len(c["tools"]) >= 3 else "#2563EB" for c in combos]
    ax_bar.bar(x, counts, color=bar_cols, width=0.62)
    max_c = max(counts) if counts else 1
    for xi, v in zip(x, counts):
        ax_bar.text(xi, v + max_c * 0.02, str(v), ha="center", va="bottom", fontsize=8, fontweight="bold")
    ax_bar.set_ylim(0, max_c * 1.16 + 1)
    ax_bar.set_ylabel("Final CNV Count")
    ax_bar.set_title("Ensemble Caller Concordance (Top Intersections)")
    ax_bar.set_xticks(x)
    ax_bar.set_xticklabels([])
    ax_bar.tick_params(axis="x", length=0)
    # Legend for 2-tool vs 3+-tool
    p2 = mpatches.Patch(color="#2563EB", label="2-caller consensus")
    p3 = mpatches.Patch(color="#0F766E", label="3+ caller consensus")
    ax_bar.legend(handles=[p2, p3], frameon=False, fontsize=8, loc="upper right")
    _style_ax(ax_bar, grid_axis="y")

    # Left-bottom: UpSet dot matrix
    ax_mat = fig.add_subplot(gs[1, 0], sharex=ax_bar)
    y_pos = np.arange(len(active_callers))
    for xi, combo in enumerate(combos):
        present_ys = []
        for yi, caller in enumerate(active_callers):
            if caller in combo["tools"]:
                present_ys.append(yi)
                ax_mat.scatter(xi, yi, s=55, color=COLORS["CALLERS"].get(caller, "#0F172A"), zorder=4)
            else:
                ax_mat.scatter(xi, yi, s=26, color="#E2E8F0", zorder=2)
        if len(present_ys) >= 2:
            ax_mat.plot([xi, xi], [min(present_ys), max(present_ys)], color="#334155", linewidth=1.6, zorder=3)
    ax_mat.set_yticks(y_pos)
    ax_mat.set_yticklabels(active_callers, fontsize=9, fontweight="bold")
    ax_mat.set_ylim(-0.6, len(active_callers) - 0.4)
    ax_mat.invert_yaxis()
    ax_mat.set_xticks([])
    for sp in ("top", "right", "bottom"):
        ax_mat.spines[sp].set_visible(False)
    for yi in y_pos:
        if yi % 2 == 0:
            ax_mat.axhspan(yi - 0.5, yi + 0.5, color="#F8FAFC", zorder=0)

    # Right (full height): Size-stratified caller contribution (%)
    ax_sz = fig.add_subplot(gs[:, 1])
    size_labels = list(size_by_caller.keys())
    sx = np.arange(len(size_labels))
    bottom = np.zeros(len(size_labels))
    totals = np.array([
        max(1, sum(size_by_caller[lbl].get(c, 0) for c in active_callers))
        for lbl in size_labels
    ], dtype=float)

    for caller in active_callers:
        vals = np.array([size_by_caller[lbl].get(caller, 0) for lbl in size_labels], dtype=float)
        pcts = 100.0 * vals / totals
        ax_sz.bar(
            sx, pcts, bottom=bottom, width=0.58,
            color=COLORS["CALLERS"].get(caller, "#64748B"),
            label=caller,
        )
        bottom += pcts

    ax_sz.set_xticks(sx)
    ax_sz.set_xticklabels(size_labels, rotation=25, ha="right", fontsize=8.5)
    ax_sz.set_ylim(0, 108)
    ax_sz.set_ylabel("Caller Support Share (%)")
    ax_sz.set_title("Caller Contribution by CNV Size")
    ax_sz.legend(frameon=False, fontsize=8.5, ncol=2, loc="upper center", bbox_to_anchor=(0.5, -0.17))
    _style_ax(ax_sz, grid_axis="y")

    _save_fig(fig, out_png, dpi=dpi, also_pdf=also_pdf)
    return out_png


def plot_cnv_distributions(all_df, metrics, out_png, dpi=200, also_pdf=False):
    if all_df.empty:
        return None
    is_human = metrics["run_info"]["is_human"]

    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.0))

    # Panel 1: Size distribution (log10 bp) DEL vs DUP
    del_sizes = np.log10(all_df.loc[all_df["cnv_type"] == "DEL", "size_bp"].clip(lower=100))
    dup_sizes = np.log10(all_df.loc[all_df["cnv_type"] == "DUP", "size_bp"].clip(lower=100))
    bins = np.linspace(2.5, max(6.5, float(np.log10(all_df["size_bp"].max() + 1))), 26)
    if len(del_sizes):
        axes[0].hist(del_sizes, bins=bins, alpha=0.65, color=COLORS["DEL"], label=f"DEL (n={len(del_sizes):,})", edgecolor="white", linewidth=0.5)
    if len(dup_sizes):
        axes[0].hist(dup_sizes, bins=bins, alpha=0.65, color=COLORS["DUP"], label=f"DUP (n={len(dup_sizes):,})", edgecolor="white", linewidth=0.5)
    axes[0].set_xticks([3, 4, 5, 6, 7])
    axes[0].set_xticklabels(["1 kb", "10 kb", "100 kb", "1 Mb", "10 Mb"], fontsize=8.5)
    axes[0].set_xlabel("CNV Size (log scale)")
    axes[0].set_ylabel("Count")
    axes[0].set_title("CNV Size Distribution")
    axes[0].legend(frameon=False, fontsize=8.5)
    _style_ax(axes[0])

    # Panel 2: Copy Number distribution
    cn_bins = ["0", "1", "3", "4", "5+"]
    cn_vals = [
        int((all_df["cn"] == 0).sum()),
        int((all_df["cn"] == 1).sum()),
        int((all_df["cn"] == 3).sum()),
        int((all_df["cn"] == 4).sum()),
        int((all_df["cn"] >= 5).sum()),
    ]
    cn_cols = ["#1E3A8A", COLORS["DEL"], "#F97316", COLORS["DUP"], "#991B1B"]
    cx = np.arange(len(cn_bins))
    axes[1].bar(cx, cn_vals, color=cn_cols, width=0.58)
    max_cn = max(cn_vals) if cn_vals else 1
    for xi, v in zip(cx, cn_vals):
        if v > 0:
            axes[1].text(xi, v + max_cn * 0.02, f"{v:,}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    axes[1].set_ylim(0, max_cn * 1.15 + 1)
    axes[1].set_xticks(cx)
    axes[1].set_xticklabels([f"CN={c}" for c in cn_bins], fontsize=8.5)
    axes[1].set_ylabel("Count")
    axes[1].set_title("Integer Copy Number Breakdown")
    _style_ax(axes[1])

    # Panel 3: Pathogenicity (human) or Tool Support count (non-human)
    if is_human:
        p_labels = ["Pathogenic", "Likely pathogenic", "Uncertain significance", "Likely benign", "Benign"]
        p_short = ["Pathogenic", "Likely Path.", "VUS", "Likely Benign", "Benign"]
        p_vals = [int((all_df["pathogenicity"] == lbl).sum()) for lbl in p_labels]
        p_cols = [COLORS["PATHO"][lbl] for lbl in p_labels]
        px = np.arange(len(p_labels))
        axes[2].bar(px, p_vals, color=p_cols, width=0.58)
        max_p = max(p_vals) if p_vals else 1
        for xi, v in zip(px, p_vals):
            if v > 0:
                axes[2].text(xi, v + max_p * 0.02, f"{v:,}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
        axes[2].set_ylim(0, max_p * 1.15 + 1)
        axes[2].set_xticks(px)
        axes[2].set_xticklabels(p_short, rotation=22, ha="right", fontsize=8.5)
        axes[2].set_ylabel("Count")
        axes[2].set_title("ACMG Pathogenicity (ClassifyCNV)")
        _style_ax(axes[2])
    else:
        t_counts = all_df["toolNum"].value_counts().sort_index()
        tx = np.arange(len(t_counts))
        axes[2].bar(tx, t_counts.values, color="#0F766E", width=0.55)
        for xi, v in zip(tx, t_counts.values):
            axes[2].text(xi, v + max(t_counts.values) * 0.02, f"{v:,}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
        axes[2].set_ylim(0, max(t_counts.values) * 1.15 + 1)
        axes[2].set_xticks(tx)
        axes[2].set_xticklabels([f"{k} tools" for k in t_counts.index], fontsize=8.5)
        axes[2].set_ylabel("Count")
        axes[2].set_title("Consensus Tool Support")
        _style_ax(axes[2])

    fig.tight_layout()
    _save_fig(fig, out_png, dpi=dpi, also_pdf=also_pdf)
    return out_png


def plot_genome_landscape(all_df, metrics, out_png, dpi=200, also_pdf=False):
    """Genome-wide cohort CNV frequency track: DUP upward (+), DEL downward (-),
    with callout annotations for top Pathogenic/LP dosage-sensitive loci."""
    chrom_sizes = metrics.get("chrom_sizes", [])
    if all_df.empty or not chrom_sizes:
        return None

    n_samples = max(1, metrics["kpi"]["total_samples"])
    offsets = {}
    cursor = 0
    chrom_mids = []
    chrom_labels = []
    for item in chrom_sizes:
        c, length = item["chrom"], int(item["length"])
        offsets[c] = cursor
        chrom_mids.append(cursor + length / 2.0)
        chrom_labels.append(c.replace("chr", ""))
        cursor += length
    total_len = max(1, cursor)

    # Bin genome into ~600 fixed bins (~5 Mb each for human) for cohort pileup
    bin_size = max(10_000, total_len // 600)
    n_bins = int(math.ceil(total_len / bin_size))
    dup_sets = [set() for _ in range(n_bins)]
    del_sets = [set() for _ in range(n_bins)]

    for _, row in all_df.iterrows():
        c = str(row["chrom"])
        if c not in offsets:
            continue
        g_start = offsets[c] + int(row["start"])
        g_end = offsets[c] + int(row["end"])
        b0 = max(0, min(n_bins - 1, g_start // bin_size))
        b1 = max(0, min(n_bins - 1, g_end // bin_size))
        smp = str(row["sample"])
        target = dup_sets if row["cnv_type"] == "DUP" else del_sets
        for b in range(b0, b1 + 1):
            target[b].add(smp)

    bx = np.arange(n_bins) * bin_size + bin_size / 2.0
    dup_cnt = np.array([len(s) for s in dup_sets], dtype=float)
    del_cnt = np.array([-len(s) for s in del_sets], dtype=float)

    fig, ax = plt.subplots(figsize=(13.5, 4.3))

    # Alternating chromosome background shading
    for i, item in enumerate(chrom_sizes):
        c, length = item["chrom"], int(item["length"])
        if i % 2 == 1:
            ax.axvspan(offsets[c], offsets[c] + length, color="#F1F5F9", zorder=0)
        ax.axvline(offsets[c], color="#E2E8F0", linewidth=0.5, zorder=1)

    ax.axhline(0, color="#334155", linewidth=0.9, zorder=3)
    ax.bar(bx, dup_cnt, width=bin_size * 1.15, color=COLORS["DUP"], alpha=0.82, label="Duplication (carriers)", zorder=4)
    ax.bar(bx, del_cnt, width=bin_size * 1.15, color=COLORS["DEL"], alpha=0.82, label="Deletion (carriers)", zorder=4)

    # Highlight top Pathogenic / Likely Pathogenic dosage-gene calls
    if metrics["run_info"]["is_human"]:
        patho_df = all_df[
            all_df["pathogenicity"].isin(["Pathogenic", "Likely pathogenic"])
            & (all_df["dosageGene"].astype(str).str.len() > 0)
        ].drop_duplicates(subset=["chrom", "dosageGene"]).head(8)
        ymax_data = max(float(dup_cnt.max()), 1.0)
        ymin_data = min(float(del_cnt.min()), -1.0)
        used_x = []
        for _, row in patho_df.iterrows():
            c = str(row["chrom"])
            if c not in offsets:
                continue
            gx = offsets[c] + (int(row["start"]) + int(row["end"])) / 2.0
            if any(abs(gx - ux) < total_len * 0.045 for ux in used_x):
                continue
            used_x.append(gx)
            first_gene = str(row["dosageGene"]).split(",")[0].strip()
            is_dup = row["cnv_type"] == "DUP"
            y_mark = (ymax_data * 0.85) if is_dup else (ymin_data * 0.85)
            ax.scatter([gx], [0], s=26, color="#B91C1C", marker="D", zorder=6)
            ax.annotate(
                first_gene,
                xy=(gx, 0),
                xytext=(gx, y_mark),
                ha="center",
                va="bottom" if is_dup else "top",
                fontsize=7.5,
                fontweight="bold",
                color="#991B1B",
                arrowprops={"arrowstyle": "-", "color": "#DC2626", "lw": 0.7, "alpha": 0.7},
                zorder=7,
            )

    peak_cnt = max(float(dup_cnt.max()), float(abs(del_cnt.min())), 1.0)
    y_lim = max(peak_cnt * 1.28, 2.0)
    ax.set_ylim(-y_lim, y_lim)
    ax.set_xlim(0, total_len)
    ax.set_xticks(chrom_mids)
    ax.set_xticklabels(chrom_labels, fontsize=8, rotation=0 if len(chrom_labels) <= 24 else 45)
    yticks = ax.get_yticks()
    ax.set_yticks(yticks)
    ax.set_yticklabels([str(int(abs(t))) for t in yticks], fontsize=8.5)
    ax.set_ylabel("Samples Carrying CNV")
    ax.set_xlabel("Chromosome")
    ax.set_title(f"Genome-Wide Cohort CNV Landscape (n = {n_samples} samples, peak bin = {int(peak_cnt)} carriers / {100.0 * peak_cnt / n_samples:.1f}%)")
    ax.legend(frameon=False, fontsize=8.5, loc="upper right", ncol=2)
    _style_ax(ax, grid_axis="y")

    fig.tight_layout()
    _save_fig(fig, out_png, dpi=dpi, also_pdf=also_pdf)
    return out_png


def plot_sample_karyogram(sample, sdf, metrics, out_png, dpi=200, also_pdf=False):
    """Per-sample horizontal chromosome karyogram showing DEL/DUP bars and top gene callouts."""
    chrom_sizes = metrics.get("chrom_sizes", [])
    if not chrom_sizes:
        return None

    n_chr = len(chrom_sizes)
    max_len = max(int(item["length"]) for item in chrom_sizes)
    fig_h = max(4.2, min(9.5, n_chr * 0.27 + 1.1))
    fig, ax = plt.subplots(figsize=(10.5, fig_h))

    chrom_to_y = {item["chrom"]: i for i, item in enumerate(chrom_sizes)}
    min_vis = max_len * 0.0045  # ensure small CNVs remain crisp & visible

    for i, item in enumerate(chrom_sizes):
        length = int(item["length"])
        ax.barh(i, length, height=0.28, color="#E2E8F0", edgecolor="#CBD5E1", linewidth=0.5, zorder=1)

    if not sdf.empty:
        for _, row in sdf.iterrows():
            c = str(row["chrom"])
            if c not in chrom_to_y:
                continue
            yi = chrom_to_y[c]
            s = int(row["start"])
            w = max(int(row["end"]) - s, min_vis)
            is_dup = row["cnv_type"] == "DUP"
            y_off = yi - 0.28 if is_dup else yi + 0.04
            col = COLORS["DUP"] if is_dup else COLORS["DEL"]
            ax.barh(y_off, w, left=s, height=0.24, color=col, alpha=0.9, zorder=3)

        # Annotate top Pathogenic/LP or 5-star dosage-gene hits
        highlights = sdf[
            (sdf["pathogenicity"].isin(["Pathogenic", "Likely pathogenic"]))
            | ((sdf["priority"] == "*****") & (sdf["dosageGene"].astype(str).str.len() > 0))
        ].head(8)
        for _, row in highlights.iterrows():
            c = str(row["chrom"])
            if c not in chrom_to_y:
                continue
            yi = chrom_to_y[c]
            mid = (int(row["start"]) + int(row["end"])) / 2.0
            gene = str(row["dosageGene"]).split(",")[0].strip()
            lbl = gene if gene else row["cnv_type"]
            ax.scatter([mid], [yi], s=32, color="#FACC15", edgecolor="#991B1B", linewidth=0.8, marker="*", zorder=5)
            ax.text(
                mid + max_len * 0.008, yi, lbl, va="center", ha="left",
                fontsize=7.2, fontweight="bold", color="#991B1B",
                bbox={"boxstyle": "round,pad=0.14", "facecolor": "white", "edgecolor": "none", "alpha": 0.86},
                zorder=6,
            )

    ax.set_yticks(range(n_chr))
    ax.set_yticklabels([item["chrom"] for item in chrom_sizes], fontsize=8)
    ax.invert_yaxis()
    ax.set_xlim(0, max_len * 1.04)
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v / 1e6:.0f} Mb"))
    ax.set_xlabel("Genomic Position")
    del_n = int((sdf["cnv_type"] == "DEL").sum()) if not sdf.empty else 0
    dup_n = int((sdf["cnv_type"] == "DUP").sum()) if not sdf.empty else 0
    ax.set_title(f"Sample {sample} — Genome-Wide CNV Karyogram (DEL: {del_n:,} | DUP: {dup_n:,})")

    handles = [
        mpatches.Patch(color=COLORS["DUP"], label="Duplication (above track)"),
        mpatches.Patch(color=COLORS["DEL"], label="Deletion (below track)"),
    ]
    if metrics["run_info"]["is_human"]:
        handles.append(
            plt.Line2D([0], [0], marker="*", color="w", markerfacecolor="#FACC15",
                       markeredgecolor="#991B1B", markersize=9, label="Pathogenic / Priority Gene")
        )
    ax.legend(handles=handles, frameon=False, fontsize=8, loc="lower right")
    _style_ax(ax, grid_axis="x")

    fig.tight_layout()
    _save_fig(fig, out_png, dpi=dpi, also_pdf=also_pdf)
    return out_png


def plot_phenotype_burden(metrics, out_png, dpi=200, also_pdf=False):
    """Stratify CNV burden and total Mb altered across optional phenotype metadata groups."""
    pheno_summary = metrics.get("phenotype_summary", [])
    samples = metrics.get("samples", [])
    if not pheno_summary or not samples:
        return None

    pheno_sorted = sorted(pheno_summary, key=lambda p: p["n_samples"], reverse=True)
    group_col = pheno_sorted[0]["group_col"]
    groups = [p["group"] for p in pheno_sorted]
    gx = np.arange(len(groups))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(max(10.5, len(groups) * 1.55 + 3.0), 4.4))

    # Panel 1: CNV count by group (median bar + jittered sample dots)
    grp_cnvs = [[s["total_cnvs"] for s in samples if (s.get(group_col, "") or "Unassigned") == g] for g in groups]
    grp_mbs = [[s["total_mb_altered"] for s in samples if (s.get(group_col, "") or "Unassigned") == g] for g in groups]
    rot = 25 if len(groups) >= 5 else 0
    ha = "right" if rot else "center"

    med_cnv = [float(np.median(v)) if v else 0.0 for v in grp_cnvs]
    ax1.bar(gx, med_cnv, width=0.55, color="#DBEAFE", edgecolor="#2563EB", linewidth=1.1, label="Group Median")
    rng = np.random.default_rng(42)
    for i, vals in enumerate(grp_cnvs):
        jitter = rng.uniform(-0.18, 0.18, size=len(vals))
        ax1.scatter(np.full(len(vals), i) + jitter, vals, color="#1E40AF", s=24 if len(vals) > 15 else 38, alpha=0.72, edgecolors="white", linewidths=0.3, zorder=4)
    max_cnv_y = max([v for grp in grp_cnvs for v in grp] + [1])
    ax1.set_ylim(0, max_cnv_y * 1.15)
    ax1.set_xticks(gx)
    ax1.set_xticklabels([f"{g}\n(n={len(v)})" for g, v in zip(groups, grp_cnvs)], fontsize=8.5, rotation=rot, ha=ha)
    ax1.set_ylabel("Final CNVs per Sample")
    ax1.set_title(f"CNV Count by {group_col} (bar = median)")
    _style_ax(ax1)

    # Panel 2: Total Mb altered by group
    med_mb = [float(np.median(v)) if v else 0.0 for v in grp_mbs]
    ax2.bar(gx, med_mb, width=0.55, color="#FEE2E2", edgecolor="#DC2626", linewidth=1.1, label="Group Median")
    for i, vals in enumerate(grp_mbs):
        jitter = rng.uniform(-0.18, 0.18, size=len(vals))
        ax2.scatter(np.full(len(vals), i) + jitter, vals, color="#991B1B", s=24 if len(vals) > 15 else 38, alpha=0.72, edgecolors="white", linewidths=0.3, zorder=4)
    max_mb_y = max([v for grp in grp_mbs for v in grp] + [1])
    ax2.set_ylim(0, max_mb_y * 1.15)
    ax2.set_xticks(gx)
    ax2.set_xticklabels([f"{g}\n(n={len(v)})" for g, v in zip(groups, grp_mbs)], fontsize=8.5, rotation=rot, ha=ha)
    ax2.set_ylabel("Total Genome Altered (Mb)")
    ax2.set_title(f"CNV Span (Mb) by {group_col} (bar = median)")
    _style_ax(ax2)

    fig.tight_layout()
    _save_fig(fig, out_png, dpi=dpi, also_pdf=also_pdf)
    return out_png


def plot_recurrent_heatmap(metrics, out_png, dpi=200, also_pdf=False):
    """Cohort CNV x Sample carrier matrix for top recurrent CNVs."""
    rec = metrics.get("recurrent_cnvs", [])[:25]
    samples = metrics["run_info"]["samples"]
    if not rec or not samples:
        return None

    mat = np.full((len(rec), len(samples)), 2.0)  # 2 = diploid neutral
    ylabels = []
    for i, r in enumerate(rec):
        carriers = set(s.strip() for s in str(r["samples"]).split(",") if s.strip())
        cn_val = min(5, max(0, int(r["cn"])))
        for j, s in enumerate(samples):
            if s in carriers:
                mat[i, j] = cn_val
        gene = str(r.get("dosageGene", "")).split(",")[0].strip()
        tag = f" [{gene}]" if gene else ""
        ylabels.append(f"{r['chrom']}:{int(r['start']) // 1000:,}k ({r['cnv_type']}, n={r['sampleNum']}){tag}")

    from matplotlib.colors import ListedColormap, BoundaryNorm
    cmap = ListedColormap(["#1E3A8A", "#60A5FA", "#F8FAFC", "#FDBA74", "#EF4444", "#991B1B"])
    norm = BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5, 4.5, 5.5], cmap.N)

    fig_w = 13.0 if len(samples) > 35 else max(8.5, len(samples) * 0.55 + 4.5)
    fig_h = max(4.0, len(rec) * 0.34 + 1.6)
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    im = ax.imshow(mat, aspect="auto", cmap=cmap, norm=norm)

    if len(samples) > 35:
        ax.set_xticks([])
        ax.set_xlabel(f"Cohort Samples (n = {len(samples)})")
    else:
        ax.set_xticks(range(len(samples)))
        ax.set_xticklabels(samples, rotation=40, ha="right", fontsize=8.5)
    ax.set_yticks(range(len(rec)))
    ax.set_yticklabels(ylabels, fontsize=8)
    ax.set_title(f"Top Recurrent CNVs Across Cohort (showing {len(rec)} loci)")

    # Subtle cell gridlines
    if len(samples) <= 35:
        ax.set_xticks(np.arange(-0.5, len(samples), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(rec), 1), minor=True)
    ax.grid(which="minor", color="#CBD5E1", linewidth=0.5)
    ax.tick_params(which="minor", length=0)

    cbar = fig.colorbar(im, ax=ax, ticks=[0, 1, 2, 3, 4, 5], fraction=0.03, pad=0.02)
    cbar.ax.set_yticklabels(["CN=0", "CN=1", "CN=2", "CN=3", "CN=4", "CN>=5"], fontsize=8)

    fig.tight_layout()
    _save_fig(fig, out_png, dpi=dpi, also_pdf=also_pdf)
    return out_png


# =============================================================================
# Native 3-Track Regional Evidence Plots (Normalized Depth + SNP BAF + Genes)
# =============================================================================

def _draw_gene_track(ax, genes, dosage_set, cnv_start, cnv_end, win_start, win_end):
    """Draw non-overlapping protein-coding gene intervals with ClinGen dosage genes highlighted."""
    ax.axvspan(cnv_start, cnv_end, color="#FEF3C7", alpha=0.45, zorder=0)
    if not genes:
        ax.text(
            (win_start + win_end) / 2.0, 0.5, "No protein-coding genes in window",
            ha="center", va="center", fontsize=8, color="#94A3B8", style="italic",
        )
        ax.set_ylim(0, 1)
        ax.set_yticks([])
        _style_ax(ax, grid_axis=None)
        return

    # Pack genes into up to 4 lanes, prioritizing dosage-sensitive genes first
    genes_sorted = sorted(genes, key=lambda g: (0 if g[2] in dosage_set else 1, g[0]))
    max_lanes = 4
    lane_ends = [-1] * max_lanes
    placed = []
    win_span = max(1, win_end - win_start)
    pad = win_span * 0.08

    for gs, ge, gname in genes_sorted[:30]:
        ds = max(gs, win_start)
        de = min(ge, win_end)
        for lane in range(max_lanes):
            if ds >= lane_ends[lane]:
                placed.append((lane, ds, de, gname, gname in dosage_set))
                lane_ends[lane] = max(de, ds + pad)
                break

    used_lanes = max((p[0] for p in placed), default=0) + 1
    for lane, ds, de, gname, is_ds in placed:
        y = used_lanes - 1 - lane
        col = "#B91C1C" if is_ds else "#475569"
        lw = 3.2 if is_ds else 2.2
        ax.plot([ds, max(de, ds + win_span * 0.004)], [y, y], color=col, linewidth=lw, solid_capstyle="butt", zorder=3)
        ax.text(
            (ds + de) / 2.0, y + 0.22, gname,
            ha="center", va="bottom",
            fontsize=7.3 if is_ds else 6.8,
            fontweight="bold" if is_ds else "normal",
            color=col,
            clip_on=True,
        )

    ax.set_ylim(-0.45, used_lanes + 0.35)
    ax.set_yticks([])
    ax.set_ylabel("Genes", fontsize=8.5)
    _style_ax(ax, grid_axis=None)


def plot_regional_cnv(
    row,
    control_name,
    bam_reader,
    vcf_reader,
    gene_annotator,
    chrom_len_map,
    include_baf,
    is_human,
    out_png,
    dpi=200,
    also_pdf=False,
):
    """Render a publication-grade 2- or 3-track regional evidence plot for a single CNV."""
    sample = str(row["sample"])
    chrom = str(row["chrom"])
    cnv_start = int(row["start"])
    cnv_end = int(row["end"])
    size_bp = max(1, cnv_end - cnv_start)
    cn = int(row["cn"])
    cnv_type = str(row["cnv_type"])

    flank = max(2_000, min(500_000, int(round(size_bp * 0.35))))
    win_start = max(0, cnv_start - flank)
    c_len = chrom_len_map.get(chrom, cnv_end + flank)
    win_end = min(c_len, cnv_end + flank) if c_len >= cnv_end else (cnv_end + flank)

    # Extract tracks
    centers, case_cn, _base = bam_reader.binned_normalized_cn(sample, chrom, cnv_start, cnv_end, win_start, win_end)
    ctrl_centers, ctrl_cn, _cbase = (
        bam_reader.binned_normalized_cn(control_name, chrom, cnv_start, cnv_end, win_start, win_end)
        if control_name else (None, None, None)
    )

    baf_pos, baf_vals = (None, None)
    if include_baf and is_human and vcf_reader is not None:
        baf_pos, baf_vals = vcf_reader.extract_baf(sample, chrom, win_start, win_end)

    has_baf = baf_pos is not None
    genes = gene_annotator.query(chrom, win_start, win_end) if is_human else []
    has_genes = is_human and bool(gene_annotator.by_chrom)

    # Determine subplot layout
    ratios = [2.4]
    if has_baf:
        ratios.append(1.55)
    if has_genes:
        ratios.append(1.05 if genes else 0.45)
    fig_h = 3.1 + (1.6 if has_baf else 0.0) + ((1.15 if genes else 0.5) if has_genes else 0.0)

    fig, axes = plt.subplots(
        len(ratios), 1, sharex=True, figsize=(9.4, fig_h),
        gridspec_kw={"height_ratios": ratios, "hspace": 0.14},
    )
    if len(ratios) == 1:
        axes = [axes]

    accent = COLORS["DUP"] if cnv_type == "DUP" else COLORS["DEL"]
    shade_col = COLORS["DUP_LIGHT"] if cnv_type == "DUP" else COLORS["DEL_LIGHT"]

    # Track 1: Normalized Read Depth (Estimated Copy Number)
    ax_rd = axes[0]
    ax_rd.axvspan(cnv_start, cnv_end, color=shade_col, alpha=0.28, zorder=0, label=f"Called {cnv_type}")
    ax_rd.axvline(cnv_start, color=accent, linestyle="--", linewidth=0.9, alpha=0.8)
    ax_rd.axvline(cnv_end, color=accent, linestyle="--", linewidth=0.9, alpha=0.8)
    for ref_cn in (0, 1, 2, 3, 4):
        ax_rd.axhline(
            ref_cn,
            color="#94A3B8" if ref_cn != 2 else "#475569",
            linestyle=":" if ref_cn != 2 else "--",
            linewidth=0.7 if ref_cn != 2 else 1.0,
            alpha=0.7,
            zorder=1,
        )

    if centers is not None:
        ymax = max(4.8, min(10.0, float(np.percentile(case_cn, 98)) * 1.25))
        if ctrl_cn is not None:
            ymax = max(ymax, min(10.0, float(np.percentile(ctrl_cn, 98)) * 1.2))
            ax_rd.plot(ctrl_centers, np.clip(ctrl_cn, 0, ymax), color=COLORS["CTRL"], linewidth=1.1,
                       linestyle="--", alpha=0.82, label=f"Control ({control_name})", zorder=2)
        clipped_case = np.clip(case_cn, 0, ymax)
        ax_rd.fill_between(centers, 2.0, clipped_case, where=(clipped_case < 2.0), color=COLORS["DEL_LIGHT"], alpha=0.35, zorder=2)
        ax_rd.fill_between(centers, 2.0, clipped_case, where=(clipped_case > 2.0), color=COLORS["DUP_LIGHT"], alpha=0.35, zorder=2)
        ax_rd.plot(centers, clipped_case, color=accent, linewidth=1.55, label=f"Sample ({sample})", zorder=3)
        ax_rd.set_ylim(-0.15, ymax)
    else:
        ax_rd.text(
            (win_start + win_end) / 2.0, 2.0,
            "BAM read-depth track unavailable (mapped/*.bam[.bai] not found)",
            ha="center", va="center", fontsize=8.5, color="#64748B", style="italic",
        )
        ax_rd.set_ylim(-0.15, 4.5)

    ax_rd.set_ylabel("Norm. Depth (Est. CN)")
    ax_rd.legend(frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=8, loc="upper right", ncol=3)
    _style_ax(ax_rd, grid_axis=None)

    # Rich title + metadata subtitle
    tools_str = str(row.get("tools", ""))
    tool_num = int(row.get("toolNum", 0))
    patho = str(row.get("pathogenicity", "N/A"))
    prio = str(row.get("priority", ""))
    dhffc = row.get("dhffc", np.nan)
    dhbfc = row.get("dhbfc", np.nan)
    dh_txt = f"DHFFC={dhffc:.2f}" if (cnv_type == "DEL" and pd.notna(dhffc)) else (
        f"DHBFC={dhbfc:.2f}" if pd.notna(dhbfc) else ""
    )
    genes_raw = str(row.get("dosageGene", "")).strip()
    genes_short = (genes_raw[:55] + "...") if len(genes_raw) > 58 else genes_raw

    title_line = f"{sample}  |  {chrom}:{cnv_start:,}-{cnv_end:,} ({_fmt_bp(size_bp)})  |  {cnv_type} (CN={cn})"
    meta_parts = [f"Tools: {tools_str} ({tool_num})"]
    if is_human and patho != "N/A":
        meta_parts.append(f"{patho} ({prio})")
    if dh_txt:
        meta_parts.append(dh_txt)
    if genes_short:
        meta_parts.append(f"Dosage genes: {genes_short}")
    ax_rd.set_title(title_line + "\n" + "  |  ".join(meta_parts), fontsize=9.5, pad=8, loc="left")

    track_idx = 1
    # Track 2: SNP B-Allele Frequency (BAF)
    if has_baf:
        ax_baf = axes[track_idx]
        track_idx += 1
        ax_baf.axvspan(cnv_start, cnv_end, color=shade_col, alpha=0.22, zorder=0)
        ax_baf.axvline(cnv_start, color=accent, linestyle="--", linewidth=0.8, alpha=0.7)
        ax_baf.axvline(cnv_end, color=accent, linestyle="--", linewidth=0.8, alpha=0.7)
        for yref in (0.33, 0.5, 0.67):
            ax_baf.axhline(yref, color="#94A3B8", linestyle=":", linewidth=0.7, alpha=0.8)

        if len(baf_pos) > 0:
            het_mask = (baf_vals >= 0.15) & (baf_vals <= 0.85)
            ax_baf.scatter(baf_pos[~het_mask], baf_vals[~het_mask], s=7, color="#94A3B8", alpha=0.55, edgecolors="none", zorder=2)
            ax_baf.scatter(baf_pos[het_mask], baf_vals[het_mask], s=11, color="#0F766E", alpha=0.78, edgecolors="none", zorder=3)
            in_cnv = int(((baf_pos >= cnv_start) & (baf_pos <= cnv_end)).sum())
            cf_lbl = str(row.get("cnvfilter", ""))
            ax_baf.text(
                0.99, 0.92, f"SNPs in CNV: {in_cnv} | CNVfilteR: {cf_lbl}",
                transform=ax_baf.transAxes, ha="right", va="top",
                fontsize=7.8, color="#334155",
                bbox={"boxstyle": "round,pad=0.22", "facecolor": "white", "edgecolor": "#CBD5E1", "alpha": 0.9},
            )
        else:
            ax_baf.text(
                (win_start + win_end) / 2.0, 0.5, "No PASS SNPs (DP >= 5) in window",
                ha="center", va="center", fontsize=8, color="#94A3B8", style="italic",
            )
        ax_baf.set_ylim(-0.05, 1.05)
        ax_baf.set_yticks([0.0, 0.33, 0.5, 0.67, 1.0])
        ax_baf.set_ylabel("SNP BAF")
        _style_ax(ax_baf, grid_axis=None)

    # Track 3: Protein-coding & ClinGen dosage-sensitive genes
    if has_genes:
        ax_g = axes[track_idx]
        cnv_ds_genes = set(g.strip() for g in genes_raw.split(",") if g.strip())
        _draw_gene_track(
            ax_g, genes, gene_annotator.dosage_genes | cnv_ds_genes,
            cnv_start, cnv_end, win_start, win_end,
        )

    axes[-1].set_xlim(win_start, win_end)
    axes[-1].xaxis.set_major_formatter(plt.FuncFormatter(_fmt_coord_mb))
    axes[-1].set_xlabel(f"Position on {chrom} (Mb)")

    _save_fig(fig, out_png, dpi=dpi, also_pdf=also_pdf)
    return out_png


def plot_recurrent_regional(
    rec_row,
    control_name,
    bam_reader,
    gene_annotator,
    chrom_len_map,
    is_human,
    out_png,
    dpi=200,
    also_pdf=False,
):
    """Multi-sample normalized read-depth overlay for a recurrent CNV (up to 8 carriers + control)."""
    chrom = str(rec_row["chrom"])
    cnv_start = int(rec_row["start"])
    cnv_end = int(rec_row["end"])
    size_bp = max(1, cnv_end - cnv_start)
    cnv_type = str(rec_row["cnv_type"])
    carriers = [s.strip() for s in str(rec_row["samples"]).split(",") if s.strip()][:8]

    flank = max(2_000, min(500_000, int(round(size_bp * 0.35))))
    win_start = max(0, cnv_start - flank)
    c_len = chrom_len_map.get(chrom, cnv_end + flank)
    win_end = min(c_len, cnv_end + flank) if c_len >= cnv_end else (cnv_end + flank)

    genes = gene_annotator.query(chrom, win_start, win_end) if is_human else []
    has_genes = is_human and bool(gene_annotator.by_chrom)
    ratios = [2.6, 0.95] if has_genes else [2.6]
    fig, axes = plt.subplots(
        len(ratios), 1, sharex=True, figsize=(9.4, 4.3 if has_genes else 3.3),
        gridspec_kw={"height_ratios": ratios, "hspace": 0.14},
    )
    if len(ratios) == 1:
        axes = [axes]

    ax_rd = axes[0]
    shade_col = COLORS["DUP_LIGHT"] if cnv_type == "DUP" else COLORS["DEL_LIGHT"]
    accent = COLORS["DUP"] if cnv_type == "DUP" else COLORS["DEL"]
    ax_rd.axvspan(cnv_start, cnv_end, color=shade_col, alpha=0.25, zorder=0)
    ax_rd.axvline(cnv_start, color=accent, linestyle="--", linewidth=0.9, alpha=0.8)
    ax_rd.axvline(cnv_end, color=accent, linestyle="--", linewidth=0.9, alpha=0.8)
    ax_rd.axhline(2.0, color="#475569", linestyle="--", linewidth=0.9, alpha=0.7)

    cmap = plt.get_cmap("tab10")
    plotted_any = False
    ymax = 4.8
    for idx, smp in enumerate(carriers):
        centers, est_cn, _ = bam_reader.binned_normalized_cn(smp, chrom, cnv_start, cnv_end, win_start, win_end)
        if centers is not None:
            plotted_any = True
            ymax = max(ymax, min(10.0, float(np.percentile(est_cn, 98)) * 1.2))
            ax_rd.plot(centers, np.clip(est_cn, 0, ymax), color=cmap(idx % 10), linewidth=1.25, alpha=0.85, label=smp)

    if control_name:
        cc, ccn, _ = bam_reader.binned_normalized_cn(control_name, chrom, cnv_start, cnv_end, win_start, win_end)
        if cc is not None:
            plotted_any = True
            ax_rd.plot(cc, np.clip(ccn, 0, ymax), color="#0F172A", linewidth=1.4, linestyle="--", label=f"Ctrl:{control_name}")

    if not plotted_any:
        ax_rd.text((win_start + win_end) / 2.0, 2.0, "BAM read-depth unavailable", ha="center", va="center", color="#64748B", style="italic")

    ax_rd.set_ylim(-0.15, ymax)
    ax_rd.set_ylabel("Norm. Depth (Est. CN)")
    if plotted_any:
        ax_rd.legend(frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=7.5, loc="upper right", ncol=3)
    gene_str = str(rec_row.get("dosageGene", ""))
    ax_rd.set_title(
        f"Recurrent {cnv_type}  |  {chrom}:{cnv_start:,}-{cnv_end:,} ({_fmt_bp(size_bp)})  |  "
        f"n={rec_row['sampleNum']} carriers  |  {rec_row.get('pathogenicity', '')}"
        + (f"  |  Genes: {gene_str[:50]}" if gene_str else ""),
        fontsize=9.2, loc="left", pad=6,
    )
    _style_ax(ax_rd, grid_axis=None)

    if has_genes:
        ds = set(g.strip() for g in gene_str.split(",") if g.strip())
        _draw_gene_track(axes[1], genes, gene_annotator.dosage_genes | ds, cnv_start, cnv_end, win_start, win_end)

    axes[-1].set_xlim(win_start, win_end)
    axes[-1].xaxis.set_major_formatter(plt.FuncFormatter(_fmt_coord_mb))
    axes[-1].set_xlabel(f"Position on {chrom} (Mb)")
    _save_fig(fig, out_png, dpi=dpi, also_pdf=also_pdf)
    return out_png


# =============================================================================
# Main Orchestration (with multiprocessing for large cohorts)
# =============================================================================

_WORKER_CTX = {}


def _render_sample_batch(sample_batch):
    """Worker routine rendering karyograms and regional plots for a subset of samples."""
    ctx = _WORKER_CTX
    workdir = ctx["workdir"]
    figures_dir = ctx["figures_dir"]
    metrics = ctx["metrics"]
    all_df = ctx["all_df"]
    control_name = ctx["control_name"]
    chrom_len_map = ctx["chrom_len_map"]
    gene_annotator = ctx["gene_annotator"]
    is_human = ctx["is_human"]
    include_baf = ctx["include_baf"]
    top_n_plots = ctx["top_n_plots"]
    dpi = ctx["dpi"]
    also_pdf = ctx["also_pdf"]
    gatk_snp = ctx["gatk_snp"]
    bin_size = int(metrics["run_info"].get("bin_size", 1200))

    bam_reader = BamDepthReader(workdir)
    vcf_reader = VcfBafReader(workdir, gatk_snp=gatk_snp, bin_size=bin_size)
    karyos = {}
    regional = {}
    try:
        for sample in sample_batch:
            sdf = all_df[all_df["sample"] == sample].copy() if not all_df.empty else pd.DataFrame()
            k_png = os.path.join(figures_dir, "karyograms", f"{sample}_karyogram.png")
            pk = plot_sample_karyogram(sample, sdf, metrics, k_png, dpi=dpi, also_pdf=also_pdf)
            if pk:
                karyos[sample] = os.path.relpath(pk, figures_dir)

            reg_items = []
            if top_n_plots > 0 and not sdf.empty:
                top_df = sdf.sort_values(
                    by=["overall_score", "toolNum", "size_bp"],
                    ascending=[False, False, False],
                ).head(top_n_plots)
                for rank_i, (_, row) in enumerate(top_df.iterrows(), start=1):
                    chrom = str(row["chrom"])
                    start, end, cn = int(row["start"]), int(row["end"]), int(row["cn"])
                    cnv_type = str(row["cnv_type"])
                    fname = f"{chrom}_{start}_{end}_{cnv_type}.png"
                    r_png = os.path.join(figures_dir, "regional", sample, fname)
                    plot_regional_cnv(
                        row=row,
                        control_name=control_name,
                        bam_reader=bam_reader,
                        vcf_reader=vcf_reader,
                        gene_annotator=gene_annotator,
                        chrom_len_map=chrom_len_map,
                        include_baf=include_baf,
                        is_human=is_human,
                        out_png=r_png,
                        dpi=dpi,
                        also_pdf=also_pdf,
                    )
                    rel_path = os.path.relpath(r_png, figures_dir)
                    cnv_key = f"{sample}|{chrom}|{start}|{end}|{cn}"
                    samplot_rel = None
                    sp_path = os.path.join(workdir, "res", "report", "samplot", sample, fname)
                    if os.path.isfile(sp_path):
                        samplot_rel = os.path.relpath(sp_path, os.path.join(workdir, "res", "report"))
                    reg_items.append({
                        "key": cnv_key,
                        "rank": rank_i,
                        "sample": sample,
                        "chrom": chrom,
                        "start": start,
                        "end": end,
                        "size_bp": end - start,
                        "cn": cn,
                        "cnv_type": cnv_type,
                        "tools": str(row.get("tools", "")),
                        "toolNum": int(row.get("toolNum", 0)),
                        "pathogenicity": str(row.get("pathogenicity", "N/A")),
                        "priority": str(row.get("priority", "")),
                        "overall_score": float(row.get("overall_score", 0.0)),
                        "dosageGene": str(row.get("dosageGene", "")),
                        "image": rel_path,
                        "samplot_image": samplot_rel,
                    })
            if reg_items:
                regional[sample] = reg_items
    finally:
        bam_reader.close()
    return karyos, regional


def generate_all_figures(
    workdir,
    metrics_json,
    all_cnvs_tsv,
    figures_dir,
    abs_path="",
    top_n_plots=10,
    top_n_recurrent=15,
    dpi=200,
    plot_format="png",
    include_baf=True,
    gatk_snp=False,
    threads=4,
):
    os.makedirs(figures_dir, exist_ok=True)
    with open(metrics_json, "r") as f:
        metrics = json.load(f)

    all_df = (
        pd.read_csv(all_cnvs_tsv, sep="\t", dtype=str, keep_default_na=False)
        if os.path.isfile(all_cnvs_tsv)
        else pd.DataFrame()
    )
    if not all_df.empty:
        all_df["sample"] = all_df["sample"].astype(str)
        all_df["chrom"] = all_df["chrom"].astype(str)
        for c in ("start", "end", "size_bp", "cn", "toolNum"):
            if c in all_df.columns:
                all_df[c] = pd.to_numeric(all_df[c], errors="coerce").fillna(0).astype(int)
        for c in ("AS", "DS", "dhfc", "dhbfc", "dhffc", "overall_score"):
            if c in all_df.columns:
                all_df[c] = pd.to_numeric(all_df[c], errors="coerce")

    also_pdf = str(plot_format).lower() == "pdf"
    run_info = metrics["run_info"]
    is_human = bool(run_info["is_human"])
    controls = run_info.get("controls", [])
    control_name = controls[0] if controls else ""
    chrom_len_map = {c["chrom"]: int(c["length"]) for c in metrics.get("chrom_sizes", [])}

    manifest = {
        "summary": {},
        "karyograms": {},
        "regional": {},
        "regional_by_key": {},
        "recurrent_regional": [],
    }

    # 1. Cohort-level summary figures
    p_qc = plot_read_qc(metrics, os.path.join(figures_dir, "read_qc.png"), dpi=dpi, also_pdf=also_pdf)
    if p_qc:
        manifest["summary"]["read_qc"] = os.path.relpath(p_qc, figures_dir)

    p_fun = plot_filtering_funnel(metrics, os.path.join(figures_dir, "filtering_funnel.png"), dpi=dpi, also_pdf=also_pdf)
    if p_fun:
        manifest["summary"]["filtering_funnel"] = os.path.relpath(p_fun, figures_dir)

    p_conc = plot_caller_concordance(metrics, os.path.join(figures_dir, "caller_concordance.png"), dpi=dpi, also_pdf=also_pdf)
    if p_conc:
        manifest["summary"]["caller_concordance"] = os.path.relpath(p_conc, figures_dir)

    p_dist = plot_cnv_distributions(all_df, metrics, os.path.join(figures_dir, "cnv_distributions.png"), dpi=dpi, also_pdf=also_pdf)
    if p_dist:
        manifest["summary"]["cnv_distributions"] = os.path.relpath(p_dist, figures_dir)

    p_land = plot_genome_landscape(all_df, metrics, os.path.join(figures_dir, "genome_landscape.png"), dpi=dpi, also_pdf=also_pdf)
    if p_land:
        manifest["summary"]["genome_landscape"] = os.path.relpath(p_land, figures_dir)

    p_pheno = plot_phenotype_burden(metrics, os.path.join(figures_dir, "phenotype_burden.png"), dpi=dpi, also_pdf=also_pdf)
    if p_pheno:
        manifest["summary"]["phenotype_burden"] = os.path.relpath(p_pheno, figures_dir)

    p_rec_hm = plot_recurrent_heatmap(metrics, os.path.join(figures_dir, "recurrent_heatmap.png"), dpi=dpi, also_pdf=also_pdf)
    if p_rec_hm:
        manifest["summary"]["recurrent_heatmap"] = os.path.relpath(p_rec_hm, figures_dir)

    # 2. Per-sample karyograms & regional evidence plots (parallelized across samples)
    gene_annotator = GeneAnnotator(abs_path, genome_build=run_info.get("genome_build", "hg38"), is_human=is_human)
    _WORKER_CTX.clear()
    _WORKER_CTX.update({
        "workdir": workdir,
        "figures_dir": figures_dir,
        "metrics": metrics,
        "all_df": all_df,
        "control_name": control_name,
        "chrom_len_map": chrom_len_map,
        "gene_annotator": gene_annotator,
        "is_human": is_human,
        "include_baf": include_baf,
        "top_n_plots": top_n_plots,
        "dpi": dpi,
        "also_pdf": also_pdf,
        "gatk_snp": gatk_snp,
    })

    samples_list = list(run_info["samples"])
    n_workers = max(1, min(int(threads), len(samples_list)))
    os.makedirs(os.path.join(figures_dir, "karyograms"), exist_ok=True)
    os.makedirs(os.path.join(figures_dir, "regional"), exist_ok=True)

    karyo_all = {}
    reg_all = {}
    if n_workers <= 1 or len(samples_list) <= 2:
        k_part, r_part = _render_sample_batch(samples_list)
        karyo_all.update(k_part)
        reg_all.update(r_part)
    else:
        # Partition samples into balanced chunks across worker processes
        chunks = [samples_list[i::n_workers] for i in range(n_workers)]
        chunks = [c for c in chunks if c]
        with ProcessPoolExecutor(max_workers=len(chunks)) as pool:
            futures = [pool.submit(_render_sample_batch, ch) for ch in chunks]
            for fut in as_completed(futures):
                k_part, r_part = fut.result()
                karyo_all.update(k_part)
                reg_all.update(r_part)

    # Preserve canonical sample ordering in manifest
    for s in samples_list:
        if s in karyo_all:
            manifest["karyograms"][s] = karyo_all[s]
        if s in reg_all:
            manifest["regional"][s] = reg_all[s]
            for rec_meta in reg_all[s]:
                manifest["regional_by_key"][rec_meta["key"]] = rec_meta

    # 3. Recurrent regional overlays
    rec_cnvs = metrics.get("recurrent_cnvs", [])[:top_n_recurrent]
    if rec_cnvs:
        bam_reader = BamDepthReader(workdir)
        try:
            for r_item in rec_cnvs:
                chrom, start, end, cnv_type = r_item["chrom"], int(r_item["start"]), int(r_item["end"]), r_item["cnv_type"]
                fname = f"{chrom}_{start}_{end}_{cnv_type}.png"
                out_r = os.path.join(figures_dir, "regional", "recurrent", fname)
                plot_recurrent_regional(
                    rec_row=r_item,
                    control_name=control_name,
                    bam_reader=bam_reader,
                    gene_annotator=gene_annotator,
                    chrom_len_map=chrom_len_map,
                    is_human=is_human,
                    out_png=out_r,
                    dpi=dpi,
                    also_pdf=also_pdf,
                )
                manifest["recurrent_regional"].append({
                    "chrom": chrom,
                    "start": start,
                    "end": end,
                    "size_bp": end - start,
                    "cn": int(r_item["cn"]),
                    "cnv_type": cnv_type,
                    "sampleNum": int(r_item["sampleNum"]),
                    "samples": r_item["samples"],
                    "pathogenicity": r_item.get("pathogenicity", ""),
                    "dosageGene": r_item.get("dosageGene", ""),
                    "image": os.path.relpath(out_r, figures_dir),
                })
        finally:
            bam_reader.close()

    manifest_path = os.path.join(figures_dir, "figures_manifest.json")
    with open(manifest_path, "w") as f:
        json.dump(manifest, f, indent=2)
    return manifest


def _main_cli():
    parser = argparse.ArgumentParser(description="Generate CNVPipe bulk WGS report figures.")
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--metrics", required=True)
    parser.add_argument("--all-cnvs", required=True)
    parser.add_argument("--figures-dir", default="res/report/figures")
    parser.add_argument("--abs-path", default="")
    parser.add_argument("--top-n-plots", type=int, default=10)
    parser.add_argument("--top-n-recurrent", type=int, default=15)
    parser.add_argument("--dpi", type=int, default=200)
    parser.add_argument("--plot-format", default="png", choices=["png", "pdf"])
    parser.add_argument("--no-baf", action="store_true")
    parser.add_argument("--gatk-snp", action="store_true")
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()

    generate_all_figures(
        workdir=args.workdir,
        metrics_json=args.metrics,
        all_cnvs_tsv=args.all_cnvs,
        figures_dir=args.figures_dir,
        abs_path=args.abs_path,
        top_n_plots=args.top_n_plots,
        top_n_recurrent=args.top_n_recurrent,
        dpi=args.dpi,
        plot_format=args.plot_format,
        include_baf=not args.no_baf,
        gatk_snp=args.gatk_snp,
        threads=args.threads,
    )


if __name__ == "__main__":
    if "snakemake" in globals():
        sm = globals()["snakemake"]
        p = sm.params
        generate_all_figures(
            workdir=".",
            metrics_json=sm.input.metrics,
            all_cnvs_tsv=sm.input.all_cnvs,
            figures_dir=os.path.dirname(sm.output.manifest),
            abs_path=str(p.abs_path),
            top_n_plots=int(p.top_n_plots),
            top_n_recurrent=int(p.top_n_recurrent),
            dpi=int(p.dpi),
            plot_format=str(p.plot_format),
            include_baf=bool(p.include_baf),
            gatk_snp=bool(p.gatk_snp),
            threads=int(getattr(sm, "threads", 4)),
        )
    else:
        _main_cli()
