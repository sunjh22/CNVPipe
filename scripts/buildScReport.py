#!/usr/bin/env python3
"""Assemble the self-contained interactive CNVPipe Single-Cell DNA-seq HTML report."""

import argparse
import base64
import json
import os

from jinja2 import Environment, FileSystemLoader, select_autoescape
import pandas as pd


def _encode_image(path, report_dir, embed=True):
    """Return either a base64 data URI (offline portable) or relative path."""
    if not path or not os.path.isfile(path):
        return ""
    if embed:
        with open(path, "rb") as f:
            b64 = base64.b64encode(f.read()).decode("ascii")
        return f"data:image/png;base64,{b64}"
    return os.path.relpath(path, report_dir).replace(os.sep, "/")


def _safe_json(obj):
    """JSON-serialize safely for embedding inside an HTML <script> tag."""
    return json.dumps(obj, ensure_ascii=False).replace("</", "<\\/")


def _to_num(val, cast=float, default=None):
    if val in ("", None, "nan", "NaN", "None"):
        return default
    try:
        v = float(val)
        if pd.isna(v):
            return default
        return cast(v)
    except (TypeError, ValueError):
        return default


def build_sc_report(
    metrics_json,
    cell_summary_tsv,
    clone_summary_tsv,
    segments_summary_tsv,
    manifest_json,
    template_path,
    output_html,
    embed_images="auto",
    max_auto_embed=80,
):
    with open(metrics_json, "r") as f:
        metrics = json.load(f)
    with open(manifest_json, "r") as f:
        manifest = json.load(f)

    figures_dir = os.path.dirname(os.path.abspath(manifest_json))
    report_dir = os.path.dirname(os.path.abspath(output_html))
    os.makedirs(report_dir, exist_ok=True)

    n_imgs = len(manifest.get("summary", {})) + len(manifest.get("profiles", []))
    if embed_images == "auto":
        do_embed = n_imgs <= max_auto_embed
    else:
        do_embed = bool(embed_images)

    summary_imgs = {}
    for key, rel in manifest.get("summary", {}).items():
        summary_imgs[key] = _encode_image(os.path.join(figures_dir, rel), report_dir, embed=do_embed)

    profile_items = []
    profile_cells_set = set()
    for it in manifest.get("profiles", []):
        rec = dict(it)
        rec["img_src"] = _encode_image(os.path.join(figures_dir, it["image"]), report_dir, embed=do_embed)
        profile_items.append(rec)
        profile_cells_set.add(str(rec["cell"]))

    # Load cell summary rows for interactive table
    cell_rows = []
    if cell_summary_tsv and os.path.isfile(cell_summary_tsv):
        df_cells = pd.read_csv(cell_summary_tsv, sep="\t", dtype=str, keep_default_na=False)
        for _, r in df_cells.iterrows():
            cid = str(r.get("cell", ""))
            qc_pass = str(r.get("qc_pass", "")).strip().lower() == "true"
            cell_rows.append({
                "cell": cid,
                "qc_pass": qc_pass,
                "clone": str(r.get("clone", "")),
                "clone_tag": str(r.get("clone_tag", "")),
                "total_reads": _to_num(r.get("total_reads"), int, 0),
                "median_bin_count": _to_num(r.get("median_bin_count"), lambda x: round(x, 1), 0.0),
                "ploidy": _to_num(r.get("ploidy"), lambda x: round(x, 2), None),
                "ploidy_sse": _to_num(r.get("ploidy_sse"), lambda x: round(x, 1), None),
                "mapd": _to_num(r.get("mapd"), lambda x: round(x, 3), None),
                "mean_cn": _to_num(r.get("mean_cn"), lambda x: round(x, 2), None),
                "fga_diploid": _to_num(r.get("fga_diploid"), lambda x: round(x, 1), None),
                "pct_gain": _to_num(r.get("pct_gain"), lambda x: round(x, 1), None),
                "pct_loss": _to_num(r.get("pct_loss"), lambda x: round(x, 1), None),
                "aneuploidy_score": _to_num(r.get("aneuploidy_score"), lambda x: round(x, 3), None),
                "n_breakpoints": _to_num(r.get("n_breakpoints"), int, None),
                "q30_rate": _to_num(r.get("q30_rate"), lambda x: round(x, 1), None),
                "meta_group": str(r.get("meta_group", "")),
                "has_profile": cid in profile_cells_set,
            })

    # Load subclone consensus segments
    segment_rows = []
    if segments_summary_tsv and os.path.isfile(segments_summary_tsv):
        df_seg = pd.read_csv(segments_summary_tsv, sep="\t", dtype=str, keep_default_na=False)
        for _, r in df_seg.iterrows():
            segment_rows.append({
                "clone": str(r.get("clone", "")),
                "clone_tag": str(r.get("clone_tag", "")),
                "chrom": str(r.get("chrom", "")),
                "start": _to_num(r.get("start"), int, 0),
                "end": _to_num(r.get("end"), int, 0),
                "size_mb": _to_num(r.get("size_mb"), lambda x: round(x, 2), 0.0),
                "n_bins": _to_num(r.get("n_bins"), int, 0),
                "consensus_cn": _to_num(r.get("consensus_cn"), int, 2),
                "alteration": str(r.get("alteration", "")),
                "pct_cells": _to_num(r.get("pct_cells"), lambda x: round(x, 1), 0.0),
            })

    # Relative path for downloadable static artifacts
    extra_links = {
        "heatmap_pdf": (
            os.path.relpath(os.path.join(figures_dir, "sc_heatmap.pdf"), report_dir).replace(os.sep, "/")
            if os.path.isfile(os.path.join(figures_dir, "sc_heatmap.pdf")) else ""
        ),
        "tree_pdf": (
            os.path.relpath(os.path.join(figures_dir, "sc_tree.pdf"), report_dir).replace(os.sep, "/")
            if os.path.isfile(os.path.join(figures_dir, "sc_tree.pdf")) else ""
        ),
        "tree_nwk": (
            os.path.relpath(os.path.join(os.path.dirname(os.path.abspath(metrics_json)), "sc_clonal_tree.nwk"), report_dir).replace(os.sep, "/")
            if os.path.isfile(os.path.join(os.path.dirname(os.path.abspath(metrics_json)), "sc_clonal_tree.nwk")) else ""
        ),
    }

    env = Environment(
        loader=FileSystemLoader(os.path.dirname(os.path.abspath(template_path))),
        autoescape=select_autoescape(["html", "xml"]),
    )
    tpl = env.get_template(os.path.basename(template_path))

    rendered = tpl.render(
        run_info=metrics["run_info"],
        kpi=metrics["kpi"],
        clones=metrics.get("clones", []),
        clone_colors=metrics.get("clone_colors", {}),
        summary_imgs=summary_imgs,
        profiles=profile_items,
        extra_links=extra_links,
        cells_json=_safe_json(cell_rows),
        segments_json=_safe_json(segment_rows),
        profiles_json=_safe_json(profile_items),
        clone_colors_json=_safe_json(metrics.get("clone_colors", {})),
    )

    with open(output_html, "w", encoding="utf-8") as f:
        f.write(rendered)
    return output_html


def _main_cli():
    parser = argparse.ArgumentParser(description="Build self-contained CNVPipe single-cell HTML report.")
    parser.add_argument("--metrics", required=True)
    parser.add_argument("--cell-summary", required=True)
    parser.add_argument("--clone-summary", required=True)
    parser.add_argument("--segments-summary", required=True)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--template", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--no-embed", action="store_true", help="Link relative figure paths instead of inline base64")
    args = parser.parse_args()

    build_sc_report(
        metrics_json=args.metrics,
        cell_summary_tsv=args.cell_summary,
        clone_summary_tsv=args.clone_summary,
        segments_summary_tsv=args.segments_summary,
        manifest_json=args.manifest,
        template_path=args.template,
        output_html=args.output,
        embed_images=False if args.no_embed else "auto",
    )


if __name__ == "__main__":
    if "snakemake" in globals():
        sm = globals()["snakemake"]
        build_sc_report(
            metrics_json=sm.input.metrics,
            cell_summary_tsv=sm.input.cell_summary,
            clone_summary_tsv=sm.input.clone_summary,
            segments_summary_tsv=sm.input.segments_summary,
            manifest_json=sm.input.manifest,
            template_path=str(sm.params.template),
            output_html=sm.output.html,
        )
    else:
        _main_cli()
