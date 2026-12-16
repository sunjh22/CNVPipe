#!/usr/bin/env python3
"""Assemble the self-contained interactive CNVPipe Bulk WGS HTML report."""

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


def build_report(
    metrics_json,
    all_cnvs_tsv,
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

    # Count total images to decide auto-embedding threshold
    n_imgs = (
        len(manifest.get("summary", {}))
        + len(manifest.get("karyograms", {}))
        + sum(len(v) for v in manifest.get("regional", {}).values())
        + len(manifest.get("recurrent_regional", []))
    )
    if embed_images == "auto":
        do_embed = n_imgs <= max_auto_embed
    else:
        do_embed = bool(embed_images)

    # Resolve summary images
    summary_imgs = {}
    for key, rel in manifest.get("summary", {}).items():
        summary_imgs[key] = _encode_image(os.path.join(figures_dir, rel), report_dir, embed=do_embed)

    # Resolve karyogram images
    karyogram_imgs = {}
    for sample, rel in manifest.get("karyograms", {}).items():
        karyogram_imgs[sample] = _encode_image(os.path.join(figures_dir, rel), report_dir, embed=do_embed)

    # Resolve per-sample regional plots (+ optional samplot toggle)
    regional_plots = {}
    regional_by_key = {}
    total_regional_plots = 0
    for sample, items in manifest.get("regional", {}).items():
        out_items = []
        for it in items:
            rec = dict(it)
            rec["img_src"] = _encode_image(os.path.join(figures_dir, it["image"]), report_dir, embed=do_embed)
            sp_rel = it.get("samplot_image")
            if sp_rel:
                sp_abs = os.path.join(report_dir, sp_rel)
                rec["samplot_src"] = _encode_image(sp_abs, report_dir, embed=do_embed) if os.path.isfile(sp_abs) else ""
            else:
                rec["samplot_src"] = ""
            out_items.append(rec)
            regional_by_key[rec["key"]] = rec
            total_regional_plots += 1
        regional_plots[sample] = out_items

    # Resolve recurrent regional plots
    recurrent_regional = []
    for rr in manifest.get("recurrent_regional", []):
        rec = dict(rr)
        rec["img_src"] = _encode_image(os.path.join(figures_dir, rr["image"]), report_dir, embed=do_embed)
        recurrent_regional.append(rec)

    # Load annotated CNVs for interactive explorer
    pheno_cols = metrics["run_info"].get("phenotype_cols", [])
    pheno_group_col = (
        metrics["phenotype_summary"][0]["group_col"]
        if metrics.get("phenotype_summary")
        else (pheno_cols[0] if pheno_cols else "")
    )
    cnv_rows = []
    if os.path.isfile(all_cnvs_tsv):
        df = pd.read_csv(all_cnvs_tsv, sep="\t", dtype=str, keep_default_na=False)
        for _, row in df.iterrows():
            def _num(col, cast=float, default=None):
                v = row.get(col, "")
                if v in ("", "nan", "NaN", "None"):
                    return default
                try:
                    return cast(float(v))
                except ValueError:
                    return default

            rec = {
                "sample": str(row.get("sample", "")),
                "chrom": str(row.get("chrom", "")),
                "start": _num("start", int, 0),
                "end": _num("end", int, 0),
                "size_bp": _num("size_bp", int, 0),
                "cn": _num("cn", int, 0),
                "cnv_type": str(row.get("cnv_type", "")),
                "tools": str(row.get("tools", "")),
                "toolNum": _num("toolNum", int, 0),
                "AS": _num("AS", lambda x: round(x, 1), None),
                "DS": _num("DS", int, None),
                "GS": _num("GS", int, None),
                "MS": _num("MS", int, None),
                "NS": _num("NS", int, None),
                "pathogenicity": str(row.get("pathogenicity", "N/A")),
                "PS": str(row.get("PS", "")),
                "dosageGene": str(row.get("dosageGene", "")),
                "overall_score": _num("overall_score", lambda x: round(x, 3), 0.0),
                "priority": str(row.get("priority", "*")),
            }
            if pheno_group_col:
                rec["pheno_group"] = str(row.get(pheno_group_col, "")) or "Unassigned"
            cnv_rows.append(rec)

    env = Environment(
        loader=FileSystemLoader(os.path.dirname(os.path.abspath(template_path))),
        autoescape=select_autoescape(["html", "xml"]),
    )
    tpl = env.get_template(os.path.basename(template_path))

    rendered = tpl.render(
        run_info=metrics["run_info"],
        kpi=metrics["kpi"],
        chrom_sizes=metrics.get("chrom_sizes", []),
        read_qc=metrics.get("read_qc", []),
        filtering_funnel=metrics.get("filtering_funnel", []),
        samples=metrics.get("samples", []),
        phenotype_summary=metrics.get("phenotype_summary", []),
        pheno_group_col=pheno_group_col,
        recurrent_cnvs=metrics.get("recurrent_cnvs", []),
        summary_imgs=summary_imgs,
        karyogram_imgs=karyogram_imgs,
        regional_plots=regional_plots,
        recurrent_regional=recurrent_regional,
        total_regional_plots=total_regional_plots,
        cnv_rows_json=_safe_json(cnv_rows),
        karyogram_imgs_json=_safe_json(karyogram_imgs),
        regional_plots_json=_safe_json(regional_plots),
        regional_by_key_json=_safe_json(regional_by_key),
    )

    with open(output_html, "w", encoding="utf-8") as f:
        f.write(rendered)
    return output_html


def _main_cli():
    parser = argparse.ArgumentParser(description="Build self-contained CNVPipe bulk WGS HTML report.")
    parser.add_argument("--metrics", required=True)
    parser.add_argument("--all-cnvs", required=True)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--template", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--no-embed", action="store_true", help="Link relative figure paths instead of inline base64")
    args = parser.parse_args()

    build_report(
        metrics_json=args.metrics,
        all_cnvs_tsv=args.all_cnvs,
        manifest_json=args.manifest,
        template_path=args.template,
        output_html=args.output,
        embed_images=False if args.no_embed else "auto",
    )


if __name__ == "__main__":
    if "snakemake" in globals():
        sm = globals()["snakemake"]
        build_report(
            metrics_json=sm.input.metrics,
            all_cnvs_tsv=sm.input.all_cnvs,
            manifest_json=sm.input.manifest,
            template_path=str(sm.params.template),
            output_html=sm.output.html,
        )
    else:
        _main_cli()
