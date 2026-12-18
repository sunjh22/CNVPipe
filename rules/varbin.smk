# =================================================================================================
#     Single-cell: Count reads, segment, integrate integer copy number, and build HTML report
# =================================================================================================

_sc_report_cfg = config.get("params", {}).get("report", {})
_sc_bam_input = bool(config["params"].get("bam-input", False))


def _get_sc_fastp_jsons():
    if _sc_bam_input:
        return []
    return [
        f"cleaned/{s}-se-fastp.json" if is_single_end(s) else f"cleaned/{s}-pe-fastp.json"
        for s in config["global"]["sample-names"]
    ]


rule counts:
    input:
        bam = "mapped/{sample}.bam",
        bai = "mapped/{sample}.bam.bai",
    output:
        counts = "counts/{sample}.varbin.txt",
        stats = "counts/{sample}.stats.txt",
    params:
        absPath = config['params']['absPath'],
        boundary = config['data']['bin-boundary'],
    conda:
        "../envs/pysam.yaml"
    shell:
        "python {params.absPath}/scripts/countReads.py {input.bam} {params.boundary} {output.counts} {output.stats}"

rule segment:
    input:
        rules.counts.output.counts,
    output:
        cna = "segment/{sample}.cna.txt",
        ploidy = "segment/{sample}.ploidy.txt",
    params:
        absPath = config['params']['absPath'],
        boundary = config['data']['bin-boundary'],
        ploidy = config['params'].get('ploidy', '2'),
        badBins = config['data'].get('bad-bins', ''),
    log:
        "logs/segment/{sample}.rscript.log"
    conda:
        "../envs/pysam.yaml"
    shell:
        "Rscript {params.absPath}/scripts/cbs.plot.r {params.boundary} {input} {output.cna} "
        "{output.ploidy} \"{params.ploidy}\" \"{params.badBins}\" 1>{log} 2>&1"

rule integrate:
    input:
        cna = expand("segment/{sample}.cna.txt", sample = config['global']['sample-names']),
        stats = expand("counts/{sample}.stats.txt", sample = config['global']['sample-names']),
    output:
        "cnaMatrix.txt",
    params:
        min_reads = float(_sc_report_cfg.get("sc-min-reads", 700000)),
        min_median_count = float(_sc_report_cfg.get("sc-min-median-count", 35)),
    script:
        "../scripts/cnaIntegrate.py"


rule plot_sc_report:
    input:
        cna_matrix = rules.integrate.output[0],
        cna_files = expand("segment/{sample}.cna.txt", sample = config["global"]["sample-names"]),
        stats = expand("counts/{sample}.stats.txt", sample = config["global"]["sample-names"]),
        ploidy = expand("segment/{sample}.ploidy.txt", sample = config["global"]["sample-names"]),
        fastp_jsons = _get_sc_fastp_jsons(),
        phenotype = [config["data"]["phenotype"]] if config["data"].get("phenotype") else [],
    output:
        metrics = "res/report/tables/sc_metrics.json",
        cell_summary = "res/report/tables/sc_cell_summary.tsv",
        clone_summary = "res/report/tables/sc_clone_summary.tsv",
        segments_summary = "res/report/tables/sc_segments_summary.tsv",
        manifest = "res/report/figures/sc_figures_manifest.json",
    params:
        species = config["params"]["species"],
        genome_build = config.get("params", {}).get("genome-build", "hg38"),
        ploidy_setting = str(config["params"].get("ploidy", "2")),
        bin_size = int(config["params"].get("binSize", 220000)),
        bam_input = _sc_bam_input,
        min_reads = float(_sc_report_cfg.get("sc-min-reads", 700000)),
        min_median_count = float(_sc_report_cfg.get("sc-min-median-count", 35)),
        profile_cells = int(_sc_report_cfg.get("sc-profile-cells", 12)),
        n_clusters = int(_sc_report_cfg.get("sc-clusters", 0)),
        dpi = int(_sc_report_cfg.get("dpi", 200)),
        plot_format = str(_sc_report_cfg.get("plot-format", "png")),
        phenotype = config["data"].get("phenotype", ""),
    threads:
        int(_sc_report_cfg.get("threads", 4))
    log:
        "logs/report/plot_sc_report.log"
    conda:
        "../envs/report_builder.yaml"
    script:
        "../scripts/plotSingleCell.py"


rule build_sc_report:
    input:
        metrics = rules.plot_sc_report.output.metrics,
        cell_summary = rules.plot_sc_report.output.cell_summary,
        clone_summary = rules.plot_sc_report.output.clone_summary,
        segments_summary = rules.plot_sc_report.output.segments_summary,
        manifest = rules.plot_sc_report.output.manifest,
    output:
        html = report(
            "res/report/CNVPipe_sc_report.html",
            caption="../report/scReport.rst",
            category="CNVPipe Single-Cell Report",
        ),
    params:
        template = os.path.join(config["params"]["absPath"], "report", "templates", "sc_report.html"),
    log:
        "logs/report/build_sc_report.log"
    conda:
        "../envs/report_builder.yaml"
    script:
        "../scripts/buildScReport.py"
