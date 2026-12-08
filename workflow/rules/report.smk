# Final report rules: QC metrics table, QC report, somatic report and gateway.
# Every file a report reads is a declared input, so each rule runs as soon as
# its own inputs exist.
import json

output_final_report = os.path.join(BASEDIR, "final_report")
report_samples = sorted(samples)

# tumor -> normal (None when the tumor has no matched normal)
report_pairing = {
    tumor: (pairs_dict[tumor] if tn_mode == "paired" else None)
    for tumor in pairs_ids
}
report_pairs_file = pairs_file if os.path.isfile(str(pairs_file)) else []
report_callers = ",".join(sorted(caller_list))

report_rscripts = os.path.join("workflow", "scripts", "RScripts")
report_templates = os.path.join("workflow", "scripts", "templates")
report_css = os.path.join("resources", "theme_report.css")
report_scss = os.path.join("resources", "theme_no_webfont.scss")
report_logo = os.path.join("resources", "xavier_logo.png")

# Quarto needs writable cache and temp directories inside a read-only container.
report_quarto_env = (
    'export TMPDIR="$tmp" XDG_CACHE_HOME="$tmp/cache" XDG_DATA_HOME="$tmp/data"'
)


rule aggregate_qc_metrics:
    """
    Collect per-sample QC metrics from flagstat, Qualimap and BAM FastQC
    outputs, and count reads on target with samtools.
    @Input:
        Per-sample QC files, final BAMs with indexes, targets BED
    @Output:
        One CSV row per sample
    """
    input:
        flagstat = expand(os.path.join(output_qcdir, "{samples}.samtools_flagstat.txt"), samples=report_samples),
        qualimap = expand(os.path.join(output_qcdir, "{samples}", "genome_results.txt"), samples=report_samples),
        fastqc = expand(os.path.join(output_qcdir, "{samples}_fastqc.zip"), samples=report_samples),
        bam = expand(os.path.join(output_bamdir, "final_bams", "{samples}.bam"), samples=report_samples),
        bai = expand(os.path.join(output_bamdir, "final_bams", "{samples}.bai"), samples=report_samples),
        targets = os.path.join(output_qcdir, "exome_targets.bed"),
        script = os.path.join("workflow", "scripts", "aggregate_qc_metrics.py"),
    output:
        table = os.path.join(output_final_report, "data", "qc_metrics.csv"),
    params:
        rname = "aggregate_qc_metrics",
        samples = report_samples,
        pairing = json.dumps(report_pairing),
        qcdir = output_qcdir,
        bamdir = os.path.join(output_bamdir, "final_bams"),
    threads: 4
    container: config['images']['report']
    shell: """
    python3 {input.script} \\
        --samples {params.samples} \\
        --pairing {params.pairing:q} \\
        --qcdir {params.qcdir} \\
        --bamdir {params.bamdir} \\
        --targets {input.targets} \\
        --threads {threads} \\
        --output {output.table}
    """


rule render_qc_report:
    """
    Render the interactive QC report from the QC metrics table.
    @Input:
        QC metrics CSV, report template, styles and logo
    @Output:
        Self-contained QC report HTML
    """
    input:
        metrics = os.path.join(output_final_report, "data", "qc_metrics.csv"),
        render_script = os.path.join(report_rscripts, "render_qc_report.R"),
        render_utils = os.path.join(report_rscripts, "report_render_utils.R"),
        qmd = os.path.join(report_rscripts, "qc_report.qmd"),
        css = report_css,
        scss = report_scss,
        logo = report_logo,
    output:
        report = os.path.join(output_final_report, "qc_report.html"),
    params:
        rname = "render_qc_report",
        set_tmp = lambda w: set_tmp(),
        quarto_env = report_quarto_env,
    container: config['images']['report']
    shell: """
    {params.set_tmp}
    {params.quarto_env}
    Rscript {input.render_script} \\
        --metrics {input.metrics} \\
        --output {output.report} \\
        --qmd {input.qmd} \\
        --css {input.css} \\
        --scss {input.scss} \\
        --logo {input.logo}
    """


rule render_somatic_report:
    """
    Render the cohort somatic variant report from the merged-caller MAF.
    @Input:
        Merged cohort MAF, report template, oncoplot helpers, styles and logo
    @Output:
        Self-contained somatic report HTML
    """
    input:
        maf = os.path.join(output_somatic_snpindels, merge_outdir, "cohort_summary", "all_somatic_variants.maf"),
        render_script = os.path.join(report_rscripts, "render_somatic_report.R"),
        render_utils = os.path.join(report_rscripts, "report_render_utils.R"),
        qmd = os.path.join(report_rscripts, "somatic_report.qmd"),
        helpers = os.path.join(report_rscripts, "report_oncoplot_helpers.R"),
        css = report_css,
        scss = report_scss,
        logo = report_logo,
    output:
        report = os.path.join(output_final_report, "somatic_report.html"),
    params:
        rname = "render_somatic_report",
        callers = report_callers,
        genome = config['project']['annotation'],
        set_tmp = lambda w: set_tmp(),
        quarto_env = report_quarto_env,
    container: config['images']['report']
    shell: """
    {params.set_tmp}
    {params.quarto_env}
    Rscript {input.render_script} \\
        --maf {input.maf} \\
        --callers {params.callers} \\
        --genome {params.genome} \\
        --output {output.report} \\
        --qmd {input.qmd} \\
        --helpers {input.helpers} \\
        --css {input.css} \\
        --scss {input.scss} \\
        --logo {input.logo}
    """


rule build_report_gateway:
    """
    Build the gateway page that links the QC, somatic and MultiQC reports,
    and zip the final_report folder.
    @Input:
        Rendered reports, MultiQC report, QC metrics, run config, pairs file
    @Output:
        final_report/index.html (plus final_report_<timestamp>.zip, which is
        not a tracked output because its name changes on every build)
    """
    input:
        qc_report = os.path.join(output_final_report, "qc_report.html"),
        somatic_report = os.path.join(output_final_report, "somatic_report.html"),
        multiqc_report = os.path.join(output_qcdir, "finalQC", "MultiQC_Report.html"),
        qc_metrics = os.path.join(output_final_report, "data", "qc_metrics.csv"),
        run_config = os.path.join(BASEDIR, "config.json"),
        pairs = report_pairs_file,
        script = os.path.join("workflow", "scripts", "build_report_gateway.py"),
        template = os.path.join(report_templates, "report_gateway.html"),
        stylesheet = os.path.join(report_templates, "report_gateway.css"),
        logo = report_logo,
    output:
        index = os.path.join(output_final_report, "index.html"),
    params:
        rname = "build_report_gateway",
        tn_mode = tn_mode,
        callers = report_callers,
        pairs_arg = "--pairs {}".format(report_pairs_file) if report_pairs_file else "",
        zip_dir = BASEDIR,
    container: config['images']['report']
    shell: """
    python3 {input.script} \\
        --output-index {output.index} \\
        --qc-report {input.qc_report} \\
        --somatic-report {input.somatic_report} \\
        --multiqc-report {input.multiqc_report} \\
        --qc-metrics {input.qc_metrics} \\
        --config {input.run_config} \\
        {params.pairs_arg} \\
        --tn-mode {params.tn_mode} \\
        --callers {params.callers} \\
        --template {input.template} \\
        --stylesheet {input.stylesheet} \\
        --logo {input.logo} \\
        --zip-dir {params.zip_dir}
    """
