#!/usr/bin/env python3
"""Build the XAVIER final report gateway page.

Writes ``index.html`` beside the rendered reports, copies the MultiQC report,
logo, stylesheet and download files next to it, and optionally zips the folder.

Example:
    python3 build_report_gateway.py \\
        --output-index final_report/index.html \\
        --qc-report final_report/qc_report.html \\
        --somatic-report final_report/somatic_report.html \\
        --multiqc-report QC/finalQC/MultiQC_Report.html \\
        --qc-metrics final_report/data/qc_metrics.csv \\
        --config config.json --pairs pairs.tsv \\
        --tn-mode paired --callers mutect2,strelka \\
        --template workflow/scripts/templates/report_gateway.html \\
        --stylesheet workflow/scripts/templates/report_gateway.css \\
        --logo resources/xavier_logo.png \\
        --zip-dir .
"""

import argparse
import csv
import datetime
import json
import os
import re
import shutil
from html import escape
from typing import Dict, List, Optional, Sequence, Tuple

REPORTS = [
    {
        "key": "qc",
        "arg": "qc_report",
        "dest": "qc_report.html",
        "title": "QC Report",
        "desc": "Per-sample yield, read quality, mapping, duplication and target coverage.",
    },
    {
        "key": "somatic",
        "arg": "somatic_report",
        "dest": "somatic_report.html",
        "title": "Somatic Variant Report",
        "desc": "Cohort summary of merged somatic calls, caller agreement and oncoplots.",
    },
    {
        "key": "multiqc",
        "arg": "multiqc_report",
        "dest": "multiqc_report.html",
        "title": "MultiQC Report",
        "desc": "Output of the individual QC tools, aggregated by MultiQC.",
    },
]

INTRO_TEXT = (
    "XAVIER (eXome Analysis and Variant explorER) calls germline and somatic "
    "variants from whole-exome sequencing data. This page links the reports "
    "produced for this run."
)


def place_file(src: str, dst: str) -> None:
    """Copy ``src`` to ``dst`` unless they are already the same file."""
    if not os.path.isfile(src):
        raise FileNotFoundError(f"Gateway input not found: {src}")
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    if os.path.realpath(src) != os.path.realpath(dst):
        shutil.copy2(src, dst)


def read_qc_metrics(path: str) -> List[Dict[str, str]]:
    """Read the QC metrics CSV and check the columns the summary needs."""
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        missing = {"Sample", "Type", "Paired with"} - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path}: missing columns: {', '.join(sorted(missing))}")
        rows = list(reader)
    return rows


def metric_card(label: str, value: object) -> str:
    """Return one summary metric card."""
    return (
        '<div class="metric-card">'
        '<div class="metric-label">{}</div>'
        '<div class="metric-value">{}</div>'
        "</div>"
    ).format(escape(label), escape(str(value)))


def build_sample_summary_html(rows: Sequence[Dict[str, str]]) -> str:
    """Summarise sample types and list tumor-normal pairs."""
    counts = {
        sample_type: sum(1 for row in rows if row["Type"] == sample_type)
        for sample_type in ("Tumor", "Normal", "Unpaired")
    }
    pairs = [
        (row["Sample"], row["Paired with"])
        for row in rows
        if row["Type"] == "Tumor" and row["Paired with"]
    ]
    cards = [
        metric_card("Total samples", len(rows)),
        metric_card("Tumor", counts["Tumor"]),
        metric_card("Normal", counts["Normal"]),
    ]
    if counts["Unpaired"]:
        cards.append(metric_card("Unpaired", counts["Unpaired"]))
    cards.append(metric_card("Tumor-normal pairs", len(pairs)))
    html = '<div class="summary-grid">{}</div>'.format("".join(cards))
    if pairs:
        items = "".join(
            '<li class="chip-item"><span>{}</span><span class="chip-count">{}</span></li>'.format(
                escape(tumor), escape(normal)
            )
            for tumor, normal in pairs
        )
        html += (
            '<div class="summary-breakdowns"><div class="breakdown-card">'
            "<h3>Tumor-normal pairs (tumor, normal)</h3>"
            '<ul class="chip-list">{}</ul>'
            "</div></div>"
        ).format(items)
    return html


def build_run_context_html(
    config: Dict[str, Dict[str, str]], tn_mode: str, callers: Sequence[str]
) -> str:
    """Describe the run: version, genome, mode, callers and targets."""
    project = config.get("project", {})
    targets = config.get("input_params", {}).get("EXOME_TARGETS", "")
    lines = [
        "Pipeline version: {}".format(project.get("version", "unknown")),
        "Genome: {}".format(project.get("annotation", "unknown")),
        "Tumor-normal mode: {}".format(tn_mode),
        "Somatic callers: {}".format(", ".join(callers)),
        "Targets BED: {}".format(os.path.basename(targets) or "unknown"),
        "Report built: {}".format(
            datetime.datetime.now().astimezone().strftime("%Y-%m-%d %H:%M UTC%z")
        ),
    ]
    template = (
        '<p class="sub">Run details</p><pre class="hero-code"><code>{}</code></pre>'
    )
    return template.format(escape("\n".join(lines)))


def build_download_buttons_html(downloads: Sequence[Tuple[str, str]]) -> str:
    """Return download buttons for (label, href) pairs."""
    buttons = "".join(
        '<a class="download-btn" href="{}" download><span>{}</span></a>'.format(
            escape(href, quote=True), escape(label)
        )
        for label, href in downloads
    )
    return '<div class="download-actions" id="downloads">{}</div>'.format(buttons)


def build_nav_dropdown(entries: Sequence[Dict[str, str]]) -> str:
    """Return the report links for the top navigation dropdown."""
    return "\n".join(
        '<a class="menu-item" href="{href}" data-report="{key}" data-title="{title}">{title}</a>'.format(
            href=escape(entry["dest"], quote=True),
            key=escape(entry["key"], quote=True),
            title=escape(entry["title"]),
        )
        for entry in entries
    )


def build_cards(entries: Sequence[Dict[str, str]]) -> str:
    """Return one report card per report."""
    return "\n".join(
        (
            '<a class="report-card" href="{href}" data-report="{key}" data-title="{title}">'
            "<h3>{title}</h3>"
            "<p>{desc}</p>"
            '<span class="status status-ok">Available</span>'
            "</a>"
        ).format(
            href=escape(entry["dest"], quote=True),
            key=escape(entry["key"], quote=True),
            title=escape(entry["title"]),
            desc=escape(entry["desc"]),
        )
        for entry in entries
    )


def render_gateway_html(template: str, replacements: Dict[str, str]) -> str:
    """Fill the template and fail if any placeholder is left unfilled."""
    html = template
    for token, value in replacements.items():
        html = html.replace(token, value)
    leftover = sorted(set(re.findall(r"__[A-Z_]+__", html)))
    if leftover:
        raise ValueError(f"Unfilled gateway template tokens: {', '.join(leftover)}")
    return html


def zip_final_report(outdir: str, zip_dir: str) -> str:
    """Zip the report folder as final_report_<timestamp>.zip in ``zip_dir``.

    ``zip_dir`` must be outside the report folder, or the archive would
    include itself and grow without limit.
    """
    report_dir, target_dir = os.path.realpath(outdir), os.path.realpath(zip_dir)
    if os.path.commonpath([report_dir, target_dir]) == report_dir:
        raise ValueError(
            f"--zip-dir must be outside the report folder {outdir}: {zip_dir}"
        )
    timestamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    stem = os.path.join(zip_dir, "final_report_{}".format(timestamp))
    archive = shutil.make_archive(
        stem,
        "zip",
        root_dir=os.path.dirname(outdir),
        base_dir=os.path.basename(outdir),
    )
    return archive


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output-index", required=True, help="Path of index.html")
    for report in REPORTS:
        parser.add_argument(
            "--" + report["arg"].replace("_", "-"),
            required=True,
            help="{} HTML file".format(report["title"]),
        )
    parser.add_argument("--qc-metrics", required=True, help="QC metrics CSV")
    parser.add_argument("--config", required=True, help="Run config.json")
    parser.add_argument("--pairs", default="", help="Pairs file, if one was used")
    parser.add_argument("--tn-mode", required=True, help="paired or tumor_only")
    parser.add_argument("--callers", required=True, help="Comma-separated callers")
    parser.add_argument("--template", required=True, help="Gateway HTML template")
    parser.add_argument("--stylesheet", required=True, help="Gateway CSS file")
    parser.add_argument("--logo", required=True, help="Logo image")
    parser.add_argument(
        "--zip-dir", default="", help="Write final_report_<timestamp>.zip here"
    )
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> None:
    """Build the gateway page and its supporting files."""
    args = parse_args(argv)
    out_index = os.path.abspath(args.output_index)
    outdir = os.path.dirname(out_index)

    for report in REPORTS:
        place_file(getattr(args, report["arg"]), os.path.join(outdir, report["dest"]))

    logo_name = os.path.basename(args.logo)
    style_name = os.path.basename(args.stylesheet)
    place_file(args.logo, os.path.join(outdir, "assets", logo_name))
    place_file(args.stylesheet, os.path.join(outdir, "assets", style_name))

    place_file(args.qc_metrics, os.path.join(outdir, "data", "qc_metrics.csv"))
    place_file(args.config, os.path.join(outdir, "data", "config.json"))
    downloads = [
        ("Download run config", "data/config.json"),
        ("Download QC metrics", "data/qc_metrics.csv"),
    ]
    if args.pairs:
        place_file(args.pairs, os.path.join(outdir, "data", "pairs.tsv"))
        downloads.append(("Download pairs file", "data/pairs.tsv"))

    with open(args.config, encoding="utf-8") as handle:
        config = json.load(handle)
    with open(args.template, encoding="utf-8") as handle:
        template = handle.read()
    callers = [name for name in args.callers.split(",") if name]

    html = render_gateway_html(
        template,
        {
            "__STYLE_HREF__": escape("assets/" + style_name, quote=True),
            "__LOGO_HREF__": escape("assets/" + logo_name, quote=True),
            "__NAV_DROPDOWN__": build_nav_dropdown(REPORTS),
            "__INTRO_TEXT__": escape(INTRO_TEXT),
            "__RUN_CONTEXT_HTML__": build_run_context_html(
                config, args.tn_mode, callers
            ),
            "__DOWNLOAD_BUTTONS_HTML__": build_download_buttons_html(downloads),
            "__CARDS_HTML__": build_cards(REPORTS),
            "__SAMPLE_SUMMARY_HTML__": build_sample_summary_html(
                read_qc_metrics(args.qc_metrics)
            ),
        },
    )
    with open(out_index, "w", encoding="utf-8") as handle:
        handle.write(html)
    print(f"Gateway written: {out_index}")

    if args.zip_dir:
        print(f"Archive written: {zip_final_report(outdir, args.zip_dir)}")


if __name__ == "__main__":
    main()
