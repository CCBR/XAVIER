#!/usr/bin/env python3
"""Aggregate per-sample QC metrics for the XAVIER QC report.

Reads QC files that XAVIER already produces for each sample (samtools flagstat,
Qualimap bamqc and FastQC on the final BAM), counts reads on target with
samtools, and writes one CSV row per sample.

Example:
    python3 aggregate_qc_metrics.py \\
        --samples T_001 N_001 \\
        --pairing '{"T_001": "N_001"}' \\
        --qcdir QC \\
        --bamdir bams/final_bams \\
        --targets QC/exome_targets.bed \\
        --threads 4 \\
        --output final_report/data/qc_metrics.csv
"""

import argparse
import csv
import json
import re
import subprocess
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Dict, List, Optional, Sequence

HEADER = [
    "Sample",
    "Type",
    "Paired with",
    "Yield after trimming (Mb)",
    "% reads with mean Q >= 30",
    "Total reads",
    "Mapped reads",
    "% mapped",
    "% properly paired",
    "Duplicate reads",
    "% duplicates",
    "Mean target coverage",
    "% target >= 30x",
    "Median insert size",
    "% reads on target",
]

# flagstat description prefix -> key. Newer samtools also prints "primary ..."
# lines; those start with "primary" and so never match these prefixes.
FLAGSTAT_FIELDS = {
    "in total": "total",
    "secondary": "secondary",
    "supplementary": "supplementary",
    "duplicates": "duplicates",
    "mapped (": "mapped",
    "paired in sequencing": "paired",
    "properly paired": "properly_paired",
}

QUALIMAP_PATTERNS = {
    "mean_coverage": re.compile(r"mean coverageData = ([\d,.]+)X"),
    "pct_30x": re.compile(
        r"There is a ([\d.]+)% of reference with a coverageData >= 30X"
    ),
    "median_insert": re.compile(r"median insert size = ([\d,.]+)"),
}
QUALIMAP_REQUIRED = ("mean_coverage", "pct_30x")


def parse_flagstat(path: Path) -> Dict[str, int]:
    """Parse read counts from a samtools flagstat file.

    Each count is the sum of QC-passed and QC-failed reads.
    """
    counts: Dict[str, int] = {}
    line_re = re.compile(r"^(\d+) \+ (\d+) (.+)$")
    for line in Path(path).read_text().splitlines():
        match = line_re.match(line.strip())
        if match:
            for prefix, key in FLAGSTAT_FIELDS.items():
                if match.group(3).startswith(prefix) and key not in counts:
                    counts[key] = int(match.group(1)) + int(match.group(2))
    missing = sorted(set(FLAGSTAT_FIELDS.values()) - set(counts))
    if missing:
        raise ValueError(f"{path}: flagstat fields not found: {', '.join(missing)}")
    return counts


def parse_qualimap(path: Path) -> Dict[str, Optional[float]]:
    """Parse coverage and insert size from a Qualimap genome_results.txt file.

    Insert size is None for single-end data, where Qualimap does not report it.
    """
    text = Path(path).read_text()
    values: Dict[str, Optional[float]] = {}
    for key, pattern in QUALIMAP_PATTERNS.items():
        match = pattern.search(text)
        values[key] = float(match.group(1).replace(",", "")) if match else None
    missing = [key for key in QUALIMAP_REQUIRED if values[key] is None]
    if missing:
        raise ValueError(f"{path}: Qualimap fields not found: {', '.join(missing)}")
    return values


def read_fastqc_module(lines: Sequence[str], name: str) -> List[List[str]]:
    """Return the data rows of one FastQC module, without its header lines."""
    rows: List[List[str]] = []
    inside = False
    for line in lines:
        if line.startswith(">>END_MODULE"):
            inside = False
        elif line.startswith(">>"):
            inside = line[2:].split("\t")[0] == name
        elif inside and line and not line.startswith("#"):
            rows.append(line.split("\t"))
    return rows


def parse_fastqc_zip(path: Path) -> Dict[str, float]:
    """Parse yield and read quality from a FastQC zip archive.

    Yield sums the sequence length distribution, using the midpoint of binned
    lengths. Q30 is the share of reads whose mean quality is at least 30.
    """
    with zipfile.ZipFile(path) as archive:
        names = [n for n in archive.namelist() if n.endswith("fastqc_data.txt")]
        if not names:
            raise ValueError(f"{path}: fastqc_data.txt not found in archive")
        lines = archive.read(names[0]).decode("utf-8").splitlines()
    lengths = read_fastqc_module(lines, "Sequence Length Distribution")
    qualities = read_fastqc_module(lines, "Per sequence quality scores")
    if not lengths or not qualities:
        raise ValueError(
            f"{path}: FastQC modules 'Sequence Length Distribution' and "
            "'Per sequence quality scores' are both required"
        )
    bases = 0.0
    for row in lengths:
        bounds = [float(value) for value in row[0].split("-")]
        bases += float(row[1]) * sum(bounds) / len(bounds)
    reads = sum(float(row[1]) for row in qualities)
    reads_q30 = sum(float(row[1]) for row in qualities if float(row[0]) >= 30)
    return {"yield_mb": bases / 1e6, "pct_reads_q30": 100 * reads_q30 / reads}


def count_reads_on_target(bam: Path, targets: Path) -> int:
    """Count primary mapped reads that overlap a target interval.

    Uses the BAM index (-M) so each read is counted once even if it overlaps
    several intervals.
    """
    command = [
        "samtools", "view", "-c", "-F", "0x904", "-M", "-L", str(targets), str(bam)
    ]  # fmt: skip
    try:
        result = subprocess.run(command, check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as error:
        raise RuntimeError(
            f"samtools failed for {bam}: {error.stderr.strip()}"
        ) from error
    return int(result.stdout.strip())


def sample_roles(
    samples: Sequence[str], pairing: Dict[str, Optional[str]]
) -> Dict[str, Dict[str, str]]:
    """Label each sample Tumor, Normal or Unpaired from a tumor -> normal map."""
    tumors_by_normal: Dict[str, List[str]] = {}
    for tumor, normal in pairing.items():
        if normal:
            tumors_by_normal.setdefault(normal, []).append(tumor)
    roles: Dict[str, Dict[str, str]] = {}
    for sample in samples:
        if sample in pairing:
            roles[sample] = {"Type": "Tumor", "Paired with": pairing[sample] or ""}
        elif sample in tumors_by_normal:
            partners = ";".join(tumors_by_normal[sample])
            roles[sample] = {"Type": "Normal", "Paired with": partners}
        else:
            roles[sample] = {"Type": "Unpaired", "Paired with": ""}
    return roles


def percent(numerator: float, denominator: float) -> object:
    """Return a percentage rounded to 2 places, or "NA" for a zero denominator."""
    return round(100 * numerator / denominator, 2) if denominator else "NA"


def build_row(
    sample: str, role: Dict[str, str], qcdir: Path, bamdir: Path, targets: Path
) -> Dict[str, object]:
    """Collect every metric for one sample."""
    flagstat = parse_flagstat(qcdir / f"{sample}.samtools_flagstat.txt")
    qualimap = parse_qualimap(qcdir / sample / "genome_results.txt")
    fastqc = parse_fastqc_zip(qcdir / f"{sample}_fastqc.zip")
    on_target = count_reads_on_target(bamdir / f"{sample}.bam", targets)
    primary_mapped = (
        flagstat["mapped"] - flagstat["secondary"] - flagstat["supplementary"]
    )
    insert = qualimap["median_insert"]
    row: Dict[str, object] = {
        "Sample": sample,
        "Type": role["Type"],
        "Paired with": role["Paired with"],
        "Yield after trimming (Mb)": round(fastqc["yield_mb"], 2),
        "% reads with mean Q >= 30": round(fastqc["pct_reads_q30"], 2),
        "Total reads": flagstat["total"],
        "Mapped reads": flagstat["mapped"],
        "% mapped": percent(flagstat["mapped"], flagstat["total"]),
        "% properly paired": percent(flagstat["properly_paired"], flagstat["paired"]),
        "Duplicate reads": flagstat["duplicates"],
        "% duplicates": percent(flagstat["duplicates"], flagstat["total"]),
        "Mean target coverage": round(qualimap["mean_coverage"], 2),
        "% target >= 30x": qualimap["pct_30x"],
        "Median insert size": "NA" if insert is None else round(insert, 1),
        "% reads on target": percent(on_target, primary_mapped),
    }
    return row


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--samples", nargs="+", required=True, help="Sample names")
    parser.add_argument(
        "--pairing",
        required=True,
        help='JSON object mapping each tumor to its normal, or null: {"T": "N"}',
    )
    parser.add_argument("--qcdir", required=True, type=Path, help="XAVIER QC folder")
    parser.add_argument(
        "--bamdir", required=True, type=Path, help="Folder with {sample}.bam files"
    )
    parser.add_argument("--targets", required=True, type=Path, help="Targets BED")
    parser.add_argument(
        "--threads", type=int, default=1, help="Samples to process at once"
    )
    parser.add_argument("--output", required=True, type=Path, help="Output CSV")
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> None:
    """Write the QC metrics CSV."""
    args = parse_args(argv)
    roles = sample_roles(args.samples, json.loads(args.pairing))
    with ThreadPoolExecutor(max_workers=max(1, args.threads)) as pool:
        rows = list(
            pool.map(
                lambda sample: build_row(
                    sample, roles[sample], args.qcdir, args.bamdir, args.targets
                ),
                args.samples,
            )
        )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with open(args.output, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=HEADER)
        writer.writeheader()
        writer.writerows(rows)
    print(f"QC metrics written for {len(rows)} samples: {args.output}")


if __name__ == "__main__":
    main()
