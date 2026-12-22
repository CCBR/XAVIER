import csv
import importlib.util
import json
import re
import zipfile
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "workflow" / "scripts"

FLAGSTAT = """\
1000 + 0 in total (QC-passed reads + QC-failed reads)
10 + 0 secondary
0 + 0 supplementary
100 + 0 duplicates
990 + 0 mapped (99.00% : N/A)
980 + 0 paired in sequencing
490 + 0 read1
490 + 0 read2
931 + 0 properly paired (95.00% : N/A)
970 + 0 with itself and mate mapped
10 + 0 singletons (1.02% : N/A)
"""

QUALIMAP = """\
>>>>>>> Insert size

     mean insert size = 4,293.0801
     median insert size = 1,254

>>>>>>> Coverage

     mean coverageData = 90.7732X
     There is a 99.38% of reference with a coverageData >= 1X
     There is a 89.02% of reference with a coverageData >= 30X
"""

FASTQC_DATA = """\
##FastQC\t0.11.9
>>Basic Statistics\tpass
#Measure\tValue
Total Sequences\t6
>>END_MODULE
>>Per sequence quality scores\tpass
#Quality\tCount
20\t2.0
30\t1.0
36\t3.0
>>END_MODULE
>>Sequence Length Distribution\twarn
#Length\tCount
100\t2.0
140-149\t4.0
>>END_MODULE
"""


def load_script(name):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def qc():
    return load_script("aggregate_qc_metrics")


def write_sample_qc(qcdir, sample):
    (qcdir / f"{sample}.samtools_flagstat.txt").write_text(FLAGSTAT)
    (qcdir / sample).mkdir()
    (qcdir / sample / "genome_results.txt").write_text(QUALIMAP)
    with zipfile.ZipFile(qcdir / f"{sample}_fastqc.zip", "w") as archive:
        archive.writestr(f"{sample}_fastqc/fastqc_data.txt", FASTQC_DATA)


def test_parse_flagstat_sums_passed_and_failed_reads(qc, tmp_path):
    path = tmp_path / "s.samtools_flagstat.txt"
    path.write_text(FLAGSTAT.replace("1000 + 0 in total", "1000 + 5 in total"))

    counts = qc.parse_flagstat(path)

    assert counts["total"] == 1005
    assert counts["mapped"] == 990
    assert counts["duplicates"] == 100
    assert counts["properly_paired"] == 931


def test_parse_flagstat_names_file_and_missing_field(qc, tmp_path):
    path = tmp_path / "s.samtools_flagstat.txt"
    path.write_text(FLAGSTAT.replace("properly paired", "oddly paired"))

    with pytest.raises(ValueError, match=r"s\.samtools_flagstat\.txt.*properly_paired"):
        qc.parse_flagstat(path)


def test_parse_qualimap_handles_thousands_separators(qc, tmp_path):
    path = tmp_path / "genome_results.txt"
    path.write_text(QUALIMAP)

    values = qc.parse_qualimap(path)

    assert values == {
        "mean_coverage": 90.7732,
        "pct_30x": 89.02,
        "median_insert": 1254.0,
    }


def test_parse_qualimap_allows_missing_insert_size_but_not_coverage(qc, tmp_path):
    no_insert = tmp_path / "no_insert.txt"
    no_insert.write_text(QUALIMAP.replace("median insert size", "median thing"))
    no_coverage = tmp_path / "no_coverage.txt"
    no_coverage.write_text(QUALIMAP.replace("mean coverageData", "mean thing"))

    assert qc.parse_qualimap(no_insert)["median_insert"] is None
    with pytest.raises(ValueError, match=r"no_coverage\.txt.*mean_coverage"):
        qc.parse_qualimap(no_coverage)


def test_parse_fastqc_zip_yield_uses_length_bins_and_q30_uses_reads(qc, tmp_path):
    path = tmp_path / "s_fastqc.zip"
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr("s_fastqc/fastqc_data.txt", FASTQC_DATA)

    metrics = qc.parse_fastqc_zip(path)

    # 2 reads x 100 bp + 4 reads x 144.5 bp (midpoint of 140-149) = 778 bases
    assert metrics["yield_mb"] == pytest.approx(778 / 1e6)
    # 4 of 6 reads have mean quality >= 30
    assert metrics["pct_reads_q30"] == pytest.approx(100 * 4 / 6)


def test_sample_roles_labels_tumor_normal_and_unpaired(qc):
    roles = qc.sample_roles(
        ["T1", "N1", "T2", "T3", "X1"], {"T1": "N1", "T2": "N1", "T3": None}
    )

    assert roles["T1"] == {"Type": "Tumor", "Paired with": "N1"}
    assert roles["N1"] == {"Type": "Normal", "Paired with": "T1;T2"}
    assert roles["T3"] == {"Type": "Tumor", "Paired with": ""}
    assert roles["X1"] == {"Type": "Unpaired", "Paired with": ""}


def test_main_writes_one_row_per_sample_with_on_target_rate(qc, tmp_path, monkeypatch):
    qcdir = tmp_path / "QC"
    qcdir.mkdir()
    for sample in ("T1", "N1"):
        write_sample_qc(qcdir, sample)
    monkeypatch.setattr(qc, "count_reads_on_target", lambda bam, targets: 490)
    output = tmp_path / "out" / "qc_metrics.csv"

    # fmt: off
    qc.main(
        [
            "--samples", "T1", "N1",
            "--pairing", json.dumps({"T1": "N1"}),
            "--qcdir", str(qcdir),
            "--bamdir", str(tmp_path / "bams"),
            "--targets", str(tmp_path / "targets.bed"),
            "--threads", "2",
            "--output", str(output),
        ]
    )
    # fmt: on

    with open(output, newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert [row["Sample"] for row in rows] == ["T1", "N1"]
    assert list(rows[0]) == qc.HEADER
    assert rows[0]["Type"] == "Tumor"
    assert rows[1]["Paired with"] == "T1"
    assert rows[0]["% mapped"] == "99.0"
    assert rows[0]["% duplicates"] == "10.0"
    assert rows[0]["% properly paired"] == "95.0"
    # primary mapped = mapped - secondary - supplementary = 980; 490 / 980 = 50%
    assert rows[0]["% reads on target"] == "50.0"


@pytest.fixture
def gateway():
    return load_script("build_report_gateway")


def gateway_args(tmp_path):
    out = tmp_path / "final_report"
    (out / "data").mkdir(parents=True)
    (out / "qc_report.html").write_text("<html>qc</html>")
    (out / "somatic_report.html").write_text("<html>somatic</html>")
    (out / "data" / "qc_metrics.csv").write_text(
        "Sample,Type,Paired with\nT1,Tumor,N1\nN1,Normal,T1\nX1,Unpaired,\n"
    )
    multiqc = tmp_path / "MultiQC_Report.html"
    multiqc.write_text("<html>multiqc</html>")
    config = tmp_path / "config.json"
    config.write_text(
        json.dumps(
            {
                "project": {"version": "v9.9.9", "annotation": "hg38"},
                "input_params": {"EXOME_TARGETS": "/refs/targets_v8.bed"},
            }
        )
    )
    templates = REPO / "workflow" / "scripts" / "templates"
    return [
        "--output-index", str(out / "index.html"),
        "--qc-report", str(out / "qc_report.html"),
        "--somatic-report", str(out / "somatic_report.html"),
        "--multiqc-report", str(multiqc),
        "--qc-metrics", str(out / "data" / "qc_metrics.csv"),
        "--config", str(config),
        "--tn-mode", "paired",
        "--callers", "mutect2,strelka",
        "--template", str(templates / "report_gateway.html"),
        "--stylesheet", str(templates / "report_gateway.css"),
        "--logo", str(REPO / "resources" / "xavier_logo.png"),
    ]  # fmt: skip


def test_gateway_builds_index_with_reports_summary_and_zip(gateway, tmp_path):
    pairs = tmp_path / "my_pairs.tsv"
    pairs.write_text("Tumor\tNormal\nT1\tN1\n")
    args = gateway_args(tmp_path) + ["--pairs", str(pairs), "--zip-dir", str(tmp_path)]

    gateway.main(args)

    out = tmp_path / "final_report"
    html = (out / "index.html").read_text()
    assert not re.search(r"__[A-Z_]+__", html)
    for key in ("qc", "somatic", "multiqc"):
        assert f'data-report="{key}"' in html
    assert (out / "multiqc_report.html").read_text() == "<html>multiqc</html>"
    assert (out / "qc_report.html").read_text() == "<html>qc</html>"
    assert (out / "assets" / "xavier_logo.png").exists()
    assert (out / "data" / "pairs.tsv").read_text() == "Tumor\tNormal\nT1\tN1\n"
    assert (out / "data" / "config.json").exists()
    assert "v9.9.9" in html and "targets_v8.bed" in html and "mutect2, strelka" in html
    assert "Tumor-normal pairs" in html and "T1" in html and "N1" in html
    assert len(list(tmp_path.glob("final_report_*.zip"))) == 1


def test_gateway_without_pairs_or_zip(gateway, tmp_path):
    gateway.main(gateway_args(tmp_path))

    out = tmp_path / "final_report"
    html = (out / "index.html").read_text()
    assert "data/pairs.tsv" not in html
    assert not (out / "data" / "pairs.tsv").exists()
    assert list(tmp_path.glob("final_report_*.zip")) == []


def test_gateway_refuses_to_zip_into_the_report_folder(gateway, tmp_path):
    args = gateway_args(tmp_path) + ["--zip-dir", str(tmp_path / "final_report")]

    with pytest.raises(ValueError, match="--zip-dir must be outside"):
        gateway.main(args)

    assert list(tmp_path.rglob("final_report_*.zip")) == []
