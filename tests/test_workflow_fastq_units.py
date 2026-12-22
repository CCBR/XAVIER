import importlib.util
import json
from pathlib import Path

import pytest

MODULE_PATH = (
    Path(__file__).resolve().parents[1] / "workflow" / "scripts" / "fastq_units.py"
)
TRIM_MAP_RULES = (
    Path(__file__).resolve().parents[1]
    / "workflow"
    / "rules"
    / "trim_map_preprocess.smk"
)
GERMLINE_RULES = (
    Path(__file__).resolve().parents[1] / "workflow" / "rules" / "germline.smk"
)
QC_RULES = Path(__file__).resolve().parents[1] / "workflow" / "rules" / "qc.smk"
SNAKEFILE = Path(__file__).resolve().parents[1] / "workflow" / "Snakefile"
CLUSTER_CONFIGS = (
    Path(__file__).resolve().parents[1] / "config" / "cluster.biowulf.json",
    Path(__file__).resolve().parents[1] / "config" / "cluster.frce.json",
)
spec = importlib.util.spec_from_file_location("workflow_fastq_units", MODULE_PATH)
workflow_fastq_units = importlib.util.module_from_spec(spec)
spec.loader.exec_module(workflow_fastq_units)


def test_read_fastq_units_preserves_manifest_order_and_keys(tmp_path):
    manifest = tmp_path / "fastq_units.tsv"
    manifest.write_text(
        "sample\tlibrary\tunit\tr1\tr2\trgid\trgpu\trgpl\n"
        "T_001\tT_001_lib1\tT_001.L1\tT_001.L1.R1.fastq.gz\tT_001.L1.R2.fastq.gz\trg1\tpu1\tILLUMINA\n"
        "T_001\tT_001_lib1\tT_001.L2\tT_001.L2.R1.fastq.gz\tT_001.L2.R2.fastq.gz\trg2\tpu2\tILLUMINA\n"
        "N_001\tN_001_lib1\tN_001.L1\tN_001.L1.R1.fastq.gz\tN_001.L1.R2.fastq.gz\trg3\tpu3\tILLUMINA\n"
    )

    units = workflow_fastq_units.read_fastq_units(manifest)

    assert workflow_fastq_units.samples(units) == ["T_001", "N_001"]
    assert workflow_fastq_units.units_for_sample(units, "T_001") == [
        "T_001.L1",
        "T_001.L2",
    ]
    assert workflow_fastq_units.fastq_for_unit(units, "T_001", "T_001.L2", "r1") == (
        "T_001.L2.R1.fastq.gz"
    )
    assert workflow_fastq_units.read_group_for_unit(units, "T_001", "T_001.L2") == (
        r"@RG\tID:rg2\tSM:T_001\tPL:ILLUMINA\tLB:T_001_lib1\tPU:pu2\tCN:hgsc\tDS:wes"
    )


def test_read_group_for_unit_escapes_tabs_for_bwa_command_line(tmp_path):
    manifest = tmp_path / "fastq_units.tsv"
    manifest.write_text(
        "sample\tlibrary\tunit\tr1\tr2\n"
        "T_001\tT_001_lib1\tT_001.L1\tR1.fastq.gz\tR2.fastq.gz\n"
    )

    units = workflow_fastq_units.read_fastq_units(manifest)

    read_group = workflow_fastq_units.read_group_for_unit(units, "T_001", "T_001.L1")

    assert r"\t" in read_group
    assert "\t" not in read_group


def test_fastq_unit_bams_returns_one_bam_per_sample_unit(tmp_path):
    units = [
        {"sample": "T_001", "unit": "T_001.L1"},
        {"sample": "N_001", "unit": "N_001.L1"},
        {"sample": "T_001", "unit": "T_001.L2"},
    ]

    assert workflow_fastq_units.fastq_unit_bams(units, "T_001", tmp_path) == [
        str(
            tmp_path
            / "preprocessing"
            / "fastq_units"
            / "T_001"
            / "T_001.L1.raw_map.bam"
        ),
        str(
            tmp_path
            / "preprocessing"
            / "fastq_units"
            / "T_001"
            / "T_001.L2.raw_map.bam"
        ),
    ]


def test_fastq_unit_qc_files_returns_one_file_per_manifest_unit(tmp_path):
    units = [
        {"sample": "T_001", "unit": "T_001.L1"},
        {"sample": "N_001", "unit": "N_001.L1"},
        {"sample": "T_001", "unit": "T_001.L2"},
    ]

    assert workflow_fastq_units.fastq_unit_fc_lane_files(units, tmp_path) == [
        str(tmp_path / "fastq_units" / "T_001" / "T_001.L1.fastq.info.txt"),
        str(tmp_path / "fastq_units" / "N_001" / "N_001.L1.fastq.info.txt"),
        str(tmp_path / "fastq_units" / "T_001" / "T_001.L2.fastq.info.txt"),
    ]
    assert workflow_fastq_units.fastq_unit_fqscreen_files(units, tmp_path) == [
        str(
            tmp_path
            / "FQscreen"
            / "fastq_units"
            / "T_001"
            / "T_001.L1.R2.trimmed_screen.txt"
        ),
        str(
            tmp_path
            / "FQscreen"
            / "fastq_units"
            / "N_001"
            / "N_001.L1.R2.trimmed_screen.txt"
        ),
        str(
            tmp_path
            / "FQscreen"
            / "fastq_units"
            / "T_001"
            / "T_001.L2.R2.trimmed_screen.txt"
        ),
    ]
    assert workflow_fastq_units.fastq_unit_kraken_files(units, tmp_path) == [
        str(
            tmp_path
            / "kraken"
            / "fastq_units"
            / "T_001"
            / "T_001.L1.trimmed.kraken_bacteria.krona.html"
        ),
        str(
            tmp_path
            / "kraken"
            / "fastq_units"
            / "N_001"
            / "N_001.L1.trimmed.kraken_bacteria.krona.html"
        ),
        str(
            tmp_path
            / "kraken"
            / "fastq_units"
            / "T_001"
            / "T_001.L2.trimmed.kraken_bacteria.krona.html"
        ),
    ]


def test_read_fastq_units_rejects_duplicate_sample_units(tmp_path):
    manifest = tmp_path / "fastq_units.tsv"
    manifest.write_text(
        "sample\tlibrary\tunit\tr1\tr2\trgid\trgpu\trgpl\n"
        "T_001\tT_001_lib1\tT_001.L1\ta.R1.fastq.gz\ta.R2.fastq.gz\trg1\tpu1\tILLUMINA\n"
        "T_001\tT_001_lib1\tT_001.L1\tb.R1.fastq.gz\tb.R2.fastq.gz\trg2\tpu2\tILLUMINA\n"
    )

    with pytest.raises(ValueError, match="duplicate FASTQ unit"):
        workflow_fastq_units.read_fastq_units(manifest)


def test_read_fastq_units_defaults_read_group_fields(tmp_path):
    manifest = tmp_path / "fastq_units.tsv"
    manifest.write_text(
        "sample\tlibrary\tunit\tr1\tr2\n"
        "T_001\tT_001_lib1\tT_001.L1\tR1.fastq.gz\tR2.fastq.gz\n"
    )

    units = workflow_fastq_units.read_fastq_units(manifest)

    assert units[0]["rgid"] == "T_001.L1"
    assert units[0]["rgpu"] == "T_001.L1"
    assert units[0]["rgpl"] == "ILLUMINA"


def test_fastq_unit_rules_have_explicit_cluster_resources():
    for config_path in CLUSTER_CONFIGS:
        cluster_config = json.loads(config_path.read_text())

        assert cluster_config["trimmomatic_fastq_unit"] == cluster_config["trimmomatic"]
        assert cluster_config["bwa_mem_fastq_unit"] == cluster_config["bwa_mem"]
        assert cluster_config["fastq_screen_fastq_unit"] == {
            "threads": "24",
            "mem": "16G",
        }
        assert cluster_config["kraken_fastq_unit"] == cluster_config["kraken"]
        assert cluster_config["markduplicates_fastq_units"] == {
            "threads": "4",
            "time": "24:00:00",
            "mem": "64G",
        }
        assert (
            cluster_config["markduplicates"]
            == cluster_config["markduplicates_fastq_units"]
        )


def test_markduplicates_metrics_are_retained_qc():
    rule_text = TRIM_MAP_RULES.read_text()
    legacy_block = rule_text.split("rule markduplicates:", 1)[1].split(
        "if FASTQ_UNITS:",
        1,
    )[0]
    fastq_unit_block = rule_text.split("rule markduplicates_fastq_units:", 1)[1].split(
        "localrules: raw_index",
        1,
    )[0]

    for rule_block in (legacy_block, fastq_unit_block):
        assert (
            'metrics = os.path.join(output_qcdir, "MarkDuplicates", '
            '"{samples}.markduplicates_metrics.txt")'
        ) in rule_block
        assert "metrics = temp(" not in rule_block
        assert "$(dirname {output.metrics})" in rule_block


def test_bwa_rules_leave_duplicate_marking_to_gatk_markduplicates():
    rule_text = TRIM_MAP_RULES.read_text()
    legacy_block = rule_text.split("rule bwa_mem:", 1)[1].split(
        "if not FASTQ_UNITS:",
        1,
    )[0]
    fastq_unit_block = rule_text.split("rule bwa_mem_fastq_unit:", 1)[1].split(
        "rule markduplicates_fastq_units:",
        1,
    )[0]

    for rule_block in (legacy_block, fastq_unit_block):
        assert "samblaster" not in rule_block
        assert "samblaster -M" not in rule_block
        assert rule_block.index("bwa mem -M") < rule_block.index("samtools sort")


def test_legacy_bwa_feeds_gatk_markduplicates_before_raw_index():
    rule_text = TRIM_MAP_RULES.read_text()
    legacy_bwa_block = rule_text.split("rule bwa_mem:", 1)[1].split(
        "if not FASTQ_UNITS:",
        1,
    )[0]
    legacy_markduplicates_block = rule_text.split("if not FASTQ_UNITS:", 1)[1].split(
        "if FASTQ_UNITS:",
        1,
    )[0]

    assert "bwa_map_bam" in rule_text
    assert "temp(bwa_map_bam)" in legacy_bwa_block
    assert 'preprocessing", "{samples}.raw_map.bam"' not in legacy_bwa_block
    assert "rule markduplicates:" in legacy_markduplicates_block
    assert "bam = bwa_map_bam" in legacy_markduplicates_block
    assert "bam = raw_map_bam" in legacy_markduplicates_block


def test_fastq_unit_fastq_qc_rules_feed_multiqc():
    snakefile = SNAKEFILE.read_text()
    qc_rules = QC_RULES.read_text()

    assert "fastq_unit_fc_lane_files" in snakefile
    assert "fastq_unit_fqscreen_files" in snakefile
    assert "fastq_unit_kraken_files" in snakefile
    assert qc_rules.count("fastq_unit_fc_lane_inputs") == 2
    assert qc_rules.count("fastq_unit_fqscreen_inputs") == 2
    assert qc_rules.count("fastq_unit_kraken_inputs") == 2
    assert "rule fc_lane_fastq_unit:" in qc_rules
    assert "rule fastq_screen_fastq_unit:" in qc_rules
    assert "rule kraken_fastq_unit:" in qc_rules


def test_haplotypecaller_restricts_samples_to_real_sample_names():
    rule_text = GERMLINE_RULES.read_text()
    rule_block = rule_text.split("rule haplotypecaller:", 1)[1].split(
        "rule mergegvcfs:",
        1,
    )[0]

    assert "wildcard_constraints:" in rule_block
    assert "samples = sample_wildcard" in rule_block
