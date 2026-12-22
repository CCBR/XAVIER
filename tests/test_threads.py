import json
import re
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def rule_text(path, name):
    text = (ROOT / path).read_text()
    return re.search(rf"(?ms)^rule {name}:.*?(?=^rule |^localrules:|\Z)", text).group()


@pytest.mark.parametrize(
    ("cores", "configured", "expected_bwa", "expected_sort"),
    [(1, 6, 1, 0), (8, 6, 3, 1), (8, 2, 1, 0), (8, None, 1, 0)],
)
def test_bwa_thread_budget(tmp_path, cores, configured, expected_bwa, expected_sort):
    snakefile = (ROOT / "workflow/Snakefile").read_text()
    loader = snakefile[
        snakefile.index('with open("cluster.json")') : snakefile.index(
            "\ndef get_nidap_folder_input_files"
        )
    ]
    (tmp_path / "cluster.json").write_text(
        json.dumps(
            {
                "__default__": {"threads": "3"},
                "bwa_mem": {} if configured is None else {"threads": configured},
            }
        )
    )
    (tmp_path / "Snakefile").write_text(
        "import json\nimport os\n"
        "output_fqdir = 'fastq'\noutput_bamdir = 'bam'\n"
        "config = {'references': {'BWAGENOME': 'reference'}, "
        "'tools': {name: {'version': '1', 'modname': name} for name in "
        "['samtools', 'bwa', 'samblaster']}, 'images': {'wes_base': 'image'}}\n"
        + loader
        + rule_text("workflow/rules/trim_map_preprocess.smk", "bwa_mem")
    )
    (tmp_path / "fastq").mkdir()
    for read in (1, 2):
        (tmp_path / f"fastq/sample.R{read}.trimmed.fastq.gz").touch()
    result = subprocess.run(
        [
            sys.executable,
            "-m",
            "snakemake",
            "-n",
            "-p",
            "--cores",
            str(cores),
            "bam/preprocessing/sample.raw_map.bam",
        ],
        cwd=tmp_path,
        check=True,
        text=True,
        capture_output=True,
    )
    assert f"-t {expected_bwa}" in result.stdout
    assert f"samtools sort -@ {expected_sort}" in result.stdout


@pytest.mark.parametrize("pass_number", [1, 2])
@pytest.mark.parametrize("threads", [1, 7])
def test_freec_config_uses_allocated_threads(tmp_path, pass_number, threads):
    args = [
        str(tmp_path),
        "lengths",
        "chroms",
        "tumor",
        "normal",
        "pileup",
        "fasta",
        "snps",
        "targets",
    ]
    if pass_number == 2:
        fit = tmp_path / "fit"
        fit.write_text("cellularity ploidy\n0.8 2\n")
        args.append(str(fit))
    subprocess.run(
        [
            "perl",
            str(
                ROOT
                / f"workflow/scripts/make_freec_pass{pass_number}_exome_tn_config.pl"
            ),
            *args,
            str(threads),
        ],
        check=True,
    )
    config = (tmp_path / "freec_exome_config.txt").read_text()
    assert f"maxThreads = {threads}\n" in config
    assert f"numberOfProcesses = {threads}\n" in config
