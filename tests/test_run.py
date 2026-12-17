import argparse
import glob
import os
import tempfile
from ccbr_tools.pipeline.util import get_tmp_dir, get_hpcname
from ccbr_tools.pipeline.cache import get_sif_cache_dir
from ccbr_tools.shell import exec_in_context

from xavier.src.xavier.util import xavier_base
from xavier.src.xavier.run import add_run_rawdata_information, _input_links, run


def test_dryrun():
    if get_hpcname() == "biowulf":
        with tempfile.TemporaryDirectory() as tmp_dir:
            run_args = argparse.Namespace(
                runmode="init",
                input=list(glob.glob(f"{xavier_base('tests/data')}/*.fastq.gz")),
                output=tmp_dir,
                genome="hg38",
                targets=xavier_base("resources/Agilent_SSv8_allExons_hg38.bed"),
                mode="local",
                job_name="pl:xavier",
                callers=["mutect2", "mutect", "strelka", "vardict", "varscan"],
                pairs=xavier_base("tests/data/pairs.tsv"),
                ffpe=False,
                cnv=False,
                wait=False,
                create_nidap_folder=False,
                silent=False,
                singularity_cache=os.environ.get("SINGULARITY_CACHEDIR", None),
                sif_cache=get_sif_cache_dir(),
                tmp_dir=get_tmp_dir(None, tmp_dir),
                threads=2,
            )
            # init
            allout_1 = exec_in_context(run, run_args)
            run_args.runmode = "dryrun"
            # dryrun
            allout_2 = exec_in_context(run, run_args)
        assert all(
            [
                "--Initializing" in allout_1,
                "This was a dry-run (flag -n). The order of jobs does not reflect the order of execution."
                in allout_2,
            ]
        )


def test_input_links_returns_empty_links_for_fastq_unit_runs():
    run_args = argparse.Namespace(input=None, fastq_units="fastq_units.tsv")

    assert _input_links(run_args) == []


def test_input_links_returns_legacy_input_files():
    run_args = argparse.Namespace(input=["sample.R1.fastq.gz"], fastq_units=None)

    assert _input_links(run_args) == ["sample.R1.fastq.gz"]


def test_add_run_rawdata_information_uses_fastq_unit_manifest(monkeypatch):
    config = {"project": {}, "input_params": {}}
    calls = []

    def add_fastq_units(config, manifest):
        calls.append((config, manifest))
        config["input_params"]["FASTQ_UNITS"] = manifest
        return config

    monkeypatch.setattr(
        "xavier.src.xavier.run.add_fastq_unit_rawdata_information",
        add_fastq_units,
    )

    updated = add_run_rawdata_information(
        argparse.Namespace(input=None, fastq_units="fastq_units.tsv"),
        config,
        [],
    )

    assert updated is config
    assert calls == [(config, "fastq_units.tsv")]
    assert config["input_params"]["FASTQ_UNITS"] == "fastq_units.tsv"
