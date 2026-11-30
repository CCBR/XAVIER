import gzip
import subprocess
from pathlib import Path
from types import SimpleNamespace

import pytest

from xavier.src.xavier import fastq_units as fastq_unit_module
from xavier.src.xavier.fastq_units import (
    FastqUnit,
    count_fastq_records,
    read_manifest,
    stage_units,
)


def write_fastq(path, read_prefix, read_count=2):
    with gzip.open(path, "wt") as handle:
        for index in range(read_count):
            handle.write(f"@{read_prefix}:{index}/1\n")
            handle.write("ACGT\n")
            handle.write("+\n")
            handle.write("FFFF\n")


def test_read_manifest_defaults_read_group_fields(tmp_path):
    r1 = tmp_path / "lane_1.fq.gz"
    r2 = tmp_path / "lane_2.fq.gz"
    write_fastq(r1, "lane-1-r1")
    write_fastq(r2, "lane-1-r2")
    manifest = tmp_path / "fastq_units.tsv"
    manifest.write_text(
        "sample\tlibrary\tunit\tr1\tr2\n"
        f"T_001\tT_001_lib1\tT_001.L1\t{r1.name}\t{r2.name}\n"
    )

    rows = read_manifest(manifest)

    assert len(rows) == 1
    assert rows[0].sample == "T_001"
    assert rows[0].library == "T_001_lib1"
    assert rows[0].unit == "T_001.L1"
    assert rows[0].rgid == "T_001.L1"
    assert rows[0].rgpu == "T_001.L1"
    assert rows[0].rgpl == "ILLUMINA"
    assert rows[0].r1 == str(r1)
    assert rows[0].r2 == str(r2)


def test_read_manifest_uses_explicit_read_group_fields(tmp_path):
    r1 = tmp_path / "lane_1.fq.gz"
    r2 = tmp_path / "lane_2.fq.gz"
    write_fastq(r1, "lane-1-r1")
    write_fastq(r2, "lane-1-r2")
    manifest = tmp_path / "fastq_units.tsv"
    manifest.write_text(
        "sample\tlibrary\tunit\tr1\tr2\trgid\trgpu\trgpl\n"
        f"T_001\tT_001_lib1\tT_001.L1\t{r1}\t{r2}\trg-1\tpu-1\tPACBIO\n"
    )

    rows = read_manifest(manifest)

    assert rows[0].rgid == "rg-1"
    assert rows[0].rgpu == "pu-1"
    assert rows[0].rgpl == "PACBIO"


def test_read_manifest_rejects_missing_required_columns(tmp_path):
    manifest = tmp_path / "fastq_units.tsv"
    manifest.write_text("sample\tunit\tr1\tr2\n")

    with pytest.raises(ValueError, match="library"):
        read_manifest(manifest)


def test_read_manifest_rejects_empty_manifest(tmp_path):
    manifest = tmp_path / "fastq_units.tsv"
    manifest.write_text("sample\tlibrary\tunit\tr1\tr2\n")

    with pytest.raises(ValueError, match="does not contain any units"):
        read_manifest(manifest)



@pytest.mark.parametrize("field", ["sample", "library", "unit", "r1", "r2"])
def test_read_manifest_rejects_blank_required_values(tmp_path, field):
    values = {
        "sample": "T_001",
        "library": "T_001_lib1",
        "unit": "T_001.L1",
        "r1": "lane_1.fq.gz",
        "r2": "lane_2.fq.gz",
    }
    values[field] = ""
    manifest = tmp_path / "fastq_units.tsv"
    manifest.write_text(
        "sample\tlibrary\tunit\tr1\tr2\n"
        "{sample}\t{library}\t{unit}\t{r1}\t{r2}\n".format(**values)
    )

    with pytest.raises(ValueError, match=field):
        read_manifest(manifest)


def test_read_manifest_rejects_duplicate_units(tmp_path):
    manifest = tmp_path / "fastq_units.tsv"
    manifest.write_text(
        "sample\tlibrary\tunit\tr1\tr2\n"
        "T_001\tT_001_lib1\tT_001.L1\ta_1.fq.gz\ta_2.fq.gz\n"
        "T_001\tT_001_lib1\tT_001.L1\tb_1.fq.gz\tb_2.fq.gz\n"
    )

    with pytest.raises(ValueError, match="duplicate unit"):
        read_manifest(manifest)


def test_read_manifest_rejects_duplicate_read_group_ids(tmp_path):
    manifest = tmp_path / "fastq_units.tsv"
    manifest.write_text(
        "sample\tlibrary\tunit\tr1\tr2\trgid\n"
        "T_001\tT_001_lib1\tT_001.L1\ta_1.fq.gz\ta_2.fq.gz\trg1\n"
        "T_001\tT_001_lib1\tT_001.L2\tb_1.fq.gz\tb_2.fq.gz\trg1\n"
    )

    with pytest.raises(ValueError, match="duplicate read group ID"):
        read_manifest(manifest)


def test_read_manifest_rejects_path_separators_in_identifiers(tmp_path):
    manifest = tmp_path / "fastq_units.tsv"
    manifest.write_text(
        "sample\tlibrary\tunit\tr1\tr2\n"
        "T_001\tT_001_lib1\tT_001/L1\tlane_1.fq.gz\tlane_2.fq.gz\n"
    )

    with pytest.raises(ValueError, match="unit"):
        read_manifest(manifest)


@pytest.mark.parametrize(
    ("field", "value"),
    [("rgid", "bad id"), ("rgpu", "bad/id"), ("rgpl", "ILLUMINA!")],
)
def test_read_manifest_rejects_unsafe_read_group_values(tmp_path, field, value):
    values = {"rgid": "rg1", "rgpu": "pu1", "rgpl": "ILLUMINA"}
    values[field] = value
    manifest = tmp_path / "fastq_units.tsv"
    manifest.write_text(
        "sample\tlibrary\tunit\tr1\tr2\trgid\trgpu\trgpl\n"
        f"T_001\tT_001_lib1\tT_001.L1\tlane_1.fq.gz\tlane_2.fq.gz\t"
        f"{values['rgid']}\t{values['rgpu']}\t{values['rgpl']}\n"
    )

    with pytest.raises(ValueError, match=field):
        read_manifest(manifest)


def test_count_fastq_records_reads_gzipped_fastq(tmp_path):
    fastq = tmp_path / "reads.fq.gz"
    write_fastq(fastq, "read", read_count=3)

    assert count_fastq_records(fastq) == 3


def make_unit(tmp_path, sample="T_001", unit="T_001.L1", r1_count=2, r2_count=2):
    r1 = tmp_path / f"{unit}.raw_R1.fq.gz"
    r2 = tmp_path / f"{unit}.raw_R2.fq.gz"
    write_fastq(r1, f"{unit}-r1", read_count=r1_count)
    write_fastq(r2, f"{unit}-r2", read_count=r2_count)
    return FastqUnit(
        sample=sample,
        library=f"{sample}_lib1",
        unit=unit,
        r1=str(r1),
        r2=str(r2),
        rgid=unit,
        rgpu=f"{unit}.PU",
        rgpl="ILLUMINA",
    )


def test_stage_units_creates_symlinks_and_audit_files(tmp_path):
    unit = make_unit(tmp_path)
    outdir = tmp_path / "staged"

    staged = stage_units([unit], outdir)

    staged_r1 = Path(staged[0].r1)
    staged_r2 = Path(staged[0].r2)
    assert staged_r1.is_symlink()
    assert staged_r2.is_symlink()
    assert staged_r1.resolve() == Path(unit.r1)
    assert staged_r2.resolve() == Path(unit.r2)
    assert read_manifest(outdir / "fastq_units.tsv") == staged
    assert (outdir / "fastq_units.audit.tsv").is_file()
    assert (outdir / "fastq_units.counts.tsv").is_file()
    assert (outdir / "fastq_units.sha256.tsv").is_file()


def test_stage_units_dry_run_writes_nothing(tmp_path):
    unit = make_unit(tmp_path)
    outdir = tmp_path / "staged"

    staged = stage_units([unit], outdir, dry_run=True)

    assert len(staged) == 1
    assert staged[0].r1.endswith("staged/units/T_001/T_001.L1.R1.fastq.gz")
    assert not outdir.exists()


def test_stage_units_dry_run_skips_record_counts(tmp_path, monkeypatch):
    unit = make_unit(tmp_path)

    def fail_count_fastq_records(path):
        raise AssertionError(f"counted {path}")

    monkeypatch.setattr(
        fastq_unit_module,
        "count_fastq_records",
        fail_count_fastq_records,
    )

    assert len(stage_units([unit], tmp_path / "staged", dry_run=True)) == 1


def test_stage_units_dry_run_with_force_does_not_remove_outputs(tmp_path):
    unit = make_unit(tmp_path)
    outdir = tmp_path / "staged"
    existing = outdir / "units" / "T_001" / "T_001.L1.R1.fastq.gz"
    existing.parent.mkdir(parents=True)
    existing.write_text("do not clobber me")

    stage_units([unit], outdir, force=True, dry_run=True)

    assert existing.read_text() == "do not clobber me"


def test_stage_units_reports_progress_messages(tmp_path):
    unit = make_unit(tmp_path)
    outdir = tmp_path / "staged"
    messages = []

    stage_units([unit], outdir, progress=messages.append)

    staged_r1 = outdir / "units" / "T_001" / "T_001.L1.R1.fastq.gz"
    staged_r2 = outdir / "units" / "T_001" / "T_001.L1.R2.fastq.gz"

    assert messages == [
        "Auditing 1 FASTQ units",
        "[1/1] Auditing FASTQ unit T_001/T_001.L1",
        f"  counting R1 records: {unit.r1}",
        f"  counting R2 records: {unit.r2}",
        f"  checksumming R1: {unit.r1}",
        f"  checksumming R2: {unit.r2}",
        "  finished T_001.L1: 2 read pairs",
        f"Creating staged FASTQ unit symlinks in {outdir}",
        f"  linking {staged_r1} -> {unit.r1}",
        f"  linking {staged_r2} -> {unit.r2}",
        f"Writing FASTQ unit manifest and audit files in {outdir}",
        "Staged 1 FASTQ units",
    ]



def test_stage_fastq_units_slurm_submits_local_stage_command(
    tmp_path,
    monkeypatch,
    capsys,
):
    manifest = tmp_path / "fastq_units.tsv"
    outdir = tmp_path / "staged"
    manifest.write_text(
        "sample\tlibrary\tunit\tr1\tr2\n"
        "T_001\tT_001_lib1\tT_001.L1\tr1.fq.gz\tr2.fq.gz\n"
    )
    commands = []

    def fake_run(command, **kwargs):
        commands.append((command, kwargs))
        return subprocess.CompletedProcess(command, 0, stdout="12345\n", stderr="")

    monkeypatch.setattr(fastq_unit_module.os, "getcwd", lambda: str(tmp_path))
    monkeypatch.setattr(
        fastq_unit_module,
        "_xavier_executable",
        lambda: "/path/to/xavier",
    )
    monkeypatch.setattr(fastq_unit_module.subprocess, "run", fake_run)

    fastq_unit_module.stage_fastq_units(
        SimpleNamespace(
            manifest=str(manifest),
            outdir=str(outdir),
            mode="slurm",
            job_name="xavier:stage-fastq-units",
            force=True,
            dry_run=False,
        )
    )

    assert commands == [
        (
            [
                "sbatch",
                "--parsable",
                "--job-name",
                "xavier:stage-fastq-units",
                "--cpus-per-task",
                "2",
                "--mem",
                "4g",
                "--time",
                "12:00:00",
                "--output",
                str(tmp_path / "stage-fastq-units-%j.log"),
                "--error",
                str(tmp_path / "stage-fastq-units-%j.log"),
                "--chdir",
                str(tmp_path),
                "--wrap",
                (
                    "/path/to/xavier stage-fastq-units "
                    f"--manifest {manifest} "
                    f"--outdir {outdir} "
                    "--mode local --force"
                ),
            ],
            {
                "check": True,
                "stdout": subprocess.PIPE,
                "stderr": subprocess.PIPE,
                "text": True,
            },
        )
    ]
    assert capsys.readouterr().out == (
        "Submitted FASTQ unit staging job: 12345\n"
        f"Progress log: {tmp_path / 'stage-fastq-units-12345.log'}\n"
    )



def test_stage_units_rejects_mismatched_mate_counts(tmp_path):
    unit = make_unit(tmp_path, r1_count=2, r2_count=1)

    with pytest.raises(ValueError, match="R1/R2 record count mismatch"):
        stage_units([unit], tmp_path / "staged")


def test_stage_units_rejects_duplicate_source_fastqs(tmp_path):
    first = make_unit(tmp_path, unit="T_001.L1")
    second = FastqUnit(
        sample="T_001",
        library="T_001_lib1",
        unit="T_001.L2",
        r1=first.r1,
        r2=first.r2,
        rgid="T_001.L2",
        rgpu="T_001.L2.PU",
        rgpl="ILLUMINA",
    )

    with pytest.raises(ValueError, match="used by more than one unit"):
        stage_units([first, second], tmp_path / "staged")


def test_stage_units_refuses_to_overwrite_existing_outputs(tmp_path):
    unit = make_unit(tmp_path)
    outdir = tmp_path / "staged"
    existing = outdir / "units" / "T_001" / "T_001.L1.R1.fastq.gz"
    existing.parent.mkdir(parents=True)
    existing.write_text("do not clobber me")

    with pytest.raises(FileExistsError, match="already exists"):
        stage_units([unit], outdir)


def test_get_fastq_unit_bind_paths_resolves_source_directories_once(tmp_path):
    first_dir = tmp_path / "delivery1"
    second_dir = tmp_path / "delivery2"
    first_dir.mkdir()
    second_dir.mkdir()
    r1 = first_dir / "T_001.L1.R1.fastq.gz"
    r2 = first_dir / "T_001.L1.R2.fastq.gz"
    r3 = second_dir / "T_001.L2.R1.fastq.gz"
    r4 = second_dir / "T_001.L2.R2.fastq.gz"
    for index, fastq in enumerate((r1, r2, r3, r4), start=1):
        write_fastq(fastq, f"read-{index}")

    manifest = tmp_path / "fastq_units.tsv"
    manifest.write_text(
        "sample\tlibrary\tunit\tr1\tr2\n"
        f"T_001\tT_001_lib1\tT_001.L1\t{r1}\t{r2}\n"
        f"T_001\tT_001_lib1\tT_001.L2\t{r3}\t{r4}\n"
    )

    assert fastq_unit_module.get_fastq_unit_bind_paths(manifest) == [
        str(first_dir),
        str(second_dir),
    ]


def test_get_fastq_unit_bind_paths_follows_staged_symlinks(tmp_path):
    raw_dir = tmp_path / "raw"
    staged_dir = tmp_path / "staged" / "units" / "T_001"
    raw_dir.mkdir()
    staged_dir.mkdir(parents=True)
    raw_r1 = raw_dir / "T_001.L1.R1.fastq.gz"
    raw_r2 = raw_dir / "T_001.L1.R2.fastq.gz"
    staged_r1 = staged_dir / raw_r1.name
    staged_r2 = staged_dir / raw_r2.name
    write_fastq(raw_r1, "r1")
    write_fastq(raw_r2, "r2")
    staged_r1.symlink_to(raw_r1)
    staged_r2.symlink_to(raw_r2)

    manifest = tmp_path / "staged" / "fastq_units.tsv"
    manifest.write_text(
        "sample\tlibrary\tunit\tr1\tr2\n"
        f"T_001\tT_001_lib1\tT_001.L1\t{staged_r1}\t{staged_r2}\n"
    )

    assert fastq_unit_module.get_fastq_unit_bind_paths(manifest) == [
        str(staged_dir),
        str(raw_dir),
    ]


def test_add_fastq_unit_rawdata_information_marks_paired_manifest_mode(tmp_path):
    raw_dir = tmp_path / "raw"
    raw_dir.mkdir()
    r1 = raw_dir / "T_001.L1.R1.fastq.gz"
    r2 = raw_dir / "T_001.L1.R2.fastq.gz"
    write_fastq(r1, "r1")
    write_fastq(r2, "r2")
    manifest = tmp_path / "fastq_units.tsv"
    manifest.write_text(
        "sample\tlibrary\tunit\tr1\tr2\n"
        f"T_001\tT_001_lib1\tT_001.L1\t{r1}\t{r2}\n"
    )
    config = {"project": {}, "input_params": {}}

    updated = fastq_unit_module.add_fastq_unit_rawdata_information(config, manifest)

    assert updated is config
    assert config["project"]["nends"] == 2
    assert config["project"]["filetype"] == "paired-end"
    assert config["project"]["datapath"] == str(raw_dir)
    assert config["input_params"]["FASTQ_UNITS"] == str(manifest)
