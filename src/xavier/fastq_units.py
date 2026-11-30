import csv
import gzip
import hashlib
import os
import re
import shlex
import shutil
import subprocess
import sys
from dataclasses import dataclass, replace
from pathlib import Path


REQUIRED_COLUMNS = {"sample", "library", "unit", "r1", "r2"}
DEFAULT_PLATFORM = "ILLUMINA"
DEFAULT_STAGE_JOB_NAME = "xavier:stage-fastq-units"
DEFAULT_STAGE_SLURM_CPUS = "2"
DEFAULT_STAGE_SLURM_MEM = "4g"
DEFAULT_STAGE_SLURM_TIME = "12:00:00"
SAFE_IDENTIFIER = re.compile(r"^[A-Za-z0-9_.-]+$")


@dataclass(frozen=True)
class FastqUnit:
    sample: str
    library: str
    unit: str
    r1: str
    r2: str
    rgid: str
    rgpu: str
    rgpl: str


def _clean(value):
    if value is None:
        return ""
    return str(value).strip()


def _resolve_path(value, manifest_path):
    path = Path(value).expanduser()
    if not path.is_absolute():
        path = manifest_path.parent / path
    return os.path.abspath(path)


def _require_value(record, field, line_number):
    value = _clean(record.get(field))
    if not value:
        raise ValueError(f"Line {line_number}: {field} is required")
    return value


def _require_safe_identifier(field, value, line_number):
    if not SAFE_IDENTIFIER.match(value):
        raise ValueError(
            f"Line {line_number}: {field} may contain only letters, "
            "numbers, '.', '_', or '-'"
        )



def count_fastq_records(path):
    line_count = 0
    with gzip.open(path, "rt") as handle:
        for line_number, line in enumerate(handle, start=1):
            line_count = line_number
            record_line = (line_number - 1) % 4
            if record_line == 0 and not line.startswith("@"):  # FASTQ header
                raise ValueError(f"{path}: line {line_number} is not a FASTQ header")
            if record_line == 2 and not line.startswith("+"):
                raise ValueError(f"{path}: line {line_number} is not a FASTQ separator")

    if line_count == 0:
        raise ValueError(f"{path}: FASTQ file contains no records")
    if line_count % 4 != 0:
        raise ValueError(f"{path}: FASTQ file has an incomplete record")
    return line_count // 4



def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _noop_progress(message):
    return None


def _stderr_progress(message):
    print(message, file=sys.stderr, flush=True)


def _xavier_executable():
    executable = shutil.which(sys.argv[0]) or sys.argv[0]
    return os.path.abspath(executable)


def _stage_fastq_units_local_command(sub_args):
    command = [
        _xavier_executable(),
        "stage-fastq-units",
        "--manifest",
        sub_args.manifest,
        "--outdir",
        sub_args.outdir,
        "--mode",
        "local",
    ]
    if sub_args.force:
        command.append("--force")
    if sub_args.dry_run:
        command.append("--dry-run")
    return command


def _stage_fastq_units_log_path(cwd):
    return os.path.join(cwd, "stage-fastq-units-%j.log")


def _slurm_job_id(stdout):
    lines = stdout.strip().splitlines()
    if not lines:
        return "unknown"
    return lines[-1].split(";", 1)[0]


def submit_stage_fastq_units(sub_args):
    cwd = os.getcwd()
    log_path = _stage_fastq_units_log_path(cwd)
    local_command = _stage_fastq_units_local_command(sub_args)
    sbatch_command = [
        "sbatch",
        "--parsable",
        "--job-name",
        sub_args.job_name,
        "--cpus-per-task",
        DEFAULT_STAGE_SLURM_CPUS,
        "--mem",
        DEFAULT_STAGE_SLURM_MEM,
        "--time",
        DEFAULT_STAGE_SLURM_TIME,
        "--output",
        log_path,
        "--error",
        log_path,
        "--chdir",
        cwd,
        "--wrap",
        shlex.join(local_command),
    ]

    try:
        result = subprocess.run(
            sbatch_command,
            check=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
    except FileNotFoundError:
        sys.exit("Failed to submit FASTQ unit staging job: sbatch was not found")
    except subprocess.CalledProcessError as error:
        details = "\n".join(
            stream.strip() for stream in (error.stdout, error.stderr) if stream
        )
        message = "Failed to submit FASTQ unit staging job with sbatch"
        if details:
            message = f"{message}:\n{details}"
        sys.exit(message)

    job_id = _slurm_job_id(result.stdout)
    print(f"Submitted FASTQ unit staging job: {job_id}")
    print(f"Progress log: {log_path.replace('%j', job_id)}")


def _source_stats(unit, progress=_noop_progress):
    r1 = Path(unit.r1)
    r2 = Path(unit.r2)
    for source in (r1, r2):
        if not source.is_file():
            raise FileNotFoundError(f"FASTQ file does not exist: {source}")

    progress(f"  counting R1 records: {r1}")
    r1_records = count_fastq_records(r1)
    progress(f"  counting R2 records: {r2}")
    r2_records = count_fastq_records(r2)
    if r1_records != r2_records:
        raise ValueError(
            f"{unit.unit}: R1/R2 record count mismatch "
            f"({r1_records} != {r2_records})"
        )

    progress(f"  checksumming R1: {r1}")
    r1_sha256 = sha256_file(r1)
    progress(f"  checksumming R2: {r2}")
    r2_sha256 = sha256_file(r2)
    progress(f"  finished {unit.unit}: {r1_records} read pairs")

    return [
        {
            "sample": unit.sample,
            "library": unit.library,
            "unit": unit.unit,
            "read": "R1",
            "source": unit.r1,
            "records": r1_records,
            "sha256": r1_sha256,
        },
        {
            "sample": unit.sample,
            "library": unit.library,
            "unit": unit.unit,
            "read": "R2",
            "source": unit.r2,
            "records": r2_records,
            "sha256": r2_sha256,
        },
    ]


def _check_source_files(unit):
    for source in (Path(unit.r1), Path(unit.r2)):
        if not source.is_file():
            raise FileNotFoundError(f"FASTQ file does not exist: {source}")


def validate_units(units, collect_stats=True, progress=_noop_progress):
    units = list(units)
    seen_sources = {}
    stats = []
    for index, unit in enumerate(units, start=1):
        if collect_stats:
            progress(
                f"[{index}/{len(units)}] Auditing FASTQ unit "
                f"{unit.sample}/{unit.unit}"
            )
        for source in (unit.r1, unit.r2):
            source_path = str(Path(source).resolve(strict=False))
            if source_path in seen_sources:
                raise ValueError(
                    f"FASTQ file is used by more than one unit: {source}"
                )
            seen_sources[source_path] = unit.unit
        if Path(unit.r1).resolve(strict=False) == Path(unit.r2).resolve(strict=False):
            raise ValueError(f"{unit.unit}: r1 and r2 must be different files")
        if collect_stats:
            stats.extend(_source_stats(unit, progress=progress))
        else:
            _check_source_files(unit)
    return stats


def _staged_unit(unit, outdir):
    unit_dir = Path(outdir) / "units" / unit.sample
    return replace(
        unit,
        r1=str(unit_dir / f"{unit.unit}.R1.fastq.gz"),
        r2=str(unit_dir / f"{unit.unit}.R2.fastq.gz"),
    )


def _ensure_writeable(path, force):
    if not os.path.lexists(path):
        return
    if not force:
        raise FileExistsError(f"Output path already exists: {path}")
    if os.path.isdir(path) and not os.path.islink(path):
        raise IsADirectoryError(f"Refusing to replace directory: {path}")
    os.unlink(path)


def _write_tsv(path, fieldnames, rows):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def write_outputs(staged_units, stats, outdir):
    outdir = Path(outdir)
    manifest_rows = [
        {
            "sample": unit.sample,
            "library": unit.library,
            "unit": unit.unit,
            "r1": unit.r1,
            "r2": unit.r2,
            "rgid": unit.rgid,
            "rgpu": unit.rgpu,
            "rgpl": unit.rgpl,
        }
        for unit in staged_units
    ]
    _write_tsv(
        outdir / "fastq_units.tsv",
        ["sample", "library", "unit", "r1", "r2", "rgid", "rgpu", "rgpl"],
        manifest_rows,
    )
    _write_tsv(
        outdir / "fastq_units.audit.tsv",
        ["sample", "library", "unit", "read", "source", "records", "sha256"],
        stats,
    )
    _write_tsv(
        outdir / "fastq_units.counts.tsv",
        ["sample", "library", "unit", "read", "source", "records"],
        [
            {
                k: row[k]
                for k in ("sample", "library", "unit", "read", "source", "records")
            }
            for row in stats
        ],
    )
    _write_tsv(
        outdir / "fastq_units.sha256.tsv",
        ["sample", "library", "unit", "read", "source", "sha256"],
        [
            {
                k: row[k]
                for k in ("sample", "library", "unit", "read", "source", "sha256")
            }
            for row in stats
        ],
    )


def stage_units(units, outdir, force=False, dry_run=False, progress=_noop_progress):
    units = list(units)
    if dry_run:
        progress(f"Validating {len(units)} FASTQ units")
    else:
        progress(f"Auditing {len(units)} FASTQ units")
    stats = validate_units(
        units,
        collect_stats=not dry_run,
        progress=progress,
    )
    outdir = Path(outdir)
    staged_units = [_staged_unit(unit, outdir) for unit in units]

    output_paths = []
    for unit in staged_units:
        output_paths.extend([unit.r1, unit.r2])
    output_paths.extend(
        [
            outdir / "fastq_units.tsv",
            outdir / "fastq_units.audit.tsv",
            outdir / "fastq_units.counts.tsv",
            outdir / "fastq_units.sha256.tsv",
        ]
    )
    if dry_run:
        return staged_units

    progress(f"Creating staged FASTQ unit symlinks in {outdir}")
    for output_path in output_paths:
        _ensure_writeable(output_path, force)

    outdir.mkdir(parents=True, exist_ok=True)
    for source_unit, staged_unit in zip(units, staged_units):
        Path(staged_unit.r1).parent.mkdir(parents=True, exist_ok=True)
        progress(f"  linking {staged_unit.r1} -> {source_unit.r1}")
        os.symlink(os.path.realpath(source_unit.r1), staged_unit.r1)
        progress(f"  linking {staged_unit.r2} -> {source_unit.r2}")
        os.symlink(os.path.realpath(source_unit.r2), staged_unit.r2)

    progress(f"Writing FASTQ unit manifest and audit files in {outdir}")
    write_outputs(staged_units, stats, outdir)
    progress(f"Staged {len(staged_units)} FASTQ units")
    return staged_units


def read_manifest(path):
    manifest_path = Path(path).expanduser().resolve(strict=False)
    with manifest_path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = REQUIRED_COLUMNS.difference(reader.fieldnames or [])
        if missing:
            raise ValueError(
                "FASTQ unit manifest is missing required columns: "
                + ", ".join(sorted(missing))
            )

        rows = []
        seen_units = set()
        seen_rgids = set()
        for line_number, record in enumerate(reader, start=2):
            sample = _require_value(record, "sample", line_number)
            library = _require_value(record, "library", line_number)
            unit = _require_value(record, "unit", line_number)
            r1 = _require_value(record, "r1", line_number)
            r2 = _require_value(record, "r2", line_number)

            for field, value in (
                ("sample", sample),
                ("library", library),
                ("unit", unit),
            ):
                _require_safe_identifier(field, value, line_number)

            if unit in seen_units:
                raise ValueError(f"Line {line_number}: duplicate unit '{unit}'")
            seen_units.add(unit)

            rgid = _clean(record.get("rgid")) or unit
            rgpu = _clean(record.get("rgpu")) or unit
            rgpl = _clean(record.get("rgpl")) or DEFAULT_PLATFORM
            for field, value in (("rgid", rgid), ("rgpu", rgpu), ("rgpl", rgpl)):
                _require_safe_identifier(field, value, line_number)

            if rgid in seen_rgids:
                raise ValueError(
                    f"Line {line_number}: duplicate read group ID '{rgid}'"
                )
            seen_rgids.add(rgid)

            rows.append(
                FastqUnit(
                    sample=sample,
                    library=library,
                    unit=unit,
                    r1=_resolve_path(r1, manifest_path),
                    r2=_resolve_path(r2, manifest_path),
                    rgid=rgid,
                    rgpu=rgpu,
                    rgpl=rgpl,
                )
            )

        if not rows:
            raise ValueError("FASTQ unit manifest does not contain any units")

    return rows


def _append_once(values, value):
    if value not in values:
        values.append(value)


def get_fastq_unit_bind_paths(manifest_path):
    bindpaths = []
    for unit in read_manifest(manifest_path):
        for fastq in (unit.r1, unit.r2):
            _append_once(bindpaths, os.path.dirname(os.path.abspath(fastq)))
            _append_once(
                bindpaths,
                os.path.dirname(os.path.abspath(os.path.realpath(fastq))),
            )
    return bindpaths


def add_fastq_unit_rawdata_information(config, manifest_path):
    manifest_path = os.path.abspath(os.path.expanduser(manifest_path))
    config["project"]["nends"] = 2
    config["project"]["filetype"] = "paired-end"
    config["project"]["datapath"] = ",".join(get_fastq_unit_bind_paths(manifest_path))
    config["input_params"]["FASTQ_UNITS"] = manifest_path
    return config


def stage_fastq_units(sub_args):
    units = read_manifest(sub_args.manifest)
    if sub_args.mode == "slurm":
        submit_stage_fastq_units(sub_args)
        return

    staged = stage_units(
        units,
        sub_args.outdir,
        force=sub_args.force,
        dry_run=sub_args.dry_run,
        progress=_noop_progress if sub_args.dry_run else _stderr_progress,
    )

    if sub_args.dry_run:
        print("sample\tlibrary\tunit\tr1\tr2\trgid\trgpu\trgpl")
        for unit in staged:
            print(
                "\t".join(
                    [
                        unit.sample,
                        unit.library,
                        unit.unit,
                        unit.r1,
                        unit.r2,
                        unit.rgid,
                        unit.rgpu,
                        unit.rgpl,
                    ]
                )
            )
    else:
        print(f"Staged {len(staged)} FASTQ units in {sub_args.outdir}")
