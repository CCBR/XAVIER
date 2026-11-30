import csv
import os


REQUIRED_COLUMNS = {"sample", "library", "unit", "r1", "r2"}
DEFAULT_PLATFORM = "ILLUMINA"


def read_fastq_units(path):
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = REQUIRED_COLUMNS.difference(reader.fieldnames or [])
        if missing:
            raise ValueError(
                "FASTQ unit manifest is missing required columns: "
                + ", ".join(sorted(missing))
            )

        rows = []
        seen = set()
        for line_number, record in enumerate(reader, start=2):
            row = {
                column: (record.get(column) or "").strip()
                for column in REQUIRED_COLUMNS
            }
            row.update(
                {
                    "rgid": (record.get("rgid") or "").strip() or row["unit"],
                    "rgpu": (record.get("rgpu") or "").strip() or row["unit"],
                    "rgpl": (record.get("rgpl") or "").strip() or DEFAULT_PLATFORM,
                }
            )
            key = (row["sample"], row["unit"])
            if key in seen:
                raise ValueError(
                    "Line {}: duplicate FASTQ unit '{}' for sample '{}'".format(
                        line_number,
                        row["unit"],
                        row["sample"],
                    )
                )
            seen.add(key)
            rows.append(row)

    return rows


def samples(units):
    names = []
    for unit in units:
        sample = unit["sample"]
        if sample not in names:
            names.append(sample)
    return names


def units_for_sample(units, sample):
    return [unit["unit"] for unit in units if unit["sample"] == sample]


def _find_unit(units, sample, unit_name):
    for unit in units:
        if unit["sample"] == sample and unit["unit"] == unit_name:
            return unit
    raise KeyError("No FASTQ unit '{}' found for sample '{}'".format(unit_name, sample))


def fastq_for_unit(units, sample, unit_name, read):
    return _find_unit(units, sample, unit_name)[read]


def read_group_for_unit(units, sample, unit_name):
    unit = _find_unit(units, sample, unit_name)
    return (
        r"@RG\tID:{rgid}\tSM:{sample}\tPL:{rgpl}\tLB:{library}"
        r"\tPU:{rgpu}\tCN:hgsc\tDS:wes"
    ).format(**unit)


def fastq_unit_bams(units, sample, output_bamdir):
    return [
        os.path.join(
            str(output_bamdir),
            "preprocessing",
            "fastq_units",
            sample,
            "{}.raw_map.bam".format(unit_name),
        )
        for unit_name in units_for_sample(units, sample)
    ]


def _fastq_unit_output_files(units, base_dir, *parts):
    return [
        os.path.join(
            str(base_dir),
            *(part.format(**unit) for part in parts),
        )
        for unit in units
    ]


def fastq_unit_fc_lane_files(units, output_fqdir):
    return _fastq_unit_output_files(
        units,
        output_fqdir,
        "fastq_units",
        "{sample}",
        "{unit}.fastq.info.txt",
    )


def fastq_unit_fqscreen_files(units, output_qcdir):
    return _fastq_unit_output_files(
        units,
        output_qcdir,
        "FQscreen",
        "fastq_units",
        "{sample}",
        "{unit}.R2.trimmed_screen.txt",
    )


def fastq_unit_kraken_files(units, output_qcdir):
    return _fastq_unit_output_files(
        units,
        output_qcdir,
        "kraken",
        "fastq_units",
        "{sample}",
        "{unit}.trimmed.kraken_bacteria.krona.html",
    )
