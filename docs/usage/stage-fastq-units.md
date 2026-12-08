# <code>xavier <b>stage-fastq-units</b></code>

## 1. About

Use `xavier stage-fastq-units` when one biological sample was delivered as
multiple paired FASTQ files and each pair should keep a distinct SAM/BAM read
group.

This mode is for repeated sequencing, top-up sequencing, and lane-split FASTQs
such as these:

```text
T_382190 delivery 1 R1/R2
T_382190 delivery 2 R1/R2
N_382190 delivery 1 R1/R2
```

The command does not concatenate FASTQs. Instead, a user-reviewed TSV manifest
declares the relationship between biological samples, physical libraries, and
FASTQ pairs:

```text
sample -> library -> sequencing unit -> R1/R2 FASTQs
```

`stage-fastq-units` validates that manifest, checks the paired FASTQs, writes
one symlink pair per sequencing unit, and creates a normalized
`fastq_units.tsv` that can be passed to:

```bash
xavier run --fastq-units staged_fastq_units/fastq_units.tsv ...
```

## 2. Workflow

Legacy FASTQ mode treats each normalized R1/R2 basename as one sample:

```text
sample.R1/R2.fastq.gz
  -> trimmomatic
  -> bwa mem with one sample-level read group
  -> BQSR
  -> bams/final_bams/{sample}.bam
```

FASTQ-unit mode keeps each raw FASTQ pair separate until all unit BAMs for a
biological sample can be merged:

```text
unit1.R1/R2.fastq.gz
  -> trim
  -> bwa mem with @RG ID:unit1 SM:sample LB:library PU:unit1
  -> unit1.raw_map.bam

unit2.R1/R2.fastq.gz
  -> trim
  -> bwa mem with @RG ID:unit2 SM:sample LB:library PU:unit2
  -> unit2.raw_map.bam

all unit BAMs for the same sample
  -> MarkDuplicates once per sample
  -> BQSR once per sample
  -> bams/final_bams/{sample}.bam
```

The final BAM still has one file per biological sample, but the unit-specific
read groups are preserved.

## 3. Manifest

Create a tab-delimited manifest with one row per R1/R2 FASTQ pair.

| Column    | Required | BAM tag               | Description                                                                                      |
| --------- | -------: | --------------------- | ------------------------------------------------------------------------------------------------ |
| `sample`  |      yes | `SM`                  | Biological sample ID. All units from the same sample share this value.                           |
| `library` |      yes | `LB`                  | Physical library or capture prep. Re-sequenced units from the same prep should share this value. |
| `unit`    |      yes | default `ID` and `PU` | Stable sequencing-unit name. This must be unique in the manifest.                                |
| `r1`      |      yes |                       | Path to the R1 FASTQ. Relative paths are resolved from the manifest directory.                   |
| `r2`      |      yes |                       | Path to the R2 FASTQ. Relative paths are resolved from the manifest directory.                   |
| `rgid`    |       no | `ID`                  | Read-group ID. Defaults to `unit`.                                                               |
| `rgpu`    |       no | `PU`                  | Platform unit. Defaults to `unit`.                                                               |
| `rgpl`    |       no | `PL`                  | Sequencing platform. Defaults to `ILLUMINA`.                                                     |

`sample`, `library`, `unit`, `rgid`, `rgpu`, and `rgpl` may contain only
letters, numbers, `.`, `_`, or `-`. Keeping these values path-safe also keeps
them safe in Snakemake wildcards and BWA read-group strings.

### 3.1 Minimal Manifest

The optional read-group fields can be omitted. XAVIER will add `rgid`, `rgpu`,
and `rgpl` to the staged manifest.

```tsv
sample	library	unit	r1	r2
T_382190	T_382190_lib1	T_382190.23255NLT4_L4	/data/raw/T_382190_L4_R1.fq.gz	/data/raw/T_382190_L4_R2.fq.gz
T_382190	T_382190_lib1	T_382190.23277YLT4_L5	/data/raw/T_382190_L5_R1.fq.gz	/data/raw/T_382190_L5_R2.fq.gz
N_382190	N_382190_lib1	N_382190.23255NLN4_L4	/data/raw/N_382190_L4_R1.fq.gz	/data/raw/N_382190_L4_R2.fq.gz
```

### 3.2 Explicit Read Groups

Use `rgpu` when the flowcell and lane are known and should be different from
the broader unit name.

```tsv
sample	library	unit	r1	r2	rgid	rgpu	rgpl
T_382190	T_382190_lib1	T_382190.23255NLT4_L4	/data/raw/T_382190_L4_R1.fq.gz	/data/raw/T_382190_L4_R2.fq.gz	T_382190.23255NLT4_L4	23255NLT4.L4	ILLUMINA
T_382190	T_382190_lib1	T_382190.23277YLT4_L5	/data/raw/T_382190_L5_R1.fq.gz	/data/raw/T_382190_L5_R2.fq.gz	T_382190.23277YLT4_L5	23277YLT4.L5	ILLUMINA
```

## 4. Validate And Stage FASTQs

Run a dry run first:

```bash
xavier stage-fastq-units \
  --manifest raw_fastq_units.tsv \
  --outdir staged_fastq_units \
  --dry-run
```

If validation succeeds, stage the FASTQs:

```bash
xavier stage-fastq-units \
  --manifest raw_fastq_units.tsv \
  --outdir staged_fastq_units
```

The output directory contains stable symlinks and audit files:

```text
staged_fastq_units/
  fastq_units.tsv
  fastq_units.audit.tsv
  fastq_units.counts.tsv
  fastq_units.sha256.tsv
  units/
    T_382190/
      T_382190.23255NLT4_L4.R1.fastq.gz -> /data/raw/T_382190_L4_R1.fq.gz
      T_382190.23255NLT4_L4.R2.fastq.gz -> /data/raw/T_382190_L4_R2.fq.gz
      T_382190.23277YLT4_L5.R1.fastq.gz -> /data/raw/T_382190_L5_R1.fq.gz
      T_382190.23277YLT4_L5.R2.fastq.gz -> /data/raw/T_382190_L5_R2.fq.gz
```

Existing symlinks and audit files are refused by default. Add `--force` only
when the staged directory should be replaced.

### Submit Staging To SLURM

Counting and checksumming many WES FASTQs can outlive an interactive shell. Add
`--mode slurm` to submit the same staging audit as a batch job:

```bash
xavier stage-fastq-units \
  --manifest fastq_units.raw.tsv \
  --outdir staged_fastq_units \
  --mode slurm \
  --job-name xavier:stage-fastq-units
```

The submitter validates the manifest, creates a SLURM job, and prints the log
path in the directory where the command was submitted:

```text
Submitted FASTQ unit staging job: 12345
Progress log: /path/to/submission/stage-fastq-units-12345.log
```

The batch job reruns `stage-fastq-units` in local mode and writes both stdout
and stderr to that log, including the per-unit count, checksum, and symlink
progress messages.

## 5. Run XAVIER

Use the staged manifest from the previous step as the XAVIER input. Do not pass
the raw manifest.

```bash
xavier run \
  --runmode init \
  --fastq-units staged_fastq_units/fastq_units.tsv \
  --pairs pairs.tsv \
  --output xavier_out \
  --genome hg38 \
  --targets resources/Agilent_SSv8_allExons_hg38.bed \
  --mode slurm \
  --tmp-dir '/lscratch/${SLURM_JOB_ID}'
```

Then dry-run and run the same output directory:

```bash
xavier run \
  --runmode dryrun \
  --fastq-units staged_fastq_units/fastq_units.tsv \
  --pairs pairs.tsv \
  --output xavier_out \
  --genome hg38 \
  --targets resources/Agilent_SSv8_allExons_hg38.bed \
  --mode slurm \
  --tmp-dir '/lscratch/${SLURM_JOB_ID}'

xavier run \
  --runmode run \
  --fastq-units staged_fastq_units/fastq_units.tsv \
  --pairs pairs.tsv \
  --output xavier_out \
  --genome hg38 \
  --targets resources/Agilent_SSv8_allExons_hg38.bed \
  --mode slurm \
  --tmp-dir '/lscratch/${SLURM_JOB_ID}'
```

`--fastq-units` and `--input` are mutually exclusive. Use `--input` for normal
single-pair sample FASTQs or sample BAMs, and use `--fastq-units` when a sample
has multiple FASTQ units that need distinct read groups.

## 6. Confirm Read Groups

After a test run, inspect the final BAM header:

```bash
samtools view -H xavier_out/bams/final_bams/T_382190.bam | grep "^@RG"
```

Expected read groups for the two-unit tumor example:

```text
@RG	ID:T_382190.23255NLT4_L4	SM:T_382190	PL:ILLUMINA	LB:T_382190_lib1	PU:23255NLT4.L4	CN:hgsc	DS:wes
@RG	ID:T_382190.23277YLT4_L5	SM:T_382190	PL:ILLUMINA	LB:T_382190_lib1	PU:23277YLT4.L5	CN:hgsc	DS:wes
```

All read groups for one final BAM should have the same `SM`, while `ID` and
`PU` should identify the individual sequencing units.

FASTQ-unit runs also retain the GATK `MarkDuplicates` metrics for each merged
sample in `xavier_out/QC/MarkDuplicates/{sample}.markduplicates_metrics.txt`.

## 7. Validation Errors

`stage-fastq-units` stops before writing outputs when it finds:

- a missing required column: `sample`, `library`, `unit`, `r1`, or `r2`
- a blank required value
- an empty manifest
- unsafe identifiers
- duplicate `unit` values
- duplicate `rgid` values
- a missing FASTQ file
- the same FASTQ assigned to more than one unit
- the same path used for both `r1` and `r2`
- a malformed or empty gzipped FASTQ
- unequal R1/R2 FASTQ record counts

Fix the manifest or FASTQ inputs and rerun `stage-fastq-units`. The original
FASTQs are never rewritten or concatenated.
