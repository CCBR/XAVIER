import subprocess
from pathlib import Path


SNAKEFILE = Path(__file__).resolve().parents[1] / "workflow" / "Snakefile"


def _extract_f_string(name, text):
    return text.split(f'{name} = f"""', 1)[1].split('"""', 1)[0]


def test_onsuccess_cleanup_tolerates_missing_optional_outputs(tmp_path):
    (tmp_path / "bams" / "chrom_split").mkdir(parents=True)
    (tmp_path / "somatic_paired" / "SNP_Indels" / "T_001" / "chrom_split").mkdir(
        parents=True
    )

    cleanup = _extract_f_string("cleanup", SNAKEFILE.read_text())
    subprocess.run(
        ["bash", "-e", "-u", "-o", "pipefail", "-c", cleanup],
        cwd=tmp_path,
        check=True,
    )

    assert not (tmp_path / "bams" / "chrom_split").exists()
    assert not (
        tmp_path / "somatic_paired" / "SNP_Indels" / "T_001" / "chrom_split"
    ).exists()
