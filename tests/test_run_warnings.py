import warnings
from pathlib import Path


def test_run_has_no_invalid_escape_warnings():
    source = Path(__file__).resolve().parents[1] / "src" / "xavier" / "run.py"
    with warnings.catch_warnings():
        warnings.simplefilter("error", DeprecationWarning)
        warnings.simplefilter("error", SyntaxWarning)
        compile(source.read_bytes(), str(source), "exec")
