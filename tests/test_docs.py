"""The code in the documentation runs (plan step S6.1)."""

import re
from pathlib import Path

import matplotlib
import pytest

ROOT = Path(__file__).resolve().parents[1]
QUICKSTART = ROOT / "docs" / "quickstart.md"


def _blocks() -> list[str]:
    if not QUICKSTART.exists():  # e.g. an sdist, which has no docs/
        return []
    return re.findall(r"```python\n(.*?)```", QUICKSTART.read_text(encoding="utf-8"), re.S)


def test_quickstart_has_examples():
    if not QUICKSTART.exists():
        pytest.skip("docs/ not available")
    assert len(_blocks()) == 3


@pytest.mark.parametrize("index", range(3))
def test_quickstart_example_runs(index, request, tmp_path, monkeypatch):
    blocks = _blocks()
    if index >= len(blocks):
        pytest.skip("docs/ not available")
    code = blocks[index]
    if "io import reference" in code:
        request.getfixturevalue("ref_root")  # skips without the MATLAB reference data
    matplotlib.use("Agg")
    monkeypatch.chdir(tmp_path)
    exec(compile(code, f"{QUICKSTART.name}, example {index + 1}", "exec"), {})


def test_readme_example_runs():
    readme = ROOT / "README.md"
    if not readme.exists():
        pytest.skip("README.md not available")
    (code,) = re.findall(r"```python\n(.*?)```", readme.read_text(encoding="utf-8"), re.S)
    scope: dict = {}
    exec(compile(code, "README.md", "exec"), scope)
    assert scope["np"].ravel(scope["B"])[2] == pytest.approx(0.0427, rel=0.02)
