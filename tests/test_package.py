"""Package import and version-consistency checks.

The version string lives in four places: ``pyproject.toml`` (what PyPI and
``pip show`` report), ``bvidfe.__version__`` (what ``bvidfe --version``
prints; kept as a literal because the Streamlit Cloud deployment runs from
a source checkout without installing the package, so package metadata is
unavailable there), ``CITATION.cff`` and the README BibTeX entry. v0.2.0
shipped with all four disagreeing; this test keeps them in lockstep.
The same goes for the dependency ranges ``requirements.txt`` repeats.
"""

import re
from pathlib import Path

import bvidfe

_ROOT = Path(__file__).resolve().parents[1]


def _read(name: str) -> str:
    return (_ROOT / name).read_text(encoding="utf-8")


def _pyproject_version() -> str:
    match = re.search(r'^version\s*=\s*"([^"]+)"', _read("pyproject.toml"), re.MULTILINE)
    assert match, "no [project] version line in pyproject.toml"
    return match.group(1)


def test_bvidfe_importable():
    assert isinstance(bvidfe.__version__, str) and bvidfe.__version__


def test_dunder_version_matches_pyproject():
    assert bvidfe.__version__ == _pyproject_version()


def test_citation_cff_version_matches_pyproject():
    match = re.search(r"^version:\s*(\S+)", _read("CITATION.cff"), re.MULTILINE)
    assert match, "no version field in CITATION.cff"
    assert match.group(1).strip("\"'") == _pyproject_version()


def test_readme_bibtex_version_matches_pyproject():
    match = re.search(r"^\s*version\s*=\s*\{([^}]+)\}", _read("README.md"), re.MULTILINE)
    assert match, "no version field in the README BibTeX entry"
    assert match.group(1) == _pyproject_version()


def _pyproject_list(key: str) -> list[str]:
    """The strings of the list ``key = [...]`` in ``pyproject.toml`` (tomllib
    needs Python 3.11)."""
    match = re.search(rf"^{key}\s*=\s*\[(.*?)\]\s*$", _read("pyproject.toml"), re.M | re.S)
    assert match, f"no {key} list in pyproject.toml"
    lines = [line.split("#")[0] for line in match.group(1).splitlines()]
    return re.findall(r'"([^"]+)"', "\n".join(lines))


def test_requirements_txt_has_the_ranges_of_pyproject():
    """Streamlit Cloud installs ``requirements.txt``, pip users the ranges in
    ``pyproject.toml``; the CI ``lowest`` cell tests the latter (#219)."""
    lines = [line.split("#")[0].strip() for line in _read("requirements.txt").splitlines()]
    declared = [r for key in ("dependencies", "app", "anim") for r in _pyproject_list(key)]
    assert sorted(line for line in lines if line) == sorted(declared)
