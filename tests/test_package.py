"""Package import and version-consistency checks.

The version string lives in four places: ``pyproject.toml`` (what PyPI and
``pip show`` report), ``bvidfe.__version__`` (what ``bvidfe --version``
prints; kept as a literal because the Streamlit Cloud deployment runs from
a source checkout without installing the package, so package metadata is
unavailable there), ``CITATION.cff`` and the README BibTeX entry. v0.2.0
shipped with all four disagreeing; this test keeps them in lockstep.
The same goes for the dependency ranges ``requirements.txt`` repeats and the
ruff and black versions ``.pre-commit-config.yaml`` repeats.
"""

import re
from pathlib import Path

import pytest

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


@pytest.mark.parametrize(
    "tool, repo", [("ruff", "astral-sh/ruff-pre-commit"), ("black", "psf/black")]
)
def test_pre_commit_hooks_run_the_pinned_versions(tool, repo):
    """CI runs the ``dev`` pin, a local commit the hook; Dependabot bumps only
    the pin (#221)."""
    (pin,) = [r for r in _pyproject_list("dev") if re.match(rf"{tool}\b", r)]
    hook = re.search(
        rf"repo: https://github\.com/{repo}\n\s*rev: v?(\S+)", _read(".pre-commit-config.yaml")
    )
    assert hook, f"no {repo} hook in .pre-commit-config.yaml"
    assert pin == f"{tool}=={hook.group(1)}", (
        f"pyproject.toml pins {pin} but the pre-commit hook runs {hook.group(1)}: "
        f"set the rev of {repo} in .pre-commit-config.yaml to the pinned version"
    )


def test_ci_tests_every_python_of_the_classifiers():
    """And nothing else: a classifier is a claim that the version works."""
    versions = r"Programming Language :: Python :: (3\.\d+)"
    declared = re.findall(versions, " ".join(_pyproject_list("classifiers")))
    matrix = _read(".github/workflows/tests.yml").split("matrix:")[1].split("runs-on:")[0]
    assert set(re.findall(r'"(3\.\d+)"', matrix)) == set(declared)
