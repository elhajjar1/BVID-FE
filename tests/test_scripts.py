"""The helper scripts in ``scripts/`` (issue #218)."""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pytest

from bvidfe.viz.anim.frame import layup_label

REPO_ROOT = Path(__file__).resolve().parent.parent
SCHEMAS = ["analysis_config.json", "analysis_results.json"]


def _load(name):
    spec = importlib.util.spec_from_file_location(name, REPO_ROOT / "scripts" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_generate_schemas_out_dir_outside_the_repository(tmp_path, capsys):
    """It wrote the first file, then raised ValueError from ``relative_to``."""
    gen = _load("generate_schemas")
    out = tmp_path / "schemas"
    assert gen.main(["--out-dir", str(out)]) == 0
    assert sorted(p.name for p in out.iterdir()) == SCHEMAS
    printed = capsys.readouterr().out
    for name in SCHEMAS:
        assert str((out / name).resolve()) in printed
        assert json.loads((out / name).read_text()) == json.loads(
            (REPO_ROOT / "docs" / "schemas" / name).read_text()
        )
    assert gen.main(["--check", "--out-dir", str(out)]) == 0
    (out / SCHEMAS[0]).write_text("{}\n")
    assert gen.main(["--check", "--out-dir", str(out)]) == 1
    assert str((out / SCHEMAS[0]).resolve()) in capsys.readouterr().err


def test_generate_schemas_names_repository_files_relative_to_it(monkeypatch, capsys):
    """Also for a relative ``--out-dir``, which raised as well."""
    monkeypatch.chdir(REPO_ROOT)
    gen = _load("generate_schemas")
    assert gen._display(Path("docs/schemas/a.json")) == str(Path("docs/schemas/a.json"))
    assert gen.main(["--check"]) == 0


@pytest.mark.parametrize("name, args", [("self_test", []), ("benchmark", ["--skip-fe3d"])])
def test_printed_layup_is_the_one_that_runs(name, args, monkeypatch, capsys):
    """Both printed ``[0/45/-45/90]_2s`` (16 plies) for an 8-ply panel."""
    mod = _load(name)
    seen = []

    class Spy(mod.BvidAnalysis):
        def __init__(self, config):
            seen.append(tuple(config.layup_deg))
            super().__init__(config)

    monkeypatch.setattr(mod, "BvidAnalysis", Spy)
    monkeypatch.setattr(sys, "argv", [f"{name}.py", *args])
    assert mod.main() == 0
    (layup,) = set(seen)
    label = layup_label(layup).replace("]", "]_")  # "[...]_s", as the scripts write it
    assert f" {label}," in capsys.readouterr().out
