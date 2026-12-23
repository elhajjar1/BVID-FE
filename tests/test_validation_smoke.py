"""Smoke tests for the validation harness."""

import subprocess
import sys
from pathlib import Path

import pytest


def test_validator_module_imports():
    import importlib.util
    import sys

    spec = importlib.util.spec_from_file_location(
        "validate_bvid_public",
        Path(__file__).parent.parent / "validation" / "validate_bvid_public.py",
    )
    mod = importlib.util.module_from_spec(spec)
    # Register in sys.modules before exec so @dataclass can resolve cls.__module__
    # on Python 3.9 (needed when loading a file outside any package).
    sys.modules["validate_bvid_public"] = mod
    try:
        spec.loader.exec_module(mod)
    finally:
        sys.modules.pop("validate_bvid_public", None)
    assert hasattr(mod, "DatasetCase")
    assert hasattr(mod, "run_dataset")
    assert hasattr(mod, "main")


def test_validator_runs_synthetic_dataset():
    res = subprocess.run(
        [
            sys.executable,
            "validation/validate_bvid_public.py",
            "--dataset",
            "synthetic_selfcheck",
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert res.returncode == 0, res.stderr
    assert "synthetic_selfcheck" in res.stdout
    assert "MAE" in res.stdout


def test_validator_gate_passes_on_synthetic_dataset():
    res = subprocess.run(
        [
            sys.executable,
            "validation/validate_bvid_public.py",
            "--dataset",
            "synthetic_selfcheck",
            "--gate",
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert res.returncode == 0, res.stderr


def _load_validator():
    import importlib.util

    spec = importlib.util.spec_from_file_location(
        "validate_bvid_public",
        Path(__file__).parent.parent / "validation" / "validate_bvid_public.py",
    )
    mod = importlib.util.module_from_spec(spec)
    sys.modules["validate_bvid_public"] = mod
    try:
        spec.loader.exec_module(mod)
    finally:
        sys.modules.pop("validate_bvid_public", None)
    return mod


_CASE = {
    "material": "AS4/8552",
    "layup_deg": [45, 0, -45, 90, 90, -45, 0, 45],
    "ply_thickness_mm": 0.188,
    "panel_Lx_mm": 150.0,
    "panel_Ly_mm": 100.0,
    "impactor_diameter_mm": 16.0,
    "impactor_mass_kg": 5.5,
    "impact_energy_J": 10.0,
    "measured_strength_MPa": 200.0,
}


@pytest.mark.parametrize("value", ["0", "-1", "two"])
def test_max_cases_must_be_positive(value, capsys):
    """#218: 0 ended in KeyError: 'error_pct', and -1 left out the last case."""
    v = _load_validator()
    with pytest.raises(SystemExit) as exc:
        v.main(["--dataset", "synthetic_selfcheck", "--max-cases", value])
    assert exc.value.code == 2
    assert "--max-cases" in capsys.readouterr().err


def test_max_cases_one_runs_one_case(capsys):
    v = _load_validator()
    assert v.main(["--dataset", "synthetic_selfcheck", "--max-cases", "1"]) == 0
    assert "1 cases" in capsys.readouterr().out


def test_case_requires_impactor_diameter_and_mass():
    import pytest

    v = _load_validator()
    for key in ("impactor_diameter_mm", "impactor_mass_kg"):
        d = {k: val for k, val in _CASE.items() if k != key}
        with pytest.raises(ValueError, match=key):
            v.case_from_dict(d)


def test_case_boundary_and_impactor_shape_reach_the_analysis(monkeypatch):
    v = _load_validator()
    seen = {}
    real = v.BvidAnalysis

    class Spy(real):
        def __init__(self, config):
            seen["config"] = config
            super().__init__(config)

    monkeypatch.setattr(v, "BvidAnalysis", Spy)
    v.run_case(v.case_from_dict(_CASE), "empirical")
    assert seen["config"].panel.boundary == "simply_supported"
    assert seen["config"].impact.impactor.shape == "hemispherical"

    case = v.case_from_dict({**_CASE, "boundary": "clamped", "impactor_shape": "flat"})
    v.run_case(case, "empirical")
    assert seen["config"].panel.boundary == "clamped"
    assert seen["config"].impact.impactor.shape == "flat"


def _measured_datasets():
    """(every measured dataset, the gated ones), by stem, from the harness's
    own loader: a dataset JSON with "kind": "measured" is picked up here
    without editing this file."""
    v = _load_validator()
    paths = v._select_datasets(None, kind="measured")
    gated = [p.stem for p in paths if v.load_dataset(p)[2]["gate"]]
    return [p.stem for p in paths], gated


_MEASURED, _GATED_MEASURED = _measured_datasets()


# The validation job runs these gates on ubuntu / Python 3.11 only; this
# runs them on every cell of the test matrix. In-process (the CLI wrapper is
# exercised by test_validator_gate_passes_on_synthetic_dataset), with
# UserWarnings shown but not fatal, as on the command line.
@pytest.mark.filterwarnings("default::UserWarning")
@pytest.mark.parametrize("tier", ["empirical", "semi_analytical"])
@pytest.mark.parametrize("dataset", _GATED_MEASURED)
def test_measured_gates_pass_for_the_closed_form_tiers(dataset, tier, capsys):
    v = _load_validator()
    rc = v.main(["--dataset", dataset, "--tier", tier, "--gate"])
    out, err = capsys.readouterr()
    assert rc == 0, (tier, out, err)
    assert f"=== {dataset} ({tier})" in out
    assert "ADVISORY" not in out


def test_measured_selects_every_measured_dataset_and_no_synthetic_one():
    v = _load_validator()
    kinds = {p.stem: v.load_dataset(p)[2]["kind"] for p in v._discover_datasets()}
    assert _MEASURED == sorted(k for k, kind in kinds.items() if kind == "measured")
    assert kinds["synthetic_selfcheck"] == "synthetic"
    assert _GATED_MEASURED and set(_GATED_MEASURED) <= set(_MEASURED)


def test_measured_flag_runs_only_the_measured_datasets(tmp_path, monkeypatch, capsys):
    import json

    v = _load_validator()
    for name, kind in (("real", "measured"), ("made_up", "synthetic")):
        (tmp_path / f"{name}.json").write_text(
            json.dumps({"name": name, "kind": kind, "cases": [_CASE]})
        )
    monkeypatch.setattr(v, "DATASET_DIR", tmp_path)
    assert v.main(["--measured"]) == 0
    out = capsys.readouterr().out
    assert "=== real (empirical)" in out and "made_up" not in out
    with pytest.raises(SystemExit):  # --measured and --dataset exclude each other
        v.main(["--measured", "--dataset", "real"])


@pytest.mark.parametrize(
    "extra, message",
    [
        ({}, 'top-level "kind" is missing'),
        ({"kind": "digitized"}, "top-level \"kind\" is 'digitized'"),
    ],
)
def test_dataset_without_a_valid_kind_is_a_clear_error(
    tmp_path, monkeypatch, capsys, extra, message
):
    import json

    v = _load_validator()
    path = tmp_path / "no_kind.json"
    path.write_text(json.dumps({"name": "no_kind", "cases": [_CASE], **extra}))
    with pytest.raises(
        ValueError, match=f"no_kind.json: {message}; set it to 'measured' or 'synthetic'"
    ):
        v.load_dataset(path)

    # The harness checks every selected file before running any case, and
    # reports the bad one without a traceback.
    (tmp_path / "good.json").write_text(
        json.dumps({"name": "good", "kind": "measured", "cases": [_CASE]})
    )
    monkeypatch.setattr(v, "DATASET_DIR", tmp_path)
    for argv in ([], ["--measured"], ["--dataset", "no_kind", "--gate"]):
        assert v.main(argv) == 1
        out, err = capsys.readouterr()
        assert f"Invalid dataset: no_kind.json: {message}" in err
        assert "===" not in out
    assert v.main(["--dataset", "good"]) == 0  # an unselected bad file is not read


def test_reference_index_agrees_with_each_dataset_kind():
    """validation/reference_data.json lists the datasets with a "measured"
    flag; it must not contradict the dataset files' own "kind"."""
    import json

    v = _load_validator()
    index = json.loads((v.DATASET_DIR.parent / "reference_data.json").read_text())
    for entry in index["datasets"]:
        path = v.DATASET_DIR / f"{entry['name']}.json"
        if path.exists():
            kind = v.load_dataset(path)[2]["kind"]
            assert entry["measured"] == (kind == "measured"), entry["name"]


def test_ungated_dataset_reports_its_error_without_failing_the_gate(tmp_path, monkeypatch, capsys):
    import json

    v = _load_validator()
    wrong = {**_CASE, "measured_strength_MPa": 1.0}  # any prediction is far off
    for name, extra in (("gated", {}), ("advisory", {"gate": False, "gate_note": "known miss"})):
        (tmp_path / f"{name}.json").write_text(
            json.dumps(
                {
                    "name": name,
                    "kind": "measured",
                    "target_mae_pct": 10.0,
                    "cases": [wrong],
                    **extra,
                }
            )
        )
    monkeypatch.setattr(v, "DATASET_DIR", tmp_path)

    assert v.main(["--dataset", "advisory", "--gate"]) == 0
    assert "ADVISORY: advisory is not gated. known miss" in capsys.readouterr().out
    assert v.main(["--dataset", "gated", "--gate"]) == 1


def test_validator_runs_several_named_datasets():
    v = _load_validator()
    paths = v._select_datasets(["ncamp_as4_8552_cai", "lovejoy_scotti_im7_8552_cai"])
    assert [p.stem for p in paths] == ["lovejoy_scotti_im7_8552_cai", "ncamp_as4_8552_cai"]


def test_unknown_dataset_name_is_an_error(capsys):
    v = _load_validator()
    assert v.main(["--dataset", "ncamp_as4_8552_cai", "no_such_dataset"]) == 1
    assert "no_such_dataset" in capsys.readouterr().err


def test_measured_pristine_scores_the_knockdown_on_the_measured_scale():
    v = _load_validator()
    plain = v.run_case(v.case_from_dict(_CASE), "empirical")
    anchored = v.run_case(v.case_from_dict({**_CASE, "measured_pristine_MPa": 300.0}), "empirical")
    assert anchored["predicted_knockdown"] == pytest.approx(plain["predicted_knockdown"])
    assert anchored["predicted_MPa"] == pytest.approx(300.0 * plain["predicted_knockdown"])
    assert anchored["error_pct"] == pytest.approx(
        100 * abs(anchored["predicted_MPa"] - 200.0) / 200.0
    )


@pytest.mark.filterwarnings("ignore::UserWarning")
def test_case_impact_panel_reaches_the_analysis(monkeypatch):
    v = _load_validator()
    seen = {}
    real = v.BvidAnalysis

    class Spy(real):
        def __init__(self, config):
            seen["config"] = config
            super().__init__(config)

    monkeypatch.setattr(v, "BvidAnalysis", Spy)
    v.run_case(v.case_from_dict(_CASE), "empirical")
    assert seen["config"].impact_panel is None

    case = {**_CASE, "impact_panel_Lx_mm": 60.0, "impact_panel_Ly_mm": 60.0}
    v.run_case(v.case_from_dict({**case, "impact_boundary": "clamped"}), "empirical")
    p = seen["config"].impact_panel
    assert (p.Lx_mm, p.Ly_mm, p.boundary) == (60.0, 60.0, "clamped")
    v.run_case(v.case_from_dict(case), "empirical")  # boundary defaults to the test panel's
    assert seen["config"].impact_panel.boundary == "simply_supported"


def test_hasebe_dataset_is_advisory_and_runs():
    v = _load_validator()
    name, cases, meta = v.load_dataset(v.DATASET_DIR / "hasebe_t800s_3900_2b_cai.json")
    assert not meta["gate"] and meta["gate_note"]
    assert len(cases) == 343
    assert {c.material for c in cases} == {"T800S/3900-2B"}
    assert all(c.measured_pristine_MPa and c.impact_panel_Lx_mm == 60.0 for c in cases)
    df = v.run_dataset(cases[:5], "empirical")
    assert df["error_pct"].notna().all()


def test_korbelin_tai_dataset_is_advisory_and_fits():
    """The one measured TAI condition, on which tai_notch_fraction is fitted
    (in-sample): both closed-form tiers within 5% MAE, and the predicted
    footprint fills the 30 mm wide impact window."""
    v = _load_validator()
    _, cases, meta = v.load_dataset(v.DATASET_DIR / "korbelin_m21_t800s_tai.json")
    assert not meta["gate"] and meta["gate_note"]
    assert len(cases) == 5
    assert {c.loading for c in cases} == {"tension"}
    assert all(c.measured_pristine_MPa == 1045.3 for c in cases)
    for tier in ("empirical", "semi_analytical"):
        df = v.run_dataset(cases, tier)
        assert df["error_pct"].mean() < 5.0
        assert df["predicted_knockdown"].iloc[0] == pytest.approx(0.875, abs=0.005)


# Cases, the MAE of validation/README.md, and one value of the source: the
# energy (J) and strength (MPa) of a coupon, from the table named.
_OUT_OF_SAMPLE = {
    "sun_hallett_im7_8552_cai": (12, 5.3, (16.0, 185.0)),  # Fig. 2, the largest area
    "rhead_as4_8552_cai": (4, 9.6, (8.0, 349.0)),  # Table 4, 45 outer
    "poe_as4_3501_6_cai": (7, 11.4, (6.78, 260.0)),  # Table I, D01A
    "demuts_as4_3501_6_cai": (3, 33.2, (123.82, 113.7)),  # Table I, 1,908 N/ply
    "portanova_as4_3501_6_cai": (4, 5.1, (20.87, 200.9)),  # Table A1, 29.136 ksi
}


# At 85 J the predicted damage fills the 127 x 76 mm window, with a warning.
@pytest.mark.filterwarnings("ignore:Target DPA")
@pytest.mark.parametrize("dataset", _OUT_OF_SAMPLE)
def test_out_of_sample_datasets_are_advisory_and_score_as_documented(dataset):
    """Nothing in the strength model is fitted to them, so a change of the
    score is a change of the model, to be documented with it. (The damage
    areas of the three AS4/3501-6 sets are in the fit of that card's
    olsson_alpha, issue #231.)"""
    v = _load_validator()
    n, mae, known = _OUT_OF_SAMPLE[dataset]
    _, cases, meta = v.load_dataset(v.DATASET_DIR / f"{dataset}.json")
    assert not meta["gate"] and meta["gate_note"].startswith("Out of sample")
    assert len(cases) == n
    assert known in [(c.impact_energy_J, c.measured_strength_MPa) for c in cases]
    df = v.run_dataset(cases, "empirical")
    assert (df["error_pct"]).abs().mean() == pytest.approx(mae, abs=0.05)
    readme = (v.DATASET_DIR.parent / "README.md").read_text(encoding="utf-8")
    # "Out of sample", or "Out of sample for the strength; ..." where the
    # set's damage areas are in a fit.
    assert f"| {mae}% | {mae}% | Out of sample" in readme


# At 85 J the predicted damage fills the 127 x 76 mm window, with a warning.
@pytest.mark.filterwarnings("ignore:Target DPA")
def test_tension_after_impact_fits_the_coupons_its_hole_is_fitted_to():
    """Issue #229: with the hole a fixed 5% of the footprint width the model
    was 13-30% too strong at barely visible damage and 80-185% above it (MAE
    92.4%). The hole now grows with E / h^1.5; these coupons are in-sample.
    4.1% when fitted; 4.0% once the card took NASA's toughness (issue #231)
    and 4.3% since the area steps at the onset (issue #232), which moved the
    footprints a little and the constants not at all."""
    v = _load_validator()
    _, cases, meta = v.load_dataset(v.DATASET_DIR / "portanova_as4_3501_6_tai.json")
    assert not meta["gate"] and meta["gate_note"].startswith("In-sample")
    assert len(cases) == 12
    assert (85.23, 237.7) in [(c.impact_energy_J, c.measured_strength_MPa) for c in cases]
    df = v.run_dataset(cases, "empirical")
    error = 100 * (df["predicted_MPa"] / df["measured_MPa"] - 1)
    assert error.abs().mean() == pytest.approx(4.3, abs=0.05)
    assert error.abs().max() < 10.0
    bvid = df["note"].str.contains("(BVID)", regex=False)
    assert bvid.sum() == 4
    # No level is left with a bias: barely visible, then the two above it.
    assert abs(error[bvid].mean()) < 3.0 and abs(error[~bvid].mean()) < 3.0
    readme = (v.DATASET_DIR.parent / "README.md").read_text(encoding="utf-8")
    assert "| 4.3% | 4.3% | In-sample for the TAI hole growth" in readme


@pytest.mark.filterwarnings("ignore:Target DPA")
def test_the_fixed_hole_fraction_reproduces_the_old_over_prediction():
    """With the growth switched off (slope 0) the model is the one before
    issue #229, and its error on the same coupons: 93.1% (11 to 188% too
    strong) on today's card, 92.4% (13 to 185%) on the card of that time,
    whose toughness and damage area issues #231 and #232 changed."""
    from dataclasses import replace

    from bvidfe.core.material import MATERIAL_LIBRARY

    v = _load_validator()
    _, cases, _ = v.load_dataset(v.DATASET_DIR / "portanova_as4_3501_6_tai.json")
    card = MATERIAL_LIBRARY["AS4/3501-6"]
    MATERIAL_LIBRARY["AS4/3501-6"] = replace(card, tai_hole_slope_mm=0.0)
    try:
        df = v.run_dataset(cases, "empirical")
    finally:
        MATERIAL_LIBRARY["AS4/3501-6"] = card
    error = 100 * (df["predicted_MPa"] / df["measured_MPa"] - 1)
    assert error.abs().mean() == pytest.approx(93.1, abs=0.05)
    assert (round(error.min()), round(error.max())) == (11, 188)
    old = replace(
        card,
        G_Ic=0.26,
        G_IIc=1.0,
        olsson_alpha=0.0855,
        olsson_onset_share=0.0,
        tai_hole_slope_mm=0.0,
    )
    MATERIAL_LIBRARY["AS4/3501-6"] = old
    try:
        df = v.run_dataset(cases, "empirical")
    finally:
        MATERIAL_LIBRARY["AS4/3501-6"] = card
    error = 100 * (df["predicted_MPa"] / df["measured_MPa"] - 1)
    assert error.abs().mean() == pytest.approx(92.4, abs=0.05)
    assert (round(error.min()), round(error.max())) == (13, 185)


# At 85 J the predicted damage fills the 127 x 76 mm window, with a warning.
@pytest.mark.filterwarnings("ignore:Target DPA")
def test_as4_3501_6_damage_areas_are_what_its_alpha_is_fitted_to():
    """Issues #231 and #232: olsson_alpha of the AS4/3501-6 card (0.0393) puts the
    median predicted / measured damage area at 1.00 over the 22 measured
    areas on that material (Poe 7, Portanova 12, Demuts 3), and no impact
    with measured damage is below the onset any more."""
    import statistics

    v = _load_validator()
    ratios = {}
    for stem in ("poe", "portanova", "demuts"):
        name = f"{stem}_as4_3501_6_{'tai' if stem == 'portanova' else 'cai'}"
        _, cases, _ = v.load_dataset(v.DATASET_DIR / f"{name}.json")
        df = v.run_dataset(cases, "empirical")
        measured = [c.measured_dpa_mm2 for c in cases]
        assert all(m and m > 0 for m in measured)
        ratios[stem] = [p / m for p, m in zip(df["predicted_dpa_mm2"], measured)]
    every = [r for rs in ratios.values() for r in rs]
    assert len(every) == 22 and min(every) > 0
    assert statistics.median(every) == pytest.approx(1.0, abs=0.03)
    per_source = {k: round(statistics.median(rs), 2) for k, rs in ratios.items()}
    assert per_source == {"poe": 0.9, "portanova": 1.14, "demuts": 0.67}


def test_areas_near_the_onset_step_as_measured():
    """Issue #232: the two coupons just above the predicted onset. The model
    gave a third and a quarter of their area and strengths 18% and 25% too
    high; the area now starts at a finite size."""
    v = _load_validator()
    for name, energy_J, ratio, error in (
        ("poe_as4_3501_6_cai", 6.78, 0.64, 2.0),
        ("sun_hallett_im7_8552_cai", 6.0, 0.70, 0.0),
    ):
        _, cases, _ = v.load_dataset(v.DATASET_DIR / f"{name}.json")
        (case,) = [c for c in cases if c.impact_energy_J == energy_J]
        r = v.run_case(case, "empirical")
        assert r["predicted_dpa_mm2"] / case.measured_dpa_mm2 == pytest.approx(ratio, abs=0.01)
        assert 100 * (r["predicted_MPa"] / r["measured_MPa"] - 1) == pytest.approx(error, abs=0.6)


def _is_d7137_coupon(c):
    """The ASTM D7137 CAI coupon: 150 x 100 mm, or 6 x 4 in (152.4 x 101.6)."""
    return (
        c.loading == "compression"
        and 149.0 <= c.panel_Lx_mm <= 153.0
        and 99.0 <= c.panel_Ly_mm <= 102.0
    )


# D7137-sized coupons impacted on another support, which their source gives.
_OTHER_WINDOWS = {
    "portanova_as4_3501_6_cai": (127.0, 76.2, "clamped"),  # NASA CR-198265, p. 10
    "rhead_as4_8552_cai": (125.0, 75.0, "clamped"),  # section 3
}


@pytest.mark.parametrize("dataset", _MEASURED)
def test_astm_coupons_impact_on_the_d7136_window(dataset):
    """A measured D7137 CAI coupon was impacted on the D7136 125 x 75 mm
    simply supported window, or on the one its source gives, so the case
    must say so (impact_panel)."""
    v = _load_validator()
    window = _OTHER_WINDOWS.get(dataset, (125.0, 75.0, "simply_supported"))
    _, cases, _ = v.load_dataset(v.DATASET_DIR / f"{dataset}.json")
    for c in filter(_is_d7137_coupon, cases):
        found = (c.impact_panel_Lx_mm, c.impact_panel_Ly_mm, c.impact_boundary)
        assert found == window, c.note


def test_d7137_coupon_rule_covers_the_astm_datasets():
    """The rule above is not vacuous: it applies to every case of the NCAMP
    and Lovejoy & Scotti (ASTM D7136 / D7137) datasets."""
    v = _load_validator()
    for dataset in ("ncamp_as4_8552_cai", "lovejoy_scotti_im7_8552_cai"):
        _, cases, _ = v.load_dataset(v.DATASET_DIR / f"{dataset}.json")
        assert all(map(_is_d7137_coupon, cases))


def test_dent_summary_is_reported_not_gated(capsys):
    """The validator reports the median predicted / measured dent over the
    cases with a positive measured dent; it does not enter the gate."""
    import pandas as pd

    v = _load_validator()
    df = pd.DataFrame(
        {
            "predicted_dent_mm": [0.2, 0.3, 0.4, 0.1],
            "measured_dent_mm": [0.1, 0.3, 0.8, 0.0],
        }
    )
    s = v.dent_summary(df)
    assert (s["n"], s["n_nonpositive"]) == (3, 1)
    assert s["median"] == pytest.approx(1.0)
    no_dent = pd.DataFrame({"predicted_dent_mm": [0.2], "measured_dent_mm": [None]})
    assert v.dent_summary(no_dent) is None

    row = v.run_case(v.case_from_dict({**_CASE, "measured_dent_mm": 0.25}), "empirical")
    assert row["measured_dent_mm"] == 0.25 and row["predicted_dent_mm"] >= 0.0

    assert v.main(["--dataset", "lovejoy_scotti_im7_8552_cai", "--gate"]) == 0
    out = capsys.readouterr().out
    assert "dent (reported, not gated): median predicted / measured = 1.01" in out


class _FakeAnalysis:
    """Stands in for BvidAnalysis: the result is looked up by impact energy,
    so a synthetic dataset has known knockdowns and pristine strengths."""

    # energy_J -> (knockdown, model pristine strength MPa)
    RESULTS = {1.0: (0.5, 450.0), 2.0: (0.2, 600.0), 3.0: (0.55, 600.0)}

    def __init__(self, config):
        self.energy = config.impact.energy_J

    def run(self):
        from types import SimpleNamespace

        kd, pristine = self.RESULTS[self.energy]
        return SimpleNamespace(
            knockdown=kd,
            pristine_strength_MPa=pristine,
            residual_strength_MPa=kd * pristine,
            dpa_mm2=100.0,
            damage=SimpleNamespace(dent_depth_mm=0.1),
        )


# Case 1: unnotched reference only (scored on the model's strength):
#   predicted 225 against 200 (+12.5%); knockdown 0.5 against 200 / 500 = 0.4
#   (+25%); pristine 450 against 500 (-10%).
# Case 2: scored on measured_pristine_MPa: predicted 0.2 x 400 = 80 against
#   100 (-20%); knockdown 0.2 against 0.25 (-20%); pristine 600 against 400
#   (+50%).
# Case 3: no measured pristine: 330 against 300 (+10%); knockdown n/a.
_KD_CASES = [
    {
        **_CASE,
        "impact_energy_J": 1.0,
        "measured_strength_MPa": 200.0,
        "measured_unnotched_MPa": 500.0,
        "layup_label": "x",
    },
    {
        **_CASE,
        "impact_energy_J": 2.0,
        "measured_strength_MPa": 100.0,
        "measured_pristine_MPa": 400.0,
        "layup_label": "x",
    },
    {**_CASE, "impact_energy_J": 3.0, "measured_strength_MPa": 300.0, "layup_label": "y"},
]


def test_knockdown_summary_on_a_synthetic_dataset(monkeypatch):
    v = _load_validator()
    monkeypatch.setattr(v, "BvidAnalysis", _FakeAnalysis)
    df = v.run_dataset([v.case_from_dict(c) for c in _KD_CASES], "empirical")
    assert list(df["error_pct"]) == pytest.approx([12.5, 20.0, 10.0])
    assert list(df["measured_knockdown"][:2]) == pytest.approx([0.4, 0.25])
    assert list(df["knockdown_error_pct"][:2]) == pytest.approx([25.0, -20.0])
    assert list(df["pristine_error_pct"][:2]) == pytest.approx([-10.0, 50.0])
    assert list(df["measured_pristine_MPa"][:2]) == [500.0, 400.0]
    assert df["knockdown_error_pct"].isna().tolist() == [False, False, True]

    s = v.knockdown_summary(df)
    assert (s["n"], s["n_pristine"]) == (3, 2)
    assert s["strength_mae_pct"] == pytest.approx(42.5 / 3)  # the gated MAE
    assert s["strength_mae_pct"] == pytest.approx(df["error_pct"].mean())
    assert s["strength_bias_pct"] == pytest.approx(2.5 / 3)
    assert (s["knockdown_mae_pct"], s["knockdown_bias_pct"]) == pytest.approx((22.5, 2.5))
    assert (s["pristine_mae_pct"], s["pristine_bias_pct"]) == pytest.approx((30.0, 20.0))

    assert list(s["by_layup"]) == ["x", "y"]
    x, y = s["by_layup"]["x"], s["by_layup"]["y"]
    assert (x["n"], x["strength_mae_pct"], x["strength_bias_pct"]) == pytest.approx(
        (2, 16.25, -3.75)
    )
    assert (x["knockdown_mae_pct"], x["pristine_bias_pct"]) == pytest.approx((22.5, 20.0))
    assert (y["n"], y["n_pristine"], y["strength_bias_pct"]) == (1, 0, pytest.approx(10.0))
    assert y["knockdown_mae_pct"] is None and y["pristine_mae_pct"] is None


def test_knockdown_summary_without_labels_or_pristine(monkeypatch):
    v = _load_validator()
    monkeypatch.setattr(v, "BvidAnalysis", _FakeAnalysis)
    cases = [{**_CASE, "impact_energy_J": 3.0, "measured_strength_MPa": 300.0}]
    s = v.knockdown_summary(v.run_dataset([v.case_from_dict(c) for c in cases], "empirical"))
    assert s["by_layup"] == {} and s["n_pristine"] == 0
    assert s["knockdown_mae_pct"] is None and s["knockdown_bias_pct"] is None


def test_knockdown_errors_are_printed_but_not_gated(tmp_path, monkeypatch, capsys):
    """The gate stays on the strength MAE (14.2% here, under 1.25 x 12%)
    although the knockdown MAE (22.5%) is over it."""
    import json

    v = _load_validator()
    monkeypatch.setattr(v, "BvidAnalysis", _FakeAnalysis)
    dataset = {"name": "kd", "kind": "measured", "target_mae_pct": 12.0, "cases": _KD_CASES}
    (tmp_path / "kd.json").write_text(json.dumps(dataset))
    monkeypatch.setattr(v, "DATASET_DIR", tmp_path)
    assert v.main(["--dataset", "kd", "--gate"]) == 0
    out = capsys.readouterr().out
    assert "MAE = 14.17%   max error = 20.00%" in out
    assert (
        "knockdown (reported, not gated): strength MAE 14.17% bias +0.83% | "
        "knockdown vs measured pristine MAE 22.50% bias +2.50% | "
        "pristine MAE 30.00% bias +20.00% (2 of 3 cases with a measured pristine)"
    ) in out
    assert "  layup x (2 cases): strength MAE 16.25% bias -3.75%" in out
    assert (
        "  layup y (1 cases): strength MAE 10.00% bias +10.00% | "
        "knockdown vs measured pristine n/a | pristine n/a"
    ) in out
    # The new lines follow the existing MAE line.
    assert out.index("MAE = 14.17%") < out.index("knockdown (reported")

    (tmp_path / "kd.json").write_text(json.dumps({**dataset, "target_mae_pct": 11.0}))
    assert v.main(["--dataset", "kd", "--gate"]) == 1  # 14.17 > 1.25 x 11


def test_astm_datasets_carry_the_ncamp_unnotched_compression():
    """NCAMP and Lovejoy & Scotti report no undamaged coupon; each case
    carries NCAMP's RTD unnotched compression for its material and layup
    family (the values of tests/validation/test_unnotched_strength_ncamp.py),
    reported against the knockdown, not scored."""
    from tests.validation.test_unnotched_strength_ncamp import _KSI, _NCAMP_KSI

    v = _load_validator()
    family = {
        ("ncamp_as4_8552_cai", "QI 25/50/25"): "25/50/25",
        ("lovejoy_scotti_im7_8552_cai", "QI 25/50/25"): "25/50/25",
        ("lovejoy_scotti_im7_8552_cai", "hard 50/40/10"): "50/40/10",
    }
    for dataset in ("ncamp_as4_8552_cai", "lovejoy_scotti_im7_8552_cai"):
        _, cases, _ = v.load_dataset(v.DATASET_DIR / f"{dataset}.json")
        for c in cases:
            assert c.measured_pristine_MPa is None, c.note  # not scored on it
            fam = family[(dataset, c.layup_label)]
            unc = _NCAMP_KSI[(c.material, fam)][1] * _KSI
            assert c.measured_unnotched_MPa == pytest.approx(unc, abs=0.05), c.note
            f0 = sum(a % 180 == 0 for a in c.layup_deg) / len(c.layup_deg)
            assert f0 == {"25/50/25": 0.25, "50/40/10": 0.5}[fam], c.note
