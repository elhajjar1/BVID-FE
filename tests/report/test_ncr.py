"""Unit tests for ``bvidfe.report.ncr`` (NCR / MRB disposition, #172)."""

from __future__ import annotations

import json
import math
import re
from dataclasses import replace
from decimal import Decimal

import pytest

import bvidfe.report.ncr as ncr_module
from bvidfe.analysis import AnalysisConfig, BvidAnalysis
from bvidfe.core.geometry import ImpactorGeometry, PanelGeometry
from bvidfe.damage.state import DamageState, DelaminationEllipse
from bvidfe.impact.mapping import ImpactEvent
from bvidfe.report.ncr import (
    BVID_DENT_THRESHOLD_MM,
    DISPOSITION_STATUS,
    KD_REPAIR,
    KD_SUBSTANTIATE,
    KD_USE_AS_IS,
    build_ncr,
    recommend_disposition,
)

UAI = "Use-As-Is (UAI)"
SUBSTANTIATE = "Use-As-Is (UAI) with engineering substantiation, or Repair"
REPAIR = "Repair"
SCRAP = "Repair (structural) or Scrap"


def _result(kd=0.9, dent=0.1, fbr=0.0, n_delam=0, dpa=500.0, tier="empirical") -> dict:
    """A minimal ``AnalysisResults.to_dict()``-shaped result."""
    ellipse = {
        "interface_index": 0,
        "centroid_mm": [75.0, 50.0],
        "major_mm": 10.0,
        "minor_mm": 5.0,
        "orientation_deg": 0.0,
    }
    return {
        "knockdown": kd,
        "residual_strength_MPa": 600.0 * kd,
        "pristine_strength_MPa": 600.0,
        "dpa_mm2": dpa,
        "tier_used": tier,
        "damage": {
            "dent_depth_mm": dent,
            "fiber_break_radius_mm": fbr,
            "delaminations": [ellipse] * n_delam,
        },
        "notes": [],
        "warnings": [],
    }


def _cfg(ply_thickness_mm=0.152) -> AnalysisConfig:
    return AnalysisConfig(
        material="IM7/8552",
        layup_deg=[0, 45, -45, 90, 90, -45, 45, 0],
        ply_thickness_mm=ply_thickness_mm,
        panel=PanelGeometry(150.0, 100.0, boundary="clamped"),
        loading="compression",
        tier="empirical",
        impact=ImpactEvent(20.0),
    )


FORM = {
    "ncr_number": "NCR-20261103-042",
    "revision": "B",
    "originator": "A. Engineer",
    "date": "2026-11-03",
    "program": "Wing-Box-X",
    "part_number": "PN-12345-01",
    "part_name": "Lower skin panel",
    "serial_lot": "SN-0099",
    "work_order": "WO-777",
    "quantity": "1",
    "station": "Bay 4",
    "found_during": "Final inspection",
    "nc_type": "Impact damage (BVID/VID)",
    "dimensions": "25 mm dia. dent, 0.4 mm deep",
    "description": "Tool drop found on the outer mould line.",
}


def test_module_states_bands_are_placeholders() -> None:
    doc = ncr_module.__doc__.lower()
    assert "placeholder" in doc and "not taken from a cited standard" in doc
    assert (KD_USE_AS_IS, KD_SUBSTANTIATE, KD_REPAIR) == (0.97, 0.85, 0.70)
    assert BVID_DENT_THRESHOLD_MM == 0.30


@pytest.mark.parametrize("dent, flagged", [(0.30, True), (0.45, True), (0.2999, False)])
def test_dent_at_or_above_threshold_is_flagged_visible(dent, flagged) -> None:
    rec = recommend_disposition(_result(kd=0.99, dent=dent), dent_threshold_mm=0.30)
    assert any("VID, not BVID" in f for f in rec["flags"]) is flagged
    # A visible dent rules out a plain Use-As-Is even at a high knockdown.
    assert rec["recommended_path"] == (SUBSTANTIATE if flagged else UAI)


def test_a_lower_bound_dent_is_not_taken_as_barely_visible() -> None:
    """Issue #237: past the fibre-failure knee of a material with no second
    dent regime the predicted dent is a floor. Below the threshold it gets
    its own flag and rules out plain Use-As-Is."""
    plain = recommend_disposition(_result(kd=0.99, dent=0.2))
    assert plain["recommended_path"] == UAI
    assert not any("LOWER BOUND" in f for f in plain["flags"])
    for basis in ("none", "matrix", "fibre", None):
        same = recommend_disposition({**_result(kd=0.99, dent=0.2), "dent_basis": basis})
        assert (same["recommended_path"], same["flags"]) == (UAI, plain["flags"])
    rec = recommend_disposition({**_result(kd=0.99, dent=0.2), "dent_basis": "lower_bound"})
    assert rec["recommended_path"] == SUBSTANTIATE
    (flag,) = [f for f in rec["flags"] if "LOWER BOUND" in f]
    assert flag.startswith("Residual dent 0.200 mm is a LOWER BOUND")
    assert "may be visible (≥ 0.300 mm)" in flag and "measure the dent" in flag
    assert "but with a dent that may be visible" in rec["rationale"]
    # At or above the threshold it is visible whatever it rests on.
    over = recommend_disposition({**_result(kd=0.99, dent=0.4), "dent_basis": "lower_bound"})
    assert any("damage is visible" in f for f in over["flags"])
    assert not any("LOWER BOUND" in f for f in over["flags"])


def test_ncr_prints_a_lower_bound_dent_as_one() -> None:
    cfg = replace(_cfg(), impact=ImpactEvent(8.0))  # 8 J on 1.2 mm: severity 6.0
    result = BvidAnalysis(cfg).run().to_dict()
    assert result["dent_basis"] == "lower_bound"
    assert result["damage"]["dent_depth_mm"] < BVID_DENT_THRESHOLD_MM
    rec = recommend_disposition(result)
    md, d = build_ncr(FORM, cfg, result, rec)
    dent = result["damage"]["dent_depth_mm"]
    assert (
        f"- **Dent depth:** at least {dent:.3f} mm (a lower bound: the damage may be visible)" in md
    )
    assert d["engineering_analysis"]["dent_basis"] == "lower_bound"
    assert any("LOWER BOUND" in f for f in rec["flags"])
    below = BvidAnalysis(replace(cfg, impact=ImpactEvent(3.0))).run().to_dict()
    md, d = build_ncr(FORM, cfg, below, recommend_disposition(below))
    assert below["dent_basis"] == "matrix" and "a lower bound" not in md


def test_dent_threshold_is_a_parameter() -> None:
    rec = recommend_disposition(_result(kd=0.99, dent=0.4), dent_threshold_mm=0.5)
    assert not any("VID, not BVID" in f for f in rec["flags"])
    assert rec["recommended_path"] == UAI
    assert any("0.500 mm design threshold" in c for c in rec["criteria"])


@pytest.mark.parametrize("kd", [1.0, 0.9, 0.5])
def test_fibre_break_forces_repair(kd) -> None:
    rec = recommend_disposition(_result(kd=kd, fbr=1.5))
    assert rec["recommended_path"] == REPAIR
    assert any("Fiber breakage present" in f for f in rec["flags"])
    assert "fiber breakage present" in rec["rationale"]


@pytest.mark.parametrize(
    "kd, expected",
    [
        (1.0, UAI),
        (KD_USE_AS_IS, UAI),
        (KD_USE_AS_IS - 1e-6, SUBSTANTIATE),
        (KD_SUBSTANTIATE, SUBSTANTIATE),
        (KD_SUBSTANTIATE - 1e-6, REPAIR),
        (KD_REPAIR, REPAIR),
        (KD_REPAIR - 1e-6, SCRAP),
        (0.3, SCRAP),
    ],
)
def test_knockdown_band_boundaries(kd, expected) -> None:
    rec = recommend_disposition(_result(kd=kd))
    assert rec["recommended_path"] == expected
    assert rec["status"] == DISPOSITION_STATUS
    assert rec["knockdown"] == kd


def test_delamination_rules_out_plain_use_as_is() -> None:
    rec = recommend_disposition(_result(kd=0.99, n_delam=2))
    assert rec["recommended_path"] == SUBSTANTIATE
    assert any("2 delamination(s) modelled" in f for f in rec["flags"])


def test_bands_follow_the_module_constants(monkeypatch) -> None:
    monkeypatch.setattr(ncr_module, "KD_REPAIR", 0.75)
    assert ncr_module.recommend_disposition(_result(kd=0.72))["recommended_path"] == SCRAP


def test_markdown_and_dict_contain_their_inputs() -> None:
    result = _result(kd=0.812, dent=0.35, n_delam=3, dpa=1234.0, tier="semi_analytical")
    result["notes"] = ["closed-form TAI note"]
    result["warnings"] = ["dpa_capped"]
    rec = recommend_disposition(result)
    md, d = build_ncr(FORM, _cfg(), result, rec, generated_utc="2026-11-03T12:00:00+00:00")

    for value in FORM.values():
        assert value in md, value
    for text in (
        "IM7/8552",
        "[0/45/-45/90/90/-45/45/0] (8 plies)",
        "0.152 mm",
        "150 × 100 mm, clamped",
        "semi_analytical",
        "600.0 MPa",
        "487.2 MPa",
        "0.812",
        "1234 mm²",
        "0.350 mm",
        "Delaminations modelled:** 3",
        "closed-form TAI note",
        "dpa_capped",
        rec["recommended_path"],
        rec["status"],
        "2026-11-03T12:00:00+00:00",
    ):
        assert text in md, text
    for flag in rec["flags"]:
        assert flag in md
    for criterion in rec["criteria"]:
        assert criterion in md

    assert d["ncr_number"] == FORM["ncr_number"]
    assert d["serial_or_lot"] == FORM["serial_lot"]
    assert d["material_configuration"]["panel_boundary"] == "clamped"
    assert d["engineering_analysis"]["n_delaminations"] == 3
    assert d["engineering_analysis"]["projected_damage_area_mm2"] == 1234.0
    assert d["proposed_disposition"] is rec
    assert d["generated_utc"] == "2026-11-03T12:00:00+00:00"


def test_build_ncr_without_analysis_marks_it_pending() -> None:
    md, d = build_ncr(FORM, _cfg(), None, None)
    assert "Engineering analysis pending" in md
    assert "No disposition recommendation" in md
    assert d["engineering_analysis"] is None and d["proposed_disposition"] is None
    assert d["generated_utc"]  # defaults to now


def test_build_ncr_is_reproducible_with_a_timestamp() -> None:
    args = (FORM, _cfg(), _result(), recommend_disposition(_result()))
    assert build_ncr(*args, generated_utc="t") == build_ncr(*args, generated_utc="t")


def test_build_ncr_per_ply_thickness() -> None:
    md, _ = build_ncr(FORM, _cfg([0.1, 0.1, 0.2, 0.2, 0.2, 0.2, 0.1, 0.1]), None, None)
    assert "0.1, 0.1, 0.2, 0.2, 0.2, 0.2, 0.1, 0.1 mm (per ply)" in md


def test_recommendation_from_a_real_result() -> None:
    cfg = _cfg()
    result = BvidAnalysis(cfg).run().to_dict()
    rec = recommend_disposition(result)
    assert rec["recommended_path"] in {UAI, SUBSTANTIATE, REPAIR, SCRAP}
    md, _ = build_ncr(FORM, cfg, result, rec)
    assert f"{result['knockdown']:.3f}" in md


def test_a_tension_analysis_says_what_sized_the_broken_fibres() -> None:
    """Issue #229: the fibre-damage hole follows the impact energy or the
    dent, by rules fitted to one material; with neither, the strength is
    over-predicted and the report says so."""
    for loading, flagged in (("tension", True), ("compression", False)):
        cfg = replace(_cfg(), loading=loading)
        result = BvidAnalysis(cfg).run().to_dict()
        rec = recommend_disposition(result)
        md, _ = build_ncr(FORM, cfg, result, rec)
        assert any(f.startswith("Tension after impact") for f in rec["flags"]) is flagged
        assert ("sized from the impact energy" in md) is flagged
        assert not any("NOT CONSERVATIVE" in f for f in rec["flags"])
    ellipse = DelaminationEllipse(3, (75.0, 50.0), 20.0, 12.0, 0.0)
    for damage, expected in (
        (DamageState([ellipse], dent_depth_mm=0.4), "sized from the dent depth"),
        (DamageState([ellipse]), "NOT CONSERVATIVE"),
        (DamageState([ellipse], fiber_break_radius_mm=3.0), None),
    ):
        cfg = replace(_cfg(), loading="tension", impact=None, damage=damage)
        flags = recommend_disposition(BvidAnalysis(cfg).run().to_dict())["flags"]
        tension = [f for f in flags if f.startswith("Tension after impact")]
        if expected is None:
            assert not tension
        else:
            assert len(tension) == 1 and expected in tension[0]


# ---------------------------------------------------------------------------
# Biaxial loading (issue #115): recorded, and flagged as not validated
# ---------------------------------------------------------------------------


def test_uniaxial_ncr_records_the_ratio_and_markdown_is_unchanged() -> None:
    result = BvidAnalysis(_cfg()).run().to_dict()
    rec = recommend_disposition(result)
    md, d = build_ncr(FORM, _cfg(), result, rec)
    assert d["material_configuration"]["transverse_stress_ratio"] == 0.0
    assert d["material_configuration"]["loading"] == "compression"
    assert d["engineering_analysis"]["biaxial_interaction_factor"] is None
    assert "Biaxial" not in md and "σy" not in md
    assert not any("Biaxial" in f for f in rec["flags"])


def test_biaxial_ncr_records_ratio_sigma_y_and_flags_it() -> None:
    cfg = replace(_cfg(), transverse_stress_ratio=-0.5)
    result = BvidAnalysis(cfg).run().to_dict()
    rec = recommend_disposition(result)
    (flag,) = [f for f in rec["flags"] if f.startswith("Biaxial load")]
    assert "σy/σx = -0.50" in flag and "NOT VALIDATED" in flag
    md, d = build_ncr(FORM, cfg, result, rec)
    assert d["material_configuration"]["transverse_stress_ratio"] == -0.5
    analysis = d["engineering_analysis"]
    assert analysis["biaxial_interaction_factor"] == result["biaxial_interaction_factor"]
    assert analysis["residual_transverse_stress_MPa"] == result["residual_transverse_stress_MPa"]
    assert "**Biaxial load:** σy/σx = -0.50 (compression) — experimental, not validated" in md
    assert f"{result['residual_transverse_stress_MPa']:.1f} MPa residual" in md
    assert f"{result['biaxial_interaction_factor']:.3f}" in md
    assert flag in md


# ---------------------------------------------------------------------------
# The printed text is true around every threshold, after rounding too, and
# names the load case and the damage source (#217)
# ---------------------------------------------------------------------------

_NUMBER = r"\d+(?:\.\d+)?(?:e-\d+)?"


def _around(threshold: float) -> list[float]:
    """The threshold, its neighbouring floats, and steps that 3 decimals
    round away."""
    steps = (1e-2, 6e-4, 4e-4, 1e-4, 1e-6, 1e-9, 1e-13)
    values = [threshold, math.nextafter(threshold, 0.0), math.nextafter(threshold, 9.0)]
    return values + [threshold + sign * step for step in steps for sign in (1, -1)]


def _check_inequalities(text: str) -> int:
    """Evaluate every ``a ≤ b < c``, ``a ≥ b`` and ``a < b`` printed in
    ``text`` on the printed numbers; returns how many there were."""
    ops = {"≤": lambda a, b: a <= b, "<": lambda a, b: a < b, "≥": lambda a, b: a >= b}
    # A lookahead, so that the middle of a <= b < c is on both sides.
    pattern = rf"(?<![\d.])(?=({_NUMBER})(?: mm)? ([≤<≥]) (?:[a-z ]*)({_NUMBER}))"
    n = 0
    for m in re.finditer(pattern, text):
        left, op, right = float(m[1]), m[2], float(m[3])
        assert ops[op](left, right), (m.groups(), text)
        n += 1
    return n


def _printed(pattern: str, text: str, percent: bool = False) -> float:
    (value,) = re.findall(pattern + rf"({_NUMBER})", text)
    return float(Decimal(value) / 100 if percent else value)


@pytest.mark.parametrize("dent, n_delam", [(0.1, 0), (0.35, 0), (0.1, 2), (0.35, 2)])
@pytest.mark.parametrize("threshold", [KD_USE_AS_IS, KD_SUBSTANTIATE, KD_REPAIR])
def test_band_text_is_true_around_each_knockdown_threshold(threshold, dent, n_delam) -> None:
    """``0.85 ≤ knockdown 1.000 < 0.97`` was printed for a panel with a
    delamination or a visible dent, and ``knockdown 0.970 < 0.97`` from
    rounding, both on a report that goes to a review board."""
    for kd in _around(threshold):
        result = _result(kd=kd, dent=dent, n_delam=n_delam)
        rec = recommend_disposition(result)
        assert _check_inequalities(rec["rationale"]) >= 1
        # Each place that prints the knockdown puts it on its own side.
        md, _ = build_ncr(FORM, _cfg(), result, rec, generated_utc="t")
        for printed in (
            _printed(r"knockdown ", rec["rationale"]),
            _printed(r"\*\*Knockdown:\*\* ", md),
            _printed(r"strength retains ", rec["rationale"], percent=True),
        ):
            assert (printed >= threshold) == (kd >= threshold), (kd, printed)
            assert printed == pytest.approx(kd, abs=6e-4)


@pytest.mark.parametrize(
    "dent, n_delam, why",
    [
        (0.35, 0, "but with a visible dent"),
        (0.10, 2, "but with 2 delamination(s)"),
        (0.35, 1, "but with 1 delamination(s) and a visible dent"),
    ],
)
def test_high_knockdown_with_damage_has_its_own_band_text(dent, n_delam, why) -> None:
    rec = recommend_disposition(_result(kd=1.0, dent=dent, n_delam=n_delam))
    assert rec["recommended_path"] == SUBSTANTIATE  # as before
    assert f"Banding: knockdown 1.000 ≥ 0.97, {why}." in rec["rationale"]


def test_ordinary_numbers_keep_their_three_decimals() -> None:
    rec = recommend_disposition(_result(kd=0.8123456))
    assert "retains 81.2% of pristine" in rec["rationale"]
    assert "Banding: 0.70 ≤ knockdown 0.812 < 0.85." in rec["rationale"]


@pytest.mark.parametrize("threshold", [BVID_DENT_THRESHOLD_MM, 0.5, 0.30049, 0.1 + 0.2])
def test_dent_text_is_true_around_the_detectability_threshold(threshold) -> None:
    for dent in _around(threshold):
        result = _result(kd=0.99, dent=dent)
        rec = recommend_disposition(result, dent_threshold_mm=threshold)
        visible = dent >= threshold
        flags = [f for f in rec["flags"] if "VID, not BVID" in f]
        assert len(flags) == visible
        assert all(_check_inequalities(f) == 1 for f in flags)
        assert ("sub-threshold dent" in rec["rationale"]) is not visible
        # The dent in section 4 against the threshold in the criteria.
        md, d = build_ncr(FORM, _cfg(), result, rec)
        limit = _printed(r"against the ", md)
        assert limit == threshold
        assert (_printed(r"\*\*Dent depth:\*\* ", md) >= limit) == visible, (dent, md)
        assert d["proposed_disposition"]["dent_threshold_mm"] == threshold


@pytest.mark.parametrize("fbr", [5e-324, 1e-9, 0.004, 1.5])
def test_a_small_fibre_break_is_not_printed_as_zero(fbr) -> None:
    result = _result(fbr=fbr)
    rec = recommend_disposition(result)
    (flag,) = [f for f in rec["flags"] if "Fiber breakage present" in f]
    md, _ = build_ncr(FORM, _cfg(), result, rec)
    assert _printed("r ≈ ", flag) > 0
    assert _printed(r"\*\*Fiber-break radius:\*\* ", md) > 0
    assert "Fiber-break radius:** 0.00 mm" in build_ncr(FORM, _cfg(), _result(), None)[0]


def test_bands_that_are_not_two_decimals_are_printed_in_full(monkeypatch) -> None:
    monkeypatch.setattr(ncr_module, "KD_USE_AS_IS", 0.975)
    for kd in _around(0.975):
        rec = recommend_disposition(_result(kd=kd))
        assert "0.975" in rec["rationale"]
        assert _check_inequalities(rec["rationale"]) >= 1


@pytest.mark.parametrize("loading, text", [("compression", "(CAI)"), ("tension", "(TAI)")])
@pytest.mark.parametrize("ratio", [0.0, 0.5])
def test_ncr_always_names_the_load_case(loading, text, ratio) -> None:
    cfg = replace(_cfg(), loading=loading, transverse_stress_ratio=ratio)
    for result in (None, _result()):
        md, d = build_ncr(FORM, cfg, result, None)
        assert f"- **Load case:** {loading} {text}\n" in md
        assert d["material_configuration"]["loading"] == loading


def test_ncr_says_the_damage_was_predicted_from_an_impact() -> None:
    impact = ImpactEvent(12.5, ImpactorGeometry(25.0, "flat"), 2.0, (40.0, 30.0))
    cfg = replace(_cfg(), impact=impact)
    md, d = build_ncr(FORM, cfg, _result(), None)
    line = (
        "- **Damage source:** predicted by BVID-FE, not measured, from an impact of 12.5 J "
        "(25 mm flat impactor, 2 kg, at (40, 30) mm from the corner of the panel)\n"
    )
    assert line in md
    source = d["engineering_analysis"]["damage_source"]
    assert source == {
        "kind": "predicted_from_impact",
        "impact_energy_J": 12.5,
        "impactor_diameter_mm": 25.0,
        "impactor_shape": "flat",
        "impactor_mass_kg": 2.0,
        "impact_location_mm": [40.0, 30.0],
    }
    json.dumps(d)

    centre, d = build_ncr(FORM, _cfg(), _result(), None)
    assert "16 mm hemispherical impactor, 5.5 kg, at the centre of the panel)\n" in centre
    assert d["engineering_analysis"]["damage_source"]["impact_location_mm"] is None
    window = replace(cfg, impact_panel=PanelGeometry(125.0, 75.0))
    md, _ = build_ncr(FORM, window, _result(), None)
    assert "from the corner of the 125 × 75 mm impact panel)\n" in md


def test_ncr_says_the_damage_came_from_a_cscan() -> None:
    damage = DamageState([DelaminationEllipse(2, (75.0, 50.0), 15.0, 10.0, 45.0)], 0.2)
    cfg = replace(_cfg(), impact=None, damage=damage)
    result = BvidAnalysis(cfg).run().to_dict()
    md, d = build_ncr(FORM, cfg, result, recommend_disposition(result))
    assert "- **Damage source:** C-scan inspection" in md and "not predicted" in md
    assert d["engineering_analysis"]["damage_source"] == {"kind": "c_scan"}
    assert "from an impact" not in md


def test_pending_ncr_claims_no_damage_source() -> None:
    md, d = build_ncr(FORM, _cfg(), None, None)
    assert "Damage source" not in md and d["engineering_analysis"] is None


def test_build_ncr_takes_a_recommendation_without_a_dent_threshold() -> None:
    """One saved before ``dent_threshold_mm`` was added to it."""
    rec = recommend_disposition(_result())
    del rec["dent_threshold_mm"]
    md, _ = build_ncr(FORM, _cfg(), _result(), rec)
    assert "- **Dent depth:** 0.100 mm\n" in md
