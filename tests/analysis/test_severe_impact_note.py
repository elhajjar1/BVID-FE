"""The note on a closed-form compression strength after an impact more
severe than the coupons it is checked against, and the counts it quotes."""

from __future__ import annotations

import json
import warnings
from pathlib import Path

import pytest

from bvidfe import PanelGeometry
from bvidfe.analysis import AnalysisConfig, BvidAnalysis
from bvidfe.analysis.bvid import CAI_TESTED_SEVERITY_MAX, _severe_impact_note
from bvidfe.core.geometry import ImpactorGeometry
from bvidfe.core.laminate import Laminate
from bvidfe.core.material import MATERIAL_LIBRARY
from bvidfe.impact.dent_model import impact_severity
from bvidfe.impact.mapping import ImpactEvent

DATASETS = Path(__file__).resolve().parents[2] / "validation" / "datasets"
QI24 = [45, 0, -45, 90] * 3 + [90, -45, 0, 45] * 3
#: 24 plies of 0.184 mm: 50 J is a severity of 5.4, 25 J of 2.7.
WINDOW = PanelGeometry(125.0, 75.0, boundary="simply_supported")


def _run(energy_J=50.0, tier="empirical", loading="compression"):
    config = AnalysisConfig(
        material="AS4/8552",
        layup_deg=QI24,
        ply_thickness_mm=0.184,
        panel=PanelGeometry(150.0, 100.0, boundary="simply_supported"),
        impact_panel=WINDOW,
        loading=loading,
        tier=tier,
        impact=ImpactEvent(energy_J=energy_J),
    )
    return BvidAnalysis(config).run()


def _notes(results):
    return [n for n in results.notes if n.startswith("Severe impact:")]


def _compression_coupons():
    """(dataset, case) of every measured compression coupon with an impact energy."""
    out = []
    for path in sorted(DATASETS.glob("*.json")):
        data = json.loads(path.read_text())
        if data.get("kind") != "measured":
            continue
        for case in data["cases"]:
            if case.get("loading", "compression") == "compression" and case.get("impact_energy_J"):
                out.append((path.stem, case))
    return out


def _severity(case) -> float:
    thickness = len(case["layup_deg"]) * case["ply_thickness_mm"]
    return impact_severity(case["impact_energy_J"], thickness)


@pytest.mark.parametrize("tier", ["empirical", "semi_analytical"])
def test_the_run_says_so(tier):
    (note,) = _notes(_run(tier=tier))
    assert "E / h^1.5 = 5.39 J/mm^1.5 is past 4.8" in note
    assert f"The {tier} compression strength follows from the delaminations alone" in note


def test_not_within_the_tested_range_nor_in_tension():
    assert not _notes(_run(energy_J=25.0))
    # Tension has its own statement of range, in the note on its hole.
    tension = _run(loading="tension")
    assert not _notes(tension)
    assert any("is above that range: extrapolated" in n for n in tension.notes)


def test_the_limit_reads_to_one_decimal():
    lam = Laminate(MATERIAL_LIBRARY["AS4/8552"], QI24, 0.184)
    h15 = lam.thickness_mm**1.5
    assert _severe_impact_note(lam, 4.84 * h15, "empirical") is None
    assert _severe_impact_note(lam, 4.86 * h15, "empirical") is not None
    # A damage state given without its impact energy has no severity.
    assert _severe_impact_note(lam, None, "empirical") is None


def test_what_the_note_counts():
    """406 of the 407 compression coupons are within the limit; the other is
    Demuts et al.'s 6.3 mm laminate, predicted 24% too weak."""
    coupons = _compression_coupons()
    severities = sorted((_severity(case), name) for name, case in coupons)
    assert len(severities) == 407
    within = [s for s, _ in severities if s < CAI_TESTED_SEVERITY_MAX + 0.05]
    assert len(within) == 406
    assert within[-1] == pytest.approx(4.83, abs=0.005)
    ((severity, name),) = [x for x in severities if x[0] >= CAI_TESTED_SEVERITY_MAX + 0.05]
    assert name == "demuts_as4_3501_6_cai" and severity == pytest.approx(7.75, abs=0.01)

    (case,) = [c for n, c in coupons if n == name and _severity(c) == severity]
    config = AnalysisConfig(
        material=case["material"],
        layup_deg=case["layup_deg"],
        ply_thickness_mm=case["ply_thickness_mm"],
        panel=PanelGeometry(case["panel_Lx_mm"], case["panel_Ly_mm"], boundary=case["boundary"]),
        impact_panel=PanelGeometry(
            case["impact_panel_Lx_mm"],
            case["impact_panel_Ly_mm"],
            boundary=case["impact_boundary"],
        ),
        loading="compression",
        tier="empirical",
        impact=ImpactEvent(
            energy_J=case["impact_energy_J"],
            impactor=ImpactorGeometry(case["impactor_diameter_mm"], case["impactor_shape"]),
            mass_kg=case["impactor_mass_kg"],
        ),
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # the area fills the window
        results = BvidAnalysis(config).run()
    # Scored as the validator scores a coupon with a measured undamaged
    # strength: the predicted knockdown times that strength.
    predicted = results.knockdown * case["measured_pristine_MPa"]
    assert predicted / case["measured_strength_MPa"] - 1.0 == pytest.approx(-0.24, abs=0.01)
    assert len(_notes(results)) == 1
