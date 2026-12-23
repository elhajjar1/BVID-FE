"""An impact near the predicted onset energy is flagged (issue #232).

The threshold load is good to about 0.66-1.43 of the measured one, a factor
of 2 in energy, so a panel struck just below the predicted onset may be
delaminated although the model reports it undamaged.
"""

from __future__ import annotations

import re
from dataclasses import replace

import pytest

from bvidfe.analysis import AnalysisConfig, BvidAnalysis
from bvidfe.core.geometry import PanelGeometry
from bvidfe.core.material import MATERIAL_LIBRARY
from bvidfe.damage.state import DamageState, DelaminationEllipse
from bvidfe.impact.mapping import ONSET_ENERGY_SCATTER, ImpactEvent
from bvidfe.report.ncr import recommend_disposition

QI16 = [0, 45, -45, 90] * 2 + [90, -45, 45, 0] * 2


def _config(energy_J, **kw):
    base = dict(
        material="IM7/8552",
        layup_deg=QI16,
        ply_thickness_mm=0.19,
        panel=PanelGeometry(150, 100),
        impact=ImpactEvent(energy_J=energy_J),
    )
    return AnalysisConfig(**{**base, **kw})


def _onset_notes(result):
    return [n for n in result.notes if n.startswith("Near the onset:")]


@pytest.fixture(scope="module")
def onset_J():
    return BvidAnalysis(_config(10.0)).run().onset_energy_J


@pytest.mark.parametrize("ratio, near", [(0.45, False), (0.6, True), (0.99, True)])
def test_below_the_onset(onset_J, ratio, near):
    r = BvidAnalysis(_config(ratio * onset_J)).run()
    assert r.knockdown == 1.0 and r.dpa_mm2 == 0.0
    assert r.onset_energy_J == pytest.approx(onset_J)
    notes = _onset_notes(r)
    assert bool(notes) is near
    if near:
        just_past = BvidAnalysis(_config(1.0001 * onset_J)).run()
        assert "may have delaminated" in notes[0]
        quoted = float(re.search(r"the model gives (\d+) mm\^2", notes[0]).group(1))
        assert quoted == pytest.approx(just_past.dpa_mm2, rel=0.01)


@pytest.mark.parametrize("ratio, near", [(1.1, True), (1.9, True), (2.1, False)])
def test_above_the_onset(onset_J, ratio, near):
    r = BvidAnalysis(_config(ratio * onset_J)).run()
    assert r.knockdown < 1.0
    notes = _onset_notes(r)
    assert bool(notes) is near
    if near:
        assert "may be undamaged" in notes[0]


def test_material_whose_area_grows_from_zero_quotes_no_area():
    cfg = _config(10.0, material="T800S/3900-2B")
    onset = BvidAnalysis(cfg).run().onset_energy_J
    (note,) = _onset_notes(
        BvidAnalysis(replace(cfg, impact=ImpactEvent(energy_J=0.8 * onset))).run()
    )
    assert "Just past the onset" not in note


def test_no_note_without_a_predicted_impact_or_a_possible_delamination():
    damage = DamageState([DelaminationEllipse(7, (75, 50), 10, 8, 0)], dent_depth_mm=0.1)
    scan = BvidAnalysis(_config(4.0, impact=None, damage=damage)).run()
    assert scan.onset_energy_J is None and not _onset_notes(scan)
    no_damage = replace(MATERIAL_LIBRARY["IM7/8552"], name="x", olsson_alpha=0.0)
    assert not _onset_notes(BvidAnalysis(_config(4.0, material=no_damage)).run())


def test_disposition_does_not_clear_a_panel_just_below_the_onset(onset_J):
    near = recommend_disposition(BvidAnalysis(_config(0.8 * onset_J)).run().to_dict())
    assert "MAY BE DELAMINATED" in near["flags"][0]
    assert near["recommended_path"].startswith("Use-As-Is (UAI) with engineering")
    assert "an impact near the onset energy" in near["rationale"]
    far = recommend_disposition(
        BvidAnalysis(_config(0.9 * onset_J / ONSET_ENERGY_SCATTER)).run().to_dict()
    )
    assert far["recommended_path"] == "Use-As-Is (UAI)" and not far["flags"]
    # Past the onset the damage itself decides.
    past = recommend_disposition(BvidAnalysis(_config(1.2 * onset_J)).run().to_dict())
    assert not any("MAY BE DELAMINATED" in f for f in past["flags"])
    # A result saved before the field existed is judged as before.
    old = BvidAnalysis(_config(0.8 * onset_J)).run().to_dict()
    del old["onset_energy_J"]
    assert recommend_disposition(old)["recommended_path"] == "Use-As-Is (UAI)"
