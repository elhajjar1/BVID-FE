"""fe3d's damage-zone factor follows the severity of the impact (issue #235)."""

import json
import math
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from bvidfe import MATERIAL_LIBRARY, BvidAnalysis, ImpactEvent, MeshParams, PanelGeometry
from bvidfe.analysis import AnalysisConfig
from bvidfe.analysis.fe_mesh import (
    DAMAGE_ZONE_INPLANE_FACTOR,
    ZONE_REFERENCE_SEVERITY,
    ZONE_TESTED_SEVERITY,
    build_fe_mesh,
    zone_inplane_factor,
    zone_severity,
)
from bvidfe.damage.state import DamageState, DelaminationEllipse

DATA = Path(__file__).resolve().parents[2] / "validation" / "fe3d_zone" / "matching_factors.json"
_DAMAGE = DamageState([DelaminationEllipse(1, (30.0, 20.0), 12.0, 8.0, 0.0)], dent_depth_mm=0.2)


def _cfg(energy_J=None, material="IM7/8552", **changes) -> AnalysisConfig:
    base = dict(
        material=material,
        layup_deg=[0, 90, 90, 0],
        ply_thickness_mm=1.0,  # h = 4 mm, h^1.5 = 8
        panel=PanelGeometry(60.0, 40.0),
        loading="compression",
        tier="fe3d",
        impact=None if energy_J is None else ImpactEvent(energy_J),
        damage=_DAMAGE if energy_J is None else None,
        mesh=MeshParams(in_plane_size_mm=5.0),
    )
    return AnalysisConfig(**{**base, **changes})


def test_factor_falls_with_the_severity():
    # E / 8: the reference severity at 20 J.
    assert zone_severity(_cfg(20.0)) == pytest.approx(ZONE_REFERENCE_SEVERITY)
    assert zone_inplane_factor(_cfg(20.0)) == pytest.approx(DAMAGE_ZONE_INPLANE_FACTOR)
    assert zone_inplane_factor(_cfg(8.0)) == pytest.approx(0.19 * 0.4**-0.4)
    assert zone_inplane_factor(_cfg(32.0)) == pytest.approx(0.19 * 1.6**-0.4)
    # A per-ply thickness list is summed, like one value times the plies.
    listed = _cfg(8.0, ply_thickness_mm=[0.5, 1.5, 1.5, 0.5])
    assert zone_severity(listed) == zone_severity(_cfg(8.0))


def test_factor_is_held_outside_the_tested_severities():
    low, high = ZONE_TESTED_SEVERITY
    assert zone_inplane_factor(_cfg(1.0)) == pytest.approx(0.19 * (low / 2.5) ** -0.4)
    assert zone_inplane_factor(_cfg(200.0)) == pytest.approx(0.19 * (high / 2.5) ** -0.4)


def test_material_sets_the_level_and_the_exponent():
    m = MATERIAL_LIBRARY["IM7/8552"]
    level = replace(m, name="t", fe3d_zone_inplane_factor=0.3)
    assert zone_inplane_factor(_cfg(8.0, level)) == pytest.approx(0.3 * 0.4**-0.4)
    constant = replace(m, name="t", fe3d_zone_severity_exponent=0.0)
    assert {zone_inplane_factor(_cfg(E, constant)) for E in (1.0, 20.0, 200.0)} == {0.19}
    # Never stiffer than intact.
    stiff = replace(m, name="t", fe3d_zone_inplane_factor=0.9)
    assert zone_inplane_factor(_cfg(8.0, stiff)) == 1.0


def test_without_an_impact_energy_it_is_the_material_value():
    assert zone_severity(_cfg()) is None
    assert zone_inplane_factor(_cfg()) == DAMAGE_ZONE_INPLANE_FACTOR
    mesh = build_fe_mesh(_cfg(), _DAMAGE)
    assert mesh.in_plane_damage_factors.min() == pytest.approx(DAMAGE_ZONE_INPLANE_FACTOR)
    mesh = build_fe_mesh(_cfg(32.0), _DAMAGE)
    assert mesh.in_plane_damage_factors.min() == pytest.approx(0.19 * 1.6**-0.4)


@pytest.mark.parametrize("loading", ["compression", "tension"])
def test_the_run_says_which_factor_it_used(loading):
    def note(cfg):
        (text,) = [n for n in BvidAnalysis(cfg).run().notes if n.startswith("fe3d damage zone")]
        return text

    layup = dict(layup_deg=[0, 45, -45, 90, 90, -45, 45, 0], ply_thickness_mm=0.152)
    cfg = _cfg(5.0, loading=loading, panel=PanelGeometry(150.0, 100.0), **layup)
    S = 5.0 / (8 * 0.152) ** 1.5
    assert f"x {0.19 * (S / 2.5) ** -0.4:.3g}, for an impact severity E / h^1.5 of {S:.2f}" in note(
        cfg
    )
    assert "held at the end of the tested range, 0.75 to 4.8" in note(
        replace(cfg, impact=ImpactEvent(10.0))
    )
    scan = note(_cfg(loading=loading))
    assert "x 0.19" in scan and "without an impact energy" in scan
    # Nothing to say without damage.
    clean = _cfg(loading=loading, damage=DamageState([], dent_depth_mm=0.0))
    assert not [n for n in BvidAnalysis(clean).run().notes if n.startswith("fe3d damage zone")]


# --- the fit --------------------------------------------------------------


@pytest.fixture(scope="module")
def coupons():
    d = json.loads(DATA.read_text())
    assert d["factors"] == [0.15, 0.25]
    return d["coupons"]


def _fit(rows):
    slope, level = np.polyfit(
        np.log([r["severity"] / ZONE_REFERENCE_SEVERITY for r in rows]),
        np.log([r["matching_factor"] for r in rows]),
        1,
    )
    return math.exp(level), -slope


def _error(r, factor):
    """fe3d's error (%) on a coupon at ``factor``, from its two runs."""
    a, b = r["fe3d_over_measured"]
    p = math.log(b / a) / math.log(0.25 / 0.15)
    return 100.0 * (a * (factor / 0.15) ** p - 1.0)


def test_the_constants_are_the_fit_of_the_measured_coupons(coupons):
    assert len(coupons) == 33
    for r in coupons:
        assert r["severity"] == pytest.approx(r["energy_J"] / r["thickness_mm"] ** 1.5, rel=2e-3)
        assert _error(r, r["matching_factor"]) == pytest.approx(0.0, abs=0.1)
    f0, n = _fit(coupons)
    assert f0 == pytest.approx(DAMAGE_ZONE_INPLANE_FACTOR, abs=0.005)
    assert n == pytest.approx(MATERIAL_LIBRARY["IM7/8552"].fe3d_zone_severity_exponent, abs=0.02)
    S = [r["severity"] for r in coupons]
    assert (min(S), max(S)) == pytest.approx(ZONE_TESTED_SEVERITY, abs=0.03)


def test_the_severity_predicts_a_laboratory_left_out_better_than_one_factor(coupons):
    by_severity, by_one_factor = [], []
    labs = sorted({r["dataset"] for r in coupons})
    assert len(labs) == 5
    for lab in labs:
        rows = [r for r in coupons if r["dataset"] == lab]
        rest = [r for r in coupons if r["dataset"] != lab]
        f0, n = _fit(rest)
        by_severity.append(
            np.mean([abs(_error(r, f0 * (r["severity"] / 2.5) ** -n)) for r in rows])
        )
        means = [
            np.mean([math.log(r["matching_factor"]) for r in rest if r["dataset"] == s])
            for s in labs
            if s != lab
        ]
        one = math.exp(np.mean(means))
        by_one_factor.append(np.mean([abs(_error(r, one)) for r in rows]))
    assert np.mean(by_severity) == pytest.approx(7.5, abs=0.2)
    assert np.mean(by_one_factor) == pytest.approx(12.8, abs=0.2)
    # It falls within each laboratory that varied the energy, too.
    for lab in ("gonzalez_as4_8552_cai", "sun_hallett_im7_8552_cai", "portanova_as4_3501_6_cai"):
        assert _fit([r for r in coupons if r["dataset"] == lab])[1] > 0.1
