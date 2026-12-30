"""The response to matrix toughness against NASA's seven resins on IM7
fibre (Nettles & Scharber, NASA/TP-2017-219635): the IM7/8552 card with
each resin's measured ``G_Ic`` and ``G_IIc``, nothing fitted. These are the
numbers of *Matrix toughness* in ``validation/README.md``."""

from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from bvidfe import MATERIAL_LIBRARY, PanelGeometry
from bvidfe.analysis import AnalysisConfig, BvidAnalysis
from bvidfe.core.geometry import ImpactorGeometry
from bvidfe.damage.state import DamageState, DelaminationEllipse
from bvidfe.impact.mapping import ImpactEvent

DATA = Path(__file__).resolve().parents[2] / "validation/toughness/nettles_scharber_im7_resins.json"
COUPON = PanelGeometry(150.0, 100.0, boundary="simply_supported")


@pytest.fixture(scope="module")
def series():
    return json.loads(DATA.read_text())


def _card(resin):
    base = MATERIAL_LIBRARY["IM7/8552"]
    return replace(
        base,
        name=f"IM7/resin {resin['resin']}",
        G_Ic=resin["G_I_J_m2"][0] / 1e3,
        G_IIc=resin["G_II_J_m2"][0] / 1e3,
    )


def _from_the_impact(series, resin, mass_kg=5.5):
    """The run of the report's impact: a square of the opening's width,
    clamped, stands for the clamped circular opening."""
    side = series["impact"]["opening_diameter_mm"]
    tup = ImpactorGeometry(diameter_mm=series["impact"]["impactor_diameter_mm"])
    config = AnalysisConfig(
        material=_card(resin),
        layup_deg=series["layup_deg"],
        ply_thickness_mm=resin["ply_thickness_mm"],
        panel=COUPON,
        impact_panel=PanelGeometry(side, side, boundary="clamped"),
        loading="compression",
        tier="empirical",
        impact=ImpactEvent(energy_J=resin["impact_energy_J"][0], impactor=tup, mass_kg=mass_kg),
    )
    return BvidAnalysis(config).run()


def _from_the_measured_width(series, resin):
    """The run of a circular delamination of the measured width."""
    radius = resin["damage_width_mm"][0] / 2
    n = len(series["layup_deg"])
    damage = DamageState(
        delaminations=[
            DelaminationEllipse(
                interface_index=n // 2 - 1,
                centroid_mm=(COUPON.Lx_mm / 2, COUPON.Ly_mm / 2),
                major_mm=radius,
                minor_mm=radius,
                orientation_deg=0.0,
            )
        ],
        dent_depth_mm=0.0,
    )
    config = AnalysisConfig(
        material=_card(resin),
        layup_deg=series["layup_deg"],
        ply_thickness_mm=resin["ply_thickness_mm"],
        panel=COUPON,
        loading="compression",
        tier="empirical",
        damage=damage,
    )
    return BvidAnalysis(config).run()


def test_what_was_measured(series):
    resins = series["resins"]
    assert [r["resin"] for r in resins] == list(range(1, 8))
    assert len(series["layup_deg"]) == 32
    # Numbered in order of G_II; the tougher the resin, the narrower the
    # damage and the higher the strength.
    for key, falling in (
        ("G_II_J_m2", True),
        ("damage_width_mm", False),
        ("cai_strength_MPa", True),
    ):
        values = [r[key][0] for r in resins]
        assert values == sorted(values, reverse=falling)
    # IM7/8552's G_IIc is just below the least tough of them.
    assert MATERIAL_LIBRARY["IM7/8552"].G_IIc == pytest.approx(0.79)
    assert resins[-1]["G_II_J_m2"][0] == 840 and resins[0]["G_II_J_m2"][0] == 2275


def test_damage_size_and_strength_from_the_impact(series):
    resins = series["resins"]
    runs = [_from_the_impact(series, r) for r in resins]
    diameter = np.array([2 * np.sqrt(run.dpa_mm2 / np.pi) for run in runs])
    width = np.array([r["damage_width_mm"][0] for r in resins])
    measured = np.array([r["cai_strength_MPa"][0] for r in resins])
    predicted = np.array([run.residual_strength_MPa for run in runs])

    # Diameter of the predicted area over the measured width, resins 1 to 7.
    assert diameter / width == pytest.approx([1.56, 1.12, 1.08, 1.08, 1.06, 1.14, 1.12], abs=0.01)
    # Strength error (%): the two toughest resins are under-predicted.
    error = 100 * (predicted / measured - 1)
    assert error == pytest.approx([-24.9, -9.7, 1.7, 1.7, -0.1, -3.5, -1.8], abs=0.3)
    assert np.abs(error).mean() == pytest.approx(6.2, abs=0.1)
    assert error.mean() == pytest.approx(-5.2, abs=0.1)

    # The slopes with toughness: the model's are in the measured direction
    # and flatter.
    log_g = np.log([r["G_II_J_m2"][0] for r in resins])

    def slope(y):
        return float(np.polyfit(log_g, np.log(y), 1)[0])

    assert slope(width) == pytest.approx(-0.69, abs=0.01)
    assert slope(diameter) == pytest.approx(-0.49, abs=0.01)
    assert slope(measured) == pytest.approx(0.43, abs=0.01)
    assert slope(predicted) == pytest.approx(0.25, abs=0.01)


def test_strength_from_the_measured_width(series):
    resins = series["resins"]
    measured = np.array([r["cai_strength_MPa"][0] for r in resins])
    predicted = np.array(
        [_from_the_measured_width(series, r).residual_strength_MPa for r in resins]
    )
    error = 100 * (predicted / measured - 1)
    assert error == pytest.approx([-10.9, -4.9, 5.6, 5.3, 2.7, 3.5, 4.5], abs=0.3)
    assert np.abs(error).mean() == pytest.approx(5.4, abs=0.1)
    assert error.mean() == pytest.approx(0.8, abs=0.1)


def test_the_assumed_impactor_mass_matters_little(series):
    resin = series["resins"][3]
    light, heavy = (_from_the_impact(series, resin, mass_kg=m) for m in (2.0, 10.0))
    assert heavy.residual_strength_MPa / light.residual_strength_MPa == pytest.approx(
        1.04, abs=0.01
    )
