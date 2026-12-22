"""``AnalysisResults.dent_basis`` and the dent note of a run (issue #237):
what a predicted dent rests on, and that a dent past the fibre-failure knee
of a material without a second regime is reported as a lower bound."""

from __future__ import annotations

import warnings
from dataclasses import replace

import pytest

from bvidfe.analysis import AnalysisConfig, BvidAnalysis
from bvidfe.core.geometry import ImpactorGeometry, PanelGeometry
from bvidfe.core.material import MATERIAL_LIBRARY
from bvidfe.impact.mapping import ImpactEvent
from bvidfe.sweep.parametric_sweep import sweep_energies

QI24 = [45, 0, -45, 90] * 3 + [90, -45, 0, 45] * 3  # 4.416 mm at 0.184: h^1.5 = 9.28


def _cfg(material="AS4/8552", energy=30.0, shape="hemispherical", **kw) -> AnalysisConfig:
    base = dict(
        material=material,
        layup_deg=QI24,
        ply_thickness_mm=0.184,
        panel=PanelGeometry(125.0, 75.0),
        loading="compression",
        tier="empirical",
        impact=ImpactEvent(
            energy_J=energy, impactor=ImpactorGeometry(12.7, shape=shape), mass_kg=5.7
        ),
    )
    base.update(kw)
    return AnalysisConfig(**base)


def _run(*args, **kw):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return BvidAnalysis(_cfg(*args, **kw)).run()


def _dent_notes(result) -> list[str]:
    return [n for n in result.notes if n.startswith("Dent:")]


@pytest.mark.parametrize(
    "material, energy, basis",
    [
        ("AS4/8552", 0.5, "none"),  # below the onset
        ("AS4/8552", 10.0, "matrix"),  # severity 1.08
        ("AS4/8552", 30.0, "fibre"),  # 3.23, past 2.0
        ("AS4/3501-6", 15.0, "fibre"),  # 1.62, past 1.0
        ("IM7/8552", 30.0, "matrix"),  # 3.23, below 3.65
        ("IM7/8552", 45.0, "lower_bound"),  # 4.85
        ("T800S/3900-2B", 45.0, "lower_bound"),
        ("T700/2510", 20.0, "lower_bound"),  # 2.16, past the default 1.0
    ],
)
def test_basis_of_the_predicted_dent(material, energy, basis):
    r = _run(material, energy)
    assert r.dent_basis == basis
    assert r.to_dict()["dent_basis"] == basis
    assert bool(_dent_notes(r)) == (basis in ("fibre", "lower_bound"))


def test_a_supplied_damage_state_has_no_dent_basis():
    """Its dent is an input, not a prediction."""
    damage = _run().damage
    r = BvidAnalysis(_cfg(impact=None, damage=damage)).run()
    assert r.dent_basis is None and r.to_dict()["dent_basis"] is None
    assert not _dent_notes(r)
    assert "(lower bound)" not in r.summary()


def test_the_second_regime_changes_the_dent_and_no_strength():
    """30 J on 4.4 mm AS4/8552: 0.28 mm from the law below the knee, 0.69 mm
    with the fibre-failure term; Falco et al. measured 0.70 mm on this
    laminate. The strength does not use the dent."""
    new = _run()
    old = _run(material=replace(MATERIAL_LIBRARY["AS4/8552"], dent_fibre_coeff_mm=0.0))
    assert new.damage.dent_depth_mm == pytest.approx(0.690, abs=0.002)
    assert old.damage.dent_depth_mm == pytest.approx(0.280, abs=0.002)
    assert old.dent_basis == "lower_bound"
    assert new.residual_strength_MPa == old.residual_strength_MPa
    assert new.dpa_mm2 == old.dpa_mm2
    (note,) = _dent_notes(new)
    assert "0.69 mm, with fibre failure under the impactor" in note
    assert "past the knee of 2 for AS4/8552" in note
    assert "0.27 x (3.23 - 2)^2 = 0.41 mm" in note
    assert "Falco et al. 2022" in note and "wider" not in note


@pytest.mark.parametrize("loading", ["compression", "tension"])
@pytest.mark.parametrize("tier", ["empirical", "semi_analytical"])
def test_the_dent_does_not_enter_the_strength_of_an_impact_run(loading, tier):
    """Not in tension either: with an impact energy the fibre-damage hole
    follows the energy, not the predicted dent."""
    new = _run(loading=loading, tier=tier)
    old = _run(
        material=replace(MATERIAL_LIBRARY["AS4/8552"], dent_fibre_coeff_mm=0.0),
        loading=loading,
        tier=tier,
    )
    assert new.damage.dent_depth_mm > 2 * old.damage.dent_depth_mm
    assert new.residual_strength_MPa == old.residual_strength_MPa


def test_a_lower_bound_says_so():
    r = _run("IM7/8552", 45.0)
    (note,) = _dent_notes(r)
    assert note.startswith(f"Dent: at least {r.damage.dent_depth_mm:.2f} mm, a lower bound.")
    assert "E / h^1.5 = 4.85 J/mm^1.5 is past 3.65" in note
    assert "no dent past it is measured for IM7/8552" in note
    assert "The damage may be visible." in note
    assert f"dent_depth_mm          : {r.damage.dent_depth_mm:.3f}  (lower bound)" in r.summary()
    assert "(lower bound)" not in _run("IM7/8552", 30.0).summary()


def test_a_cone_on_a_material_with_a_second_regime_is_a_lower_bound():
    r = _run("AS4/8552", 30.0, shape="conical")
    assert r.dent_basis == "lower_bound"
    (note,) = _dent_notes(r)
    assert "no dent past it is measured for a conical impactor" in note


def test_the_cap_is_noted():
    r = _run("AS4/8552", 60.0)
    assert r.damage.dent_depth_mm == pytest.approx(0.5 * 24 * 0.184)
    (note,) = _dent_notes(r)
    assert "cut to half the laminate thickness" in note and "perforates" in note
    assert "cut to half" not in _dent_notes(_run())[0]


def test_a_wide_support_is_noted():
    """The second regime is fitted on a 125 x 75 mm window: on a wider one
    the plate stores more of the energy."""
    wide = _run(panel=PanelGeometry(300.0, 300.0))
    (note,) = _dent_notes(wide)
    assert "The 300 mm support is wider than that window" in note
    on_window = _run(panel=PanelGeometry(300.0, 300.0), impact_panel=PanelGeometry(125.0, 75.0))
    assert "wider" not in _dent_notes(on_window)[0]


def test_the_dent_note_is_the_last_note_of_a_tension_run():
    r = _run(loading="tension")
    assert r.notes[-1].startswith("Dent:") and r.notes[-2].startswith("TAI:")


def test_energy_sweep_carries_the_basis():
    cfg = _cfg("IM7/8552")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        df = sweep_energies(cfg, [0.5, 20.0, 45.0])
    assert df["dent_basis"].tolist() == ["none", "matrix", "lower_bound"]
