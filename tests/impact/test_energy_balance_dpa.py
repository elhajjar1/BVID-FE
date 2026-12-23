"""Damage area by energy balance: DPA = alpha (E - (1 - s) E_onset) / G_IIc,
s the material's ``olsson_onset_share`` (issue #232).

It used to be divided by the laminate thickness too, which left DPA in mm
and flat in thickness at constant energy per thickness. Measured areas grow
with thickness there (Hasebe et al. 2025; Lovejoy & Scotti 2019).
"""

from __future__ import annotations

from dataclasses import replace

import pytest

from bvidfe.core.geometry import ImpactorGeometry, PanelGeometry
from bvidfe.core.laminate import Laminate
from bvidfe.core.material import MATERIAL_LIBRARY
from bvidfe.impact.mapping import ImpactEvent, impact_onset_estimate, impact_to_damage
from bvidfe.impact.olsson import onset_energy

_M = MATERIAL_LIBRARY["IM7/8552"]
_PANEL = PanelGeometry(150.0, 100.0)
_IMP = ImpactorGeometry(16.0)


def _dpa(n_rep, energy):
    lam = Laminate(_M, [45, 0, -45, 90] * n_rep + [90, -45, 0, 45] * n_rep, 0.19)
    ds = impact_to_damage(ImpactEvent(energy, _IMP, 5.5), lam, _PANEL)
    return lam, ds.projected_damage_area_mm2


def test_dpa_is_the_energy_balance_at_the_astm_reference():
    _, dpa = _dpa(4, 54.0)
    assert dpa == pytest.approx(_M.olsson_alpha * 54.0 * 1e3 / _M.G_IIc, rel=0.01)


def _qi(material):
    return Laminate(material, [45, 0, -45, 90] * 2 + [90, -45, 0, 45] * 2, 0.19)


@pytest.mark.parametrize("share", [0.0, 0.4, 1.0, 1.8])
def test_area_steps_at_the_onset_by_the_onset_share(share):
    """Issue #232: nothing at the onset, alpha s E_onset / G_IIc just past
    it, then alpha / G_IIc per joule whatever the share."""
    m = replace(_M, olsson_onset_share=share)
    lam = _qi(m)
    onset = impact_onset_estimate(ImpactEvent(10.0, _IMP, 5.5), lam, _PANEL)
    assert onset.energy_J == pytest.approx(onset_energy(lam, _PANEL, _IMP))
    per_J = m.olsson_alpha * 1e3 / m.G_IIc

    def area(energy_J):
        ds = impact_to_damage(ImpactEvent(energy_J, _IMP, 5.5), lam, _PANEL)
        return ds.projected_damage_area_mm2

    assert area(onset.energy_J) == 0.0
    # The mass factor is 1 at the reference mass, to its rounding.
    assert onset.area_mm2 == pytest.approx(per_J * share * onset.energy_J, rel=1e-3, abs=1e-9)
    just_past = onset.energy_J + 1e-3
    if share > 0:
        assert area(just_past) == pytest.approx(onset.area_mm2, rel=0.02)
    else:
        assert area(just_past) < 1.0
    for extra_J in (2.0, 10.0):
        expected = onset.area_mm2 + per_J * extra_J
        assert area(onset.energy_J + extra_J) == pytest.approx(expected, rel=0.01)


def test_onset_estimate_takes_the_impact_factors_and_the_cap():
    """The area it reports is the one ``impact_to_damage`` gives just past
    the onset, for a light, small, conical impactor off centre too."""
    lam = _qi(_M)
    ev = ImpactEvent(10.0, ImpactorGeometry(12.7, "conical"), 2.0, location_xy_mm=(60.0, 40.0))
    onset = impact_onset_estimate(ev, lam, _PANEL)
    ds = impact_to_damage(replace(ev, energy_J=onset.energy_J * 1.0001), lam, _PANEL)
    assert ds.projected_damage_area_mm2 == pytest.approx(onset.area_mm2, rel=0.02)
    small = PanelGeometry(12.0, 12.0)
    assert impact_onset_estimate(ImpactEvent(10.0, _IMP, 5.5), lam, small).area_mm2 <= 0.8 * 144
    one_ply = Laminate(_M, [0], 2.0)
    assert impact_onset_estimate(ImpactEvent(10.0, _IMP, 5.5), one_ply, _PANEL).area_mm2 == 0.0


def test_t800s_area_grows_from_zero():
    lam = _qi(MATERIAL_LIBRARY["T800S/3900-2B"])
    onset = impact_onset_estimate(ImpactEvent(10.0, _IMP, 5.5), lam, _PANEL)
    assert onset.area_mm2 == 0.0


@pytest.mark.parametrize("bad", [-0.1, float("nan"), float("inf"), "1", True])
def test_onset_share_is_validated(bad):
    with pytest.raises(ValueError, match="olsson_onset_share"):
        replace(_M, olsson_onset_share=bad)


def test_dpa_grows_with_thickness_at_constant_energy_per_thickness():
    """Lovejoy & Scotti: 1.25x the thickness and energy at 8.9 J/mm gave
    1.21x the C-scan area."""
    lam_a, dpa_a = _dpa(4, 54.0)
    lam_b, dpa_b = _dpa(5, 54.0 * 5 / 4)
    assert lam_b.thickness_mm / lam_a.thickness_mm == pytest.approx(1.25)
    assert 1.15 < dpa_b / dpa_a < 1.3


def test_default_alpha_matches_lovejoy_scotti_c_scans():
    """Median measured / predicted DPA on the eight IM7/8552 coupons."""
    import importlib.util
    import statistics
    import sys
    from pathlib import Path

    root = Path(__file__).resolve().parents[2]
    spec = importlib.util.spec_from_file_location(
        "validate_bvid_public", root / "validation" / "validate_bvid_public.py"
    )
    v = importlib.util.module_from_spec(spec)
    sys.modules["validate_bvid_public"] = v
    try:
        spec.loader.exec_module(v)
    finally:
        sys.modules.pop("validate_bvid_public", None)
    _, cases, _ = v.load_dataset(v.DATASET_DIR / "lovejoy_scotti_im7_8552_cai.json")
    ratios = [c.measured_dpa_mm2 / v.run_case(c, "empirical")["predicted_dpa_mm2"] for c in cases]
    assert statistics.median(ratios) == pytest.approx(1.0, abs=0.03)
