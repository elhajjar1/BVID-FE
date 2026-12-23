"""Fibre-damage open-hole TAI model (``fibre_damage_tai``).

The equivalent hole grows with the impact severity ``E / h^1.5`` (or the
dent of a state without an impact energy) from ``tai_notch_fraction`` x the
delamination footprint width across the load up to that width (issue #229),
with the Whitney-Nuismer point-stress strength and Tan's (1988) orthotropic
finite-width correction. Checked here: the
analytical limits (no damage -> pristine, a vanishing hole -> knockdown 1,
the finite-width factor -> 1 for a narrow hole and -> 0 as the hole fills
the panel, the isotropic closed form at Kt_inf = 3), pinned values, the
energy trend on IM7/8552 panels, the hole's growth and its limits, and the
TAI note on the results.
"""

from __future__ import annotations

import dataclasses
import math

import pytest

from bvidfe import AnalysisConfig, BvidAnalysis, ImpactEvent, PanelGeometry
from bvidfe.core.laminate import Laminate
from bvidfe.core.material import MATERIAL_LIBRARY, OrthotropicMaterial
from bvidfe.damage.state import DamageState, DelaminationEllipse
from bvidfe.failure.soutis_openhole import (
    TAI_TESTED_SEVERITY_MAX,
    TaiHole,
    fibre_damage_tai,
    finite_width_factor,
    lekhnitskii_kt_infinity,
    tai_hole,
    tai_hole_radius_mm,
    transverse_damage_width_mm,
)
from tests._tai import small_hole

IM7 = MATERIAL_LIBRARY["IM7/8552"]
QI8 = [0, 45, -45, 90, 90, -45, 45, 0]
QI16 = [0, 45, -45, 90] * 2 + [90, -45, 45, 0] * 2
CP8 = [0, 90, 0, 90, 90, 0, 90, 0]


def _damage(width_mm: float) -> DamageState:
    """One delamination whose footprint is ``width_mm`` wide across the load."""
    return DamageState([DelaminationEllipse(0, (75.0, 50.0), width_mm / 2, 1.0, 90.0)])


def test_no_damage_returns_pristine():
    assert fibre_damage_tai(IM7, DamageState([]), 900.0, 3.0, 100.0) == 900.0


@pytest.mark.parametrize("Kt_inf", [3.0, 5.18])
def test_vanishing_hole_gives_unit_knockdown(Kt_inf):
    sigma = fibre_damage_tai(IM7, _damage(1e-4), 900.0, Kt_inf, 100.0)
    assert sigma == pytest.approx(900.0, rel=1e-9)
    assert sigma <= 900.0


def test_point_stress_value_pinned():
    """40 mm wide footprint -> 2 mm hole (xi = 0.5): 2 / (2 + 1/4 + 3/16),
    times the isotropic finite-width factor at 2R/W = 0.02."""
    d = _damage(40.0)
    assert tai_hole_radius_mm(IM7, d, 100.0) == pytest.approx(1.0)
    kd_inf = 2.0 / (2.0 + 0.25 + 3.0 / 16.0)
    fwc = 3 * 0.98 / (2 + 0.98**3)
    assert fibre_damage_tai(IM7, d, 1.0, 3.0, 100.0) == pytest.approx(kd_inf * fwc, rel=1e-12)
    assert fibre_damage_tai(IM7, d, 1.0, 3.0, None) == pytest.approx(kd_inf, rel=1e-12)
    assert fibre_damage_tai(IM7, d, 1000.0, 3.0, 100.0) == pytest.approx(820.2, abs=0.05)


def test_finite_width_factor_limits():
    for Kt in (2.0, 3.0, 5.18, 7.8):
        assert finite_width_factor(0.0, Kt) == 1.0
        assert finite_width_factor(1.0, Kt) == 0.0
        assert finite_width_factor(1e-6, Kt) == pytest.approx(1.0, abs=1e-9)
        assert finite_width_factor(1.0 - 1e-9, Kt) == pytest.approx(0.0, abs=1e-6)
        series = [finite_width_factor(x / 20, Kt) for x in range(21)]
        assert all(a > b for a, b in zip(series, series[1:])), series


@pytest.mark.parametrize("x", [0.05, 0.2, 0.5, 0.8])
def test_finite_width_factor_isotropic_closed_form(x):
    """At Kt_inf = 3 Tan's factor is 1 / {[2 + (1 - x)^3] / [3 (1 - x)]}."""
    assert finite_width_factor(x, 3.0) == pytest.approx(3 * (1 - x) / (2 + (1 - x) ** 3))


def test_finite_width_factor_orthotropic_term():
    """Tan (1988): a higher Kt_inf lowers K_T / K_T_inf, i.e. raises the factor."""
    assert finite_width_factor(0.5, 5.18) > finite_width_factor(0.5, 3.0)
    assert finite_width_factor(0.5, 5.18) == pytest.approx(0.70588 + 0.02093 * 2.18, abs=2e-4)


def test_narrow_panel_lowers_strength():
    m = dataclasses.replace(IM7, tai_notch_fraction=0.5)
    d = _damage(40.0)  # 20 mm hole
    wide = fibre_damage_tai(m, d, 1.0, 3.0, 1e6)
    narrow = fibre_damage_tai(m, d, 1.0, 3.0, 50.0)
    assert fibre_damage_tai(m, d, 1.0, 3.0, None) == pytest.approx(wide, rel=1e-9)
    assert narrow == pytest.approx(wide * finite_width_factor(20.0 / 50.0, 3.0))
    assert narrow < wide


def test_transverse_width_rotated_offset_and_capped():
    e0 = DelaminationEllipse(0, (75.0, 50.0), 20.0, 10.0, 0.0)  # major along the load
    e90 = DelaminationEllipse(1, (75.0, 50.0), 20.0, 10.0, 90.0)
    e45 = DelaminationEllipse(2, (75.0, 50.0), 20.0, 10.0, 45.0)
    assert transverse_damage_width_mm(DamageState([e0])) == pytest.approx(20.0)
    assert transverse_damage_width_mm(DamageState([e90])) == pytest.approx(40.0)
    assert transverse_damage_width_mm(DamageState([e45])) == pytest.approx(2 * math.sqrt(250.0))
    shifted = DelaminationEllipse(1, (75.0, 60.0), 20.0, 10.0, 0.0)
    assert transverse_damage_width_mm(DamageState([e0, shifted])) == pytest.approx(30.0)
    assert transverse_damage_width_mm(DamageState([e90]), panel_width_mm=25.0) == 25.0
    assert transverse_damage_width_mm(DamageState([])) == 0.0


def test_fibre_break_core_sets_a_minimum_hole():
    d = dataclasses.replace(_damage(40.0), fiber_break_radius_mm=3.0)
    assert tai_hole_radius_mm(IM7, d, 100.0) == 3.0
    assert fibre_damage_tai(IM7, d, 1.0, 3.0, 100.0) < fibre_damage_tai(
        IM7, _damage(40.0), 1.0, 3.0, 100.0
    )


@pytest.mark.parametrize("bad", [0.0, -0.1, 1.5])
def test_tai_notch_fraction_validated(bad):
    with pytest.raises(ValueError, match="tai_notch_fraction"):
        dataclasses.replace(IM7, tai_notch_fraction=bad)


def test_presets_carry_the_fitted_fraction():
    assert OrthotropicMaterial.__dataclass_fields__["tai_notch_fraction"].default == 0.05
    assert all(m.tai_notch_fraction == 0.05 for m in MATERIAL_LIBRARY.values())


def _run(layup, energy_J, loading, tier="empirical", material="IM7/8552", panel=(150, 100)):
    cfg = AnalysisConfig(
        material=material,
        layup_deg=layup,
        ply_thickness_mm=0.152,
        panel=PanelGeometry(*panel),
        impact=ImpactEvent(energy_J=energy_J),
        loading=loading,
        tier=tier,
    )
    return BvidAnalysis(cfg).run()


@pytest.mark.parametrize("layup", [QI8, QI16, CP8], ids=["QI8", "QI16", "CP8"])
@pytest.mark.parametrize("grown", [True, False], ids=["grown", "smallest"])
def test_tai_monotonic_in_energy(layup, grown):
    """The knockdown falls with impact energy (5-40 J). With the hole at
    its smallest it stays above the CAI knockdown once damaged, unlike the
    whole-footprint hole; grown by these impacts, which would perforate
    laminates of 1.2 to 2.4 mm, it does not from 10 J (at 5 J the hole of
    the 2.4 mm one is still small, and its CAI is already low: issue #232)."""
    material = "IM7/8552" if grown else small_hole()
    energies = (5.0, 10.0, 15.0, 20.0, 30.0, 40.0)
    tai = [_run(layup, E, "tension", material=material).knockdown for E in energies]
    assert all(a >= b for a, b in zip(tai, tai[1:])), tai
    assert tai[-1] < tai[0]
    cai = [_run(layup, E, "compression").knockdown for E in energies]
    above = [kd_t > kd_c for kd_t, kd_c in zip(tai, cai)]
    assert max(cai) < 1.0
    assert not any(above[1:]) if grown else all(above), (tai, cai)
    assert above[0] is (not grown or layup is QI16)


def test_tai_note_on_closed_form_tiers_only():
    for tier in ("empirical", "semi_analytical"):
        notes = _run(QI8, 15.0, "tension", tier).notes
        assert any(
            n.startswith("TAI: equivalent hole") and "fitted to one material" in n for n in notes
        )
    assert not any(n.startswith("TAI:") for n in _run(QI8, 15.0, "compression").notes)


def test_bvid_analysis_matches_the_function():
    r = _run(CP8, 15.0, "tension")
    lam = Laminate(IM7, CP8, 0.152)
    expected = fibre_damage_tai(
        IM7,
        r.damage,
        r.pristine_strength_MPa,
        lekhnitskii_kt_infinity(lam),
        100.0,
        impact_energy_J=15.0,
        thickness_mm=lam.thickness_mm,
    )
    assert r.residual_strength_MPa == pytest.approx(expected, rel=1e-12)
    # The predicted state without its energy is sized by its predicted dent:
    # not the run's hole.
    assert fibre_damage_tai(
        IM7, r.damage, r.pristine_strength_MPa, lekhnitskii_kt_infinity(lam), 100.0
    ) != pytest.approx(expected, rel=1e-3)


# ---- The hole's growth with the impact (issue #229) ---------------------------

AS4 = MATERIAL_LIBRARY["AS4/3501-6"]


def test_hole_grows_with_the_impact_severity():
    """2R = 11.25 (E / h^1.5 - 0.85) mm, between 5% of the footprint width
    and that width."""
    d = _damage(40.0)  # floor 2 mm, cap 40 mm
    h = 4.0  # h^1.5 = 8
    below = tai_hole(AS4, d, 100.0, impact_energy_J=6.0, thickness_mm=h)
    assert below == TaiHole(1.0, "floor", 0.75)
    # The floor still holds just above the threshold: 11.25 x 0.1 = 1.1 < 2 mm.
    just = tai_hole(AS4, d, 100.0, impact_energy_J=7.6, thickness_mm=h)
    assert just.basis == "floor" and just.radius_mm == 1.0
    mid = tai_hole(AS4, d, 100.0, impact_energy_J=20.0, thickness_mm=h)
    assert mid.basis == "energy" and not mid.capped and mid.severity == 2.5
    assert mid.radius_mm == pytest.approx(0.5 * 11.25 * (2.5 - 0.85))
    far = tai_hole(AS4, d, 100.0, impact_energy_J=80.0, thickness_mm=h)
    assert far == TaiHole(20.0, "energy", 10.0, True)
    assert far.severity > TAI_TESTED_SEVERITY_MAX
    radii = [
        tai_hole_radius_mm(AS4, d, 100.0, impact_energy_J=E, thickness_mm=h)
        for E in (2.0, 8.0, 10.0, 20.0, 40.0, 80.0)
    ]
    assert radii == sorted(radii)
    # A thinner laminate is hit harder by the same energy.
    assert tai_hole_radius_mm(
        AS4, d, 100.0, impact_energy_J=10.0, thickness_mm=2.0
    ) > tai_hole_radius_mm(AS4, d, 100.0, impact_energy_J=10.0, thickness_mm=4.0)


def test_hole_from_the_dent_without_an_impact_energy():
    """A measured state: 2R = 19 dent^0.87 mm, with the same bounds."""
    d = _damage(40.0)
    assert tai_hole(AS4, d, 100.0) == TaiHole(1.0, "floor")
    dented = dataclasses.replace(d, dent_depth_mm=0.5)
    hole = tai_hole(AS4, dented, 100.0)
    assert hole.basis == "dent" and hole.severity is None
    assert hole.radius_mm == pytest.approx(0.5 * 19.0 * 0.5**0.87)
    deep = tai_hole(AS4, dataclasses.replace(d, dent_depth_mm=3.0), 100.0)
    assert deep == TaiHole(20.0, "dent", None, True)
    # A dent too shallow to pass the floor.
    assert tai_hole(AS4, dataclasses.replace(d, dent_depth_mm=0.05), 100.0).basis == "floor"
    # A dent without a delamination: a hole, at most the panel width.
    alone = DamageState([], dent_depth_mm=0.5)
    assert tai_hole(AS4, alone, 100.0).radius_mm == pytest.approx(hole.radius_mm)
    assert tai_hole(AS4, DamageState([], dent_depth_mm=50.0), 100.0).radius_mm == 50.0
    assert fibre_damage_tai(AS4, alone, 900.0, 3.0, 100.0) < 900.0
    # An impact that delaminates nothing has no hole, whatever its energy.
    none = tai_hole(AS4, DamageState([]), 100.0, impact_energy_J=50.0, thickness_mm=2.0)
    assert none.basis == "none" and none.radius_mm == 0.0


def test_fibre_break_core_is_the_hole_when_it_is_larger():
    d = dataclasses.replace(_damage(40.0), fiber_break_radius_mm=6.0)
    assert tai_hole(AS4, d, 100.0) == TaiHole(6.0, "core")
    grown = tai_hole(AS4, d, 100.0, impact_energy_J=20.0, thickness_mm=4.0)
    assert grown.basis == "energy" and grown.radius_mm > 6.0


def test_impact_energy_needs_the_thickness():
    with pytest.raises(ValueError, match="thickness_mm"):
        tai_hole(AS4, _damage(40.0), 100.0, impact_energy_J=10.0)
    with pytest.raises(ValueError, match="thickness_mm"):
        tai_hole(AS4, _damage(40.0), 100.0, impact_energy_J=10.0, thickness_mm=0.0)
    with pytest.raises(ValueError, match="impact_energy_J"):
        tai_hole(AS4, _damage(40.0), 100.0, impact_energy_J=-1.0, thickness_mm=2.0)


def test_growth_constants_by_material():
    """Fitted to AS4/3501-6; the presets without tension data take the same
    values, and T800S/3900-2B the lowest threshold its one test allows."""
    fields = OrthotropicMaterial.__dataclass_fields__
    assert fields["tai_hole_slope_mm"].default == 11.25
    assert fields["tai_energy_threshold"].default == 0.85
    assert (fields["tai_dent_hole_mm"].default, fields["tai_dent_exponent"].default) == (19.0, 0.87)
    for name, m in MATERIAL_LIBRARY.items():
        assert m.tai_hole_slope_mm == 11.25 and m.tai_dent_hole_mm == 19.0, name
        assert m.tai_energy_threshold == (2.9 if name == "T800S/3900-2B" else 0.85), name


@pytest.mark.parametrize(
    "field, bad",
    [
        ("tai_hole_slope_mm", -1.0),
        ("tai_energy_threshold", -0.1),
        ("tai_dent_hole_mm", -1.0),
        ("tai_dent_exponent", 0.0),
        ("tai_hole_slope_mm", math.nan),
    ],
)
def test_growth_constants_validated(field, bad):
    with pytest.raises(ValueError, match=field):
        dataclasses.replace(IM7, **{field: bad})


def test_no_growth_is_the_fixed_fraction():
    """Slope 0 and dent coefficient 0: the hole of tai_notch_fraction alone."""
    card = small_hole()
    d = dataclasses.replace(_damage(40.0), dent_depth_mm=1.0)
    assert tai_hole(card, d, 100.0) == TaiHole(1.0, "floor")
    assert tai_hole(card, d, 100.0, impact_energy_J=50.0, thickness_mm=2.0) == TaiHole(
        1.0, "floor", 50.0 / 2.0**1.5
    )
    for layup in (QI8, CP8):
        r = _run(layup, 15.0, "tension", material=card)
        floor = 0.05 * transverse_damage_width_mm(r.damage, 100.0)
        (tai_note,) = [n for n in r.notes if n.startswith("TAI:")]
        assert f"equivalent hole {floor:.2f} mm across" in tai_note


def test_korbelins_coupons_keep_the_smallest_hole():
    """T800S/3900-2B's threshold (2.9) is where the grown hole of Korbelin et
    al.'s coupons (25 J on 4.08 mm, E / h^1.5 = 3.03) equals the smallest
    one, the fixed fraction they were fitted with (1.50 mm); with the
    default threshold they would keep a third of their strength."""
    t800 = MATERIAL_LIBRARY["T800S/3900-2B"]
    d = _damage(30.0)  # their footprint fills the 30 mm window
    hole = tai_hole(t800, d, 60.0, impact_energy_J=25.0, thickness_mm=4.08)
    assert hole.severity == pytest.approx(3.03, abs=0.005)
    assert 2 * hole.radius_mm == pytest.approx(0.05 * 30.0, abs=0.005)
    assert 11.25 * (hole.severity - 2.8) > 2.5
    default = dataclasses.replace(t800, tai_energy_threshold=0.85)
    kd = fibre_damage_tai(default, d, 1.0, 3.0, 60.0, impact_energy_J=25.0, thickness_mm=4.08)
    assert (
        kd
        < 0.35
        < 0.85
        < fibre_damage_tai(t800, d, 1.0, 3.0, 60.0, impact_energy_J=25.0, thickness_mm=4.08)
    )


def test_note_says_what_sized_the_hole():
    def note(result):
        (n,) = [n for n in result.notes if n.startswith("TAI:")]
        return n

    grown = note(_run(QI16, 10.0, "tension"))
    assert "tai_hole_slope_mm 11.25 x (E / h^1.5 = 2.64 - tai_energy_threshold 0.85" in grown
    assert "fitted to one material (Portanova 1995, AS4/3501-6" in grown
    assert "not measured for IM7/8552: the AS4/3501-6 value is assumed" in grown
    assert "extrapolated" not in grown
    far = note(_run(QI8, 15.0, "tension"))
    assert "is above that range: extrapolated" in far and "cut to the" in far
    own = note(_run(QI16, 10.0, "tension", material="AS4/3501-6"))
    assert "is assumed" not in own
    t800 = note(_run(QI16, 10.0, "tension", material="T800S/3900-2B"))
    assert "adds no more (tai_energy_threshold 2.9)" in t800 and "is assumed" not in t800

    def cscan(**kw):
        cfg = AnalysisConfig(
            material="IM7/8552",
            layup_deg=QI16,
            ply_thickness_mm=0.152,
            panel=PanelGeometry(150, 100),
            damage=dataclasses.replace(_damage(40.0), **kw),
            loading="tension",
        )
        return note(BvidAnalysis(cfg).run())

    assert "tai_dent_hole_mm 19 x (dent 0.40 mm)^0.87" in cscan(dent_depth_mm=0.4)
    assert "the hole follows the dent depth" in cscan(dent_depth_mm=0.4)
    bare = cscan()
    assert "tai_notch_fraction 0.05 x 40.0 mm" in bare
    assert "cannot be sized" in bare and "over-predicts" in bare
    assert "the damage state's fibre-break core" in cscan(fiber_break_radius_mm=5.0)


@pytest.mark.filterwarnings("ignore:the damage extends past the edges")
@pytest.mark.parametrize("tier", ["empirical", "semi_analytical"])
@pytest.mark.parametrize("beta", [0.0, 0.5])
def test_hole_as_wide_as_the_panel_leaves_no_strength(tier, beta):
    """A footprint that spans a narrow coupon, cut by a hole of its width:
    no net section, so no strength, without an error."""
    cfg = AnalysisConfig(
        material="IM7/8552",
        layup_deg=QI16,
        ply_thickness_mm=0.152,
        panel=PanelGeometry(100, 25),
        impact_panel=PanelGeometry(150, 100),
        impact=ImpactEvent(energy_J=40.0),
        loading="tension",
        tier=tier,
        transverse_stress_ratio=beta,
    )
    r = BvidAnalysis(cfg).run()
    assert r.residual_strength_MPa == 0.0 == r.knockdown
