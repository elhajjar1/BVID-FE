import dataclasses
import importlib.util
import json
import math
import statistics
import sys
import warnings
from pathlib import Path

import pytest

from bvidfe.core.geometry import ImpactorGeometry, PanelGeometry
from bvidfe.core.laminate import Laminate
from bvidfe.core.material import MATERIAL_LIBRARY
from bvidfe.impact.dent_model import (
    DENT_FIBRE_EXPONENT,
    DentEstimate,
    dent_depth_mm,
    dent_estimate,
    fiber_break_radius_mm,
    impact_severity,
)
from bvidfe.impact.mapping import ImpactEvent, impact_dent_estimate, impact_to_damage
from bvidfe.impact.olsson import onset_energy

ROOT = Path(__file__).resolve().parents[2]


def test_zero_below_threshold():
    m = MATERIAL_LIBRARY["IM7/8552"]
    assert dent_depth_mm(m, E_impact_J=1.0, E_onset_J=5.0, h_mm=2.0) == 0.0


def test_zero_at_threshold():
    m = MATERIAL_LIBRARY["IM7/8552"]
    assert dent_depth_mm(m, E_impact_J=5.0, E_onset_J=5.0, h_mm=2.0) == 0.0


def test_monotonic_in_energy():
    m = MATERIAL_LIBRARY["IM7/8552"]
    d1 = dent_depth_mm(m, E_impact_J=6.0, E_onset_J=5.0, h_mm=2.0)
    d2 = dent_depth_mm(m, E_impact_J=15.0, E_onset_J=5.0, h_mm=2.0)
    assert d2 > d1 > 0


@pytest.mark.parametrize("name", sorted(MATERIAL_LIBRARY))
def test_dent_constants_are_the_fitted_defaults(name):
    """One fitted pair for every preset (validation/README.md, dent fit)."""
    m = MATERIAL_LIBRARY[name]
    assert (m.dent_beta, m.dent_gamma) == (0.044, 0.57)


def test_dent_law_is_a_power_of_the_energy_above_onset():
    """d = dent_beta (E - E_onset) ** dent_gamma, independent of the
    thickness and the material's toughness below the h / 2 cap."""
    m = MATERIAL_LIBRARY["IM7/8552"]
    expected = 0.044 * 10.0**0.57
    assert expected == pytest.approx(0.16348, abs=1e-5)
    for h in (2.0, 4.0, 8.0):
        assert dent_depth_mm(m, 15.0, 5.0, h) == pytest.approx(expected, rel=1e-12)
    tougher = dataclasses.replace(m, G_Ic=2 * m.G_Ic)
    assert dent_depth_mm(tougher, 15.0, 5.0, 4.0) == pytest.approx(expected, rel=1e-12)
    custom = dataclasses.replace(m, dent_beta=0.1, dent_gamma=1.0)
    assert dent_depth_mm(custom, 15.0, 5.0, 4.0) == pytest.approx(1.0)


def test_impactor_shape_factors():
    m = MATERIAL_LIBRARY["IM7/8552"]
    hemi = dent_depth_mm(m, 15.0, 5.0, 10.0)
    assert dent_depth_mm(m, 15.0, 5.0, 10.0, shape="hemispherical") == hemi
    assert dent_depth_mm(m, 15.0, 5.0, 10.0, shape="conical") == pytest.approx(8.5 * hemi)
    assert dent_depth_mm(m, 15.0, 5.0, 10.0, shape="flat") == pytest.approx(0.03 * hemi)


def test_impact_mapping_passes_the_impactor_shape():
    m = MATERIAL_LIBRARY["IM7/8552"]
    lam = Laminate(m, [0, 45, -45, 90] * 6, 0.152)
    pan = PanelGeometry(150, 100)
    dents = {}
    for shape in ("hemispherical", "conical"):
        ev = ImpactEvent(energy_J=30.0, impactor=ImpactorGeometry(16.0, shape=shape))
        dents[shape] = impact_to_damage(ev, lam, pan).dent_depth_mm
    assert 0 < dents["hemispherical"] < dents["conical"]


def test_fiber_break_radius_zero_when_eta_zero():
    m = MATERIAL_LIBRARY["IM7/8552"]
    assert m.fiber_break_eta == 0.0
    assert fiber_break_radius_mm(m, E_impact_J=100.0) == 0.0


def test_fiber_break_radius_zero_below_threshold():
    m = MATERIAL_LIBRARY["IM7/8552"]
    m2 = dataclasses.replace(m, fiber_break_eta=0.1, fiber_break_E_threshold=50.0)
    # Below threshold
    assert fiber_break_radius_mm(m2, E_impact_J=10.0) == 0.0
    # Above threshold: positive
    assert fiber_break_radius_mm(m2, E_impact_J=100.0) > 0


def test_dent_depth_capped_at_half_thickness():
    m = MATERIAL_LIBRARY["IM7/8552"]
    h = 1.0  # mm
    # Very high energy that would otherwise produce a huge dent
    d = dent_depth_mm(m, E_impact_J=10_000.0, E_onset_J=1.0, h_mm=h)
    assert d == pytest.approx(0.5 * h)


@pytest.mark.parametrize("n_plies", [8, 16, 24, 32, 40])
@pytest.mark.parametrize("J_per_mm", [2.0, 4.0, 6.7, 10.0])
def test_cap_does_not_bind_for_typical_bvid(n_plies, J_per_mm):
    """Hemispherical 16 mm impact on a 150 x 100 mm QI panel up to 10 J/mm
    (1.5x the ASTM D7136 6.7 J/mm): the dent stays well below h / 2, and in
    the 0.05-0.8 mm range of measured BVID dents. The old law was on the cap
    0.2 J above onset."""
    lam = Laminate(MATERIAL_LIBRARY["IM7/8552"], [45, 0, -45, 90] * (n_plies // 4), 0.19)
    h = lam.thickness_mm
    ev = ImpactEvent(energy_J=J_per_mm * h, impactor=ImpactorGeometry(15.875))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        d = impact_to_damage(ev, lam, PanelGeometry(125, 75)).dent_depth_mm
    if d == 0.0:  # below onset
        return
    assert d < 0.35 * h
    assert 0.02 < d < 0.8


def _validator():
    spec = importlib.util.spec_from_file_location(
        "validate_bvid_public", ROOT / "validation" / "validate_bvid_public.py"
    )
    v = importlib.util.module_from_spec(spec)
    sys.modules["validate_bvid_public"] = v
    try:
        spec.loader.exec_module(v)
    finally:
        sys.modules.pop("validate_bvid_public", None)
    return v


def _predicted_dents(stem):
    """(predicted, measured, h, shape) for each case with a positive measured
    dent, with the onset energy of the impact panel at its centre, as
    ``impact_to_damage`` computes it (the full mapping is ~10x slower)."""
    v = _validator()
    _, cases, _ = v.load_dataset(v.DATASET_DIR / f"{stem}.json")
    out = []
    for c in cases:
        if not c.measured_dent_mm or c.measured_dent_mm <= 0:
            continue
        lam = Laminate(MATERIAL_LIBRARY[c.material], c.layup_deg, c.ply_thickness_mm)
        if c.impact_panel_Lx_mm is not None:
            pan = PanelGeometry(
                c.impact_panel_Lx_mm, c.impact_panel_Ly_mm, c.impact_boundary or c.boundary
            )
        else:
            pan = PanelGeometry(c.panel_Lx_mm, c.panel_Ly_mm, c.boundary)
        imp = ImpactorGeometry(c.impactor_diameter_mm, shape=c.impactor_shape)
        E0 = onset_energy(lam, pan, imp, location_xy_mm=(pan.Lx_mm / 2, pan.Ly_mm / 2))
        d = dent_depth_mm(lam.material, c.impact_energy_J, E0, lam.thickness_mm, imp.shape)
        out.append((d, c.measured_dent_mm, lam.thickness_mm, c.impactor_shape))
    return out


def test_dent_fit_lovejoy_scotti():
    """Median predicted / measured dent on the 8 IM7/8552 coupons (fitted:
    1.01; 8.2 with the old law). The band leaves room for onset-energy
    changes: the law is fitted on E - E_onset, and halving the onset moves
    this median by under 4%."""
    rows = _predicted_dents("lovejoy_scotti_im7_8552_cai")
    assert len(rows) == 8
    ratios = [p / m for p, m, _, _ in rows]
    assert statistics.median(ratios) == pytest.approx(1.0, abs=0.08)
    assert max(ratios) / min(ratios) < 1.3
    assert all(p < 0.5 * h for p, _, h, _ in rows)


def test_dent_fit_hasebe():
    """Median predicted / measured dent over the 308 Hasebe et al. specimens
    with a positive measured dent (fitted: 0.94 overall, 0.99 hemispherical,
    0.91 conical; 9.0 with the old law); 0.77-1.09 for onset energies 0.5-1.5x
    the current one."""
    rows = _predicted_dents("hasebe_t800s_3900_2b_cai")
    assert len(rows) == 308
    ratios = [p / m for p, m, _, _ in rows]
    assert 0.8 < statistics.median(ratios) < 1.15
    for shape in ("hemispherical", "conical"):
        r = [p / m for p, m, _, s in rows if s == shape]
        assert 0.8 < statistics.median(r) < 1.2, shape
    # The h / 2 cap binds only on thin laminates struck by the cone (seven
    # 8-ply specimens at 5.2 J), whose measured dents exceed h / 2 as well.
    capped = [(p, m, h) for p, m, h, s in rows if p >= 0.5 * h]
    assert len(capped) <= 10
    assert all(s == "conical" for p, _, h, s in rows if p >= 0.5 * h)
    assert all(m > 0.5 * h for _, m, h in capped)


# ---- The second regime: fibre failure past the knee (issue #237) -------------


@pytest.mark.parametrize(
    "name, knee, coeff",
    [
        ("AS4/3501-6", 1.0, 0.27),
        ("AS4/8552", 2.0, 0.27),
        ("IM7/8552", 3.65, 0.0),
        ("T800S/3900-2B", 3.6, 0.0),
        ("T700/2510", 1.0, 0.0),
        ("T800/epoxy", 1.0, 0.0),
    ],
)
def test_dent_knee_constants(name, knee, coeff):
    """A second regime only where a dent past the knee is measured
    (AS4/8552, AS4/3501-6); elsewhere the knee marks where the dent becomes
    a lower bound (validation/README.md, Dent depth)."""
    m = MATERIAL_LIBRARY[name]
    assert (m.dent_knee_severity, m.dent_fibre_coeff_mm) == (knee, coeff)


def test_the_default_card_has_no_second_regime():
    fields = {f.name: f.default for f in dataclasses.fields(MATERIAL_LIBRARY["IM7/8552"])}
    assert (fields["dent_knee_severity"], fields["dent_fibre_coeff_mm"]) == (1.0, 0.0)
    assert DENT_FIBRE_EXPONENT == 2.0


def test_severity_is_energy_over_thickness_to_the_three_halves():
    assert impact_severity(16.0, 4.0) == pytest.approx(2.0)
    assert dent_estimate(MATERIAL_LIBRARY["AS4/8552"], 16.0, 3.0, 4.0).severity == pytest.approx(
        2.0
    )


def test_basis_of_a_dent():
    """none at the onset, matrix below the knee, fibre past it on a card
    with a coefficient, lower_bound past it on a card without."""
    as4, im7 = MATERIAL_LIBRARY["AS4/8552"], MATERIAL_LIBRARY["IM7/8552"]
    h = 4.0  # h^1.5 = 8: the AS4/8552 knee is at 16 J, the IM7/8552 one at 29.2 J
    assert dent_estimate(as4, 3.0, 3.0, h) == DentEstimate(0.0, "none", 0.375)
    assert dent_estimate(as4, 12.0, 3.0, h).basis == "matrix"
    assert dent_estimate(as4, 16.0, 3.0, h).basis == "matrix"  # at the knee
    assert dent_estimate(as4, 24.0, 3.0, h).basis == "fibre"
    assert dent_estimate(im7, 24.0, 3.0, h).basis == "matrix"
    assert dent_estimate(im7, 32.0, 3.0, h).basis == "lower_bound"


def test_the_second_regime_adds_a_square_law_past_the_knee():
    m = MATERIAL_LIBRARY["AS4/8552"]
    first = 0.044 * 21.0**0.57  # 24 J, 3 J onset
    d = dent_estimate(m, 24.0, 3.0, 4.0)
    assert d.severity == pytest.approx(3.0)
    assert d.depth_mm == pytest.approx(first + 0.27 * (3.0 - 2.0) ** 2, rel=1e-12)
    assert d.depth_mm == pytest.approx(0.5195, abs=1e-4)
    assert not d.capped
    custom = dataclasses.replace(m, dent_knee_severity=1.0, dent_fibre_coeff_mm=0.1)
    assert dent_depth_mm(custom, 24.0, 3.0, 4.0) == pytest.approx(first + 0.1 * 2.0**2)


def test_a_lower_bound_is_the_law_below_the_knee():
    """Without a coefficient nothing is added: the depth is what it was
    before the second regime existed."""
    m = MATERIAL_LIBRARY["IM7/8552"]
    d = dent_estimate(m, 40.0, 3.0, 4.0)
    assert d.basis == "lower_bound" and d.severity == pytest.approx(5.0)
    assert d.depth_mm == pytest.approx(0.044 * 37.0**0.57, rel=1e-12)
    off = dataclasses.replace(MATERIAL_LIBRARY["AS4/8552"], dent_fibre_coeff_mm=0.0)
    assert dent_estimate(off, 40.0, 3.0, 4.0).depth_mm == pytest.approx(d.depth_mm, rel=1e-12)


@pytest.mark.parametrize("shape", ["conical", "flat"])
def test_the_second_regime_is_for_a_hemispherical_impactor(shape):
    """No dent past the knee is measured for the cone or the flat end: the
    shape factor alone, marked as a lower bound."""
    # A thick plate keeps the cone off the h / 2 cap; its severity is 0.095,
    # so the knee is lowered to put the impact past it.
    m = dataclasses.replace(MATERIAL_LIBRARY["AS4/8552"], dent_knee_severity=0.05)
    d = dent_estimate(m, 24.0, 3.0, 40.0, shape=shape)
    below = dataclasses.replace(m, dent_fibre_coeff_mm=0.0)
    assert d.basis == "lower_bound" and not d.capped
    assert d.depth_mm == pytest.approx(dent_depth_mm(below, 24.0, 3.0, 40.0, shape=shape))
    hemi = dent_estimate(m, 24.0, 3.0, 40.0)
    assert hemi.basis == "fibre"
    assert hemi.depth_mm > dent_depth_mm(below, 24.0, 3.0, 40.0)


def test_the_dent_is_continuous_and_rising_across_the_knee():
    m = MATERIAL_LIBRARY["AS4/8552"]
    h = 4.0
    knee_J = m.dent_knee_severity * h**1.5
    below = dent_depth_mm(m, knee_J - 1e-6, 3.0, h)
    above = dent_depth_mm(m, knee_J + 1e-6, 3.0, h)
    assert above == pytest.approx(below, abs=1e-6)
    energies = [3.0 + 0.5 * k for k in range(1, 120)]
    depths = [dent_depth_mm(m, e, 3.0, h) for e in energies]
    assert all(b >= a for a, b in zip(depths, depths[1:]))
    assert depths[-1] == 0.5 * h  # perforation: on the cap


def test_the_cap_is_reported():
    m = MATERIAL_LIBRARY["AS4/8552"]
    d = dent_estimate(m, 60.0, 3.0, 4.0)
    assert d.capped and d.depth_mm == 2.0 and d.basis == "fibre"
    assert not dent_estimate(m, 20.0, 3.0, 4.0).capped


@pytest.mark.parametrize("field", ["dent_knee_severity", "dent_fibre_coeff_mm"])
@pytest.mark.parametrize("bad", [-0.1, math.nan, math.inf, "1"])
def test_dent_knee_constants_are_validated(field, bad):
    with pytest.raises(ValueError, match=field):
        dataclasses.replace(MATERIAL_LIBRARY["IM7/8552"], **{field: bad})


def test_impact_dent_estimate_is_the_dent_of_the_damage_state():
    lam = Laminate(MATERIAL_LIBRARY["AS4/8552"], [45, 0, -45, 90] * 3 + [90, -45, 0, 45] * 3, 0.184)
    pan = PanelGeometry(125.0, 75.0)
    for energy in (2.0, 10.0, 30.0, 60.0):
        ev = ImpactEvent(energy_J=energy, impactor=ImpactorGeometry(12.7), mass_kg=5.7)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            damage = impact_to_damage(ev, lam, pan)
        est = impact_dent_estimate(ev, lam, pan)
        assert est.depth_mm == damage.dent_depth_mm
        assert est.severity == pytest.approx(energy / lam.thickness_mm**1.5)
    assert est.capped and est.basis == "fibre"


# ---- The measured dents the second regime rests on ---------------------------


def _falco_rows(material=None):
    """(estimate, measured, h) for the 40 dents of Falco et al. (2022),
    validation/dents/falco_as4_8552_dents.json."""
    data = json.loads((ROOT / "validation/dents/falco_as4_8552_dents.json").read_text())
    m = material or MATERIAL_LIBRARY[data["material"]]
    pan = PanelGeometry(*data["window_mm"], boundary=data["boundary"])
    imp = ImpactorGeometry(data["impactor"]["diameter_mm"], shape=data["impactor"]["shape"])
    rows = []
    for lam_data in data["laminates"]:
        lam = Laminate(m, lam_data["layup_deg"], data["ply_thickness_mm"])
        assert lam.thickness_mm == pytest.approx(lam_data["thickness_mm"])
        E0 = onset_energy(lam, pan, imp)
        for energy, measured in lam_data["dent_mm_by_energy_J"]:
            est = dent_estimate(m, energy, E0, lam.thickness_mm)
            rows.append((est, measured, lam.thickness_mm))
    return rows


def _typical_factor(pairs):
    """exp(mean |ln(predicted / measured)|): 1 is exact, 2 a factor of two."""
    return math.exp(statistics.fmean(abs(math.log(p / m)) for p, m in pairs))


def test_falco_dents_with_the_second_regime():
    """The fit (validation/README.md, Dent depth): typical error 1.48x
    (1.44x off the h / 2 cap), median 1.05; none of the 23 dents of 0.30 mm
    or more is predicted below 0.30 mm."""
    rows = _falco_rows()
    assert len(rows) == 40
    pairs = [(e.depth_mm, m) for e, m, _ in rows]
    assert _typical_factor(pairs) == pytest.approx(1.48, abs=0.05)
    assert statistics.median(p / m for p, m in pairs) == pytest.approx(1.05, abs=0.08)
    visible = [(p, m) for p, m in pairs if m >= 0.30]
    assert len(visible) == 23
    assert all(p >= 0.30 for p, _ in visible)
    assert sum(e.basis == "fibre" for e, _, _ in rows) == 27
    # The cap binds on four impacts, at or near perforation: their measured
    # dents are 0.87 to 3.2 times h / 2.
    capped = [(m, h) for e, m, h in rows if e.capped]
    assert len(capped) == 4
    assert all(m > 0.85 * 0.5 * h for m, h in capped)


def test_falco_dents_without_the_second_regime():
    """What the law below the knee does on the same dents: 2.7x typically,
    0.42 at the median, and 15 of the 23 visible dents predicted as barely
    visible. This is what issue #237 reported."""
    off = dataclasses.replace(MATERIAL_LIBRARY["AS4/8552"], dent_fibre_coeff_mm=0.0)
    pairs = [(e.depth_mm, m) for e, m, _ in _falco_rows(off)]
    assert _typical_factor(pairs) == pytest.approx(2.67, abs=0.1)
    assert statistics.median(p / m for p, m in pairs) == pytest.approx(0.42, abs=0.04)
    assert sum(p < 0.30 <= m for p, m in pairs) == 15


def test_falco_constants_are_the_least_squares_fit():
    """Log least squares of d1 + c (x - knee)^2 on the 40 dents gives
    c = 0.276, knee = 1.99; used as 0.27 and 2.0."""
    scipy_optimize = pytest.importorskip("scipy.optimize")
    off = dataclasses.replace(MATERIAL_LIBRARY["AS4/8552"], dent_fibre_coeff_mm=0.0)
    rows = _falco_rows(off)
    first = [e.depth_mm for e, _, _ in rows]
    x = [e.severity for e, _, _ in rows]
    measured = [m for _, m, _ in rows]
    assert not any(e.capped for e, _, _ in rows)

    def residuals(q):
        return [
            math.log((d1 + q[0] * max(xi - q[1], 0.0) ** 2) / m)
            for d1, xi, m in zip(first, x, measured)
        ]

    fit = scipy_optimize.least_squares(residuals, [0.3, 2.0], bounds=([0.0, 0.3], [10.0, 4.0]))
    assert fit.x[0] == pytest.approx(0.276, abs=0.01)
    assert fit.x[1] == pytest.approx(1.99, abs=0.03)
    m = MATERIAL_LIBRARY["AS4/8552"]
    assert (m.dent_fibre_coeff_mm, m.dent_knee_severity) == (0.27, 2.0)


def test_portanova_nominal_dents():
    """Out of the Falco fit but for the knee: Portanova's AS4/3501-6 panels
    (NASA CR-198265), three damage levels per thickness at nominal dents of
    0.005, 0.04 and 0.10 in. 1.32x typically with the second regime (3.6x
    without), and all eight panels at 1.0 and 2.5 mm predicted visible
    (five were predicted below 0.30 mm)."""
    v = _validator()
    _, cases, _ = v.load_dataset(v.DATASET_DIR / "portanova_as4_3501_6_tai.json")
    by_plies: dict = {}
    for c in cases:
        by_plies.setdefault(len(c.layup_deg), []).append(c)
    assert sorted(by_plies) == [16, 24, 32, 48]

    def pairs(material):
        out = []
        for group in by_plies.values():
            group = sorted(group, key=lambda c: c.impact_energy_J)
            for c, nominal in zip(group, (0.127, 1.016, 2.54), strict=True):
                lam = Laminate(material, c.layup_deg, c.ply_thickness_mm)
                pan = PanelGeometry(c.impact_panel_Lx_mm, c.impact_panel_Ly_mm, c.impact_boundary)
                ev = ImpactEvent(
                    energy_J=c.impact_energy_J,
                    impactor=ImpactorGeometry(c.impactor_diameter_mm),
                    mass_kg=c.impactor_mass_kg,
                )
                out.append((impact_dent_estimate(ev, lam, pan).depth_mm, nominal))
        return out

    m = MATERIAL_LIBRARY["AS4/3501-6"]
    new = pairs(m)
    assert _typical_factor(new) == pytest.approx(1.32, abs=0.06)
    assert all(p >= 0.30 for p, nominal in new if nominal >= 1.0)
    assert all(p < 0.30 for p, nominal in new if nominal < 0.30)
    old = pairs(dataclasses.replace(m, dent_fibre_coeff_mm=0.0))
    assert _typical_factor(old) == pytest.approx(3.59, abs=0.15)
    assert sum(p < 0.30 for p, nominal in old if nominal >= 1.0) == 5


@pytest.mark.parametrize(
    "stem", ["lovejoy_scotti_im7_8552_cai", "hasebe_t800s_3900_2b_cai", "sun_hallett_im7_8552_cai"]
)
def test_no_measured_dent_of_the_other_presets_is_past_their_knee(stem):
    """IM7/8552 and T800S/3900-2B put the knee just past their measured
    dents, which the law below the knee already fits: none of those cases
    is marked a lower bound."""
    v = _validator()
    _, cases, _ = v.load_dataset(v.DATASET_DIR / f"{stem}.json")
    worst = 0.0
    for c in cases:
        if not c.measured_dent_mm or c.measured_dent_mm <= 0:
            continue
        m = MATERIAL_LIBRARY[c.material]
        assert m.dent_fibre_coeff_mm == 0.0
        h = len(c.layup_deg) * c.ply_thickness_mm
        worst = max(worst, impact_severity(c.impact_energy_J, h) / m.dent_knee_severity)
    assert 0.6 < worst < 1.0
