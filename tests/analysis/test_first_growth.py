"""First-growth stress: the local energy release rate and mode mix along the
delamination front (issue #230)."""

import json
import math
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from bvidfe import MATERIAL_LIBRARY, ImpactEvent
from bvidfe.analysis import AnalysisConfig, BvidAnalysis
from bvidfe.analysis import semi_analytical as sa
from bvidfe.analysis.semi_analytical import (
    FIRST_GROWTH_CARRIED_MAX,
    FIRST_GROWTH_TESTED_RANGE,
    _bk_toughness,
    _growth_film,
    _growth_terms,
    _PostbuckledFilm,
    first_growth_stress,
    mixed_mode_toughness,
    sublaminate_growth_stress,
    weakest_first_growth,
    weakest_sublaminate_growth,
)
from bvidfe.core.geometry import ImpactorGeometry, PanelGeometry
from bvidfe.core.laminate import Laminate
from bvidfe.damage.state import DamageState, DelaminationEllipse
from bvidfe.report.ncr import recommend_disposition
from bvidfe.sweep.parametric_sweep import sweep_energies

GROWTH = Path(__file__).resolve().parents[2] / "validation" / "growth"
_QI8 = [0, 45, -45, 90, 90, -45, 45, 0]
_M = MATERIAL_LIBRARY["IM7/8552"]


def _isotropic(h=0.5, E=70e3, nu=0.3):
    Q = E / (1 - nu**2) * np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]])
    return Q * h**3 / 12, Q * h


def _film(layup, interface, a, b, angle, material=_M, t=0.152):
    lam = Laminate(material, layup, t)
    e = DelaminationEllipse(interface, (75.0, 50.0), a, b, angle)
    return _growth_film(lam, e, _growth_terms(lam, e, "simply_supported"))


def _config(energy_J=5.0, **changes):
    base = dict(
        material="IM7/8552",
        layup_deg=_QI8,
        ply_thickness_mm=0.152,
        panel=PanelGeometry(150, 100),
        loading="compression",
        tier="semi_analytical",
        impact=ImpactEvent(energy_J, ImpactorGeometry(16.0), mass_kg=5.5),
    )
    return AnalysisConfig(**{**base, **changes})


# --- the rate along the front ---------------------------------------------


@pytest.mark.parametrize(
    "layup, interface, a, b, angle, ratio",
    [
        ([0, 90, 90, 0] * 4, 2, 15.0, 15.0, 0.0, 2.0),
        ([45, 0, -45, 90, 90, -45, 0, 45], 1, 14.0, 9.0, 30.0, 3.0),  # B, D16 and A16
        ([0, 45, -45, 90, 90, -45, 45, 0], 0, 10.0, 6.0, -45.0, 4.0),
    ],
)
def test_front_rate_averages_to_the_release_rate_matrix(
    monkeypatch, layup, interface, a, b, angle, ratio
):
    # Two routes to the same energy: the edge's strains here, the derivative
    # of the film's energy with the shape there. On the default basis (degree
    # 8) they differ by up to 10% of the larger rate, on degree 12 by 0.2%.
    monkeypatch.setattr(sa, "_ELLIPSE_BASE_DEGREE", 12)
    film = _film(layup, interface, a, b, angle)
    N = ratio * film.N_cr
    G, _ = film.front_release_rates(N)
    t = np.arange(G.size) * np.pi / G.size
    G_a, G_b, G_ab = film.release_rate_matrix(N)
    scale = max(G_a, G_b)
    assert 2 * np.mean(G * np.cos(t) ** 2) == pytest.approx(G_a, abs=0.005 * scale)
    assert 2 * np.mean(G * np.sin(t) ** 2) == pytest.approx(G_b, abs=0.005 * scale)
    assert 2 * np.mean(G * np.sin(t) * np.cos(t)) == pytest.approx(G_ab, abs=0.005 * scale)
    assert G.max() > film.largest_release_rate(N)[0]


@pytest.mark.parametrize("ratio", [2.0, 4.0, 8.0])
def test_long_ellipse_has_the_straight_blisters_rate_and_mode_mix(ratio):
    # Hutchinson & Suo (1992): G = h / 2E' (s - s_c)(s + 3 s_c), tan(psi) =
    # (4 cos w + sqrt(3) xi sin w) / (-4 sin w + sqrt(3) xi cos w), xi^2 =
    # 4/3 (s / s_c - 1). The faces close (all shear) where the opening mode
    # would be negative, beyond s / s_c = 7.6.
    h, E, nu = 0.5, 70e3, 0.3
    D, A = _isotropic(h, E, nu)
    film = _PostbuckledFilm(D, A, 10.0, 80.0, 1.0, nu, 0.0)
    N = ratio * film.N_cr
    G, shear = film.front_release_rates(N)
    s, s_c = N / h, film.N_cr / h
    strip = h * (1 - nu**2) / (2 * E) * (s - s_c) * (s + 3 * s_c)
    assert G[0] == pytest.approx(strip, rel=0.02)
    w = math.radians(52.1)
    xi = math.sqrt(4 / 3 * (ratio - 1))
    opening = 4 * math.sin(w) - math.sqrt(3) * xi * math.cos(w)
    sliding = 4 * math.cos(w) + math.sqrt(3) * xi * math.sin(w)
    expected = sliding**2 / (sliding**2 + max(opening, 0.0) ** 2)
    assert shear[0] == pytest.approx(expected, abs=0.02)


def test_mode_mix_starts_at_the_bending_edges():
    # At onset the edge carries a moment alone: psi = 90 - 52.1 deg, a shear
    # share of cos^2(52.1 deg). The rate itself is zero there.
    D, A = _isotropic()
    film = _PostbuckledFilm(D, A, 12.0, 12.0, 1.0, 1.0, 0.0)
    _, shear = film.front_release_rates(1.0005 * film.N_cr)
    assert shear == pytest.approx(math.cos(math.radians(52.1)) ** 2, abs=0.03)
    G, shear = film.front_release_rates(film.N_cr)
    assert not G.any() and not shear.any()


def test_equibiaxial_isotropic_circle_has_the_same_rate_all_round():
    D, A = _isotropic()
    film = _PostbuckledFilm(D, A, 12.0, 12.0, 1.0, 1.0, 0.0)
    N = 3.0 * film.N_cr
    G, shear = film.front_release_rates(N)
    assert G == pytest.approx(film.release_rates(N)[0], rel=5e-3)
    assert np.ptp(shear) < 2e-3 and 0.4 < shear[0] < 1.0


@pytest.mark.parametrize("layup, interface", [([0, 90, 90, 0] * 4, 2), (_QI8, 1)])
def test_the_film_bulges_away_from_the_substrate_whichever_sign_it_is_solved_with(layup, interface):
    film = _film(layup, interface, 14.0, 9.0, 0.0)
    N = 3.0 * film.N_cr
    G, shear = film.front_release_rates(N)
    film._states = [(n, -c) for n, c in film._states]
    G_flipped, shear_flipped = film.front_release_rates(N)
    assert np.array_equal(G, G_flipped) and np.array_equal(shear, shear_flipped)
    assert shear.min() < 0.9  # the moment opens the front somewhere


# --- the criterion --------------------------------------------------------


def test_first_growth_is_where_the_local_rate_reaches_the_local_toughness():
    lam = Laminate(_M, _QI8, 0.152)
    e = DelaminationEllipse(1, (75.0, 50.0), 15.0, 9.0, 45.0)
    g = first_growth_stress(lam, e)
    terms = _growth_terms(lam, e, "simply_supported")
    film = _growth_film(lam, e, terms)
    G, shear = film.front_release_rates(g.film_stress_MPa * terms.h)
    ratio = G / _bk_toughness(_M, shear)
    assert ratio.max() == pytest.approx(1.0, rel=1e-5)
    i = int(np.argmax(ratio))
    assert g.shear_fraction == pytest.approx(shear[i])
    assert g.stress_MPa == pytest.approx(g.film_stress_MPa / terms.k)
    x, y = 15.0 * math.cos(math.radians(i)), 9.0 * math.sin(math.radians(i))
    assert math.tan(math.radians(g.front_angle_deg - 45.0)) == pytest.approx(y / x, rel=1e-6)
    assert -90.0 < g.front_angle_deg <= 90.0


def test_local_toughness_runs_from_mode_i_to_mode_ii():
    s = np.array([0.0, math.sin(math.radians(52.1)) ** 2, 1.0])
    assert _bk_toughness(_M, s) == pytest.approx([_M.G_Ic, mixed_mode_toughness(_M), _M.G_IIc])


def test_a_delamination_grows_across_the_load_first():
    # A 0 deg film under uniaxial compression: the sides of the delamination.
    lam = Laminate(_M, [0] * 16, 0.152)
    g = first_growth_stress(lam, DelaminationEllipse(2, (75.0, 50.0), 20.0, 20.0, 0.0))
    assert abs(g.front_angle_deg) == pytest.approx(90.0, abs=1.0)


def test_circle_does_not_depend_on_its_orientation():
    lam = Laminate(_M, _QI8, 0.152)
    stress = [
        first_growth_stress(lam, DelaminationEllipse(1, (75.0, 50.0), 12.0, 12.0, a)).stress_MPa
        for a in (0.0, 30.0, 75.0)
    ]
    assert stress == pytest.approx([stress[0]] * 3, rel=2e-3)


def test_first_growth_converges_with_the_ritz_basis(monkeypatch):
    lam = Laminate(_M, _QI8, 0.152)
    e = DelaminationEllipse(1, (75.0, 50.0), 15.0, 9.0, 45.0)
    coarse = first_growth_stress(lam, e).stress_MPa
    monkeypatch.setattr(sa, "_ELLIPSE_BASE_DEGREE", 14)
    assert first_growth_stress(lam, e).stress_MPa == pytest.approx(coarse, rel=0.03)


def test_no_growth_without_a_compressed_film():
    lam = Laminate(_M, _QI8, 0.152)
    e = DelaminationEllipse(1, (75.0, 50.0), 12.0, 12.0, 0.0)
    g = first_growth_stress(lam, e, loading="tension", transverse_stress_ratio=0.5)
    assert math.isinf(g.stress_MPa) and g.front_angle_deg is None and g.shear_fraction is None
    damage = DamageState([e], dent_depth_mm=0.0)
    assert weakest_first_growth(lam, damage, loading="tension", transverse_stress_ratio=0.5) is None
    assert weakest_first_growth(lam, DamageState([], dent_depth_mm=0.0)) is None


# --- the weakest delamination ---------------------------------------------


@pytest.mark.parametrize("beta", [0.0, 0.5, -0.5])
@pytest.mark.parametrize("material", ["IM7/8552", "AS4/3501-6"])
def test_the_pruned_search_finds_the_weakest_delamination(material, beta):
    cfg = _config(6.0, material=material, layup_deg=[45, 0, -45, 90, 90, -45, 0, 45] * 2)
    lam = Laminate(MATERIAL_LIBRARY[material], cfg.layup_deg, 0.152)
    damage = BvidAnalysis(cfg)._resolve_damage(lam)
    found = weakest_first_growth(lam, damage, transverse_stress_ratio=beta)
    every = [
        first_growth_stress(lam, e, transverse_stress_ratio=beta) for e in damage.delaminations
    ]
    weakest = min(every, key=lambda g: g.stress_MPa)
    assert found.interface_index == weakest.interface_index
    assert found.stress_MPa == pytest.approx(weakest.stress_MPa, rel=1e-6)
    for e, g in zip(damage.delaminations, every):
        terms = _growth_terms(lam, e, "simply_supported", transverse_stress_ratio=beta)
        assert sa._first_growth_lower_bound(terms, lam.material) <= g.stress_MPa


def test_it_starts_below_the_whole_fronts_growth():
    lam = Laminate(_M, _QI8, 0.152)
    damage = BvidAnalysis(_config(5.0))._resolve_damage(lam)
    ratio = (
        weakest_first_growth(lam, damage).stress_MPa
        / weakest_sublaminate_growth(lam, damage).growth_stress_MPa
    )
    assert 0.5 < ratio < 0.95


# --- against the tests on planted delaminations ---------------------------


def _specimens():
    for path in sorted(GROWTH.glob("*.json")):
        d = json.loads(path.read_text())
        c = d["ply_card"]
        material = replace(
            MATERIAL_LIBRARY["IM7/8552"],
            name=d["material"],
            E11=1e3 * c["E11_GPa"],
            E22=1e3 * c["E22_GPa"],
            G12=1e3 * c["G12_GPa"],
            nu12=c["nu12"],
            G_Ic=c["G_Ic"],
            G_IIc=c["G_IIc"],
            nu23=0.45,
        )
        for x in d["cases"]:
            lam = Laminate(
                material, x["layup_deg"], x.get("ply_thickness_mm") or d["ply_thickness_mm"]
            )
            e = DelaminationEllipse(
                x["interface_index"],
                (75.0, 50.0),
                x["major_mm"],
                x["minor_mm"],
                float(x["orientation_deg"]),
            )
            if "measured_growth_microstrain" in x:
                E_x = lam.effective_engineering_constants()[0]
                measured = 1e-6 * np.mean(x["measured_growth_microstrain"]) * E_x
            elif x["measured_growth_MPa"] is None:
                continue
            else:
                measured = np.mean(x["measured_growth_MPa"])
            yield d["name"], lam, e, float(measured)


def test_against_the_measured_growth_of_planted_delaminations():
    first, whole = {}, {}
    for name, lam, e, measured in _specimens():
        first.setdefault(name, []).append(first_growth_stress(lam, e).stress_MPa / measured)
        growth = sublaminate_growth_stress(lam, e).growth_stress_MPa
        whole.setdefault(name, []).append(growth / measured)
    assert {k: len(v) for k, v in first.items()} == {
        "butler_t700_m21_growth": 8,
        "peck_t300_976_growth": 8,
        "reeder_as4_3501_6_growth": 2,
    }
    every = np.concatenate(list(first.values()))
    assert np.exp(np.mean(np.log(every))) == pytest.approx(1.45, abs=0.01)
    assert np.exp(np.mean(np.log(np.concatenate(list(whole.values()))))) == pytest.approx(
        2.07, abs=0.01
    )
    assert np.mean(first["butler_t700_m21_growth"]) == pytest.approx(1.54, abs=0.01)
    assert np.mean(first["peck_t300_976_growth"]) == pytest.approx(1.46, abs=0.01)
    assert np.mean(first["reeder_as4_3501_6_growth"]) == pytest.approx(1.22, abs=0.01)
    # The range the notes, the report and the app quote.
    low, high = FIRST_GROWTH_TESTED_RANGE  # rounded outwards
    assert low <= 1 / every.max() < low + 0.01 and high - 0.01 < 1 / every.min() <= high


# --- how it is reported ---------------------------------------------------


def test_runs_do_not_depend_on_the_runs_before_them():
    cfg = _config(20.0)
    a, b = BvidAnalysis(cfg).run(), BvidAnalysis(cfg).run()
    assert a.first_growth_stress_MPa == b.first_growth_stress_MPa
    assert a.residual_strength_MPa == b.residual_strength_MPa
    assert sa._SHARED_FILMS.get() is None


def _first_notes(result):
    return [n for n in result.notes if n.startswith("First growth: ")]


def test_result_reports_first_growth_and_leaves_the_strength_alone():
    r = BvidAnalysis(_config(5.0)).run()
    lam = Laminate(_M, _QI8, 0.152)
    g = weakest_first_growth(lam, r.damage)
    # The run reuses the states of its growth solve.
    assert r.first_growth_stress_MPa == pytest.approx(g.stress_MPa, rel=1e-6)
    assert r.first_growth_interface == g.interface_index
    # The strength is still min(Soutis, growth of the whole front).
    soutis = BvidAnalysis(_config(5.0, tier="empirical")).run().residual_strength_MPa
    whole = weakest_sublaminate_growth(lam, r.damage).growth_stress_MPa
    assert r.residual_strength_MPa == min(soutis, whole) > r.first_growth_stress_MPa
    (note,) = _first_notes(r)
    assert f"{g.stress_MPa:.1f} MPa, below the residual strength of" in note
    assert "0.53 to 0.88" in note and "1.5 times" in note
    out = r.to_dict()
    assert out["first_growth_stress_MPa"] == r.first_growth_stress_MPa
    assert out["first_growth_interface"] == g.interface_index
    assert f"first_growth_stress_MPa: {g.stress_MPa:.1f}" in r.summary()


def test_the_note_covers_the_scatter_of_the_tests():
    from bvidfe.analysis.bvid import _first_growth_note

    g = sa.FirstGrowth(3, 200.0, 400.0)
    assert "below the residual strength of 250.0 MPa" in _first_growth_note(g, 250.0)
    above = _first_growth_note(g, 150.0)
    assert "above the residual strength of 150.0 MPa, but it may start lower, from 106.0" in above
    assert _first_growth_note(g, FIRST_GROWTH_TESTED_RANGE[0] * 200.0) is None


@pytest.mark.parametrize(
    "changes",
    [
        {"tier": "empirical"},
        {"loading": "tension"},
        {"loading": "tension", "transverse_stress_ratio": 0.5},
        {"impact": ImpactEvent(0.5, ImpactorGeometry(16.0), mass_kg=5.5)},  # below the onset
    ],
)
def test_no_first_growth_where_the_tier_has_no_growth_model_or_there_is_no_damage(changes):
    r = BvidAnalysis(_config(5.0, **changes)).run()
    assert r.first_growth_stress_MPa is None and r.first_growth_interface is None
    assert not _first_notes(r) and "first_growth" not in r.summary()


def test_lateral_compression_under_tension_can_start_growth():
    r = BvidAnalysis(_config(5.0, loading="tension", transverse_stress_ratio=-1.0)).run()
    assert r.first_growth_stress_MPa > 0


def test_report_flags_growth_that_may_start_below_the_strength():
    out = BvidAnalysis(_config(5.0)).run().to_dict()
    (flag,) = [f for f in recommend_disposition(out)["flags"] if "MAY START BEFORE" in f]
    assert "no growth is allowed" in flag
    out["first_growth_stress_MPa"] = 2.0 * out["residual_strength_MPa"]
    assert not [f for f in recommend_disposition(out)["flags"] if "MAY START BEFORE" in f]
    del out["first_growth_stress_MPa"]  # a result saved before #230
    assert not [f for f in recommend_disposition(out)["flags"] if "MAY START BEFORE" in f]


def test_sweep_has_a_first_growth_column():
    df = sweep_energies(_config(5.0), [0.5, 5.0])
    assert math.isnan(df.first_growth_MPa[0])
    assert df.first_growth_MPa[1] == BvidAnalysis(_config(5.0)).run().first_growth_stress_MPa


def test_a_measured_coupon_carried_more_than_first_growth():
    # Portanova & Poe, 32 plies, 9.9 J: the largest ratio of the 64 coupons,
    # and why the stress is not used as a strength.
    path = GROWTH.parent / "datasets" / "portanova_as4_3501_6_cai.json"
    c = min(json.loads(path.read_text())["cases"], key=lambda c: c["impact_energy_J"])
    r = BvidAnalysis(
        AnalysisConfig(
            material=c["material"],
            layup_deg=c["layup_deg"],
            ply_thickness_mm=c["ply_thickness_mm"],
            panel=PanelGeometry(c["panel_Lx_mm"], c["panel_Ly_mm"], boundary=c["boundary"]),
            loading="compression",
            tier="semi_analytical",
            impact=ImpactEvent(
                c["impact_energy_J"],
                ImpactorGeometry(c["impactor_diameter_mm"], c["impactor_shape"]),
                mass_kg=c["impactor_mass_kg"],
            ),
            impact_panel=PanelGeometry(
                c["impact_panel_Lx_mm"],
                c["impact_panel_Ly_mm"],
                boundary=c["impact_boundary"],
            ),
        )
    ).run()
    carried = c["measured_strength_MPa"] / r.first_growth_stress_MPa
    assert carried == pytest.approx(FIRST_GROWTH_CARRIED_MAX, abs=0.02)
