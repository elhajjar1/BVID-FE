"""fe3d first-ply failure must see impact damage.

Delaminations used to soften only the out-of-plane stiffness, and the
fibre-break core is disabled in every material preset, so under in-plane
load the damaged and undamaged stress fields were the same and the fe3d
tension knockdown was 1.000 at 5-30 J. The damage zone (the projected
footprint of the delaminations, where matrix cracks, delaminations and
fibre damage overlap) is now a soft inclusion: in-plane stiffness x0.3
through the thickness.

Damage-zone elements fail at the strain intact material would (strain
equivalence): the criterion sees their effective stress, so their strength
drops with their stiffness. Keeping full strengths made a larger zone look
stronger, up to an intact strength for a fully softened panel.

Under tension the zone keeps its fibre-direction stiffness, and so its
fibre tension strength: delaminations and matrix cracks cut no fibres.
With the whole in-plane stiffness softened in tension too, the zone failed
as if its fibres were cut (8-ply QI 15 J knockdown 0.24 at 5 mm, about one
third of the closed-form TAI; 0.335 against 0.889 measured on Korbelin et
al.'s coupons). Compression is unchanged.

The failure stress was also the failure strain times the pristine CLT
modulus, so a softened panel was credited with load it cannot carry (a
uniformly softened panel reported 3.3x its intact strength). It is now the
reaction force on the loaded edge at failure over the gross area.
"""

from __future__ import annotations

import math
from dataclasses import replace

import numpy as np
import pytest

from bvidfe import AnalysisConfig, BvidAnalysis, MeshParams
from bvidfe.analysis import fe_tier as ft
from bvidfe.analysis.fe_mesh import (
    DAMAGE_OOP_FACTOR,
    DAMAGE_ZONE_INPLANE_FACTOR,
    build_fe_mesh,
)
from bvidfe.core.geometry import ImpactorGeometry, PanelGeometry
from bvidfe.core.laminate import Laminate
from bvidfe.core.material import MATERIAL_LIBRARY
from bvidfe.damage.state import DamageState, DelaminationEllipse
from bvidfe.impact.mapping import ImpactEvent
from tests._area import former_zone
from tests._tai import small_hole
from tests.analysis._fe3d_fixtures import QI8, impact_cfg

_UNDAMAGED = DamageState(delaminations=[], dent_depth_mm=0.0)


def _small_cfg(
    loading: str = "tension", damage: DamageState = _UNDAMAGED, material="IM7/8552"
) -> AnalysisConfig:
    return AnalysisConfig(
        material=material,
        layup_deg=[0, 90, 0, 90],
        ply_thickness_mm=0.2,
        panel=PanelGeometry(20.0, 10.0),
        loading=loading,
        tier="fe3d",
        damage=damage,
        mesh=MeshParams(elements_per_ply=2, in_plane_size_mm=2.0),
    )


def test_damage_zone_softens_in_plane_stiffness_through_the_thickness():
    ell = DelaminationEllipse(1, (10.0, 5.0), 6.0, 3.0, 0.0)
    mesh = build_fe_mesh(_small_cfg(), DamageState([ell], dent_depth_mm=0.3))
    centroids = np.array([mesh.node_coords[c].mean(axis=0) for c in mesh.element_connectivity])
    inside = ((centroids[:, 0] - 10.0) / 6.0) ** 2 + ((centroids[:, 1] - 5.0) / 3.0) ** 2 <= 1.0
    assert inside.any() and (~inside).any()
    # Every ply in the footprint's columns, not just the delaminated interface.
    assert set(mesh.ply_indices[inside]) == {0, 1, 2, 3}
    f = mesh.in_plane_damage_factors
    # Elements wholly inside the footprint take the zone factor, those
    # straddling its edge the area-weighted value between it and 1.
    assert f.min() == pytest.approx(DAMAGE_ZONE_INPLANE_FACTOR)
    assert np.all((f >= DAMAGE_ZONE_INPLANE_FACTOR - 1e-12) & (f <= 1.0))
    assert np.all(f[inside] < 1.0)
    assert ((f > DAMAGE_ZONE_INPLANE_FACTOR + 1e-12) & (f < 1.0)).any()
    # Same in-plane factor in every ply of a column.
    assert np.ptp(f.reshape(-1, 5 * 10), axis=0).max() == 0.0
    # Out-of-plane softening stays at the delaminated interface only.
    assert np.all(mesh.damage_factors[mesh.damage_factors < 1.0] == DAMAGE_OOP_FACTOR)
    assert (mesh.damage_factors[inside] == 1.0).any()


def test_damage_zone_factor_is_the_soft_inclusion_value():
    """One value for every preset, at the reference severity, fitted to 33
    CAI coupons (tests/analysis/test_fe3d_zone_severity.py)."""
    assert DAMAGE_ZONE_INPLANE_FACTOR == pytest.approx(0.19)
    for material in MATERIAL_LIBRARY.values():
        assert material.fe3d_zone_inplane_factor == DAMAGE_ZONE_INPLANE_FACTOR
        assert material.fe3d_zone_severity_exponent == 0.4


@pytest.mark.parametrize(
    "loading, beta", [("compression", 0.0), ("tension", 0.0), ("compression", 0.5)]
)
def test_every_fe3d_path_takes_the_zone_factor_of_the_material(loading, beta, monkeypatch):
    """CAI, TAI and the biaxial solves all build their mesh with the
    material's fe3d_zone_inplane_factor, and the residual follows it."""
    ell = DelaminationEllipse(1, (10.0, 5.0), 6.0, 3.0, 0.0)
    damage = DamageState([ell], dent_depth_mm=0.3)
    real_build = ft.build_fe_mesh
    seen: list[float] = []

    def spy(config, damage):
        mesh = real_build(config, damage)
        if damage.delaminations:
            seen.append(float(mesh.in_plane_damage_factors.min()))
        return mesh

    monkeypatch.setattr(ft, "build_fe_mesh", spy)
    knockdown = {}
    for f in (DAMAGE_ZONE_INPLANE_FACTOR, 0.4):
        seen.clear()
        material = replace(MATERIAL_LIBRARY["IM7/8552"], name="t", fe3d_zone_inplane_factor=f)
        cfg = replace(_small_cfg(loading, damage), material=material, transverse_stress_ratio=beta)
        knockdown[f] = BvidAnalysis(cfg).run().knockdown
        assert seen and all(v == pytest.approx(f) for v in seen)
    assert knockdown[0.4] != pytest.approx(knockdown[DAMAGE_ZONE_INPLANE_FACTOR], rel=1e-3)


@pytest.mark.parametrize("loading", ["tension", "compression"])
def test_first_ply_failure_stress_of_uniformly_softened_panel(loading, monkeypatch):
    """A panel softened in-plane x0.3 everywhere (fibres included: a
    fiber-break core over the whole panel in tension) fails at the intact
    failure strain (strain equivalence) and so carries ~0.3x the load.
    Failure strain x pristine modulus with full strengths reported it 3.3x
    stronger; the reaction force with full strengths reported it as strong
    as intact."""
    lam = Laminate(MATERIAL_LIBRARY["IM7/8552"], [0, 90, 0, 90], 0.2)
    cfg = _small_cfg(loading)
    fpf = ft._fe3d_cai_first_ply_failure if loading == "compression" else ft.fe3d_tai
    intact = fpf(cfg, _UNDAMAGED, lam, math.inf)

    real_build = ft.build_fe_mesh

    def uniformly_softened(config, damage):
        mesh = real_build(config, damage)
        mesh.in_plane_damage_factors[:] = 0.3
        mesh.fiber_tension_factors[:] = 0.3
        return mesh

    monkeypatch.setattr(ft, "build_fe_mesh", uniformly_softened)
    softened = fpf(cfg, _UNDAMAGED, lam, math.inf)
    assert softened / intact == pytest.approx(0.3, abs=0.05)


def _zone_everywhere(monkeypatch, factor: float = DAMAGE_ZONE_INPLANE_FACTOR) -> None:
    """Make build_fe_mesh put the whole panel inside the damage zone."""
    real_build = ft.build_fe_mesh

    def whole_panel_zone(config, damage):
        mesh = real_build(config, damage)
        mesh.in_plane_damage_factors[:] = factor
        return mesh

    monkeypatch.setattr(ft, "build_fe_mesh", whole_panel_zone)


def test_damage_zone_keeps_fibre_tension_strength(monkeypatch):
    """A [0]_4 coupon inside the damage zone fails in tension where the
    intact one does, at Xt, and carries the same load: the zone's fibres
    are intact. Softening the whole in-plane stiffness in tension (the
    earlier model) made it fail at the intact strain with 0.15x the load."""
    lam = Laminate(MATERIAL_LIBRARY["IM7/8552"], [0, 0, 0, 0], 0.2)
    cfg = AnalysisConfig(
        material="IM7/8552",
        layup_deg=[0, 0, 0, 0],
        ply_thickness_mm=0.2,
        panel=PanelGeometry(20.0, 10.0),
        loading="tension",
        tier="fe3d",
        damage=_UNDAMAGED,
        mesh=MeshParams(elements_per_ply=1, in_plane_size_mm=2.0),
    )
    intact = ft.fe3d_tai(cfg, _UNDAMAGED, lam, math.inf)
    assert intact == pytest.approx(MATERIAL_LIBRARY["IM7/8552"].Xt, rel=0.01)
    _zone_everywhere(monkeypatch)
    in_zone = ft.fe3d_tai(cfg, _UNDAMAGED, lam, math.inf)
    assert in_zone / intact == pytest.approx(1.0, abs=0.01)


def test_damage_zone_softens_the_ply_compliance():
    """Ply-frame compliance of a zone element: S22 and S66 divided by
    DAMAGE_ZONE_INPLANE_FACTOR, in compression S11 too, the Poisson terms
    pristine."""
    from bvidfe.elements.hex8 import _T_sigma_z

    lam = Laminate(MATERIAL_LIBRARY["IM7/8552"], QI8, 0.152)
    cfg = AnalysisConfig(
        material="IM7/8552",
        layup_deg=QI8,
        ply_thickness_mm=0.152,
        panel=PanelGeometry(20.0, 10.0),
        loading="tension",
        tier="fe3d",
        damage=_UNDAMAGED,
        mesh=MeshParams(elements_per_ply=1, in_plane_size_mm=2.0),
    )
    ell = DelaminationEllipse(2, (10.0, 5.0), 8.0, 4.0, 0.0)
    mesh = build_fe_mesh(cfg, DamageState([ell], dent_depth_mm=0.2))
    S_pristine = lam.material.get_compliance_matrix()
    f = DAMAGE_ZONE_INPLANE_FACTOR
    S_tension = S_pristine.copy()
    S_tension[1, 1] /= f
    S_tension[5, 5] /= f
    S_compression = S_tension.copy()
    S_compression[0, 0] /= f
    tension = ft._build_elements(mesh, lam, tension=True)
    compression = ft._build_elements(mesh, lam)
    zone = np.flatnonzero(
        np.isclose(mesh.in_plane_damage_factors, f) & (mesh.damage_factors == 1.0)
    )
    assert {float(mesh.ply_angles_deg[e]) for e in zone} == {0.0, 45.0, -45.0, 90.0}
    for e in zone:
        T = _T_sigma_z(np.radians(mesh.ply_angles_deg[e]))
        C_t = T @ tension[e]._C_global @ T.T
        C_c = T @ compression[e]._C_global @ T.T
        for C, S_expected in ((C_t, S_tension), (C_c, S_compression)):
            np.testing.assert_allclose(
                np.linalg.inv(C), S_expected, rtol=1e-9, atol=1e-12 * S_pristine[0, 0]
            )
    # Outside the zone both loadings keep the pristine element untouched.
    outside = np.flatnonzero(mesh.in_plane_damage_factors == 1.0)
    assert outside.size
    for e in outside:
        np.testing.assert_array_equal(tension[e]._C_global, compression[e]._C_global)


# Compression on a small panel with one delamination, pinned at the zone factor
# 0.13 (the default until issue #235). The last change
# was issue #205: the zone's compliance is damaged instead of its stiffness
# terms, and the zone factor is refitted 0.15 -> 0.13 (multiplier 0.09968,
# FPF 277.4 MPa, knockdown 0.3323 before). _TAI_KNOCKDOWN_BEFORE is from
# before tension was told apart, when the zone's whole in-plane stiffness was
# softened in both loadings.
_SMALL_ELLIPSE = DelaminationEllipse(1, (10.0, 5.0), 6.0, 3.0, 0.0)
_CAI_MULTIPLIER = 0.09802887191707926
_CAI_FPF_MPA = 269.887996579425
_CAI_KNOCKDOWN = 0.3232332286361524
_TAI_KNOCKDOWN_BEFORE = 0.3157040508823482


def test_compression_result_of_a_small_panel_is_pinned():
    damage = DamageState([_SMALL_ELLIPSE], dent_depth_mm=0.3)
    cfg = _small_cfg("compression", damage, former_zone())
    lam = Laminate(MATERIAL_LIBRARY["IM7/8552"], [0, 90, 0, 90], 0.2)
    mesh, elements, _ = ft._fe3d_preflight(cfg, damage, lam)
    u_ref = ft._reference_displacement(cfg, mesh, elements, -1, 0.05)
    c = ft._critical_strain_multiplier(cfg, mesh, elements, u_ref, "larc05")
    assert c == pytest.approx(_CAI_MULTIPLIER, rel=1e-9)
    assert ft._fe3d_cai_first_ply_failure(cfg, damage, lam, math.inf) == pytest.approx(
        _CAI_FPF_MPA, rel=1e-9
    )
    assert BvidAnalysis(cfg).run().knockdown == pytest.approx(_CAI_KNOCKDOWN, rel=1e-9)


def test_tension_knockdown_of_small_panel_rises_with_intact_zone_fibres():
    """0.316 when the zone failed as if its fibres were cut; 0.968 with
    them intact, the 90 deg plies' matrix cracking governing; 0.964 with
    the closed-form fibre-damage hole (0.3 mm across here) at the impact
    site (test_fe3d_tai_fibre_damage.py); 0.961 with the out-of-plane
    factor over both plies bounding the interface (#167; two elements per
    ply here). The hole is kept at its smallest: sized by the 0.3 mm dent
    (issue #229) it is as wide as the footprint."""
    r = BvidAnalysis(_small_cfg("tension", DamageState([_SMALL_ELLIPSE], 0.3), small_hole())).run()
    assert r.knockdown > _TAI_KNOCKDOWN_BEFORE
    assert r.knockdown == pytest.approx(0.9613, abs=2e-3)


@pytest.mark.parametrize("material", sorted(MATERIAL_LIBRARY))
@pytest.mark.parametrize("tension", [False, True])
def test_damaged_stiffness_is_positive_definite(material, tension):
    """Issue #205: compression used to scale the in-plane stiffness terms and
    leave the through-thickness coupling whole in the zone plies that bound
    no delamination (f_oop = 1). Four of the six presets then had a negative
    transverse stiffness. With the through-thickness strain free, a damaged
    ply's in-plane moduli are now its factors times the pristine ones,
    whatever the out-of-plane factor."""
    S = MATERIAL_LIBRARY[material].get_compliance_matrix()
    for f_ip in (0.01, 0.13, 0.21, 0.6):
        for f_oop in (1.0, DAMAGE_OOP_FACTOR):
            f_fibre = 1.0 if tension else f_ip
            for angle in (0.0, 30.0, 90.0):
                C = ft._damaged_stiffness(S, angle, f_fibre, f_ip, f_oop)
                assert np.linalg.eigvalsh(0.5 * (C + C.T)).min() > 0.0
            S_d = np.linalg.inv(ft._damaged_stiffness(S, 0.0, f_fibre, f_ip, f_oop))
            ratios = [S[k, k] / S_d[k, k] for k in (0, 1, 5)]
            assert ratios == pytest.approx([f_fibre, f_ip, f_ip])


def test_more_delaminations_never_stiffen_the_panel():
    """Issue #205: identical ellipses at 1, 2 and 4 of a T700/2510 cross-ply's
    interfaces raised the E11 knockdown from 0.72 to 0.79 (0.74 to 0.79 on
    this mesh), and the strength from 96 to 134 MPa."""
    results = []
    for interfaces in ((3,), (2, 4), (0, 2, 4, 6)):
        damage = DamageState(
            [DelaminationEllipse(i, (50.0, 30.0), 20.0, 14.0, 0.0) for i in interfaces],
            dent_depth_mm=0.0,
        )
        cfg = AnalysisConfig(
            material="T700/2510",
            layup_deg=[0, 90, 90, 90, 90, 90, 90, 0],
            ply_thickness_mm=0.152,
            panel=PanelGeometry(100.0, 60.0),
            tier="fe3d",
            damage=damage,
            mesh=MeshParams(in_plane_size_mm=10.0),
        )
        results.append(BvidAnalysis(cfg).run())
    for attr in ("E11_knockdown", "residual_strength_MPa"):
        values = [getattr(r, attr) for r in results]
        assert values[1] <= values[0] * (1 + 1e-6) and values[2] <= values[1] * (1 + 1e-6), values


@pytest.mark.parametrize("radius_mm", [0.05, 0.58])
def test_tiny_delamination_costs_nothing_in_tension(radius_mm):
    """Issue #205: an ellipse over an element centre but too small for the
    zone's area samples softens the element out of plane only. In tension it
    then took the stiffness mask and cost 15% of the strength."""
    damage = DamageState(
        [DelaminationEllipse(3, (32.5, 22.5), radius_mm, radius_mm, 0.0)], dent_depth_mm=0.0
    )
    cfg = AnalysisConfig(
        material="IM7/8552",
        layup_deg=QI8,
        ply_thickness_mm=0.152,
        panel=PanelGeometry(60.0, 40.0),
        loading="tension",
        tier="fe3d",
        damage=damage,
        mesh=MeshParams(in_plane_size_mm=5.0),
    )
    assert BvidAnalysis(cfg).run().knockdown == pytest.approx(1.0, abs=2e-3)


@pytest.mark.parametrize("f_fibre", [1.0, DAMAGE_ZONE_INPLANE_FACTOR])
@pytest.mark.parametrize("f_oop", [1.0, DAMAGE_OOP_FACTOR])
def test_damage_zone_failure_stress_is_the_effective_stress(f_fibre, f_oop):
    """Strain equivalence: under in-plane stress a damaged ply sees the
    stress a pristine one carries at the same strain along each softened
    axis; the out-of-plane components are the actual tractions."""
    from bvidfe.elements.hex8 import Hex8Element

    corners = np.array(
        [
            [0, 0, 0],
            [2, 0, 0],
            [2, 2, 0],
            [0, 2, 0],
            [0, 0, 0.2],
            [2, 0, 0.2],
            [2, 2, 0.2],
            [0, 2, 0.2],
        ],
        dtype=float,
    )
    material = MATERIAL_LIBRARY["IM7/8552"]
    f = DAMAGE_ZONE_INPLANE_FACTOR
    pristine = Hex8Element(corners, material)
    damaged = Hex8Element(corners, material)
    S = material.get_compliance_matrix()
    damaged._C_global = ft._damaged_stiffness(S, 0.0, f_fibre, f, f_oop)
    damaged.effective_stress_divisors = np.array([f_fibre, f, 1.0, 1.0, 1.0, f])
    # Uniaxial stress along 1, then 2, then 12: the strains of the damaged ply.
    S_d = np.linalg.inv(damaged._C_global)
    for k, strength in ((0, -material.Xc), (1, material.Yt), (5, material.S12)):
        # The pristine ply reaches its strength at this strain.
        strain = strength * S[k, k]
        eps = S_d[:, k] * strain / S_d[k, k]
        grad = np.array(
            [
                [eps[0], eps[5] / 2, eps[4] / 2],
                [eps[5] / 2, eps[1], eps[3] / 2],
                [eps[4] / 2, eps[3] / 2, eps[2]],
            ]
        )
        u = (corners @ grad.T).ravel()
        expected = np.zeros(6)
        expected[k] = strength
        np.testing.assert_allclose(
            ft._failure_stress_material(damaged, u), np.tile(expected, (8, 1)), atol=1e-6
        )
    # An undamaged element sees its actual stress; a damaged one its actual
    # out-of-plane tractions.
    u = np.random.default_rng(0).normal(scale=1e-3, size=24)
    np.testing.assert_array_equal(
        ft._failure_stress_material(pristine, u), pristine.stress_at_gauss_points_material(u)
    )
    np.testing.assert_allclose(
        ft._failure_stress_material(damaged, u)[:, 2:5],
        damaged.stress_at_gauss_points_material(u)[:, 2:5],
        rtol=1e-12,
    )


def test_first_ply_failure_stress_of_intact_panel_matches_clt_modulus():
    """For an undamaged panel the reaction-force stress stays close to the
    failure strain times the CLT modulus it replaces."""
    lam = Laminate(MATERIAL_LIBRARY["IM7/8552"], [0, 90, 0, 90], 0.2)
    cfg = _small_cfg("tension")
    mesh, elements, _ = ft._fe3d_preflight(cfg, _UNDAMAGED, lam)
    strain = ft._solve_failure_strain_analytic(cfg, mesh, elements, +1, "tsai_wu")
    Ex = lam.effective_engineering_constants()[0]
    assert ft.fe3d_tai(cfg, _UNDAMAGED, lam, math.inf) == pytest.approx(strain * Ex, rel=0.1)


def test_fe3d_tension_knockdown_responds_to_impact_damage():
    """Was 1.000: first-ply failure sat at a panel corner in both runs.
    With the zone's fibres cut in tension too it was 0.286 on this mesh;
    with them intact the matrix-cracked zone cost about 9% (0.909); the
    closed-form fibre-damage hole at the impact site brought it to 0.714
    while that hole was 5% of the footprint width (closed form 0.771), and
    to 0.234 when it grew with the impact (closed form 0.258, issue #229;
    see test_fe3d_tai_fibre_damage.py). 0.240 with the smaller damage area
    at 15 J of issue #232 (closed form 0.264)."""
    r = BvidAnalysis(impact_cfg("tension", 15.0)).run()
    assert r.knockdown == pytest.approx(0.2402, abs=2e-3), r.notes


def test_fe3d_tension_knockdown_falls_with_impact_energy():
    kd = [BvidAnalysis(impact_cfg("tension", E)).run().knockdown for E in (5.0, 15.0)]
    assert kd[1] < kd[0] < 1.0, kd


def test_fe3d_tension_knockdown_does_not_rise_as_the_damage_zone_spans_the_panel():
    """With full strengths in the damage zone, a zone spanning most of the
    panel lost its stress concentration and the panel looked stronger:
    cross-ply tension 0.49 at 5 J -> 0.64 at 15 J on this mesh."""
    cross_ply = [0, 90, 0, 90, 90, 0, 90, 0]
    kd = []
    for energy_J in (5.0, 15.0):
        cfg = AnalysisConfig(
            material="IM7/8552",
            layup_deg=cross_ply,
            ply_thickness_mm=0.152,
            panel=PanelGeometry(150.0, 100.0),
            loading="tension",
            tier="fe3d",
            impact=ImpactEvent(energy_J, ImpactorGeometry(), mass_kg=5.5),
            mesh=MeshParams(elements_per_ply=1, in_plane_size_mm=10.0),
        )
        kd.append(BvidAnalysis(cfg).run().knockdown)
    assert kd[1] <= kd[0] < 1.0, kd
