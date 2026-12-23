"""The fibre-break core (``DamageState.fiber_break_radius_mm``) in fe3d
(issue #206).

The core's in-plane factor (0.30) replaced the damage zone's (0.13), so
breaking the fibres inside the zone stiffened it: an 8 mm core in 15 mm
delaminations raised the 8-ply QI CAI knockdown from 0.298 to 0.384. The
two factors now multiply. A core without delaminations was ignored, in
tension with a residual equal to the pristine strength against 0.452 from
the closed form; it now sits at the panel centre."""

from __future__ import annotations

import math
import warnings

import numpy as np
import pytest

from bvidfe import AnalysisConfig, BvidAnalysis, DamageState, MeshParams, PanelGeometry
from bvidfe.analysis import fe_tier as ft
from bvidfe.analysis.fe_mesh import (
    DAMAGE_FIBER_BREAK_INPLANE_FACTOR,
    DAMAGE_OOP_FACTOR,
    DAMAGE_ZONE_INPLANE_FACTOR,
    FiberBreakCoreUnmeshedWarning,
    build_fe_mesh,
    fibre_damage_hole_elements,
)
from bvidfe.core.laminate import Laminate
from bvidfe.core.material import MATERIAL_LIBRARY
from bvidfe.damage.state import DelaminationEllipse
from bvidfe.failure.soutis_openhole import fibre_damage_tai, lekhnitskii_kt_infinity

from ._fe3d_fixtures import QI8

_IM7 = MATERIAL_LIBRARY["IM7/8552"]
_LAM = Laminate(_IM7, QI8, 0.152)


def _cfg(damage: DamageState, loading: str, tier: str = "fe3d", beta: float = 0.0):
    """8-ply QI IM7/8552, 100 x 60 mm, 5 mm mesh."""
    return AnalysisConfig(
        material="IM7/8552",
        layup_deg=QI8,
        ply_thickness_mm=0.152,
        panel=PanelGeometry(100.0, 60.0),
        loading=loading,
        tier=tier,
        damage=damage,
        mesh=MeshParams(elements_per_ply=1, in_plane_size_mm=5.0) if tier == "fe3d" else None,
        transverse_stress_ratio=beta,
    )


def _zone(core_mm: float, radius_mm: float = 15.0) -> DamageState:
    """A circular delamination at every interface, with a core."""
    ells = [DelaminationEllipse(i, (50.0, 30.0), radius_mm, radius_mm, 0.0) for i in range(7)]
    return DamageState(ells, dent_depth_mm=0.4, fiber_break_radius_mm=core_mm)


def _strength_and_modulus(damage: DamageState, loading: str) -> tuple[float, float]:
    cfg = _cfg(damage, loading)
    if loading == "tension":
        return ft.fe3d_tai_and_modulus(cfg, damage, _LAM, math.inf)
    return ft._fe3d_cai_first_ply_failure_and_modulus(cfg, damage, _LAM, math.inf)


@pytest.mark.parametrize("loading", ["compression", "tension"])
def test_a_core_never_raises_the_strength_or_the_modulus(loading):
    """On the old code the compression strength rose at 8 and 16 mm (0.298
    -> 0.384 and 0.461 of the pristine) and the modulus at every size, in
    tension too."""
    strength, modulus = _strength_and_modulus(_zone(0.0), loading)
    softer = modulus
    # 4 mm: the four columns around the centre; 16 mm: beyond the zone.
    for core_mm in (4.0, 8.0, 16.0):
        s, E = _strength_and_modulus(_zone(core_mm), loading)
        assert s < strength, (core_mm, s, strength)
        assert E < softer, (core_mm, E, softer)
        softer = E


def test_core_factor_multiplies_the_zone_factor():
    """0.30 of the zone's factor inside the zone, 0.30 of 1 outside it."""
    damage = _zone(16.0, radius_mm=8.0)
    mesh = build_fe_mesh(_cfg(damage, "compression"), damage)
    zone = build_fe_mesh(_cfg(_zone(0.0, 8.0), "compression"), _zone(0.0, 8.0))
    xy = mesh.node_coords[mesh.element_connectivity].mean(axis=1)[:, :2]
    core = np.hypot(xy[:, 0] - 50.0, xy[:, 1] - 30.0) <= 16.0
    expected = zone.in_plane_damage_factors * np.where(core, DAMAGE_FIBER_BREAK_INPLANE_FACTOR, 1.0)
    np.testing.assert_array_equal(mesh.in_plane_damage_factors, expected)
    assert mesh.in_plane_damage_factors.min() == pytest.approx(0.30 * DAMAGE_ZONE_INPLANE_FACTOR)
    assert np.any(core & (zone.in_plane_damage_factors == 1.0))
    assert np.all(mesh.damage_factors[core] == DAMAGE_OOP_FACTOR)


def test_mesh_without_a_core_is_the_zone_alone_bit_for_bit():
    """The calibration coupons have no core: their factors must be exactly
    the zone's (its area fraction on the 6 x 6 sample grid) and the
    delaminated plies', whatever the core does."""
    ell = DelaminationEllipse(2, (50.0, 30.0), 13.0, 7.0, 30.0)
    damage = DamageState([ell], dent_depth_mm=0.4)
    mesh = build_fe_mesh(_cfg(damage, "compression"), damage)

    def inside(x, y):
        c, s = math.cos(math.radians(-30.0)), math.sin(math.radians(-30.0))
        dx, dy = x - 50.0, y - 30.0
        return ((c * dx - s * dy) / 13.0) ** 2 + ((s * dx + c * dy) / 7.0) ** 2 <= 1.0

    corners = mesh.node_coords[mesh.element_connectivity]
    lo, hi = corners[:, 0, :2], corners[:, 2, :2]
    t = (np.arange(6) + 0.5) / 6
    hits = sum(inside(*(lo + (hi - lo) * [a, b]).T).astype(float) for a in t for b in t)
    np.testing.assert_array_equal(
        mesh.in_plane_damage_factors, 1.0 - hits / 36 * (1.0 - DAMAGE_ZONE_INPLANE_FACTOR)
    )
    centre = inside(*(0.5 * (lo + hi)).T)
    plies = np.isin(mesh.ply_indices, (2, 3))
    np.testing.assert_array_equal(
        mesh.damage_factors, np.where(centre & plies, DAMAGE_OOP_FACTOR, 1.0)
    )
    assert np.all(mesh.fiber_tension_factors == 1.0)
    # No core and no delaminations: nothing is softened. A dent alone has a
    # hole, sized by it (issue #229); nothing at all has none.
    bare = DamageState([], dent_depth_mm=0.4)
    mesh = build_fe_mesh(_cfg(bare, "tension"), bare)
    assert np.all(mesh.in_plane_damage_factors == 1.0) and np.all(mesh.damage_factors == 1.0)
    R, kd = ft.tai_fibre_damage_hole(_cfg(bare, "tension"), bare, _LAM)
    assert R == pytest.approx(0.5 * 19.0 * 0.4**0.87) and 0.0 < kd < 1.0
    nothing = DamageState([])
    assert ft.tai_fibre_damage_hole(_cfg(nothing, "tension"), nothing, _LAM) is None


@pytest.mark.parametrize("beta", [0.0, -0.3])
def test_core_without_delaminations_is_the_closed_form_hole_at_the_panel_centre(beta):
    """fe3d TAI reported the pristine strength for it, without a warning."""
    core = DamageState([], dent_depth_mm=0.4, fiber_break_radius_mm=6.0)
    cfg = _cfg(core, "tension", beta=beta)
    R, kd = ft.tai_fibre_damage_hole(cfg, core, _LAM)
    assert R == 6.0
    assert kd == fibre_damage_tai(
        _IM7,
        core,
        1.0,
        lekhnitskii_kt_infinity(_LAM),
        60.0,
        transverse_stress_ratio=beta,
        laminate=_LAM,
    )
    # Under the disk of radius 6 mm about (50, 30), a node of the mesh.
    mesh = build_fe_mesh(cfg, core)
    at_centre = DelaminationEllipse(3, (50.0, 30.0), 8.0, 8.0, 0.0)
    np.testing.assert_array_equal(
        fibre_damage_hole_elements(mesh, core, R),
        fibre_damage_hole_elements(mesh, DamageState([at_centre], 0.4, 6.0), R),
    )
    fe3d = BvidAnalysis(cfg).run()
    closed = BvidAnalysis(_cfg(core, "tension", "empirical", beta)).run()
    # The matrix-crushed core around the notch costs fe3d a little more.
    assert 0.9 * closed.knockdown < fe3d.knockdown <= closed.knockdown < 0.6


def test_core_without_delaminations_softens_compression_less_than_with_one():
    """The meshed core sits at the panel centre in compression as well, and
    a delamination around it lowers the strength further."""
    alone = DamageState([], dent_depth_mm=0.4, fiber_break_radius_mm=6.0)
    intact, core, both = (
        _strength_and_modulus(d, "compression")
        for d in (DamageState(), alone, _zone(6.0, radius_mm=8.0))
    )
    assert both[0] < core[0] < 0.7 * intact[0]
    assert both[1] < core[1] < intact[1]


def test_unmeshed_core_without_delaminations_warns_and_keeps_its_hole():
    core = DamageState([], dent_depth_mm=0.4, fiber_break_radius_mm=2.0)
    with pytest.warns(FiberBreakCoreUnmeshedWarning, match="2.00 mm holds no element centre"):
        s, E = _strength_and_modulus(core, "tension")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        s0, E0 = _strength_and_modulus(DamageState(), "tension")
    _, kd = ft.tai_fibre_damage_hole(_cfg(core, "tension"), core, _LAM)
    # Only the notch acts, on a uniform field: Tsai-Wu in the first ply to
    # fail is not linear in the stress, so within a few percent of kd.
    assert s / s0 == pytest.approx(kd, rel=0.05)
    assert E == E0
