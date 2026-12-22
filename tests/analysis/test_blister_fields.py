"""The post-buckled film of the blister animation
(:mod:`bvidfe.analysis.blister_fields`): its growth and strengths equal
semi_analytical's (``sublaminate_growth_stress``, ``run()``), its deflection
evaluator agrees with the Ritz basis it comes from, and its states are
flat up to buckling and release ``G_c`` at the growth stress."""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest

from bvidfe import MATERIAL_LIBRARY, AnalysisConfig, BvidAnalysis, ImpactEvent, PanelGeometry
from bvidfe.analysis import semi_analytical as sa
from bvidfe.analysis.blister_fields import blister_film
from bvidfe.core.laminate import Laminate
from bvidfe.damage.state import DelaminationEllipse

LAYUP_8 = [0, 45, -45, 90, 90, -45, 45, 0]


def _cfg(**kw) -> AnalysisConfig:
    base = dict(
        material="IM7/8552",
        layup_deg=LAYUP_8,
        ply_thickness_mm=0.152,
        panel=PanelGeometry(150.0, 100.0),
        impact=ImpactEvent(energy_J=10.0),
    )
    base.update(kw)
    return AnalysisConfig(**base)


@pytest.fixture(scope="module")
def film():
    return blister_film(_cfg())


def test_strengths_and_interface_are_run_s(film):
    r = BvidAnalysis(replace(film.config, tier="semi_analytical")).run()
    assert film.residual_strength_MPa == r.residual_strength_MPa
    assert film.pristine_strength_MPa == r.pristine_strength_MPa
    assert film.knockdown == r.knockdown
    assert film.weakest and film.interface_index == r.critical_sublaminate
    # Growth is above the Soutis bound here, which sets the residual strength.
    assert film.governing == "soutis"
    assert film.residual_strength_MPa < film.sigma_g_MPa


def test_growth_is_sublaminate_growth_stress(film):
    lam = Laminate(MATERIAL_LIBRARY["IM7/8552"], LAYUP_8, 0.152)
    g = sa.sublaminate_growth_stress(lam, film.ellipse, film.config.panel.boundary)
    assert film.growth == g
    assert film.sigma_g_MPa == g.growth_stress_MPa
    assert film.sigma_cr_MPa == pytest.approx(g.film_buckling_stress_MPa / film.k, rel=1e-12)
    assert film.G_c == sa.mixed_mode_toughness(lam.material)
    # The film is the thinner sublaminate, on the side it is on.
    assert film.h_mm == pytest.approx(0.152 * len(film.film_plies))
    assert film.side == ("impact" if 0 in film.film_plies else "back")


def test_states_are_flat_to_buckling_then_release_G_c_at_growth(film):
    s = np.linspace(0.0, film.sigma_cr_MPa, 5)
    for st in (film.state(v) for v in s):
        assert not st.buckled and st.G_a == st.G_b == st.G == 0.0
    sigmas = np.linspace(film.sigma_cr_MPa, film.sigma_g_MPa, 12)[1:]
    states = [film.state(v) for v in sigmas]
    G = np.array([st.G for st in states])
    assert all(st.G >= max(st.G_a, st.G_b) for st in states)
    assert all(st.buckled for st in states)
    assert np.all(np.diff(G) > 0)
    assert G[-1] == pytest.approx(film.G_c, rel=1e-6)
    axis = film.growth.growth_axis
    end = states[-1]
    assert (end.G_a >= end.G_b) == (axis == "major")
    # The film force is the laminate stress times k h.
    assert end.N_per_mm == pytest.approx(film.sigma_g_MPa * film.k * film.h_mm, rel=1e-12)
    with pytest.raises(ValueError, match="sigma_MPa must be within"):
        film.state(1.01 * film.sigma_max_MPa)
    with pytest.raises(ValueError, match="sigma_MPa must be within"):
        film.state(-1.0)


def test_deflection_matches_the_ritz_slopes(film):
    """The deflection's slopes at the quadrature points are the basis
    tables' (``_f["x"]``, ``_f["y"]``) times the state's coefficients."""
    f = film._film
    st = film.state(0.5 * (film.sigma_cr_MPa + film.sigma_g_MPa))
    xi, eta = f._basis.xi, f._basis.eta
    d = 1e-6
    wx = (film.deflection(st, xi + d, eta) - film.deflection(st, xi - d, eta)) / (2 * d) / f.a
    wy = (film.deflection(st, xi, eta + d) - film.deflection(st, xi, eta - d)) / (2 * d) / f.b
    ex, ey = st.coefficients @ f._f["x"], st.coefficients @ f._f["y"]
    assert np.max(np.abs(wx - ex)) <= 1e-7 * np.max(np.abs(ex))
    assert np.max(np.abs(wy - ey)) <= 1e-7 * np.max(np.abs(ey))
    # Zero on and outside the front, broadcasting, and zero when flat.
    th = np.linspace(0, 2 * np.pi, 7)
    peak = float(np.max(np.abs(film.deflection(st, xi, eta))))
    assert np.all(np.abs(film.deflection(st, np.cos(th), np.sin(th))) <= 1e-12 * peak)
    assert np.all(film.deflection(st, 1.5, 0.0) == 0.0)
    assert film.deflection(st, np.zeros((2, 3)), 0.1).shape == (2, 3)
    assert np.all(film.deflection(film.state(0.0), xi, eta) == 0.0)


@pytest.mark.parametrize(
    "R, load",
    [(10.0, (1.0, 1.0, 0.0)), (6.0, (1.0, 0.0, 0.0))],
)
def test_deflection_of_a_circle_is_its_mode_shape(R, load):
    """Just past buckling the film is its buckling mode: an isotropic
    circle under equibiaxial compression deflects axisymmetrically, and
    the deflection's peak is on the centre."""
    mat = MATERIAL_LIBRARY["IM7/8552"]
    lam = Laminate(mat, [0, 90, 90, 0] * 2, 0.152)
    e = DelaminationEllipse(
        interface_index=1, centroid_mm=(75.0, 50.0), major_mm=R, minor_mm=R, orientation_deg=0.0
    )
    D, A, a, b, _ = sa._sublaminate_film(lam, e)
    f = sa._PostbuckledFilm(D, A, a, b, *load)
    c = f._state(1.05 * f.N_cr)
    th = np.linspace(0, 2 * np.pi, 9)[:-1]
    ring = f.deflection(c, 0.5 * np.cos(th), 0.5 * np.sin(th))
    centre = abs(float(f.deflection(c, 0.0, 0.0)))
    assert centre > 0 and np.all(np.abs(ring) < centre)
    if load[1] == 1.0:
        # [0/90]: D11 = D22, so the equibiaxial mode is near axisymmetric.
        assert np.ptp(ring) <= 0.05 * np.max(np.abs(ring))


def test_another_interface_and_the_errors(film):
    other = sorted({d.interface_index for d in film.damage.delaminations} - {film.interface_index})
    f2 = blister_film(film.config, other[0])
    assert f2.interface_index == other[0] and not f2.weakest
    assert f2.sigma_g_MPa >= film.sigma_g_MPa
    assert f2.residual_strength_MPa == film.residual_strength_MPa
    with pytest.raises(ValueError, match="interface 99 has no delamination"):
        blister_film(film.config, 99)
    with pytest.raises(ValueError, match="no delamination, .*below the damage onset"):
        blister_film(_cfg(impact=ImpactEvent(energy_J=0.3)))
    with pytest.raises(ValueError, match="no delamination grows under this load"):
        blister_film(_cfg(loading="tension"))


def test_biaxial_film_is_run_s():
    cfg = _cfg(transverse_stress_ratio=0.5)
    f = blister_film(cfg)
    r = BvidAnalysis(replace(cfg, tier="semi_analytical")).run()
    assert f.residual_strength_MPa == r.residual_strength_MPa
    assert f.interface_index == r.critical_sublaminate
    st = f.state(f.sigma_g_MPa)
    assert st.G == pytest.approx(f.G_c, rel=1e-6)
