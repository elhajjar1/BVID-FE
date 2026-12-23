"""The post-buckled delamination film of the semi_analytical tier, for the
blister animation (private, not part of the API).

In compression the semi_analytical tier lets a delamination grow when the
thinner sublaminate over it, buckled into a blister, releases its
toughness ``G_c``: a thin film clamped along the elliptical front on a
rigid substrate, post-buckled by a nonlinear Rayleigh-Ritz solution
(:class:`~bvidfe.analysis.semi_analytical._PostbuckledFilm`; Chai &
Babcock 1985). :func:`blister_film` returns that film for one delaminated
interface (by default the weakest, the one ``run()`` reports), so that an
animation can draw it at any load:

- :meth:`BlisterFilm.state` gives the film's Ritz state at a laminate
  stress: the film force, the energy release rates ``G_a`` and ``G_b`` of
  growth of either semi-axis and the largest one ``G`` of any elliptical
  growth, and the Ritz coefficients;
- :meth:`BlisterFilm.deflection` evaluates a state's deflection (mm) at
  points of the ellipse.

The growth stress, buckling stress and growth axis equal
:func:`~bvidfe.analysis.semi_analytical.sublaminate_growth_stress` for
that interface; the residual strength, pristine strength and knockdown
equal ``BvidAnalysis(cfg).run()``'s with ``tier="semi_analytical"``. The
film is built by the same ``_growth_film`` that solves the growth stress,
and its states are followed from buckling onset along the same branch.

**Not called by ``run()``**, and no result changes: the film code gained
only a deflection evaluator and the record of its basis.

**Cost.** One growth solve (0.05 to 0.3 s on a 16-ply QI panel at 10 to
30 J) plus about 5 to 10 ms per state.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Literal, Optional

import numpy as np

from bvidfe._types import LoadingMode
from bvidfe.analysis.bvid import (
    BvidAnalysis,
    _pristine_strength,
    _resolve_material,
    _warn_damage_outside_panel,
)
from bvidfe.analysis.config import AnalysisConfig
from bvidfe.analysis.semi_analytical import (
    _MAX_POSTBUCKLING_RATIO,
    FirstGrowth,
    SublaminateGrowth,
    _ContinuationError,
    _growth_film,
    _growth_terms,
    _PostbuckledFilm,
    _sublaminate_film,
    first_growth_stress,
    mixed_mode_toughness,
    sublaminate_growth_stress,
    weakest_sublaminate_growth,
)
from bvidfe.core.laminate import Laminate
from bvidfe.damage.state import DamageState, DelaminationEllipse

Governing = Literal["delamination_growth", "soutis", "fibre_damage_hole"]

__all__ = ["BlisterFilm", "BlisterState", "blister_film"]


def _frozen(a: np.ndarray) -> np.ndarray:
    a = np.array(a, dtype=float)
    a.setflags(write=False)
    return a


@dataclass(frozen=True, eq=False)
class BlisterState:
    """The film at one laminate stress.

    ``sigma_MPa`` is ``|sigma_x|`` along the load ray (MPa); ``N_per_mm``
    the film force along the film's stress axis (``sigma * k * h``, N/mm);
    ``G_a`` and ``G_b`` the energy release rates (N/mm) of growth of the
    semi-axis ``a`` (along the ellipse's major axis) and ``b``, and ``G``
    the largest over the directions the front can grow in, the one that
    reaches ``G_c`` at growth (at or above both, #208), all zero up to
    buckling; ``coefficients`` the Ritz state (zero up to buckling)."""

    sigma_MPa: float
    N_per_mm: float
    G_a: float
    G_b: float
    G: float
    coefficients: np.ndarray

    @property
    def buckled(self) -> bool:
        return bool(np.any(self.coefficients != 0.0))


@dataclass(frozen=True, eq=False)
class BlisterFilm:
    """The buckling film of one delaminated interface (see the module
    docstring).

    Attributes
    ----------
    config, damage
        The configuration and its damage state.
    ellipse
        The largest delamination at the interface, the one the model takes.
    a_mm, b_mm
        Its semi-axes as the model uses them: ``a`` along
        ``ellipse.orientation_deg``, after the aspect-ratio clip
        (``clipped``).
    film_plies
        Indices of the film's plies (the thinner sublaminate), and
        ``side`` the laminate face it is on: ``"impact"`` (ply 0) or
        ``"back"``.
    h_mm, k
        The film thickness, and its compressive stress along
        ``growth.film_stress_axis`` per MPa of laminate stress.
    G_c
        The mixed-mode toughness (N/mm) the growth is checked against.
    growth
        :func:`sublaminate_growth_stress` of the interface: the whole front
        grows.
    first_growth
        :func:`first_growth_stress` of the interface: the first point of
        the front grows (#230).
    weakest
        Whether the interface is the one ``run()`` reports (the lowest
        growth stress).
    residual_strength_MPa, pristine_strength_MPa, knockdown, governing
        ``run()``'s with ``tier="semi_analytical"``, and the bound that
        sets the residual strength: ``"delamination_growth"`` (of the
        weakest interface), ``"soutis"`` (compression) or
        ``"fibre_damage_hole"`` (tension).
    """

    config: AnalysisConfig
    damage: DamageState
    ellipse: DelaminationEllipse
    a_mm: float
    b_mm: float
    clipped: bool
    film_plies: tuple[int, ...]
    side: Literal["impact", "back"]
    h_mm: float
    k: float
    G_c: float
    growth: SublaminateGrowth
    first_growth: FirstGrowth
    weakest: bool
    residual_strength_MPa: float
    pristine_strength_MPa: float
    knockdown: float
    governing: Governing
    _film: _PostbuckledFilm = field(repr=False)

    @property
    def interface_index(self) -> int:
        return self.ellipse.interface_index

    @property
    def sigma_cr_MPa(self) -> float:
        """The laminate stress at which the film buckles (MPa)."""
        return self.growth.film_buckling_stress_MPa / self.k

    @property
    def sigma_g_MPa(self) -> float:
        """The laminate stress at which the delamination grows (MPa)."""
        return self.growth.growth_stress_MPa

    @property
    def sigma_first_MPa(self) -> float:
        """The laminate stress at which its front starts to grow (MPa)."""
        return self.first_growth.stress_MPa

    @property
    def sigma_max_MPa(self) -> float:
        """The highest laminate stress with a solved state: the growth
        stress, or the end of the continuation (``_MAX_POSTBUCKLING_RATIO``
        times the buckling stress) when growth is beyond it."""
        return min(self.sigma_g_MPa, _MAX_POSTBUCKLING_RATIO * self.sigma_cr_MPa)

    def state(self, sigma_MPa: float) -> BlisterState:
        """The film at the laminate stress ``sigma_MPa`` (0 to
        :attr:`sigma_max_MPa`). States are followed from buckling onset, so
        call them by increasing stress for the cheapest path. Raises
        ``ValueError`` outside that range, and ``RuntimeError`` if the
        continuation loses the film. Where the branch ends the film snaps to
        another shape, and the states change at that stress."""
        s = float(sigma_MPa)
        if not (0.0 <= s <= self.sigma_max_MPa * (1.0 + 1e-12)):
            raise ValueError(
                f"sigma_MPa must be within 0 to {self.sigma_max_MPa:.6g} MPa (got {s!r})"
            )
        N = s * self.k * self.h_mm
        film = self._film
        # At the buckling stress itself (to round-off) the film is flat.
        if not N > film.N_cr * (1.0 + 1e-9):
            return BlisterState(s, N, 0.0, 0.0, 0.0, _frozen(np.zeros_like(film._mode)))
        try:
            c = film._state(N)
            G_a, G_b = film.release_rates(N)
            G, _ = film.largest_release_rate(N)
        except _ContinuationError as exc:
            raise RuntimeError(str(exc)) from exc
        return BlisterState(s, N, float(G_a), float(G_b), float(G), _frozen(c))

    def deflection(self, state: BlisterState, xi: np.ndarray, eta: np.ndarray) -> np.ndarray:
        """The deflection (mm) of ``state`` at ``(xi, eta) = (x'/a, y'/b)``,
        the ellipse's frame (x' along ``a``, at ``ellipse.orientation_deg``
        from the panel's x) scaled by the semi-axes; zero outside. Its sign
        is the Ritz solution's (the film can buckle either way)."""
        return self._film.deflection(state.coefficients, xi, eta)


def _largest_per_interface(damage: DamageState) -> dict[int, DelaminationEllipse]:
    """The largest ellipse at each delaminated interface, as
    :func:`weakest_sublaminate_growth` takes them."""
    largest: dict[int, DelaminationEllipse] = {}
    for e in damage.delaminations:
        current = largest.get(e.interface_index)
        if current is None or e.area_mm2 > current.area_mm2:
            largest[e.interface_index] = e
    return largest


def blister_film(cfg: AnalysisConfig, interface_index: Optional[int] = None) -> BlisterFilm:
    """The post-buckled film of ``cfg``'s weakest delamination, or of
    ``interface_index`` (see the module docstring). ``cfg.tier`` is not
    read: the film is semi_analytical's.

    Raises ``ValueError`` when there is no delamination (below the damage
    onset), when ``interface_index`` is not delaminated, and when the
    film does not buckle under the load (its growth stress is infinite,
    e.g. a film in tension).
    """
    material = _resolve_material(cfg.material)
    lam = Laminate(
        material=material, layup_deg=cfg.layup_deg, ply_thickness_mm=cfg.ply_thickness_mm
    )
    damage = BvidAnalysis(cfg)._resolve_damage(lam)
    _warn_damage_outside_panel(damage, cfg.panel.Lx_mm, cfg.panel.Ly_mm)
    largest = _largest_per_interface(damage)
    if not largest:
        raise ValueError(
            "the damage state has no delamination, so there is no film to buckle (an "
            "impact at or below the damage onset, a one-ply layup or a C-scan without one)"
        )
    loading: LoadingMode = cfg.loading
    beta = cfg.transverse_stress_ratio
    boundary = cfg.panel.boundary
    weakest = weakest_sublaminate_growth(
        lam, damage, boundary=boundary, loading=loading, transverse_stress_ratio=beta
    )
    assert weakest is not None
    if interface_index is None:
        if not math.isfinite(weakest.growth_stress_MPa):
            raise ValueError(
                f"no delamination grows under this load ({loading}, σy/σx = {beta:g}): "
                "no film is compressed enough to buckle"
            )
        interface_index = weakest.interface_index
    if interface_index not in largest:
        raise ValueError(
            f"interface {interface_index} has no delamination; delaminated "
            f"interfaces: {', '.join(str(i) for i in sorted(largest))}"
        )
    ellipse = largest[interface_index]
    growth = sublaminate_growth_stress(
        lam, ellipse, boundary, loading=loading, transverse_stress_ratio=beta
    )
    if not math.isfinite(growth.growth_stress_MPa):
        why = (
            "the film is not compressed along either axis"
            if not math.isfinite(growth.buckling_load_N_per_mm)
            else "its growth stress is infinite"
        )
        raise ValueError(
            f"the delamination at interface {interface_index} does not grow under this "
            f"load ({loading}, σy/σx = {beta:g}): {why}"
        )
    terms = _growth_terms(lam, ellipse, boundary, loading, beta)
    film = _growth_film(lam, ellipse, terms)
    # The growth solve itself: it follows the branch from onset to growth,
    # so the states drawn later continue on that branch.
    film.growth_load(mixed_mode_toughness(material))
    film_terms = _sublaminate_film(lam, ellipse)
    assert film_terms is not None
    _, _, a, b, _ = film_terms

    sigma_0 = _pristine_strength(lam, loading, beta)
    semi = BvidAnalysis(cfg)._semi_analytical(lam, damage, sigma_0, beta)
    residual = float(semi.residual_strength_MPa)
    if residual >= weakest.growth_stress_MPa:
        governing: Governing = "delamination_growth"
    else:
        governing = "soutis" if loading == "compression" else "fibre_damage_hole"

    # The film is the thinner sublaminate, as _thinner_sublaminate picks it.
    t = lam.ply_thicknesses_mm
    on_top = sum(t[: interface_index + 1]) <= sum(t[interface_index + 1 :])
    n = len(t)
    plies = tuple(range(interface_index + 1)) if on_top else tuple(range(interface_index + 1, n))
    return BlisterFilm(
        config=cfg,
        damage=damage,
        ellipse=ellipse,
        a_mm=float(a),
        b_mm=float(b),
        clipped=(a, b) != (float(ellipse.major_mm), float(ellipse.minor_mm)),
        film_plies=plies,
        side="impact" if on_top else "back",
        h_mm=float(terms.h),
        k=float(terms.k),
        G_c=float(mixed_mode_toughness(material)),
        growth=growth,
        first_growth=first_growth_stress(
            lam, ellipse, loading=loading, transverse_stress_ratio=beta
        ),
        weakest=interface_index == weakest.interface_index,
        residual_strength_MPa=residual,
        pristine_strength_MPa=float(sigma_0),
        knockdown=residual / sigma_0 if sigma_0 > 0 else 0.0,
        governing=governing,
        _film=film,
    )
