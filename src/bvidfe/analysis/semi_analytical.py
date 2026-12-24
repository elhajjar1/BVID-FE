"""Semi-analytical tier: sublaminate buckling and delamination growth.

The delaminated sublaminate is a plate **clamped** along the delamination
front, which is the actual ellipse (semi-axes ``major_mm`` x ``minor_mm``
rotated by ``orientation_deg``, #165): the front is held by the substrate,
so its edges are near-clamped (Chai & Babcock 1985; Shivakumar & Whitcomb
1985), which is also the edge condition the thin-film energy release rate
of :func:`sublaminate_growth_stress` assumes. It takes the laminate's
strain, and its buckling load under the film stress that follows (along x,
along y and in shear, :func:`_film_compression_per_unit_load`, #209) comes
from a Rayleigh-Ritz solution
(:func:`_clamped_ellipse_load_factor`; trial functions
``(1 - (x'/a)^2 - (y'/b)^2)^2 P_i(x'/a) P_j(y'/b)`` in the ellipse's own
frame, Legendre ``P_i``) with the full anisotropic bending stiffness,
D16 and D26 included, reduced for the sublaminate's bending-extension
coupling: ``D* = D - B A^-1 B`` (a sublaminate cut from a symmetric
laminate is in general unsymmetric, B != 0). The panel's edge condition
does not enter: the sublaminate's edges are the delamination front, not
the panel edges (#132; it used to be a simply supported enclosing
rectangle times a panel-boundary factor).

The whole-panel buckling load (:func:`panel_buckling_load`) is a
Rayleigh-Ritz solution for the simply supported rectangle with D16 and D26
(trial functions ``x (a - x) y (b - y) P_i P_j``, exact on the Navier value
when D16 = D26 = 0) and the laminate's own ``D*`` (``D`` for a symmetric
laminate, #210), times the panel boundary factor for clamped and free
panels.

Sublaminate selection: at interface ``i`` the laminate splits into plies
``0..i`` and ``i+1..n-1``; the thinner stack (by thickness, not ply count)
is the buckling sublaminate because it buckles first.

Buckling of the sublaminate does not fail the laminate; the compressive
strength is the far-field stress at which the buckled sublaminate grows its
delamination (:func:`sublaminate_growth_stress`: the energy release rate of
the post-buckled elliptical film, a 2D blister, from a nonlinear
Rayleigh-Ritz solution, :class:`_PostbuckledFilm`), minimised over the
delaminated interfaces (:func:`weakest_sublaminate_growth`).
:func:`semi_analytical_cai` takes the lower of that and the Soutis bound
of the empirical tier. In tension (:func:`semi_analytical_tai`) the tier
is the empirical fibre-damage open-hole model unchanged.

Biaxial loading (``transverse_stress_ratio = beta != 0``, issue #115;
experimental and not validated): the laminate is loaded along the ray
``(sigma_x, sigma_y) = lambda (s, s beta)``. The film stress ``A_sub a* (s,
s beta, 0) / h`` enters the clamped-ellipse onset Ritz and the post-buckled
film as at the uniaxial load, and the applied biaxial load the whole-panel
Ritz. At a fixed axial film stress lateral compression lowers the growth
load and lateral tension raises it (a lateral laminate tension also raises
the film's axial stress, by Poisson's effect); a film in tension along both
axes is taken not to buckle. Under ``loading="tension"`` a laterally
compressed film (``beta < 0``) can buckle and grow, and
:func:`semi_analytical_tai` takes the lower of the hole model and that
growth stress. The film model is the same at every ``beta``; at ``beta ==
0`` the strength functions run their uniaxial code unchanged.
"""

from __future__ import annotations

import functools
import math
from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass
from typing import Callable, Iterator, Optional, Sequence, Union

import numpy as np
import scipy.linalg
from numpy.polynomial import legendre

from bvidfe._diagnostics import warn
from bvidfe._types import _LOADING_MODES, BoundaryKind, LoadingMode
from bvidfe._validation import require_choice, require_finite
from bvidfe.core.laminate import Laminate
from bvidfe.core.material import OrthotropicMaterial
from bvidfe.damage.state import DamageState, DelaminationEllipse
from bvidfe.failure.soutis_openhole import (
    SOUTIS_REFERENCE_AREA_MM2,
    fibre_damage_tai,
    lekhnitskii_kt_infinity,
    soutis_cai,
    soutis_damage_area_mm2,
)


@dataclass(frozen=True)
class SemiAnalyticalResult:
    """Structured result of :func:`semi_analytical_cai`.

    Attributes
    ----------
    residual_strength_MPa : float
        Compression-after-impact residual strength in MPa. The minimum of
        the Soutis empirical knockdown and the delamination growth stress
        when damage is present; equal to the pristine strength when the
        damage state is empty.
    critical_interface_index : int | None
        Interface whose delamination grows at the lowest far-field stress
        (:func:`weakest_sublaminate_growth`). ``None`` when the damage
        state contains no delaminations.
    critical_buckling_load_N : float | None
        Sublaminate buckling force per unit width (N/mm) at the critical
        interface. ``None`` when there is no damage or when the buckling
        sublaminate is degenerate (zero plies).
    growth : SublaminateGrowth | None
        The weakest delamination's growth on a biaxial run
        (``transverse_stress_ratio != 0``, issue #115), for its film axis
        and ratio; ``None`` at the uniaxial load and when nothing grows.
    """

    residual_strength_MPa: float
    critical_interface_index: int | None = None
    critical_buckling_load_N: float | None = None
    growth: Optional["SublaminateGrowth"] = None


# Whole-panel buckling coefficient multiplier on the simply supported
# Rayleigh-Ritz result (:func:`panel_buckling_load`) for clamped and free
# panels: ratios of fundamental compression buckling coefficients (k) from
# Timoshenko & Gere (1961) Theory of Elastic Stability §9.2 for square
# plates, transferred approximately to the rectangular orthotropic case.
# The sublaminate buckling load does not use it (#132): the sublaminate's
# edges are the delamination front, which the substrate clamps whatever
# the panel's edge condition.
_BOUNDARY_BUCKLING_FACTOR: dict[BoundaryKind, float] = {
    "simply_supported": 1.0,
    "clamped": 1.9,
    "free": 0.5,
}

# Maximum sublaminate aspect ratio (longer / shorter semi-axis) the
# clamped-ellipse Rayleigh-Ritz basis is used on (degree 40 along the longer
# axis at 10:1; see _ELLIPSE_BASE_DEGREE for its convergence). The peanut
# template never comes near it (its aspect ratio is at most 3.25, see
# ``bvidfe.impact.shape_templates``), so the clip only fires on user-supplied
# C-scan ellipses: a slender one (e.g. b ~ 0.01 mm, a ~ 5 mm) would buckle far above the Soutis empirical
# bound, so the buckling channel would go silently inert. We clip the aspect
# ratio to this value (widening the shorter semi-axis) and emit a
# ``DegenerateThinSublaminateWarning`` so the degenerate-thin condition is
# visible rather than masquerading as a clean empirical-tier result. (It was
# 50 for the enclosing-rectangle closed form before #132.)
_MAX_SUBLAMINATE_ASPECT: float = 10.0


class DegenerateThinSublaminateWarning(UserWarning):
    """The buckling sublaminate is so slender that its aspect ratio was
    clipped to the trusted domain; the buckling channel may be inactive."""


# Mode mix of the delamination toughness used for growth. 52.1 deg is the
# Hutchinson & Suo (1992) phase angle omega for a thin film on a substrate of
# the same material loaded by an edge force alone. At the edge of a buckled
# film the phase angle moves from about 38 deg at buckling onset towards
# mode II as the film stress rises (Hutchinson & Suo give it for the strip
# and the circular blister), so a fixed value is a representative mix, not
# a tracked one. The Benzeggagh-Kenane (1996) exponent is the
# typical value for carbon/epoxy.
_GROWTH_PHASE_ANGLE_DEG: float = 52.1
_BK_EXPONENT: float = 2.0

# Phase shift between the edge loads of a thin film and the mode mix at its
# front, for a thick substrate of the same material (Suo & Hutchinson 1990,
# Int. J. Fract. 43, 1-18; Hutchinson & Suo 1992, omega at h / H -> 0; 49.1
# deg at h / H = 1). Used point by point along the front by the first-growth
# stress (#230). The value of _GROWTH_PHASE_ANGLE_DEG is the same number for
# another reason: it is a representative phase angle, not this shift.
_INTERFACE_PHASE_DEG: float = 52.1

#: Measured over predicted first-growth stress on 18 specimens with one
#: planted delamination (validation/growth, issue #230): growth may start
#: anywhere in this range of the predicted stress.
FIRST_GROWTH_TESTED_RANGE: tuple[float, float] = (0.53, 0.88)

#: The highest failure stress of a measured impact coupon over its predicted
#: first-growth stress: growth is not failure.
FIRST_GROWTH_CARRIED_MAX: float = 1.5


@dataclass(frozen=True)
class SublaminateGrowth:
    """Buckling-driven growth of one delamination.

    Attributes
    ----------
    interface_index : int
        Delaminated interface.
    buckling_load_N_per_mm : float
        Buckling force per unit width of the thinner sublaminate (N/mm),
        from :func:`sublaminate_buckling_load`.
    film_buckling_stress_MPa : float
        Sublaminate stress at buckling, ``buckling_load_N_per_mm / h``.
    film_growth_stress_MPa : float
        Sublaminate stress at which the delamination grows.
    growth_stress_MPa : float
        Far-field laminate stress at which the delamination grows. ``inf``
        when the sublaminate is degenerate.
    growth_axis : str | None
        The semi-axis of the ellipse nearer to the direction whose growth
        releases ``G_c`` first: ``"major"`` (``major_mm``, along
        ``orientation_deg``) or ``"minor"``. ``None`` when the sublaminate
        is degenerate.
    film_stress_axis : str
        The panel axis (``"x"`` or ``"y"``) along which the film is more
        compressed, and along which ``buckling_load_N_per_mm`` and the two
        film stresses are measured: ``"y"`` e.g. under axial tension with
        lateral compression.
    film_stress_ratio : float
        The film's compressive stress along the other panel axis over that
        along ``film_stress_axis`` (at most 1; negative when the other
        axis is in tension). Not 0 at the uniaxial load: a film with
        another Poisson's ratio than the laminate's is stressed across the
        load too (#209).
    film_shear_ratio : float
        The film's in-plane shear stress in the panel axes over its
        compressive stress along ``film_stress_axis``, compression positive
        (a positive value compresses the film along the +45 deg diagonal).
    """

    interface_index: int
    buckling_load_N_per_mm: float
    film_buckling_stress_MPa: float
    film_growth_stress_MPa: float
    growth_stress_MPa: float
    growth_axis: Optional[str] = None
    film_stress_axis: str = "x"
    film_stress_ratio: float = 0.0
    film_shear_ratio: float = 0.0


@dataclass(frozen=True)
class FirstGrowth:
    """Where along its front, and at what stress, a delamination starts to
    grow (:func:`first_growth_stress`, issue #230).

    Attributes
    ----------
    interface_index : int
        Delaminated interface.
    stress_MPa : float
        Far-field laminate stress ``|sigma_x|`` at first growth. ``inf``
        when the film does not buckle or is degenerate.
    film_stress_MPa : float
        The same in the film, along the panel axis it is more compressed
        along (``SublaminateGrowth.film_stress_axis``).
    front_angle_deg : float | None
        Direction from the ellipse's centre to the point of the front that
        grows first, in the panel frame, in (-90, 90] deg: 0 along x, 90
        across it. The opposite point grows with it. ``None`` when the
        stress is ``inf``.
    shear_fraction : float | None
        Share of the shearing modes, ``(G_II + G_III) / G``, there.
    """

    interface_index: int
    stress_MPa: float
    film_stress_MPa: float
    front_angle_deg: Optional[float] = None
    shear_fraction: Optional[float] = None


def _bk_toughness(material: OrthotropicMaterial, shear_fraction: np.ndarray) -> np.ndarray:
    """Benzeggagh-Kenane toughness (N/mm) at the shares ``shear_fraction``
    of the shearing modes in the energy release rate."""
    return np.asarray(
        material.G_Ic + (material.G_IIc - material.G_Ic) * shear_fraction**_BK_EXPONENT
    )


def mixed_mode_toughness(material: OrthotropicMaterial) -> float:
    """Delamination toughness (N/mm) at the thin-film mode mix.

    Benzeggagh-Kenane: ``G_c = G_Ic + (G_IIc - G_Ic) * (G_II / G)^eta``
    with ``G_II / G = sin^2(psi)``, ``psi = 52.1 deg`` and ``eta = 2``.
    0.478 N/mm for IM7/8552.
    """
    mode_ii_fraction = math.sin(math.radians(_GROWTH_PHASE_ANGLE_DEG)) ** 2
    return material.G_Ic + (material.G_IIc - material.G_Ic) * mode_ii_fraction**_BK_EXPONENT


def _thinner_sublaminate(lam: Laminate, interface_index: int) -> tuple[list[float], list[float]]:
    """Layup and per-ply thicknesses of the thinner sublaminate at an interface.

    Chooses between "above" (plies 0..i) and "below" (plies i+1..) by
    through-thickness (sum of per-ply thicknesses), not ply count — for
    non-uniform laminates the side with fewer plies may be the geometrically
    thicker one, and the *thinner* stack is what buckles first.
    """
    i = interface_index
    thicknesses = lam.ply_thicknesses_mm
    if sum(thicknesses[: i + 1]) <= sum(thicknesses[i + 1 :]):
        return list(lam.layup_deg[: i + 1]), thicknesses[: i + 1]
    return list(lam.layup_deg[i + 1 :]), thicknesses[i + 1 :]


def sublaminate_buckling_load(
    lam: Laminate,
    ellipse: DelaminationEllipse,
    boundary: BoundaryKind = "simply_supported",
    *,
    loading: LoadingMode = "compression",
    transverse_stress_ratio: float = 0.0,
) -> float:
    """Critical buckling force per unit width N_cr (N/mm) for the thinner
    sublaminate at the given delamination interface.

    The sublaminate is a plate **clamped** along the delamination front,
    the ellipse itself (semi-axes ``major_mm`` and ``minor_mm``, rotated by
    ``orientation_deg`` from the load axis x), under the film stress that
    the laminate's strain puts in it
    (:func:`_film_compression_per_unit_load`: along x, along y and in shear;
    before #209 along x alone). The front is held by the substrate, so it is
    near-clamped (Chai & Babcock 1985; Shivakumar & Whitcomb 1985), the
    edge condition the thin-film energy release rate of
    :func:`sublaminate_growth_stress` assumes. The Rayleigh-Ritz solution
    (:func:`_clamped_ellipse_load_factor`) uses the sublaminate's full
    anisotropic bending stiffness in the ellipse's frame, D16 and D26
    included, reduced for its bending-extension coupling:

        D* = D - B A^-1 B

    with ``A``, ``B``, ``D`` of the sublaminate on its own (a sublaminate
    cut from a symmetric laminate is in general unsymmetric; ``D* = D``
    when ``B = 0``). ``D*`` does not depend on the reference plane.

    The selected sublaminate is the *thinner* (by through-thickness, not
    ply count) of the "above" and "below" stacks at the interface (it
    buckles first).

    Before #132 this was the simply supported rectangle enclosing the
    ellipse (its bounding box in the panel frame, Navier closed form, D16,
    D26 and B ignored) times a factor from the panel's edge condition
    (clamped 1.9, free 0.5). The sublaminate's edges are the delamination
    front, not the panel edges, so ``boundary`` no longer changes the
    result; it is still validated.

    Parameters
    ----------
    lam : Laminate
        Full panel laminate; supplies material, layup, and ply thickness.
    ellipse : DelaminationEllipse
        Delamination at which the sublaminate forms. Its
        ``interface_index`` selects the sublaminate; ``major_mm`` and
        ``minor_mm`` are its semi-axes (``area_mm2 = pi * major * minor``)
        and ``orientation_deg`` the angle of ``major_mm`` from x.
    boundary : BoundaryKind
        One of ``"simply_supported"``, ``"clamped"``, ``"free"``; any other
        value raises ``ValueError``. Does not change the result (see
        above).
    loading, transverse_stress_ratio
        The far-field load ray ``(sigma_x, sigma_y) = lambda (s, s beta)``,
        ``s = -1`` for ``"compression"`` and ``+1`` for ``"tension"``
        (keyword only; experimental for ``beta != 0``, issue #115). The
        default is uniaxial compression. The result is the film's
        compressive force per unit width along the panel axis it is more
        compressed along (``SublaminateGrowth.film_stress_axis``) at
        buckling; ``inf`` when the film is in tension along both axes
        (e.g. under uniaxial or biaxial tension).

    The ellipse aspect ratio (longer over shorter semi-axis) is clipped to
    ``_MAX_SUBLAMINATE_ASPECT`` (10), the domain the Ritz basis is made
    for, by widening the shorter semi-axis. A slender ellipse
    (e.g. a 0.01 mm wide C-scan slice) would otherwise buckle at a stress
    far above the Soutis bound, so the buckling channel would go silently
    inert. When the clip fires a :class:`DegenerateThinSublaminateWarning`
    is emitted so the degenerate condition is visible.

    Returns
    -------
    float
        Critical buckling force per unit sublaminate width N_cr in N/mm.
        Returns ``inf`` when the sublaminate is degenerate (zero plies,
        zero ellipse area).
    """
    # A typo used to fall back silently to the simply-supported factor.
    require_choice(boundary, _BOUNDARY_BUCKLING_FACTOR, "boundary")
    film = _sublaminate_film(lam, ellipse, warn_stacklevel=3)
    if film is None:
        return float("inf")
    D_star, _, a, b, x_unit = film
    require_choice(loading, _LOADING_MODES, "loading")
    require_finite(transverse_stress_ratio, "transverse_stress_ratio")
    load = _film_load(
        _film_compression_per_unit_load(
            lam, ellipse.interface_index, loading, transverse_stress_ratio
        ),
        x_unit,
    )
    if load is None:
        return float("inf")
    return _clamped_ellipse_load_factor(D_star, a, b, *load.unit)


def _is_uniaxial_compression(loading: str, transverse_stress_ratio: float) -> bool:
    """``True`` for uniaxial compression; validates both arguments."""
    require_choice(loading, _LOADING_MODES, "loading")
    require_finite(transverse_stress_ratio, "transverse_stress_ratio")
    return loading == "compression" and transverse_stress_ratio == 0


def _film_compression_per_unit_load(
    lam: Laminate, interface_index: int, loading: str, transverse_stress_ratio: float
) -> tuple[float, float, float]:
    """Compressive stress (MPa) of the thinner sublaminate at
    ``interface_index`` along the panel's x and y axes and its shear (the
    negative of ``sigma_xy``), per MPa of ``|sigma_x|`` on the load ray ``(s,
    s beta, 0)``. Film and laminate share the laminate's strain ``a* (s, s
    beta, 0)`` (``a* = h A^-1``, 1/MPa), so the film stress is ``A_sub``
    times that strain over ``h_sub``, all three components: it turns with
    the panel axes as a tensor, so turning the whole problem by 90 deg
    changes nothing. Before #209 (Option A of the #115 design) the y-stress
    was that of the applied ``sigma_y`` alone and the shear was left out."""
    sub_layup, sub_thicknesses = _thinner_sublaminate(lam, interface_index)
    h = float(sum(sub_thicknesses))
    s = 1.0 if loading == "tension" else -1.0
    A_lam, _, _ = lam.abd_matrices()
    a_star = np.linalg.solve(A_lam, np.eye(3)) * lam.thickness_mm  # 1/MPa
    A_sub, _, _ = Laminate(lam.material, sub_layup, sub_thicknesses).abd_matrices()
    c_x, c_y, c_xy = -(A_sub @ (a_star @ np.array([s, s * transverse_stress_ratio, 0.0]))) / h
    return float(c_x), float(c_y), float(c_xy)


@dataclass(frozen=True)
class _FilmLoad:
    """The film load of :func:`_film_load`: the panel axis the film is more
    compressed along, its compressive stress per MPa of ``|sigma_x|`` along
    that axis (``k > 0``), the compression along the other axis and the
    shear over ``k``, and the unit film load in the ellipse's frame
    (compression positive, 1 along ``axis``)."""

    axis: str
    k: float
    ratio: float
    shear: float
    unit: tuple[float, float, float]


def _film_load(
    compression: tuple[float, float, float], x_unit: tuple[float, float, float]
) -> Optional[_FilmLoad]:
    """The film load for the compressive film stresses ``compression`` (x, y
    and shear, in the panel axes) per MPa of ``|sigma_x|``
    (:func:`_film_compression_per_unit_load`), with ``x_unit`` the unit
    compression along x in the ellipse's frame (from
    :func:`_sublaminate_film`). ``None`` when the film is not in compression
    along either axis: it is taken not to buckle (its shear could still
    compress it along a diagonal, which is left out)."""
    c_x, c_y, c_xy = compression
    axis = "x" if c_x >= c_y else "y"
    k, other = (c_x, c_y) if axis == "x" else (c_y, c_x)
    if not (math.isfinite(k) and math.isfinite(other) and math.isfinite(c_xy) and k > 0):
        return None
    n_xx, n_yy, n_xy = x_unit  # x = (cos t, -sin t) in the ellipse's frame
    # The unit stress tensors along y = (sin t, cos t) and in shear, x y + y x.
    units = np.array([x_unit, (n_yy, n_xx, -n_xy), (-2.0 * n_xy, 2.0 * n_xy, n_xx - n_yy)])
    unit = np.array([c_x, c_y, c_xy]) / k @ units
    return _FilmLoad(axis, k, other / k, c_xy / k, (float(unit[0]), float(unit[1]), float(unit[2])))


def _sublaminate_film(
    lam: Laminate,
    ellipse: DelaminationEllipse,
    warn_stacklevel: Optional[int] = None,
) -> Optional[tuple[np.ndarray, np.ndarray, float, float, tuple[float, float, float]]]:
    """The thinner sublaminate over ``ellipse`` as a clamped elliptical
    film, in the ellipse's frame (x' along ``major_mm``): ``(D*, A, a, b,
    (n_xx, n_yy, n_xy))`` with the reduced bending stiffness ``D*``, the
    extensional stiffness ``A`` (both N, mm), the semi-axes after the
    aspect-ratio clip and the unit compression along x. ``None`` when the
    sublaminate or the ellipse is degenerate. The clip warns only when
    ``warn_stacklevel`` is given (the stack level of the warning)."""
    sub_layup, sub_thicknesses = _thinner_sublaminate(lam, ellipse.interface_index)
    if len(sub_layup) == 0:
        return None

    a = float(ellipse.major_mm)
    b = float(ellipse.minor_mm)
    if not (a > 0 and b > 0 and math.isfinite(a) and math.isfinite(b)):
        return None

    # Clip the aspect ratio to the domain the Ritz basis is made for, and
    # surface the clip.
    aspect = max(a, b) / min(a, b)
    if aspect > _MAX_SUBLAMINATE_ASPECT:
        if warn_stacklevel is not None:
            warn(
                f"Sublaminate ellipse aspect ratio ({aspect:.1f}) exceeds the "
                f"trusted Rayleigh-Ritz domain ({_MAX_SUBLAMINATE_ASPECT:.0f}); "
                f"clipping to {_MAX_SUBLAMINATE_ASPECT:.0f} by widening the shorter "
                f"semi-axis. The sublaminate-buckling channel is degenerate for this "
                f"thin slice and may not constrain the residual strength; the "
                f"empirical Soutis tier likely governs.",
                DegenerateThinSublaminateWarning,
                stacklevel=warn_stacklevel,
            )
        if a < b:
            a = b / _MAX_SUBLAMINATE_ASPECT
        else:
            b = a / _MAX_SUBLAMINATE_ASPECT

    # Stiffness in the ellipse's frame (x' along major_mm): the plies at
    # angle phi from x are at phi - theta from x'.
    theta = float(ellipse.orientation_deg)
    local_layup = [float(phi) - theta for phi in sub_layup]
    D_star = _reduced_bending_stiffness(lam.material, local_layup, sub_thicknesses)
    A_sub, _, _ = Laminate(lam.material, local_layup, sub_thicknesses).abd_matrices()
    # The compression along x, in the ellipse's frame: x = (cos t, -sin t).
    t = math.radians(theta)
    c, s = math.cos(t), math.sin(t)
    return D_star, np.asarray(A_sub, dtype=float), a, b, (c * c, s * s, -c * s)


def _reduced_bending_stiffness(
    material: OrthotropicMaterial,
    sub_layup_deg: list[float],
    ply_thickness_mm: Union[float, Sequence[float]],
) -> np.ndarray:
    """``D* = D - B A^-1 B`` (3, 3) of a sublaminate, or of the whole panel,
    in N mm: the bending stiffness of a plate whose membrane force resultant
    stays zero while it bends (the coupled sublaminate stiffness; Yin 1985).
    Equal to ``D`` for a symmetric stack, and independent of the reference
    plane."""
    A, B, D = Laminate(material, sub_layup_deg, ply_thickness_mm).abd_matrices()
    D_star = D - B @ np.linalg.solve(A, B)
    return np.asarray(0.5 * (D_star + D_star.T), dtype=float)


def _legendre_table(s: np.ndarray, n: int) -> np.ndarray:
    """``P_i(s)``, ``P_i'(s)`` and ``P_i''(s)`` for ``i < n``: shape
    ``(3, n, s.size)``."""
    out = np.zeros((3, n, s.size))
    for i in range(n):
        c = np.zeros(i + 1)
        c[i] = 1.0
        out[0, i] = legendre.legval(s, c)
        if i >= 1:
            out[1, i] = legendre.legval(s, legendre.legder(c, 1))
        if i >= 2:
            out[2, i] = legendre.legval(s, legendre.legder(c, 2))
    return out


# Ritz basis sizes. The clamped ellipse uses total degree 8 in its own
# frame for a circle and up to _ELLIPSE_MAX_DEGREE along the longer axis of a
# slender one (a strip buckles in several half-waves along it). With these
# sizes the eigenvalue is converged to < 0.1% up to the aspect-ratio clip
# (_MAX_SUBLAMINATE_ASPECT) for films of two or more plies and for single
# plies along the longer axis. A single ply with its fibres across the longer
# axis buckles in more half-waves than the basis holds when it is compressed
# along that axis: 0.2% high at 3.25:1, the impact model's most slender
# ellipse, and 13% at 10:1 (#220). The lateral tension that the laminate's
# strain puts in such a film (#209) shortens the waves: 17% high at 3.25:1 and
# not converged above. The impact model makes this film from a 90 deg face
# ply over a 0 deg one; its growth stress was five times the weakest's or
# more there, so it did not matter. The simply supported panel uses
# _PANEL_BASE_TERMS Legendre terms in y and three more in x per Navier
# half-wave along the load.
_ELLIPSE_BASE_DEGREE: int = 8
_ELLIPSE_MAX_DEGREE: int = 40
_PANEL_BASE_TERMS: int = 12
_PANEL_MAX_TERMS: int = 60

# Field names of the ellipse basis: w and its derivatives in the unit-disk
# coordinates (xi, eta) = (x'/a, y'/b).
_ELLIPSE_FIELDS = ("x", "y", "xx", "yy", "xy")


@functools.lru_cache(maxsize=32)
def _clamped_disk_integrals(p_x: int, p_y: int) -> dict[tuple[str, str], np.ndarray]:
    """Integrals over the unit disk of products of the derivative fields of
    the clamped trial functions ``(1 - xi^2 - eta^2)^2 P_i(xi) P_j(eta)``
    with ``i / p_x + j / p_y <= 1``. Keys are pairs of
    :data:`_ELLIPSE_FIELDS`; the quadrature (Gauss-Legendre in r, the
    trapezoidal rule in the polar angle) is exact for these polynomials."""
    idx = [(i, j) for i in range(p_x + 1) for j in range(p_y + 1) if i * p_y + j * p_x <= p_x * p_y]
    degree = max(i + j for i, j in idx) + 4
    rg, rw = legendre.leggauss(degree + 1)
    r = 0.5 * (rg + 1.0)
    n_t = 2 * degree + 2
    t = np.linspace(0.0, 2.0 * np.pi, n_t, endpoint=False)
    R, T = np.meshgrid(r, t, indexing="ij")
    xi = (R * np.cos(T)).ravel()
    eta = (R * np.sin(T)).ravel()
    weight = (np.outer(0.5 * rw, np.full(n_t, 2.0 * np.pi / n_t)) * R).ravel()

    Px = _legendre_table(xi, p_x + 1)
    Py = _legendre_table(eta, p_y + 1)
    ii = np.array([i for i, _ in idx])
    jj = np.array([j for _, j in idx])
    m0 = Px[0, ii] * Py[0, jj]
    mx = Px[1, ii] * Py[0, jj]
    my = Px[0, ii] * Py[1, jj]
    g = 1.0 - xi**2 - eta**2
    G0 = g * g
    Gx = -4.0 * g * xi
    Gy = -4.0 * g * eta
    Gxx = 8.0 * xi**2 - 4.0 * g
    Gyy = 8.0 * eta**2 - 4.0 * g
    Gxy = 8.0 * xi * eta
    fields = {
        "x": Gx * m0 + G0 * mx,
        "y": Gy * m0 + G0 * my,
        "xx": Gxx * m0 + 2.0 * Gx * mx + G0 * Px[2, ii] * Py[0, jj],
        "yy": Gyy * m0 + 2.0 * Gy * my + G0 * Px[0, ii] * Py[2, jj],
        "xy": Gxy * m0 + Gx * my + Gy * mx + G0 * Px[1, ii] * Py[1, jj],
    }
    return {(f, h): (fields[f] * weight) @ fields[h].T for f in fields for h in fields}


def _clamped_ellipse_load_factor(
    D: np.ndarray,
    a: float,
    b: float,
    n_xx: float,
    n_yy: float,
    n_xy: float,
) -> float:
    """Rayleigh-Ritz buckling load factor of a clamped elliptical plate.

    The plate has semi-axes ``a`` along its x' axis and ``b`` along y'
    (mm), bending stiffness ``D`` (3, 3, N mm, in the x'y' frame, D16 and
    D26 included) and the in-plane compressive force resultant
    ``lambda * (n_xx, n_yy, n_xy)`` (N/mm, compression positive, in the
    x'y' frame); returns the lowest ``lambda``. With
    ``(n_xx, n_yy, n_xy) = (1, 0, 0)`` it is the uniaxial ``N_cr``.
    Isotropic clamped circle of radius R: ``14.68 D / R^2`` under uniform
    radial compression (exact: the square of the first zero of J1) and
    ``27.2 D / R^2`` under uniaxial compression.

    Trial functions ``(1 - (x'/a)^2 - (y'/b)^2)^2 P_i(x'/a) P_j(y'/b)``
    (Legendre ``P_i``) satisfy the clamped conditions on the whole ellipse.
    For a circle they span the polynomials of total degree up to 8 times
    the clamp factor, so the result does not depend on the frame; along
    the longer axis of an elongated ellipse the degree grows with the
    aspect ratio (up to 40 at 10:1).
    """
    aspect = max(a, b) / min(a, b)
    p_long = min(_ELLIPSE_MAX_DEGREE, _ELLIPSE_BASE_DEGREE + 4 * math.ceil(aspect - 1.0 - 1e-9))
    p_x, p_y = (p_long, _ELLIPSE_BASE_DEGREE) if a >= b else (_ELLIPSE_BASE_DEGREE, p_long)
    J = _clamped_disk_integrals(p_x, p_y)
    D11, D22, D12, D66, D16, D26 = D[0, 0], D[1, 1], D[0, 1], D[2, 2], D[0, 2], D[1, 2]
    # d/dx' = (1/a) d/dxi, d/dy' = (1/b) d/deta, dA = a b dxi deta; the
    # common factor a b cancels in the eigenvalue.
    K = (
        D11 / a**4 * J["xx", "xx"]
        + D22 / b**4 * J["yy", "yy"]
        + D12 / (a * b) ** 2 * (J["xx", "yy"] + J["yy", "xx"])
        + 4.0 * D66 / (a * b) ** 2 * J["xy", "xy"]
        + 2.0 * D16 / (a**3 * b) * (J["xx", "xy"] + J["xy", "xx"])
        + 2.0 * D26 / (a * b**3) * (J["yy", "xy"] + J["xy", "yy"])
    )
    G = (
        n_xx / a**2 * J["x", "x"]
        + n_yy / b**2 * J["y", "y"]
        + n_xy / (a * b) * (J["x", "y"] + J["y", "x"])
    )
    # Largest mu of G v = mu K v (K is positive definite; G is only
    # semi-definite for a general load), lambda = 1 / mu.
    n = K.shape[0]
    mu = scipy.linalg.eigh(G, K, eigvals_only=True, subset_by_index=[n - 1, n - 1])[0]
    return float(1.0 / mu) if mu > 0 else float("inf")


@functools.lru_cache(maxsize=32)
def _ss_beam_integrals(n_terms: int) -> np.ndarray:
    """``J[r, t] = int_-1^1 f_i^(r) f_j^(t) ds`` for ``r, t in 0..2`` and
    the simply supported trial functions ``f_i(s) = (1 - s^2) P_i(s)``,
    ``i < n_terms``: shape ``(3, 3, n_terms, n_terms)``. Gauss-Legendre
    quadrature, exact for these polynomials."""
    s, w = legendre.leggauss(n_terms + 3)
    P = _legendre_table(s, n_terms)
    q = 1.0 - s * s
    F = np.stack(
        [
            q * P[0],
            -2.0 * s * P[0] + q * P[1],
            -2.0 * P[0] - 4.0 * s * P[1] + q * P[2],
        ]
    )
    return np.einsum("rik,tjk,k->rtij", F, F, w)


def _ssss_ritz_N_cr(D: np.ndarray, a: float, b: float) -> float:
    """Rayleigh-Ritz ``N_cr`` (N/mm) of a simply supported ``a`` x ``b``
    rectangle (mm) with bending stiffness ``D`` (3, 3, N mm; D16 and D26
    included) under uniaxial compression along x (the side ``a``).

    Trial functions ``x (a - x) y (b - y) P_i(2x/a - 1) P_j(2y/b - 1)``
    satisfy ``w = 0`` on the edges; the zero edge moment is natural, so the
    Ritz value converges to the simply supported plate's. With D16 = D26 =
    0 it is the Navier value ``min over m, n of (pi^2 / a^2) [D11 m^4 +
    2 (D12 + 2 D66)(m a/b)^2 n^2 + D22 (n a/b)^4] / m^2`` (Timoshenko &
    Gere §9.2) to 1e-8; D16 and D26 only lower it (it is the minimum over a
    space containing the Navier mode, whose D16/D26 energy is zero), by
    3.0% on the canonical 200 x 150 mm 8-ply QI IM7/8552 panel (12.58 ->
    12.20 MPa). The x basis grows with the Navier half-wave count
    ``(a/b) (D22/D11)^(1/4)``.
    """
    D11, D22 = D[0, 0], D[1, 1]
    half_waves = (a / b) * (D22 / D11) ** 0.25
    n_x = min(_PANEL_MAX_TERMS, _PANEL_BASE_TERMS + 3 * math.ceil(half_waves))
    K, Ix, Iy = _ssss_ritz_matrices(D, a, b, n_x, _PANEL_BASE_TERMS)
    G = np.kron(Ix(1, 1), Iy(0, 0))
    n = K.shape[0]
    mu = scipy.linalg.eigh(G, K, eigvals_only=True, subset_by_index=[n - 1, n - 1])[0]
    return float(1.0 / mu) if mu > 0 else float("inf")


def _ssss_ritz_load_factor(D: np.ndarray, a: float, b: float, n_x: float, n_y: float) -> float:
    """Rayleigh-Ritz buckling load factor of the simply supported ``a`` x
    ``b`` rectangle of :func:`_ssss_ritz_N_cr` under the biaxial
    compression ``lambda (n_x, n_y)`` (N/mm, compression positive, either
    may be negative): the lowest ``lambda``, ``inf`` when the plate is in
    tension along both axes. Each basis grows with the Navier half-wave
    count along its axis when that axis is compressed. With D16 = D26 = 0
    it is the biaxial Navier value ``min over m, n of pi^2 [D11 m^4 / a^4
    + 2 (D12 + 2 D66) m^2 n^2 / (a^2 b^2) + D22 n^4 / b^4] / (n_x m^2 /
    a^2 + n_y n^2 / b^2)`` over the positive denominators (Timoshenko &
    Gere §9.2; isotropic square under equibiaxial compression
    ``2 pi^2 D / a^2``)."""
    D11, D22 = D[0, 0], D[1, 1]
    half_waves_x = (a / b) * (D22 / D11) ** 0.25 if n_x > 0 else 0.0
    half_waves_y = (b / a) * (D11 / D22) ** 0.25 if n_y > 0 else 0.0
    terms_x = min(_PANEL_MAX_TERMS, _PANEL_BASE_TERMS + 3 * math.ceil(half_waves_x))
    terms_y = min(_PANEL_MAX_TERMS, _PANEL_BASE_TERMS + 3 * math.ceil(half_waves_y))
    K, Ix, Iy = _ssss_ritz_matrices(D, a, b, terms_x, terms_y)
    G = n_x * np.kron(Ix(1, 1), Iy(0, 0)) + n_y * np.kron(Ix(0, 0), Iy(1, 1))
    n = K.shape[0]
    mu = scipy.linalg.eigh(G, K, eigvals_only=True, subset_by_index=[n - 1, n - 1])[0]
    return float(1.0 / mu) if mu > 0 else float("inf")


def _ssss_ritz_matrices(
    D: np.ndarray, a: float, b: float, terms_x: int, terms_y: int
) -> tuple[np.ndarray, Callable[[int, int], np.ndarray], Callable[[int, int], np.ndarray]]:
    """Bending stiffness matrix of the simply supported rectangle's Ritz
    basis (``terms_x`` x ``terms_y`` functions) and its 1D integral
    tables ``Ix(r, t)``, ``Iy(r, t)`` in mm."""
    D11, D22, D12, D66, D16, D26 = D[0, 0], D[1, 1], D[0, 1], D[2, 2], D[0, 2], D[1, 2]
    Jx = _ss_beam_integrals(terms_x)
    Jy = _ss_beam_integrals(terms_y)

    def Ix(r: int, t: int) -> np.ndarray:
        # dx = (a/2) ds and d/dx = (2/a) d/ds.
        return Jx[r, t] * (a / 2.0) * (2.0 / a) ** (r + t)

    def Iy(r: int, t: int) -> np.ndarray:
        return Jy[r, t] * (b / 2.0) * (2.0 / b) ** (r + t)

    k = np.kron
    K = (
        D11 * k(Ix(2, 2), Iy(0, 0))
        + D22 * k(Ix(0, 0), Iy(2, 2))
        + D12 * (k(Ix(2, 0), Iy(0, 2)) + k(Ix(0, 2), Iy(2, 0)))
        + 4.0 * D66 * k(Ix(1, 1), Iy(1, 1))
        + 2.0 * D16 * (k(Ix(2, 1), Iy(0, 1)) + k(Ix(1, 2), Iy(1, 0)))
        + 2.0 * D26 * (k(Ix(0, 1), Iy(2, 1)) + k(Ix(1, 0), Iy(1, 2)))
    )
    return K, Ix, Iy


def panel_buckling_load(
    lam: Laminate,
    Lx_mm: float,
    Ly_mm: float,
    boundary: BoundaryKind = "simply_supported",
    *,
    loading: LoadingMode = "compression",
    transverse_stress_ratio: float = 0.0,
) -> float:
    """Full-panel buckling force per unit width N_cr (N/mm) for the intact
    laminate under uniaxial compression along x.

    The Rayleigh-Ritz solution for the simply supported ``Lx_mm`` x
    ``Ly_mm`` rectangle with the full laminate's CLT D matrix, D16 and D26
    included (:func:`_ssss_ritz_N_cr`; it equals the Navier closed form
    when D16 = D26 = 0 and is 3.0% below it on the canonical 200 x 150 mm
    8-ply QI IM7/8552 panel, 12.20 against 12.58 MPa), times the boundary
    factor for clamped (1.9) and free (0.5) panels. Used by the fe3d
    buckling channel after the 3D K_g eigensolve was retired (#129).

    For an unsymmetric laminate ``D`` is reduced for the bending-extension
    coupling, ``D* = D - B A^-1 B`` (:func:`_reduced_bending_stiffness`,
    #210; ``D* = D`` when ``B = 0``). ``D*`` leaves the membrane strain free
    at every point, so the load is at or below the coupled (u, v, w)
    solution's: equal to the coupled Navier value for [0_n/90_n], 1.8% below
    it for [0_2/90_6] on 150 x 100 mm. (An unsymmetric panel with moment-free
    edges also bends from the first load, so no sharp buckling point is seen
    in a test.)

    The load direction is fixed at +x (the compression axis); a/b > 1 simply
    means the panel is longer along the load direction than wide.

    ``loading`` and ``transverse_stress_ratio`` (keyword only;
    experimental for ``beta != 0``, issue #115) set the load ray
    ``(sigma_x, sigma_y) = lambda (s, s beta)``, ``s = -1`` for
    ``"compression"``. The default is the uniaxial compression above,
    computed by the unchanged code; otherwise the result is ``|N_x|`` at
    buckling along the ray (:func:`_ssss_ritz_load_factor`; ``inf`` when
    the panel is in tension along both axes), times the same boundary
    factor, a uniaxial ratio that is only an approximation for a biaxial
    load (and a free edge carrying ``sigma_y`` is not a free edge).
    """
    if Lx_mm <= 0 or Ly_mm <= 0:
        return float("inf")
    # A typo used to fall back silently to the simply-supported factor.
    require_choice(boundary, _BOUNDARY_BUCKLING_FACTOR, "boundary")
    D = _reduced_bending_stiffness(lam.material, lam.layup_deg, lam.ply_thicknesses_mm)
    if _is_uniaxial_compression(loading, transverse_stress_ratio):
        return _ssss_ritz_N_cr(D, Lx_mm, Ly_mm) * _BOUNDARY_BUCKLING_FACTOR[boundary]
    s = 1.0 if loading == "tension" else -1.0
    N = _ssss_ritz_load_factor(D, Lx_mm, Ly_mm, -s, -s * transverse_stress_ratio)
    return N * _BOUNDARY_BUCKLING_FACTOR[boundary]


def find_critical_interface(damage: DamageState, lam: Laminate) -> Optional[int]:
    """Return the interface index that would fail first under compression.

    A heuristic score, used by ``fe3d_cai_buckling`` to pick the sublaminate
    for its buckling-onset value; the interface reported as
    ``AnalysisResults.critical_sublaminate`` comes from
    :func:`weakest_sublaminate_growth` instead and can differ.

    Scoring: max_area_i * max(|z_upper_i|, |z_lower_i|), where z is distance
    from interface to the top/bottom laminate surface. Largest wins.

    For non-uniform laminates the ``z_upper`` / ``z_lower`` distances are
    cumulative sums of the actual per-ply thicknesses rather than
    ``n_plies * uniform_thickness``.
    """
    if not damage.delaminations:
        return None
    thicknesses = lam.ply_thicknesses_mm
    total_h = float(sum(thicknesses))
    # cum_z[i] is the through-thickness distance from the bottom face to the
    # top of ply i — i.e. the z position of interface i (interface k separates
    # ply k from ply k+1).
    cum_z = [0.0] * (len(thicknesses) + 1)
    for k, t in enumerate(thicknesses):
        cum_z[k + 1] = cum_z[k] + t
    per_iface_max_area: dict[int, float] = {}
    for e in damage.delaminations:
        per_iface_max_area[e.interface_index] = max(
            per_iface_max_area.get(e.interface_index, 0.0), e.area_mm2
        )

    best_idx: Optional[int] = None
    best_score = -1.0
    for idx, area in per_iface_max_area.items():
        # Distance from the top/bottom laminate surface to the interface.
        z_upper = cum_z[idx + 1]
        z_lower = total_h - cum_z[idx + 1]
        score = area * max(z_upper, z_lower)
        if score > best_score:
            best_score = score
            best_idx = idx
    return best_idx


# --- Post-buckled clamped elliptical film (2D blister) ---------------------
#
# Numerical sizes of the post-buckling Rayleigh-Ritz, not physical constants.
# The in-plane displacement basis has this factor times the bending basis
# degree in each direction (the energy release rate is converged to 0.5% on
# a 3.25:1 ellipse; with the same degree it is up to 7% off). The
# continuation from buckling onset stops at this ratio of film stress to
# film buckling stress; on the exact circular blister the Ritz energy
# release rate is within 0.2% of the exact one up to there.
_MEMBRANE_DEGREE_FACTOR: float = 1.5
_MAX_POSTBUCKLING_RATIO: float = 100.0
_NEWTON_MAX_ITER: int = 50
_NEWTON_RTOL: float = 1e-9
# Continuation steps in N - N_cr: the first to 5% above onset (from
# Koiter's initial post-buckling amplitude), then at most this factor
# (halved while Newton fails or leaves the branch).
_FIRST_STEP: float = 0.2
_CONTINUATION_STEP: float = 3.0
# Staying on the branch: a new state must be this close to its guess (bending
# energy norm, relative). On one branch it is within 0.45 at the largest step
# and closer at a shorter one; a state on another branch (another mode) is
# 0.5 to 2 away however short the step. When a step of _MIN_STEP (of N_cr)
# still leaves the branch, that is its end. From a good guess Newton needs
# fewer iterations than _BRANCH_MAX_ITER.
_BRANCH_TOL: float = 0.35
_BRANCH_MAX_ITER: int = 12
_MIN_STEP: float = 1e-4


@dataclass(frozen=True)
class _FilmBasis:
    """Rayleigh-Ritz fields of the clamped film on the unit disk
    ``(xi, eta) = (x'/a, y'/b)``, at the quadrature points of one half of
    the disk (every integrand is even under ``(xi, eta) -> -(xi, eta)``).

    ``bend`` holds the first and second derivatives (``"x"``, ``"y"``,
    ``"xx"``, ``"yy"``, ``"xy"``) of the deflection trial functions
    ``(1 - xi^2 - eta^2)^2 P_i(xi) P_j(eta)`` with ``i + j`` of one parity,
    ``memb_x`` and ``memb_y`` the first derivatives of the in-plane
    displacement trial functions ``(1 - xi^2 - eta^2) P_i(xi) P_j(eta)``
    with ``i + j`` odd, each of shape ``(n_functions, n_points)``.
    ``xi`` and ``eta`` are the quadrature points."""

    weights: np.ndarray
    bend: dict[str, np.ndarray]
    memb_x: np.ndarray
    memb_y: np.ndarray
    xi: np.ndarray
    eta: np.ndarray


def _ritz_indices(p_x: int, p_y: int) -> list[tuple[int, int]]:
    """Legendre index pairs of the clamped-ellipse basis (as in
    :func:`_clamped_disk_integrals`): ``i / p_x + j / p_y <= 1``."""
    return [
        (i, j) for i in range(p_x + 1) for j in range(p_y + 1) if i * p_y + j * p_x <= p_x * p_y
    ]


@functools.lru_cache(maxsize=64)
def _clamped_film_basis(p_x: int, p_y: int, parity: int) -> _FilmBasis:
    """:class:`_FilmBasis` for the bending basis of
    :func:`_clamped_ellipse_load_factor` (``p_x``, ``p_y``) restricted to
    deflections of the given parity under inversion (0 even, 1 odd), and
    the in-plane basis ``_MEMBRANE_DEGREE_FACTOR`` times its degree. The
    quadrature (Gauss-Legendre in r, the trapezoidal rule in the polar
    angle) is exact for the bending, prestress and membrane stiffness
    matrices; the quartic membrane energy of the deflection is of higher
    degree, and integrating it exactly changes growth stresses by less
    than 1e-8 for twice the points."""
    m_x = math.ceil(_MEMBRANE_DEGREE_FACTOR * p_x)
    m_y = math.ceil(_MEMBRANE_DEGREE_FACTOR * p_y)
    degree = 3 * max(p_x, p_y) + 4
    rg, rw = legendre.leggauss(degree // 2 + 2)
    r = 0.5 * (rg + 1.0)
    n_t = 2 * (degree // 2 + 1)
    t = np.arange(n_t // 2) * (2.0 * np.pi / n_t)
    R, T = np.meshgrid(r, t, indexing="ij")
    xi = (R * np.cos(T)).ravel()
    eta = (R * np.sin(T)).ravel()
    weights = (np.outer(0.5 * rw, np.full(n_t // 2, 4.0 * np.pi / n_t)) * R).ravel()
    g = 1.0 - xi**2 - eta**2

    def tables(
        px: int, py: int, keep: int
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        idx = [(i, j) for i, j in _ritz_indices(px, py) if (i + j) % 2 == keep]
        Px = _legendre_table(xi, px + 1)
        Py = _legendre_table(eta, py + 1)
        return Px, Py, np.array([i for i, _ in idx]), np.array([j for _, j in idx])

    Px, Py, ii, jj = tables(p_x, p_y, parity)
    m0 = Px[0, ii] * Py[0, jj]
    mx = Px[1, ii] * Py[0, jj]
    my = Px[0, ii] * Py[1, jj]
    G0, Gx, Gy = g * g, -4.0 * g * xi, -4.0 * g * eta
    bend = {
        "x": Gx * m0 + G0 * mx,
        "y": Gy * m0 + G0 * my,
        "xx": (8.0 * xi**2 - 4.0 * g) * m0 + 2.0 * Gx * mx + G0 * Px[2, ii] * Py[0, jj],
        "yy": (8.0 * eta**2 - 4.0 * g) * m0 + 2.0 * Gy * my + G0 * Px[0, ii] * Py[2, jj],
        "xy": 8.0 * xi * eta * m0 + Gx * my + Gy * mx + G0 * Px[1, ii] * Py[1, jj],
    }
    Px, Py, ii, jj = tables(m_x, m_y, 1)
    n0 = Px[0, ii] * Py[0, jj]
    return _FilmBasis(
        weights=weights,
        bend=bend,
        memb_x=-2.0 * xi * n0 + g * Px[1, ii] * Py[0, jj],
        memb_y=-2.0 * eta * n0 + g * Px[0, ii] * Py[1, jj],
        xi=xi,
        eta=eta,
    )


# Points on one half of the front at which the first-growth criterion is
# evaluated (every 1 deg of the unit circle; the other half mirrors it).
_FRONT_POINTS: int = 180


@functools.lru_cache(maxsize=64)
def _front_basis(p_x: int, p_y: int, parity: int) -> tuple[np.ndarray, ...]:
    """``cos t`` and ``sin t`` of the front points, and there the factors
    ``P_i(xi) P_j(eta)`` of the deflection and in-plane trial functions of
    :func:`_clamped_film_basis`, each ``(n_functions, n_points)``."""
    t = np.arange(_FRONT_POINTS) * (np.pi / _FRONT_POINTS)
    xi, eta = np.cos(t), np.sin(t)

    def table(px: int, py: int, keep: int) -> np.ndarray:
        idx = [(i, j) for i, j in _ritz_indices(px, py) if (i + j) % 2 == keep]
        ii, jj = np.array([i for i, _ in idx]), np.array([j for _, j in idx])
        return np.asarray(
            (legendre.legvander(xi, px)[:, ii] * legendre.legvander(eta, py)[:, jj]).T
        )

    m_x = math.ceil(_MEMBRANE_DEGREE_FACTOR * p_x)
    m_y = math.ceil(_MEMBRANE_DEGREE_FACTOR * p_y)
    return xi, eta, table(p_x, p_y, parity), table(m_x, m_y, 1)


class _ContinuationError(RuntimeError):
    """Newton's method lost the post-buckled branch of the film."""


class _PostbuckledFilm:
    """A thin film clamped along an ellipse on a rigid substrate, under a
    uniform in-plane compression ``N (n_xx, n_yy, n_xy)`` (N/mm,
    compression positive), past buckling.

    The film is the thin-film model of Chai, Babcock & Knauss (1981) in two
    dimensions (Chai & Babcock 1985): a von Karman plate with bending
    stiffness ``D`` and extensional stiffness ``A`` (both in the ellipse's
    frame, x' along the semi-axis ``a``), its deflection and in-plane
    displacement zero on the front. The post-buckled state minimises the
    potential energy

        Pi = 1/2 int k.D.k - N/2 int n.(grad w grad w) + 1/2 int e.A.e,
        e = sym grad u + 1/2 grad w grad w

    over a Rayleigh-Ritz basis: the deflection basis of the buckling-onset
    solution (:func:`_clamped_ellipse_load_factor`) restricted to the
    parity of the lowest mode, so the buckling load is the same, and in-plane
    displacements ``(1 - xi^2 - eta^2) P_i P_j``. Newton's method follows
    the branch from onset; where it ends, the film snaps to the next energy
    minimum (:meth:`_state`). The energy release rate of growth of one
    semi-axis with the elliptical shape kept (Chai & Babcock 1985) is
    ``G_a = -(dPi/da) / (pi b)`` (and ``G_b`` likewise), the change of the
    film's energy per unit of new delaminated area at fixed load, from the
    explicit dependence of ``Pi`` on ``a`` at the converged state (the
    state is stationary in every Ritz coefficient).

    The front can also grow into an ellipse with turned axes. Every front
    near the ellipse ``x' = T zeta`` (``T = diag(a, b)``, ``zeta`` on the
    unit circle) that is itself an ellipse is ``T (I + dS) zeta`` with ``dS``
    symmetric, and the energy it releases per unit of new area is ``tr(G
    dS) / tr(dS)`` with the symmetric 2 x 2 matrix ``G = [[G_a, G_ab],
    [G_ab, G_b]]`` (#208). Its largest value over the fronts that do not
    heal anywhere (``dS`` positive semi-definite) is the largest eigenvalue
    of ``G``, a stretch along one direction of the unit disk
    (:meth:`largest_release_rate`). A circle has no axes: its ``G`` turns
    with the frame as a tensor, so the eigenvalue does not depend on
    ``orientation_deg`` (``max(G_a, G_b)`` does).

    These are averages over the front. The rate at one point of it, and its
    mode mix, follow from the bending moment and the membrane force the
    film carries to that point (:meth:`front_release_rates`, #230):
    averaged with the weights of the elliptical growth they give the matrix
    above, and their peak is up to three times its largest eigenvalue.
    """

    def __init__(
        self,
        D: np.ndarray,
        A: np.ndarray,
        a: float,
        b: float,
        n_xx: float,
        n_yy: float,
        n_xy: float,
    ) -> None:
        aspect = max(a, b) / min(a, b)
        p_long = min(_ELLIPSE_MAX_DEGREE, _ELLIPSE_BASE_DEGREE + 4 * math.ceil(aspect - 1.0 - 1e-9))
        p_x, p_y = (p_long, _ELLIPSE_BASE_DEGREE) if a >= b else (_ELLIPSE_BASE_DEGREE, p_long)
        self.a, self.b = a, b
        self.n = (n_xx, n_yy, n_xy)
        self.D, self.A = np.asarray(D, dtype=float), np.asarray(A, dtype=float)
        self.N_cr = math.inf
        best_mu = 0.0
        for parity in (0, 1):
            basis = _clamped_film_basis(p_x, p_y, parity)
            fields = self._fields(basis)
            K, G = self._bending_matrices(fields, basis.weights * a * b)
            m = K.shape[0]
            mu, v = scipy.linalg.eigh(G, K, subset_by_index=[m - 1, m - 1])
            if mu[0] > best_mu:
                best_mu = float(mu[0])
                self._basis, self._f, self._K, self._G = basis, fields, K, G
                self._degrees, self._parity = (p_x, p_y), parity
                self._mode = v[:, 0] / math.sqrt(best_mu)  # mode . G . mode = 1
        if best_mu <= 0.0:
            return
        self.N_cr = 1.0 / best_mu
        self._wa = self._basis.weights * a * b
        self._cx, self._cy = self._basis.memb_x / a, self._basis.memb_y / b
        self._Km = scipy.linalg.cho_factor(self._membrane_matrix())
        self._nm = self._cx.shape[0]
        # Solved states on the branch, (N, coefficients), by increasing N.
        self._states: list[tuple[float, np.ndarray]] = [(self.N_cr, np.zeros_like(self._mode))]
        self._snaps: set[float] = set()  # loads of the states it snapped to
        # Koiter's quartic coefficient of the mode: Pi = 1/2 xi^2 (N_cr - N)
        # + C4 xi^4 for w = xi * mode, which predicts the first state.
        *_, eps = self._membrane(self._mode)
        self._C4 = 0.5 * float(np.sum(eps * (self.A @ eps) * self._wa))

    def _fields(self, basis: _FilmBasis) -> dict[str, np.ndarray]:
        a, b = self.a, self.b
        f = basis.bend
        return {
            "x": f["x"] / a,
            "y": f["y"] / b,
            "xx": f["xx"] / a**2,
            "yy": f["yy"] / b**2,
            "xy": f["xy"] / (a * b),
        }

    def _bending_matrices(
        self, f: dict[str, np.ndarray], wa: np.ndarray
    ) -> tuple[np.ndarray, np.ndarray]:
        D = self.D
        n_xx, n_yy, n_xy = self.n

        def J(p: str, q: str) -> np.ndarray:
            return np.asarray((f[p] * wa) @ f[q].T)

        K = (
            D[0, 0] * J("xx", "xx")
            + D[1, 1] * J("yy", "yy")
            + D[0, 1] * (J("xx", "yy") + J("yy", "xx"))
            + 4.0 * D[2, 2] * J("xy", "xy")
            + 2.0 * D[0, 2] * (J("xx", "xy") + J("xy", "xx"))
            + 2.0 * D[1, 2] * (J("yy", "xy") + J("xy", "yy"))
        )
        G = n_xx * J("x", "x") + n_yy * J("y", "y") + n_xy * (J("x", "y") + J("y", "x"))
        return K, G

    def _membrane_matrix(self) -> np.ndarray:
        A, wa, cx, cy = self.A, self._wa, self._cx, self._cy
        xx, yy = (cx * wa) @ cx.T, (cy * wa) @ cy.T
        xy = (cx * wa) @ cy.T
        yx = xy.T
        UU = A[0, 0] * xx + A[2, 2] * yy + A[0, 2] * (xy + yx)
        VV = A[1, 1] * yy + A[2, 2] * xx + A[1, 2] * (yx + xy)
        UV = A[0, 1] * xy + A[2, 2] * yx + A[0, 2] * xx + A[1, 2] * yy
        return np.asarray(np.block([[UU, UV], [UV.T, VV]]))

    def _in_plane(self, c: np.ndarray) -> tuple[np.ndarray, ...]:
        """Slopes and their membrane strain of the deflection ``c``, and the
        coefficients of the in-plane displacements u and v."""
        wx, wy = c @ self._f["x"], c @ self._f["y"]
        ew = np.stack([0.5 * wx**2, 0.5 * wy**2, wx * wy])
        s = (self.A @ ew) * self._wa
        rhs = np.concatenate([self._cx @ s[0] + self._cy @ s[2], self._cy @ s[1] + self._cx @ s[2]])
        q = -scipy.linalg.cho_solve(self._Km, rhs)
        return wx, wy, ew, q[: self._nm], q[self._nm :]

    def _membrane(self, c: np.ndarray) -> tuple[np.ndarray, ...]:
        """Slopes, in-plane displacement gradients and membrane strain of the
        deflection ``c``, with the in-plane displacement that minimises the
        membrane energy (it is linear in the deflection's strain)."""
        wx, wy, ew, qu, qv = self._in_plane(c)
        ux, uy, vx, vy = qu @ self._cx, qu @ self._cy, qv @ self._cx, qv @ self._cy
        eps = ew + np.stack([ux, vy, uy + vx])
        return wx, wy, ux, uy, vx, vy, eps

    def _hessian(
        self, K_N: np.ndarray, wx: np.ndarray, wy: np.ndarray, Nm: np.ndarray
    ) -> np.ndarray:
        """Second derivative of the energy at the slopes ``wx``, ``wy`` and
        the membrane force ``Nm`` (times the weights): bending and prestress
        ``K_N``, the membrane force's geometric stiffness, and the membrane
        energy of the slope increments with the in-plane displacement
        condensed out."""
        A, wa, fx, fy = self.A, self._wa, self._f["x"], self._f["y"]
        cx, cy = self._cx, self._cy
        E = (fx * wx, fy * wy, fx * wy + fy * wx)
        AE = [A[i, 0] * E[0] + A[i, 1] * E[1] + A[i, 2] * E[2] for i in range(3)]
        L = np.concatenate(
            [
                cx @ (AE[0] * wa).T + cy @ (AE[2] * wa).T,
                cy @ (AE[1] * wa).T + cx @ (AE[2] * wa).T,
            ]
        )
        return np.asarray(
            K_N
            + (fx * Nm[0]) @ fx.T
            + (fy * Nm[1]) @ fy.T
            + (fx * Nm[2]) @ fy.T
            + (fy * Nm[2]) @ fx.T
            + sum((AE[i] * wa) @ E[i].T for i in range(3))
            - L.T @ scipy.linalg.cho_solve(self._Km, L)
        )

    def _curvatures(self, N: float, c: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """The energy's curvatures at the state ``c`` under the load ``N``
        (over the bending energy's, ascending: the lowest is 0 where the
        branch ends), their directions and the energy's slopes along them."""
        A, wa, fx, fy = self.A, self._wa, self._f["x"], self._f["y"]
        K_N = self._K - N * self._G
        wx, wy, *_, eps = self._membrane(c)
        Nm = (A @ eps) * wa
        grad = K_N @ c + fx @ (Nm[0] * wx + Nm[2] * wy) + fy @ (Nm[1] * wy + Nm[2] * wx)
        k, v = scipy.linalg.eigh(self._hessian(K_N, wx, wy, Nm), self._K)
        return k, v, v.T @ grad

    def _snap(self, N: float, c: np.ndarray) -> Optional[np.ndarray]:
        """The state the film snaps to at the load ``N`` just past the end
        of its branch, from the last state ``c`` on it. There the lowest
        curvature of the energy is zero, and the film moves that way,
        downhill: a push of a tenth of the state to the lower side, then
        steps that lower the energy (Newton's, with the curvatures' absolute
        values) to the next minimum. ``None`` if none is found."""
        K_N = self._K - N * self._G

        def energy(c: np.ndarray) -> float:
            *_, eps = self._membrane(c)
            return float(0.5 * c @ K_N @ c + 0.5 * np.sum(eps * (self.A @ eps) * self._wa))

        size = math.sqrt(float(c @ self._K @ c))
        push = 0.1 * size * self._curvatures(N, c)[1][:, 0]
        c = min((c + push, c - push), key=energy)
        Pi = energy(c)
        for _ in range(_NEWTON_MAX_ITER):
            k, v, g = self._curvatures(N, c)
            dc = -v @ (g / np.maximum(np.abs(k), 1e-3))
            length = math.sqrt(float(dc @ self._K @ dc))
            if length <= 1e-3 * size and k[0] > 0.0:
                break
            dc *= min(1.0, 0.25 * size / length)
            while energy(c + dc) >= Pi and length > 1e-6 * size:
                dc, length = 0.5 * dc, 0.5 * length
            c = c + dc
            Pi = energy(c)
        return self._newton(N, c, stay=_BRANCH_TOL)

    def _newton(
        self, N: float, c: np.ndarray, stay: Optional[float] = None
    ) -> Optional[np.ndarray]:
        """The post-buckled state at load ``N`` from the guess ``c``; ``None``
        if Newton's method does not converge onto a buckled state, or, with
        ``stay``, onto one within that relative distance of the guess
        (bending energy norm)."""
        guess = c

        def distance(c: np.ndarray) -> float:
            d = c - guess
            return math.sqrt(float(d @ self._K @ d) / float(c @ self._K @ c))

        A, wa, fx, fy = self.A, self._wa, self._f["x"], self._f["y"]
        K_N = self._K - N * self._G
        lu: Optional[tuple[np.ndarray, np.ndarray]] = None
        norm_prev = math.inf
        for it in range(_NEWTON_MAX_ITER if stay is None else _BRANCH_MAX_ITER):
            wx, wy, *_, eps = self._membrane(c)
            Nm = (A @ eps) * wa  # membrane force resultant (tension +) x weight
            grad = K_N @ c + fx @ (Nm[0] * wx + Nm[2] * wy) + fy @ (Nm[1] * wy + Nm[2] * wx)
            # Residual small against the bending force it balances (the step
            # test alone can stall at round-off on an ill-conditioned basis).
            norm = float(np.linalg.norm(grad))
            if it > 0 and norm <= _NEWTON_RTOL * np.linalg.norm(self._K @ c):
                break
            # The Hessian is kept while it cuts the residual at least
            # fivefold per step (such a chord step costs a tenth of a Newton
            # step), and rebuilt otherwise.
            if lu is None or norm > 0.2 * norm_prev:
                lu = scipy.linalg.lu_factor(self._hessian(K_N, wx, wy, Nm))
            norm_prev = norm
            dc = scipy.linalg.lu_solve(lu, -grad)
            c = c + dc
            if not np.all(np.isfinite(c)):
                return None
            if stay is not None and distance(c) > 3.0 * stay:
                return None  # on its way to another branch
            if np.linalg.norm(dc) <= _NEWTON_RTOL * np.linalg.norm(c):
                break
        else:
            return None
        if stay is not None and distance(c) > stay:
            return None
        # On the buckled branch the energy is below the flat film's.
        *_, eps = self._membrane(c)
        energy = 0.5 * c @ K_N @ c + 0.5 * np.sum(eps * (A @ eps) * wa)
        return c if energy < 0.0 else None

    def _state(self, N: float, stop: Optional[Callable[[float], bool]] = None) -> np.ndarray:
        """Ritz coefficients of the post-buckled state at ``N > N_cr``,
        continued from the nearest solved state below it, multiplying
        ``N - N_cr`` by at most ``_CONTINUATION_STEP`` per step, less where
        Newton fails or leaves the branch (``_BRANCH_TOL``). So the states
        are those a slowly rising load passes through, whatever the steps
        (#222): the branch from onset up to its end, and past it the one
        the film snaps to (:meth:`_snap`). ``stop`` ends the continuation at
        the first new state whose load it is true for."""
        N_from, c_from = max((s for s in self._states if s[0] <= N), key=lambda s: s[0])
        step, held = math.inf, False  # the step after a failure, kept once
        k_from: Optional[float] = None  # lowest curvature at N_from, after a failure
        while N_from < N:
            onset = N_from <= self.N_cr
            if onset:
                N_to = (1.0 + _FIRST_STEP) * self.N_cr
            else:
                N_to = self.N_cr + _CONTINUATION_STEP * (N_from - self.N_cr)
            N_to = min(N, N_to, N_from + step)
            # Koiter's amplitude from onset; past it, its scaling with
            # sqrt(N - N_cr).
            if onset:
                guess = math.sqrt((N_to - self.N_cr) / (4.0 * self._C4)) * self._mode
            else:
                guess = c_from * math.sqrt((N_to - self.N_cr) / (N_from - self.N_cr))
            c = self._newton(N_to, guess, stay=_BRANCH_TOL)
            if c is None:
                if k_from is None and not onset:
                    k_from = float(self._curvatures(N_from, c_from)[0][0])
                step, held = 0.5 * (N_to - N_from), True
                if N_to - N_from > _MIN_STEP * self.N_cr:
                    continue
                c = None if onset else self._snap(N_to, c_from)
                if c is None:
                    raise _ContinuationError(
                        "post-buckling continuation of the delaminated sublaminate failed "
                        f"at {N_to / self.N_cr:.4g} times its buckling load"
                    )
                step, held, k_from = math.inf, False, None
                self._snaps.add(N_to)
            step, held = step if held else 2.0 * step, False
            if k_from is not None:
                # The square of the lowest curvature falls linearly to 0 at
                # the end of the branch: go most of the way there.
                k = float(self._curvatures(N_to, c)[0][0])
                if 0.0 < k < k_from:
                    end = (N_to - N_from) * k**2 / (k_from**2 - k**2)
                    step = min(step, max(0.9 * end, _MIN_STEP * self.N_cr))
                k_from = k
            self._states.append((N_to, c))
            N_from, c_from = N_to, c
            if stop is not None and stop(N_to):
                break
        return c_from

    def deflection(self, c: np.ndarray, xi: np.ndarray, eta: np.ndarray) -> np.ndarray:
        """The deflection (mm) of the Ritz state ``c`` (from :meth:`_state`)
        at the points ``(xi, eta) = (x'/a, y'/b)`` of the unit disk: the
        ellipse's frame scaled by its semi-axes. Zero outside the disk;
        ``xi`` and ``eta`` broadcast together."""
        p_x, p_y = self._degrees
        idx = [(i, j) for i, j in _ritz_indices(p_x, p_y) if (i + j) % 2 == self._parity]
        ii, jj = np.array([i for i, _ in idx]), np.array([j for _, j in idx])
        X, Y = np.broadcast_arrays(np.asarray(xi, dtype=float), np.asarray(eta, dtype=float))
        x, y = X.ravel(), Y.ravel()
        g = np.clip(1.0 - x**2 - y**2, 0.0, None)
        trial = legendre.legvander(x, p_x)[:, ii] * legendre.legvander(y, p_y)[:, jj]
        return np.asarray((g * g * (trial @ np.asarray(c, dtype=float))).reshape(X.shape))

    def release_rates(self, N: float) -> tuple[float, float]:
        """``(G_a, G_b)`` (N/mm) at the load ``N`` (N/mm): the energy
        released per unit of new delaminated area when the semi-axis ``a``
        (``b``) grows, the ellipse kept. Zero up to buckling."""
        G_a, G_b, _ = self.release_rate_matrix(N)
        return G_a, G_b

    def release_rate_matrix(self, N: float) -> tuple[float, float, float]:
        """``(G_a, G_b, G_ab)`` (N/mm) at the load ``N`` (N/mm): the matrix
        of the energy released by any elliptical growth (see the class
        docstring). ``G_ab = -(dPi/dS_ab) / (2 pi a b)`` for the shear
        ``zeta -> zeta + dS_ab (eta, xi)`` of the unit disk, which adds no
        area to first order. Zero up to buckling."""
        if not N > self.N_cr:
            return 0.0, 0.0, 0.0
        a, b = self.a, self.b
        _, dPi_da, dPi_db, dPi_ds = self._energy(self._state(N), N)
        return (
            -dPi_da / (math.pi * b),
            -dPi_db / (math.pi * a),
            -dPi_ds / (2.0 * math.pi * a * b),
        )

    def largest_release_rate(self, N: float) -> tuple[float, int]:
        """The largest energy release rate (N/mm) over the directions the
        elliptical front can grow in at the load ``N`` (N/mm), the largest
        eigenvalue of :meth:`release_rate_matrix`, and the semi-axis nearer
        to that direction (0: ``a``, 1: ``b``). At or above ``max(G_a,
        G_b)``, and equal to it when ``G_ab = 0``."""
        G_a, G_b, G_ab = self.release_rate_matrix(N)
        G = 0.5 * (G_a + G_b) + math.hypot(0.5 * (G_a - G_b), G_ab)
        return G, 0 if G_a >= G_b else 1

    def front_release_rates(self, N: float) -> tuple[np.ndarray, np.ndarray]:
        """The energy release rate (N/mm) at each of the ``_FRONT_POINTS``
        points ``(a cos t, b sin t)``, ``t`` in [0, 180) deg, of the front
        at the load ``N`` (N/mm), and the share of the shearing modes in it.
        Zero up to buckling. The other half of the front mirrors this one
        (under an odd deflection the values are those of the outward lobe).

        The film is clamped there, so its deflection and in-plane
        displacement only vary across the front, and the energy it lets go
        of when the front moves is that of the edge's bending and membrane
        strain, ``G = 1/2 k.D.k + 1/2 e.A.e`` (``e`` from the flat film's
        state). The first part is that of a normal moment ``M``. The second
        is that of a normal force ``T`` with no strain along the front,
        ``1/2 T^2 / A_nn``, and a rest, the tearing mode. With
        the amplitudes ``m = +-sqrt(1/2 k.D.k)`` (positive where the moment
        opens the front) and ``p = +-sqrt(1/2 T^2 / A_nn)`` (positive where
        the film pulls inwards, as a compressed film does when it is let
        go), the opening mode is ``G_I = (m sin w - p cos w)^2``, and zero
        where the bracket is negative, the faces then being pressed
        together (Suo & Hutchinson 1990; ``w`` is
        ``_INTERFACE_PHASE_DEG``). ``G_II + G_III`` is the rest. For the
        straight-sided blister this is Hutchinson & Suo's (1992) phase
        angle."""
        if not N > self.N_cr:
            return np.zeros(_FRONT_POINTS), np.zeros(_FRONT_POINTS)
        c = self._state(N)
        xi, eta, bend, memb = _front_basis(*self._degrees, self._parity)
        # Both displacements vanish on the front, u as g (g = 1 - xi^2 -
        # eta^2) and w as g^2, so their derivatives there are those of g.
        g_n = 2.0 * np.hypot(xi / self.a, eta / self.b)  # -dg/dn, n outwards
        n_x, n_y = 2.0 * xi / self.a / g_n, 2.0 * eta / self.b / g_n
        w_nn = 2.0 * g_n**2 * (c @ bend)
        k = np.stack([n_x**2, n_y**2, 2.0 * n_x * n_y])
        bending = 0.5 * np.sum(k * (self.D @ k), axis=0) * w_nn**2
        *_, qu, qv = self._in_plane(c)
        u_n, v_n = -g_n * (qu @ memb), -g_n * (qv @ memb)
        eps = np.stack([n_x * u_n, n_y * v_n, n_y * u_n + n_x * v_n])
        Nm = self.A @ eps
        membrane = 0.5 * np.sum(eps * Nm, axis=0)
        T = n_x**2 * Nm[0] + n_y**2 * Nm[1] + 2.0 * n_x * n_y * Nm[2]
        normal = np.minimum(0.5 * T**2 / np.sum(k * (self.A @ k), axis=0), membrane)
        phase = math.radians(_INTERFACE_PHASE_DEG)
        m = self._outward(c, w_nn) * np.sqrt(bending)
        p = np.sign(T) * np.sqrt(normal)
        opening = m * math.sin(phase) - p * math.cos(phase)
        G = bending + membrane
        G_I = np.clip(opening, 0.0, None) ** 2
        with np.errstate(divide="ignore", invalid="ignore"):
            shear = np.where(G > 0.0, 1.0 - G_I / G, 0.0)
        return G, np.clip(shear, 0.0, 1.0)

    def _outward(self, c: np.ndarray, w: np.ndarray) -> np.ndarray:
        """The sign of ``w`` with the deflection ``c`` taken to bulge away
        from the substrate: the solution for ``-c`` is as good, and Newton's
        method can land on either. The larger lobe is the outward one. An
        odd deflection has one lobe each way, so of a front point and the
        opposite one, one is outward, and it is the one returned."""
        if self._parity == 1:
            return np.asarray(np.sign(np.abs(w)))
        W = self.deflection(c, self._basis.xi, self._basis.eta)
        return np.asarray(np.sign(w) * np.sign(W[np.argmax(np.abs(W))]))

    def potential_energy(self, N: float) -> float:
        """The post-buckled film's potential energy at the load ``N``
        relative to the flat film (N mm); zero up to buckling."""
        if not N > self.N_cr:
            return 0.0
        return self._energy(self._state(N), N)[0]

    def _energy(self, c: np.ndarray, N: float) -> tuple[float, float, float, float]:
        """``Pi`` and its derivatives with respect to ``a``, ``b`` and the
        shear ``S_ab`` of the unit disk at fixed fields in ``(xi, eta)``:
        there an x' derivative scales as ``1/a``, a y' derivative as ``1/b``
        and the area as ``a b``, and the shear takes ``d/dx'`` to ``d/dx' -
        S_ab (b/a) d/dy'`` and ``d/dy'`` to ``d/dy' - S_ab (a/b) d/dx'`` at
        the same area. The state is stationary in every Ritz coefficient,
        so these are the derivatives of the energy of the post-buckled
        state."""
        A, D, wa, a, b = self.A, self.D, self._wa, self.a, self.b
        n_xx, n_yy, n_xy = self.n
        wx, wy, ux, uy, vx, vy, eps = self._membrane(c)
        f = self._f
        wxx, wyy, wxy = c @ f["xx"], c @ f["yy"], c @ f["xy"]
        kappa = np.stack([wxx, wyy, 2.0 * wxy])
        M, Nm = D @ kappa, A @ eps
        prestress = n_xx * wx**2 + n_yy * wy**2 + 2.0 * n_xy * wx * wy
        density = (
            0.5 * np.sum(kappa * M, axis=0) - 0.5 * N * prestress + 0.5 * np.sum(eps * Nm, axis=0)
        )
        Pi = float(np.sum(density * wa))
        d_da = (
            -(2.0 * wxx * M[0] + 2.0 * wxy * M[2])
            + N * (n_xx * wx**2 + n_xy * wx * wy)
            - ((ux + wx**2) * Nm[0] + (vx + wx * wy) * Nm[2])
        )
        d_db = (
            -(2.0 * wyy * M[1] + 2.0 * wxy * M[2])
            + N * (n_yy * wy**2 + n_xy * wx * wy)
            - ((vy + wy**2) * Nm[1] + (uy + wx * wy) * Nm[2])
        )
        p, q = b / a, a / b
        d_ds = (
            -2.0 * (p * wxy * M[0] + q * wxy * M[1] + (p * wyy + q * wxx) * M[2])
            + N * ((p * n_xx + q * n_yy) * wx * wy + n_xy * (p * wy**2 + q * wx**2))
            - p * (uy + wx * wy) * Nm[0]
            - q * (vx + wx * wy) * Nm[1]
            - (q * (ux + wx**2) + p * (vy + wy**2)) * Nm[2]
        )
        return (
            Pi,
            Pi / a + float(np.sum(d_da * wa)) / a,
            Pi / b + float(np.sum(d_db * wa)) / b,
            float(np.sum(d_ds * wa)),
        )

    def growth_load(self, G_c: float, N_cap: float = math.inf) -> tuple[float, int]:
        """The load (N/mm) at which the :meth:`largest_release_rate`
        reaches ``G_c``, and the semi-axis nearer to the growth direction
        (0: ``a``, 1: ``b``). ``inf`` when it is above ``N_cap``; see
        :meth:`_first_load`."""
        return self._first_load(self.largest_release_rate, G_c, N_cap)

    def first_growth_load(
        self, material: OrthotropicMaterial, N_cap: float = math.inf
    ) -> tuple[float, int]:
        """The lowest load (N/mm) at which the energy release rate reaches
        the toughness at its own mode mix at some point of the front
        (:meth:`front_release_rates`, Benzeggagh-Kenane with the material's
        ``G_Ic`` and ``G_IIc``), and the index of that point. ``inf`` when
        it is above ``N_cap``; see :meth:`_first_load`."""

        def rate(N: float) -> tuple[float, int]:
            G, shear = self.front_release_rates(N)
            ratio = G / _bk_toughness(material, shear)
            i = int(np.argmax(ratio))
            return float(ratio[i]), i

        return self._first_load(rate, 1.0, N_cap)

    def _first_load(
        self, rate: Callable[[float], tuple[float, int]], threshold: float, N_cap: float
    ) -> tuple[float, int]:
        """The lowest load (N/mm) at which ``rate(N)[0]``, an energy release
        rate or one over a toughness, reaches ``threshold``, and
        ``rate(N)[1]`` there. The continuation stops at
        ``_MAX_POSTBUCKLING_RATIO`` times the buckling load, or below it if
        Newton's method loses the branch; above that the energy release
        rate is continued with the straight-sided blister's shape
        ``(N - N_cr)(N + 3 N_cr)``, scaled to match at the last state.
        ``inf`` when the load is above ``N_cap`` (it is then not solved
        for)."""
        if not (math.isfinite(self.N_cr) and N_cap > self.N_cr):
            return math.inf, 0
        r_cap = N_cap / self.N_cr

        def f(N: float) -> tuple[float, int]:
            G, axis = rate(N)
            return math.sqrt(max(G, 0.0)) - math.sqrt(threshold), axis

        def strip_continuation(r_last: float, f_last: float, axis: int) -> tuple[float, int]:
            G_last = (f_last + math.sqrt(threshold)) ** 2
            q = threshold / G_last * (r_last - 1.0) * (r_last + 3.0)
            r = -1.0 + math.sqrt(4.0 + q)
            return (r * self.N_cr if r <= r_cap else math.inf), axis

        lo, f_lo, axis_lo = 1.0, -math.sqrt(threshold), 0
        hi = min(1.0 + _FIRST_STEP, r_cap)
        while True:
            lost = False
            try:
                self._state(hi * self.N_cr, stop=lambda N: f(N)[0] >= 0.0)
            except _ContinuationError:
                lost = True
            # Every state solved on the way: G jumps where the film snaps, so
            # it can reach threshold, or pass it and drop, between lo and hi.
            f_hi, axis = f_lo, axis_lo
            for N, _ in sorted(self._states, key=lambda state: state[0]):
                if not lo * self.N_cr < N <= hi * self.N_cr:
                    continue
                f_hi, axis = f(N)
                if f_hi >= 0.0:
                    if N in self._snaps:
                        return N, axis  # G passes threshold in the jump
                    hi = N / self.N_cr
                    break
                lo, f_lo, axis_lo = N / self.N_cr, f_hi, axis
            if f_hi >= 0.0:
                break
            if lost:
                if lo <= 1.0:
                    raise _ContinuationError("post-buckling continuation failed at onset")
                return strip_continuation(lo, f_lo, axis_lo)
            if hi >= r_cap:
                return math.inf, axis
            if hi >= _MAX_POSTBUCKLING_RATIO:
                return strip_continuation(lo, f_lo, axis_lo)
            hi = min(_MAX_POSTBUCKLING_RATIO, r_cap, 1.0 + _CONTINUATION_STEP * (hi - 1.0))
        # Illinois regula falsi on sqrt(G) - sqrt(threshold), bracketed.
        side = 0
        for _ in range(100):
            if hi - lo <= 1e-12 * hi:
                break
            r = hi - f_hi * (hi - lo) / (f_hi - f_lo)
            try:
                f_r, axis_r = f(r * self.N_cr)
            except _ContinuationError:
                break  # lost between two solved states: the upper one
            if f_r > 0.0:
                hi, f_hi, axis = r, f_r, axis_r
                if side == 1:
                    f_lo *= 0.5
                side = 1
            else:
                lo, f_lo = r, f_r
                if side == -1:
                    f_hi *= 0.5
                side = -1
            if abs(f_r) <= 1e-7 * math.sqrt(threshold):
                hi, axis = r, axis_r
                break
        return hi * self.N_cr, axis


def _strip_release_rate(sigma: float, sigma_c: float, E_f: float, h: float) -> float:
    """Energy release rate (N/mm) of the straight-sided (1D) thin-film
    blister with clamped edges (Chai, Babcock & Knauss 1981; Hutchinson &
    Suo 1992): ``h / (2 E_f) (sigma - sigma_c)(sigma + 3 sigma_c)`` at film
    stress ``sigma`` above the buckling stress ``sigma_c`` (MPa), zero
    below. The growth law before the 2D blister; kept as a reference."""
    if sigma <= sigma_c:
        return 0.0
    return h / (2.0 * E_f) * (sigma - sigma_c) * (sigma + 3.0 * sigma_c)


def _strip_growth_film_stress(sigma_c: float, E_f: float, G_c: float, h: float) -> float:
    """Film stress (MPa) at which :func:`_strip_release_rate` reaches
    ``G_c``: ``-sigma_c + sqrt(4 sigma_c^2 + 2 E_f G_c / h)``."""
    return -sigma_c + math.sqrt(4.0 * sigma_c**2 + 2.0 * E_f * G_c / h)


@dataclass(frozen=True)
class _GrowthTerms:
    """What :func:`sublaminate_growth_stress` needs besides the 2D solve.
    ``N_cr`` is the buckling load (N/mm) and ``k`` the film stress per unit
    laminate stress, both along the panel axis ``axis`` the film is more
    compressed along; ``h`` the film thickness (mm); ``ratio`` and
    ``shear`` the film compression along the other axis and its shear over
    ``k``; ``film_load`` the unit film load in the ellipse's frame; and
    ``E_film`` the modulus (MPa) with which ``sigma^2 / (2 E_film)`` is the
    strain energy density of the film stress ``sigma (1, ratio, shear)``
    (its uniaxial modulus when the last two are 0)."""

    interface_index: int
    N_cr: float
    h: float
    k: float
    E_film: float
    axis: str = "x"
    ratio: float = 0.0
    shear: float = 0.0
    film_load: tuple[float, float, float] = (1.0, 0.0, 0.0)


# Below the lowest first-growth stress over the straight-sided blister's growth
# stress of the same film: 0.556 over the 2,483 films of 64 measured coupons
# and 66 IM7/8552, AS4/3501-6, T700/2510 and T800S/3900-2B panels at 1.5-35 J.
_FIRST_GROWTH_BOUND: float = 0.45


def _growth_terms(
    lam: Laminate,
    ellipse: DelaminationEllipse,
    boundary: BoundaryKind,
    loading: LoadingMode = "compression",
    transverse_stress_ratio: float = 0.0,
) -> _GrowthTerms:
    """:class:`_GrowthTerms` along the load ray. ``N_cr = inf`` and ``k =
    nan`` (no growth) when the film is in tension along both axes or
    degenerate."""
    i = ellipse.interface_index
    sub_layup, sub_thicknesses = _thinner_sublaminate(lam, i)
    h = float(sum(sub_thicknesses))
    N_cr = sublaminate_buckling_load(
        lam,
        ellipse,
        boundary=boundary,
        loading=loading,
        transverse_stress_ratio=transverse_stress_ratio,
    )
    film = _sublaminate_film(lam, ellipse)
    if film is None or h <= 0 or not math.isfinite(N_cr) or N_cr <= 0:
        return _GrowthTerms(i, math.inf, h, math.nan, math.nan)
    load = _film_load(
        _film_compression_per_unit_load(lam, i, loading, transverse_stress_ratio), film[4]
    )
    assert load is not None  # N_cr is finite
    n = np.array(load.unit)
    E_film = 1.0 / (float(n @ np.linalg.solve(film[1], n)) * h)
    return _GrowthTerms(i, N_cr, h, load.k, E_film, load.axis, load.ratio, load.shear, load.unit)


def _growth_stress_lower_bound(terms: _GrowthTerms, G_c: float) -> float:
    """A lower bound on the laminate growth stress (MPa) of
    :func:`sublaminate_growth_stress`, used to skip interfaces that cannot
    be the weakest: the straight-sided blister's growth stress at the same
    buckling stress and the same strain energy per area of the flat film
    (``E_film``). The strip lets go of all of that energy far above onset;
    the 2D blister keeps some of it, as stiffening across its deflection
    holds it down. Not proven: checked against the full solutions."""
    if not (math.isfinite(terms.k) and terms.k > 0):
        return math.inf
    sigma_c = terms.N_cr / terms.h
    return _strip_growth_film_stress(sigma_c, terms.E_film, G_c, terms.h) / terms.k


_SHARED_FILMS: ContextVar[Optional[dict[tuple, _PostbuckledFilm]]] = ContextVar(
    "_SHARED_FILMS", default=None
)


@contextmanager
def _shared_films() -> Iterator[None]:
    """Within it, a first-growth solve starts from the film that the growth
    solve before it followed, which takes a fraction of the time. The growth
    solve always starts a new film. Not on by default: a first-growth stress
    moves by up to about 1e-7 of itself with the states the film holds, so
    calls would depend on the calls before them."""
    token = _SHARED_FILMS.set({})
    try:
        yield
    finally:
        _SHARED_FILMS.reset(token)


def _first_growth_lower_bound(terms: _GrowthTerms, material: OrthotropicMaterial) -> float:
    """A lower bound on the :func:`first_growth_stress` (MPa) used to skip
    interfaces: buckling onset (nothing grows below it), or
    ``_FIRST_GROWTH_BOUND`` times :func:`_growth_stress_lower_bound` where
    that is higher. The factor is not proven: checked against the full
    solutions."""
    if not (math.isfinite(terms.k) and terms.k > 0):
        return math.inf
    strip = _growth_stress_lower_bound(terms, mixed_mode_toughness(material))
    return max(_onset_stress(terms), _FIRST_GROWTH_BOUND * strip)


def _growth_film(
    lam: Laminate, ellipse: DelaminationEllipse, terms: _GrowthTerms, reuse: bool = False
) -> _PostbuckledFilm:
    """The post-buckled film whose growth :func:`_growth_from_terms` solves,
    under the unit film load of ``terms`` (1 along ``terms.axis``; at the
    laminate stress ``sigma`` the film force is ``sigma * k * h``).
    ``terms.N_cr`` must be finite. ``reuse`` takes the film of an earlier
    call within :func:`_shared_films`, with the states it holds."""
    film_terms = _sublaminate_film(lam, ellipse)
    assert film_terms is not None  # N_cr is finite
    D_star, A_sub, a, b, _ = film_terms
    films = _SHARED_FILMS.get()
    key = (D_star.tobytes(), A_sub.tobytes(), a, b, terms.film_load)
    if reuse and films is not None and key in films:
        return films[key]
    film = _PostbuckledFilm(D_star, A_sub, a, b, *terms.film_load)
    if films is not None:
        films[key] = film
    return film


def _growth_from_terms(
    lam: Laminate,
    ellipse: DelaminationEllipse,
    terms: _GrowthTerms,
    cap_MPa: float = math.inf,
) -> SublaminateGrowth:
    """:func:`sublaminate_growth_stress` from its :class:`_GrowthTerms`.
    A growth stress above ``cap_MPa`` is not solved for: it is ``inf``."""
    i, N_cr, h, k = terms.interface_index, terms.N_cr, terms.h, terms.k
    if not math.isfinite(k):
        return SublaminateGrowth(i, N_cr, math.inf, math.inf, math.inf)
    film = _growth_film(lam, ellipse, terms)
    N_g, axis = film.growth_load(mixed_mode_toughness(lam.material), N_cap=cap_MPa * k * h)
    sigma_g = N_g / h
    return SublaminateGrowth(
        interface_index=i,
        buckling_load_N_per_mm=N_cr,
        film_buckling_stress_MPa=N_cr / h,
        film_growth_stress_MPa=sigma_g,
        growth_stress_MPa=sigma_g / k,
        growth_axis=("major", "minor")[axis] if math.isfinite(sigma_g) else None,
        film_stress_axis=terms.axis,
        film_stress_ratio=terms.ratio,
        film_shear_ratio=terms.shear,
    )


def sublaminate_growth_stress(
    lam: Laminate,
    ellipse: DelaminationEllipse,
    boundary: BoundaryKind = "simply_supported",
    *,
    loading: LoadingMode = "compression",
    transverse_stress_ratio: float = 0.0,
) -> SublaminateGrowth:
    """Far-field compressive stress at which a delamination grows (MPa).

    The thinner sublaminate over the delamination buckles at the film
    stress ``sigma_c = N_cr / h`` (:func:`sublaminate_buckling_load`), and
    keeps carrying load after buckling. Past buckling it is a 2D blister: a
    thin film clamped along the elliptical front on a rigid substrate
    (Chai, Babcock & Knauss 1981; Chai & Babcock 1985), whose post-buckled
    state comes from a nonlinear (von Karman) Rayleigh-Ritz solution with
    the onset basis (:class:`_PostbuckledFilm`): the reduced bending
    stiffness ``D*`` and the extensional stiffness ``A`` of the
    sublaminate, in the ellipse's frame, under the uniform film stress that
    the laminate's strain puts in it. The delamination grows when the
    energy released per unit of new delaminated area, as the elliptical front grows into a
    larger ellipse, reaches the mixed-mode toughness ``G_c``
    (:func:`mixed_mode_toughness`) in any direction: the largest eigenvalue
    of the matrix of ``G_a`` (``major_mm`` grows), ``G_b`` (``minor_mm``)
    and the cross term ``G_ab``, so a circle's growth stress does not
    depend on ``orientation_deg`` (#208). ``G`` is zero at
    buckling and rises with the film stress; for an isotropic circle under
    equibiaxial compression it is Hutchinson & Suo's (1992) circular
    blister, ``G / G_0 = c_1 (1 - (sigma_c/sigma)^2)`` with ``c_1 = 1 /
    (1 + 0.9021 (1 - nu))`` near onset, and the exact axisymmetric
    solution above it. It is below the straight-sided strip's
    ``h / (2 E) (sigma - sigma_c)(sigma + 3 sigma_c)`` at the same
    ``sigma_c``: the film stretches across the load as it deflects.

    Film and laminate share the far-field strain: under a uniaxial
    laminate stress ``sigma_x`` (strains from the laminate's extensional
    compliance) the film x-stress is ``k * sigma_x`` with
    ``k = A_sub[0, :] . a*[:, 0] / h``, its y-stress and shear follow from
    the other rows of ``A_sub`` (:func:`_film_compression_per_unit_load`,
    #209), and the laminate stress at growth is ``sigma_g / k``.

    The thin-film model assumes the sublaminate is thin compared with the
    rest of the laminate; it is least accurate for sublaminates near the
    mid-plane.

    **Biaxial load** (``loading`` and ``transverse_stress_ratio``, keyword
    only; experimental and not validated, issue #115): the far-field load
    is the ray ``(sigma_x, sigma_y) = lambda (s, s beta)``, ``s = -1`` for
    ``"compression"`` and ``+1`` for ``"tension"``. The film stress is that
    of the biaxial strain, so at a fixed axial film stress lateral
    compression lowers the growth stress and lateral tension raises it.
    ``growth_stress_MPa`` is
    ``|sigma_x|`` at growth, the film fields are along the axis the film is
    more compressed along (``film_stress_axis``, with
    ``film_stress_ratio``), and a film in tension along both axes does not
    buckle (``inf``): under ``loading="tension"`` only a laterally
    compressed film (``beta < 0``) can grow.

    Returns a :class:`SublaminateGrowth` with ``growth_stress_MPa = inf``
    when the sublaminate is degenerate (no plies, zero-area ellipse).
    """
    terms = _growth_terms(lam, ellipse, boundary, loading, transverse_stress_ratio)
    return _growth_from_terms(lam, ellipse, terms)


def first_growth_stress(
    lam: Laminate,
    ellipse: DelaminationEllipse,
    *,
    loading: LoadingMode = "compression",
    transverse_stress_ratio: float = 0.0,
) -> FirstGrowth:
    """Far-field stress at which a delamination starts to grow somewhere on
    its front (MPa, issue #230).

    The same post-buckled film as :func:`sublaminate_growth_stress`, with
    another criterion. That one asks when the whole elliptical front can
    move, from the average of the energy release rate over it; this one when
    the first point of it does: the rate there, from the moment and force
    the film's edge carries (:meth:`_PostbuckledFilm.front_release_rates`),
    reaches the Benzeggagh-Kenane toughness at that point's own mode mix.
    Nothing in it is fitted. Over the delaminations of 130 damaged panels
    the lowest first-growth stress is 0.55 to 0.91 times the lowest stress
    of :func:`sublaminate_growth_stress`. (For one film it can be the
    higher one, where the rate hardly varies along the front.)

    On 18 specimens with one planted delamination it is 1.45 times the
    measured growth stress (1.14 to 1.87), against 2.07 for the front
    average (``validation/growth``). So a delamination may start to grow at
    0.53 to 0.88 of this stress (``FIRST_GROWTH_TESTED_RANGE``).

    It is **not a strength**: 19 of 64 measured impact coupons carried more,
    up to 1.5 times it, before they failed. A film a few plies deep that
    starts to peel leaves the rest of a thick laminate its load.

    ``loading`` and ``transverse_stress_ratio`` (keyword only) are the load
    ray of :func:`sublaminate_growth_stress`.
    """
    terms = _growth_terms(lam, ellipse, "simply_supported", loading, transverse_stress_ratio)
    return _first_growth_from_terms(lam, ellipse, terms)


def _first_growth_from_terms(
    lam: Laminate,
    ellipse: DelaminationEllipse,
    terms: _GrowthTerms,
    cap_MPa: float = math.inf,
) -> FirstGrowth:
    """:func:`first_growth_stress` from its :class:`_GrowthTerms`; ``inf``
    above ``cap_MPa``."""
    i, h, k = terms.interface_index, terms.h, terms.k
    if not math.isfinite(k):
        return FirstGrowth(i, math.inf, math.inf)
    film = _growth_film(lam, ellipse, terms, reuse=True)
    N, point = film.first_growth_load(lam.material, N_cap=cap_MPa * k * h)
    if not math.isfinite(N):
        return FirstGrowth(i, math.inf, math.inf)
    t = math.pi * point / _FRONT_POINTS
    angle = ellipse.orientation_deg + math.degrees(
        math.atan2(film.b * math.sin(t), film.a * math.cos(t))
    )
    N_solved = min(N, max(s[0] for s in film._states))  # past the continuation: its last state
    shear = float(film.front_release_rates(N_solved)[1][point])
    return FirstGrowth(
        interface_index=i,
        stress_MPa=N / h / k,
        film_stress_MPa=N / h,
        front_angle_deg=90.0 - (90.0 - angle) % 180.0,
        shear_fraction=shear,
    )


def weakest_first_growth(
    lam: Laminate,
    damage: DamageState,
    *,
    loading: LoadingMode = "compression",
    transverse_stress_ratio: float = 0.0,
) -> Optional[FirstGrowth]:
    """The delamination that starts to grow at the lowest far-field stress:
    the minimum of :func:`first_growth_stress` over the largest ellipse at
    each delaminated interface (lowest interface index on a tie). ``None``
    when there are no delaminations or none of them can grow under the load.

    Interfaces are taken in order of a lower bound on that stress
    (:func:`_first_growth_lower_bound`); those whose bound is above the
    lowest found are not solved.
    """
    largest: dict[int, DelaminationEllipse] = {}
    for e in damage.delaminations:
        current = largest.get(e.interface_index)
        if current is None or e.area_mm2 > current.area_mm2:
            largest[e.interface_index] = e
    terms = {
        i: _growth_terms(lam, largest[i], "simply_supported", loading, transverse_stress_ratio)
        for i in sorted(largest)
    }
    bound = {i: _first_growth_lower_bound(terms[i], lam.material) for i in terms}
    best: Optional[FirstGrowth] = None
    for i in sorted(terms, key=lambda i: (bound[i], i)):
        cap = math.inf if best is None else best.stress_MPa
        if not bound[i] <= cap or math.isinf(bound[i]):
            break
        g = _first_growth_from_terms(lam, largest[i], terms[i], cap_MPa=cap)
        if math.isfinite(g.stress_MPa) and (
            best is None or (g.stress_MPa, i) < (best.stress_MPa, best.interface_index)
        ):
            best = g
    return best


def weakest_sublaminate_growth(
    lam: Laminate,
    damage: DamageState,
    boundary: BoundaryKind = "simply_supported",
    *,
    loading: LoadingMode = "compression",
    transverse_stress_ratio: float = 0.0,
) -> Optional[SublaminateGrowth]:
    """The delamination that grows at the lowest far-field stress.

    Evaluates :func:`sublaminate_growth_stress` for the largest ellipse at
    each delaminated interface and returns the minimum (lowest interface
    index on a tie). ``None`` when there are no delaminations. Interfaces
    are taken in order of a lower bound on their growth stress
    (:func:`_growth_stress_lower_bound`), and those whose bound is above
    the lowest growth stress found are not solved; nor is the growth
    stress of one past the lowest found so far.

    ``loading`` and ``transverse_stress_ratio`` (keyword only) are the load
    ray of :func:`sublaminate_growth_stress`. Under a biaxial load the
    interfaces whose bound or whose buckling onset is not above the lowest
    growth stress are solved in full (see :func:`_weakest_biaxial_growth`),
    so the result is exactly the minimum over them.
    """
    uniaxial = _is_uniaxial_compression(loading, transverse_stress_ratio)
    largest: dict[int, DelaminationEllipse] = {}
    for e in damage.delaminations:
        current = largest.get(e.interface_index)
        if current is None or e.area_mm2 > current.area_mm2:
            largest[e.interface_index] = e
    if not largest:
        return None
    G_c = mixed_mode_toughness(lam.material)
    if not uniaxial:
        return _weakest_biaxial_growth(lam, largest, boundary, loading, transverse_stress_ratio)
    terms = {i: _growth_terms(lam, largest[i], boundary) for i in sorted(largest)}
    order = sorted(terms, key=lambda i: (_growth_stress_lower_bound(terms[i], G_c), i))
    best: Optional[SublaminateGrowth] = None
    for i in order:
        if best is not None and _growth_stress_lower_bound(terms[i], G_c) > best.growth_stress_MPa:
            break
        cap = best.growth_stress_MPa if best is not None else math.inf
        g = _growth_from_terms(lam, largest[i], terms[i], cap_MPa=cap)
        if best is None or (g.growth_stress_MPa, i) < (
            best.growth_stress_MPa,
            best.interface_index,
        ):
            best = g
    return best


def _onset_stress(terms: _GrowthTerms) -> float:
    """``|sigma_x|`` (MPa) at which the sublaminate of ``terms`` buckles: a
    lower bound on its growth stress at any load (``G = 0`` up to
    buckling)."""
    if not (math.isfinite(terms.k) and terms.k > 0):
        return math.inf
    return terms.N_cr / (terms.k * terms.h)


def _weakest_biaxial_growth(
    lam: Laminate,
    largest: dict[int, DelaminationEllipse],
    boundary: BoundaryKind,
    loading: LoadingMode,
    transverse_stress_ratio: float,
) -> SublaminateGrowth:
    """:func:`weakest_sublaminate_growth` under a biaxial load: interfaces
    in order of :func:`_growth_stress_lower_bound`, skipped when it or their
    buckling onset is above the lowest growth stress found, and otherwise
    solved in full, not only up to that stress, so the result is exactly
    the minimum over the interfaces of :func:`sublaminate_growth_stress`."""
    G_c = mixed_mode_toughness(lam.material)
    terms = {
        i: _growth_terms(lam, largest[i], boundary, loading, transverse_stress_ratio)
        for i in sorted(largest)
    }
    order = sorted(terms, key=lambda i: (_growth_stress_lower_bound(terms[i], G_c), i))
    best: Optional[SublaminateGrowth] = None
    for i in order:
        if best is not None and best.growth_stress_MPa < max(
            _onset_stress(terms[i]), _growth_stress_lower_bound(terms[i], G_c)
        ):
            continue
        g = _growth_from_terms(lam, largest[i], terms[i])
        if best is None or (g.growth_stress_MPa, i) < (
            best.growth_stress_MPa,
            best.interface_index,
        ):
            best = g
    assert best is not None
    return best


def semi_analytical_cai(
    lam: Laminate,
    damage: DamageState,
    sigma_pristine_MPa: float,
    A_ref_mm2: float = SOUTIS_REFERENCE_AREA_MM2,
    boundary: BoundaryKind = "simply_supported",
    *,
    transverse_stress_ratio: float = 0.0,
    law_area_mm2: Optional[float] = None,
) -> SemiAnalyticalResult:
    """Semi-analytical compression-after-impact residual strength (MPa).

    Takes the minimum of:
      (a) Soutis empirical knockdown at total DPA, and
      (b) the far-field stress at which the weakest delamination grows by
          sublaminate buckling (:func:`weakest_sublaminate_growth`).

    Sublaminate buckling onset alone is not used: a buckled sublaminate
    keeps carrying load until its delamination grows. At the governing
    interface the film buckling stress is typically 20-430 MPa (IM7/8552
    150 x 100 mm panels at 10-30 J).

    Because of (b), the returned residual stress is always less-than-or-equal
    to the empirical-tier result on the same input — so the resulting
    ``knockdown`` (as computed downstream by ``BvidAnalysis.run()``) is
    guaranteed to be less-than-or-equal to the ``empirical`` tier's (with
    the default ``A_ref_mm2``, which is what both tiers use).

    Parameters
    ----------
    lam : Laminate
        The laminate.
    damage : DamageState
        Damage in the panel frame.
    sigma_pristine_MPa : float
        Unnotched compressive strength (MPa) the Soutis knockdown scales.
    A_ref_mm2 : float
        Reference area of the Soutis knockdown, default
        ``SOUTIS_REFERENCE_AREA_MM2`` (15,000 mm², the coupon ``soutis_k_s``
        is calibrated on).
    boundary : BoundaryKind
        Panel edge condition (``"simply_supported"``, ``"clamped"`` or
        ``"free"``); ``BvidAnalysis`` passes ``panel.boundary``. Validated,
        but it does not change the result: the sublaminate is clamped by
        the delamination front whatever the panel's edges (#132; it used
        to scale the sublaminate buckling load by 1.9 or 0.5).
    transverse_stress_ratio : float
        Keyword only; experimental and not validated (issue #115). The
        load ray ``(sigma_x, sigma_y) = lambda (-1, -beta)``: the growth
        stress is that of the biaxial load
        (:func:`weakest_sublaminate_growth`), the Soutis bound is the
        homothetic one of the empirical tier (its knockdown on
        ``sigma_pristine_MPa``, which is then the pristine strength along
        the ray), so the result stays at or below the empirical tier's.
        ``0.0``: the uniaxial code unchanged.
    law_area_mm2 : float, optional
        Keyword only; matters for thick layers of same-angle plies alone.
        The area of the impact that ``damage`` is predicted from, without
        their factor, for the Soutis bound
        (:func:`~bvidfe.failure.soutis_openhole.soutis_damage_area_mm2`);
        ``None`` for a measured damage state.

    Returns
    -------
    SemiAnalyticalResult
        Structured result with ``residual_strength_MPa``,
        ``critical_interface_index``, and ``critical_buckling_load_N``.
        If the damage state is empty, ``residual_strength_MPa`` equals
        ``sigma_pristine_MPa`` and the two interface fields are ``None``.

    Examples
    --------
    >>> from bvidfe import MATERIAL_LIBRARY, load_cscan_json
    >>> from bvidfe.core.laminate import Laminate
    >>> lam = Laminate(MATERIAL_LIBRARY["IM7/8552"], [0, 45, -45, 90, 90, -45, 45, 0], 0.152)
    >>> r = semi_analytical_cai(lam, load_cscan_json("examples/sample_cscan.json"), 601.3)
    >>> round(r.residual_strength_MPa), r.critical_interface_index
    (266, 4)
    """
    if not damage.delaminations:
        return SemiAnalyticalResult(
            residual_strength_MPa=sigma_pristine_MPa,
            critical_interface_index=None,
            critical_buckling_load_N=None,
        )

    # Soutis bound
    dpa = soutis_damage_area_mm2(lam, damage, law_area_mm2)
    sigma_soutis = soutis_cai(lam.material, dpa, A_ref_mm2, sigma_pristine_MPa)

    # Delamination growth bound (damage.delaminations is non-empty here)
    if transverse_stress_ratio == 0:
        weakest = weakest_sublaminate_growth(lam, damage, boundary=boundary)
    else:
        weakest = weakest_sublaminate_growth(
            lam, damage, boundary=boundary, transverse_stress_ratio=transverse_stress_ratio
        )
    assert weakest is not None
    N_cr = weakest.buckling_load_N_per_mm
    return SemiAnalyticalResult(
        residual_strength_MPa=float(min(sigma_soutis, weakest.growth_stress_MPa)),
        critical_interface_index=weakest.interface_index,
        critical_buckling_load_N=N_cr if math.isfinite(N_cr) else None,
        growth=(
            weakest
            if transverse_stress_ratio != 0 and math.isfinite(weakest.growth_stress_MPa)
            else None
        ),
    )


def semi_analytical_tai(
    lam: Laminate,
    damage: DamageState,
    sigma_pristine_MPa: float,
    panel_width_mm: Optional[float] = None,
    *,
    boundary: BoundaryKind = "simply_supported",
    transverse_stress_ratio: float = 0.0,
    impact_energy_J: Optional[float] = None,
) -> float:
    """Semi-analytical tension-after-impact residual strength.

    Delegates to the empirical tier's equivalent open hole for the fibre
    damage (:func:`~bvidfe.failure.soutis_openhole.fibre_damage_tai`) on a
    panel ``panel_width_mm`` wide across the load (``None``: infinite
    plate). A cohesive-zone notch model with in-situ ply strength is not
    implemented. ``impact_energy_J`` (keyword only) is the energy of the
    impact that ``damage`` is predicted from, which sizes the hole; without
    it the state's dent depth does
    (:func:`~bvidfe.failure.soutis_openhole.tai_hole`).

    ``transverse_stress_ratio`` (keyword only; experimental and not
    validated, issue #115) loads the panel along ``(sigma_x, sigma_y) =
    lambda (1, beta)``: the hole model takes the Lekhnitskii factor of the
    empirical tier, and a laterally compressed film (``beta < 0``) can
    buckle and grow its delamination, so the result is the lower of the
    two (:func:`_semi_analytical_tai_result`); for ``beta > 0`` every film
    is in tension and it is the empirical tier's. ``boundary`` is
    validated only, as in :func:`semi_analytical_cai`.
    """
    if transverse_stress_ratio == 0:
        Kt_inf = lekhnitskii_kt_infinity(lam)
        return fibre_damage_tai(
            lam.material,
            damage,
            sigma_pristine_MPa,
            Kt_inf,
            panel_width_mm,
            **_tai_hole_inputs(lam, impact_energy_J),
        )
    return _semi_analytical_tai_result(
        lam,
        damage,
        sigma_pristine_MPa,
        panel_width_mm,
        boundary=boundary,
        transverse_stress_ratio=transverse_stress_ratio,
        impact_energy_J=impact_energy_J,
    ).residual_strength_MPa


def _tai_hole_inputs(lam: Laminate, impact_energy_J: Optional[float]) -> dict:
    """Keyword arguments that size the TAI hole from an impact energy
    (``tai_hole``): the energy and the laminate thickness, or none."""
    if impact_energy_J is None:
        return {}
    return {"impact_energy_J": impact_energy_J, "thickness_mm": lam.thickness_mm}


def _semi_analytical_tai_result(
    lam: Laminate,
    damage: DamageState,
    sigma_pristine_MPa: float,
    panel_width_mm: Optional[float],
    *,
    boundary: BoundaryKind,
    transverse_stress_ratio: float,
    impact_energy_J: Optional[float] = None,
) -> SemiAnalyticalResult:
    """Biaxial :func:`semi_analytical_tai` (``transverse_stress_ratio !=
    0``) with the growing interface: ``min(fibre_damage_tai(..., beta),
    growth stress)``. The interface fields are ``None`` unless a
    delamination grows (a film is compressed along some axis)."""
    require_choice(boundary, _BOUNDARY_BUCKLING_FACTOR, "boundary")
    Kt_inf = lekhnitskii_kt_infinity(lam)
    sigma_hole = fibre_damage_tai(
        lam.material,
        damage,
        sigma_pristine_MPa,
        Kt_inf,
        panel_width_mm,
        transverse_stress_ratio=transverse_stress_ratio,
        laminate=lam,
        **_tai_hole_inputs(lam, impact_energy_J),
    )
    weakest = weakest_sublaminate_growth(
        lam,
        damage,
        boundary=boundary,
        loading="tension",
        transverse_stress_ratio=transverse_stress_ratio,
    )
    if weakest is None or not math.isfinite(weakest.growth_stress_MPa):
        return SemiAnalyticalResult(residual_strength_MPa=sigma_hole)
    N_cr = weakest.buckling_load_N_per_mm
    return SemiAnalyticalResult(
        residual_strength_MPa=float(min(sigma_hole, weakest.growth_stress_MPa)),
        critical_interface_index=weakest.interface_index,
        critical_buckling_load_N=N_cr if math.isfinite(N_cr) else None,
        growth=weakest,
    )
