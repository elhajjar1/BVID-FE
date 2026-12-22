"""BVID damage state: per-interface elliptical delaminations + dent + fiber-break core."""

from __future__ import annotations

import math
import numbers
from dataclasses import dataclass, field
from typing import List, Tuple

import numpy as np
from shapely.geometry import Polygon, box
from shapely.ops import unary_union

from bvidfe._validation import (
    require_finite,
    require_non_negative,
    require_positive,
    require_xy,
    store_builtin_numbers,
)


def _ellipse_polygon(e: "DelaminationEllipse", n_pts: int = 72) -> Polygon:
    """Approximate the ellipse footprint as a polygon in the panel frame."""
    theta = np.linspace(0.0, 2.0 * np.pi, n_pts, endpoint=False)
    c = math.cos(math.radians(e.orientation_deg))
    s = math.sin(math.radians(e.orientation_deg))
    x = e.major_mm * np.cos(theta)
    y = e.minor_mm * np.sin(theta)
    xr = c * x - s * y + e.centroid_mm[0]
    yr = s * x + c * y + e.centroid_mm[1]
    return Polygon(zip(xr.tolist(), yr.tolist()))


def ellipse_half_extents_mm(major_mm, minor_mm, orientation_deg):
    """Half-widths ``(ex, ey)`` of the axis-aligned bounding box of an
    ellipse with semi-axes ``major_mm`` / ``minor_mm`` whose major axis is
    rotated ``orientation_deg`` from the panel x axis:

        ex = hypot(major * cos(theta), minor * sin(theta))
        ey = hypot(major * sin(theta), minor * cos(theta))

    Accepts scalars or NumPy arrays (element-wise). This is the one place
    that defines the ellipse's x / y extents, shared by the peanut template
    (``impact.shape_templates``), the TAI damage width
    (``failure.soutis_openhole.transverse_damage_width_mm``) and the
    sublaminate buckling rectangle (``analysis.semi_analytical``), so the
    same ellipse feeds every tier the same footprint.
    """
    theta = np.radians(orientation_deg)
    cos_t, sin_t = np.cos(theta), np.sin(theta)
    ex = np.hypot(major_mm * cos_t, minor_mm * sin_t)
    ey = np.hypot(major_mm * sin_t, minor_mm * cos_t)
    return ex, ey


@dataclass
class DelaminationEllipse:
    """A single delamination at a specific ply interface, in the panel XY frame.

    Attributes
    ----------
    interface_index : int
        Interface between plies ``interface_index`` and ``interface_index + 1``
        (0-based, in ``layup_deg`` order); ``>= 0``. ``AnalysisConfig``
        rejects an index past the last interface of its layup.
    centroid_mm : tuple of float
        Ellipse centre ``(x, y)`` in mm, in the frame of the panel analysed
        (``0 <= x <= Lx_mm``, x the load direction).
    major_mm, minor_mm : float
        Semi-axes in mm (``> 0``); ``area_mm2 = pi * major_mm * minor_mm``.
    orientation_deg : float
        Angle of the ``major_mm`` axis from the panel x axis, counterclockwise.

    Raises ``ValueError`` for a non-positive semi-axis or a negative
    ``interface_index``.
    """

    interface_index: int
    centroid_mm: Tuple[float, float]
    major_mm: float
    minor_mm: float
    orientation_deg: float

    def __post_init__(self) -> None:
        if isinstance(self.interface_index, bool) or not isinstance(
            self.interface_index, numbers.Integral
        ):
            raise ValueError(
                f"interface_index must be an int (got {type(self.interface_index).__name__}: "
                f"{self.interface_index!r})"
            )
        if self.interface_index < 0:
            raise ValueError("interface_index must be >= 0")
        self.centroid_mm = require_xy(self.centroid_mm, "centroid_mm")
        try:
            require_positive(self.major_mm, "major_mm")
            require_positive(self.minor_mm, "minor_mm")
        except ValueError as exc:
            raise ValueError(f"ellipse semi-axes must be positive and finite: {exc}") from exc
        require_finite(self.orientation_deg, "orientation_deg")
        store_builtin_numbers(self, "interface_index", "major_mm", "minor_mm", "orientation_deg")

    @property
    def area_mm2(self) -> float:
        return math.pi * self.major_mm * self.minor_mm

    def half_extents_mm(self) -> Tuple[float, float]:
        """Half-widths ``(ex, ey)`` of the ellipse's axis-aligned bounding
        box in the panel frame (:func:`ellipse_half_extents_mm`): the
        footprint spans ``x = cx +/- ex`` and ``y = cy +/- ey``. For
        ``orientation_deg = 0`` this is ``(major_mm, minor_mm)``; at 90 deg
        the two swap.

        >>> DelaminationEllipse(0, (0.0, 0.0), 20.0, 10.0, 90.0).half_extents_mm()
        (10.0, 20.0)
        """
        ex, ey = ellipse_half_extents_mm(self.major_mm, self.minor_mm, self.orientation_deg)
        return float(ex), float(ey)

    def __repr__(self) -> str:
        return (
            f"DelaminationEllipse(iface={self.interface_index}, "
            f"a={self.major_mm:.2g}mm, b={self.minor_mm:.2g}mm, "
            f"theta={self.orientation_deg:.0f}deg)"
        )


@dataclass
class DamageState:
    """Full BVID damage description handed between impact mapping and solvers.

    Attributes
    ----------
    delaminations : list of DelaminationEllipse
        The delaminations; empty for an undamaged panel. Any iterable is
        accepted and stored as a new list.
    dent_depth_mm : float
        Residual dent depth on the impact face (mm). Stored and reported;
        no tier's strength uses it.
    fiber_break_radius_mm : float
        Radius (mm) of the fibre-break core; fe3d softens the elements
        within it of any delamination centroid (of the panel centre
        without delaminations), and in tension it is the minimum radius
        of every tier's fibre-damage hole. ``0`` disables it.

    ``projected_damage_area_mm2`` (the DPA) is the area of the union of the
    footprints, each drawn as a 72-sided polygon (about 0.1% below the
    exact ellipse area).

    Examples
    --------
    >>> d = DamageState([DelaminationEllipse(3, (75.0, 50.0), 20.0, 10.0, 45.0)])
    >>> round(d.projected_damage_area_mm2)
    628
    """

    delaminations: List[DelaminationEllipse] = field(default_factory=list)
    dent_depth_mm: float = 0.0
    fiber_break_radius_mm: float = 0.0

    def __post_init__(self) -> None:
        require_non_negative(self.dent_depth_mm, "dent_depth_mm")
        require_non_negative(self.fiber_break_radius_mm, "fiber_break_radius_mm")
        store_builtin_numbers(self, "dent_depth_mm", "fiber_break_radius_mm")
        # A bare ellipse (not in a list) or any other non-iterable used to
        # escape as ``TypeError: ... is not iterable`` (#168).
        if isinstance(self.delaminations, (DelaminationEllipse, str, bytes)) or not hasattr(
            self.delaminations, "__iter__"
        ):
            raise ValueError(
                "delaminations must be a list of DelaminationEllipse "
                f"(got {type(self.delaminations).__name__})"
            )
        # A list of its own: a generator or filter() would be used up by the
        # loop below and leave the panel undamaged (#212).
        self.delaminations = list(self.delaminations)
        for i, e in enumerate(self.delaminations):
            if not isinstance(e, DelaminationEllipse):
                raise ValueError(
                    f"delaminations[{i}] must be a DelaminationEllipse " f"(got {type(e).__name__})"
                )

    @property
    def projected_damage_area_mm2(self) -> float:
        """Union of all delamination footprints (plan view, mm^2)."""
        if not self.delaminations:
            return 0.0
        polys = [_ellipse_polygon(e) for e in self.delaminations]
        return float(unary_union(polys).area)

    def area_on_panel_mm2(self, Lx_mm: float, Ly_mm: float) -> float:
        """The part of ``projected_damage_area_mm2`` that lies on the panel
        ``0 <= x <= Lx_mm``, ``0 <= y <= Ly_mm`` (mm^2).

        >>> d = DamageState([DelaminationEllipse(3, (0.0, 50.0), 20.0, 10.0, 0.0)])
        >>> round(d.area_on_panel_mm2(150.0, 100.0))  # centred on the edge x = 0
        314
        """
        if not self.delaminations:
            return 0.0
        polys = [_ellipse_polygon(e) for e in self.delaminations]
        return float(unary_union(polys).intersection(box(0.0, 0.0, Lx_mm, Ly_mm)).area)

    def __repr__(self) -> str:
        return (
            f"DamageState(n_delam={len(self.delaminations)}, "
            f"dent={self.dent_depth_mm:.3g}mm, "
            f"fbr={self.fiber_break_radius_mm:.3g}mm)"
        )
