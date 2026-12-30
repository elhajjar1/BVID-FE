"""Forward orchestrator: ImpactEvent -> DamageState.

Pipeline:
  1. compute Olsson onset energy (boundary- and shape-aware)
  2. if below threshold -> empty DamageState
  3. compute target DPA = alpha * (E - (1 - s) * Eonset) * 1e3 / G_IIc,
     with s the material's ``olsson_onset_share`` (the area steps from 0 to
     alpha * s * Eonset / G_IIc at the onset), then apply multiplicative
     corrections for:
       - layers of same-angle plies thicker than 0.25 mm on average
         (``Laminate.thick_layer_factor``)
       - impactor mass, (5.5 kg / mass_kg) ** 0.1 (a warning below the
         plate's mass)
       - impactor-tip footprint (hemispherical / flat / conical)
       - impactor-diameter spread
     and cap it at 80% of the panel area (``DPACapClipWarning``)
  4. compute dent depth and fiber-break radius
  5. distribute DPA across interfaces via peanut template with union-area
     scaling, every ellipse kept inside the impacted panel
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from typing import Any, Mapping, Optional, Tuple

from bvidfe._diagnostics import warn
from bvidfe._types import ImpactorShape
from bvidfe._validation import (
    dataclass_kwargs,
    require_non_negative,
    require_positive,
    require_xy,
    store_builtin_numbers,
)
from bvidfe.core.geometry import ImpactorGeometry, PanelGeometry
from bvidfe.core.laminate import Laminate
from bvidfe.damage.state import DamageState
from bvidfe.impact.dent_model import (
    DentEstimate,
    dent_depth_mm,
    dent_estimate,
    fiber_break_radius_mm,
)
from bvidfe.impact.olsson import onset_energy
from bvidfe.impact.shape_templates import distribute_damage


class SmallMassQuasiStaticWarning(UserWarning):
    """The impactor is comparable to or lighter than the plate, so Olsson's
    quasi-static threshold model may underpredict damage."""


class DPACapClipWarning(UserWarning):
    """The Olsson-predicted DPA exceeded the panel-area cap and was clipped."""


class NoInterfaceWarning(UserWarning):
    """An impact above the onset energy on a one-ply layup. The damage model
    is delamination between plies, so it gives no damage there."""


# Impactor-shape multiplier on target DPA, relative to a 16 mm hemisphere.
# Fitted to Hasebe et al. (Data in Brief 60, 2025), the only open dataset
# that varies the impactor on one material (T800S/3900-2B): over same-layup,
# same-energy groups, a 15.9 mm flat-ended impactor left 0.20x the C-scan
# area of a 12.7 mm hemisphere (14 groups; 11 of 40 flat specimens had
# none) and a 60 deg cone 1.20x (37 groups). Relative to a 16 mm hemisphere
# that is 0.2 and 1.3, the values used while the onset energy was ~10x too
# low. The onset energy depends on the tip through the contact energy (the
# elastic cone indents most, so the cone's onset is the highest), and the
# factors are refitted so that, per same-layup, same-energy group, the
# model's predicted / measured area ratio for each tip matches the 12.7 mm
# hemisphere's (median over groups). With the membrane-stiffened onset and
# the exact contact energies that gives flat 0.22 (kept at 0.2) and conical
# 1.86 (1.9; it was 1.5 with the linearised contact). With them the
# per-impactor median predicted / measured area is 0.94 (flat), 1.07
# (cone), 1.01, 1.01 and 1.06 (12.7, 25.4 and 31.8 mm hemispheres). The
# previous, unsourced 1.4 (flat) and 0.7 (conical) ran the other way.
# Public: the app help and the ImpactorGeometry docstring quote it.
SHAPE_DPA_FACTOR: dict[ImpactorShape, float] = {
    "hemispherical": 1.0,
    "flat": 0.2,
    "conical": 1.9,
}

# Reference impactor diameter (mm) for the footprint-spread correction.
# Matches ASTM D7136 default. The exponent is fitted to the same data:
# 25.4 and 31.8 mm hemispheres left 0.88x and 0.87x the C-scan area of the
# 12.7 mm one (30 and 6 groups), against 0.81x and 0.76x at the previous
# 0.3. The corrected onset energy moved the model's same-group ratios to
# the 12.7 mm hemisphere by under 5% (25.4 mm: 1.01 to 1.04; 31.8 mm: 1.25
# to 1.27, on 6 cross-ply groups only), and the membrane-stiffened onset
# back to 1.03 and 1.26, so 0.2 is kept. Public, like SHAPE_DPA_FACTOR.
DIAMETER_REF_MM: float = 16.0
DIAMETER_DPA_EXPONENT: float = 0.2

# Underscore names kept as aliases for existing callers.
_SHAPE_DPA_FACTOR = SHAPE_DPA_FACTOR
_DIAMETER_REF_MM = DIAMETER_REF_MM
_DIAMETER_DPA_EXPONENT = DIAMETER_DPA_EXPONENT


def _shape_dpa_factor(shape: ImpactorShape) -> float:
    return SHAPE_DPA_FACTOR.get(shape, 1.0)


def _diameter_dpa_factor(diameter_mm: float, shape: ImpactorShape = "hemispherical") -> float:
    """Smaller impactors concentrate damage (larger factor); larger
    impactors spread it (smaller factor). Mild (``DIAMETER_DPA_EXPONENT``). A cone's
    contact is set by its angle, not its shank diameter, so the factor is
    1 for ``conical``."""
    if diameter_mm <= 0 or shape == "conical":
        return 1.0
    return (DIAMETER_REF_MM / diameter_mm) ** DIAMETER_DPA_EXPONENT


# Reference impactor mass (kg) for the small-mass amplification correction.
# 5.5 kg is the ASTM D7136 drop-weight standard and the calibration baseline
# for the empirical knockdown formulas in this package — at this mass the
# DPA-mass correction is exactly unity, so historical test data and the
# validation gate remain unshifted.
_MASS_REF_KG: float = 5.5
_MASS_DPA_EXPONENT: float = 0.10  # very mild: (5.5/m)**0.1


def _dynamic_amplification_factor(
    mass_kg: float, lam: Laminate, panel: PanelGeometry
) -> tuple[float, float]:
    """Mass-ratio-dependent amplification of DPA.

    Returns ``(daf, m_ratio)`` where ``m_ratio = m_impactor / m_plate``
    (both in kg) and::

        daf = (m_ref / m_impactor) ** 0.1        # mild, centered on m_ref = 5.5 kg

    At the ASTM D7136 reference mass (5.5 kg) DAF = 1.000 exactly, so the
    calibration of the empirical knockdown formulas is unperturbed. Lighter
    impactors at the same energy carry higher velocity / shorter contact
    time → slightly more delamination per Joule; heavier impactors → slightly
    less. The exponent 0.1 keeps the effect bounded to about [0.85, 1.17]
    across the practical 1 kg .. 20 kg range.

    We also return the mass ratio ``m_impactor / m_plate_eff`` so the caller
    can emit a "quasi-static validity" warning if the impactor is lighter
    than the plate (m_ratio < 1 — the small-mass regime where the Olsson
    quasi-static threshold can underpredict damage by 30%+).

    ``OrthotropicMaterial.rho`` is in kg/mm^3 (e.g. 1.57e-6 for CFRP,
    matching 1.57 g/cm^3); the m_ratio below is therefore in consistent kg.
    """
    rho_kg_per_mm3 = lam.material.rho
    m_plate_eff_kg = rho_kg_per_mm3 * panel.Lx_mm * panel.Ly_mm * lam.thickness_mm
    if m_plate_eff_kg <= 0 or mass_kg <= 0:
        return 1.0, float("inf")
    m_ratio = mass_kg / m_plate_eff_kg
    daf = (_MASS_REF_KG / mass_kg) ** _MASS_DPA_EXPONENT
    return daf, m_ratio


@dataclass
class ImpactEvent:
    """Parameters describing a single impact event.

    Attributes
    ----------
    energy_J : float
        Impact energy in J, finite and ``>= 0``. At or below the onset
        energy the damage state is empty.
    impactor : ImpactorGeometry
        Impactor tip; default the ASTM D7136 16 mm hemisphere.
    mass_kg : float
        Impactor mass in kg, finite and ``> 0`` (default 5.5, the ASTM
        D7136 reference, at which the mass correction is 1). The damage area scales by
        ``(5.5 / mass_kg) ** 0.1``.
    location_xy_mm : tuple of float, optional
        Impact point ``(x, y)`` in mm on the impacted panel
        (``AnalysisConfig.impact_panel`` if set, else ``panel``), measured
        from its corner and strictly inside it. ``None`` (the default) is
        the panel centre. A list (as JSON gives) is stored as a tuple.
        ``(0, 0)``, the corner, used to mean the centre: it is still read
        as the centre (stored as ``None``) with a ``DeprecationWarning``,
        and will be rejected as on the panel edge in a later release.
    """

    energy_J: float
    impactor: ImpactorGeometry = field(default_factory=ImpactorGeometry)
    mass_kg: float = 5.5
    location_xy_mm: Optional[Tuple[float, float]] = None

    def __post_init__(self) -> None:
        require_non_negative(self.energy_J, "ImpactEvent.energy_J")
        require_positive(self.mass_kg, "ImpactEvent.mass_kg")
        store_builtin_numbers(self, "energy_J", "mass_kg")
        if not isinstance(self.impactor, ImpactorGeometry):
            raise ValueError(
                f"ImpactEvent.impactor must be an ImpactorGeometry "
                f"(got {type(self.impactor).__name__})"
            )
        if self.location_xy_mm is not None:
            loc = require_xy(self.location_xy_mm, "ImpactEvent.location_xy_mm")
            if loc[0] == 0 and loc[1] == 0:
                # The pre-0.3 centre sentinel (#171). __post_init__ is called
                # from the generated __init__, so stacklevel 3 is the caller.
                warnings.warn(
                    "ImpactEvent.location_xy_mm=(0, 0) as the panel centre is "
                    "deprecated and will be rejected (the corner is not inside "
                    "the panel) in a later release; pass location_xy_mm=None "
                    "(the default) for the panel centre. It is read as the "
                    "centre.",
                    DeprecationWarning,
                    stacklevel=3,
                )
                self.location_xy_mm = None
            else:
                self.location_xy_mm = (loc[0], loc[1])

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> "ImpactEvent":
        """Build from a dict of the fields (``dataclasses.asdict`` output):
        ``energy_J`` is required, ``impactor`` an ``ImpactorGeometry`` dict
        (or instance), and a ``location_xy_mm`` list is stored as a tuple
        (``None`` or left out is the panel centre; the old ``[0, 0]``
        centre is read with a ``DeprecationWarning``).
        ``ValueError`` for an unknown or missing key."""
        kw = dataclass_kwargs(cls, d, "impact")
        if "impactor" in kw and not isinstance(kw["impactor"], ImpactorGeometry):
            kw["impactor"] = ImpactorGeometry.from_dict(kw["impactor"])
        return cls(**kw)


#: Scatter of the predicted onset energy, as a factor either way. Measured
#: threshold loads (the first large load drop, or the load that starts the
#: damage) are 0.66 to 1.43 times ``olsson.threshold_load``: 0.66 with plies
#: blocked in fours (Gonzalez et al. 2011), 0.67-0.9 and 0.71-0.75 in static
#: indentation (Kwon & Sankar 1992, Poe et al. 1991), 1.31-1.43 on five
#: AS4/8552 laminates (Falco et al. 2022). The onset energy goes nearly with
#: the square of the load: 0.44 to 2.0 times.
ONSET_ENERGY_SCATTER = 2.0

#: The support the damage-area law is fitted on: the ASTM D7136 window,
#: ``(Lx_mm, Ly_mm)``, simply supported, struck at its centre.
AREA_FIT_WINDOW_MM = (125.0, 75.0)

#: ``support_onset_ratio`` from which a run notes that the predicted damage
#: area is probably too large (issue #233). Past the onset the area law
#: gives the same area on any support, and tests on more flexible supports
#: found smaller ones: less than half on Sun & Hallett's 250 x 150 mm
#: window (a ratio of 2.3 at its centre, 1.7 at the offset impact along its
#: length). A standard 150 x 100 mm coupon resting on its own edges is at
#: 1.2 to 1.5, below the limit.
FLEXIBLE_SUPPORT_ONSET_RATIO = 1.5


@dataclass(frozen=True)
class OnsetEstimate:
    """Where the damage of an impact starts, see :func:`impact_onset_estimate`.

    Attributes
    ----------
    energy_J : float
        Predicted onset energy (J): no damage at or below it.
    area_mm2 : float
        Projected damage area (mm^2) the model gives just past the onset,
        with the event's mass, shape and diameter factors and the 80% cap;
        0 for a material with ``olsson_onset_share = 0`` and for a one-ply
        layup.
    """

    energy_J: float
    area_mm2: float


def _impact_point(event: ImpactEvent, panel: PanelGeometry) -> Tuple[float, float]:
    """The impact point on ``panel``, its centre by default."""
    if event.location_xy_mm is None:
        return (panel.Lx_mm / 2, panel.Ly_mm / 2)
    return event.location_xy_mm


def _dpa_target_mm2(
    event: ImpactEvent, lam: Laminate, panel: PanelGeometry, energy_J: float, E_onset_J: float
) -> float:
    """Uncapped damage area (mm^2) of ``event`` at ``energy_J``, past the
    onset, but for ``Laminate.thick_layer_factor``."""
    m = lam.material
    # Energy balance: a fraction alpha of the impact energy goes into mode-II
    # delamination, DPA = alpha (E - (1 - s) E_onset) / G_IIc (mm^2; energies
    # J -> N*mm via *1e3). With s = olsson_onset_share = 1 all of the energy
    # counts once the threshold load is reached: the first delamination grows
    # unstably, so the area starts at a finite size (issue #232). It grew
    # from zero (s = 0) before. It used to be divided by the laminate
    # thickness as well, which left DPA in mm and flat in thickness at
    # constant energy per thickness, where measured areas grow with it:
    # Hasebe et al. (2025), 8 to 24 plies at fixed J/mm, and Lovejoy &
    # Scotti (2019), whose 7.6 mm coupons at the same 8.9 J/mm as their
    # 6.1 mm ones had 1.21x the C-scan area.
    driving_J = energy_J - E_onset_J + m.olsson_onset_share * E_onset_J
    dpa = m.olsson_alpha * driving_J * 1e3 / m.G_IIc
    # Multiplicative corrections: dynamic amplification (small impactor mass
    # => more damage per joule), impactor tip shape (flat-ended: less
    # delamination; conical: more) and diameter (smaller => more concentrated).
    daf, _ = _dynamic_amplification_factor(event.mass_kg, lam, panel)
    shape, diameter = event.impactor.shape, event.impactor.diameter_mm
    return dpa * (daf * _shape_dpa_factor(shape) * _diameter_dpa_factor(diameter, shape))


def impact_onset_estimate(event: ImpactEvent, lam: Laminate, panel: PanelGeometry) -> OnsetEstimate:
    """The onset energy of ``event`` on ``panel`` and the damage area just
    past it (issue #232).

    Within a factor :data:`ONSET_ENERGY_SCATTER` of the onset energy the
    model cannot tell an undamaged panel from one with this area (*Onset
    energy* in ``docs/physics_models.md``).
    """
    E_onset = onset_energy(lam, panel, event.impactor, location_xy_mm=_impact_point(event, panel))
    if lam.n_plies == 1:
        return OnsetEstimate(E_onset, 0.0)
    area = _dpa_target_mm2(event, lam, panel, E_onset, E_onset) * lam.thick_layer_factor
    return OnsetEstimate(E_onset, min(area, 0.8 * panel.Lx_mm * panel.Ly_mm))


def support_onset_ratio(event: ImpactEvent, lam: Laminate, panel: PanelGeometry) -> float:
    """Onset energy of ``event`` on ``panel`` over its onset energy at the
    centre of the ASTM D7136 window (``AREA_FIT_WINDOW_MM``, simply
    supported), for the same laminate and impactor: how much more of the
    impact energy this support takes up in bending before damage starts
    than the support the damage-area law is fitted on (issue #233). 1 on
    that window, above 1 on a more flexible support, below on a stiffer one.
    """
    window = PanelGeometry(*AREA_FIT_WINDOW_MM, boundary="simply_supported")
    here = onset_energy(lam, panel, event.impactor, location_xy_mm=_impact_point(event, panel))
    return here / onset_energy(lam, window, event.impactor)


def impact_strength_area_mm2(event: ImpactEvent, lam: Laminate, panel: PanelGeometry) -> float:
    """The damage area (mm^2) of ``event`` without
    ``Laminate.thick_layer_factor``: what the Soutis bound counts of a
    predicted impact (issue #233), uncapped. 0 at or below the onset."""
    E_onset = onset_energy(lam, panel, event.impactor, location_xy_mm=_impact_point(event, panel))
    if event.energy_J <= E_onset:
        return 0.0
    return _dpa_target_mm2(event, lam, panel, event.energy_J, E_onset)


def impact_dent_estimate(event: ImpactEvent, lam: Laminate, panel: PanelGeometry) -> DentEstimate:
    """The dent of ``event`` on ``lam`` and what it rests on.

    The same dent as ``impact_to_damage(event, lam, panel).dent_depth_mm``
    (the onset energy at the impact point, then
    :func:`bvidfe.impact.dent_model.dent_estimate`), with its basis: below
    or past the fibre-failure knee, and whether the depth past it is a
    lower bound (issue #237).
    """
    E_onset = onset_energy(lam, panel, event.impactor, location_xy_mm=_impact_point(event, panel))
    return dent_estimate(
        lam.material, event.energy_J, E_onset, lam.thickness_mm, shape=event.impactor.shape
    )


def impact_to_damage(event: ImpactEvent, lam: Laminate, panel: PanelGeometry) -> DamageState:
    """Map an impact event to a full BVID damage state.

    Follows the pipeline in the module docstring. ``panel`` is the impacted
    panel: its size and ``boundary`` set the onset energy, and the
    delaminations are kept inside it, measured from the impact point.

    Returns a :class:`DamageState` in ``panel``'s frame (empty at or below
    the onset energy).

    Warns
    -----
    SmallMassQuasiStaticWarning
        Impactor lighter than the plate (outside Olsson's quasi-static regime).
    NoInterfaceWarning
        Impact above the onset energy on a one-ply layup, which has no
        interface to delaminate: the damage area is 0 at any energy.
    DPACapClipWarning
        Predicted damage area above 80% of the panel area, clipped to it.
    UserWarning
        The damage area does not fit inside the panel around the impact
        point; the largest footprint that fits is used. Also for a
        ``"free"`` panel boundary.

    Examples
    --------
    >>> from bvidfe import MATERIAL_LIBRARY, PanelGeometry
    >>> from bvidfe.core.laminate import Laminate
    >>> lam = Laminate(MATERIAL_LIBRARY["IM7/8552"], [0, 45, -45, 90, 90, -45, 45, 0], 0.152)
    >>> d = impact_to_damage(ImpactEvent(energy_J=10.0), lam, PanelGeometry(150, 100))
    >>> round(d.projected_damage_area_mm2)
    968
    """
    material = lam.material
    loc = _impact_point(event, panel)
    E_onset = onset_energy(lam, panel, event.impactor, location_xy_mm=loc)
    if event.energy_J <= E_onset:
        return DamageState([], dent_depth_mm=0.0, fiber_break_radius_mm=0.0)

    h = lam.thickness_mm
    dpa_target = _dpa_target_mm2(event, lam, panel, event.energy_J, E_onset)
    # Thick layers of same-angle plies delaminate over a larger area (#233).
    dpa_target *= lam.thick_layer_factor

    _, m_ratio = _dynamic_amplification_factor(event.mass_kg, lam, panel)
    # Olsson's quasi-static threshold assumes the impactor is much heavier
    # than the plate (canonical rule: m_ratio > 40). Below ~1, dynamic
    # effects become significant and DPA is likely underpredicted regardless
    # of our mild DAF correction.
    if m_ratio < 1.0:
        warn(
            f"Impactor mass ({event.mass_kg:.2f} kg) is comparable to or lighter "
            f"than the plate's effective mass (ratio = {m_ratio:.2f}); Olsson's "
            f"quasi-static threshold model may underpredict damage in this "
            f"regime. Predictions should be interpreted qualitatively.",
            SmallMassQuasiStaticWarning,
            stacklevel=2,
        )

    if dpa_target <= 0:
        return DamageState([], dent_depth_mm=0.0, fiber_break_radius_mm=0.0)

    # Cap DPA at 80% of panel area to avoid physically unreasonable footprints
    A_panel = panel.Lx_mm * panel.Ly_mm
    A_cap = 0.8 * A_panel
    if lam.n_plies == 1:
        warn(
            f"The layup is a single {h:g} mm ply, which has no interface to delaminate: "
            f"no damage area is predicted for the {event.energy_J:g} J impact, at any "
            f"energy, although it exceeds the {E_onset:.2g} J onset energy, and the panel "
            f"is analysed as undamaged. Enter the laminate ply by ply.",
            NoInterfaceWarning,
            stacklevel=2,
        )
    elif dpa_target > A_cap:
        warn(
            f"Olsson-predicted DPA ({dpa_target:.0f} mm^2) exceeds 80% of panel "
            f"area ({A_cap:.0f} mm^2). Clipping to {A_cap:.0f} mm^2. The damage "
            f"area is then set by the size of the impacted panel, not by the impact: "
            f"it and the strength no longer change with the energy or the toughness. "
            f"If the real panel or support is larger, give that one; if it is not, "
            f"the impact is beyond what the damage-area law can size.",
            DPACapClipWarning,
            stacklevel=2,
        )
        dpa_target = A_cap

    dent = dent_depth_mm(material, event.energy_J, E_onset, h, shape=event.impactor.shape)
    r_fb = fiber_break_radius_mm(material, event.energy_J)

    # Centroid for distribute_damage is the event location on the panel. The
    # delaminations stay inside the panel (support window) that was impacted.
    half_extent = (
        min(loc[0], panel.Lx_mm - loc[0]),
        min(loc[1], panel.Ly_mm - loc[1]),
    )
    ellipses = distribute_damage(
        layup_deg=lam.layup_deg,
        target_dpa_mm2=dpa_target,
        dent_depth_mm=dent,
        fiber_break_radius_mm=r_fb,
        centroid_mm=loc,
        max_half_extent_mm=half_extent,
    )

    return DamageState(delaminations=ellipses, dent_depth_mm=dent, fiber_break_radius_mm=r_fb)
