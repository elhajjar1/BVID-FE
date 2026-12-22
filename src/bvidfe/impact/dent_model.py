"""Empirical dent depth and fiber-break core radius from impact energy."""

from __future__ import annotations

import math
from dataclasses import dataclass

from bvidfe._types import DentBasis, ImpactorShape
from bvidfe._validation import require_choice
from bvidfe.core.material import OrthotropicMaterial

# Dent depth of a flat-ended or 60 deg conical impactor relative to a
# hemispherical one at the same energy above onset. Fitted to Hasebe et al.
# (2025), T800S/3900-2B: the cone's median measured / hemispherical-law ratio
# is 8.6 (92 specimens; with the membrane-stiffened onset energy the law as
# used predicts the cone dents at a median 0.91x); 34 of the 40 flat-ended
# dents are recorded as 0, and 0.03 matches their mean (0.0034 mm).
_DENT_SHAPE_FACTOR: dict[ImpactorShape, float] = {
    "hemispherical": 1.0,
    "conical": 8.5,
    "flat": 0.03,
}

#: Thickness exponent of the impact severity ``E / h ** 1.5`` (J/mm^1.5)
#: that places the dent's fibre-failure knee. Falco et al.'s five AS4/8552
#: laminates (2.9 to 6.3 mm) put the knee at one severity with an exponent
#: of 1.25 to 2 (1.6 fitted free); 1.5 is also the exponent of the TAI
#: hole rule (``soutis_openhole.TAI_THICKNESS_EXPONENT``).
DENT_SEVERITY_EXPONENT = 1.5

#: Exponent of the dent's growth past the knee, ``coeff * (severity -
#: knee) ** 2``. Fixed: fitted free on Falco et al.'s dents it is 1.9, with
#: the same error.
DENT_FIBRE_EXPONENT = 2.0


@dataclass(frozen=True)
class DentEstimate:
    """A predicted dent and what it rests on (:func:`dent_estimate`).

    ``depth_mm`` is the residual dent on the impact face, ``basis`` one of
    ``bvidfe._types.DentBasis`` (``"none"``, ``"matrix"``, ``"fibre"`` or
    ``"lower_bound"``), ``severity`` the impact severity ``E / h ** 1.5``
    (J/mm^1.5) and ``capped`` whether the ``h / 2`` bound cut the depth.
    """

    depth_mm: float
    basis: DentBasis
    severity: float
    capped: bool = False


def impact_severity(E_impact_J: float, h_mm: float) -> float:
    """Impact severity ``E / h ** 1.5`` (J/mm^1.5; E in J, h in mm)."""
    return E_impact_J / h_mm**DENT_SEVERITY_EXPONENT


def dent_estimate(
    m: OrthotropicMaterial,
    E_impact_J: float,
    E_onset_J: float,
    h_mm: float,
    shape: ImpactorShape = "hemispherical",
) -> DentEstimate:
    """Residual dent depth on the impact face (mm) and what it rests on.

    Two regimes (issue #237), with ``x = E_impact / h ** 1.5`` the impact
    severity::

        d = dent_beta * (E_impact - E_onset) ** dent_gamma * S_shape
            + dent_fibre_coeff_mm * max(0, x - dent_knee_severity) ** 2

    capped at ``h / 2`` and zero at or below the damage-onset energy.

    * The first term is the dent of matrix damage. ``S_shape`` is 1 for a
      hemispherical impactor, 8.5 for the 60 deg cone and 0.03 for a
      flat-ended one (``_DENT_SHAPE_FACTOR``). The default constants (0.044
      mm/J^0.57, 0.57) are fitted to the measured dents of Lovejoy & Scotti
      (IM7/8552) and Hasebe et al. (T800S/3900-2B), all below the knee.
    * The second term is the dent of fibre failure under the impactor: past
      a knee the peak load stops rising and the dent deepens several-fold
      within a few joules. It applies to a hemispherical impactor on a
      material whose card has a coefficient: AS4/8552 (knee 2.0, 0.27 mm,
      fitted to Falco et al. 2022) and AS4/3501-6 (knee 1.0, the same
      coefficient, Portanova's nominal dents).

    Where the second term is not known (a material without a coefficient,
    or a conical or flat-ended impactor) the dent past the knee is the first
    term alone and ``basis`` is ``"lower_bound"``: on the two materials
    tested, the measured dents of 1 mm or more are 2.4 to 18 times it. See
    ``docs/physics_models.md`` and ``validation/README.md`` (Dent depth).
    """
    require_choice(shape, _DENT_SHAPE_FACTOR, "shape")
    severity = impact_severity(E_impact_J, h_mm)
    if E_impact_J <= E_onset_J:
        return DentEstimate(0.0, "none", severity)
    raw = m.dent_beta * (E_impact_J - E_onset_J) ** m.dent_gamma
    raw *= _DENT_SHAPE_FACTOR[shape]
    basis: DentBasis = "matrix"
    excess = severity - m.dent_knee_severity
    if excess > 0:
        if m.dent_fibre_coeff_mm > 0 and shape == "hemispherical":
            raw += m.dent_fibre_coeff_mm * excess**DENT_FIBRE_EXPONENT
            basis = "fibre"
        else:
            basis = "lower_bound"
    # Safety bound: a dent deeper than half the laminate is perforation, not
    # BVID. Below the knee it binds only on seven 8-ply laminates struck by
    # the cone at 5.2 J, whose measured dents exceed h / 2 too; past it, on
    # impacts that perforate (Falco et al.'s dents reach 1.6x the thickness).
    cap = 0.5 * h_mm
    return DentEstimate(min(raw, cap), basis, severity, capped=raw > cap)


def dent_depth_mm(
    m: OrthotropicMaterial,
    E_impact_J: float,
    E_onset_J: float,
    h_mm: float,
    shape: ImpactorShape = "hemispherical",
) -> float:
    """Residual dent depth on the impact face, mm: ``dent_estimate(...).depth_mm``."""
    return dent_estimate(m, E_impact_J, E_onset_J, h_mm, shape).depth_mm


def fiber_break_radius_mm(m: OrthotropicMaterial, E_impact_J: float) -> float:
    """Radius of the fiber-breakage core on the back face (mm).

    r_fb = eta * sqrt(max(0, E_impact - E_fb_threshold))

    Defaults to 0 unless the material overrides `fiber_break_eta`.
    """
    excess = max(0.0, E_impact_J - m.fiber_break_E_threshold)
    return m.fiber_break_eta * math.sqrt(excess)
