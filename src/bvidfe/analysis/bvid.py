"""BvidAnalysis: orchestrates impact-to-damage and tier dispatch."""

from __future__ import annotations

import math
from contextlib import nullcontext
from copy import deepcopy
from dataclasses import asdict, replace
from typing import ContextManager, Union

from bvidfe._diagnostics import record_warnings, reemit, warn
from bvidfe._types import LoadingMode
from bvidfe.analysis.config import AnalysisConfig
from bvidfe.analysis.fe_mesh import (
    ZONE_REFERENCE_SEVERITY,
    ZONE_TESTED_SEVERITY,
    zone_inplane_factor,
    zone_severity,
)
from bvidfe.analysis.fe_tier import (
    _fe3d_tai_growth,
    fe3d_basis_cache,
    fe3d_cai_buckling,
    fe3d_cai_channels_and_modulus,
    fe3d_tai_and_modulus,
    tai_fibre_damage_hole,
    tai_hole_inputs,
)
from bvidfe.analysis.results import AnalysisResults
from bvidfe.analysis.semi_analytical import (
    FIRST_GROWTH_CARRIED_MAX,
    FIRST_GROWTH_TESTED_RANGE,
    FirstGrowth,
    SemiAnalyticalResult,
    SublaminateGrowth,
    _semi_analytical_tai_result,
    _shared_films,
    panel_buckling_load,
    semi_analytical_cai,
    semi_analytical_tai,
    weakest_first_growth,
)
from bvidfe.core.laminate import LAYER_THICKNESS_TESTED_MAX_MM, Laminate
from bvidfe.core.material import MATERIAL_LIBRARY, OrthotropicMaterial
from bvidfe.damage.state import DamageState, DelaminationEllipse
from bvidfe.failure.laminate_strength import unnotched_strength
from bvidfe.failure.lekhnitskii import biaxial_point_stress_factor
from bvidfe.failure.soutis_openhole import (
    SOUTIS_REFERENCE_AREA_MM2,
    TAI_TESTED_SEVERITY_MAX,
    fibre_damage_tai,
    lekhnitskii_kt_infinity,
    soutis_cai,
    soutis_damage_area_mm2,
    tai_hole,
    transverse_damage_width_mm,
)
from bvidfe.impact.dent_model import DENT_FIBRE_EXPONENT, DentEstimate, impact_severity
from bvidfe.impact.mapping import (
    FLEXIBLE_SUPPORT_ONSET_RATIO,
    ONSET_ENERGY_SCATTER,
    OnsetEstimate,
    impact_dent_estimate,
    impact_onset_estimate,
    impact_strength_area_mm2,
    impact_to_damage,
    support_onset_ratio,
)


class DamageOutsidePanelWarning(UserWarning):
    """A delamination's centroid lies outside the panel, or more than
    ``DAMAGE_OFF_PANEL_FRACTION`` of the damage area does. The closed-form
    tiers still count that area in the DPA, but the fe3d mesh (which spans
    the panel only) does not see it."""


#: Fraction of the damage area that may lie past the panel's edges without a
#: ``DamageOutsidePanelWarning``: below it (an ellipse fitted to a C-scan that
#: just crosses an edge) the CAI strength changes by under 0.5%.
DAMAGE_OFF_PANEL_FRACTION = 0.01


def _resolve_material(m: Union[str, OrthotropicMaterial]) -> OrthotropicMaterial:
    if isinstance(m, str):
        try:
            return MATERIAL_LIBRARY[m]
        except KeyError:
            raise ValueError(
                f"material {m!r} is not in MATERIAL_LIBRARY; choose one of "
                f"{sorted(MATERIAL_LIBRARY)} (case-sensitive)"
            ) from None
    return m


def _warn_damage_outside_panel(damage: DamageState, Lx_mm: float, Ly_mm: float) -> None:
    """Warn when a delamination centroid is outside the ``[0, Lx] x [0, Ly]``
    panel frame (e.g. a C-scan in a different coordinate origin), or else
    when the footprint extends past the panel (e.g. a C-scan in the wrong
    unit or with full axis lengths, or a larger ``impact_panel``)."""
    outside = [
        (i, e.centroid_mm)
        for i, e in enumerate(damage.delaminations)
        if not (0.0 <= e.centroid_mm[0] <= Lx_mm and 0.0 <= e.centroid_mm[1] <= Ly_mm)
    ]
    if not outside:
        _warn_footprint_past_panel(damage, Lx_mm, Ly_mm)
        return
    listed = ", ".join(f"#{i} at ({x:g}, {y:g})" for i, (x, y) in outside[:5])
    more = f" and {len(outside) - 5} more" if len(outside) > 5 else ""
    warn(
        f"{len(outside)} delamination(s) have a centroid outside the "
        f"{Lx_mm:g} x {Ly_mm:g} mm panel ({listed}{more}); centroids are in the panel "
        f"frame with the origin at a corner. The empirical and semi_analytical tiers "
        f"still count their area in the DPA, but the fe3d mesh may not see them.",
        DamageOutsidePanelWarning,
        stacklevel=4,  # the caller of BvidAnalysis.run
    )


def _warn_footprint_past_panel(damage: DamageState, Lx_mm: float, Ly_mm: float) -> None:
    def _fits(e: DelaminationEllipse) -> bool:
        (x, y), (ex, ey) = e.centroid_mm, e.half_extents_mm()
        return x - ex >= 0.0 and x + ex <= Lx_mm and y - ey >= 0.0 and y + ey <= Ly_mm

    if all(_fits(e) for e in damage.delaminations):
        return
    dpa = damage.projected_damage_area_mm2
    on_panel = damage.area_on_panel_mm2(Lx_mm, Ly_mm)
    if dpa - on_panel <= DAMAGE_OFF_PANEL_FRACTION * dpa:
        return
    warn(
        f"the damage extends past the edges of the {Lx_mm:g} x {Ly_mm:g} mm panel: "
        f"{on_panel:.0f} of its {dpa:.0f} mm^2 lie on the panel. The empirical and "
        f"semi_analytical tiers count the whole area in the DPA; the fe3d mesh holds "
        f"only the part on the panel. For a C-scan, check that the ellipses are in mm "
        f"and given by their semi-axes; for an impact, the impact_panel is larger than "
        f"the panel tested.",
        DamageOutsidePanelWarning,
        stacklevel=5,  # the caller of BvidAnalysis.run
    )


def _pristine_strength(
    lam: Laminate, loading: LoadingMode, transverse_stress_ratio: float = 0.0
) -> float:
    """Unnotched laminate strength in the loading direction (MPa): ply-discount
    last-ply failure on classical lamination theory, see
    ``bvidfe.failure.laminate_strength``; ``|sigma_x|`` along the biaxial
    load ray for ``transverse_stress_ratio != 0``."""
    return unnotched_strength(lam, loading, transverse_stress_ratio)


_TAI_DEFAULT_THRESHOLD = OrthotropicMaterial.__dataclass_fields__["tai_energy_threshold"].default

#: Short span (mm) of the support window the dent's second regime is fitted
#: on (Falco et al.'s 125 x 75 mm cut-out; Portanova's is 127 x 76 mm), and
#: the span from which ``_dent_note`` says a wider support dents less.
_DENT_FIT_WINDOW_MM = 75.0
_DENT_WIDE_WINDOW_MM = 1.5 * _DENT_FIT_WINDOW_MM


#: What a dent on its ``h / 2`` bound says about the damage area as well
#: (issue #233). The counts are those of the measured areas in
#: ``validation/`` whose predicted dent is on the bound
#: (``tests/impact/test_support_size_areas.py``).
_DENT_CAP_NOTE = (
    " It is cut to half the laminate thickness: the impact probably perforates the laminate. "
    "The damage area is less certain there: at 19 measured impacts with a dent on this bound "
    "the area law gave 0.7 to 2.0 times the measured area, and in some laminates the measured "
    "area stopped growing with the energy."
)


def _dent_note(
    mat: OrthotropicMaterial,
    dent: DentEstimate,
    shape: str,
    window_short_span_mm: float,
) -> str | None:
    """``AnalysisResults.notes`` entry for a predicted dent past the
    fibre-failure knee or on its ``h / 2`` cap (issue #237); ``None`` for a
    dent below the knee, which needs no caveat."""
    x, knee = dent.severity, mat.dent_knee_severity
    cap = _DENT_CAP_NOTE if dent.capped else ""
    if dent.basis == "fibre":
        note = (
            f"Dent: {dent.depth_mm:.2f} mm, with fibre failure under the impactor. "
            f"E / h^1.5 = {x:.2f} J/mm^1.5 is past the knee of {knee:g} for {mat.name}, "
            f"which adds dent_fibre_coeff_mm {mat.dent_fibre_coeff_mm:g} x ({x:.2f} - "
            f"{knee:g})^{DENT_FIBRE_EXPONENT:g} = "
            f"{mat.dent_fibre_coeff_mm * (x - knee) ** DENT_FIBRE_EXPONENT:.2f} mm. "
            "BVID-FE's second regime is fitted to the dents of one study (Falco et al. "
            "2022, AS4/8552: a 12.7 mm hemispherical tup on a 125 x 75 mm window, E / "
            "h^1.5 up to 5.9), within a factor of 1.5 typically; clustered plies and a "
            "light impactor deepen the dent."
        )
        if window_short_span_mm > _DENT_WIDE_WINDOW_MM:
            note += (
                f" The {window_short_span_mm:g} mm support is wider than that window: the "
                "plate stores more of the energy elastically and the dent is probably "
                "shallower than this."
            )
        return note + cap
    if dent.basis == "lower_bound":
        if mat.dent_fibre_coeff_mm > 0:
            why = f"no dent past it is measured for a {shape} impactor"
        else:
            why = f"no dent past it is measured for {mat.name}"
        return (
            f"Dent: at least {dent.depth_mm:.2f} mm, a lower bound. E / h^1.5 = {x:.2f} "
            f"J/mm^1.5 is past {knee:g}, where fibre failure under the impactor can set "
            f"in, and {why}. On the two materials tested there (AS4/8552, AS4/3501-6) the "
            "measured dents of 1 mm or more are 2.4 to 18 times this law. The damage may "
            "be visible." + cap
        )
    if dent.capped:
        return f"Dent: {dent.depth_mm:.2f} mm.{cap}"
    return None


def _onset_note(onset: OnsetEstimate, energy_J: float) -> str | None:
    """``AnalysisResults.notes`` entry for an impact within
    ``ONSET_ENERGY_SCATTER`` of the predicted onset energy (issue #232),
    ``None`` outside it."""
    ratio = energy_J / onset.energy_J
    if not 1.0 / ONSET_ENERGY_SCATTER <= ratio <= ONSET_ENERGY_SCATTER:
        return None
    note = (
        f"Near the onset: {energy_J:g} J is {ratio:.2f} times the predicted onset energy, "
        f"{onset.energy_J:.2f} J, below which the model gives no damage. Measured "
        "delamination threshold loads are 0.66 to 1.43 times the predicted ones, about a "
        f"factor of {ONSET_ENERGY_SCATTER:g} in energy. "
    )
    if ratio > 1.0:
        return note + "The panel may be undamaged, and this result conservative."
    note += "This impact may have delaminated the panel. "
    if onset.area_mm2 > 0:
        note += f"Just past the onset the model gives {onset.area_mm2:.0f} mm^2 of damage. "
    return note + (
        "Inspect the panel, or analyse a higher energy, before relying on the undamaged strength."
    )


def _flexible_support_note(
    mat: OrthotropicMaterial, onset: OnsetEstimate, onset_ratio: float
) -> str | None:
    """``AnalysisResults.notes`` entry for a damage area predicted on a
    support much more flexible than the ASTM D7136 window the area law is
    fitted on (issue #233): ``onset_ratio`` is
    ``mapping.support_onset_ratio``. ``None`` below
    ``FLEXIBLE_SUPPORT_ONSET_RATIO``, and for a material whose area grows
    from zero at the onset (``olsson_onset_share = 0``): its law takes the
    onset energy of the support out already."""
    if onset_ratio < FLEXIBLE_SUPPORT_ONSET_RATIO or mat.olsson_onset_share <= 0:
        return None
    return (
        f"Flexible support: damage starts at {onset.energy_J:.1f} J on this support, "
        f"{onset_ratio:.1f} times the {onset.energy_J / onset_ratio:.1f} J of the ASTM D7136 "
        "window (125 x 75 mm, simply supported) on which the damage-area law is fitted. Past "
        "the onset the law gives nearly the same area on any support, while tests found "
        "smaller areas on more flexible ones at the same energy (less than half on a window "
        "twice the size, Sun & Hallett 2017). The area is probably too large here, which errs "
        "on the safe side for the strength; a measured C-scan gives a closer estimate."
    )


#: Impact severity ``E / h^1.5`` (J/mm^1.5) at which the compression
#: coupons in ``validation/datasets`` end: 406 of the 407 are at or below it
#: (the last is Portanova's 48-ply laminate at 85 J, 4.83). The one far
#: past it, Demuts et al.'s 6.3 mm laminate at 124 J (7.75), is predicted
#: 24% too weak. ``tests/analysis/test_severe_impact_note.py`` recounts.
CAI_TESTED_SEVERITY_MAX = 4.8


def _severe_impact_note(lam: Laminate, impact_energy_J: float | None, tier: str) -> str | None:
    """``AnalysisResults.notes`` entry for a closed-form compression strength
    after an impact more severe than those it is checked against; ``None``
    up to ``CAI_TESTED_SEVERITY_MAX`` (to one decimal) and for a damage
    state given without its impact energy. fe3d says the same of its
    damage-zone factor (``_fe3d_zone_note``)."""
    if impact_energy_J is None:
        return None
    severity = impact_severity(impact_energy_J, lam.thickness_mm)
    if severity < CAI_TESTED_SEVERITY_MAX + 0.05:
        return None
    return (
        f"Severe impact: E / h^1.5 = {severity:.2f} J/mm^1.5 is past "
        f"{CAI_TESTED_SEVERITY_MAX:g}, where the compression coupons this strength is "
        "checked against end (406 of 407; the one well past it, at 7.8, was predicted 24% "
        f"too weak). The {tier} compression strength follows from the delaminations alone: "
        "the fibre failure and perforation of such an impact are not in it."
    )


def _tai_note(
    lam: Laminate,
    damage: DamageState,
    panel_width_mm: float,
    transverse_stress_ratio: float = 0.0,
    impact_energy_J: float | None = None,
) -> str:
    """``AnalysisResults.notes`` entry for a TAI run: the equivalent hole,
    what sized it (``impact_energy_J`` for a damage state predicted from an
    impact, else its dent) and what the rule rests on; on a biaxial run
    also the point-stress factor ``F(beta)``."""
    mat = lam.material
    width = transverse_damage_width_mm(damage, panel_width_mm)
    sized_by = (
        {}
        if impact_energy_J is None
        else {"impact_energy_J": impact_energy_J, "thickness_mm": lam.thickness_mm}
    )
    hole = tai_hole(mat, damage, panel_width_mm, **sized_by)
    R = hole.radius_mm
    floor = (
        f"tai_notch_fraction {mat.tai_notch_fraction:g} x {width:.1f} mm footprint "
        f"width across the load"
    )
    cut = f", cut to the {width:.1f} mm footprint width across the load" if hole.capped else ""
    if hole.basis == "energy":
        sized = (
            f"tai_hole_slope_mm {mat.tai_hole_slope_mm:g} x (E / h^1.5 = "
            f"{hole.severity:.2f} - tai_energy_threshold {mat.tai_energy_threshold:g} "
            f"J/mm^1.5){cut}"
        )
    elif hole.basis == "dent":
        sized = (
            f"tai_dent_hole_mm {mat.tai_dent_hole_mm:g} x (dent {damage.dent_depth_mm:.2f} "
            f"mm)^{mat.tai_dent_exponent:g}{cut}"
        )
    elif hole.basis == "core":
        sized = "the damage state's fibre-break core"
    elif hole.severity is not None:
        sized = (
            f"{floor}; E / h^1.5 = {hole.severity:.2f} J/mm^1.5 adds no more "
            f"(tai_energy_threshold {mat.tai_energy_threshold:g})"
        )
    else:
        sized = floor
    note = (
        f"TAI: equivalent hole {2 * R:.2f} mm across ({sized}), "
        f"Whitney-Nuismer point stress at d0 = {mat.wn_d0_mm:g} mm, Kt_inf = "
        f"{lekhnitskii_kt_infinity(lam):.2f}, finite-width corrected for a "
        f"{panel_width_mm:g} mm wide panel."
    )
    if hole.severity is not None:
        note += (
            " The growth of the hole with E / h^1.5 is fitted to one material "
            f"(Portanova 1995, AS4/3501-6, E / h^1.5 from 1.0 to {TAI_TESTED_SEVERITY_MAX:g})."
        )
        if mat.name != "AS4/3501-6" and mat.tai_energy_threshold == _TAI_DEFAULT_THRESHOLD:
            note += (
                f" Its threshold is not measured for {mat.name}: the AS4/3501-6 value "
                f"is assumed, on the cautious side."
            )
        if hole.severity > TAI_TESTED_SEVERITY_MAX:
            note += f" E / h^1.5 = {hole.severity:.2f} is above that range: extrapolated."
    elif damage.dent_depth_mm > 0:
        note += (
            " Without an impact energy the hole follows the dent depth, by a rule "
            "fitted to one material (Portanova 1995, AS4/3501-6, nominal dents of "
            "0.13 to 2.5 mm)."
        )
    else:
        note += (
            " Without an impact energy or a dent depth the fibre damage cannot be "
            "sized: this is the smallest hole, and it over-predicts the strength of "
            "a laminate with broken fibres."
        )
    if transverse_stress_ratio != 0 and R > 0:
        F = biaxial_point_stress_factor(lam, R, mat.wn_d0_mm, transverse_stress_ratio)
        note += (
            f" Biaxial: the point-stress knockdown is multiplied by F = {F:.3f}, the "
            f"Lekhnitskii far-field sigma_y term of the axial stress at the "
            f"characteristic point (0, R + d0); the finite-width correction stays "
            f"uniaxial."
        )
    return note


def _biaxial_note(
    tier: str,
    loading: LoadingMode,
    transverse_stress_ratio: float,
    residual_uniaxial_MPa: float,
    interaction_factor: float,
    semi_detail: str = "",
) -> str:
    """``AnalysisResults.notes`` entry of every biaxial run (D12 of the
    #115 design): experimental and unvalidated, the load ray, and the tier's
    assumption (for ``semi_analytical`` followed by ``semi_detail``, see
    :func:`_semi_biaxial_detail`)."""
    beta = transverse_stress_ratio
    s = 1 if loading == "tension" else -1
    note = (
        f"Biaxial sigma_y/sigma_x = {beta:+.2f}: experimental, not validated (no "
        f"biaxial residual-strength data); the load is the ray (sigma_x, sigma_y) = "
        f"lambda * ({s:+d}, {s * beta:+.2f}), the strength fields are |sigma_x| at "
        f"failure along it and pristine_strength_MPa is the ply-discount envelope "
        f"along it"
    )
    if loading == "tension" and beta > 0:
        note += (
            " (under biaxial tension it may end when every ply has cracked, "
            "conservative where the fibres could carry on; see Limitations)"
        )
    if tier == "empirical" and loading == "compression":
        note += (
            "; empirical CAI assumes the Soutis knockdown does not depend on the "
            "ratio (homothetic: residual = knockdown x pristine along the ray)"
        )
    elif tier == "empirical":
        note += (
            "; empirical TAI adds the far-field sigma_y term at the hole's "
            "characteristic point (see the TAI note)"
        )
    elif tier == "semi_analytical":
        bound = (
            "the homothetic Soutis bound of the empirical tier"
            if loading == "compression"
            else "the fibre-damage hole with the far-field sigma_y term (see the TAI note)"
        )
        note += (
            "; semi_analytical puts the film's lateral stress and shear (the "
            "sublaminate's A times the laminate's strain, as in the uniaxial model) "
            "into the clamped-ellipse buckling and the 2D "
            f"blister, and takes the lower of {bound} and the growth stress" + semi_detail
        )
    elif tier == "fe3d":
        channels = (
            "takes the lower of that and semi_analytical's biaxial growth stress"
            if loading == "compression"
            else "notches the fibre damage by 1 / (knockdown x F) (see the TAI note), and "
            "takes the lower of that and semi_analytical's biaxial growth stress when a "
            "film is compressed along some axis"
        )
        note += (
            "; fe3d superposes two linear solves of each mesh, x platens with the y "
            "edges free and y platens with the x faces held, to the ratio of the "
            "face-averaged reaction stresses (near the damage the local ratio differs), "
            "scales first-ply failure along the ray, and " + channels + "; the damage "
            "zone is softened for the sense of sigma_x alone, as in the uniaxial model, "
            "and E11_knockdown is the uniaxial (x solve) one"
        )
    return note + (
        f"; biaxial_interaction_factor {interaction_factor:.3f} = residual over the "
        f"uniaxial residual strength {residual_uniaxial_MPa:.1f} MPa."
    )


def _semi_biaxial_detail(
    sa_result: SemiAnalyticalResult,
    lam: Laminate,
    cfg: AnalysisConfig,
) -> str:
    """The growing interface and the whole-panel buckling load of a biaxial
    ``semi_analytical`` run, for :func:`_biaxial_note`."""
    growth = sa_result.growth
    if growth is None:
        detail = (
            ": no delamination grows (every film is in tension along both axes)"
            if cfg.loading == "tension"
            else ": no delamination grows"
        )
    else:
        other = "y" if growth.film_stress_axis == "x" else "x"
        detail = (
            f": interface {growth.interface_index} grows at |sigma_x| = "
            f"{growth.growth_stress_MPa:.1f} MPa along its {growth.growth_axis} axis; its "
            f"film is more compressed along {growth.film_stress_axis}, with "
            f"{growth.film_stress_ratio:+.3f} times that compression along {other}, and "
            f"buckles at a film stress of {growth.film_buckling_stress_MPa:.1f} MPa"
        )
    panel = cfg.panel
    N_panel = panel_buckling_load(
        lam,
        panel.Lx_mm,
        panel.Ly_mm,
        panel.boundary,
        loading=cfg.loading,
        transverse_stress_ratio=cfg.transverse_stress_ratio,
    )
    if math.isfinite(N_panel):
        factor = (
            ""
            if panel.boundary == "simply_supported"
            else f" times the {panel.boundary} panel factor, a uniaxial ratio"
        )
        detail += (
            f"; the whole panel buckles at |sigma_x| = {N_panel / lam.thickness_mm:.1f} MPa "
            f"along the ray (simply supported Rayleigh-Ritz{factor}; reported only, "
            f"not in the residual)"
        )
    return detail


def _fe3d_stiffness(Ex_damaged: float, Ex_undamaged: float, sense: str) -> tuple[float, str]:
    """fe3d's E11 knockdown, the damaged over the undamaged panel's secant
    axial modulus (capped at 1 against solver round-off: softening can only
    lower the reaction force at a prescribed end strain), and its
    ``AnalysisResults.notes`` line."""
    knockdown = min(1.0, Ex_damaged / Ex_undamaged)
    note = (
        f"fe3d E11 knockdown {knockdown:.3f} = damaged {Ex_damaged:.0f} MPa / undamaged "
        f"{Ex_undamaged:.0f} MPa (the whole panel's secant axial modulus in {sense}, "
        f"from the first-ply failure solves), applied to pristine_E11_MPa; fe3d does "
        f"not compute E22 or G12, and no stiffness measurement validates it"
    )
    return knockdown, note


def _growth_stress(growth: SublaminateGrowth | None) -> float:
    """The growth stress of ``growth`` (MPa), ``inf`` for ``None``."""
    return growth.growth_stress_MPa if growth is not None else math.inf


def _first_growth_note(first: FirstGrowth, residual_MPa: float) -> str | None:
    """``AnalysisResults.notes`` entry when a delamination may start to grow
    before the panel fails (issue #230), ``None`` when even the low end of
    the tested range is above the residual strength."""
    low, high = FIRST_GROWTH_TESTED_RANGE
    if low * first.stress_MPa >= residual_MPa:
        return None
    note = (
        f"First growth: the delamination at interface {first.interface_index} is predicted "
        f"to start growing at {first.stress_MPa:.1f} MPa, "
    )
    if first.stress_MPa < residual_MPa:
        note += f"below the residual strength of {residual_MPa:.1f} MPa. "
    else:
        note += (
            f"above the residual strength of {residual_MPa:.1f} MPa, but it may start "
            f"lower, from {low * first.stress_MPa:.1f} MPa. "
        )
    return note + (
        f"Planted delaminations in tests started to grow at {low:g} to {high:g} of the "
        "predicted stress. Growth is not failure: measured impact coupons carried up to "
        f"{FIRST_GROWTH_CARRIED_MAX:g} times it. Where no growth is allowed, substantiate it "
        "by test."
    )


def _fe3d_zone_note(config: AnalysisConfig) -> str:
    """``AnalysisResults.notes`` entry of fe3d's damage-zone factor (issue
    #235)."""
    note = f"fe3d damage zone: in-plane stiffness x {zone_inplane_factor(config):.3g}"
    severity = zone_severity(config)
    low, high = ZONE_TESTED_SEVERITY
    if severity is None:
        return note + (
            f", the value at an impact severity E / h^1.5 of {ZONE_REFERENCE_SEVERITY:g} "
            "J/mm^1.5: the damage state comes without an impact energy. fe3d is then too "
            "weak for a light impact and too strong for a severe one"
        )
    note += f", for an impact severity E / h^1.5 of {severity:.2f} J/mm^1.5"
    if not low <= severity <= high:
        note += f" (held at the end of the tested range, {low:g} to {high:g})"
    return note


def _thick_layer_note(
    lam: Laminate, tier: str, loading: LoadingMode, predicted_damage: bool
) -> str | None:
    """``AnalysisResults.notes`` entry for a laminate with thick layers of
    same-angle plies (issue #233); ``None`` where they change nothing, or
    the area by under 5% (tape just over the limit)."""
    factor = lam.thick_layer_factor
    strength = tier != "fe3d" and loading == "compression"
    if factor < 1.05 or not (predicted_damage or strength):
        return None
    limit = lam.material.olsson_layer_thickness_mm
    note = (
        f"Thick layers: the same-angle plies form layers {lam.layer_thickness_mm:.2f} mm thick "
        f"on average. Above {limit:g} mm "
    )
    if predicted_damage:
        note += f"the damage area is taken in proportion, here {factor:.2f} times larger"
        if strength:
            note += (
                "; the strength does not count that part, since blocked plies delaminate more "
                "but lose hardly more strength"
            )
    else:
        note += (
            f"the damage area is larger for the same loss of strength, so the strength counts "
            f"1/{factor:.2f} of the measured area"
        )
    note += (
        f". This rests on one laboratory's tests, of layers 0.36 to "
        f"{LAYER_THICKNESS_TESTED_MAX_MM:g} mm thick"
    )
    if lam.layer_thickness_mm > LAYER_THICKNESS_TESTED_MAX_MM:
        note += "; these are thicker, and count as the thickest tested"
    return note + "."


def _fe3d_growth_note(growth: SublaminateGrowth, transverse_stress_ratio: float) -> str:
    """``AnalysisResults.notes`` entry of fe3d's delamination growth
    channel; on a biaxial run also the film axis."""
    note = (
        f"fe3d delamination growth: interface {growth.interface_index} grows at "
        f"{growth.growth_stress_MPa:.1f} MPa (its sublaminate buckles at a film "
        f"stress of {growth.film_buckling_stress_MPa:.1f} MPa)"
    )
    if transverse_stress_ratio != 0:
        note += (
            f"; biaxial: |sigma_x| along the load ray, the film more compressed along "
            f"{growth.film_stress_axis} (semi_analytical's biaxial growth stress)"
        )
    return note


def _config_snapshot_dict(cfg: AnalysisConfig) -> dict:
    """Serialise an AnalysisConfig for provenance, handling the material union."""
    d = {}
    for name, value in asdict(cfg).items():
        d[name] = value
    if isinstance(cfg.material, OrthotropicMaterial):
        d["material"] = asdict(cfg.material)
    return deepcopy(d)


class BvidAnalysis:
    """Runs one BVID residual-strength analysis for an :class:`AnalysisConfig`.

    ``run()`` resolves the material, builds the laminate, obtains the damage
    state (the config's ``damage``, or :func:`~bvidfe.impact.mapping.impact_to_damage`
    on ``impact_panel`` or ``panel`` for an ``impact``), computes the
    pristine (unnotched) strength and dispatches to the selected tier.

    Examples
    --------
    >>> from bvidfe import AnalysisConfig, BvidAnalysis, ImpactEvent, PanelGeometry
    >>> cfg = AnalysisConfig(
    ...     material="IM7/8552",
    ...     layup_deg=[0, 45, -45, 90, 90, -45, 45, 0],
    ...     ply_thickness_mm=0.152,
    ...     panel=PanelGeometry(150, 100),
    ...     impact=ImpactEvent(energy_J=10.0),
    ... )
    >>> result = BvidAnalysis(cfg).run()
    >>> round(result.knockdown, 2)
    0.45
    """

    def __init__(self, config: AnalysisConfig) -> None:
        self.config = config

    def run(self) -> AnalysisResults:
        """Run the analysis and return an :class:`AnalysisResults`.

        The config is not modified, so ``run()`` can be called again.

        Every ``UserWarning`` raised during the run (e.g.
        ``DPACapClipWarning``, ``DamageOutsidePanelWarning``) is recorded as
        ``"<Category>: <message>"`` in ``AnalysisResults.warnings`` and then
        re-emitted with its original category and location, so the
        caller's warning filters (and ``pytest.warns``) still see it. The
        recording belongs to the calling thread: analyses can run in several
        threads at once, each with its own ``warnings`` list.

        Raises
        ------
        bvidfe.analysis.fe_tier.FE3DSizeError
            For ``tier="fe3d"`` when the mesh exceeds ``FE3D_MAX_DOF``.

        Warns
        -----
        SmallMassQuasiStaticWarning, NoInterfaceWarning, DPACapClipWarning, UserWarning
            From the impact mapping (impact-driven configs), see
            :func:`~bvidfe.impact.mapping.impact_to_damage`.
        DamageOutsidePanelWarning
            When a delamination centroid lies outside the panel, or the
            damage extends past its edges by more than
            ``DAMAGE_OFF_PANEL_FRACTION`` of its area.
        """
        # Record everything; the caller's filters apply on re-emission.
        with record_warnings() as caught, _shared_films():
            result = self._run()
        recorded: list[str] = []
        for w in caught:
            if issubclass(w.category, UserWarning):
                text = f"{w.category.__name__}: {w.message}"
                if text not in recorded:
                    recorded.append(text)
        result.warnings.extend(recorded)
        reemit(caught)
        return result

    def _run(self) -> AnalysisResults:
        beta = self.config.transverse_stress_ratio
        mat = _resolve_material(self.config.material)
        lam = Laminate(
            material=mat,
            layup_deg=self.config.layup_deg,
            ply_thickness_mm=self.config.ply_thickness_mm,
        )
        damage = self._resolve_damage(lam)
        dent = self._dent_estimate(lam, damage)
        onset = self._onset_estimate(lam)
        _warn_damage_outside_panel(damage, self.config.panel.Lx_mm, self.config.panel.Ly_mm)
        sigma_0 = _pristine_strength(lam, self.config.loading, beta)
        notes: list[str] = []
        E11_knockdown: float | None = None
        fe3d_uniaxial: float | None = None

        if self.config.tier == "empirical":
            sigma = self._empirical(lam, damage, sigma_0, beta)
            buckling_eigs = None
            critical_interface = None
            field_results = None
        elif self.config.tier == "semi_analytical":
            sa_result = self._semi_analytical(lam, damage, sigma_0, beta)
            sigma = sa_result.residual_strength_MPa
            critical_interface = sa_result.critical_interface_index
            N_cr = sa_result.critical_buckling_load_N
            buckling_eigs = [N_cr] if N_cr is not None else None
            field_results = None
        elif self.config.tier == "fe3d":
            (
                sigma,
                buckling_eigs,
                critical_interface,
                fe3d_notes,
                E11_knockdown,
                fe3d_uniaxial,
            ) = self._fe3d(lam, damage, sigma_0)
            notes.extend(fe3d_notes)
            field_results = None
        else:
            raise NotImplementedError(f"tier '{self.config.tier}' is not recognized")
        first: FirstGrowth | None = None
        if self.config.tier != "empirical" and (self.config.loading == "compression" or beta < 0):
            # Where the tier has a delamination growth bound. Reported, not
            # used in the strength (#230).
            first = weakest_first_growth(
                lam, damage, loading=self.config.loading, transverse_stress_ratio=beta
            )
        sigma_y_0: float | None = None
        sigma_y: float | None = None
        interaction_factor: float | None = None
        if beta != 0:
            # The uniaxial residual on the same damage: for the closed-form
            # tiers a second evaluation (for semi_analytical a second growth
            # solve), for fe3d from the basis X solves of the run itself.
            s = 1.0 if self.config.loading == "tension" else -1.0
            sigma_0_uniaxial = _pristine_strength(lam, self.config.loading)
            semi_detail = ""
            if fe3d_uniaxial is not None:
                sigma_uniaxial = fe3d_uniaxial
            elif self.config.tier == "semi_analytical":
                sigma_uniaxial = self._semi_analytical(
                    lam, damage, sigma_0_uniaxial
                ).residual_strength_MPa
                semi_detail = _semi_biaxial_detail(sa_result, lam, self.config)
            else:
                sigma_uniaxial = self._empirical(lam, damage, sigma_0_uniaxial, 0.0)
            interaction_factor = float(sigma / sigma_uniaxial if sigma_uniaxial > 0 else 0.0)
            sigma_y_0 = float(s * beta * sigma_0)
            sigma_y = float(s * beta * sigma)
            notes.insert(
                0,
                _biaxial_note(
                    self.config.tier,
                    self.config.loading,
                    beta,
                    sigma_uniaxial,
                    interaction_factor,
                    semi_detail,
                ),
            )
        if self.config.loading == "tension" and self.config.tier != "fe3d":
            notes.append(
                _tai_note(lam, damage, self.config.panel.Ly_mm, beta, self._impact_energy_J())
            )
        if (
            self.config.loading == "compression"
            and self.config.tier != "fe3d"
            and damage.delaminations
        ):
            severe_note = _severe_impact_note(lam, self._impact_energy_J(), self.config.tier)
            if severe_note:
                notes.append(severe_note)
        first_note = None if first is None else _first_growth_note(first, float(sigma))
        if first_note:
            notes.append(first_note)
        if damage.delaminations:
            layer_note = _thick_layer_note(
                lam, self.config.tier, self.config.loading, self.config.damage is None
            )
            if layer_note:
                notes.append(layer_note)
        if onset is not None:
            assert self.config.impact is not None
            onset_note = _onset_note(onset, self.config.impact.energy_J)
            if onset_note and lam.n_plies > 1 and mat.olsson_alpha > 0:
                notes.append(onset_note)
            if damage.delaminations:
                support_note = _flexible_support_note(
                    mat,
                    onset,
                    support_onset_ratio(
                        self.config.impact, lam, self.config.impact_panel or self.config.panel
                    ),
                )
                if support_note:
                    notes.append(support_note)
        if dent is not None:
            impact_panel = self.config.impact_panel or self.config.panel
            assert self.config.impact is not None
            dent_note = _dent_note(
                mat,
                dent,
                self.config.impact.impactor.shape,
                min(impact_panel.Lx_mm, impact_panel.Ly_mm),
            )
            if dent_note:
                notes.append(dent_note)
        # Residual stiffness (issue #114): CLT moduli for every tier, the
        # E11 residual from fe3d's reaction-force ratio only.
        E11_0, E22_0, G12_0, _ = lam.effective_engineering_constants()

        return AnalysisResults(
            residual_strength_MPa=sigma,
            pristine_strength_MPa=sigma_0,
            knockdown=sigma / sigma_0 if sigma_0 > 0 else 0.0,
            damage=damage,
            dpa_mm2=damage.projected_damage_area_mm2,
            tier_used=self.config.tier,
            config_snapshot=_config_snapshot_dict(self.config),
            buckling_eigenvalues=buckling_eigs,
            critical_sublaminate=critical_interface,
            field_results=field_results,
            notes=notes,
            pristine_E11_MPa=float(E11_0),
            residual_E11_MPa=None if E11_knockdown is None else float(E11_0 * E11_knockdown),
            E11_knockdown=E11_knockdown,
            pristine_E22_MPa=float(E22_0),
            pristine_G12_MPa=float(G12_0),
            pristine_transverse_stress_MPa=sigma_y_0,
            residual_transverse_stress_MPa=sigma_y,
            biaxial_interaction_factor=interaction_factor,
            dent_basis=None if dent is None else dent.basis,
            onset_energy_J=None if onset is None else onset.energy_J,
            first_growth_stress_MPa=None if first is None else first.stress_MPa,
            first_growth_interface=None if first is None else first.interface_index,
        )

    def _fe3d(
        self, lam: Laminate, damage: DamageState, sigma_0: float
    ) -> tuple[float, list[float] | None, int | None, list[str], float, float | None]:
        """fe3d residual strength on the shared pristine scale.

        fe3d's first-ply-failure stress (on the 3D mesh) is not the same
        quantity as ``_pristine_strength``, so dividing one by the other
        reported a knockdown below 1 for an undamaged panel. It is instead
        taken as fe3d's damaged over its own undamaged first-ply failure,
        applied to ``sigma_0``, so that ``pristine_strength_MPa`` stays the
        same for every tier and ``knockdown = residual / pristine`` still
        holds. This costs a second fe3d solve on the undamaged mesh.

        In compression the delamination growth stress is a closed-form
        far-field stress, the one ``semi_analytical`` uses, so it is compared
        with the normalised first-ply failure as it is, not rescaled:
        ``residual = min(sigma_growth, sigma_0 * FPF_damaged / FPF_undamaged)``
        (issue #166; the growth stress used to be rescaled by
        ``sigma_0 / FPF_undamaged`` too, which put fe3d above
        ``semi_analytical`` wherever growth governs). Buckling onset (whole
        panel or sublaminate) is reported but does not enter the residual;
        see ``fe3d_cai``.

        The same two solves give the E11 knockdown: the damaged over the
        undamaged panel's secant axial modulus (loaded-edge reaction force
        at the same end strain), recorded in ``notes`` with the raw moduli.

        Biaxial (``transverse_stress_ratio != 0``, experimental, issue
        #115): each mesh also gets the transverse basis solve, and the
        failure stresses are ``|sigma_x|`` at first-ply failure along the
        load ray (``fe_tier._ratio_displacement``); the growth stress is
        ``semi_analytical``'s biaxial one. The uniaxial residual, for
        ``biaxial_interaction_factor``, comes from the same meshes' x
        solves (an ``fe3d_basis_cache``), so the run solves four systems,
        not six.

        Returns ``(residual_MPa, buckling_eigenvalues, critical_interface,
        notes, E11_knockdown, uniaxial_residual_MPa)``, the last ``None``
        at ``transverse_stress_ratio == 0``.
        """
        undamaged = DamageState(delaminations=[], dent_depth_mm=0.0)
        if self.config.transverse_stress_ratio == 0:
            cache: ContextManager = nullcontext()
        else:
            # One entry: each mesh's ratio and uniaxial evaluations are
            # consecutive, so the damaged mesh is released before the
            # undamaged one is built (an enclosing sweep's cache is reused).
            cache = fe3d_basis_cache(max_entries=1)
        with cache:
            if self.config.loading != "compression":
                return self._fe3d_tai(lam, damage, undamaged, sigma_0)
            return self._fe3d_cai(lam, damage, undamaged, sigma_0)

    def _fe3d_cai(
        self, lam: Laminate, damage: DamageState, undamaged: DamageState, sigma_0: float
    ) -> tuple[float, list[float] | None, int | None, list[str], float, float | None]:
        """fe3d compression after impact, see ``_fe3d``."""
        cfg = self.config
        beta = cfg.transverse_stress_ratio
        cfg_uniaxial = replace(cfg, transverse_stress_ratio=0.0)
        growth, fpf_damaged, Ex_damaged = fe3d_cai_channels_and_modulus(cfg, damage, lam, math.inf)
        if beta != 0:
            growth_0, fpf_damaged_0, _ = fe3d_cai_channels_and_modulus(
                cfg_uniaxial, damage, lam, math.inf
            )
        _, fpf_undamaged, Ex_undamaged = fe3d_cai_channels_and_modulus(
            cfg, undamaged, lam, math.inf
        )
        uniaxial: float | None = None
        if beta != 0:
            _, fpf_undamaged_0, _ = fe3d_cai_channels_and_modulus(
                cfg_uniaxial, undamaged, lam, math.inf
            )
            uniaxial = min(
                _growth_stress(growth_0),
                _pristine_strength(lam, cfg.loading) * min(1.0, fpf_damaged_0 / fpf_undamaged_0),
            )
        sigma_fpf = sigma_0 * min(1.0, fpf_damaged / fpf_undamaged)
        notes = [
            f"fe3d first-ply failure = damaged {fpf_damaged:.1f} MPa / undamaged "
            f"{fpf_undamaged:.1f} MPa (fe3d's own failure stresses), applied to "
            f"pristine_strength_MPa: {sigma_fpf:.1f} MPa"
        ]
        E11_knockdown, stiffness_note = _fe3d_stiffness(Ex_damaged, Ex_undamaged, "compression")
        notes.append(stiffness_note)
        if damage.delaminations:
            notes.append(_fe3d_zone_note(cfg))
        critical_interface = None
        sigma_growth = _growth_stress(growth)
        if growth is not None and math.isfinite(sigma_growth):
            critical_interface = growth.interface_index
            notes.append(_fe3d_growth_note(growth, beta))
        if sigma_growth < sigma_fpf:
            notes.append(
                f"fe3d CAI: delamination growth governs ({sigma_growth:.1f} MPa, below "
                f"first-ply failure at {sigma_fpf:.1f} MPa)"
            )
        elif math.isfinite(sigma_growth):
            notes.append(
                f"fe3d CAI: first-ply failure governs ({sigma_fpf:.1f} MPa, below "
                f"delamination growth at {sigma_growth:.1f} MPa)"
            )
        else:
            notes.append(
                f"fe3d CAI: first-ply failure governs ({sigma_fpf:.1f} MPa; no "
                f"delamination grows)"
            )
        _, lambda_crit, buckling_notes = fe3d_cai_buckling(cfg, damage, lam, math.inf)
        notes.extend(buckling_notes)
        buckling_eigs = [lambda_crit] if lambda_crit > 0 else None
        return (
            float(min(sigma_growth, sigma_fpf)),
            buckling_eigs,
            critical_interface,
            notes,
            E11_knockdown,
            None if uniaxial is None else float(uniaxial),
        )

    def _fe3d_tai(
        self, lam: Laminate, damage: DamageState, undamaged: DamageState, sigma_0: float
    ) -> tuple[float, list[float] | None, int | None, list[str], float, float | None]:
        """fe3d tension after impact: fe3d's damaged over undamaged
        first-ply failure (``fe3d_tai``, uncapped so that two results above
        ``_pristine_strength`` still keep their true ratio), applied to
        ``sigma_0``; the E11 knockdown in tension as in ``_fe3d``.

        Biaxial (``transverse_stress_ratio != 0``, see ``_fe3d``): the
        fibre-damage notch takes the empirical tier's ``F(beta)``, and
        when a film is compressed along some axis (``beta < 0``) the
        residual is the lower of that and ``semi_analytical``'s biaxial
        growth stress, as in compression."""
        cfg = self.config
        beta = cfg.transverse_stress_ratio
        cfg_uniaxial = replace(cfg, transverse_stress_ratio=0.0)
        sigma_damaged, Ex_damaged = fe3d_tai_and_modulus(cfg, damage, lam, math.inf)
        if beta != 0:
            sigma_damaged_0, _ = fe3d_tai_and_modulus(cfg_uniaxial, damage, lam, math.inf)
        sigma_undamaged, Ex_undamaged = fe3d_tai_and_modulus(cfg, undamaged, lam, math.inf)
        uniaxial: float | None = None
        if beta != 0:
            sigma_undamaged_0, _ = fe3d_tai_and_modulus(cfg_uniaxial, undamaged, lam, math.inf)
            uniaxial = _pristine_strength(lam, cfg.loading) * min(
                1.0, sigma_damaged_0 / sigma_undamaged_0
            )
        knockdown = min(1.0, sigma_damaged / sigma_undamaged)
        notes = [
            f"fe3d knockdown = damaged {sigma_damaged:.1f} MPa / undamaged "
            f"{sigma_undamaged:.1f} MPa (fe3d's own failure stresses), applied to "
            f"pristine_strength_MPa"
        ]
        E11_knockdown, stiffness_note = _fe3d_stiffness(Ex_damaged, Ex_undamaged, "tension")
        notes.append(stiffness_note)
        if damage.delaminations:
            notes.append(_fe3d_zone_note(cfg))
        hole = tai_fibre_damage_hole(cfg, damage, lam)
        if hole is not None:
            size = (
                "the damage state's fibre-break core, not meshed"
                if damage.fiber_break_radius_mm >= hole[0]
                else "not meshed"
            )
            biaxial = "" if beta == 0 else " (1 / (knockdown x F), F as in the TAI note)"
            effect = (
                "as wide as the panel, so no net section is left"
                if hole[1] <= 0
                else f"a Whitney-Nuismer notch x{1 / hole[1]:.3f}{biaxial} on the stress "
                "of the elements under it"
            )
            notes.append(
                f"fe3d TAI: fibre damage as the closed-form equivalent hole "
                f"({2 * hole[0]:.2f} mm across, {size}), {effect}"
            )
            notes.append(_tai_note(lam, damage, cfg.panel.Ly_mm, beta, self._impact_energy_J()))
        sigma = sigma_0 * knockdown
        critical_interface = None
        if beta != 0:
            # The same call as semi_analytical's (_semi_analytical_tai_result).
            growth = _fe3d_tai_growth(cfg, damage, lam)
            sigma_growth = _growth_stress(growth)
            if growth is not None and math.isfinite(sigma_growth):
                critical_interface = growth.interface_index
                notes.append(_fe3d_growth_note(growth, beta))
                governs = (
                    f"delamination growth governs ({sigma_growth:.1f} MPa, below first-ply "
                    f"failure at {sigma:.1f} MPa)"
                    if sigma_growth < sigma
                    else f"first-ply failure governs ({sigma:.1f} MPa, below delamination "
                    f"growth at {sigma_growth:.1f} MPa)"
                )
                notes.append(f"fe3d TAI: {governs}")
                sigma = min(sigma, sigma_growth)
            elif damage.delaminations:
                notes.append(
                    "fe3d TAI: no delamination grows (every film is in tension along both axes)"
                )
        return (
            float(sigma),
            None,
            critical_interface,
            notes,
            E11_knockdown,
            None if uniaxial is None else float(uniaxial),
        )

    def _onset_estimate(self, lam: Laminate) -> OnsetEstimate | None:
        """The predicted onset of the run's impact, on the panel it was
        impacted on; ``None`` for a supplied damage state."""
        if self.config.damage is not None or self.config.impact is None:
            return None
        return impact_onset_estimate(
            self.config.impact, lam, self.config.impact_panel or self.config.panel
        )

    def _dent_estimate(self, lam: Laminate, damage: DamageState) -> DentEstimate | None:
        """The predicted dent of the run's impact and what it rests on, on
        the panel it was impacted on; ``None`` for a supplied damage state,
        whose dent is an input."""
        if self.config.damage is not None or self.config.impact is None:
            return None
        dent = impact_dent_estimate(
            self.config.impact, lam, self.config.impact_panel or self.config.panel
        )
        # impact_to_damage reports no dent where it predicts no damage at
        # all (e.g. olsson_alpha = 0): keep the two consistent.
        if damage.dent_depth_mm <= 0 < dent.depth_mm:
            return DentEstimate(0.0, "none", dent.severity)
        return dent

    def _resolve_damage(self, lam: Laminate) -> DamageState:
        if self.config.damage is not None:
            return self.config.damage
        assert self.config.impact is not None  # asserted in __post_init__
        panel = self.config.panel
        impact_panel = self.config.impact_panel or panel
        damage = impact_to_damage(self.config.impact, lam, impact_panel)
        if impact_panel is panel:
            return damage
        # Move the damage from the impact panel's frame to the concentric
        # test panel's.
        dx = (panel.Lx_mm - impact_panel.Lx_mm) / 2
        dy = (panel.Ly_mm - impact_panel.Ly_mm) / 2
        return replace(
            damage,
            delaminations=[
                replace(e, centroid_mm=(e.centroid_mm[0] + dx, e.centroid_mm[1] + dy))
                for e in damage.delaminations
            ],
        )

    def _semi_analytical(
        self,
        lam: Laminate,
        damage: DamageState,
        sigma_0: float,
        transverse_stress_ratio: float = 0.0,
    ) -> SemiAnalyticalResult:
        """semi_analytical residual strength for the pristine strength
        ``sigma_0`` along the load ray. Biaxial (``transverse_stress_ratio
        != 0``, experimental): the growth stress of the biaxial film load,
        against the homothetic Soutis bound in compression and the hole
        model with ``F(beta)`` in tension (where a laterally compressed
        film, ``beta < 0``, can grow too)."""
        boundary = self.config.panel.boundary
        if transverse_stress_ratio != 0:
            if self.config.loading == "compression":
                return semi_analytical_cai(
                    lam,
                    damage,
                    sigma_0,
                    boundary=boundary,
                    transverse_stress_ratio=transverse_stress_ratio,
                    law_area_mm2=self._law_area_mm2(lam),
                )
            return _semi_analytical_tai_result(
                lam,
                damage,
                sigma_0,
                self.config.panel.Ly_mm,
                boundary=boundary,
                transverse_stress_ratio=transverse_stress_ratio,
                impact_energy_J=self._impact_energy_J(),
            )
        if self.config.loading == "compression":
            return semi_analytical_cai(
                lam, damage, sigma_0, boundary=boundary, law_area_mm2=self._law_area_mm2(lam)
            )
        # tension: no sublaminate buckling channel — wrap the scalar result
        # so callers consume a uniform ``SemiAnalyticalResult`` shape.
        sigma = semi_analytical_tai(
            lam,
            damage,
            sigma_0,
            self.config.panel.Ly_mm,
            impact_energy_J=self._impact_energy_J(),
        )
        return SemiAnalyticalResult(
            residual_strength_MPa=sigma,
            critical_interface_index=None,
            critical_buckling_load_N=None,
        )

    def _law_area_mm2(self, lam: Laminate) -> float | None:
        """The impact's damage area without the factor for thick layers of
        same-angle plies, for the Soutis bound; ``None`` without such layers
        and for a given damage state (``soutis_damage_area_mm2``)."""
        if self.config.damage is not None or self.config.impact is None:
            return None
        if lam.thick_layer_factor == 1.0:
            return None
        return impact_strength_area_mm2(
            self.config.impact, lam, self.config.impact_panel or self.config.panel
        )

    def _impact_energy_J(self) -> float | None:
        """The impact energy that sizes the TAI hole; ``None`` for a given
        damage state (``tai_hole_inputs``)."""
        return None if self.config.impact is None else self.config.impact.energy_J

    def _empirical(
        self,
        lam: Laminate,
        damage: DamageState,
        sigma_0: float,
        transverse_stress_ratio: float = 0.0,
    ) -> float:
        """Empirical residual strength (MPa) for the pristine strength
        ``sigma_0`` along the load ray. Biaxial (``transverse_stress_ratio
        != 0``, experimental): CAI scales the Soutis knockdown, which does
        not depend on the ratio, onto ``sigma_0`` (homothetic, D6 of the
        #115 design); TAI multiplies the hole's point-stress knockdown by
        the Lekhnitskii factor ``F(beta)`` (D7)."""
        mat = lam.material
        if self.config.loading == "compression":
            dpa = soutis_damage_area_mm2(lam, damage, self._law_area_mm2(lam))
            return soutis_cai(mat, dpa, SOUTIS_REFERENCE_AREA_MM2, sigma_0)
        Kt_inf = lekhnitskii_kt_infinity(lam)
        sized_by = tai_hole_inputs(self.config, lam)
        if transverse_stress_ratio == 0:
            return fibre_damage_tai(
                mat, damage, sigma_0, Kt_inf, self.config.panel.Ly_mm, **sized_by
            )
        return fibre_damage_tai(
            mat,
            damage,
            sigma_0,
            Kt_inf,
            self.config.panel.Ly_mm,
            transverse_stress_ratio=transverse_stress_ratio,
            laminate=lam,
            **sized_by,
        )
