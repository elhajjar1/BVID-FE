"""Nonconformance Report (NCR) with a proposed MRB disposition.

Decision support for the Streamlit app's Export NCR tab, kept out of
``app.py`` so it can be tested: :func:`recommend_disposition` bands an
:meth:`AnalysisResults.to_dict` result into a proposed Material Review
Board (MRB) disposition path, and :func:`build_ncr` assembles the NCR as a
Markdown document and a machine-readable dict. Both are pure: dicts and
an :class:`~bvidfe.analysis.AnalysisConfig` in, text and dicts out.

Disposition bands
-----------------
The knockdown bands below (``KD_USE_AS_IS`` = 0.97, ``KD_SUBSTANTIATE`` =
0.85, ``KD_REPAIR`` = 0.70) are **placeholder engineering-judgement
values, not taken from a cited standard or program document.** Nothing in
CMH-17, AS9100 or an FAA advisory circular sets them; they only order the
recommendation. Likewise ``BVID_DENT_THRESHOLD_MM`` (0.30 mm) is a common
design damage-tolerance value for the barely-visible dent depth, not a
requirement. A program must replace both with its own damage-tolerance
substantiation, and a qualified MRB issues the disposition: the output is
always marked as proposed and requiring review.

A band is chosen on the unrounded knockdown, dent depth and fiber-break
radius. Each is printed with as many decimals as it takes to stand on its
own side of the thresholds, so that the text agrees with the proposal
(0.96999, not "0.970 < 0.97").

The NCR always names the load case and, with an analysis attached, the
source of its damage: predicted from an impact, or a C-scan inspection.

A biaxial analysis (``AnalysisConfig.transverse_stress_ratio`` != 0,
experimental and not validated, issue #115) is recorded as such: the NCR
gives the ratio and the sigma_y at failure, and the recommendation carries
a flag that its knockdown is not validated. A tension analysis carries one
on what sized its fibre-damage hole (issue #229): the impact energy or the
dent depth, by rules fitted to one material, or nothing, in which case the
strength is over-predicted.
"""

from __future__ import annotations

import math
from datetime import datetime, timezone
from decimal import Decimal
from typing import TYPE_CHECKING, Optional

from bvidfe.analysis.semi_analytical import FIRST_GROWTH_TESTED_RANGE
from bvidfe.impact.mapping import ONSET_ENERGY_SCATTER

if TYPE_CHECKING:  # pragma: no cover
    from bvidfe.analysis.config import AnalysisConfig

__all__ = [
    "BVID_DENT_THRESHOLD_MM",
    "DISPOSITION_STATUS",
    "KD_REPAIR",
    "KD_SUBSTANTIATE",
    "KD_USE_AS_IS",
    "build_ncr",
    "recommend_disposition",
]

#: Residual surface-dent depth [mm] above which impact damage is treated as
#: visible (VID) rather than barely visible (BVID). 0.30 mm (~0.012 in) is a
#: common design damage-tolerance value; placeholder, see the module docstring.
BVID_DENT_THRESHOLD_MM = 0.30

#: Knockdown at or above which, with no delamination and a sub-threshold dent
#: and no fibre breakage, Use-As-Is is proposed. Placeholder band.
KD_USE_AS_IS = 0.97

#: Knockdown at or above which (below ``KD_USE_AS_IS``) Use-As-Is with
#: engineering substantiation, or Repair, is proposed. Placeholder band.
KD_SUBSTANTIATE = 0.85

#: Knockdown at or above which (below ``KD_SUBSTANTIATE``) Repair is
#: proposed; below it, structural Repair or Scrap. Placeholder band.
KD_REPAIR = 0.70

#: Status carried by every recommendation.
DISPOSITION_STATUS = "PROPOSED — REQUIRES MRB REVIEW AND APPROVAL"

_LOAD_CASES = {"compression": "compression (CAI)", "tension": "tension (TAI)"}


def _limit_text(limit: float, decimals: int) -> str:
    """A threshold with ``decimals`` decimals, or in full when it has more."""
    text = f"{limit:.{decimals}f}"
    return text if float(text) == limit else repr(limit)


def _value_text(value: float, decimals: int, *limits: float) -> str:
    """``value`` with ``decimals`` decimals, or as many more as it takes for
    the printed number to be on the same side of each limit (at or above,
    or below) as the value itself."""
    for n in range(decimals, 18):
        text = f"{value:.{n}f}"
        if all((float(text) >= limit) == (value >= limit) for limit in limits):
            return text
    return repr(value)


def _knockdown_text(kd: float) -> str:
    return _value_text(kd, 3, KD_USE_AS_IS, KD_SUBSTANTIATE, KD_REPAIR)


def _fiber_break_text(radius_mm: float) -> str:
    # Any radius above 0 is flagged, so it must not be printed as 0.00.
    return _value_text(radius_mm, 2, math.ulp(0.0))


def _damage_source(cfg: "AnalysisConfig") -> tuple[str, dict]:
    """Where the damage of ``cfg`` comes from, as a sentence and a dict."""
    ev = cfg.impact
    if ev is None:
        return (
            "C-scan inspection: delaminations, dent depth and fiber-break radius as "
            "supplied, not predicted by BVID-FE",
            {"kind": "c_scan"},
        )
    loc, window = ev.location_xy_mm, cfg.impact_panel
    if window is None:
        panel = "panel"
    else:
        panel = f"{window.Lx_mm:g} × {window.Ly_mm:g} mm impact panel"
    where = "the centre" if loc is None else f"({loc[0]:g}, {loc[1]:g}) mm from the corner"
    return (
        f"predicted by BVID-FE, not measured, from an impact of {ev.energy_J:g} J "
        f"({ev.impactor.diameter_mm:g} mm {ev.impactor.shape} impactor, {ev.mass_kg:g} kg, "
        f"at {where} of the {panel})",
        {
            "kind": "predicted_from_impact",
            "impact_energy_J": ev.energy_J,
            "impactor_diameter_mm": ev.impactor.diameter_mm,
            "impactor_shape": ev.impactor.shape,
            "impactor_mass_kg": ev.mass_kg,
            "impact_location_mm": None if loc is None else list(loc),
        },
    )


def _format_ply_thickness(t) -> str:
    if isinstance(t, (list, tuple)):
        return ", ".join(f"{x:g}" for x in t) + " mm (per ply)"
    return f"{t:g} mm"


def recommend_disposition(
    result_dict: dict, dent_threshold_mm: float = BVID_DENT_THRESHOLD_MM
) -> dict:
    """Heuristic MRB disposition *recommendation* from BVID-FE outputs.

    This is structured decision support only: it bands the predicted
    strength retention (``KD_*`` placeholder bands, see the module
    docstring), raises the governing flags, and cites the criteria a board
    must check. It does NOT issue an approved disposition — a qualified
    Material Review Board must review, modify, and sign.

    Parameters
    ----------
    result_dict : dict
        :meth:`AnalysisResults.to_dict` output: ``knockdown``, ``dpa_mm2``,
        ``residual_strength_MPa``, ``pristine_strength_MPa``, ``tier_used``
        and ``damage`` (``dent_depth_mm``, ``fiber_break_radius_mm``,
        ``delaminations``); ``dent_basis`` when present. With
        ``"lower_bound"`` a dent below the threshold is not taken as
        barely visible: the predicted depth is a floor, the damage may be
        visible, and Use-As-Is without substantiation is not recommended
        on the strength of it. ``onset_energy_J`` when present: an impact
        predicted to leave no damage at more than half of it is flagged, and
        Use-As-Is without substantiation is not recommended either.
        ``first_growth_stress_MPa`` when present: delamination growth that
        may start below the residual strength is flagged.
    dent_threshold_mm : float
        Detectability threshold: a dent at or above it is flagged visible.

    Returns
    -------
    dict
        ``recommended_path``, ``rationale``, ``criteria`` (list),
        ``flags`` (list), ``knockdown``, ``dent_threshold_mm`` and
        ``status``.
    """
    kd = float(result_dict["knockdown"])
    dent = float(result_dict["damage"]["dent_depth_mm"])
    fbr = float(result_dict["damage"]["fiber_break_radius_mm"])
    n_delam = len(result_dict["damage"]["delaminations"])
    dpa = float(result_dict["dpa_mm2"])
    kd_txt = _knockdown_text(kd)
    dent_limit = _limit_text(dent_threshold_mm, 3)

    # A predicted dent past the material's fibre-failure knee, with no second
    # regime on its card, is a floor (issue #237): below the threshold it
    # does not show the damage to be barely visible.
    dent_may_be_visible = (
        result_dict.get("dent_basis") == "lower_bound" and dent < dent_threshold_mm
    )

    # An undamaged prediction just below the onset energy, inside the scatter
    # of measured thresholds (issue #232), is not evidence of no damage.
    snapshot = result_dict.get("config_snapshot", {})
    impact_J = (snapshot.get("impact") or {}).get("energy_J")
    onset_J = result_dict.get("onset_energy_J")
    may_be_damaged = (
        n_delam == 0
        and impact_J is not None
        and onset_J is not None
        and onset_J / ONSET_ENERGY_SCATTER <= impact_J <= onset_J
    )

    flags: list[str] = []
    if may_be_damaged:
        flags.append(
            f"No damage predicted, but the {impact_J:g} J impact is within a factor "
            f"{ONSET_ENERGY_SCATTER:g} of the predicted onset energy ({onset_J:.2f} J), the "
            "scatter of measured delamination thresholds — the panel MAY BE DELAMINATED: "
            "inspect it (NDI) before treating it as undamaged."
        )
    if dent >= dent_threshold_mm:
        flags.append(
            f"Residual dent {_value_text(dent, 3, dent_threshold_mm)} mm ≥ detectability "
            f"threshold {dent_limit} mm — damage is visible (VID, not "
            "BVID); disposition under the visible-damage damage-tolerance "
            "branch."
        )
    elif dent_may_be_visible:
        flags.append(
            f"Residual dent {_value_text(dent, 3, dent_threshold_mm)} mm is a LOWER BOUND — "
            "the impact is past the severity at which fibre failure under the impactor "
            "can set in, and no dent is measured there for this material or impactor; "
            "on the two materials tested the dents of 1 mm or more are 2.4 to 18 times "
            "deeper than this law. The damage "
            f"may be visible (≥ {dent_limit} mm): measure the dent before treating it as "
            "BVID."
        )
    if fbr > 0.0:
        flags.append(
            f"Fiber breakage present (r ≈ {_fiber_break_text(fbr)} mm) — primary load "
            "path severed; Use-As-Is is not appropriate without structural "
            "substantiation."
        )
    if n_delam > 0:
        flags.append(
            f"{n_delam} delamination(s) modelled — assess sublaminate "
            "stability and growth under spectrum/limit load."
        )
    growth_MPa = result_dict.get("first_growth_stress_MPa")
    residual_MPa = float(result_dict["residual_strength_MPa"])
    if growth_MPa is not None:
        low, high = (f * growth_MPa for f in FIRST_GROWTH_TESTED_RANGE)
        if low < residual_MPa:
            flags.append(
                f"Delamination growth MAY START BEFORE FAILURE — predicted at {growth_MPa:.0f} "
                f"MPa (interface {result_dict.get('first_growth_interface')}); planted "
                f"delaminations in tests started to grow at {FIRST_GROWTH_TESTED_RANGE[0]:g} to "
                f"{FIRST_GROWTH_TESTED_RANGE[1]:g} of the predicted stress, here {low:.0f} to "
                f"{high:.0f} MPa, against a residual strength of {residual_MPa:.0f} MPa. Where "
                "no growth is allowed this, not the knockdown, is the limit: substantiate it "
                "by test."
            )
    if snapshot.get("loading") == "tension":
        if snapshot.get("impact") is not None:
            sized = "the impact energy"
        elif dent > 0.0:
            sized = "the dent depth"
        else:
            sized = ""
        if sized:
            flags.append(
                f"Tension after impact — the broken fibres are sized from {sized}, by "
                "a rule fitted to tests on one material (AS4/3501-6, NASA "
                "CR-198265); for other materials it is an assumption. Substantiate "
                "this knockdown by test before relying on it."
            )
        elif fbr <= 0.0:
            flags.append(
                "Tension after impact — NOT CONSERVATIVE: without an impact energy, "
                "a dent depth or a fibre-break size the broken fibres cannot be "
                "sized, and the residual tension strength is over-predicted when "
                "there are any. Measure the dent, or substantiate this knockdown "
                "by test."
            )
    if result_dict.get("biaxial_interaction_factor") is not None:
        ratio = result_dict.get("config_snapshot", {}).get("transverse_stress_ratio")
        ratio_txt = "" if ratio is None else f" σy/σx = {float(ratio):+.2f}"
        flags.append(
            f"Biaxial load{ratio_txt} — EXPERIMENTAL, NOT VALIDATED: no biaxial "
            "residual-strength data back this knockdown; substantiate it by test "
            "or a validated analysis before relying on it."
        )

    uai, substantiate, repair = (
        _limit_text(limit, 2) for limit in (KD_USE_AS_IS, KD_SUBSTANTIATE, KD_REPAIR)
    )
    if fbr > 0.0:
        path = "Repair"
        band = "fiber breakage present"
    elif (
        kd >= KD_USE_AS_IS
        and dent < dent_threshold_mm
        and not dent_may_be_visible
        and not may_be_damaged
        and n_delam == 0
    ):
        path = "Use-As-Is (UAI)"
        band = f"knockdown {kd_txt} ≥ {uai}, no delamination, sub-threshold dent"
    elif kd >= KD_SUBSTANTIATE:
        path = "Use-As-Is (UAI) with engineering substantiation, or Repair"
        if kd >= KD_USE_AS_IS:
            damage = [f"{n_delam} delamination(s)"] if n_delam else []
            damage += ["a visible dent"] if dent >= dent_threshold_mm else []
            damage += ["a dent that may be visible"] if dent_may_be_visible else []
            damage += ["an impact near the onset energy"] if may_be_damaged else []
            band = f"knockdown {kd_txt} ≥ {uai}, but with {' and '.join(damage)}"
        else:
            band = f"{substantiate} ≤ knockdown {kd_txt} < {uai}"
    elif kd >= KD_REPAIR:
        path = "Repair"
        band = f"{repair} ≤ knockdown {kd_txt} < {substantiate}"
    else:
        path = "Repair (structural) or Scrap"
        band = f"knockdown {kd_txt} < {repair}"

    rationale = (
        f"Predicted residual strength retains {Decimal(kd_txt).scaleb(2)}% of pristine "
        f"({result_dict['residual_strength_MPa']:.1f} MPa vs "
        f"{result_dict['pristine_strength_MPa']:.1f} MPa) at projected "
        f"damage area {dpa:.0f} mm² (analysis tier: "
        f"{result_dict['tier_used']}). Banding: {band}. The board must "
        "confirm a positive Margin of Safety against design ULTIMATE load "
        "(and LIMIT load with no detrimental deformation) for the as-found "
        "damage, including no-growth / arrested-growth substantiation over "
        "the service inspection interval."
    )

    criteria = [
        "Margin of Safety ≥ 0 vs design ultimate load for the as-found "
        "damage state (governing design load case).",
        "Damage-tolerance / no-growth substantiation per CMH-17 Vol. 3 "
        "guidance and the program structural substantiation document.",
        "BVID detectability basis (residual dent depth + NDI/tap-test) "
        f"against the {dent_limit} mm design threshold.",
        "Approved Structural Repair Manual (SRM) limits if a Repair path "
        "is selected; engineering disposition required if outside SRM.",
        "Control of nonconforming output per AS9100 §8.7 and the site MRB procedure.",
    ]

    return {
        "recommended_path": path,
        "rationale": rationale,
        "criteria": criteria,
        "flags": flags,
        "knockdown": kd,
        "dent_threshold_mm": float(dent_threshold_mm),
        "status": DISPOSITION_STATUS,
    }


def build_ncr(
    form: dict,
    cfg: "AnalysisConfig",
    result_dict: Optional[dict],
    rec: Optional[dict],
    *,
    generated_utc: Optional[str] = None,
) -> tuple[str, dict]:
    """Assemble a structured NCR as ``(Markdown document, machine-readable dict)``.

    Parameters
    ----------
    form : dict
        The NCR fields: ``ncr_number``, ``revision``, ``originator``,
        ``date``, ``program``, ``part_number``, ``part_name``,
        ``serial_lot``, ``work_order``, ``quantity``, ``station``,
        ``found_during``, ``nc_type``, ``dimensions`` and ``description``.
    cfg : AnalysisConfig
        Material, layup, ply thickness and panel of the nonconforming part,
        the load case, and the impact or C-scan damage that was analysed.
    result_dict : dict or None
        :meth:`AnalysisResults.to_dict` output, or ``None`` when no analysis
        is attached (the analysis section is then marked pending).
    rec : dict or None
        :func:`recommend_disposition` output, or ``None``.
    generated_utc : str, optional
        Generation timestamp; defaults to now (UTC, ISO 8601). Pass one for
        a reproducible document.
    """
    if generated_utc is None:
        generated_utc = datetime.now(timezone.utc).isoformat(timespec="seconds")
    layup_str = "[" + "/".join(f"{a:g}" for a in cfg.layup_deg) + "]"

    analysis: Optional[dict] = None
    source_txt, source = _damage_source(cfg)
    if result_dict is not None:
        analysis = {
            "tool": "BVID-FE",
            "tier_used": result_dict["tier_used"],
            "damage_source": source,
            "pristine_strength_MPa": result_dict["pristine_strength_MPa"],
            "residual_strength_MPa": result_dict["residual_strength_MPa"],
            "knockdown": result_dict["knockdown"],
            "projected_damage_area_mm2": result_dict["dpa_mm2"],
            "dent_depth_mm": result_dict["damage"]["dent_depth_mm"],
            "dent_basis": result_dict.get("dent_basis"),
            "onset_energy_J": result_dict.get("onset_energy_J"),
            "first_growth_stress_MPa": result_dict.get("first_growth_stress_MPa"),
            "first_growth_interface": result_dict.get("first_growth_interface"),
            "fiber_break_radius_mm": result_dict["damage"]["fiber_break_radius_mm"],
            "n_delaminations": len(result_dict["damage"]["delaminations"]),
            "pristine_transverse_stress_MPa": result_dict.get("pristine_transverse_stress_MPa"),
            "residual_transverse_stress_MPa": result_dict.get("residual_transverse_stress_MPa"),
            "biaxial_interaction_factor": result_dict.get("biaxial_interaction_factor"),
            "notes": list(result_dict.get("notes", [])),
            "warnings": list(result_dict.get("warnings", [])),
        }

    ncr = {
        "ncr_number": form["ncr_number"],
        "revision": form["revision"],
        "originated_by": form["originator"],
        "date": form["date"],
        "program": form["program"],
        "part_number": form["part_number"],
        "part_name": form["part_name"],
        "serial_or_lot": form["serial_lot"],
        "work_order": form["work_order"],
        "quantity_affected": form["quantity"],
        "found_at_station": form["station"],
        "found_during": form["found_during"],
        "nonconformance_type": form["nc_type"],
        "nonconformance_description": form["description"],
        "as_found_dimensions": form["dimensions"],
        "material_configuration": {
            "material": cfg.material,
            "layup_deg": list(cfg.layup_deg),
            "layup_string": layup_str,
            "ply_thickness_mm": cfg.ply_thickness_mm,
            "panel_Lx_mm": cfg.panel.Lx_mm,
            "panel_Ly_mm": cfg.panel.Ly_mm,
            "panel_boundary": cfg.panel.boundary,
            "loading": cfg.loading,
            "transverse_stress_ratio": cfg.transverse_stress_ratio,
        },
        "engineering_analysis": analysis,
        "proposed_disposition": rec,
        "generated_utc": generated_utc,
    }

    lines: list[str] = []
    lines.append(f"# Nonconformance Report — {form['ncr_number']}")
    lines.append("")
    lines.append(
        "> **Decision-support document.** The disposition below is a "
        "structured *recommendation* generated from BVID-FE analysis. It "
        "is NOT an approved disposition. A qualified Material Review Board "
        "must review, modify as required, and approve."
    )
    lines.append("")
    lines.append("## 1. Identification")
    lines.append("")
    lines.append(f"- **NCR number:** {form['ncr_number']}  (rev {form['revision']})")
    lines.append(f"- **Originated by:** {form['originator']}")
    lines.append(f"- **Date:** {form['date']}")
    lines.append(f"- **Program / project:** {form['program']}")
    lines.append(f"- **Part number:** {form['part_number']}")
    lines.append(f"- **Part name:** {form['part_name']}")
    lines.append(f"- **Serial / lot:** {form['serial_lot']}")
    lines.append(f"- **Work order:** {form['work_order']}")
    lines.append(f"- **Quantity affected:** {form['quantity']}")
    lines.append(f"- **Found at / station:** {form['station']}")
    lines.append(f"- **Found during:** {form['found_during']}")
    lines.append("")
    lines.append("## 2. Nonconformance")
    lines.append("")
    lines.append(f"- **Type:** {form['nc_type']}")
    lines.append(f"- **As-found dimensions:** {form['dimensions']}")
    lines.append("")
    lines.append(form["description"] or "_No description provided._")
    lines.append("")
    lines.append("## 3. Material / configuration")
    lines.append("")
    lines.append(f"- **Material:** {cfg.material}")
    lines.append(f"- **Layup:** {layup_str} ({len(cfg.layup_deg)} plies)")
    lines.append(f"- **Ply thickness:** {_format_ply_thickness(cfg.ply_thickness_mm)}")
    lines.append(f"- **Panel:** {cfg.panel.Lx_mm:g} × {cfg.panel.Ly_mm:g} mm, {cfg.panel.boundary}")
    lines.append(f"- **Load case:** {_LOAD_CASES[cfg.loading]}")
    if cfg.transverse_stress_ratio != 0:
        lines.append(
            f"- **Biaxial load:** σy/σx = {cfg.transverse_stress_ratio:+.2f} "
            f"({cfg.loading}) — experimental, not validated"
        )
    lines.append("")
    lines.append("## 4. Engineering analysis (BVID-FE)")
    lines.append("")
    if analysis is None:
        lines.append(
            "_Engineering analysis pending — run a BVID-FE analysis and "
            "regenerate this NCR to attach residual-strength results._"
        )
    else:
        # Against the threshold that the recommendation used, if there is one.
        dent_limit = (rec or {}).get("dent_threshold_mm")
        dent_limits = [] if dent_limit is None else [dent_limit]
        dent_txt = _value_text(analysis["dent_depth_mm"], 3, *dent_limits)
        lines.append(f"- **Analysis tier:** {analysis['tier_used']}")
        lines.append(f"- **Damage source:** {source_txt}")
        lines.append(f"- **Pristine strength:** {analysis['pristine_strength_MPa']:.1f} MPa")
        lines.append(f"- **Residual strength:** {analysis['residual_strength_MPa']:.1f} MPa")
        lines.append(f"- **Knockdown:** {_knockdown_text(analysis['knockdown'])}")
        lines.append(
            f"- **Projected damage area:** {analysis['projected_damage_area_mm2']:.0f} mm²"
        )
        if analysis.get("dent_basis") == "lower_bound":
            lines.append(
                f"- **Dent depth:** at least {dent_txt} mm (a lower bound: the damage "
                "may be visible)"
            )
        else:
            lines.append(f"- **Dent depth:** {dent_txt} mm")
        fiber_break_txt = _fiber_break_text(analysis["fiber_break_radius_mm"])
        lines.append(f"- **Fiber-break radius:** {fiber_break_txt} mm")
        lines.append(f"- **Delaminations modelled:** {analysis['n_delaminations']}")
        if analysis["first_growth_stress_MPa"] is not None:
            lines.append(
                f"- **First delamination growth (not a strength):** predicted at "
                f"{analysis['first_growth_stress_MPa']:.1f} MPa, interface "
                f"{analysis['first_growth_interface']}"
            )
        if analysis["biaxial_interaction_factor"] is not None:
            lines.append(
                f"- **σy at failure (experimental):** "
                f"{analysis['pristine_transverse_stress_MPa']:.1f} MPa pristine, "
                f"{analysis['residual_transverse_stress_MPa']:.1f} MPa residual"
            )
            lines.append(
                f"- **Biaxial interaction factor (experimental):** "
                f"{analysis['biaxial_interaction_factor']:.3f}"
            )
        if analysis["notes"]:
            lines.append("- **Runtime notes:**")
            for n in analysis["notes"]:
                lines.append(f"  - {n}")
        if analysis["warnings"]:
            lines.append("- **Warnings:**")
            for w in analysis["warnings"]:
                lines.append(f"  - {w}")
    lines.append("")
    lines.append("## 5. Proposed disposition (requires MRB review)")
    lines.append("")
    if rec is None:
        lines.append("_No disposition recommendation — attach a BVID-FE analysis first._")
    else:
        lines.append(f"- **Status:** {rec['status']}")
        lines.append(f"- **Recommended path:** {rec['recommended_path']}")
        lines.append("")
        lines.append(f"**Rationale.** {rec['rationale']}")
        lines.append("")
        if rec["flags"]:
            lines.append("**Flags raised:**")
            for fl in rec["flags"]:
                lines.append(f"- {fl}")
            lines.append("")
        lines.append("**Criteria the board must verify:**")
        for c in rec["criteria"]:
            lines.append(f"- {c}")
        lines.append("")
    lines.append("## 6. MRB review & approval")
    lines.append("")
    lines.append("| Role | Name | Disposition concurrence | Signature | Date |")
    lines.append("|------|------|-------------------------|-----------|------|")
    lines.append("| Engineering (stress) |  |  |  |  |")
    lines.append("| Quality |  |  |  |  |")
    lines.append("| Materials & Processes |  |  |  |  |")
    lines.append("| MRB chair |  |  |  |  |")
    lines.append("")
    lines.append(f"_Generated {ncr['generated_utc']} UTC by BVID-FE._")
    lines.append("")

    return "\n".join(lines), ncr
