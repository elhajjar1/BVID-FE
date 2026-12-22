"""A5: the biaxial failure envelope, pristine and damaged, traced by the
load ratio. **Experimental, not validated**: no biaxial residual-strength
data exist (issue #115).

A load ray ``sigma_y / sigma_x = beta`` sweeps the (sigma_x, sigma_y) plane
counterclockwise: the tension half (sigma_x > 0, beta from -1 to 1), then
the compression half (sigma_x < 0, beta from -1 to 1). Along each ray the
envelopes are the failure points of
:func:`~bvidfe.sweep.parametric_sweep.sweep_transverse_ratios`: the
pristine laminate's, and the damaged panel's for each tier. The sectors
where ``|sigma_y| > |sigma_x|`` are outside the ratio range the model
takes (``beta`` in [-1, 1]); the ray crosses them without data.

``build_timeline`` runs the sweep once per tier and loading (the
``semi_analytical`` compression half solves a biaxial growth per ratio,
about 30 s at 21 ratios); ``draw_frame`` interpolates the traced curve
between two rays (drawing only), while every number it prints is the
nearest ray's.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, replace
from typing import Any, ClassVar, Dict, List, Sequence, Tuple, cast

import numpy as np
from matplotlib.axes import Axes
from matplotlib.figure import Figure

from bvidfe.analysis.config import AnalysisConfig
from bvidfe.viz.anim import frame as fr
from bvidfe.viz.anim.timeline import Phase, Schedule, Timeline, lerp
from bvidfe.viz.style import BAND, BASELINE, CATEGORICAL, STATUS, SURFACE, TEXT, TEXT_2

SCENE = "biaxial-envelope"
SUPPORTED_TIERS = ("empirical", "semi_analytical")
DEFAULT_N_RATIOS = 21
HALVES = ("tension", "compression")
# The angle range of each half: tension -45..45 deg, compression 135..225.
_SPAN = {"tension": (-45.0, 45.0), "compression": (135.0, 225.0)}

DEFAULT_SCHEDULE = Schedule(
    (
        Phase("hold_start", 0.04),
        Phase("tension", 0.34, "ease_in_out"),
        Phase("gap", 0.08),  # 45 to 135 deg: |sigma_y| > |sigma_x|, no data
        Phase("compression", 0.34, "ease_in_out"),
        Phase("hold_end", 0.20),
    )
)

Point = Tuple[float, float]  # (sigma_x, sigma_y), MPa, signed


def ray_angle_deg(loading: str, beta: float) -> float:
    """The angle (deg, counterclockwise from +sigma_x) of the load ray:
    -45 to 45 in tension, 135 to 225 in compression."""
    s = 1.0 if loading == "tension" else -1.0
    a = math.degrees(math.atan2(s * beta, s))
    return a + 360.0 if a < 0 and loading == "compression" else a


@dataclass(frozen=True, eq=False)
class Ray:
    """The failure points on one load ray: the pristine laminate's and the
    damaged panel's per tier, with each tier's knockdown."""

    loading: str
    beta: float
    pristine: Point
    damaged: Dict[str, Point]
    knockdown: Dict[str, float]

    @property
    def angle_deg(self) -> float:
        return ray_angle_deg(self.loading, self.beta)


@dataclass(frozen=True, eq=False)
class BiaxialEnvelopeTimeline(Timeline):
    """The rays of both halves, by increasing angle, and the schedule."""

    scene: ClassVar[str] = SCENE
    frame_seconds: ClassVar[float] = 0.18

    config: AnalysisConfig
    tiers: Tuple[str, ...]
    rays: Tuple[Ray, ...]
    schedule: Schedule = DEFAULT_SCHEDULE

    @property
    def tier(self) -> str:
        return ", ".join(self.tiers)

    def half(self, loading: str) -> Tuple[Ray, ...]:
        return tuple(r for r in self.rays if r.loading == loading)

    def angle_at(self, t: float) -> float:
        """The ray's angle (deg) at clip time ``t``."""
        name, u = self.schedule.at(t)
        if name == "hold_start":
            return _SPAN["tension"][0]
        if name == "tension":
            return lerp(*_SPAN["tension"], u)
        if name == "gap":
            return lerp(_SPAN["tension"][1], _SPAN["compression"][0], u)
        if name == "compression":
            return lerp(*_SPAN["compression"], u)
        return _SPAN["compression"][1]

    def ray_at(self, t: float) -> Ray:
        """The ray whose numbers the frame prints: the nearest in angle, in
        the half the ray is in (or last left)."""
        angle = self.angle_at(t)
        loading = "tension" if angle <= 90.0 else "compression"
        half = self.half(loading)
        return min(half, key=lambda r: abs(r.angle_deg - angle))

    def draw(self, fig: Figure, t: float) -> None:
        draw_frame(fig, self, t)


# ---- Model -----------------------------------------------------------------


def check_config(cfg: AnalysisConfig, tiers: Sequence[str]) -> None:
    if not isinstance(cfg, AnalysisConfig):
        raise ValueError(f"expected an AnalysisConfig (got {type(cfg).__name__})")
    bad = [t for t in tiers if t not in SUPPORTED_TIERS]
    if not tiers or bad:
        raise ValueError(
            f"tiers must be some of {', '.join(SUPPORTED_TIERS)} (got {list(tiers)}); fe3d "
            "would solve four finite-element models per ratio"
        )


def build_timeline(
    cfg: AnalysisConfig,
    tiers: Sequence[str] = SUPPORTED_TIERS,
    *,
    n_ratios: int = DEFAULT_N_RATIOS,
    schedule: Schedule = DEFAULT_SCHEDULE,
) -> BiaxialEnvelopeTimeline:
    """Sweep the load ratio of ``cfg`` over ``n_ratios`` values from -1 to
    1, in tension and in compression, for each of ``tiers``, and return
    the timeline. ``cfg.loading``, ``cfg.tier`` and
    ``cfg.transverse_stress_ratio`` are not read: the clip sweeps them."""
    from bvidfe.sweep.parametric_sweep import sweep_transverse_ratios

    tiers = tuple(dict.fromkeys(tiers))
    check_config(cfg, tiers)
    if isinstance(n_ratios, bool) or not isinstance(n_ratios, int) or n_ratios < 3:
        raise ValueError(f"n_ratios must be an integer >= 3 (got {n_ratios!r})")
    betas = [float(b) for b in np.linspace(-1.0, 1.0, n_ratios)]
    rays: List[Ray] = []
    for loading in HALVES:
        s = 1.0 if loading == "tension" else -1.0
        frames = {
            tier: sweep_transverse_ratios(
                replace(
                    cfg,
                    tier=cast(Any, tier),
                    loading=cast(Any, loading),
                    transverse_stress_ratio=0.0,
                ),
                betas,
            )
            for tier in tiers
        }
        ref = frames[tiers[0]]
        for i, beta in enumerate(betas):
            p = (s * float(ref["pristine_MPa"].iloc[i]), float(ref["pristine_sigma_y_MPa"].iloc[i]))
            damaged = {
                tier: (
                    s * float(df["residual_MPa"].iloc[i]),
                    float(df["residual_sigma_y_MPa"].iloc[i]),
                )
                for tier, df in frames.items()
            }
            kd = {tier: float(df["knockdown"].iloc[i]) for tier, df in frames.items()}
            rays.append(Ray(loading, float(beta), p, damaged, kd))
    rays.sort(key=lambda r: r.angle_deg)
    return BiaxialEnvelopeTimeline(config=cfg, tiers=tiers, rays=tuple(rays), schedule=schedule)


# ---- Drawing -----------------------------------------------------------------

_PLOT = (150, 200, 720, 720)  # left, top, width, height (square)
_RIGHT_X = 1000
_TIER_COLOURS = {"empirical": CATEGORICAL[0], "semi_analytical": CATEGORICAL[1]}


def _radius_limit(tl: BiaxialEnvelopeTimeline) -> float:
    r = max(math.hypot(*ray.pristine) for ray in tl.rays)
    return 1.12 * r


def _traced(rays: Sequence[Ray], pick, angle: float) -> np.ndarray:
    """The points of one envelope on ``rays`` (one half, by angle) up to
    ``angle``, the last interpolated in polar coordinates (drawing only)."""
    pts = []
    for a, b in zip(rays, rays[1:]):
        if a.angle_deg > angle:
            break
        pts.append(pick(a))
        if a.angle_deg <= angle < b.angle_deg:
            w = (angle - a.angle_deg) / (b.angle_deg - a.angle_deg)
            ra, rb = math.hypot(*pick(a)), math.hypot(*pick(b))
            r = lerp(ra, rb, w)
            th = math.radians(angle)
            pts.append((r * math.cos(th), r * math.sin(th)))
            break
    else:
        if rays and rays[-1].angle_deg <= angle:
            pts.append(pick(rays[-1]))
    return np.array(pts, dtype=float).reshape(-1, 2)


def _plot(fig: Figure, tl: BiaxialEnvelopeTimeline, t: float) -> Axes:
    left, top, width, height = _PLOT
    ax = fr.px_axes(fig, left, top, width, height)
    fr.style_axes(ax, grid=True)
    R = _radius_limit(tl)
    ax.set_xlim(-R, R)
    ax.set_ylim(-R, R)
    ax.set_aspect("equal")
    ax.axhline(0.0, color=BASELINE, linewidth=fr.lw(1.5), zorder=1)
    ax.axvline(0.0, color=BASELINE, linewidth=fr.lw(1.5), zorder=1)
    # The sectors outside the ratio range, |sigma_y| > |sigma_x|.
    for sgn in (1.0, -1.0):
        ax.fill([0.0, -R, R], [0.0, sgn * R, sgn * R], color=BAND, zorder=0, linewidth=0)
    ax.text(
        0.0,
        0.93 * R,
        "|σy| > |σx|: outside the ratio range",
        fontsize=fr.pt(fr.CAPTION_PX),
        color=TEXT_2,
        ha="center",
        va="center",
    )
    ax.set_xlabel("σx (MPa)", fontsize=fr.pt(fr.AXIS_PX), color=TEXT_2)
    ax.set_ylabel("σy (MPa)", fontsize=fr.pt(fr.AXIS_PX), color=TEXT_2)
    ax.text(
        0.98 * R,
        -0.04 * R,
        "tension",
        fontsize=fr.pt(fr.CAPTION_PX),
        color=TEXT_2,
        ha="right",
        va="top",
    )
    ax.text(
        -0.98 * R,
        -0.04 * R,
        "compression",
        fontsize=fr.pt(fr.CAPTION_PX),
        color=TEXT_2,
        ha="left",
        va="top",
    )

    angle = tl.angle_at(t)
    for loading in HALVES:
        half = tl.half(loading)
        lo = _SPAN[loading][0]
        if angle < lo:
            continue
        pr = _traced(half, lambda r: r.pristine, angle)
        if len(pr):
            ax.plot(
                pr[:, 0],
                pr[:, 1],
                color=TEXT_2,
                linewidth=fr.lw(2.2),
                linestyle=(0, (5, 3)),
                zorder=3,
            )
        for k, tier in enumerate(tl.tiers):
            pts = _traced(half, lambda r, tier=tier: r.damaged[tier], angle)
            if not len(pts):
                continue
            colour = _TIER_COLOURS[tier]
            if k == 0:
                ax.plot(
                    pts[:, 0], pts[:, 1], color=colour, linewidth=fr.lw(6.0), alpha=0.35, zorder=4
                )
            else:
                ax.plot(pts[:, 0], pts[:, 1], color=colour, linewidth=fr.lw(2.4), zorder=5)
    # The load ray, and the failure points on it.
    th = math.radians(angle)
    ax.plot(
        [0.0, R * math.cos(th)], [0.0, R * math.sin(th)], color=TEXT, linewidth=fr.lw(1.6), zorder=6
    )
    loading = "tension" if angle <= 90.0 else "compression"
    lo, hi = _SPAN[loading]
    if lo <= angle <= hi:
        half = tl.half(loading)
        for pick, colour, face in [(lambda r: r.pristine, TEXT_2, SURFACE)] + [
            (lambda r, tier=tier: r.damaged[tier], _TIER_COLOURS[tier], _TIER_COLOURS[tier])
            for tier in tl.tiers
        ]:
            pts = _traced(half, pick, angle)
            if len(pts):
                ax.plot(
                    [pts[-1, 0]],
                    [pts[-1, 1]],
                    marker="o",
                    markersize=fr.pt(13),
                    markerfacecolor=face,
                    markeredgecolor=colour,
                    markeredgewidth=fr.lw(2.2),
                    zorder=7,
                )
    return ax


def _panel(fig: Figure, tl: BiaxialEnvelopeTimeline, t: float) -> None:
    ray = tl.ray_at(t)
    x0, right = _RIGHT_X, fr.W - fr.MARGIN
    in_gap = tl.schedule.at(t)[0] == "gap"
    side = "tension, σx > 0" if ray.loading == "tension" else "compression, σx < 0"
    fr.text_px(
        fig,
        x0,
        200,
        f"Load ray σy/σx = {ray.beta:+.2f}",
        fr.PANEL_PX,
        TEXT,
        weight="bold",
        ha="left",
    )
    fr.text_px(
        fig,
        x0,
        232,
        side + ("  (the ray is crossing the sector without data)" if in_gap else ""),
        fr.CAPTION_PX + 2,
        TEXT_2,
        ha="left",
    )
    fr.text_px(fig, right - 230, 290, "σx (MPa)", fr.CAPTION_PX + 2, TEXT_2, ha="right")
    fr.text_px(fig, right - 110, 290, "σy (MPa)", fr.CAPTION_PX + 2, TEXT_2, ha="right")
    fr.text_px(fig, right, 290, "knockdown", fr.CAPTION_PX + 2, TEXT_2, ha="right")
    fr.hline_px(fig, 306, x0, right)
    rows = [("pristine", TEXT_2, ray.pristine, None)] + [
        (tier, _TIER_COLOURS[tier], ray.damaged[tier], ray.knockdown[tier]) for tier in tl.tiers
    ]
    y = 344.0
    for name, colour, (sx, sy), kd in rows:
        fr.text_px(fig, x0, y, "●", fr.PANEL_PX, colour, ha="left")
        fr.text_px(
            fig,
            x0 + 30,
            y,
            name if name == "pristine" else f"damaged, {name}",
            fr.CAPTION_PX + 4,
            TEXT,
            ha="left",
        )
        fr.text_px(fig, right - 230, y, f"{sx:.0f}", fr.CAPTION_PX + 4, TEXT, ha="right")
        fr.text_px(fig, right - 110, y, f"{sy:.0f}", fr.CAPTION_PX + 4, TEXT, ha="right")
        fr.text_px(
            fig,
            right,
            y,
            "1" if kd is None else f"{kd:.3f}",
            fr.CAPTION_PX + 4,
            TEXT,
            ha="right",
            weight="bold" if kd is not None else "normal",
        )
        y += 44
    if len(tl.tiers) == 2:
        a, b = (ray.knockdown[t_] for t_ in tl.tiers)
        if abs(a - b) > 5e-4:
            low = tl.tiers[0] if a < b else tl.tiers[1]
            why = (
                "the delamination grows before the Soutis bound"
                if low == "semi_analytical" and ray.loading == "compression"
                else "a laterally compressed film grows" if low == "semi_analytical" else ""
            )
            note = f"{low} is lower here" + (f": {why}" if why else "")
            fr.text_px(fig, x0, y + 10, "▲", 16, STATUS["serious"], ha="left")
            fr.text_px(fig, x0 + 24, y + 10, note, fr.CAPTION_PX + 2, TEXT, ha="left")
        else:
            fr.text_px(
                fig,
                x0,
                y + 10,
                "the two tiers agree on this ray",
                fr.CAPTION_PX + 2,
                TEXT_2,
                ha="left",
            )
    notes = [
        "Each point: the failure stress along one load ray σy/σx = β, β from −1 to 1",
        "(sweep_transverse_ratios). Pristine: the undamaged laminate, the same for every tier.",
        "Between two rays the traced curve is drawn by interpolation; the numbers are the",
        f"nearest ray's ({len(tl.half('tension'))} rays per half).",
    ]
    for k, line in enumerate(notes):
        fr.text_px(fig, x0, 660 + 26 * k, line, fr.CAPTION_PX, TEXT_2, ha="left")


def draw_frame(fig: Figure, timeline: BiaxialEnvelopeTimeline, t: float) -> None:
    """Draw the frame at clip time ``t`` (0 to 1) into ``fig`` (cleared
    first). Pure: no model call."""
    tl = timeline
    cfg = tl.config
    with fr.style_context():
        fig.clear()
        fig.set_facecolor(SURFACE)
        ray = tl.ray_at(t)
        parts = [f"{fr.material_name(cfg)}  {fr.layup_label(cfg.layup_deg)}"]
        if cfg.impact is not None:
            parts.append(f"{cfg.impact.energy_J:g} J, {fr.impactor_label(cfg.impact)}")
        else:
            parts.append("damage as supplied")
        parts.append(f"{cfg.panel.Lx_mm:g} × {cfg.panel.Ly_mm:g} mm panel")
        fr.draw_title_band(
            fig,
            "Biaxial failure envelope, pristine and damaged",
            "  ·  ".join(parts),
            readout=f"σy/σx = {ray.beta:+.2f}",
            readout_sub=f"{ray.loading}  ·  {', '.join(tl.tiers)}",
        )
        fr.draw_caveats(
            fig,
            [
                "Biaxial loading: experimental, not validated (no biaxial residual-strength data)",
                "Tension half: TAI, over-predicted against test data",
            ],
        )
        _plot(fig, tl, t)
        _panel(fig, tl, t)
        cfg0 = replace(cfg, transverse_stress_ratio=0.0)
        fr.draw_footer(
            fig,
            "  ·  ".join(fr.config_summary(cfg0).split("  ·  ")[:-1])
            + f"  ·  {len(tl.rays)} load rays, both halves, {', '.join(tl.tiers)}",
        )
