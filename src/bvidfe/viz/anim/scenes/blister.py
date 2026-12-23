"""A4: the delamination blister, the film that buckles and then grows.

The semi_analytical tier lets a delamination grow in compression when the
thinner sublaminate over it, buckled into a blister, releases the
toughness ``G_c`` (:mod:`bvidfe.analysis.blister_fields`). The clip loads
the panel from zero to that growth stress, and marks on the way where the
first point of the front can grow (``first_growth_stress``, #230):

- **left, in 3D:** the film over the delamination of the weakest
  interface (or ``interface_index``), its deflection exaggerated by a
  printed factor and coloured by its height, on the flat substrate;
- **left, below:** a section through the centre across the axis that
  grows, the film lifting off the rest of the laminate;
- **right:** the energy release rates ``G_a`` and ``G_b`` and the largest
  over every growth direction against ``G_c``, the blister height against the film thickness, and the tier's results.

``build_timeline`` solves the film once per keyframe stress (about 270
states, 2 to 4 s); ``draw_frame`` draws the nearest keyframe's state, with
no interpolation, so every frame shows a solved state.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import ClassVar, List, Optional, Sequence, Tuple, cast

import numpy as np
from matplotlib.axes import Axes
from matplotlib.colors import Normalize, to_rgba
from matplotlib.figure import Figure
from matplotlib.patheffects import AbstractPathEffect, withStroke
from mpl_toolkits.mplot3d import Axes3D, proj3d
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

from bvidfe.analysis.blister_fields import BlisterFilm, blister_film
from bvidfe.analysis.config import AnalysisConfig
from bvidfe.analysis.semi_analytical import FIRST_GROWTH_TESTED_RANGE
from bvidfe.core.laminate import _normalise_ply_thicknesses
from bvidfe.viz.anim import frame as fr
from bvidfe.viz.anim.timeline import Phase, Schedule, Timeline, ease_in_out, lerp, nearest
from bvidfe.viz.style import (
    BAND,
    BASELINE,
    CATEGORICAL,
    SEQUENTIAL,
    STATUS,
    SURFACE,
    TEXT,
    TEXT_2,
    sequential_cmap,
)

SCENE = "blister"

DEFAULT_SCHEDULE = Schedule(
    (
        Phase("hold_start", 0.05),
        Phase("load", 0.17),  # flat: zero to the buckling stress
        Phase("buckle", 0.63, "ease_in_out"),  # buckling to growth
        Phase("hold_end", 0.15),  # 1.5 s of a 10 s clip at growth
    )
)

#: Keyframe states from buckling to growth, spaced like the frames of the
#: eased "buckle" phase, and flat ones from zero to buckling.
N_BUCKLED = 240
N_FLAT = 30

# Polar grid of the drawn film (unit disk of the ellipse's frame).
_NR, _NT = 22, 72
_NS = 241  # points of the section


@dataclass(frozen=True, eq=False)
class BlisterKeyframe:
    """The film at one keyframe stress: the energy release rates (N/mm),
    the film's highest point (mm; its peak deflection, unless a lobe below
    the substrate is deeper) and the deflection on the drawing grid and the
    section (mm), signed by :func:`drawing_signs`, positive away from
    the substrate."""

    sigma_MPa: float
    G_a: float
    G_b: float
    G: float  # the largest over the growth directions, at or above both
    w_max_mm: float
    surface: np.ndarray  # (_NR, _NT + 1)
    section: np.ndarray  # (_NS,)


@dataclass(frozen=True, eq=False)
class BlisterTimeline(Timeline):
    """Keyframes of the blister clip and its schedule. ``film`` is the
    analysis (:func:`~bvidfe.analysis.blister_fields.blister_film`);
    ``keyframes`` hold its states by increasing stress, from zero to
    ``film.sigma_max_MPa``."""

    scene: ClassVar[str] = SCENE
    frame_seconds: ClassVar[float] = 0.30  # measured at 1080p, one core

    config: AnalysisConfig
    film: BlisterFilm
    keyframes: Tuple[BlisterKeyframe, ...]
    section_s_mm: np.ndarray  # positions along the section, mm from the centre
    schedule: Schedule = DEFAULT_SCHEDULE

    @property
    def stresses(self) -> np.ndarray:
        return np.array([k.sigma_MPa for k in self.keyframes])

    @property
    def end_stress_MPa(self) -> float:
        return self.keyframes[-1].sigma_MPa

    @property
    def tier(self) -> str:
        return "semi_analytical"

    def series(self, name: str) -> np.ndarray:
        return np.array([getattr(k, name) for k in self.keyframes], dtype=float)

    def stress_at(self, t: float) -> float:
        """The stress (MPa) the schedule asks for at clip time ``t``."""
        s_cr = self.film.sigma_cr_MPa
        p = self.schedule.progress(t, "buckle")
        if p > 0.0:
            return lerp(s_cr, self.end_stress_MPa, p)
        return lerp(0.0, s_cr, self.schedule.progress(t, "load"))

    def keyframe_at(self, t: float) -> BlisterKeyframe:
        """The keyframe drawn at clip time ``t``: the one nearest its stress."""
        return self.keyframes[nearest(self.stresses, self.stress_at(t))]

    def draw(self, fig: Figure, t: float) -> None:
        draw_frame(fig, self, t)


# ---- Model -----------------------------------------------------------------


def _grid() -> Tuple[np.ndarray, np.ndarray]:
    r = np.linspace(0.0, 1.0, _NR)
    th = np.linspace(0.0, 2.0 * math.pi, _NT + 1)
    R, T = np.meshgrid(r, th, indexing="ij")
    return R * np.cos(T), R * np.sin(T)


def section_axis(film: BlisterFilm) -> str:
    """The semi-axis the section runs along: the one that grows."""
    return film.growth.growth_axis or "minor"


def _section_points(film: BlisterFilm) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Positions ``s`` (mm from the centre) along the growing semi-axis,
    and their ``(xi, eta)``."""
    major = section_axis(film) == "major"
    half = film.a_mm if major else film.b_mm
    s = np.linspace(-1.45 * half, 1.45 * half, _NS)
    u = s / half
    return (s, u, np.zeros_like(u)) if major else (s, np.zeros_like(u), u)


def stress_keys(film: BlisterFilm, n_buckled: int = N_BUCKLED, n_flat: int = N_FLAT) -> np.ndarray:
    """The keyframe stresses: ``n_flat`` from zero up to the buckling
    stress, then ``n_buckled`` from it to ``film.sigma_max_MPa``, spaced
    as the eased "buckle" phase spaces its frames."""
    s_cr, s_end = film.sigma_cr_MPa, film.sigma_max_MPa
    flat = np.linspace(0.0, s_cr, n_flat, endpoint=False)
    u = np.array([ease_in_out(k / (n_buckled - 1)) for k in range(n_buckled)])
    return np.concatenate([flat, [lerp(s_cr, s_end, w) for w in u]])


#: Neighbouring states whose shapes overlap less than this (1 for the same
#: shape) are a snap: the film jumps to another shape, and neither sign of
#: the second continues the first.
SNAP_OVERLAP = 0.5


def _overlap(a: np.ndarray, b: np.ndarray, weights: np.ndarray) -> float:
    """The normalised overlap of two deflections: 1 for the same shape, -1
    for its mirror image. A flat state overlaps any other fully."""
    norm = math.sqrt(float(np.sum(weights * a * a)) * float(np.sum(weights * b * b)))
    return float(np.sum(weights * a * b)) / norm if norm > 0.0 else 1.0


def _in_sight(states: Sequence[np.ndarray]) -> float:
    """The film's highest point over its peak deflection, in the state
    where that is lowest: 1 with the largest lobe up in every state, 0 with
    a film wholly below the substrate."""
    return min((float(w.max() / np.abs(w).max()) for w in states if np.any(w)), default=1.0)


def drawing_signs(surfaces: Sequence[np.ndarray], weights: np.ndarray) -> np.ndarray:
    """The sign (1 or -1) each state's deflection is drawn with.

    ``+w`` and ``-w`` are the same solution, and the solver can go from one
    to the other along the load. Each state gets the sign that continues the
    state before it (their overlap, with ``weights`` the grid's areas), so
    the film does not flip between frames. That leaves one sign for each run
    of states without a snap (:data:`SNAP_OVERLAP`): the one that keeps the
    most of the film in sight in the run's worst state; when both keep as
    much, the one that continues the run before, or for the first run draws
    the largest lobe of its last state up. (The largest lobe up state by
    state would flip a film with two equal lobes.)
    """
    signs = np.ones(len(surfaces))
    starts = [0]
    for i in range(1, len(surfaces)):
        c = _overlap(surfaces[i - 1], surfaces[i], weights)
        if abs(c) < SNAP_OVERLAP:
            starts.append(i)
        else:
            signs[i] = signs[i - 1] if c > 0.0 else -signs[i - 1]
    for start, end in zip(starts, [*starts[1:], len(surfaces)]):
        run = [sign * w for sign, w in zip(signs[start:end], surfaces[start:end])]
        gain = _in_sight(run) - _in_sight([-w for w in run])
        if abs(gain) <= 0.01:
            if start:
                gain = _overlap(signs[start - 1] * surfaces[start - 1], run[0], weights)
            else:
                gain = float(run[-1].flat[int(np.argmax(np.abs(run[-1])))])
        if gain < 0.0:
            signs[start:end] *= -1.0
    return signs


def check_config(cfg: AnalysisConfig) -> None:
    """``ValueError`` unless ``cfg`` is an :class:`AnalysisConfig`."""
    if not isinstance(cfg, AnalysisConfig):
        raise ValueError(f"expected an AnalysisConfig (got {type(cfg).__name__})")


def build_timeline(
    cfg: AnalysisConfig,
    interface_index: Optional[int] = None,
    *,
    n_buckled: int = N_BUCKLED,
    schedule: Schedule = DEFAULT_SCHEDULE,
) -> BlisterTimeline:
    """Solve the film of ``cfg``'s weakest delamination (or
    ``interface_index``) at every keyframe stress and return the timeline.

    ``cfg.tier`` is not read: the film is semi_analytical's. Raises
    ``ValueError`` when there is no delamination, when ``interface_index``
    is not delaminated, and when the film does not buckle under the load
    (see :func:`~bvidfe.analysis.blister_fields.blister_film`).
    """
    check_config(cfg)
    if isinstance(n_buckled, bool) or not isinstance(n_buckled, int) or n_buckled < 2:
        raise ValueError(f"n_buckled must be an integer >= 2 (got {n_buckled!r})")
    film = blister_film(cfg, interface_index)
    xi, eta = _grid()
    s, sx, sy = _section_points(film)
    raw = []
    for sigma in stress_keys(film, n_buckled):
        try:
            st = film.state(float(sigma))
        except RuntimeError:
            # A biaxial film can snap past a fold: the clip ends at the
            # last state solved on the branch.
            break
        raw.append(
            (st, film.deflection(st, xi, eta), film.deflection(st, sx, sy) if st.buckled else None)
        )
    signs = drawing_signs([surf for _, surf, _ in raw], np.hypot(xi, eta))
    keyframes = []
    for (st, surf, sec), sign in zip(raw, signs):
        surf = sign * surf
        keyframes.append(
            BlisterKeyframe(
                sigma_MPa=st.sigma_MPa,
                G=st.G,
                G_a=st.G_a,
                G_b=st.G_b,
                w_max_mm=max(0.0, float(surf.max())),  # 0.0 first: never -0.0
                surface=_frozen(surf),
                section=_frozen(sign * sec if sec is not None else np.zeros_like(s)),
            )
        )
    return BlisterTimeline(
        config=cfg,
        film=film,
        keyframes=tuple(keyframes),
        section_s_mm=_frozen(s),
        schedule=schedule,
    )


def _frozen(a: np.ndarray) -> np.ndarray:
    a = np.array(a, dtype=float)
    a.setflags(write=False)
    return a


# ---- Drawing -----------------------------------------------------------------

# Layout, px on the 1920 x 1080 canvas.
_VIEW_BOX = (40, 262, 1150, 440)  # left, top, width, height of the 3D view
_SECTION = (110, 784, 1040, 150)
_RIGHT_X = 1268
_G_AXES = (1340, 252, 520, 190)
_W_AXES = (1340, 556, 520, 130)
_RESULT_TOP = 762

ELEV_DEG = 24.0
AZIM_START, AZIM_END = -72.0, -44.0  # the camera turns slowly over the clip
HEIGHT_TARGET = 1.0  # drawn blister height at growth / the ellipse's shorter semi-axis
SECTION_FILL = 0.62  # the section's drawn height / the axes' height in data

_CMAP = sequential_cmap()
_FILM_EDGE = SEQUENTIAL[-1]
_CRITICAL = STATUS["critical"]
_HALO: List[AbstractPathEffect] = [withStroke(linewidth=fr.lw(5.0), foreground=SURFACE)]
_NO_FILL = (0.0, 0.0, 0.0, 0.0)
_DIP = STATUS["warning"]  # film below the substrate (a state, labelled)


def _nice_floor(v: float) -> float:
    """``v`` (``> 0``) rounded down to one significant digit."""
    e = 10.0 ** math.floor(math.log10(v))
    return math.floor(v / e + 1e-9) * e


def view_angle_deg(film: BlisterFilm) -> float:
    """The angle of the ellipse's major axis from x in the 3D view. The
    film is seen from its own side of the laminate with x to the right, so
    from the back face y points the other way and the angle changes sign."""
    theta = film.ellipse.orientation_deg
    return -theta if film.side == "back" else theta


def _region(tl: BlisterTimeline) -> Tuple[float, float]:
    """Half-sizes (mm) of the substrate drawn around the ellipse, in the
    view's frame centred on it."""
    f = tl.film
    t = math.radians(view_angle_deg(f))
    ex = math.hypot(f.a_mm * math.cos(t), f.b_mm * math.sin(t))
    ey = math.hypot(f.a_mm * math.sin(t), f.b_mm * math.cos(t))
    hx, hy = 1.3 * ex, 1.3 * ey
    # Not slenderer than 2:1, so the view stays readable.
    hx, hy = max(hx, 0.5 * hy), max(hy, 0.5 * hx)
    return hx, hy


def height_scale(tl: BlisterTimeline) -> float:
    """The deflection's exaggeration in the 3D view: a round number that
    makes the blister at growth about ``HEIGHT_TARGET`` times the
    ellipse's shorter semi-axis high."""
    w_end = max(k.w_max_mm for k in tl.keyframes)
    if w_end <= 0.0:
        return 1.0
    short = min(tl.film.a_mm, tl.film.b_mm)
    return max(1.0, _nice_floor(HEIGHT_TARGET * short / w_end))


def section_scale(tl: BlisterTimeline) -> float:
    """The section's vertical scale: a round number (below 1 for a thick
    film) that fills ``SECTION_FILL`` of its axes with the substrate
    slice, the film and the blister at growth."""
    s = tl.section_s_mm
    width = float(s[-1] - s[0])
    _, _, w_px, h_px = _SECTION
    z = _substrate_depth(tl) + tl.film.h_mm + max(k.w_max_mm for k in tl.keyframes)
    return _nice_floor(SECTION_FILL * width * (h_px / w_px) / z)


def _substrate_depth(tl: BlisterTimeline) -> float:
    """The depth of the rest of the laminate drawn in the section (mm):
    at most the film's thickness."""
    cfg = tl.config
    total = sum(_normalise_ply_thicknesses(cfg.ply_thickness_mm, len(cfg.layup_deg)))
    return min(total - tl.film.h_mm, tl.film.h_mm)


def _to_view(tl: BlisterTimeline, xi: np.ndarray, eta: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Points of the unit disk to the 3D view's frame, centred on the
    ellipse: the panel's x, and its y, reversed for a back-face film."""
    f = tl.film
    t = math.radians(view_angle_deg(f))
    xp, yp = f.a_mm * xi, (-f.b_mm if f.side == "back" else f.b_mm) * eta
    return xp * math.cos(t) - yp * math.sin(t), xp * math.sin(t) + yp * math.cos(t)


def _project(ax: Axes3D, pts: np.ndarray) -> np.ndarray:
    x, y, _ = proj3d.proj_transform(pts[:, 0], pts[:, 1], pts[:, 2], ax.get_proj())
    return np.column_stack((x, y))


def _fit_zoom(ax: Axes3D, corners: np.ndarray, aspect: Tuple[float, ...]) -> None:
    """Zoom the 3D axes so the projected ``corners`` fill 94% of the view
    box at the axes' centre."""
    _, _, width, height = _VIEW_BOX
    ax.set_box_aspect(aspect, zoom=1.0)
    xy = _project(ax, corners)
    lim = ax.viewLim
    side = float(width)
    w = float(np.ptp(xy[:, 0])) / lim.width * side or 1.0
    h = float(np.ptp(xy[:, 1])) / lim.height * side or 1.0
    ax.set_box_aspect(aspect, zoom=0.94 * min(width / w, height / h))


def _front(tl: BlisterTimeline, n: int = 181) -> Tuple[np.ndarray, np.ndarray]:
    th = np.linspace(0.0, 2.0 * math.pi, n)
    return _to_view(tl, np.cos(th), np.sin(th))


def _film_height(
    tl: BlisterTimeline, surface: np.ndarray, x: np.ndarray, y: np.ndarray
) -> np.ndarray:
    """The film's height (mm, not exaggerated) at the view's points
    ``(x, y)`` centred on the ellipse: bilinear on the polar grid, zero
    outside."""
    f = tl.film
    t = math.radians(view_angle_deg(f))
    xi = (x * math.cos(t) + y * math.sin(t)) / f.a_mm
    eta = (-x * math.sin(t) + y * math.cos(t)) / (-f.b_mm if f.side == "back" else f.b_mm)
    r = np.hypot(xi, eta)
    ri = np.clip(r, 0.0, 1.0) * (_NR - 1)
    i0 = np.clip(np.floor(ri).astype(int), 0, _NR - 2)
    wr = ri - i0
    tj = np.mod(np.arctan2(eta, xi), 2.0 * math.pi) / (2.0 * math.pi) * _NT
    j0 = np.clip(np.floor(tj).astype(int), 0, _NT - 1)
    wt = tj - j0
    s = np.clip(surface, 0.0, None)
    z = (
        (1 - wr) * (1 - wt) * s[i0, j0]
        + wr * (1 - wt) * s[i0 + 1, j0]
        + (1 - wr) * wt * s[i0, j0 + 1]
        + wr * wt * s[i0 + 1, j0 + 1]
    )
    return np.where(r < 1.0, z, 0.0)


def front_visibility(
    tl: BlisterTimeline, kf: BlisterKeyframe, azim_deg: float, n: int = 181
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """``(x, y, visible)``: points of the delamination front and whether
    the camera (``ELEV_DEG``, ``azim_deg``, orthographic) sees each past
    the blister, its heights times :func:`height_scale`. A point is hidden
    when the film rises above the line from it toward the camera."""
    fx, fy = _front(tl, n)
    e, p = math.radians(ELEV_DEG), math.radians(azim_deg)
    v = (math.cos(e) * math.cos(p), math.cos(e) * math.sin(p), math.sin(e))
    reach = 2.2 * max(tl.film.a_mm, tl.film.b_mm)
    ts = np.linspace(reach / 96, reach, 96)
    qx = fx[:, None] + ts[None, :] * v[0]
    qy = fy[:, None] + ts[None, :] * v[1]
    zf = _film_height(tl, kf.surface, qx, qy) * height_scale(tl)
    hidden = np.any(zf > ts[None, :] * v[2] + 1e-9, axis=1)
    return fx, fy, ~hidden


def started(tl: BlisterTimeline, kf: BlisterKeyframe) -> bool:
    """Whether the front has started to grow at some point by ``kf``."""
    return kf.sigma_MPa >= tl.film.sigma_first_MPa * (1.0 - 1e-9)


def first_growth_points(tl: BlisterTimeline) -> Tuple[np.ndarray, np.ndarray]:
    """``(x, y)`` in the view of the two opposite points of the front that
    grow first."""
    f = tl.film
    angle = f.first_growth.front_angle_deg
    assert angle is not None  # the film grows
    d = math.radians(angle - f.ellipse.orientation_deg)
    t = math.atan2(math.sin(d) / f.b_mm, math.cos(d) / f.a_mm)
    return _to_view(
        tl, np.array([math.cos(t), -math.cos(t)]), np.array([math.sin(t), -math.sin(t)])
    )


def _draw_3d(fig: Figure, tl: BlisterTimeline, kf: BlisterKeyframe, t: float, grown: bool) -> None:
    left, top, width, height = _VIEW_BOX
    cy = top + height / 2.0
    ax = cast(
        Axes3D, fig.add_axes(fr.px_rect(left, cy - width / 2.0, width, width), projection="3d")
    )
    ax.patch.set_visible(False)
    ax.computed_zorder = False
    ax.set_proj_type("ortho")
    ax.set_axis_off()
    hx, hy = _region(tl)
    scale = height_scale(tl)
    w_end = max(k.w_max_mm for k in tl.keyframes) or 1.0
    z_top = w_end * scale * 1.05
    z_bot = min(0.0, min(float(k.surface.min()) for k in tl.keyframes) * scale * 1.05)
    ax.set_xlim(-hx, hx)
    ax.set_ylim(-hy, hy)
    ax.set_zlim(z_bot, z_top)
    azim = lerp(AZIM_START, AZIM_END, t)
    ax.view_init(elev=ELEV_DEG, azim=azim, roll=0)
    aspect = (2 * hx, 2 * hy, z_top - z_bot)
    corners = np.array([[x, y, z] for x in (-hx, hx) for y in (-hy, hy) for z in (z_bot, z_top)])
    _fit_zoom(ax, corners, aspect)

    # The substrate: the laminate face around the delamination.
    sub = Poly3DCollection(
        [[(-hx, -hy, 0.0), (hx, -hy, 0.0), (hx, hy, 0.0), (-hx, hy, 0.0)]],
        facecolors=[BAND],
        edgecolors=[BASELINE],
        linewidths=fr.lw(1.5),
    )
    sub.set_zorder(0)
    fr.add_collection3d(ax, sub)

    # The film over the delamination, coloured by its height.
    xi, eta = _grid()
    x, y = _to_view(tl, xi, eta)
    z = kf.surface * scale
    pts = np.stack([x, y, z], axis=-1)
    quads = np.stack([pts[:-1, :-1], pts[1:, :-1], pts[1:, 1:], pts[:-1, 1:]], axis=2).reshape(
        -1, 4, 3
    )
    level = (
        0.25
        * (
            kf.surface[:-1, :-1] + kf.surface[1:, :-1] + kf.surface[1:, 1:] + kf.surface[:-1, 1:]
        ).ravel()
    )
    colours = _CMAP(Normalize(0.0, w_end)(np.clip(level, 0.0, None)))
    # Below the substrate (the model has no contact): yellow, deeper stronger.
    below = level < -DIP_FRACTION * w_end
    if below.any():
        depth = np.clip(-level[below] / w_end, 0.0, 1.0)[:, None]
        colours[below] = (1.0 - (0.35 + 0.65 * depth)) * np.array(to_rgba(SURFACE)) + (
            0.35 + 0.65 * depth
        ) * np.array(to_rgba(_DIP))
    film = Poly3DCollection(
        quads,
        facecolors=colours,
        edgecolors=[to_rgba(SURFACE, 0.3)],
        linewidths=fr.lw(0.6),
    )
    film.set_zorder(1)
    fr.add_collection3d(ax, film)

    # The delamination front, where the film stays clamped: the part the
    # blister does not hide.
    fx, fy, seen = front_visibility(tl, kf, azim)
    colour = _CRITICAL if grown else TEXT
    (ln,) = ax.plot(
        np.where(seen, fx, np.nan),
        np.where(seen, fy, np.nan),
        np.zeros_like(fx),
        color=colour,
        linewidth=fr.lw(3.5 if grown else 2.2),
        linestyle="solid" if grown else (0, (5, 3)),
        zorder=3,
    )
    ln.set_path_effects(_HALO)
    if started(tl, kf):
        px, py = first_growth_points(tl)
        near = [int(np.argmin(np.hypot(fx - x, fy - y))) for x, y in zip(px, py)]
        shown = seen[near]
        ax.plot(
            np.where(shown, px, np.nan),
            np.where(shown, py, np.nan),
            np.zeros(2),
            linestyle="none",
            marker="o",
            markersize=fr.pt(15),
            markerfacecolor=_CRITICAL,
            markeredgecolor=SURFACE,
            markeredgewidth=fr.lw(2.5),
            zorder=4,
        )
    _annotate_3d(ax, tl, hx, hy, (fx, fy, seen), azim)


def _annotate_3d(
    ax: Axes3D,
    tl: BlisterTimeline,
    hx: float,
    hy: float,
    front: Tuple[np.ndarray, np.ndarray, np.ndarray],
    azim: float,
) -> None:
    """The load arrows along x, both ends, and the front's label."""
    tension = tl.config.loading != "compression"
    reach = 0.22 * hx
    for sgn in (-1.0, 1.0):
        near = _project(ax, np.array([[sgn * 1.03 * hx, 0.0, 0.0]]))[0]
        away = _project(ax, np.array([[sgn * (1.03 * hx + reach), 0.0, 0.0]]))[0]
        start, end = (near, away) if tension else (away, near)
        ax.annotate(
            "",
            xy=(float(end[0]), float(end[1])),
            xytext=(float(start[0]), float(start[1])),
            arrowprops={
                "arrowstyle": "-|>,head_length=0.7,head_width=0.4",
                "color": TEXT_2,
                "linewidth": fr.lw(3.0),
            },
            zorder=5,
            annotation_clip=False,
        )
        beyond = away + 0.35 * (away - near)
        ax.text2D(
            float(beyond[0]),
            float(beyond[1]),
            "σx",
            transform=ax.transData,
            fontsize=fr.pt(fr.AXIS_PX),
            color=TEXT_2,
            ha="center",
            va="center",
        )
    # The label points at the front where it is nearest the camera.
    fx, fy, seen = front
    p_az = math.radians(azim)
    toward = np.where(seen, fx * math.cos(p_az) + fy * math.sin(p_az), -np.inf)
    k = int(np.argmax(toward))
    p = _project(ax, np.array([[fx[k], fy[k], 0.0]]))[0]
    ax.annotate(
        "delamination front",
        xy=(float(p[0]), float(p[1])),
        xytext=(-14, -22),
        textcoords="offset points",
        fontsize=fr.pt(fr.CAPTION_PX),
        color=TEXT_2,
        ha="right",
        va="top",
        arrowprops={"arrowstyle": "-", "color": TEXT_2, "linewidth": fr.lw(1.4)},
        annotation_clip=False,
    )


def _axis_word(tl: BlisterTimeline) -> str:
    return "major" if section_axis(tl.film) == "major" else "minor"


def _draw_section(fig: Figure, tl: BlisterTimeline, kf: BlisterKeyframe, grown: bool) -> None:
    f = tl.film
    left, top, width, height = _SECTION
    scale = section_scale(tl)
    fr.text_px(
        fig,
        fr.MARGIN,
        748,
        f"Section along the {_axis_word(tl)} axis, through the centre",
        fr.PANEL_PX,
        TEXT,
        weight="bold",
        ha="left",
    )
    ax = fr.px_axes(fig, left, top, width, height)
    fr.style_axes(ax, grid=False)
    s = tl.section_s_mm
    half = float(s[-1])
    sub = _substrate_depth(tl) * scale
    h = f.h_mm * scale
    w = np.clip(kf.section, 0.0, None) * scale
    ax.set_xlim(-half, half)
    z_hi = (max(k.w_max_mm for k in tl.keyframes) + f.h_mm) * scale
    # Equal aspect in the drawing, the heights times ``scale``.
    span = 2.0 * half * height / width
    # The content centred in the lower 82%, the film's label above it.
    z_lo = -sub - 0.5 * max(0.0, 0.82 * span - (z_hi + sub))
    ax.set_ylim(z_lo, z_lo + span)
    ax.set_aspect("equal", adjustable="box", anchor="SW")
    ax.fill_between([-half, half], [-sub, -sub], [0.0, 0.0], color=BAND, linewidth=0, zorder=1)
    ax.plot([-half, half], [-sub, -sub], color=BASELINE, linewidth=fr.lw(1.2), zorder=2)
    ax.fill_between(s, w, w + h, color=SEQUENTIAL[6], linewidth=0, zorder=3)
    ax.plot(s, w + h, color=_FILM_EDGE, linewidth=fr.lw(1.6), zorder=4)
    ax.plot(s, w, color=_FILM_EDGE, linewidth=fr.lw(1.6), zorder=4)
    end = f.a_mm if section_axis(f) == "major" else f.b_mm
    colour = _CRITICAL if grown else TEXT
    for x0 in (-end, end):
        ax.plot(
            [x0], [0.0], marker="^", markersize=fr.pt(14), color=colour, zorder=5, clip_on=False
        )
    ax.text(
        end,
        -0.5 * sub,
        "front",
        fontsize=fr.pt(fr.CAPTION_PX),
        color=TEXT_2,
        ha="center",
        va="top",
        zorder=6,
    )
    if grown:
        for x0, sgn in ((-end, -1.0), (end, 1.0)):
            ax.annotate(
                "",
                xy=(x0 + sgn * 0.16 * half, 0.25 * h),
                xytext=(x0 + sgn * 0.02 * half, 0.25 * h),
                arrowprops={
                    "arrowstyle": "-|>,head_length=0.6,head_width=0.35",
                    "color": _CRITICAL,
                    "linewidth": fr.lw(3.0),
                },
                zorder=7,
                annotation_clip=False,
            )
    face = "impact face" if f.side == "impact" else "back face (drawn on top)"
    ax.text(
        0.005,
        0.98,
        f"film: {_ply_range(f)}, {face}",
        transform=ax.transAxes,
        fontsize=fr.pt(fr.CAPTION_PX),
        color=TEXT_2,
        ha="left",
        va="top",
        zorder=6,
    )
    ax.text(
        0.0,
        -0.5 * sub,
        "rest of the laminate (cut off)",
        fontsize=fr.pt(fr.CAPTION_PX),
        color=TEXT_2,
        ha="center",
        va="center",
        zorder=6,
    )
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlabel(
        f"mm from the centre, along the {_axis_word(tl)} axis  ·  "
        + ("true scale" if scale == 1 else f"heights ×{scale:g}"),
        fontsize=fr.pt(fr.CAPTION_PX + 2),
        color=TEXT_2,
    )


def _ply_range(f: BlisterFilm) -> str:
    p = f.film_plies
    return f"ply {p[0]}" if len(p) == 1 else f"plies {p[0]}–{p[-1]}"


def _curve_axes(
    fig: Figure,
    box: Tuple[float, float, float, float],
    tl: BlisterTimeline,
    values: np.ndarray,
    sigma: float,
    colour: str,
    xlabel: bool,
) -> Axes:
    left, top, width, height = box
    ax = fr.px_axes(fig, left, top, width, height)
    fr.style_axes(ax)
    s = tl.stresses
    past = s <= sigma + 1e-9
    ax.plot(s, values, color=colour, alpha=0.25, linewidth=fr.lw(2.5), zorder=2)
    ax.plot(s[past], values[past], color=colour, linewidth=fr.lw(3.5), zorder=3)
    k = int(np.flatnonzero(past)[-1])
    ax.plot(
        [s[k]],
        [values[k]],
        marker="o",
        markersize=fr.pt(14),
        markerfacecolor=colour,
        markeredgecolor=SURFACE,
        markeredgewidth=fr.lw(2.5),
        zorder=5,
        clip_on=False,
    )
    f = tl.film
    ax.axvline(f.sigma_cr_MPa, color=BASELINE, linewidth=fr.lw(1.8), zorder=1)
    res = f.residual_strength_MPa
    if res < tl.end_stress_MPa:
        ax.axvline(res, color=TEXT_2, linewidth=fr.lw(1.8), linestyle=(0, (1.5, 2.5)), zorder=1)
    ax.set_xlim(0.0, tl.end_stress_MPa * 1.02)
    ax.locator_params(axis="x", nbins=6)
    ax.locator_params(axis="y", nbins=4)
    if xlabel:
        ax.set_xlabel("Laminate stress |σx| (MPa)", fontsize=fr.pt(fr.AXIS_PX), color=TEXT_2)
    return ax


def _curves(fig: Figure, tl: BlisterTimeline, kf: BlisterKeyframe) -> None:
    f = tl.film
    sigma = kf.sigma_MPa
    right = fr.W - fr.MARGIN
    # Energy release rates against G_c.
    fr.text_px(
        fig, _RIGHT_X, 186, "Energy release rate", fr.PANEL_PX, TEXT, weight="bold", ha="left"
    )
    fr.text_px(
        fig,
        right,
        186,
        f"{kf.G:.3f} N/mm",
        fr.PANEL_PX,
        TEXT,
        weight="bold",
        ha="right",
    )
    fr.text_px(
        fig, right, 216, f"{100 * kf.G / f.G_c:.0f}% of G_c", fr.CAPTION_PX, TEXT_2, ha="right"
    )
    x = float(_RIGHT_X)
    for colour, label in (
        (CATEGORICAL[0], "G_a, major axis"),
        (CATEGORICAL[1], "G_b, minor axis"),
        (TEXT_2, "largest"),
    ):
        fr.text_px(fig, x, 216, "━━", fr.CAPTION_PX, colour, ha="left", weight="bold")
        fr.text_px(fig, x + 34, 216, label, fr.CAPTION_PX, TEXT_2, ha="left")
        x += 185.0
    G_a, G_b = tl.series("G_a"), tl.series("G_b")
    ax = _curve_axes(fig, _G_AXES, tl, G_b, sigma, CATEGORICAL[1], xlabel=False)
    s = tl.stresses
    past = s <= sigma + 1e-9
    ax.plot(s, G_a, color=CATEGORICAL[0], alpha=0.25, linewidth=fr.lw(2.5), zorder=2)
    ax.plot(s[past], G_a[past], color=CATEGORICAL[0], linewidth=fr.lw(3.5), zorder=3)
    # The largest over every direction, which reaches G_c (#208); between the
    # axes it is above both curves.
    G = tl.series("G")
    ax.plot(s, G, color=TEXT_2, alpha=0.4, linewidth=fr.lw(1.8), zorder=2)
    ax.plot(s[past], G[past], color=TEXT_2, linewidth=fr.lw(1.8), zorder=4)
    ax.axhline(f.G_c, color=TEXT_2, linewidth=fr.lw(1.8), linestyle=(0, (5, 3)), zorder=1)
    ax.set_ylim(0.0, 1.18 * f.G_c)
    ax.text(
        0.01 * tl.end_stress_MPa,
        f.G_c,
        f"G_c = {f.G_c:.3f} N/mm",
        fontsize=fr.pt(fr.CAPTION_PX),
        color=TEXT_2,
        ha="left",
        va="bottom",
    )
    _mark_first_growth(ax, tl)
    k = int(np.flatnonzero(past)[-1])
    ax.plot(
        [s[k]],
        [G_a[k]],
        marker="o",
        markersize=fr.pt(14),
        markerfacecolor=CATEGORICAL[0],
        markeredgecolor=SURFACE,
        markeredgewidth=fr.lw(2.5),
        zorder=5,
        clip_on=False,
    )
    _line_labels(ax, tl)
    # Blister height against the film thickness.
    fr.text_px(fig, _RIGHT_X, 490, "Blister height", fr.PANEL_PX, TEXT, weight="bold", ha="left")
    fr.text_px(
        fig, right, 490, f"{kf.w_max_mm:.3f} mm", fr.PANEL_PX, TEXT, weight="bold", ha="right"
    )
    fr.text_px(
        fig,
        _RIGHT_X,
        520,
        f"{_height_word(tl)} of the film, against its thickness h = {f.h_mm:.3f} mm",
        fr.CAPTION_PX,
        TEXT_2,
        ha="left",
    )
    w = tl.series("w_max_mm")
    ax = _curve_axes(fig, _W_AXES, tl, w, sigma, CATEGORICAL[2], xlabel=True)
    ax.axhline(f.h_mm, color=TEXT_2, linewidth=fr.lw(1.8), linestyle=(0, (5, 3)), zorder=1)
    ax.set_ylim(0.0, 1.18 * max(float(w.max()), f.h_mm))
    ax.text(
        0.01 * tl.end_stress_MPa,
        f.h_mm,
        "h",
        fontsize=fr.pt(fr.CAPTION_PX),
        color=TEXT_2,
        ha="left",
        va="bottom",
    )


def _mark_first_growth(ax: Axes, tl: BlisterTimeline) -> None:
    """The first-growth stress in the energy chart, labelled near the
    bottom, below the curves."""
    f = tl.film
    x = f.sigma_first_MPa
    if x >= tl.end_stress_MPa:
        return
    ax.axvline(x, color=_CRITICAL, linewidth=fr.lw(2.2), linestyle=(0, (5, 2)), zorder=1)
    left = x > 0.4 * tl.end_stress_MPa
    ax.text(
        x,
        0.1 * f.G_c,
        "first point can grow " if left else " first point can grow",
        fontsize=fr.pt(fr.CAPTION_PX),
        color=TEXT_2,
        ha="right" if left else "left",
        va="center",
        path_effects=_HALO,
        zorder=6,
    )


def _height_word(tl: BlisterTimeline) -> str:
    """What the blister height is: the film's peak deflection, unless a
    lobe below the substrate is deeper than the blister is high."""
    deeper = any(-float(k.surface.min()) > 1.001 * k.w_max_mm for k in tl.keyframes if k.G > 0)
    return "highest point" if deeper else "peak deflection"


def _line_labels(ax: Axes, tl: BlisterTimeline) -> None:
    """Labels of the buckling and residual-strength lines, just above the
    axes: the lower stress's label to the left of its line."""
    f = tl.film
    marks = [(f.sigma_cr_MPa, "buckles")]
    if f.residual_strength_MPa < tl.end_stress_MPa:
        marks.append((f.residual_strength_MPa, "residual strength"))
    marks.sort()
    top = ax.get_ylim()[1]
    for k, (x, label) in enumerate(marks):
        last = k == len(marks) - 1
        ax.text(
            x,
            top,
            f" {label}" if last else f"{label} ",
            fontsize=fr.pt(fr.CAPTION_PX),
            color=TEXT_2,
            ha="left" if last else "right",
            va="bottom",
            clip_on=False,
        )


def _governing(f: BlisterFilm) -> str:
    if f.governing == "delamination_growth":
        return "delamination growth governs"
    if f.governing == "soutis":
        return "Soutis bound governs"
    return "fibre-damage hole governs"


def _results(fig: Figure, tl: BlisterTimeline) -> None:
    f = tl.film
    top = _RESULT_TOP
    fr.text_px(
        fig,
        _RIGHT_X,
        top,
        "semi_analytical film and result",
        fr.PANEL_PX,
        TEXT,
        weight="bold",
        ha="left",
    )
    plies = [float(tl.config.layup_deg[i]) for i in f.film_plies]
    face = "impact face" if f.side == "impact" else "back face"
    dims = f"{2 * f.a_mm:.1f} × {2 * f.b_mm:.1f} mm at {f.ellipse.orientation_deg:g}°"
    if f.clipped:
        dims += " (aspect clipped)"
    axis = f.growth.growth_axis or "minor"
    low, high = FIRST_GROWTH_TESTED_RANGE
    rows = [
        ("film", f"{fr.layup_label(plies)}, h = {f.h_mm:.3f} mm, {face}"),
        ("delamination", dims),
        ("buckles at", f"{f.sigma_cr_MPa:.1f} MPa"),
        (
            "first point can grow at",
            f"{f.sigma_first_MPa:.1f} MPa ({low:g} to {high:g} of it in tests)",
        ),
        ("whole front grows at", f"{f.sigma_g_MPa:.1f} MPa, along its {axis} axis"),
        ("residual strength", f"{f.residual_strength_MPa:.1f} MPa, {_governing(f)}"),
    ]
    y = top + 38.0
    for label, value in rows:
        fr.text_px(fig, _RIGHT_X, y, label, fr.CAPTION_PX + 2, TEXT_2, ha="left")
        t = fr.text_px(fig, fr.W - fr.MARGIN, y, value, fr.CAPTION_PX + 2, TEXT, ha="right")
        fr.fit_width(fig, t, fr.W - fr.MARGIN - _RIGHT_X - 190)
        y += 32


def _event(tl: BlisterTimeline, kf: BlisterKeyframe, grown: bool) -> Tuple[str, str]:
    f = tl.film
    if grown:
        if tl.end_stress_MPa < f.sigma_g_MPa:
            return (
                f"The solved branch ends at {tl.end_stress_MPa:.1f} MPa; the delamination "
                f"grows at {f.sigma_g_MPa:.1f} MPa",
                STATUS["serious"],
            )
        axis = f.growth.growth_axis or "minor"
        return (
            f"The front's average G reaches G_c at {f.sigma_g_MPa:.1f} MPa: it grows along "
            f"its {axis} axis",
            _CRITICAL,
        )
    if kf.G <= 0.0:
        return (
            f"Flat: below the film's buckling stress, {f.sigma_cr_MPa:.1f} MPa",
            BASELINE,
        )
    if started(tl, kf):
        return (
            f"Past {f.sigma_first_MPa:.1f} MPa the front can start to grow at the red points; "
            "the average G is still below G_c",
            STATUS["serious"],
        )
    return (
        "Buckled: the film lifts off the substrate, and G rises toward G_c",
        STATUS["serious"],
    )


#: A film dipping below the substrate by more than this fraction of its
#: peak deflection gets the "no contact" caveat (smaller dips are the
#: polynomial basis ringing at the front).
DIP_FRACTION = 0.02


def dips_below(tl: BlisterTimeline) -> bool:
    """Whether the film goes visibly below the substrate in some state
    (the model has no contact)."""
    return any(
        float(k.surface.min()) < -DIP_FRACTION * k.w_max_mm for k in tl.keyframes if k.w_max_mm > 0
    )


def _subtitle(tl: BlisterTimeline) -> str:
    cfg = tl.config
    f = tl.film
    parts = [f"{fr.material_name(cfg)}  {fr.layup_label(cfg.layup_deg)}"]
    if cfg.impact is not None:
        parts.append(f"{cfg.impact.energy_J:g} J, {fr.impactor_label(cfg.impact)}")
    else:
        parts.append("damage as supplied")
    which = "the weakest" if f.weakest else "chosen"
    parts.append(
        f"interface {f.interface_index} (plies {f.interface_index}/{f.interface_index + 1}), {which}"
    )
    return "  ·  ".join(parts)


def draw_frame(fig: Figure, timeline: BlisterTimeline, t: float) -> None:
    """Draw the frame at clip time ``t`` (0 to 1) into ``fig`` (cleared
    first). Pure: no model call."""
    tl = timeline
    cfg = tl.config
    f = tl.film
    with fr.style_context():
        fig.clear()
        fig.set_facecolor(SURFACE)
        kf = tl.keyframe_at(t)
        grown = tl.schedule.progress(t, "buckle") >= 1.0
        load = "CAI" if cfg.loading == "compression" else "TAI"
        fr.draw_title_band(
            fig,
            "Delamination blister: the film buckles, then grows",
            _subtitle(tl),
            readout=f"{kf.sigma_MPa:.1f} MPa",
            readout_sub=f"laminate stress |σx|  ·  semi_analytical film, {load}",
        )
        caveats = fr.honesty_notes(cfg)
        caveats.append(
            "Thin film on a rigid substrate (Chai & Babcock); growth onset only, "
            "nothing after it"
        )
        if dips_below(tl):
            caveats.append(
                "No contact in the model: the film's yellow lobes are below the substrate"
            )
        fr.draw_caveats(fig, caveats)
        if f.side == "impact":
            seen = "seen from the impact face"
        elif view_angle_deg(f) % 90.0:
            seen = (
                f"seen from the back face: {f.ellipse.orientation_deg:g}° appears as "
                f"{view_angle_deg(f):g}°"
            )
        else:
            seen = "seen from the back face"
        fr.text_px(
            fig,
            fr.MARGIN,
            186,
            f"The film over interface {f.interface_index}, {seen}",
            fr.PANEL_PX,
            TEXT,
            weight="bold",
            ha="left",
        )
        text, colour = _event(tl, kf, grown)
        fr.text_px(fig, fr.MARGIN, 222, "▲", 16, colour, ha="left")
        ev = fr.text_px(
            fig,
            fr.MARGIN + 24,
            222,
            text,
            fr.CAPTION_PX + 2,
            TEXT,
            weight="bold" if grown else "normal",
            ha="left",
        )
        fr.fit_width(fig, ev, 1150 - 24)
        if kf.sigma_MPa > f.residual_strength_MPa and f.governing != "delamination_growth":
            note = fr.text_px(
                fig,
                fr.MARGIN + 24,
                250,
                f"Above the tier's residual strength, {f.residual_strength_MPa:.1f} MPa "
                f"({_governing(f).replace(' governs', '')}): the panel fails before the "
                "blister grows",
                fr.CAPTION_PX,
                TEXT_2,
                ha="left",
            )
            fr.fit_width(fig, note, 1150 - 24)
        _draw_3d(fig, tl, kf, t, grown)
        scale_note = fr.text_px(
            fig,
            fr.MARGIN,
            716,
            f"Heights ×{height_scale(tl):g}, the plan to scale; colour: the film's height "
            f"(light flat, dark {max(k.w_max_mm for k in tl.keyframes):.2f} mm"
            + ("; yellow below the substrate)" if dips_below(tl) else ")"),
            fr.CAPTION_PX,
            TEXT_2,
            ha="left",
        )
        fr.fit_width(fig, scale_note, 1180 - fr.MARGIN)
        _draw_section(fig, tl, kf, grown)
        _curves(fig, tl, kf)
        _results(fig, tl)
        fr.draw_footer(
            fig,
            fr.config_summary(cfg, "semi_analytical")
            + f"  ·  {len(tl.keyframes)} film states (nonlinear Rayleigh-Ritz), "
            "each frame one of them",
        )
