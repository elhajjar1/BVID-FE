"""A5: the residual strength by tier, and the mechanism that sets it.

The three tiers bound the residual strength by different mechanisms:

- ``empirical``: the Soutis bound on the projected damage area (in
  compression; in tension the fibre-damage hole);
- ``semi_analytical``: the lower of that bound and the stress at which the
  weakest delamination grows (the buckled film reaching ``G_c``);
- ``fe3d``: the lower of first-ply failure in the 3D model and the same
  growth stress.

Against the impact energy, the clip draws the empirical bound, then the
growth stress, then (optionally) fe3d at a few energies, then the
semi_analytical tier as the lower of the first two, with the energies at
which its governing mechanism changes. A band marks the barely visible
range: damaged, the dent still below the detectability threshold.

``build_timeline`` runs the empirical tier and the growth solve once per
keyframe energy (``semi_analytical`` is exactly the lower of the two, as
``run()`` computes it), and refines the crossover and visibility energies
by bisection, so every number printed is a model output.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, replace
from typing import ClassVar, List, Optional, Sequence, Tuple

import numpy as np
from matplotlib.axes import Axes
from numpy.typing import ArrayLike
from matplotlib.figure import Figure
from matplotlib.patheffects import withStroke

from bvidfe.analysis.bvid import BvidAnalysis, _resolve_material
from bvidfe.analysis.config import AnalysisConfig, MeshParams
from bvidfe.analysis.semi_analytical import weakest_sublaminate_growth
from bvidfe.core.laminate import Laminate
from bvidfe.report.ncr import BVID_DENT_THRESHOLD_MM
from bvidfe.viz.anim import frame as fr
from bvidfe.viz.anim.scenes._common import onset_energy_J
from bvidfe.viz.anim.timeline import Phase, Schedule, Timeline, lerp, nearest
from bvidfe.viz.style import (
    BAND,
    BASELINE,
    CATEGORICAL,
    MUTED,
    STATUS,
    SURFACE,
    TEXT,
    TEXT_2,
)

SCENE = "tier-comparison"
DEFAULT_N_ENERGIES = 32
START_FRACTION = 0.5  # the sweep starts at half the onset energy
ABOVE_ONSET = 1.001  # x the onset: where the search for the first crossover starts
# x the onset: keyframes added there, since delamination growth governs, where it
# does, mostly just above the onset, in a range a 1 J step can miss.
NEAR_ONSET = (1.25, 1.5, 1.75, 2.0, 2.5)
MAX_FE3D_POINTS = 8
_BISECT_STEPS = 10

Governing = str  # "pristine", "empirical" or "growth"


@dataclass(frozen=True, eq=False)
class TierKeyframe:
    """The model outputs at one keyframe energy.

    ``empirical_MPa`` is the empirical tier's residual strength (the Soutis
    bound in compression); ``growth_MPa`` the growth stress of the weakest
    delamination (``inf`` when none grows) at ``growth_interface``. The
    semi_analytical tier is the lower of the two, as ``run()`` computes it.
    """

    energy_J: float
    pristine_MPa: float
    empirical_MPa: float
    growth_MPa: float
    growth_interface: Optional[int]
    dpa_mm2: float
    dent_mm: float
    #: ``AnalysisResults.dent_basis``: with ``"lower_bound"`` the dent is a
    #: floor and the damage may be visible below the threshold too.
    dent_basis: str = "matrix"

    @property
    def semi_MPa(self) -> float:
        return min(self.empirical_MPa, self.growth_MPa)

    @property
    def governing(self) -> Governing:
        """What sets the semi_analytical residual strength: ``"pristine"``
        (no delamination, and no hole from a fibre-break core), ``"growth"``
        or ``"empirical"``."""
        if self.dpa_mm2 <= 0.0 and self.empirical_MPa >= self.pristine_MPa:
            return "pristine"
        return "growth" if self.growth_MPa < self.empirical_MPa else "empirical"


@dataclass(frozen=True, eq=False)
class Fe3dPoint:
    """fe3d at one energy: its residual strength, first-ply failure and
    growth stresses (MPa), and which of the two governs."""

    energy_J: float
    residual_MPa: float
    fpf_MPa: float
    growth_MPa: float
    governing: str  # "first_ply_failure" or "delamination_growth"


@dataclass(frozen=True, eq=False)
class TierComparisonTimeline(Timeline):
    """Keyframes of the tier comparison and its schedule.

    ``crossovers`` are the energies (J) at which the semi_analytical
    tier's governing mechanism changes (bisected to ``_BISECT_STEPS``
    halvings of a keyframe step, from just above the onset in the step that
    holds it), each of them a keyframe; ``visible_J`` the energy at which the
    dent reaches ``dent_threshold_mm`` (``None`` when it does not in the
    sweep); ``dent_floor_J`` the energy from which the predicted dent is
    only a lower bound (``AnalysisResults.dent_basis``), when that comes
    before ``visible_J``: the barely visible range ends at the lower of the
    two; ``fe3d`` the optional fe3d points.
    """

    scene: ClassVar[str] = SCENE
    frame_seconds: ClassVar[float] = 0.20  # measured at 1080p, one core

    config: AnalysisConfig
    keyframes: Tuple[TierKeyframe, ...]
    onset_J: float
    crossovers: Tuple[float, ...]
    visible_J: Optional[float]
    fe3d: Tuple[Fe3dPoint, ...]
    schedule: Schedule
    dent_threshold_mm: float = BVID_DENT_THRESHOLD_MM
    dent_floor_J: Optional[float] = None

    @property
    def energies(self) -> np.ndarray:
        return np.array([k.energy_J for k in self.keyframes])

    @property
    def tier(self) -> str:
        return "all"

    def series(self, name: str) -> np.ndarray:
        return np.array([getattr(k, name) for k in self.keyframes], dtype=float)

    def phase_at(self, t: float) -> Tuple[str, float]:
        return self.schedule.at(t)

    def energy_at(self, t: float) -> float:
        """The cursor energy at clip time ``t``: it sweeps the energies in
        each drawing phase, sits on the newest fe3d point in the fe3d
        phase, and stays at the last energy at the end."""
        e0, e1 = float(self.energies[0]), float(self.energies[-1])
        name, u = self.phase_at(t)
        if name == "hold_start":
            return e0
        if name == "fe3d":
            shown = self.fe3d_shown(t)
            return self.fe3d[shown - 1].energy_J if shown else e0
        if name == "hold_end":
            return e1
        return lerp(e0, e1, u)

    def revealed(self, t: float, phase: str) -> float:
        """How much of ``phase`` is drawn at ``t``: 0 before it, 1 after."""
        if phase not in {p.name for p in self.schedule.phases}:
            return 0.0
        return self.schedule.progress(t, phase)

    def fe3d_shown(self, t: float) -> int:
        """How many fe3d points are drawn at ``t``."""
        if not self.fe3d:
            return 0
        return int(math.ceil(self.revealed(t, "fe3d") * len(self.fe3d) - 1e-9))

    def draw(self, fig: Figure, t: float) -> None:
        draw_frame(fig, self, t)


# ---- Model -----------------------------------------------------------------


def schedule_for(n_fe3d: int) -> Schedule:
    """The clip's phases: hold, the empirical bound, the growth stress,
    the fe3d points (when there are any), the semi_analytical tier, hold."""
    phases = [
        Phase("hold_start", 0.04),
        Phase("empirical", 0.20, "ease_in_out"),
        Phase("growth", 0.20, "ease_in_out"),
    ]
    if n_fe3d:
        phases.append(Phase("fe3d", 0.12))
    phases += [Phase("tiers", 0.24, "ease_in_out"), Phase("hold_end", 0.14)]
    return Schedule(tuple(phases))


def check_config(cfg: AnalysisConfig) -> None:
    """``ValueError`` unless ``cfg`` is an impact-driven config."""
    if not isinstance(cfg, AnalysisConfig):
        raise ValueError(f"expected an AnalysisConfig (got {type(cfg).__name__})")
    if cfg.impact is None:
        raise ValueError(
            "the tier comparison sweeps the impact energy, so it needs an impact-driven "
            "config (AnalysisConfig.impact); a C-scan damage state has no energy to sweep"
        )


class _Model:
    """The two closed-form channels at any energy, one empirical run and one
    growth solve each."""

    def __init__(self, cfg: AnalysisConfig) -> None:
        self.cfg = cfg
        self.lam = Laminate(_resolve_material(cfg.material), cfg.layup_deg, cfg.ply_thickness_mm)

    def at(self, energy: float, growth_solve: bool = True) -> TierKeyframe:
        """The keyframe at ``energy``; without ``growth_solve`` its growth
        stress is left ``inf`` (for the dent alone)."""
        cfg = self.cfg
        assert cfg.impact is not None
        c = replace(cfg, tier="empirical", impact=replace(cfg.impact, energy_J=float(energy)))
        r = BvidAnalysis(c).run()
        growth, iface = math.inf, None
        if growth_solve and r.damage.delaminations:
            g = weakest_sublaminate_growth(
                self.lam,
                r.damage,
                boundary=cfg.panel.boundary,
                loading=cfg.loading,
                transverse_stress_ratio=cfg.transverse_stress_ratio,
            )
            if g is not None and math.isfinite(g.growth_stress_MPa):
                growth, iface = float(g.growth_stress_MPa), g.interface_index
        return TierKeyframe(
            energy_J=float(energy),
            pristine_MPa=float(r.pristine_strength_MPa),
            empirical_MPa=float(r.residual_strength_MPa),
            growth_MPa=growth,
            growth_interface=iface,
            dpa_mm2=float(r.dpa_mm2),
            dent_mm=float(r.damage.dent_depth_mm),
            dent_basis=r.dent_basis or "none",
        )


def _bisect(lo: float, hi: float, same_as_lo, steps: int = _BISECT_STEPS) -> float:
    """The energy in ``[lo, hi]`` where ``same_as_lo(E)`` turns false,
    halving ``steps`` times; the upper end of the last bracket."""
    for _ in range(steps):
        mid = 0.5 * (lo + hi)
        if same_as_lo(mid):
            lo = mid
        else:
            hi = mid
    return hi


def default_energy_max(cfg: AnalysisConfig, onset_J: Optional[float] = None) -> float:
    """The last energy of the sweep when none is given: the config's
    energy, or 4 x the onset energy when the config's energy is not more
    than 5% above the onset (little or no damage to compare)."""
    check_config(cfg)
    assert cfg.impact is not None
    onset = onset_energy_J(cfg) if onset_J is None else onset_J
    e = float(cfg.impact.energy_J)
    return e if e > 1.05 * onset else 4.0 * onset


def energy_grid(
    cfg: AnalysisConfig,
    energy_max: Optional[float] = None,
    n_energies: int = DEFAULT_N_ENERGIES,
) -> np.ndarray:
    """``n_energies`` keyframe energies from half the onset energy to
    ``energy_max``, plus the onset energy and ``NEAR_ONSET`` times it (those
    not within a tenth of the onset of another). ``energy_max`` defaults to the
    config's energy, or to 4 x the onset energy when the config's energy is
    not more than 5% above the onset (:func:`default_energy_max`)."""
    check_config(cfg)
    onset = onset_energy_J(cfg)
    hi = default_energy_max(cfg, onset) if energy_max is None else float(energy_max)
    lo = START_FRACTION * onset
    if isinstance(n_energies, bool) or not isinstance(n_energies, int) or n_energies < 2:
        raise ValueError(f"n_energies must be an integer >= 2 (got {n_energies!r})")
    if not (math.isfinite(hi) and hi > lo):
        raise ValueError(
            f"energy_max must be above half the onset energy, {lo:.3g} J (got {hi:g} J)"
        )
    e = np.linspace(lo, hi, n_energies)
    if lo < onset < hi and not np.any(np.isclose(e, onset, rtol=0, atol=1e-9)):
        e = np.sort(np.append(e, onset))
    for near in onset * np.array(NEAR_ONSET):
        if near < hi and np.min(np.abs(e - near)) > 0.1 * onset:
            e = np.sort(np.append(e, near))
    return e


def _fe3d_points(
    cfg: AnalysisConfig, energies: "Sequence[float] | np.ndarray"
) -> Tuple[Fe3dPoint, ...]:
    from bvidfe.analysis.fe_fields import fe3d_field_history

    assert cfg.impact is not None
    mesh = cfg.mesh or MeshParams()
    out = []
    for e in energies:
        c = replace(cfg, tier="fe3d", mesh=mesh, impact=replace(cfg.impact, energy_J=float(e)))
        f = fe3d_field_history(c)
        growth = f.growth.growth_stress_MPa if f.growth is not None else math.inf
        out.append(
            Fe3dPoint(
                energy_J=float(e),
                residual_MPa=float(f.residual_strength_MPa),
                fpf_MPa=float(f.fpf_residual_MPa),
                growth_MPa=float(growth),
                governing=str(f.governing),
            )
        )
    return tuple(out)


def fe3d_energies(onset_J: float, energy_max: float, n: int) -> np.ndarray:
    """The fe3d energies: ``energy_max * k / n`` for ``k = 1 .. n``, those
    at or below the onset (no damage, the pristine strength) left out."""
    e = energy_max * np.arange(1, n + 1) / n
    return e[e > onset_J]


def build_timeline(
    cfg: AnalysisConfig,
    *,
    energy_max: Optional[float] = None,
    n_energies: int = DEFAULT_N_ENERGIES,
    fe3d_points: int = 0,
) -> TierComparisonTimeline:
    """Run the comparison of ``cfg`` (impact-driven; ``cfg.tier`` is not
    read) and return its timeline.

    One empirical run and one growth solve per keyframe energy
    (:func:`energy_grid` and the energies solved for the crossovers), the
    crossovers and the visibility energy by bisection, and up to ``fe3d_points`` fe3d runs (0 to
    ``MAX_FE3D_POINTS``, each two fe3d solves on ``cfg.mesh`` or the 5 mm
    default; the fe3d size cap applies) at :func:`fe3d_energies`.
    """
    from bvidfe.sweep.parametric_sweep import _dedupe_impact_warnings

    check_config(cfg)
    if isinstance(fe3d_points, bool) or not isinstance(fe3d_points, int):
        raise ValueError(f"fe3d_points must be an integer (got {fe3d_points!r})")
    if not 0 <= fe3d_points <= MAX_FE3D_POINTS:
        raise ValueError(f"fe3d_points must be 0 to {MAX_FE3D_POINTS} (got {fe3d_points})")
    grid = energy_grid(cfg, energy_max, n_energies)
    onset = onset_energy_J(cfg)
    model = _Model(cfg)
    with _dedupe_impact_warnings():
        keys = [model.at(float(e)) for e in grid]
        crossovers = []
        solved: List[TierKeyframe] = []
        for a, b in zip(keys, keys[1:]):
            first = a.governing == "pristine" != b.governing
            if first and ABOVE_ONSET * onset < b.energy_J:
                # Damage starts at the onset, not at the next keyframe.
                a = model.at(ABOVE_ONSET * onset)
            if a.governing == b.governing or a.governing == "pristine":
                continue
            seen = {a.energy_J: a, b.energy_J: b}

            def same(e: float, gov: Governing = a.governing, seen: dict = seen) -> bool:
                seen[e] = model.at(e)
                return seen[e].governing == gov

            crossovers.append(_bisect(a.energy_J, b.energy_J, same))
            solved += seen.values()
        # The energies solved for the crossovers are keyframes too, so the
        # curves cross, and the ribbon changes, where the model says.
        keys = [k for _, k in sorted({k.energy_J: k for k in keys + solved}.items())]
        thr = BVID_DENT_THRESHOLD_MM
        visible: Optional[float] = None
        for a, b in zip(keys, keys[1:]):
            if a.dent_mm < thr <= b.dent_mm:
                visible = _bisect(
                    a.energy_J, b.energy_J, lambda e: model.at(e, growth_solve=False).dent_mm < thr
                )
                break
        if keys[0].dent_mm >= thr:
            visible = keys[0].energy_J
        # From where the dent is a floor (past the fibre-failure knee of a
        # material without a second dent regime), if that is before it
        # reaches the threshold.
        floor: Optional[float] = None
        for a, b in zip(keys, keys[1:]):
            if a.dent_basis != "lower_bound" and b.dent_basis == "lower_bound":
                floor = _bisect(
                    a.energy_J,
                    b.energy_J,
                    lambda e: model.at(e, growth_solve=False).dent_basis != "lower_bound",
                )
                break
        if keys[0].dent_basis == "lower_bound":
            floor = keys[0].energy_J
        if floor is not None and visible is not None and floor >= visible:
            floor = None
        fe3d: Tuple[Fe3dPoint, ...] = ()
        if fe3d_points:
            fe3d_e = fe3d_energies(onset, float(grid[-1]), fe3d_points)
            if fe3d_e.size == 0:
                raise ValueError(
                    f"none of the {fe3d_points} fe3d energies (the last energy "
                    f"{float(grid[-1]):.3g} J x k / {fe3d_points}) is above the onset energy, "
                    f"{onset:.3g} J: there would be no damage to solve; raise the last "
                    "energy or ask for no fe3d points"
                )
            fe3d = _fe3d_points(cfg, fe3d_e)
    return TierComparisonTimeline(
        config=cfg,
        keyframes=tuple(keys),
        onset_J=onset,
        crossovers=tuple(crossovers),
        visible_J=visible,
        fe3d=fe3d,
        schedule=schedule_for(len(fe3d)),
        dent_floor_J=floor,
    )


# ---- Drawing -----------------------------------------------------------------

# Layout, px on the 1920 x 1080 canvas.
_PLOT = (130, 252, 1000, 590)  # left, top, width, height of the strength plot
_RIBBON_TOP = 932
_RIBBON_H = 26
_RIGHT_X = 1300

_C_EMP = CATEGORICAL[0]
_C_GROWTH = CATEGORICAL[1]
_C_FE3D = CATEGORICAL[2]
_C_SEMI = TEXT


def _load_word(cfg: AnalysisConfig) -> str:
    return "CAI" if cfg.loading == "compression" else "TAI"


def _empirical_name(cfg: AnalysisConfig) -> str:
    return "Soutis bound" if cfg.loading == "compression" else "fibre-damage hole"


def _empirical_input(cfg: AnalysisConfig) -> str:
    """What the empirical bound is computed from."""
    return "damage area" if cfg.loading == "compression" else "damage width"


def _pristine_word(tl: TierComparisonTimeline, energy_J: float) -> str:
    """What an undamaged strength at ``energy_J`` is put down to. Above the
    onset there is damage (the dent), only no delamination: a one-ply panel
    has no interface."""
    return "no damage" if energy_J <= tl.onset_J else "no delamination"


def _crossover_labels(tl: TierComparisonTimeline) -> List[str]:
    """The crossover energies, to 0.1 J or as finely as tells them apart."""
    labels: List[str] = []
    for decimals in (1, 2, 3):
        labels = [f"{x:.{decimals}f} J" for x in tl.crossovers]
        if len(set(labels)) == len(labels):
            break
    return labels


def _visible_upto(e: np.ndarray, v: np.ndarray, energy: float) -> Tuple[np.ndarray, np.ndarray]:
    """The curve up to ``energy``, its end interpolated (drawing only)."""
    past = e <= energy
    xs, ys = e[past], v[past]
    if energy < e[-1] and np.any(~past):
        j = int(np.argmax(~past))
        if j > 0 and np.isfinite(v[j - 1]) and np.isfinite(v[j]):
            w = (energy - e[j - 1]) / (e[j] - e[j - 1])
            xs = np.append(xs, energy)
            ys = np.append(ys, lerp(float(v[j - 1]), float(v[j]), w))
    return xs, ys


def _plot_axes(fig: Figure, tl: TierComparisonTimeline) -> Axes:
    left, top, width, height = _PLOT
    ax = fr.px_axes(fig, left, top, width, height)
    fr.style_axes(ax)
    e = tl.energies
    pristine = tl.keyframes[0].pristine_MPa
    ax.set_xlim(0.0, float(e[-1]) * 1.02)
    ax.set_ylim(0.0, pristine * 1.12)
    ax.set_xlabel("Impact energy (J)", fontsize=fr.pt(fr.AXIS_PX), color=TEXT_2)
    ax.set_ylabel(
        f"Residual strength, {_load_word(tl.config)} (MPa)",
        fontsize=fr.pt(fr.AXIS_PX),
        color=TEXT_2,
    )
    ax.locator_params(axis="x", nbins=8)

    def to_knockdown(v: ArrayLike) -> ArrayLike:
        return np.asarray(v, dtype=float) / pristine

    def to_strength(k: ArrayLike) -> ArrayLike:
        return np.asarray(k, dtype=float) * pristine

    sec = ax.secondary_yaxis("right", functions=(to_knockdown, to_strength))
    sec.set_ylabel("Knockdown", fontsize=fr.pt(fr.AXIS_PX), color=TEXT_2)
    sec.tick_params(colors=TEXT_2, labelsize=fr.pt(fr.TICK_PX))
    sec.spines["right"].set_color(BASELINE)
    ax.axhline(pristine, color=TEXT_2, linewidth=fr.lw(1.8), linestyle=(0, (5, 3)), zorder=2)
    ax.text(
        0.01 * float(e[-1]),
        pristine,
        f"pristine {pristine:.0f} MPa",
        fontsize=fr.pt(fr.CAPTION_PX),
        color=TEXT_2,
        ha="left",
        va="bottom",
    )
    # The barely visible range: damaged, the dent below the threshold and
    # not a mere lower bound.
    ends = [x for x in (tl.visible_J, tl.dent_floor_J) if x is not None]
    top_e = min(ends) if ends else float(e[-1]) * 1.02
    # A band too narrow for its name is named in the label of its end.
    narrow = tl.onset_J < top_e and (top_e - tl.onset_J) < 0.2 * float(e[-1])
    if tl.onset_J < top_e:
        ax.axvspan(tl.onset_J, top_e, color=BAND, zorder=0, linewidth=0)
    if tl.onset_J < top_e and not narrow:
        ax.text(
            0.5 * (tl.onset_J + top_e),
            pristine * 1.09,
            "barely visible",
            fontsize=fr.pt(fr.CAPTION_PX + 2),
            color=TEXT_2,
            weight="bold",
            ha="center",
            va="center",
        )
    # One label on this row: where the barely visible range ends.
    end_J: Optional[float]
    if tl.dent_floor_J is not None:
        end_J, what = tl.dent_floor_J, "a lower bound"
    elif tl.visible_J is not None:
        end_J, what = tl.visible_J, f"≥ {tl.dent_threshold_mm:.2f} mm"
    else:
        end_J, what = None, ""
    if end_J is not None:
        end_txt = (
            f" barely visible below {end_J:.1f} J; from there the dent is {what}"
            if narrow
            else f"dent {what} from {end_J:.1f} J "
        )
        ax.axvline(end_J, color=TEXT_2, linewidth=fr.lw(1.5), linestyle=(0, (1.5, 2.5)))
        late = end_J > 0.6 * float(e[-1])
        ax.text(
            end_J,
            pristine * 1.03,
            end_txt,
            fontsize=fr.pt(fr.CAPTION_PX),
            color=TEXT_2,
            ha="right" if late else "left",
            va="bottom",
        )
    ax.axvline(tl.onset_J, color=BASELINE, linewidth=fr.lw(1.5), zorder=1)
    ax.text(
        tl.onset_J,
        pristine * 0.06,
        f" onset {tl.onset_J:.1f} J",
        fontsize=fr.pt(fr.CAPTION_PX),
        color=TEXT_2,
        ha="left",
        va="bottom",
        path_effects=[withStroke(linewidth=fr.lw(5.0), foreground=BAND)],
    )
    return ax


def _curves(ax: Axes, tl: TierComparisonTimeline, t: float, cursor: float) -> None:
    e = tl.energies
    emp, growth = tl.series("empirical_MPa"), tl.series("growth_MPa")
    for phase, values, colour in (
        ("empirical", emp, _C_EMP),
        ("growth", growth, _C_GROWTH),
    ):
        p = tl.revealed(t, phase)
        if p <= 0.0:
            continue
        upto = cursor if p < 1.0 else float(e[-1])
        xs, ys = _visible_upto(e, values, upto)
        ax.plot(xs, ys, color=colour, linewidth=fr.lw(3.2), zorder=4)
        if p < 1.0 and len(xs) and np.isfinite(ys[-1]):
            ax.plot(
                [xs[-1]],
                [ys[-1]],
                marker="o",
                markersize=fr.pt(14),
                markerfacecolor=colour,
                markeredgecolor=SURFACE,
                markeredgewidth=fr.lw(2.5),
                zorder=6,
            )
    # fe3d points: residual filled, its first-ply failure open when growth
    # governs (the residual is then the growth stress).
    for k in range(tl.fe3d_shown(t)):
        pt = tl.fe3d[k]
        ax.plot(
            [pt.energy_J],
            [pt.residual_MPa],
            marker="D",
            markersize=fr.pt(16),
            markerfacecolor=_C_FE3D,
            markeredgecolor=SURFACE,
            markeredgewidth=fr.lw(2.0),
            zorder=7,
        )
        if (
            pt.governing == "delamination_growth"
            and pt.fpf_MPa < tl.keyframes[0].pristine_MPa * 1.1
        ):
            ax.plot(
                [pt.energy_J],
                [pt.fpf_MPa],
                marker="D",
                markersize=fr.pt(14),
                markerfacecolor=SURFACE,
                markeredgecolor=_C_FE3D,
                markeredgewidth=fr.lw(2.2),
                zorder=7,
            )
    # The semi_analytical tier: the lower of the two closed-form channels.
    p = tl.revealed(t, "tiers")
    if p > 0.0:
        upto = cursor if p < 1.0 else float(e[-1])
        xs, ys = _visible_upto(e, tl.series("semi_MPa"), upto)
        ax.plot(xs, ys, color=_C_SEMI, linewidth=fr.lw(6.0), alpha=0.22, zorder=3)
        ax.plot(xs, ys, color=_C_SEMI, linewidth=fr.lw(1.6), zorder=5)
        pristine = tl.keyframes[0].pristine_MPa
        px_J = (ax.get_xlim()[1] - ax.get_xlim()[0]) / _PLOT[2]  # J per px
        ends: List[float] = []  # where the last label of each row ends, J
        for x, label in zip(tl.crossovers, _crossover_labels(tl)):
            # A label that would run into the one before goes a row higher.
            row = next((r for r, end in enumerate(ends) if x > end), len(ends))
            ends[row : row + 1] = [x + 0.65 * fr.CAPTION_PX * (len(label) + 1) * px_J]
            if x <= upto:
                ax.axvline(x, color=TEXT, linewidth=fr.lw(1.4), linestyle=(0, (4, 3)), zorder=2)
                ax.text(
                    x,
                    pristine * (0.14 + 0.05 * row),
                    f" {label}",
                    fontsize=fr.pt(fr.CAPTION_PX),
                    color=TEXT,
                    weight="bold",
                    ha="left",
                    va="bottom",
                )


def _ribbon(fig: Figure, tl: TierComparisonTimeline, t: float, cursor: float) -> None:
    """Below the plot: what sets the semi_analytical strength, energy by
    energy, split at the onset and at the bisected crossovers."""
    left, _, width, _ = _PLOT
    fr.text_px(
        fig,
        fr.MARGIN,
        _RIBBON_TOP - 22,
        "semi_analytical is set by",
        fr.CAPTION_PX + 2,
        TEXT,
        weight="bold",
        ha="left",
    )
    ax = fr.px_axes(fig, left, _RIBBON_TOP, width, _RIBBON_H)
    ax.set_axis_off()
    e = tl.energies
    ax.set_xlim(0.0, float(e[-1]) * 1.02)
    ax.set_ylim(0.0, 1.0)
    p = tl.revealed(t, "tiers")
    if p <= 0.0:
        return
    upto = cursor if p < 1.0 else float(e[-1])
    colours = {"pristine": BASELINE, "empirical": _C_EMP, "growth": _C_GROWTH}
    emp = _empirical_name(tl.config)
    # The name of each mechanism, and a short one for a narrow segment.
    names = {
        "empirical": (emp, "Soutis" if emp == "Soutis bound" else "hole"),
        "growth": ("delamination growth", "growth"),
    }
    # Segments: governing mechanism between consecutive edges.
    edges = [float(e[0])]
    govs = [tl.keyframes[0].governing]
    for a, b in zip(tl.keyframes, tl.keyframes[1:]):
        if b.governing != a.governing:
            # Damage starts at the onset; a crossover is itself a keyframe.
            first = a.governing == "pristine"
            edges.append(max(tl.onset_J, a.energy_J) if first else b.energy_J)
            govs.append(b.governing)
    edges.append(float(e[-1]))
    for (x0, x1), g in zip(zip(edges, edges[1:]), govs):
        x1d = min(x1, upto)
        if x1d <= x0:
            continue
        ax.axvspan(x0, x1d, color=colours[g], alpha=0.85, linewidth=0)
        px = (x1d - x0) / (1.02 * float(e[-1])) * width
        words = names.get(g) or (_pristine_word(tl, x1),)
        name = next((v for v in words if 0.65 * fr.CAPTION_PX * len(v) + 8 < px), None)
        if name is not None:
            ax.text(
                0.5 * (x0 + x1d),
                0.5,
                name,
                fontsize=fr.pt(fr.CAPTION_PX),
                color=SURFACE if g != "pristine" else TEXT,
                weight="bold",
                ha="center",
                va="center",
            )


def _row(fig: Figure, y: float, label: str, value: str, colour: str, marker: str = "━━") -> None:
    fr.text_px(fig, _RIGHT_X, y, marker, fr.CAPTION_PX + 2, colour, ha="left", weight="bold")
    fr.text_px(fig, _RIGHT_X + 40, y, label, fr.CAPTION_PX + 2, TEXT_2, ha="left")
    t = fr.text_px(fig, fr.W - fr.MARGIN, y, value, fr.CAPTION_PX + 2, TEXT, ha="right")
    fr.fit_width(fig, t, 330)


def _panel(fig: Figure, tl: TierComparisonTimeline, t: float, cursor: float) -> None:
    kf = tl.keyframes[nearest(tl.energies, cursor)]
    right = fr.W - fr.MARGIN
    fr.text_px(
        fig, _RIGHT_X, 186, f"At {kf.energy_J:.1f} J", fr.PANEL_PX, TEXT, weight="bold", ha="left"
    )
    visible = kf.dent_mm >= tl.dent_threshold_mm
    floor = kf.dent_basis == "lower_bound"
    alert = visible or floor
    if visible:
        verdict = "the dent is visible"
    elif floor:
        verdict = "the dent is a lower bound: it may be visible"
    else:
        verdict = "barely visible: the dent is below the threshold"
    dent_txt = f"dent {'≥ ' if floor else ''}{kf.dent_mm:.2f} mm"
    damage = (
        f"damage area {kf.dpa_mm2:,.0f} mm², {dent_txt}"
        if kf.dpa_mm2 > 0
        else (
            "below the damage onset: no damage"
            if kf.energy_J <= tl.onset_J
            else f"no delamination, {dent_txt}"
        )
    )
    fr.text_px(fig, _RIGHT_X, 220, damage, fr.CAPTION_PX + 2, TEXT_2, ha="left")
    if kf.dpa_mm2 > 0:
        fr.text_px(
            fig,
            _RIGHT_X,
            248,
            verdict,
            fr.CAPTION_PX + 2,
            TEXT if alert else TEXT_2,
            ha="left",
            weight="bold" if alert else "normal",
        )
    pristine = kf.pristine_MPa

    def strength(v: float) -> str:
        return f"{v:.1f} MPa  ·  {v / pristine:.3f}"

    fr.text_px(fig, _RIGHT_X, 300, "Mechanisms", fr.PANEL_PX, TEXT, weight="bold", ha="left")
    fr.text_px(fig, right, 300, "MPa  ·  knockdown", fr.CAPTION_PX, TEXT_2, ha="right")
    y = 340.0
    if tl.revealed(t, "empirical") > 0:
        _row(
            fig,
            y,
            f"{_empirical_name(tl.config)} ({_empirical_input(tl.config)})",
            strength(kf.empirical_MPa),
            _C_EMP,
        )
        y += 34
    if tl.revealed(t, "growth") > 0:
        if math.isfinite(kf.growth_MPa):
            # Just above the onset the delaminations are tiny.
            huge = kf.growth_MPa > 10.0 * pristine
            value = "over 10 × pristine" if huge else strength(kf.growth_MPa)
            label = f"delamination growth, interface {kf.growth_interface}"
        else:
            value, label = "none grows", "delamination growth"
        _row(fig, y, label, value, _C_GROWTH)
        y += 34
    shown = tl.fe3d_shown(t)
    if shown:
        pt = min(tl.fe3d[:shown], key=lambda p: abs(p.energy_J - cursor))
        _row(
            fig,
            y,
            f"fe3d first-ply failure at {pt.energy_J:.1f} J",
            strength(pt.fpf_MPa),
            _C_FE3D,
            "◆",
        )
        y += 34

    fr.text_px(fig, _RIGHT_X, y + 30, "Tiers", fr.PANEL_PX, TEXT, weight="bold", ha="left")
    y += 70
    rows: List[Tuple[str, str, str, str]] = []
    if tl.revealed(t, "empirical") > 0:
        rows.append(("empirical", strength(kf.empirical_MPa), _empirical_name(tl.config), _C_EMP))
    if tl.revealed(t, "tiers") > 0:
        gov = {
            "pristine": _pristine_word(tl, kf.energy_J),
            "empirical": _empirical_name(tl.config),
            "growth": "delamination growth",
        }[kf.governing]
        rows.append(("semi_analytical", strength(kf.semi_MPa), f"the lower: {gov}", _C_SEMI))
    if shown:
        pt = min(tl.fe3d[:shown], key=lambda p: abs(p.energy_J - cursor))
        gov = "first-ply failure" if pt.governing == "first_ply_failure" else "delamination growth"
        rows.append(
            (f"fe3d ({pt.energy_J:.1f} J)", strength(pt.residual_MPa), f"the lower: {gov}", _C_FE3D)
        )
    for name, value, why, colour in rows:
        fr.text_px(fig, _RIGHT_X, y, name, fr.CAPTION_PX + 2, colour, ha="left", weight="bold")
        fr.text_px(fig, right, y, value, fr.CAPTION_PX + 2, TEXT, ha="right")
        fr.text_px(fig, _RIGHT_X, y + 24, why, fr.CAPTION_PX, TEXT_2, ha="left")
        y += 62
    if not tl.fe3d:
        fr.text_px(
            fig,
            _RIGHT_X,
            max(y + 10, 880.0),
            "fe3d not run in this clip",
            fr.CAPTION_PX,
            MUTED,
            ha="left",
        )


def _event(tl: TierComparisonTimeline, t: float) -> str:
    name, _ = tl.phase_at(t)
    emp = _empirical_name(tl.config)
    source = "projected damage area"
    if tl.config.loading != "compression":
        source = "damage width across the load"
    return {
        "hold_start": "The residual strength against the impact energy, mechanism by mechanism",
        "empirical": f"empirical: the {emp}, from the {source}",
        "growth": "The stress at which the weakest delamination grows: the buckled film "
        "reaches G_c",
        "fe3d": "fe3d: first-ply failure in the 3D model of the damaged panel, or growth",
        "tiers": "semi_analytical takes the lower of the two",
        "hold_end": _summary(tl),
    }[name]


def _summary(tl: TierComparisonTimeline) -> str:
    emp = _empirical_name(tl.config)
    damaged = [k for k in tl.keyframes if k.governing != "pristine"]
    if not damaged:
        what = _pristine_word(tl, float(tl.energies[-1])).capitalize()
        return f"{what} in this sweep: every tier gives the pristine strength"
    govs = {k.governing for k in damaged}
    if govs == {"empirical"}:
        return f"The {emp} governs at every energy: semi_analytical equals empirical"
    if govs == {"growth"}:
        return "Delamination growth governs at every energy: semi_analytical is below empirical"
    *first, last = _crossover_labels(tl)
    xs = f"{', '.join(first)} and {last}" if first else last
    return f"The governing mechanism changes at {xs}"


def draw_frame(fig: Figure, timeline: TierComparisonTimeline, t: float) -> None:
    """Draw the frame at clip time ``t`` (0 to 1) into ``fig`` (cleared
    first). Pure: no model call."""
    tl = timeline
    cfg = tl.config
    with fr.style_context():
        fig.clear()
        fig.set_facecolor(SURFACE)
        cursor = tl.energy_at(t)
        kf = tl.keyframes[nearest(tl.energies, cursor)]
        assert cfg.impact is not None
        subtitle = (
            f"{fr.material_name(cfg)}  {fr.layup_label(cfg.layup_deg)}  ·  "
            f"{fr.impactor_label(cfg.impact)}  ·  "
            f"{cfg.panel.Lx_mm:g} × {cfg.panel.Ly_mm:g} mm panel"
        )
        fr.draw_title_band(
            fig,
            "Residual strength by tier, and the mechanism that sets it",
            subtitle,
            readout=f"{kf.energy_J:.1f} J",
            readout_sub=f"impact energy  ·  {_load_word(cfg)}",
        )
        caveats = fr.honesty_notes(cfg)
        if tl.fe3d:
            caveats.append("fe3d: qualitative; linear elastic to first-ply failure")
        fr.draw_caveats(fig, caveats)
        name, _ = tl.phase_at(t)
        colour = STATUS["serious"] if name == "hold_end" else BASELINE
        fr.text_px(fig, fr.MARGIN, 196, "▲", 16, colour, ha="left")
        ev = fr.text_px(
            fig,
            fr.MARGIN + 24,
            196,
            _event(tl, t),
            fr.CAPTION_PX + 4,
            TEXT,
            weight="bold" if name == "hold_end" else "normal",
            ha="left",
        )
        fr.fit_width(fig, ev, _RIGHT_X - fr.MARGIN - 60)
        ax = _plot_axes(fig, tl)
        _curves(ax, tl, t, cursor)
        _ribbon(fig, tl, t, cursor)
        _panel(fig, tl, t, cursor)
        runs = f"{len(tl.keyframes)} energies, an empirical run and a growth solve each"
        if tl.fe3d:
            runs += f"; fe3d at {len(tl.fe3d)}"
        fr.draw_footer(fig, fr.config_summary(cfg) + f"  ·  {runs}")
