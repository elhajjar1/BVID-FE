#!/usr/bin/env python3
"""A 1080p animation of the validation, for talks: predicted against
measured residual strength, one measured dataset at a time.

The clip draws the 1:1 line and the ±15% band (the validation target),
then each dataset's coupons in turn (the empirical tier; semi_analytical
is identical on every measured coupon, since the Soutis bound governs), a
table beside it filling in with each dataset's case count and mean
absolute error, then the fe3d points where the validation run has them.

It reads the per-coupon CSV of ``validation/plot_validation.py``, so every
number it prints is that run's: the MAEs equal those in
``validation/README.md``. Run from the repository root::

    python validation/animate_validation.py                 # validation.mp4
    python validation/animate_validation.py --preview       # three stills
    python validation/animate_validation.py --format gif --out v.gif

Every frame carries the citation of BVID-FE (``bvidfe.citation``).
"""

from __future__ import annotations

import argparse
import math
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import ClassVar, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter

from bvidfe.viz.anim import AnimationSpec, encode_timeline, preview_frames
from bvidfe.viz.anim import frame as fr
from bvidfe.viz.anim.timeline import Phase, Schedule, Timeline, clamp01, smoothstep
from bvidfe.viz.style import BAND, CATEGORICAL, GRID, MUTED, SURFACE, TEXT, TEXT_2

HERE = Path(__file__).resolve().parent
DEFAULT_POINTS = HERE.parent / "docs" / "validation_plots" / "validation_points.csv"
BAND_PCT = 15.0
# A coupon's key in the CSV: the same in every tier's rows of it.
COUPON_KEY = ("note", "energy_J", "measured_MPa")

# Order of appearance, label, colour and marker (those of
# validation/plot_validation.py: the colour is the material, the marker the
# dataset), and whether the validation gates it.
_AS4_8552, _IM7_8552 = CATEGORICAL[0], CATEGORICAL[7]
_AS4_3501, _T800S = CATEGORICAL[3], CATEGORICAL[2]
DATASETS: Tuple[Tuple[str, str, str, str, bool], ...] = (
    ("ncamp_as4_8552_cai", "NCAMP AS4/8552", _AS4_8552, "o", True),
    ("lovejoy_scotti_im7_8552_cai", "Lovejoy & Scotti IM7/8552", _IM7_8552, "s", True),
    ("gonzalez_as4_8552_cai", "González AS4/8552", _AS4_8552, "D", False),
    ("rhead_as4_8552_cai", "Rhead et al. AS4/8552", _AS4_8552, "p", False),
    ("sun_hallett_im7_8552_cai", "Sun & Hallett IM7/8552", _IM7_8552, "P", False),
    ("poe_as4_3501_6_cai", "Poe et al. AS4/3501-6", _AS4_3501, "X", False),
    ("demuts_as4_3501_6_cai", "Demuts et al. AS4/3501-6", _AS4_3501, "h", False),
    ("portanova_as4_3501_6_cai", "Portanova AS4/3501-6", _AS4_3501, "<", False),
    ("hasebe_t800s_3900_2b_cai", "Hasebe et al. T800S/3900-2B", _T800S, "^", False),
    ("korbelin_m21_t800s_tai", "Körbelin et al. M21/T800S, TAI", _T800S, "v", False),
    ("portanova_as4_3501_6_tai", "Portanova AS4/3501-6, TAI", _AS4_3501, "*", False),
)


def mae_pct(pred: Sequence[float], meas: Sequence[float]) -> float:
    """Mean absolute error (%) of ``pred`` against ``meas``."""
    p, m = np.asarray(pred, float), np.asarray(meas, float)
    return float(np.mean(np.abs(p / m - 1.0)) * 100.0)


@dataclass(frozen=True, eq=False)
class DatasetPoints:
    """One dataset's coupons, in the order they appear (by measured
    strength), with the fe3d predictions when the run has them."""

    name: str
    label: str
    colour: str
    marker: str
    gated: bool
    measured: np.ndarray
    predicted: np.ndarray
    fe3d: Optional[np.ndarray]  # aligned with measured (NaN: not run), or None

    @property
    def n(self) -> int:
        return int(self.measured.size)

    @property
    def mae(self) -> float:
        return mae_pct(self.predicted, self.measured)

    @property
    def n_fe3d(self) -> int:
        return 0 if self.fe3d is None else int(np.isfinite(self.fe3d).sum())

    @property
    def mae_fe3d(self) -> Optional[float]:
        """The fe3d MAE over the coupons it was run on."""
        if self.fe3d is None:
            return None
        ok = np.isfinite(self.fe3d)
        return mae_pct(self.fe3d[ok], self.measured[ok])


def _key(row: pd.Series) -> tuple:
    return tuple(row[k] for k in COUPON_KEY)


def load_points(path: Path = DEFAULT_POINTS) -> Tuple[DatasetPoints, ...]:
    """The datasets of the validation CSV, in ``DATASETS`` order (the ones
    the CSV has)."""
    df = pd.read_csv(path)
    out = []
    for name, label, colour, marker, gated in DATASETS:
        emp = df[(df["dataset"] == name) & (df["tier"] == "empirical")].reset_index(drop=True)
        if emp.empty:
            continue
        order = np.argsort(emp["measured_MPa"].to_numpy(float), kind="stable")
        fe = df[(df["dataset"] == name) & (df["tier"] == "fe3d")]
        fe3d = None
        if len(fe):
            # Each fe3d row matched to its coupon by key, whatever the
            # rows' order; NaN where fe3d was not run on a coupon.
            by_key = {_key(r): float(r["predicted_MPa"]) for _, r in fe.iterrows()}
            fe3d = np.array([by_key.get(_key(r), np.nan) for _, r in emp.iterrows()])[order]
        out.append(
            DatasetPoints(
                name=name,
                label=label,
                colour=colour,
                marker=marker,
                gated=gated,
                measured=emp["measured_MPa"].to_numpy(float)[order],
                predicted=emp["predicted_MPa"].to_numpy(float)[order],
                fe3d=fe3d,
            )
        )
    if not out:
        raise ValueError(f"{path}: no empirical rows of a known dataset")
    return tuple(out)


def schedule_for(datasets: Sequence[DatasetPoints]) -> Schedule:
    """A hold, one phase per dataset (longer for a large one), the fe3d
    points when there are any, and a hold."""
    phases = [Phase("hold_start", 0.05)]
    for d in datasets:
        phases.append(Phase(d.name, 0.08 + 0.004 * min(d.n, 50)))
    if any(d.fe3d is not None for d in datasets):
        phases.append(Phase("fe3d", 0.14, "ease_in_out"))
    phases.append(Phase("hold_end", 0.16))
    return Schedule(tuple(phases))


@dataclass(frozen=True, eq=False)
class ValidationTimeline(Timeline):
    """The validation build-up: the datasets and the clip schedule."""

    scene: ClassVar[str] = "validation"
    frame_seconds: ClassVar[float] = 0.18

    datasets: Tuple[DatasetPoints, ...]
    schedule: Schedule

    @property
    def n_coupons(self) -> int:
        return sum(d.n for d in self.datasets)

    def shown(self, t: float, d: DatasetPoints) -> float:
        """How many of ``d``'s coupons are drawn at ``t`` (fractional: the
        newest is growing in)."""
        return self.schedule.progress(t, d.name) * d.n

    def fe3d_shown(self, t: float) -> float:
        names = {p.name for p in self.schedule.phases}
        return self.schedule.progress(t, "fe3d") if "fe3d" in names else 0.0

    def draw(self, fig: Figure, t: float) -> None:
        draw_frame(fig, self, t)


def build_timeline(path: Path = DEFAULT_POINTS) -> ValidationTimeline:
    datasets = load_points(path)
    return ValidationTimeline(datasets=datasets, schedule=schedule_for(datasets))


# ---- Drawing -----------------------------------------------------------------

_PLOT = (150, 190, 730, 730)  # left, top, width, height (square)
_TABLE_X = 1000


def _marker_px(d: DatasetPoints) -> float:
    return 22.0 if d.marker == "*" else 15.0  # a star's points are thin


def _limits(tl: ValidationTimeline) -> Tuple[float, float]:
    vals = np.concatenate(
        [
            np.concatenate([d.measured, d.predicted] + ([d.fe3d] if d.fe3d is not None else []))
            for d in tl.datasets
        ]
    )
    vals = vals[vals > 0]
    return float(vals.min()) / 1.3, float(vals.max()) * 1.3


def _plot(fig: Figure, tl: ValidationTimeline, t: float) -> None:
    left, top, width, height = _PLOT
    ax = fr.px_axes(fig, left, top, width, height)
    fr.style_axes(ax, grid=False)
    lo, hi = _limits(tl)
    x = np.geomspace(lo, hi, 200)
    ax.fill_between(
        x, x * (1 - BAND_PCT / 100), x * (1 + BAND_PCT / 100), color=BAND, lw=0, zorder=0
    )
    ax.plot([lo, hi], [lo, hi], color=TEXT_2, linewidth=fr.lw(1.8), zorder=1)
    ax.set_xscale("log")
    ax.set_yscale("log")
    plain = FuncFormatter(lambda val, _: f"{val:g}")
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_locator(LogLocator(base=10, subs=(1.0, 2.0, 5.0)))
        axis.set_major_formatter(plain)
        axis.set_minor_formatter(NullFormatter())
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_aspect("equal")
    ax.grid(True, color=GRID, linewidth=fr.lw(1.0), zorder=0)
    ax.set_axisbelow(True)
    ax.set_xlabel("Measured residual strength (MPa)", fontsize=fr.pt(fr.AXIS_PX), color=TEXT_2)
    ax.set_ylabel("Predicted residual strength (MPa)", fontsize=fr.pt(fr.AXIS_PX), color=TEXT_2)
    ax.text(
        lo * 1.15,
        lo * 1.15 * (1 + BAND_PCT / 100) * 1.12,
        f"±{BAND_PCT:g}%",
        fontsize=fr.pt(fr.CAPTION_PX),
        color=TEXT_2,
        ha="left",
        va="bottom",
        rotation=45,
        rotation_mode="anchor",
    )
    fe = tl.fe3d_shown(t)
    for d in tl.datasets:
        k = tl.shown(t, d)
        n_full = int(math.floor(k))
        dense = d.n > 50
        size = fr.pt(9 if dense else _marker_px(d))
        alpha = 0.55 if dense else 0.95
        if n_full:
            ax.plot(
                d.measured[:n_full],
                d.predicted[:n_full],
                linestyle="none",
                marker=d.marker,
                markersize=size,
                markerfacecolor=d.colour,
                markeredgecolor=SURFACE,
                markeredgewidth=fr.lw(1.0),
                alpha=alpha,
                zorder=3 if dense else 4,
            )
        if n_full < d.n and k > n_full:
            # The newest coupon grows in.
            g = smoothstep(clamp01(k - n_full))
            ax.plot(
                [d.measured[n_full]],
                [d.predicted[n_full]],
                linestyle="none",
                marker=d.marker,
                markersize=size * (0.4 + 0.6 * g),
                markerfacecolor=d.colour,
                markeredgecolor=SURFACE,
                alpha=alpha * g,
                zorder=5,
            )
        if fe > 0 and d.fe3d is not None:
            m = int(math.ceil(fe * d.n - 1e-9))
            ok = np.isfinite(d.fe3d[:m])
            ax.plot(
                d.measured[:m][ok],
                d.fe3d[:m][ok],
                linestyle="none",
                marker=d.marker,
                markersize=fr.pt(_marker_px(d)),
                markerfacecolor="none",
                markeredgecolor=d.colour,
                markeredgewidth=fr.lw(2.2),
                zorder=6,
            )


def _table(fig: Figure, tl: ValidationTimeline, t: float) -> None:
    x0, right = _TABLE_X, fr.W - fr.MARGIN
    fr.text_px(fig, x0, 196, "Dataset", fr.PANEL_PX, TEXT, weight="bold", ha="left")
    fe_on = tl.fe3d_shown(t) > 0
    col_n, col_emp, col_fe = right - 330, right - 170, right
    fr.text_px(fig, col_n, 196, "cases", fr.CAPTION_PX + 2, TEXT_2, ha="right")
    fr.text_px(fig, col_emp, 196, "MAE, empirical", fr.CAPTION_PX + 2, TEXT_2, ha="right")
    fr.text_px(
        fig, col_fe, 196, "MAE, fe3d", fr.CAPTION_PX + 2, TEXT_2 if fe_on else MUTED, ha="right"
    )
    fr.hline_px(fig, 214, x0, right)
    y = 246.0
    pitch = min(70.0, 520.0 / len(tl.datasets))
    # The markers, in axes over the first column (one unit is a pixel).
    keys = fr.px_axes(fig, x0 - 12, y - 20, 24, pitch * len(tl.datasets) + 20)
    keys.set(xlim=(0, 24), ylim=(pitch * len(tl.datasets), -20))
    keys.axis("off")
    shown_n: List[float] = []
    for d in tl.datasets:
        k = tl.shown(t, d)
        started = k > 0
        done = k >= d.n
        colour = TEXT if started else MUTED
        keys.plot(
            [12],
            [y - 246.0],
            marker=d.marker,
            markersize=fr.pt(_marker_px(d)),
            color=d.colour if started else GRID,
            markeredgecolor=SURFACE,
            markeredgewidth=fr.lw(1.0),
        )
        label = d.label + (" (gated)" if d.gated else "")
        t_lab = fr.text_px(fig, x0 + 30, y, label, fr.CAPTION_PX + 4, colour, ha="left")
        fr.fit_width(fig, t_lab, col_n - 90 - (x0 + 30))
        if started:
            n_now = int(math.floor(k)) if not done else d.n
            fr.text_px(fig, col_n, y, f"{n_now}", fr.CAPTION_PX + 4, TEXT, ha="right")
            if done:
                fr.text_px(
                    fig,
                    col_emp,
                    y,
                    f"{d.mae:.1f}%",
                    fr.CAPTION_PX + 4,
                    TEXT,
                    ha="right",
                    weight="bold",
                )
            shown_n.append(n_now)
        if fe_on and d.mae_fe3d is not None:
            fr.text_px(
                fig,
                col_fe,
                y,
                f"{d.mae_fe3d:.1f}%",
                fr.CAPTION_PX + 4,
                TEXT,
                ha="right",
                weight="bold",
            )
            if d.n_fe3d < d.n:
                fr.text_px(
                    fig, col_fe - 75, y, f"{d.n_fe3d} of {d.n}", fr.CAPTION_PX, TEXT_2, ha="right"
                )
        elif fe_on:
            fr.text_px(fig, col_fe, y, "not run", fr.CAPTION_PX + 2, MUTED, ha="right")
        y += pitch
    fr.hline_px(fig, y - 24, x0, right)
    fr.text_px(
        fig,
        x0,
        y + 4,
        f"{int(sum(shown_n))} of {tl.n_coupons} cases",
        fr.CAPTION_PX + 4,
        TEXT,
        ha="left",
    )
    notes = [
        "Points: one coupon or mean each, the empirical tier (semi_analytical is identical on",
        "all of them: the Soutis bound governs). Open markers: fe3d, where it was run.",
        f"Band: ±{BAND_PCT:g}%, the validation target. NCAMP and Lovejoy & Scotti are gated",
        "and in-sample for soutis_k_s; the others are reported, not gated. TAI: tension.",
    ]
    for k, line in enumerate(notes):
        fr.text_px(fig, x0, y + 52 + 26 * k, line, fr.CAPTION_PX, TEXT_2, ha="left")


def _readout(tl: ValidationTimeline, t: float) -> Tuple[str, str]:
    name, _ = tl.schedule.at(t)
    if name == "fe3d" or (name == "hold_end" and tl.fe3d_shown(t) > 0):
        return "fe3d", "open markers, where it was run"
    for d in tl.datasets:
        if d.name == name:
            return d.label.split(",")[0], f"{d.n} cases, {d.mae:.1f}% MAE"
    if name == "hold_start":
        return "", "predicted against measured"
    return f"{tl.n_coupons} cases", f"{len(tl.datasets)} measured datasets"


def draw_frame(fig: Figure, timeline: ValidationTimeline, t: float) -> None:
    """Draw the frame at clip time ``t`` (0 to 1) into ``fig`` (cleared
    first)."""
    tl = timeline
    with fr.style_context():
        fig.clear()
        fig.set_facecolor(SURFACE)
        readout, sub = _readout(tl, t)
        fr.draw_title_band(
            fig,
            "Validation: predicted against measured residual strength",
            f"{len(tl.datasets)} measured datasets, {tl.n_coupons} cases  ·  "
            "BVID-FE against published test data",
            readout=readout,
            readout_sub=sub,
        )
        fr.draw_caveats(
            fig,
            [
                "The gated MAEs are in-sample (soutis_k_s is fitted to NCAMP and Lovejoy & Scotti)",
                "fe3d: qualitative",
                "TAI: Portanova is in-sample too",
            ],
        )
        _plot(fig, tl, t)
        _table(fig, tl, t)
        fr.draw_footer(
            fig,
            "Data: validation/datasets (cited in each file)  ·  per-coupon results: "
            "docs/validation_plots/validation_points.csv  ·  validation/README.md",
        )


# ---- Command line ------------------------------------------------------------


def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--points", type=Path, default=DEFAULT_POINTS, help="per-coupon CSV")
    ap.add_argument("--out", type=Path, default=Path("validation.mp4"))
    ap.add_argument("--format", choices=("mp4", "gif", "png", "auto"), default="mp4")
    ap.add_argument("--duration", type=float, default=14.0, help="clip length in seconds")
    ap.add_argument("--preview", action="store_true", help="three stills instead of the clip")
    args = ap.parse_args(argv)
    tl = build_timeline(args.points)
    spec = AnimationSpec(format=args.format, duration_s=args.duration)
    if args.preview:
        times = (0.0, 0.5, 1.0)
        preview_frames(tl, times, spec, out_dir=args.out.parent, stem=args.out.stem)
        for ti in times:
            print(args.out.parent / f"{args.out.stem}_t{ti:.2f}.png")
        return 0
    result = encode_timeline(tl, args.out, spec)
    print(result.path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
