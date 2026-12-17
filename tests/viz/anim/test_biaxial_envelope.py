"""The biaxial envelope trace: the rays are the ratio sweep's failure points
(pristine and per tier), their angles, the schedule and the ray it prints,
the traced curve, frames, the CLI and the encode. The 8-ply coupon at three
ratios per half keeps the build to a few seconds; the full 10 s render is
slow."""

from __future__ import annotations

import hashlib
import math
from dataclasses import replace

import numpy as np
import pytest
from matplotlib.text import Text
from PIL import Image

from bvidfe import load_cscan_json
from bvidfe.citation import frame_credit
from bvidfe.sweep.parametric_sweep import sweep_transverse_ratios
from bvidfe.viz.anim import (
    AnimationSpec,
    encode_timeline,
    list_animations,
    render_biaxial_envelope,
)
from bvidfe.viz.anim import frame as fr
from bvidfe.viz.anim.cli import main
from bvidfe.viz.anim.scenes import biaxial_envelope as be
from tests.viz.anim._anim_helpers import needs_ffmpeg, probe, small_config
from tests.viz.anim.test_scenes import SAMPLE_CSCAN

N = 3


@pytest.fixture(scope="module")
def tl():
    return be.build_timeline(small_config(), n_ratios=N)


def _texts(fig) -> list[str]:
    return [t.get_text() for t in fig.findobj(Text)]


def _render(tl, t: float) -> tuple[np.ndarray, list[str]]:
    fig = fr.new_figure()
    tl.draw(fig, t)
    return fr.render_rgba(fig), _texts(fig)


def _fake(knockdowns: tuple[float, float]) -> be.BiaxialEnvelopeTimeline:
    """A timeline of two compression rays with chosen knockdowns (no model)."""
    rays = []
    for beta in (-1.0, 1.0):
        p = (-500.0, -500.0 * beta)
        damaged = {tier: (k * p[0], k * p[1]) for tier, k in zip(be.SUPPORTED_TIERS, knockdowns)}
        kd = dict(zip(be.SUPPORTED_TIERS, knockdowns))
        rays.append(be.Ray("compression", beta, p, damaged, kd))
    for beta in (-1.0, 1.0):
        p = (600.0, 600.0 * beta)
        rays.append(be.Ray("tension", beta, p, {t: p for t in be.SUPPORTED_TIERS}, {}))
    rays.sort(key=lambda r: r.angle_deg)
    return be.BiaxialEnvelopeTimeline(small_config(), be.SUPPORTED_TIERS, tuple(rays))


# ---- Timeline --------------------------------------------------------------------------


@pytest.mark.parametrize("loading", be.HALVES)
@pytest.mark.parametrize("tier", be.SUPPORTED_TIERS)
def test_rays_are_the_sweeps_failure_points(tl, loading, tier):
    cfg = replace(small_config(), tier=tier, loading=loading)
    df = sweep_transverse_ratios(cfg, np.linspace(-1.0, 1.0, N))
    s = 1.0 if loading == "tension" else -1.0
    rays = sorted(tl.half(loading), key=lambda r: r.beta)
    assert [r.beta for r in rays] == pytest.approx([-1.0, 0.0, 1.0])
    for r, (_, row) in zip(rays, df.iterrows()):
        assert r.damaged[tier] == pytest.approx(
            (s * row["residual_MPa"], row["residual_sigma_y_MPa"])
        )
        assert r.pristine == pytest.approx((s * row["pristine_MPa"], row["pristine_sigma_y_MPa"]))
        assert r.knockdown[tier] == pytest.approx(row["knockdown"])
        # The point is on the ray sigma_y = beta * sigma_x.
        assert r.damaged[tier][1] == pytest.approx(r.beta * r.damaged[tier][0], abs=1e-6)
        assert s * r.damaged[tier][0] > 0


def test_ray_angles():
    assert be.ray_angle_deg("tension", -1.0) == pytest.approx(-45.0)
    assert be.ray_angle_deg("tension", 0.0) == pytest.approx(0.0)
    assert be.ray_angle_deg("tension", 1.0) == pytest.approx(45.0)
    assert be.ray_angle_deg("compression", -1.0) == pytest.approx(135.0)
    assert be.ray_angle_deg("compression", 0.0) == pytest.approx(180.0)
    assert be.ray_angle_deg("compression", 1.0) == pytest.approx(225.0)


def test_rays_by_angle(tl):
    angles = [r.angle_deg for r in tl.rays]
    assert angles == sorted(angles) and len(angles) == 2 * N
    assert [r.loading for r in tl.rays] == ["tension"] * N + ["compression"] * N


def test_schedule_angle_and_printed_ray(tl):
    assert tl.angle_at(0.0) == pytest.approx(-45.0)
    assert tl.angle_at(1.0) == pytest.approx(225.0)
    lo, hi = tl.schedule.bounds("gap")
    assert tl.angle_at(lo) == pytest.approx(45.0) and tl.angle_at(hi) == pytest.approx(135.0)
    # Crossing the sector without data, the frame prints the last ray left.
    mid = 0.5 * (lo + hi) - 1e-3
    assert tl.ray_at(mid).loading == "tension" and tl.ray_at(mid).beta == 1.0
    assert tl.ray_at(hi + 1e-3).loading == "compression" and tl.ray_at(hi + 1e-3).beta == -1.0
    # The angle never goes back.
    ts = np.linspace(0.0, 1.0, 201)
    assert np.all(np.diff([tl.angle_at(t) for t in ts]) >= -1e-9)


def test_traced_curve_interpolates_in_polar(tl):
    half = tl.half("compression")
    pick = lambda r: r.pristine  # noqa: E731
    assert be._traced(half, pick, 100.0).shape == (0, 2)
    a, b = half[0], half[1]
    mid = 0.5 * (a.angle_deg + b.angle_deg)
    pts = be._traced(half, pick, mid)
    assert pts.shape == (2, 2) and tuple(pts[0]) == pytest.approx(a.pristine)
    r = 0.5 * (math.hypot(*a.pristine) + math.hypot(*b.pristine))
    assert math.hypot(*pts[-1]) == pytest.approx(r)
    assert math.degrees(math.atan2(pts[-1][1], pts[-1][0])) % 360 == pytest.approx(mid)
    full = be._traced(half, pick, 300.0)
    assert full.shape == (N, 2) and tuple(full[-1]) == pytest.approx(half[-1].pristine)


def test_errors():
    with pytest.raises(ValueError, match="tiers must be some of"):
        be.build_timeline(small_config(), ("fe3d",))
    with pytest.raises(ValueError, match="tiers must be some of"):
        be.build_timeline(small_config(), ())
    with pytest.raises(ValueError, match="n_ratios must be an integer >= 3"):
        be.build_timeline(small_config(), n_ratios=2)
    with pytest.raises(ValueError, match="n_ratios must be an integer >= 3"):
        be.build_timeline(small_config(), n_ratios=True)  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="expected an AnalysisConfig"):
        be.build_timeline("config")  # type: ignore[arg-type]


def test_config_loading_tier_and_ratio_are_not_read(tl):
    other = be.build_timeline(
        small_config(loading="tension", tier="semi_analytical", transverse_stress_ratio=0.5),
        n_ratios=N,
    )
    assert [(r.pristine, r.damaged) for r in other.rays] == [
        (r.pristine, r.damaged) for r in tl.rays
    ]


# ---- Frames ----------------------------------------------------------------------------


@pytest.mark.parametrize("t", (0.0, 0.5, 1.0))
def test_frame_is_1080p_with_citation(tl, t):
    rgba, texts = _render(tl, t)
    assert rgba.shape == (1080, 1920, 4) and rgba.dtype == np.uint8
    assert (rgba[..., 3] == 255).all()
    assert rgba[..., :3].std() > 10
    assert frame_credit() in texts


def test_numbers_on_screen_are_the_rays(tl):
    fig = fr.new_figure()
    tl.draw(fig, 1.0)
    texts = _texts(fig)
    ray = tl.half("compression")[-1]  # beta = +1
    assert "σy/σx = +1.00" in texts and "Load ray σy/σx = +1.00" in texts
    for sx, sy in [ray.pristine, *ray.damaged.values()]:
        assert f"{sx:.0f}" in texts and f"{sy:.0f}" in texts
    for kd in ray.knockdown.values():
        assert f"{kd:.3f}" in texts
    assert "the two tiers agree on this ray" in texts
    caveats = fr.find_text(fig, fr.CAVEAT_GID)
    assert any("experimental, not validated" in c for c in caveats)
    assert any(c.startswith("Tension half: TAI") for c in caveats)
    # At the start, the first tension ray.
    _, texts = _render(tl, 0.0)
    assert "Load ray σy/σx = -1.00" in texts and "tension, σx > 0" in texts


def test_gap_frame_says_the_ray_has_no_data(tl):
    lo, hi = tl.schedule.bounds("gap")
    _, texts = _render(tl, 0.5 * (lo + hi))
    assert any("crossing the sector without data" in s for s in texts)


@pytest.mark.parametrize(
    "kd, note",
    [
        ((0.40, 0.30), "semi_analytical is lower here: the delamination grows before"),
        ((0.30, 0.40), "empirical is lower here"),
    ],
)
def test_note_when_the_tiers_differ(kd, note):
    _, texts = _render(_fake(kd), 1.0)
    assert any(s.startswith(note) for s in texts), texts


def test_cscan_config():
    t = be.build_timeline(
        small_config(impact=None, damage=load_cscan_json(SAMPLE_CSCAN)), ("empirical",), n_ratios=N
    )
    assert t.tiers == ("empirical",) and len(t.rays) == 2 * N
    _, texts = _render(t, 0.5)
    assert any("damage as supplied" in s for s in texts)


def test_frames_are_deterministic(tl):
    a, _ = _render(tl, 0.63)
    b, _ = _render(tl, 0.63)
    assert hashlib.sha256(a.tobytes()).hexdigest() == hashlib.sha256(b.tobytes()).hexdigest()


# ---- Encode and CLI --------------------------------------------------------------------


def test_mp4_smoke_encode(tl, tmp_path):
    needs_ffmpeg()
    result = encode_timeline(tl, tmp_path / "b.mp4", AnimationSpec(duration_s=1.0, fps=4))
    info = probe(result.path)
    assert info["codec"] == "h264" and (info["width"], info["height"]) == (1920, 1080)
    assert info["frames"] == 4 and info["pix_fmt"] == "yuv420p"


def test_render_biaxial_envelope_gif(tmp_path):
    progress = []
    t = render_biaxial_envelope(
        small_config(),
        tmp_path / "b.gif",
        AnimationSpec(format="gif", duration_s=1, fps=2, width=320),
        tiers=("empirical",),
        n_ratios=3,
        progress=lambda i, n: progress.append(i),
    )
    assert progress == [1, 2] and isinstance(t, be.BiaxialEnvelopeTimeline)
    with Image.open(tmp_path / "b.gif") as im:
        assert im.size == (320, 180)
    assert "biaxial-envelope" in list_animations()


CLI_ARGS = [
    "biaxial-envelope",
    "--material",
    "IM7/8552",
    "--layup",
    "0,45,-45,90,90,-45,45,0",
    "--thickness",
    "0.152",
    "--panel",
    "150x100",
    "--energy",
    "20",
]


def test_cli_preview(tmp_path, capsys):
    out = ["--preview", "--out", str(tmp_path / "b.mp4")]
    rc = main([*CLI_ARGS, "--tiers", "empirical", "--n-ratios", "3", *out])
    assert rc == 0
    printed = capsys.readouterr().out.split()
    assert printed == [str(tmp_path / f"b_t{t}.png") for t in ("0.00", "0.50", "1.00")]
    for p in printed:
        with Image.open(p) as im:
            assert im.size == (1920, 1080)


def test_cli_errors(tmp_path, capsys):
    out = ["--preview", "--out", str(tmp_path / "e.mp4")]
    with pytest.raises(SystemExit) as exc:
        main([*CLI_ARGS, "--tiers", "empirical,fe3d", *out])
    assert exc.value.code == 2
    assert "fe3d would solve four finite-element models" in capsys.readouterr().err
    assert main([*CLI_ARGS, "--n-ratios", "2", *out]) == 1
    assert "n_ratios must be an integer >= 3" in capsys.readouterr().err


# ---- Full render (slow) ----------------------------------------------------------------


@pytest.mark.slow
def test_full_10s_1080p_render(tl, tmp_path):
    needs_ffmpeg()
    path = tmp_path / "envelope.mp4"
    result = encode_timeline(tl, path)
    info = probe(result.path)
    assert info["codec"] == "h264" and (info["width"], info["height"]) == (1920, 1080)
    assert info["frames"] == 300 and info["fps"] == 30
