"""The two scenes: timeline invariants (model outputs only, at the keyframes)
and frames (exact 1080p RGBA, not blank, with the citation footer)."""

from __future__ import annotations

import hashlib
from dataclasses import replace
from pathlib import Path

import matplotlib as mpl
import numpy as np
import pytest
from matplotlib.text import Text

from bvidfe import BvidAnalysis, ImpactEvent, PanelGeometry, load_cscan_json
from bvidfe.citation import frame_credit, short_credit
from bvidfe.damage.state import DamageState, DelaminationEllipse
from bvidfe.impact.mapping import NoInterfaceWarning
from bvidfe.viz.anim import frame as fr
from bvidfe.viz.anim.scenes import damage_stack, energy_sweep
from bvidfe.viz.anim.scenes._common import damage_region, onset_energy_J
from bvidfe.viz.anim.spec import AnimationSpec
from tests.viz.anim._anim_helpers import LAYUP_8, small_config

TIMES = (0.0, 0.5, 1.0)
SAMPLE_CSCAN = Path(__file__).resolve().parents[3] / "examples" / "sample_cscan.json"


def _texts(fig) -> list[str]:
    return [t.get_text() for t in fig.findobj(Text)]


def _render(tl, t: float, spec: AnimationSpec | None = None) -> tuple[np.ndarray, list[str]]:
    fig = fr.new_figure(spec)
    tl.draw(fig, t)
    return fr.render_rgba(fig), [*_texts(fig), *fr.find_text(fig, fr.CITATION_GID)]


# ---- A1: energy sweep timeline ------------------------------------------------------


def test_sweep_keyframes_are_bvid_analysis_outputs(sweep_timeline):
    tl = sweep_timeline
    cfg = tl.config
    for k in (0, len(tl.keyframes) // 2, len(tl.keyframes) - 1):
        kf = tl.keyframes[k]
        r = BvidAnalysis(replace(cfg, impact=replace(cfg.impact, energy_J=kf.energy_J))).run()
        assert kf.dpa_mm2 == r.dpa_mm2
        assert kf.dent_mm == r.damage.dent_depth_mm
        assert kf.dent_basis == r.dent_basis
        assert kf.knockdown == r.knockdown
        assert kf.residual_MPa == r.residual_strength_MPa
        assert kf.pristine_MPa == r.pristine_strength_MPa
        assert list(kf.delaminations) == r.damage.delaminations


def test_sweep_physics_invariants(sweep_timeline):
    tl = sweep_timeline
    e = tl.energies
    dpa, dent, kd = tl.series("dpa_mm2"), tl.series("dent_mm"), tl.series("knockdown")
    assert np.all(np.diff(e) > 0)
    assert np.all(np.diff(dpa) >= 0) and np.all(np.diff(dent) >= 0)
    assert np.all(np.diff(kd) <= 1e-12)
    below = e <= tl.onset_J
    assert below.any() and (~below).any()
    assert np.all(dpa[below] == 0) and np.all(dent[below] == 0)
    assert np.all(kd[below] == 1.0)
    assert all(not tl.keyframes[i].delaminations for i in np.flatnonzero(below))
    # The default grid starts at 0.8 x onset, ends at the config's energy and
    # holds the onset energy itself.
    assert e[0] == pytest.approx(0.8 * tl.onset_J)
    assert e[-1] == pytest.approx(20.0)
    assert np.any(e == tl.onset_J)
    assert tl.onset_J == onset_energy_J(tl.config)


def test_sweep_energy_at_follows_the_schedule(sweep_timeline):
    tl = sweep_timeline
    e = tl.energies
    assert tl.energy_at(0.0) == e[0] and tl.energy_at(1.0) == e[-1]
    ts = np.linspace(0, 1, 50)
    assert np.all(np.diff([tl.energy_at(t) for t in ts]) >= 0)


def test_sweep_explicit_energies_get_the_onset():
    cfg = small_config()
    onset = onset_energy_J(cfg)
    tl = energy_sweep.build_timeline(cfg, energies=[10.0, 0.0, 5.0, 5.0])
    assert list(tl.energies) == sorted([0.0, onset, 1.001 * onset, 5.0, 10.0])


@pytest.mark.parametrize(
    "kw",
    [
        {"energies": [1.0]},
        {"energies": [1.0, np.nan]},
        {"energies": [-1.0, 2.0]},
        {"energies": [2.0, 2.0]},
        {"n_energies": 1},
        {"n_energies": 2.5},
        {"energy_min": 10.0, "energy_max": 5.0},
    ],
)
def test_sweep_rejects_bad_energies(kw):
    with pytest.raises(ValueError):
        energy_sweep.build_timeline(small_config(), **kw)


def test_sweep_refuses_fe3d_and_inspection_configs():
    with pytest.raises(ValueError, match="too slow"):
        energy_sweep.build_timeline(small_config(tier="fe3d"))
    damage = DamageState([DelaminationEllipse(0, (75.0, 50.0), 10.0, 5.0, 0.0)])
    with pytest.raises(ValueError, match="impact-driven"):
        energy_sweep.build_timeline(small_config(impact=None, damage=damage))
    with pytest.raises(ValueError, match="AnalysisConfig"):
        energy_sweep.build_timeline("IM7/8552")  # type: ignore[arg-type]


def test_sweep_default_energy_max_above_onset():
    # An energy at or below the onset would sweep nothing: 4 x onset instead.
    cfg = small_config(impact=ImpactEvent(energy_J=0.5))
    grid = energy_sweep.energy_grid(cfg, n_energies=5)
    assert grid[-1] == pytest.approx(4.0 * onset_energy_J(cfg))


def test_semi_analytical_sweep():
    tl = energy_sweep.build_timeline(small_config(tier="semi_analytical"), n_energies=3)
    # The three energies, the onset and the other side of its step.
    assert tl.tier == "semi_analytical" and len(tl.keyframes) == 5


def test_sweep_steps_at_the_onset():
    """Issue #232: the damage area steps at the onset, and the sweep holds
    both sides of the step, so no frame shows an area in between. Where the
    area grows from zero there is nothing to add."""
    cfg = small_config()
    onset = onset_energy_J(cfg)
    tl = energy_sweep.build_timeline(cfg, energies=[0.2, 10.0])
    np.testing.assert_allclose(tl.energies, [0.2, onset, 1.001 * onset, 10.0])
    dpa = tl.series("dpa_mm2")
    assert dpa[1] == 0.0
    assert dpa[2] == pytest.approx(1e3 * 0.0765 / 0.79 * onset, rel=0.02)
    toughened = small_config(material="T800S/3900-2B")
    assert len(energy_sweep.energy_grid(toughened, 0.2, 20.0, 5)) == 6


def test_ellipses_fade_in_between_keyframes():
    e = DelaminationEllipse(2, (75.0, 50.0), 20.0, 10.0, 30.0)
    half = energy_sweep.interpolate_ellipses([], [e], 0.5)
    assert len(half) == 1
    d = half[0]
    assert (d.major_mm, d.minor_mm, d.orientation_deg) == (10.0, 5.0, 30.0)
    assert 0 < d.fade < 1
    assert energy_sweep.interpolate_ellipses([], [e], 0.0) == []
    full = energy_sweep.interpolate_ellipses([e], [e], 0.3)[0]
    assert (full.major_mm, full.fade) == (20.0, 1.0)


def test_zoom_only_for_small_damage():
    panel = PanelGeometry(150.0, 100.0)
    small = [DelaminationEllipse(0, (75.0, 50.0), 5.0, 2.0, 0.0)]
    big = [DelaminationEllipse(0, (75.0, 50.0), 40.0, 20.0, 0.0)]
    box, zoomed = damage_region(panel, small, (75.0, 50.0), 1.5)
    assert zoomed and box[0] < 70 < 80 < box[2]
    assert damage_region(panel, big, (75.0, 50.0), 1.5) == ((0.0, 0.0, 150.0, 100.0), False)
    assert damage_region(panel, [], None, 1.5)[1] is False


# ---- A2: damage stack timeline ---------------------------------------------------------


def test_stack_from_config_runs_the_impact_mapping(stack_timeline):
    tl = stack_timeline
    r = BvidAnalysis(tl.config).run()
    assert tl.damage.delaminations == r.damage.delaminations
    assert tl.damage.dent_depth_mm == r.damage.dent_depth_mm
    assert tl.n_plies == 8 and tl.layup_deg == tuple(float(a) for a in LAYUP_8)
    assert tl.onset_J == pytest.approx(onset_energy_J(tl.config))
    assert tl.impact_point_mm == (75.0, 50.0)


def test_stack_from_a_cscan():
    damage = load_cscan_json(SAMPLE_CSCAN)
    tl = damage_stack.build_timeline(damage, layup_deg=LAYUP_8, ply_thickness_mm=0.152)
    assert tl.n_plies == 8 and tl.config is None and tl.source == "supplied damage state"
    assert tl.panel.Lx_mm == 150.0 and tl.panel.Ly_mm == 100.0
    bare = damage_stack.build_timeline(damage, intro=False)
    assert bare.layup_deg is None and bare.n_plies == 8 and not bare.intro
    with pytest.raises(ValueError, match="past the last interface"):
        damage_stack.build_timeline(damage, layup_deg=[0, 90, 0])
    with pytest.raises(ValueError, match="come from the config"):
        damage_stack.build_timeline(small_config(), layup_deg=LAYUP_8)
    with pytest.raises(ValueError):
        damage_stack.build_timeline("damage")  # type: ignore[arg-type]


def test_fibre_segments_stay_in_the_box():
    box = (10.0, 20.0, 40.0, 30.0)
    for angle in (0.0, 45.0, -45.0, 90.0, 30.0):
        segs = damage_stack.fibre_segments(angle, box, 3.0)
        assert segs
        pts = np.array([p for s in segs for p in s])
        assert pts[:, 0].min() >= 10 - 1e-9 and pts[:, 0].max() <= 40 + 1e-9
        assert pts[:, 1].min() >= 20 - 1e-9 and pts[:, 1].max() <= 30 + 1e-9


def test_far_corner_carries_the_swatch():
    # Camera on -y (azimuth -90 deg): the far corners are the two at y = ly.
    w = damage_stack.corner_weights(150.0, 100.0, -90.0)
    assert w[2] == pytest.approx(1.0) and w[3] == pytest.approx(1.0)
    assert w[0] == 0.0 and w[1] == 0.0


# ---- Frames ----------------------------------------------------------------------------


@pytest.mark.parametrize("scene", ["sweep", "stack"])
@pytest.mark.parametrize("t", TIMES)
def test_frame_is_1080p_rgba_with_citation(scene, t, request):
    tl = request.getfixturevalue(f"{scene}_timeline")
    rgba, texts = _render(tl, t)
    assert rgba.shape == (1080, 1920, 4) and rgba.dtype == np.uint8
    assert (rgba[..., 3] == 255).all()
    assert rgba[..., :3].std() > 10  # not blank
    assert frame_credit() in texts
    credit = frame_credit()
    assert "please cite" in credit and "Elhajjar" in credit and "github.com" in credit


def test_sweep_says_when_the_dent_is_a_lower_bound(sweep_timeline):
    """Issue #237: past IM7/8552's dent knee (4.9 J on these 1.2 mm) the
    depth is a floor, so a dent under 0.30 mm is not shown as below the
    detectability threshold."""
    tl = sweep_timeline
    thr = tl.dent_threshold_mm
    floors = [k for k in tl.keyframes if k.dent_basis == "lower_bound" and k.dent_mm < thr]
    below = [k for k in tl.keyframes if k.dent_basis == "matrix"]
    assert floors and below
    span = float(tl.energies[-1] - tl.energies[0])

    def texts_at(kf):
        t0, t1 = tl.schedule.bounds("sweep")
        # ease_in_out is monotonic: bisect the clip time for this energy.
        lo, hi = t0, t1
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if tl.energy_at(mid) < kf.energy_J else (lo, mid)
        assert abs(tl.energy_at(hi) - kf.energy_J) < 1e-6 * span
        return _render(tl, hi)[1]

    kf = floors[0]
    texts = texts_at(kf)
    assert "a lower bound: the dent may be visible" in texts
    assert f"\u2265 {kf.dent_mm:.2f} mm" in texts
    assert not any("below the" in s and "detectability threshold" in s for s in texts)
    kf = below[-1]
    texts = texts_at(kf)
    assert f"below the {thr:.2f} mm detectability threshold" in texts
    assert f"{kf.dent_mm:.2f} mm" in texts and "a lower bound: the dent may be visible" not in texts


def test_stack_key_marks_a_lower_bound_dent(stack_timeline):
    tl = stack_timeline  # 20 J on 1.2 mm IM7/8552: severity 14.9
    assert tl.dent_basis == "lower_bound"
    _, texts = _render(tl, 1.0)
    assert "dent depth (a lower bound)" in texts
    assert f"≥ {tl.damage.dent_depth_mm:.2f} mm" in texts
    below = damage_stack.build_timeline(small_config(impact=ImpactEvent(energy_J=3.0)))
    assert below.dent_basis == "matrix"
    _, texts = _render(below, 1.0)
    assert "dent depth" in texts and f"{below.damage.dent_depth_mm:.2f} mm" in texts
    cscan = damage_stack.build_timeline(tl.damage)
    assert cscan.dent_basis is None
    assert "dent depth" in _render(cscan, 1.0)[1]


def test_sweep_frame_labels(sweep_timeline):
    _, texts = _render(sweep_timeline, 0.0)
    assert any(s.startswith("below damage onset (") for s in texts)
    assert "empirical tier" in " ".join(texts)
    _, texts = _render(sweep_timeline, 1.0)
    assert not any(s.startswith("below damage onset") for s in texts)


def test_biaxial_frames_say_experimental():
    cfg = small_config(transverse_stress_ratio=0.5)
    tl = energy_sweep.build_timeline(cfg, n_energies=3)
    fig = fr.new_figure()
    tl.draw(fig, 0.5)
    caveats = fr.find_text(fig, fr.CAVEAT_GID)
    assert any("experimental, not validated" in c for c in caveats)
    stack = damage_stack.build_timeline(cfg)
    stack.draw(fig, 0.5)
    assert any("experimental, not validated" in c for c in fr.find_text(fig, fr.CAVEAT_GID))


def test_below_onset_stack_says_so():
    tl = damage_stack.build_timeline(small_config(impact=ImpactEvent(energy_J=0.2)))
    assert not tl.damage.delaminations
    _, texts = _render(tl, 0.8)
    assert any("below damage onset" in s for s in texts)


def _one_ply(**kw):
    """A one-ply panel: damaged above its onset, with no interface to
    delaminate."""
    return small_config(layup_deg=[0], ply_thickness_mm=1.0, **kw)


def test_no_delamination_above_the_onset_is_not_called_below_it():
    with pytest.warns(NoInterfaceWarning):
        tl = damage_stack.build_timeline(_one_ply())
    assert not tl.damage.delaminations and tl.damage.dent_depth_mm > 0
    assert tl.impact.energy_J > tl.onset_J
    _, texts = _render(tl, 0.8)
    assert "no delamination at 20.0 J" in texts
    assert not any("below damage onset" in s for s in texts)


CSCAN = DamageState(
    [
        DelaminationEllipse(2, (75.0, 50.0), 15.0, 8.0, 45.0),
        DelaminationEllipse(4, (75.0, 50.0), 20.0, 10.0, 0.0),
    ],
    dent_depth_mm=0.4,
    fiber_break_radius_mm=6.0,
)
DENT_NOTE = "the dent is drawn on the impact face"
NO_DENT_NOTE = "the dent is not drawn, its position is not given"


def test_cscan_config_draws_the_dent_and_the_core():
    """A C-scan in a config gives the picture of the bare damage state."""
    from_config = damage_stack.build_timeline(small_config(impact=None, damage=CSCAN))
    bare = damage_stack.build_timeline(CSCAN, layup_deg=LAYUP_8, ply_thickness_mm=0.152)
    assert from_config.impact_point_mm == bare.impact_point_mm == (75.0, 50.0)
    a, texts = _render(from_config, 0.9)
    b, _ = _render(bare, 0.9)
    stack = (slice(150, 960), slice(0, 1200))  # the 3D view, without the titles
    np.testing.assert_array_equal(a[stack], b[stack])
    without = replace(CSCAN, dent_depth_mm=0.0, fiber_break_radius_mm=0.0)
    c, _ = _render(damage_stack.build_timeline(small_config(impact=None, damage=without)), 0.9)
    assert (a[stack] != c[stack]).any(axis=-1).sum() > 1000
    assert any(DENT_NOTE in s for s in texts)


@pytest.mark.parametrize(
    "centres, core_at",
    [([(40.0, 50.0), (110.0, 50.0)], [(40.0, 50.0), (110.0, 50.0)]), ([], [(75.0, 50.0)])],
)
def test_a_dent_without_a_position_is_not_claimed(centres, core_at):
    """Delaminations apart, or none: the core goes where fe3d puts it, and
    the frame does not say it draws a dent."""
    ellipses = [DelaminationEllipse(k, c, 12.0, 6.0, 0.0) for k, c in enumerate(centres)]
    cfg = small_config(impact=None, damage=replace(CSCAN, delaminations=ellipses))
    tl = damage_stack.build_timeline(cfg)
    assert tl.impact_point_mm is None and damage_stack.core_centres(tl) == core_at
    _, texts = _render(tl, 0.9)
    assert any(NO_DENT_NOTE in s for s in texts) and not any(DENT_NOTE in s for s in texts)


@pytest.mark.parametrize("scene", ["sweep", "stack"])
def test_frames_are_deterministic(scene, request):
    tl = request.getfixturevalue(f"{scene}_timeline")
    a, _ = _render(tl, 0.37)
    b, _ = _render(tl, 0.37)
    assert hashlib.sha256(a.tobytes()).hexdigest() == hashlib.sha256(b.tobytes()).hexdigest()


def test_frame_at_another_16_9_size(sweep_timeline):
    rgba, texts = _render(sweep_timeline, 0.5, AnimationSpec(width=640))
    assert rgba.shape == (360, 640, 4)
    # A preview-size frame carries the short credit, in type it can show.
    assert short_credit() in texts and frame_credit() not in texts
    _, texts = _render(sweep_timeline, 0.5, AnimationSpec(width=1280))
    assert frame_credit() in texts


def test_preview_frames_writes_pngs(tmp_path, stack_timeline):
    from PIL import Image

    from bvidfe.viz.anim import preview_frames

    frames = preview_frames(stack_timeline, (0.0, 1.0), out_dir=tmp_path, stem="s")
    assert [f.shape for f in frames] == [(1080, 1920, 4)] * 2
    for name in ("s_t0.00.png", "s_t1.00.png"):
        with Image.open(tmp_path / name) as im:
            assert im.size == (1920, 1080)


def _drawn_caveats(notes):
    """The caveat labels of ``notes`` as the scenes draw them: in the frame
    style (DejaVu Sans, the same on every platform), with their boxes in
    design pixels from the top left."""
    with fr.style_context():
        fig = fr.new_figure()
        fr.draw_caveats(fig, notes)
        drawn = [t for t in fig.texts if t.get_gid() == fr.CAVEAT_GID]
        fig.canvas.draw()
        scale = 100.0 / fig.dpi
        boxes = [t.get_window_extent() for t in drawn]
        boxes = [
            (b.x0 * scale, fr.H - b.y1 * scale, b.x1 * scale, fr.H - b.y0 * scale) for b in boxes
        ]
        sizes = [t.get_fontsize() for t in drawn]
        return [t.get_text() for t in drawn], boxes, sizes


def _assert_inside_caveat_band(boxes):
    for left, top, right, bottom in boxes:
        assert left >= fr.MARGIN - 1 and right <= fr.W - fr.MARGIN + 1
        assert top >= fr.TITLE_BAND_BOTTOM and bottom <= fr.CONTENT_TOP + 1


def test_one_caveat_keeps_the_full_type():
    texts, boxes, sizes = _drawn_caveats(["TAI: fitted to tests on one material"])
    assert texts == ["TAI: fitted to tests on one material"]
    assert sizes == [pytest.approx(fr.pt(18))]
    _assert_inside_caveat_band(boxes)


def test_the_longest_scene_caveats_fit_one_row():
    """The fe3d load ramp of a biaxial tension case carries the most text:
    it stays on one row, at 13 px or more."""
    notes = [
        "Biaxial load σy/σx = -0.5: experimental, not validated",
        "TAI: fitted to tests on one material",
        "fe3d: qualitative; linear elastic to first-ply failure, no progressive damage",
    ]
    texts, boxes, sizes = _drawn_caveats(notes)
    assert texts == notes
    assert len({round(s, 6) for s in sizes}) == 1
    assert fr.pt(13) <= sizes[0] <= fr.pt(18)
    assert len({round(top) for _, top, _, _ in boxes}) == 1
    _assert_inside_caveat_band(boxes)


@pytest.mark.parametrize("hinting", ["default", "no_hinting", "force_autohint"])
def test_shrunk_caveats_stay_on_one_row(hinting):
    """Hinted text does not scale exactly with its size: one shrink left
    rows up to 1% too wide, and they wrapped above the smallest type."""
    n_shrunk = 0
    for k in range(17, 30):
        notes = [
            "Biaxial load σy/σx = -0.5: experimental, not validated",
            "TAI: over-predicted" + " against test data and more"[:k],
            "fe3d: qualitative; linear elastic to first-ply failure, no progressive damage",
        ]
        with mpl.rc_context({"text.hinting": hinting}):
            texts, boxes, sizes = _drawn_caveats(notes)
        assert texts == notes
        if fr.pt(13) < sizes[0] < fr.pt(18):
            n_shrunk += 1
            assert len({round(top) for _, top, _, _ in boxes}) == 1, k
        _assert_inside_caveat_band(boxes)
    assert n_shrunk >= 5


@pytest.mark.parametrize("hinting", ["default", "no_hinting", "force_autohint"])
def test_fit_width_shrinks_before_it_shortens(hinting):
    """A text that fits above the smallest type is never cut with an ellipsis."""
    s = "8-ply [0/45/-45/90]s IM7/8552, 150 x 100 mm, 5.5 kg hemispherical impactor"
    with mpl.rc_context({"text.hinting": hinting}), fr.style_context():
        fig = fr.new_figure()
        t = fr.text_px(fig, 0, 100, s, 18, fr.TEXT)
        full = fr.text_width_px(fig, t)
        for share in np.linspace(0.75, 0.995, 50):
            t.set_fontsize(fr.pt(18))
            t.set_text(s)
            fr.fit_width(fig, t, share * full)
            assert t.get_text() == s and fr.text_width_px(fig, t) <= share * full


def test_caveats_too_long_for_one_row_wrap_to_two():
    """Caveats that do not fit one row at 13 px wrap onto a second row:
    every one is drawn in full, inside the margins, clear of the title
    band and of the content."""
    notes = [f"caveat number {k}: experimental, not validated, qualitative only" for k in range(4)]
    texts, boxes, sizes = _drawn_caveats(notes)
    assert texts == notes
    assert {round(s, 6) for s in sizes} == {round(fr.pt(13), 6)}
    assert len({round(top) for _, top, _, _ in boxes}) == 2
    _assert_inside_caveat_band(boxes)


def test_a_caveat_wider_than_the_frame_is_shrunk_to_fit():
    texts, boxes, sizes = _drawn_caveats(["an overlong caveat " * 20])
    assert len(texts) == 1
    assert sizes[0] < fr.pt(13)
    _assert_inside_caveat_band(boxes)


def test_no_caveats_draws_nothing():
    assert _drawn_caveats([]) == ([], [], [])


def test_layup_label():
    assert fr.layup_label([0, 45, -45, 90] * 4) == "[0/45/-45/90]4"
    assert fr.layup_label(LAYUP_8) == "[0/45/-45/90]s"
    assert fr.layup_label([0, 45, -45, 90] * 2 + [90, -45, 45, 0] * 2) == "[0/45/-45/90]2s"
    assert fr.layup_label([0, 90, 45]) == "[0/90/45]"
    long = list(range(0, 15 * 7, 7))
    assert fr.layup_label(long).endswith("(15 plies)")
