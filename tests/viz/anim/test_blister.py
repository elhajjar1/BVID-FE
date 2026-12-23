"""A4, the delamination blister: timeline invariants (flat up to buckling,
``G_c`` reached at the growth stress, every frame a solved state), frames,
the CLI and the encode. The 8-ply coupon keeps the film solves near a
second; the full 10 s render of the 16-ply panel is slow."""

from __future__ import annotations

import hashlib
from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pytest
from matplotlib.text import Text
from PIL import Image

from bvidfe import BvidAnalysis, ImpactEvent, PanelGeometry, load_cscan_json
from bvidfe.citation import frame_credit
from bvidfe.damage.state import DamageState, DelaminationEllipse
from bvidfe.viz.anim import (
    AnimationSpec,
    encode_timeline,
    estimate_render_seconds,
    list_animations,
    render_blister,
)
from bvidfe.viz.anim import frame as fr
from bvidfe.viz.anim.cli import main
from bvidfe.viz.anim.scenes import blister
from tests.viz.anim._anim_helpers import needs_ffmpeg, probe, small_config
from tests.viz.anim.test_scenes import SAMPLE_CSCAN

TIMES = (0.0, 0.5, 1.0)
N = 24  # buckled keyframes in the fast timelines


def _cfg(**kw):
    # At 5 J the film grows as one lobe, clear of the substrate.
    return small_config(**{"impact": ImpactEvent(energy_J=5.0), **kw})


@pytest.fixture(scope="module")
def tl():
    return blister.build_timeline(_cfg(), n_buckled=N)


def _texts(fig) -> list[str]:
    return [t.get_text() for t in fig.findobj(Text)]


def _render(tl, t: float) -> tuple[np.ndarray, list[str]]:
    fig = fr.new_figure()
    tl.draw(fig, t)
    return fr.render_rgba(fig), _texts(fig)


# ---- Timeline --------------------------------------------------------------------------


def test_keyframes_run_from_zero_to_growth(tl):
    f = tl.film
    s = tl.stresses
    assert len(tl.keyframes) == blister.N_FLAT + N
    assert s[0] == 0.0 and np.all(np.diff(s) > 0)
    assert s[-1] == f.sigma_g_MPa == f.sigma_max_MPa
    # Flat to buckling, then rising to G_c at growth.
    flat = s <= f.sigma_cr_MPa
    assert flat.sum() == blister.N_FLAT + 1
    assert np.all(tl.series("w_max_mm")[flat] == 0.0) and np.all(tl.series("G_a")[flat] == 0.0)
    G = tl.series("G")
    assert np.all(G >= np.maximum(tl.series("G_a"), tl.series("G_b")))
    assert np.all(np.diff(G[~flat]) > 0) and np.all(np.diff(tl.series("w_max_mm")[~flat]) > 0)
    assert G[-1] == pytest.approx(f.G_c, rel=1e-6)


def test_keyframes_are_the_film_s_states(tl):
    """Each keyframe's numbers and fields are the film's state at its
    stress, with one sign for every frame: the last state's largest lobe
    drawn up."""
    f = tl.film
    xi, eta = blister._grid()
    end = f.deflection(f.state(tl.end_stress_MPa), xi, eta)
    sign = 1.0 if end.flat[int(np.argmax(np.abs(end)))] > 0 else -1.0
    for k in (tl.keyframes[-5], tl.keyframes[blister.N_FLAT + 2]):
        st = f.state(k.sigma_MPa)
        assert (k.G_a, k.G_b, k.G) == (st.G_a, st.G_b, st.G)
        w = f.deflection(st, xi, eta)
        np.testing.assert_array_equal(k.surface, sign * w)
        assert k.w_max_mm == float(np.max(sign * w)) > 0
        assert k.surface.flags.writeable is False
    np.testing.assert_array_equal(tl.keyframes[-1].surface, sign * end)


@pytest.mark.parametrize("s_cr, s_end", [(104.986, 240.28), (105.787, 433.353)])
def test_last_keyframe_is_exactly_at_the_end_stress(s_cr, s_end):
    """s_cr + (s_end - s_cr) rounds below s_end for the first pair (the clip
    then said that the branch ends before growth) and above it for the second."""
    assert s_cr + (s_end - s_cr) != s_end
    keys = blister.stress_keys(SimpleNamespace(sigma_cr_MPa=s_cr, sigma_max_MPa=s_end), N)
    assert keys[-1] == s_end and np.all(np.diff(keys) > 0)


def test_first_growth_is_on_the_front_before_the_whole_front_grows(tl):
    f = tl.film
    g = f.first_growth
    assert f.sigma_cr_MPa < f.sigma_first_MPa == g.stress_MPa < f.sigma_g_MPa
    assert g.interface_index == f.interface_index
    before = [kf for kf in tl.keyframes if not blister.started(tl, kf)]
    assert before and all(kf.sigma_MPa < f.sigma_first_MPa for kf in before)
    # Two opposite points of the drawn front, at the angle the model gives
    # (measured the other way round for a film seen from behind).
    x, y = blister.first_growth_points(tl)
    assert (x[1], y[1]) == pytest.approx((-x[0], -y[0]))
    fx, fy = blister._front(tl, 721)
    assert np.hypot(fx - x[0], fy - y[0]).min() < 0.01 * f.a_mm
    angle = np.degrees(np.arctan2(y[0], x[0])) * (-1 if f.side == "back" else 1)
    assert np.tan(np.radians(angle)) == pytest.approx(np.tan(np.radians(g.front_angle_deg)))


def test_schedule_maps_frames_onto_keyframes(tl):
    f = tl.film
    assert tl.stress_at(0.0) == 0.0
    assert tl.stress_at(tl.schedule.bounds("load")[1]) == pytest.approx(f.sigma_cr_MPa)
    assert tl.stress_at(1.0) == tl.end_stress_MPa
    # The buckled keyframes are spaced as the eased frames: every frame of
    # a 300-frame clip is within half a keyframe step of one.
    t = np.linspace(0, 1, 300)
    want = np.array([tl.stress_at(v) for v in t])
    got = np.array([tl.keyframe_at(v).sigma_MPa for v in t])
    step = np.diff(tl.stresses).max()
    assert np.all(np.abs(got - want) <= 0.5 * step + 1e-9)


def test_scales_and_dips(tl):
    assert blister.height_scale(tl) >= 1 and blister.section_scale(tl) > 0
    for v in (blister.height_scale(tl), blister.section_scale(tl)):
        mantissa = v / 10 ** np.floor(np.log10(v))
        assert mantissa == pytest.approx(round(mantissa))  # one significant digit
    assert not blister.dips_below(tl)
    assert blister._nice_floor(8.99) == 8 and blister._nice_floor(30.0) == 30
    assert blister._nice_floor(0.47) == pytest.approx(0.4)


def test_front_hides_behind_a_tall_blister(tl):
    """Flat, the whole front is seen; buckled, the blister hides the part
    of it behind the film's peak from the camera."""
    _, _, seen = blister.front_visibility(tl, tl.keyframes[0], blister.AZIM_START)
    assert seen.all()
    _, _, seen = blister.front_visibility(tl, tl.keyframes[-1], blister.AZIM_START)
    assert 0 < seen.sum() < seen.size


def test_render_estimate_and_listing(tl):
    est = estimate_render_seconds(tl, AnimationSpec())
    assert est == pytest.approx(300 * (tl.frame_seconds_estimate() + 0.04))
    assert "blister" in list_animations()


def test_tier_is_not_read(tl):
    other = blister.build_timeline(replace(tl.config, tier="fe3d"), n_buckled=N)
    assert other.film.sigma_g_MPa == tl.film.sigma_g_MPa
    assert other.tier == "semi_analytical"


def _ellipse_config(interface, major, minor, angle):
    """The 8-ply coupon with one measured ellipse at its centre."""
    d = DelaminationEllipse(interface, (75.0, 50.0), major, minor, angle)
    return small_config(impact=None, damage=DamageState([d], 0.1, 0.0))


@pytest.fixture(scope="module")
def back_film():
    """A back-face film at 30 deg (the C-scan of issue 223, whose solution
    went from -w to +w along the load before the solver of #222)."""
    return blister.build_timeline(_ellipse_config(6, 20.0, 8.0, 30.0), n_buckled=60)


def _overlaps(keyframes) -> np.ndarray:
    """The normalised overlap of each buckled surface with the next."""
    area = np.sqrt(np.hypot(*blister._grid()))
    w = [area * k.surface for k in keyframes if k.G > 0]
    w = [v.ravel() / np.linalg.norm(v) for v in w]
    return np.array([a @ b for a, b in zip(w, w[1:])])


def test_a_buckled_film_is_never_drawn_flat_or_flipped(back_film):
    f = back_film.film
    xi, eta = blister._grid()
    raw = [f.deflection(f.state(s), xi, eta) for s in back_film.stresses]
    buckled = [k.G > 0 for k in back_film.keyframes]
    # The film never flips, and its height is its peak deflection.
    assert _overlaps(back_film.keyframes).min() > 0.5
    for k, w, b in zip(back_film.keyframes, raw, buckled):
        assert k.w_max_mm == pytest.approx(np.abs(w).max())
        assert (k.w_max_mm > 0) == b
        np.testing.assert_array_equal(np.abs(k.surface), np.abs(w))
    # The section has the surface's sign: up where the film is up.
    assert all(k.section.max() > 0 for k in back_film.keyframes if k.G > 0)
    # A flat film's height prints as 0.000, not -0.000.
    assert "0.000 mm" in _render(back_film, 0.0)[1]


def test_drawing_signs_follow_the_film_not_its_largest_lobe():
    """Two nearly equal lobes: the largest changes sides from state to
    state, the drawing does not. The last state's largest lobe is up."""
    w = [np.array([1.0, -1.01]), np.array([-1.01, 1.0]), np.array([1.01, -1.0])]
    ones = np.ones(2)
    np.testing.assert_array_equal(blister.drawing_signs(w, ones), [1, -1, 1])
    np.testing.assert_array_equal(blister.drawing_signs(w[:2], ones), [1, -1])
    flat = np.zeros(2)
    np.testing.assert_array_equal(blister.drawing_signs([flat, -w[0], w[0]], ones), [1, 1, -1])


def test_the_clip_s_sign_keeps_every_state_in_sight():
    """The last state's largest lobe is not the first one's: drawn up, it
    would leave the first state below the substrate."""
    w = [np.array([1.0, -0.1]), np.array([1.0, -0.6]), np.array([1.0, -1.06])]
    np.testing.assert_array_equal(blister.drawing_signs(w, np.ones(2)), [1, 1, 1])
    minus = [-v for v in w]
    np.testing.assert_array_equal(blister.drawing_signs(minus, np.ones(2)), [-1, -1, -1])


def test_a_snap_starts_a_new_run():
    """Across a snap neither sign continues the film, so the new shape is
    drawn up; two equal lobes keep the sign that continues it."""
    before = np.array([1.0, 0.0, 0.0])
    ones = np.ones(3)
    down = np.array([0.1, -1.0, 0.0])
    np.testing.assert_array_equal(blister.drawing_signs([before, down], ones), [1, -1])
    equal = np.array([-0.3, 1.0, -1.0])
    np.testing.assert_array_equal(blister.drawing_signs([before, equal], ones), [1, -1])


def test_a_snapping_film_is_in_sight_throughout():
    """This film jumps to another shape on its way to growth, where round-off
    may put it (so the jump is not asserted); ``test_a_snap_starts_a_new_run``
    has fixed ones."""
    t = blister.build_timeline(_ellipse_config(5, 27.1, 8.35, 45.0))
    for k in t.keyframes:
        assert k.w_max_mm == pytest.approx(np.abs(k.surface).max(), rel=0.02)
    assert _overlaps(t.keyframes).min() > -0.5  # no flip


def test_an_equibiaxial_film_is_in_sight_throughout():
    """Its later lobes grow deeper than its first one is high, so the frame
    calls the height its highest point, not its peak deflection."""
    d = DelaminationEllipse(0, (75.0, 50.0), 30.0, 8.0, 0.0)
    cfg = small_config(impact=None, damage=DamageState([d], 0.1, 0.0), transverse_stress_ratio=1.0)
    t = blister.build_timeline(cfg, n_buckled=60)
    assert _overlaps(t.keyframes).min() > 0.5
    assert all(k.w_max_mm > 0.9 * np.abs(k.surface).max() for k in t.keyframes if k.G > 0)
    _, texts = _render(t, 1.0)
    assert any(s.startswith("highest point of the film, against") for s in texts)


def test_back_face_film_is_seen_from_behind(back_film, tl):
    """With x to the right, y points the other way from the back face: the
    +30 deg ellipse is drawn at -30 deg, and the frame says so."""
    assert back_film.film.side == "back" and blister.view_angle_deg(back_film.film) == -30.0
    x, y = blister._to_view(back_film, np.array([1.0, 0.0]), np.array([0.0, 1.0]))
    t = np.radians(30.0)
    np.testing.assert_allclose([x[0], y[0]], [20 * np.cos(t), -20 * np.sin(t)])  # major axis
    np.testing.assert_allclose([x[1], y[1]], [-8 * np.sin(t), -8 * np.cos(t)])  # minor axis
    # The film's height is looked up in the same frame.
    k = back_film.keyframes[-1]
    xi, eta = blister._grid()
    i, j = np.unravel_index(int(np.argmax(k.surface)), k.surface.shape)
    x, y = blister._to_view(back_film, xi[i, j : j + 1], eta[i, j : j + 1])
    assert blister._film_height(back_film, k.surface, x, y)[0] == pytest.approx(k.w_max_mm)
    _, texts = _render(back_film, 0.5)
    title = "The film over interface 6, seen from the back face: 30° appears as -30°"
    assert title in texts
    # From the impact face the angle is the panel's.
    front = replace(back_film.film, side="impact")
    assert blister.view_angle_deg(front) == 30.0


# ---- Frames ----------------------------------------------------------------------------


@pytest.mark.parametrize("t", TIMES)
def test_frame_is_1080p_with_citation(tl, t):
    rgba, texts = _render(tl, t)
    assert rgba.shape == (1080, 1920, 4) and rgba.dtype == np.uint8
    assert (rgba[..., 3] == 255).all()
    assert rgba[..., :3].std() > 10
    assert frame_credit() in texts


def test_numbers_on_screen_are_the_model_s(tl):
    f = tl.film
    r = BvidAnalysis(replace(tl.config, tier="semi_analytical")).run()
    _, texts = _render(tl, 1.0)
    joined = " ".join(texts)
    assert f"{tl.end_stress_MPa:.1f} MPa" in texts  # the title readout
    assert f"{f.G_c:.3f} N/mm" in texts and "100% of G_c" in texts
    assert f"G reaches G_c at {f.sigma_g_MPa:.1f} MPa" in joined
    assert f"{r.residual_strength_MPa:.1f} MPa, Soutis bound governs" in texts
    assert f"{f.sigma_cr_MPa:.1f} MPa" in texts
    assert f"interface {r.critical_sublaminate} " in joined and "the weakest" in joined
    _, texts = _render(tl, 0.0)
    assert "0.0 MPa" in texts and "0.000 N/mm" in texts and "0.000 mm" in texts
    assert any(s.startswith("Flat: below the film's buckling stress") for s in texts)
    _, texts = _render(tl, 0.6)
    assert any(s.startswith("Buckled: the film lifts off") for s in texts)


def test_frame_says_when_the_front_can_start_to_grow(tl):
    first = f"{tl.film.sigma_first_MPa:.1f} MPa"
    row = f"{first} (0.53 to 0.88 of it in tests)"
    ts = np.linspace(0.0, 1.0, 101)
    t = next(t for t in ts if blister.started(tl, tl.keyframe_at(t)))
    _, before = _render(tl, float(ts[ts < t][-1]))
    assert row in before and "first point can grow " in before
    assert not any(s.startswith("Past ") for s in before)
    _, after = _render(tl, float(t))
    assert any(s.startswith(f"Past {first} the front can start to grow") for s in after)
    _, end = _render(tl, 1.0)
    assert any("average G reaches G_c" in s for s in end)


def test_frame_labels_the_caveats_and_scales(tl):
    fig = fr.new_figure()
    tl.draw(fig, 0.5)
    caveats = fr.find_text(fig, fr.CAVEAT_GID)
    assert any("Thin film on a rigid substrate" in c and "growth onset only" in c for c in caveats)
    assert not any("No contact" in c for c in caveats)
    joined = " ".join(_texts(fig))
    assert f"Heights ×{blister.height_scale(tl):g}, the plan to scale" in joined
    assert "semi_analytical tier" in " ".join(fr.find_text(fig, fr.SUMMARY_GID))


def test_biaxial_and_dipping_film_frames():
    """A biaxial load carries its caveat; this film buckles in lobes, one
    of them below the substrate (the model has no contact), and says so."""
    tl = blister.build_timeline(
        small_config(layup_deg=[0, 45, -45, 90] * 4, transverse_stress_ratio=0.5), n_buckled=N
    )
    assert blister.dips_below(tl)
    fig = fr.new_figure()
    tl.draw(fig, 1.0)
    caveats = fr.find_text(fig, fr.CAVEAT_GID)
    assert any("experimental, not validated" in c for c in caveats)
    assert any("No contact in the model" in c for c in caveats)
    assert "yellow below the substrate" in " ".join(_texts(fig))


def test_cscan_and_chosen_interface_frames(tl):
    cfg = small_config(impact=None, damage=load_cscan_json(SAMPLE_CSCAN))
    c = blister.build_timeline(cfg, n_buckled=N)
    _, texts = _render(c, 0.5)
    assert any("damage as supplied" in s for s in texts)
    other = next(
        d.interface_index
        for d in tl.film.damage.delaminations
        if d.interface_index != tl.film.interface_index
    )
    o = blister.build_timeline(tl.config, other, n_buckled=N)
    _, texts = _render(o, 0.5)
    assert any(f"interface {other} (plies {other}/{other + 1}), chosen" in s for s in texts)


def test_errors():
    with pytest.raises(ValueError, match="below the damage onset"):
        blister.build_timeline(_cfg(impact=ImpactEvent(energy_J=0.3)))
    with pytest.raises(ValueError, match="no delamination grows"):
        blister.build_timeline(_cfg(loading="tension"))
    with pytest.raises(ValueError, match="n_buckled must be an integer >= 2"):
        blister.build_timeline(_cfg(), n_buckled=1)
    with pytest.raises(ValueError, match="expected an AnalysisConfig"):
        blister.build_timeline("config")  # type: ignore[arg-type]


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


def test_render_blister_gif(tmp_path):
    progress = []
    tl = render_blister(
        _cfg(),
        tmp_path / "b.gif",
        AnimationSpec(format="gif", duration_s=1, fps=2, width=320),
        progress=lambda i, n: progress.append(i),
    )
    assert progress == [1, 2] and isinstance(tl, blister.BlisterTimeline)
    with Image.open(tmp_path / "b.gif") as im:
        assert im.size == (320, 180)


CLI_ARGS = [
    "blister",
    "--material",
    "IM7/8552",
    "--layup",
    "0,45,-45,90,90,-45,45,0",
    "--thickness",
    "0.152",
    "--panel",
    "150x100",
    "--energy",
    "10",
]


def test_cli_preview(tmp_path, capsys):
    rc = main([*CLI_ARGS, "--preview", "--out", str(tmp_path / "b.mp4")])
    assert rc == 0
    printed = capsys.readouterr().out.split()
    assert printed == [str(tmp_path / f"b_t{t}.png") for t in ("0.00", "0.50", "1.00")]
    for p in printed:
        with Image.open(p) as im:
            assert im.size == (1920, 1080)


def test_cli_errors(tmp_path, capsys):
    out = ["--preview", "--out", str(tmp_path / "e.mp4")]
    assert main([*CLI_ARGS, "--interface", "99", *out]) == 1
    assert "interface 99 has no delamination" in capsys.readouterr().err
    assert main([*CLI_ARGS[:-1], "0.3", *out]) == 1
    assert "below the damage onset" in capsys.readouterr().err
    with pytest.raises(SystemExit) as exc:
        main([*CLI_ARGS, "--interface", "-1"])
    assert exc.value.code == 2
    assert "must be >= 0" in capsys.readouterr().err
    with pytest.raises(SystemExit) as exc:
        main([*CLI_ARGS, "--tier", "fe3d"])
    assert exc.value.code == 2


# ---- Full render (slow) ----------------------------------------------------------------


@pytest.mark.slow
def test_full_10s_1080p_render(tmp_path):
    needs_ffmpeg()
    cfg = small_config(layup_deg=[0, 45, -45, 90] * 4, panel=PanelGeometry(150.0, 100.0))
    path = tmp_path / "blister.mp4"
    tl = render_blister(cfg, path)
    info = probe(path)
    assert info["codec"] == "h264" and (info["width"], info["height"]) == (1920, 1080)
    assert info["frames"] == 300 and info["fps"] == 30
    assert len(tl.keyframes) == blister.N_FLAT + blister.N_BUCKLED
