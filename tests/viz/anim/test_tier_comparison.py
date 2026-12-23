"""A5, the tier comparison: the keyframes are the tiers' own results
(``semi_analytical`` exactly the lower of the empirical bound and the growth
stress, as ``run()`` computes it), the crossovers and the visibility energy
are where the model says, the schedule, frames, the CLI and the encode. The
8-ply coupon at 8 energies keeps the build near ten seconds; the full 10 s
render is slow."""

from __future__ import annotations

import hashlib
from dataclasses import replace

import numpy as np
import pytest
from matplotlib.text import Text
from PIL import Image

from bvidfe import BvidAnalysis, ImpactEvent, MeshParams, PanelGeometry, load_cscan_json
from bvidfe.citation import frame_credit
from bvidfe.impact.mapping import NoInterfaceWarning
from bvidfe.viz.anim import (
    AnimationSpec,
    encode_timeline,
    list_animations,
    render_tier_comparison,
)
from bvidfe.viz.anim import frame as fr
from bvidfe.viz.anim.cli import main
from bvidfe.viz.anim.scenes import tier_comparison as tc
from tests._area import area_from_zero
from tests.viz.anim._anim_helpers import needs_ffmpeg, probe, small_config
from tests.viz.anim.test_scenes import SAMPLE_CSCAN

N = 8


@pytest.fixture(scope="module")
def tl():
    """[0/30/-30/90]s at 10 J, the damage area growing from zero at the
    onset (issue #232): the Soutis bound governs just above the onset,
    delamination growth from 1.0 J, the Soutis bound from 3.7 J."""
    cfg = small_config(
        material=area_from_zero(),
        layup_deg=[0, 30, -30, 90, 90, -30, 30, 0],
        impact=ImpactEvent(energy_J=10.0),
    )
    return tc.build_timeline(cfg, n_energies=N)


def _texts(fig) -> list[str]:
    return [t.get_text() for t in fig.findobj(Text)]


def _render(tl, t: float) -> tuple[np.ndarray, list[str]]:
    fig = fr.new_figure()
    tl.draw(fig, t)
    return fr.render_rgba(fig), _texts(fig)


# ---- Timeline --------------------------------------------------------------------------


def test_energy_grid_starts_below_the_onset_and_holds_it(tl):
    e = tl.energies
    grid = tc.energy_grid(tl.config, n_energies=N)
    near = tl.onset_J * np.array(tc.NEAR_ONSET)  # none of them near a linear step here
    assert len(grid) == N + 1 + len(near) and np.isin(near, grid).all()
    assert np.isin(grid, e).all() and np.all(np.diff(e) > 0)
    assert e[0] == pytest.approx(tc.START_FRACTION * tl.onset_J)
    assert e[-1] == 10.0 and tl.onset_J in e
    k0 = tl.keyframes[0]
    assert k0.dpa_mm2 == 0.0 and k0.governing == "pristine"
    assert k0.empirical_MPa == k0.pristine_MPa and k0.growth_MPa == np.inf


@pytest.mark.parametrize("k", [2, -1])
def test_keyframes_are_the_tiers_results(tl, k):
    kf = tl.keyframes[k]
    cfg = replace(tl.config, impact=replace(tl.config.impact, energy_J=kf.energy_J))
    emp = BvidAnalysis(replace(cfg, tier="empirical")).run()
    semi = BvidAnalysis(replace(cfg, tier="semi_analytical")).run()
    assert kf.empirical_MPa == emp.residual_strength_MPa
    assert kf.semi_MPa == semi.residual_strength_MPa
    assert kf.pristine_MPa == emp.pristine_strength_MPa
    assert kf.dpa_mm2 == emp.dpa_mm2 and kf.dent_mm == emp.damage.dent_depth_mm
    if kf.governing == "growth":
        assert semi.critical_sublaminate == kf.growth_interface


def test_crossover_is_where_the_governing_mechanism_changes(tl):
    """Both changes are found: the Soutis bound governs just above the
    onset, delamination growth from 1.35 times it."""
    grid = tc.energy_grid(tl.config, n_energies=N)
    first, second = tl.crossovers
    assert tl.onset_J < first < 1.5 * tl.onset_J
    assert first == pytest.approx(1.01, abs=0.01) and second == pytest.approx(3.68, abs=0.01)
    model = tc._Model(tl.config)
    for x, before, after in ((first, "empirical", "growth"), (second, "growth", "empirical")):
        i = int(np.searchsorted(grid, x))
        step = (grid[i] - grid[i - 1]) / 2**tc._BISECT_STEPS
        assert model.at(x).governing == after
        assert model.at(x - 1.01 * step).governing == before
        # The crossover is a keyframe, so the curves cross there.
        assert tl.keyframes[int(np.searchsorted(tl.energies, x))].energy_J == x


def test_growth_within_one_step_of_the_onset_is_found():
    """Growth governs this 8-ply QI from 1.17 to 1.66 J only; keyframes 4.8 J
    apart would step over it."""
    cfg = small_config(material=area_from_zero(), impact=ImpactEvent(energy_J=10.0))
    t = tc.build_timeline(cfg, n_energies=3)
    np.testing.assert_allclose(t.crossovers, [1.171, 1.659], atol=0.01)


def test_visibility_energy_is_the_dent_threshold():
    cfg = small_config(impact=ImpactEvent(energy_J=35.0))
    t = tc.build_timeline(cfg, n_energies=4)
    assert t.visible_J is not None and t.energies[0] < t.visible_J <= 35.0
    model = tc._Model(cfg)
    assert model.at(t.visible_J, growth_solve=False).dent_mm >= tc.BVID_DENT_THRESHOLD_MM
    step = 35.0 / 2**tc._BISECT_STEPS
    assert model.at(t.visible_J - step, growth_solve=False).dent_mm < tc.BVID_DENT_THRESHOLD_MM


def test_barely_visible_range_ends_where_the_dent_becomes_a_lower_bound():
    """Issue #237: on these 1.2 mm of IM7/8552 the dent knee (severity
    3.65) is at 4.9 J, long before the predicted dent reaches 0.30 mm. From
    there the dent is a floor, and the range is not called barely visible."""
    cfg = small_config(impact=ImpactEvent(energy_J=35.0))
    t = tc.build_timeline(cfg, n_energies=4)
    knee_J = 3.65 * (8 * 0.152) ** 1.5
    step = 35.0 / 2**tc._BISECT_STEPS
    assert t.dent_floor_J == pytest.approx(knee_J, abs=step)
    assert t.dent_floor_J < t.visible_J
    model = tc._Model(cfg)
    assert model.at(t.dent_floor_J, growth_solve=False).dent_basis == "lower_bound"
    assert model.at(t.dent_floor_J - step, growth_solve=False).dent_basis == "matrix"
    _, texts = _render(t, 1.0)
    # The band (0.8 to 4.9 J of 35) is too narrow for its name: the label of
    # its end carries it.
    end = f" barely visible below {t.dent_floor_J:.1f} J; from there the dent is a lower bound"
    assert end in texts and "barely visible" not in texts
    assert not any("the dent is ≥ 0.30 mm" in s for s in texts)
    assert "the dent is visible" in texts  # 35 J: past the threshold as well
    # A wide band keeps its name, and the end its short label.
    wide = tc.build_timeline(small_config(impact=ImpactEvent(energy_J=8.0)), n_energies=3)
    _, texts = _render(wide, 1.0)
    assert "barely visible" in texts
    assert f"dent a lower bound from {wide.dent_floor_J:.1f} J " in texts
    assert "the dent is a lower bound: it may be visible" in texts
    # A sweep that stays below the knee has no such energy.
    low = tc.build_timeline(small_config(impact=ImpactEvent(energy_J=4.0)), n_energies=3)
    assert low.dent_floor_J is None and low.visible_J is None
    assert "barely visible: the dent is below the threshold" in _render(low, 1.0)[1]
    # A material with a second regime reports the dent itself: no floor.
    as4 = tc.build_timeline(
        small_config(material="AS4/8552", impact=ImpactEvent(energy_J=35.0)), n_energies=4
    )
    assert as4.dent_floor_J is None and as4.visible_J is not None
    assert any("from there the dent is ≥ 0.30 mm" in s for s in _render(as4, 1.0)[1])


def test_schedule_cursor_and_reveal(tl):
    assert [p.name for p in tl.schedule.phases] == [
        "hold_start",
        "empirical",
        "growth",
        "tiers",
        "hold_end",
    ]
    e = tl.energies
    assert tl.energy_at(0.0) == e[0] and tl.energy_at(1.0) == e[-1]
    t0, t1 = tl.schedule.bounds("growth")
    assert tl.energy_at(0.5 * (t0 + t1)) == pytest.approx(0.5 * (e[0] + e[-1]))
    assert tl.revealed(t0 - 1e-6, "growth") == 0.0 and tl.revealed(t1, "growth") == 1.0
    assert tl.revealed(0.5, "fe3d") == 0.0 and tl.fe3d_shown(1.0) == 0
    with_fe3d = tc.schedule_for(3)
    assert "fe3d" in [p.name for p in with_fe3d.phases]


def test_fe3d_points_are_run_s():
    cfg = small_config(
        panel=PanelGeometry(60.0, 40.0),
        impact=ImpactEvent(energy_J=3.0),
        mesh=MeshParams(elements_per_ply=1, in_plane_size_mm=10.0),
    )
    t = tc.build_timeline(cfg, n_energies=3, fe3d_points=2)
    assert [p.energy_J for p in t.fe3d] == [1.5, 3.0]
    for p in t.fe3d:
        c = replace(cfg, tier="fe3d", impact=replace(cfg.impact, energy_J=p.energy_J))
        assert p.residual_MPa == BvidAnalysis(c).run().residual_strength_MPa
        assert p.residual_MPa == min(p.fpf_MPa, p.growth_MPa)
    # The fe3d phase shows the points one by one, the cursor on the newest.
    t0, t1 = t.schedule.bounds("fe3d")
    assert t.fe3d_shown(t0) == 0 and t.fe3d_shown(t1) == 2
    mid = t0 + 0.5 * (t1 - t0)
    assert t.fe3d_shown(mid) == 1 and t.energy_at(mid) == 1.5
    _, texts = _render(t, 1.0)
    assert any(s.startswith("fe3d (") for s in texts)
    assert np.array_equal(tc.fe3d_energies(2.0, 10.0, 4), [2.5, 5.0, 7.5, 10.0])
    assert np.array_equal(tc.fe3d_energies(3.0, 10.0, 4), [5.0, 7.5, 10.0])


def test_default_last_energy():
    cfg = small_config(impact=ImpactEvent(energy_J=10.0))
    onset = tc.onset_energy_J(cfg)
    assert tc.default_energy_max(cfg) == 10.0
    near = small_config(impact=ImpactEvent(energy_J=1.02 * onset))
    assert tc.default_energy_max(near) == pytest.approx(4.0 * onset)
    assert tc.energy_grid(near, n_energies=3)[-1] == pytest.approx(4.0 * onset)


def test_cli_says_when_the_sweep_does_not_end_at_energy(tmp_path, capsys):
    onset = tc.onset_energy_J(small_config())
    out = ["--preview", "--out", str(tmp_path / "n.mp4"), "--n-energies", "2"]
    assert main([*CLI_ARGS, "--energy", f"{1.02 * onset:.6f}", *out]) == 0
    err = capsys.readouterr().err
    assert "is not more than 5% above the onset energy; the sweep ends at 4 x the onset" in err


def test_fe3d_points_with_none_above_the_onset_are_refused():
    cfg = small_config()
    onset = tc.onset_energy_J(cfg)
    with pytest.raises(ValueError, match="none of the 1 fe3d energies .* is above the onset"):
        tc.build_timeline(cfg, energy_max=0.9 * onset, n_energies=2, fe3d_points=1)


def test_errors():
    with pytest.raises(ValueError, match="needs an impact-driven config"):
        tc.build_timeline(small_config(impact=None, damage=load_cscan_json(SAMPLE_CSCAN)))
    with pytest.raises(ValueError, match="fe3d_points must be 0 to 8"):
        tc.build_timeline(small_config(), fe3d_points=9)
    with pytest.raises(ValueError, match="n_energies must be an integer >= 2"):
        tc.energy_grid(small_config(), n_energies=1)
    with pytest.raises(ValueError, match="energy_max must be above half the onset"):
        tc.energy_grid(small_config(), energy_max=0.1)
    with pytest.raises(ValueError, match="expected an AnalysisConfig"):
        tc.build_timeline("config")  # type: ignore[arg-type]


# ---- Frames ----------------------------------------------------------------------------


@pytest.mark.parametrize("t", (0.0, 0.5, 1.0))
def test_frame_is_1080p_with_citation(tl, t):
    rgba, texts = _render(tl, t)
    assert rgba.shape == (1080, 1920, 4) and rgba.dtype == np.uint8
    assert (rgba[..., 3] == 255).all()
    assert rgba[..., :3].std() > 10
    assert frame_credit() in texts


def test_numbers_on_screen_are_the_tiers(tl):
    kf = tl.keyframes[-1]
    _, texts = _render(tl, 1.0)
    p = kf.pristine_MPa
    assert f"{kf.empirical_MPa:.1f} MPa  ·  {kf.empirical_MPa / p:.3f}" in texts
    assert f"{kf.growth_MPa:.1f} MPa  ·  {kf.growth_MPa / p:.3f}" in texts
    assert "10.0 J" in texts  # the readout
    assert "The governing mechanism changes at 1.0 J and 3.7 J" in texts
    assert " 1.0 J" in texts and " 3.7 J" in texts  # the crossovers' labels on the plot
    assert "the lower: Soutis bound" in texts
    # The first phase shows the empirical tier only.
    _, texts = _render(tl, tl.schedule.bounds("empirical")[1] - 0.01)
    assert not any(s.startswith("delamination growth, interface") for s in texts)
    assert not any(s == "semi_analytical" for s in texts)


def test_ribbon_changes_at_the_onset_and_the_crossovers(tl):
    fig = fr.new_figure()
    tl.draw(fig, 1.0)
    ribbon = min(fig.axes, key=lambda ax: ax.get_position().height)
    spans = [(p.get_x(), p.get_x() + p.get_width()) for p in ribbon.patches]
    e = tl.energies
    edges = [e[0], tl.onset_J, *tl.crossovers, e[-1]]
    np.testing.assert_allclose(spans, list(zip(edges, edges[1:])))


@pytest.mark.parametrize(
    "crossovers, text",
    [
        ((4.02,), "4.0 J"),
        ((1.18, 4.02), "1.2 J and 4.0 J"),
        ((1.18, 1.632, 1.681, 4.02), "1.2 J, 1.6 J, 1.7 J and 4.0 J"),
        ((1.18, 1.21), "1.18 J and 1.21 J"),
    ],
)
def test_headline_names_every_crossover(tl, crossovers, text):
    t = replace(tl, crossovers=crossovers)
    assert tc._summary(t) == f"The governing mechanism changes at {text}"


def test_all_soutis_summary_and_caveats():
    t = tc.build_timeline(
        small_config(layup_deg=[0, 45, -45, 90] * 4, transverse_stress_ratio=0.5), n_energies=4
    )
    fig = fr.new_figure()
    t.draw(fig, 1.0)
    assert any("experimental, not validated" in c for c in fr.find_text(fig, fr.CAVEAT_GID))
    texts = _texts(fig)
    assert any(s.startswith("The Soutis bound governs at every energy") for s in texts)
    assert "fe3d not run in this clip" in texts


def test_no_delamination_above_the_onset_is_not_called_undamaged():
    """A one-ply panel has a dent and no interface to delaminate."""
    cfg = small_config(layup_deg=[0], ply_thickness_mm=1.0)
    with pytest.warns(NoInterfaceWarning) as caught:
        t = tc.build_timeline(cfg, n_energies=3)
    assert len(caught) == 1  # once for the clip, not once per energy
    assert t.keyframes[-1].dent_mm > 0 and t.keyframes[-1].dpa_mm2 == 0
    _, texts = _render(t, 1.0)
    assert "No delamination in this sweep: every tier gives the pristine strength" in texts
    # 3 J on the 1 mm ply is past IM7/8552's dent knee: the depth is a floor.
    assert t.keyframes[-1].dent_basis == "lower_bound"
    assert f"no delamination, dent ≥ {t.keyframes[-1].dent_mm:.2f} mm" in texts
    assert "the lower: no delamination" in texts
    assert not any("no damage" in s or "onset: " in s for s in texts)
    _, texts = _render(t, 0.0)
    assert "below the damage onset: no damage" in texts


def test_tension_names_the_hole_model():
    t = tc.build_timeline(small_config(loading="tension"), n_energies=3)
    _, texts = _render(t, 1.0)
    assert "fibre-damage hole (damage width)" in texts
    _, early = _render(t, t.schedule.bounds("empirical")[1] - 0.01)
    assert "empirical: the fibre-damage hole, from the damage width across the load" in early
    assert not any("damage area)" in s or "projected damage area" in s for s in texts + early)
    assert all(k.growth_MPa == np.inf for k in t.keyframes)


def test_frames_are_deterministic(tl):
    a, _ = _render(tl, 0.71)
    b, _ = _render(tl, 0.71)
    assert hashlib.sha256(a.tobytes()).hexdigest() == hashlib.sha256(b.tobytes()).hexdigest()


# ---- Encode and CLI --------------------------------------------------------------------


def test_mp4_smoke_encode(tl, tmp_path):
    needs_ffmpeg()
    result = encode_timeline(tl, tmp_path / "t.mp4", AnimationSpec(duration_s=1.0, fps=4))
    info = probe(result.path)
    assert info["codec"] == "h264" and (info["width"], info["height"]) == (1920, 1080)
    assert info["frames"] == 4 and info["pix_fmt"] == "yuv420p"


def test_render_tier_comparison_gif(tmp_path):
    progress = []
    t = render_tier_comparison(
        small_config(impact=ImpactEvent(energy_J=6.0)),
        tmp_path / "t.gif",
        AnimationSpec(format="gif", duration_s=1, fps=2, width=320),
        n_energies=3,
        progress=lambda i, n: progress.append(i),
    )
    assert progress == [1, 2] and isinstance(t, tc.TierComparisonTimeline)
    with Image.open(tmp_path / "t.gif") as im:
        assert im.size == (320, 180)
    assert "tier-comparison" in list_animations()


CLI_ARGS = [
    "tier-comparison",
    "--material",
    "IM7/8552",
    "--layup",
    "0,45,-45,90,90,-45,45,0",
    "--thickness",
    "0.152",
    "--panel",
    "150x100",
]


def test_cli_preview(tmp_path, capsys):
    out = ["--preview", "--out", str(tmp_path / "t.mp4")]
    rc = main([*CLI_ARGS, "--energy-max", "6", "--n-energies", "3", *out])
    assert rc == 0
    printed = capsys.readouterr().out.split()
    assert printed == [str(tmp_path / f"t_t{t}.png") for t in ("0.00", "0.50", "1.00")]
    for p in printed:
        with Image.open(p) as im:
            assert im.size == (1920, 1080)


def test_cli_errors(tmp_path, capsys):
    out = ["--preview", "--out", str(tmp_path / "e.mp4")]
    assert main([*CLI_ARGS, "--energy", "6", "--fe3d-points", "9", *out]) == 1
    assert "fe3d_points must be 0 to 8" in capsys.readouterr().err
    with pytest.raises(SystemExit) as exc:
        main([*CLI_ARGS, *out])
    assert exc.value.code == 2
    assert "give --energy or --energy-max" in capsys.readouterr().err
    with pytest.raises(SystemExit) as exc:
        main([*CLI_ARGS, "--cscan", str(SAMPLE_CSCAN), *out])
    assert exc.value.code == 2
    assert "--cscan has no impact energy" in capsys.readouterr().err


# ---- Full render (slow) ----------------------------------------------------------------


@pytest.mark.slow
def test_full_10s_1080p_render(tmp_path):
    needs_ffmpeg()
    path = tmp_path / "tiers.mp4"
    t = render_tier_comparison(small_config(impact=ImpactEvent(energy_J=30.0)), path)
    info = probe(path)
    assert info["codec"] == "h264" and (info["width"], info["height"]) == (1920, 1080)
    assert info["frames"] == 300 and info["fps"] == 30
    assert np.isin(tc.energy_grid(t.config), t.energies).all()
