"""validation/animate_validation.py, the validation build-up animation:
its numbers are the validation run's (the MAEs of plot_validation.py and
validation/README.md), the datasets fill in one by one, and the frames are
1080p with the citation."""

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from matplotlib.text import Text
from PIL import Image

from bvidfe.citation import frame_credit
from bvidfe.viz.anim import AnimationSpec, encode_timeline
from bvidfe.viz.anim import frame as fr
from tests.viz.anim._anim_helpers import needs_ffmpeg, probe

ROOT = Path(__file__).parent.parent


@pytest.fixture(scope="module")
def av():
    spec = importlib.util.spec_from_file_location(
        "animate_validation", ROOT / "validation" / "animate_validation.py"
    )
    mod = importlib.util.module_from_spec(spec)
    sys.modules["animate_validation"] = mod
    try:
        spec.loader.exec_module(mod)
        yield mod
    finally:
        sys.modules.pop("animate_validation", None)


@pytest.fixture(scope="module")
def tl(av):
    return av.build_timeline()


def _texts(fig) -> list[str]:
    return [t.get_text() for t in fig.findobj(Text)]


def test_datasets_and_their_errors_are_the_validation_run_s(av, tl):
    df = pd.read_csv(av.DEFAULT_POINTS)
    assert [d.name for d in tl.datasets] == [n for n, *_ in av.DATASETS]
    for d in tl.datasets:
        emp = df[(df.dataset == d.name) & (df.tier == "empirical")]
        assert d.n == len(emp)
        assert d.mae == pytest.approx(av.mae_pct(emp.predicted_MPa, emp.measured_MPa), rel=1e-12)
        assert np.all(np.diff(d.measured) >= 0)  # they appear by measured strength
        fe = df[(df.dataset == d.name) & (df.tier == "fe3d")]
        if len(fe):
            assert d.mae_fe3d == pytest.approx(av.mae_pct(fe.predicted_MPa, fe.measured_MPa))
        else:
            assert d.fe3d is None and d.mae_fe3d is None
    # The rounded MAEs of validation/README.md.
    maes = {d.name: round(d.mae, 1) for d in tl.datasets}
    assert maes["ncamp_as4_8552_cai"] == 1.8 and maes["hasebe_t800s_3900_2b_cai"] == 21.5
    # 92.4 before issue #229; 4.1 until the card took NASA's toughness (#231).
    assert maes["portanova_as4_3501_6_tai"] == 4.3
    assert maes["poe_as4_3501_6_cai"] == 11.4  # 27.9 before issues #231 and #232
    assert tl.n_coupons == 424


def test_datasets_fill_in_one_by_one(tl):
    first, last = tl.datasets[0], tl.datasets[-1]
    assert tl.shown(0.0, first) == 0 and tl.shown(1.0, first) == first.n
    t0, t1 = tl.schedule.bounds(first.name)
    assert tl.shown(0.5 * (t0 + t1), first) == pytest.approx(0.5 * first.n)
    assert tl.shown(t1, last) == 0  # the last dataset waits its turn
    assert tl.fe3d_shown(tl.schedule.bounds("fe3d")[0]) == 0 and tl.fe3d_shown(1.0) == 1.0


@pytest.mark.parametrize("t", (0.0, 0.5, 1.0))
def test_frame_is_1080p_with_citation(tl, t):
    fig = fr.new_figure()
    tl.draw(fig, t)
    rgba = fr.render_rgba(fig)
    assert rgba.shape == (1080, 1920, 4) and rgba[..., :3].std() > 10
    assert frame_credit() in _texts(fig)


def test_final_frame_numbers(tl):
    fig = fr.new_figure()
    tl.draw(fig, 1.0)
    texts = _texts(fig)
    assert "424 of 424 cases" in texts
    for d in tl.datasets:
        assert f"{d.mae:.1f}%" in texts
        if d.mae_fe3d is not None:
            assert f"{d.mae_fe3d:.1f}%" in texts
    assert "not run" in texts  # Hasebe et al. has no fe3d run
    assert any("in-sample" in c for c in fr.find_text(fig, fr.CAVEAT_GID))


def test_main_writes_stills_and_a_gif(av, tmp_path, capsys):
    assert av.main(["--preview", "--out", str(tmp_path / "v.mp4")]) == 0
    printed = capsys.readouterr().out.split()
    assert printed == [str(tmp_path / f"v_t{t}.png") for t in ("0.00", "0.50", "1.00")]
    with Image.open(printed[-1]) as im:
        assert im.size == (1920, 1080)
    assert av.main(["--format", "gif", "--duration", "1", "--out", str(tmp_path / "v.gif")]) == 0
    with Image.open(tmp_path / "v.gif") as im:
        assert im.size == (640, 360)


def test_mp4_smoke_encode(tl, tmp_path):
    needs_ffmpeg()
    r = encode_timeline(tl, tmp_path / "v.mp4", AnimationSpec(duration_s=1.0, fps=3))
    info = probe(r.path)
    assert info["codec"] == "h264" and (info["width"], info["height"]) == (1920, 1080)
    assert info["frames"] == 3


def test_unknown_csv_is_refused(av, tmp_path):
    p = tmp_path / "x.csv"
    pd.DataFrame(
        {"dataset": ["other"], "tier": ["empirical"], "measured_MPa": [1.0], "predicted_MPa": [1.0]}
    ).to_csv(p, index=False)
    with pytest.raises(ValueError, match="no empirical rows of a known dataset"):
        av.load_points(p)


def test_fe3d_rows_are_matched_by_coupon_not_by_row(av, tmp_path):
    """A partial, reordered fe3d set pairs each prediction with its own
    coupon, and the MAE covers the coupons fe3d ran on."""
    df = pd.read_csv(av.DEFAULT_POINTS)
    full = {d.name: d for d in av.load_points(av.DEFAULT_POINTS)}
    fe = df[(df.dataset == "ncamp_as4_8552_cai") & (df.tier == "fe3d")]
    kept = fe.iloc[[4, 0, 2, 6, 1]]  # 5 of 7, shuffled
    rest = df[~((df.dataset == "ncamp_as4_8552_cai") & (df.tier == "fe3d"))]
    p = tmp_path / "partial.csv"
    pd.concat([kept, rest]).to_csv(p, index=False)
    d = {d.name: d for d in av.load_points(p)}["ncamp_as4_8552_cai"]
    assert d.n_fe3d == 5 and d.n == 7
    ref = full["ncamp_as4_8552_cai"]
    ok = np.isfinite(d.fe3d)
    np.testing.assert_array_equal(d.fe3d[ok], ref.fe3d[ok])
    assert d.mae_fe3d == pytest.approx(av.mae_pct(kept.predicted_MPa, kept.measured_MPa))
    tl = av.ValidationTimeline(
        datasets=tuple(d2 for d2 in av.load_points(p)), schedule=av.schedule_for(av.load_points(p))
    )
    fig = fr.new_figure()
    tl.draw(fig, 1.0)
    assert "5 of 7" in _texts(fig)
