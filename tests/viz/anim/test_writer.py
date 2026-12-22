"""ffmpeg discovery order, output paths and the format fallbacks."""

from __future__ import annotations

import os
import sys

import matplotlib as mpl
import numpy as np
import pytest
from PIL import Image

from bvidfe.viz.anim import writer
from bvidfe.viz.anim.spec import AnimationSpec
from bvidfe.viz.anim.writer import (
    FFmpegFallbackWarning,
    FFmpegNotFoundError,
    encode,
    find_ffmpeg,
    gif_delays_ms,
    output_path,
    require_ffmpeg,
    resolve_format,
)


def _exe(tmp_path, name):
    p = tmp_path / name
    p.write_text("#!/bin/sh\n")
    p.chmod(0o755)
    return str(p)


@pytest.fixture
def no_ffmpeg(monkeypatch):
    """No env var, default rcParams, nothing on PATH, no imageio-ffmpeg."""
    monkeypatch.delenv("BVIDFE_FFMPEG", raising=False)
    monkeypatch.setitem(mpl.rcParams, "animation.ffmpeg_path", "ffmpeg")
    monkeypatch.setattr(writer.shutil, "which", lambda name, *a, **k: None)
    monkeypatch.setitem(sys.modules, "imageio_ffmpeg", None)


class _FakeImageio:
    def __init__(self, exe):
        self.exe = exe

    def get_ffmpeg_exe(self):
        if self.exe is None:
            raise RuntimeError("no binary")
        return self.exe


def test_env_var_wins(monkeypatch, tmp_path, no_ffmpeg):
    env = _exe(tmp_path, "env-ffmpeg")
    monkeypatch.setenv("BVIDFE_FFMPEG", env)
    monkeypatch.setitem(mpl.rcParams, "animation.ffmpeg_path", _exe(tmp_path, "rc-ffmpeg"))
    monkeypatch.setattr(
        writer.shutil, "which", lambda name, *a, **k: "/opt/ffmpeg" if name == "ffmpeg" else None
    )
    assert find_ffmpeg() == env


def test_env_var_that_does_not_exist_raises(monkeypatch, tmp_path, no_ffmpeg):
    monkeypatch.setenv("BVIDFE_FFMPEG", str(tmp_path / "missing"))
    with pytest.raises(FFmpegNotFoundError, match="BVIDFE_FFMPEG"):
        find_ffmpeg()


def test_rcparams_path_second(monkeypatch, tmp_path, no_ffmpeg):
    rc = _exe(tmp_path, "rc-ffmpeg")
    monkeypatch.setitem(mpl.rcParams, "animation.ffmpeg_path", rc)
    monkeypatch.setattr(
        writer.shutil, "which", lambda name, *a, **k: "/opt/ffmpeg" if name == "ffmpeg" else None
    )
    assert find_ffmpeg() == rc


def test_rcparams_path_that_does_not_exist_is_skipped(monkeypatch, tmp_path, no_ffmpeg):
    monkeypatch.setitem(mpl.rcParams, "animation.ffmpeg_path", str(tmp_path / "gone"))
    monkeypatch.setattr(
        writer.shutil, "which", lambda name, *a, **k: "/opt/ffmpeg" if name == "ffmpeg" else None
    )
    assert find_ffmpeg() == "/opt/ffmpeg"


def test_path_third(monkeypatch, tmp_path, no_ffmpeg):
    monkeypatch.setattr(
        writer.shutil, "which", lambda name, *a, **k: "/opt/ffmpeg" if name == "ffmpeg" else None
    )
    monkeypatch.setitem(sys.modules, "imageio_ffmpeg", _FakeImageio(_exe(tmp_path, "bundled")))
    assert find_ffmpeg() == "/opt/ffmpeg"


def test_imageio_ffmpeg_last(monkeypatch, tmp_path, no_ffmpeg):
    bundled = _exe(tmp_path, "bundled")
    monkeypatch.setitem(sys.modules, "imageio_ffmpeg", _FakeImageio(bundled))
    assert find_ffmpeg() == bundled


def test_imageio_ffmpeg_without_binary(monkeypatch, no_ffmpeg):
    monkeypatch.setitem(sys.modules, "imageio_ffmpeg", _FakeImageio(None))
    assert find_ffmpeg() is None


def test_none_found_names_the_extra(no_ffmpeg):
    assert find_ffmpeg() is None
    with pytest.raises(FFmpegNotFoundError, match=r"bvidfe\[anim\]"):
        require_ffmpeg()
    assert resolve_format(AnimationSpec(format="auto")) == "png"
    assert resolve_format(AnimationSpec(format="gif")) == "gif"


def test_mp4_without_ffmpeg_raises(no_ffmpeg, tmp_path, sweep_timeline):
    from bvidfe.viz.anim import encode_timeline

    with pytest.raises(FFmpegNotFoundError):
        encode_timeline(sweep_timeline, tmp_path / "x.mp4", AnimationSpec(duration_s=1, fps=2))
    assert not (tmp_path / "x.mp4").exists()


def test_auto_without_ffmpeg_writes_pngs(no_ffmpeg, tmp_path, sweep_timeline):
    from bvidfe.viz.anim import encode_timeline

    spec = AnimationSpec(duration_s=1, fps=2, format="auto", width=640)
    with pytest.warns(FFmpegFallbackWarning, match="PNG sequence"):
        result = encode_timeline(sweep_timeline, tmp_path / "clip.mp4", spec)
    assert result.format == "png" and result.path == tmp_path / "clip_frames"
    files = sorted(os.listdir(result.path))
    assert files == ["frame_00000.png", "frame_00001.png"]
    assert result.size_bytes > 0


def _dot(fig, t):
    """A frame that differs from every other: nothing for Pillow to merge."""
    fig.clear()
    fig.add_axes((0, 0, 1, 1)).plot([t], [0.5], "o", markersize=60)
    fig.axes[0].set_xlim(-0.1, 1.1)
    fig.axes[0].set_axis_off()


@pytest.mark.parametrize("fmt", ["png", "gif"])
def test_savefig_bbox_tight_does_not_crop_the_frames(fmt, tmp_path, monkeypatch):
    from bvidfe.viz.anim.frame import new_figure

    monkeypatch.setitem(mpl.rcParams, "savefig.bbox", "tight")
    spec = AnimationSpec(format=fmt, duration_s=1, fps=2, width=640)
    result = encode(new_figure(spec), _dot, tmp_path / "clip", spec)
    first = result.path / "frame_00000.png" if fmt == "png" else result.path
    with Image.open(first) as im:
        assert im.size == (result.width, result.height) == (640, 360)
    assert mpl.rcParams["savefig.bbox"] == "tight"


def test_png_sequence_keeps_the_preview_stills(tmp_path, sweep_timeline):
    """Stills and a sequence in one folder: the render replaces the frames
    of an earlier, longer sequence and nothing else."""
    from bvidfe.viz.anim import encode_timeline, preview_frames

    folder = tmp_path / "frames"
    folder.mkdir()
    spec = AnimationSpec(duration_s=1, fps=2, format="png", width=320)
    preview_frames(sweep_timeline, spec=spec, out_dir=folder)
    stills = ["frame_t0.00.png", "frame_t0.50.png", "frame_t1.00.png"]
    assert sorted(os.listdir(folder)) == stills
    (folder / "frame_00007.png").write_bytes(b"old")
    result = encode_timeline(sweep_timeline, folder, spec)
    frames = ["frame_00000.png", "frame_00001.png"]
    assert sorted(os.listdir(folder)) == frames + stills
    assert result.size_bytes == sum((folder / f).stat().st_size for f in frames)


@pytest.mark.parametrize("fps", [12, 24, 30, 50])
def test_gif_plays_for_its_duration(fps, tmp_path):
    from bvidfe.viz.anim.frame import new_figure

    spec = AnimationSpec(format="gif", duration_s=2, fps=fps, width=160)
    encode(new_figure(spec), _dot, tmp_path / "clip.gif", spec)
    delays = []
    with Image.open(tmp_path / "clip.gif") as im:
        for k in range(im.n_frames):
            im.seek(k)
            delays.append(im.info["duration"])
    assert len(delays) == 2 * fps and sum(delays) == pytest.approx(2000, abs=5)
    assert min(delays) >= 20  # viewers slow a shorter delay down
    assert max(delays) - min(delays) <= 10


def test_gif_delays_do_not_drift():
    for fps in range(1, 51):
        ends = np.cumsum(gif_delays_ms(300, fps))
        assert np.abs(ends - 1000 * np.arange(1, 301) / fps).max() <= 5 + 1e-9


def test_output_paths(tmp_path):
    assert output_path(tmp_path / "a.mp4", "mp4") == tmp_path / "a.mp4"
    assert output_path(tmp_path / "a.mov", "mp4") == tmp_path / "a.mp4"
    assert output_path(tmp_path / "a.mp4", "gif") == tmp_path / "a.gif"
    assert output_path(tmp_path / "a.mp4", "png") == tmp_path / "a_frames"
    assert output_path(tmp_path / "frames", "png") == tmp_path / "frames"
