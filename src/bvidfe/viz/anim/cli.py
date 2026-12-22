"""``bvidfe-animate``: render the BVID-FE animations from the command line.

Six subcommands, ``energy-sweep``, ``damage-stack``, ``cai-ramp``, ``blister``,
``tier-comparison`` and ``biaxial-envelope``,
take the analysis options of ``bvidfe`` (``--material``, ``--layup``,
``--thickness``, ``--panel``, ``--energy`` or ``--cscan``, ...; ``cai-ramp``
also the fe3d mesh options ``--in-plane-size`` and ``--elements-per-ply``)
and the output options (``--out``, ``--format``, ``--fps``, ``--duration``,
``--width`` / ``--height``, ``--preview``).

Examples::

    bvidfe-animate energy-sweep --material IM7/8552 --layup 0,45,-45,90,0,45,-45,90 \\
        --thickness 0.152 --panel 150x100 --energy-max 30 --out damage.mp4
    bvidfe-animate damage-stack --material IM7/8552 --layup 0,45,-45,90,90,-45,45,0 \\
        --thickness 0.152 --panel 150x100 --energy 20 --preview --out stack.png
    bvidfe-animate cai-ramp --material IM7/8552 --layup 0,45,-45,90,90,-45,45,0 \\
        --thickness 0.152 --panel 150x100 --energy 20 --in-plane-size 5 --out ramp.mp4
    bvidfe-animate blister --material IM7/8552 --layup 0,45,-45,90,90,-45,45,0 \\
        --thickness 0.152 --panel 150x100 --energy 20 --out blister.mp4
    bvidfe-animate biaxial-envelope --material IM7/8552 --layup 0,45,-45,90,90,-45,45,0 \\
        --thickness 0.152 --panel 150x100 --energy 20 --out envelope.mp4
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path
from typing import List, Optional, Sequence

import bvidfe
from bvidfe.cli import (
    _HelpFormatter,
    _add_config_arguments,
    _check_config_args,
    _config_from_args,
    _positive_float,
    _positive_int,
)
from bvidfe.viz.anim.spec import AnimationSpec

PROG = "bvidfe-animate"
_SUBCOMMANDS = (
    "energy-sweep",
    "damage-stack",
    "cai-ramp",
    "blister",
    "tier-comparison",
    "biaxial-envelope",
)


def _non_negative(spec: str) -> float:
    try:
        v = float(spec)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(f"expected a number (got {spec!r})") from exc
    if not math.isfinite(v) or v < 0:
        raise argparse.ArgumentTypeError(f"must be finite and >= 0 (got {v})")
    return v


def _add_output_arguments(p: argparse.ArgumentParser, default_out: str) -> None:
    g = p.add_argument_group("output")
    g.add_argument(
        "--out",
        default=default_out,
        metavar="PATH",
        help="Output file. A PNG sequence goes into a directory: PATH without "
        "its suffix plus '_frames' (or PATH itself when it has no suffix). With "
        "--preview, the stills are PATH's stem plus '_t0.00.png' ...",
    )
    g.add_argument(
        "--format",
        choices=("mp4", "gif", "png", "auto"),
        default="mp4",
        help="mp4 (H.264, needs ffmpeg), gif (a reduced-size preview), png "
        "(one file per frame) or auto (mp4 if ffmpeg is found, else png)",
    )
    g.add_argument(
        "--fps", type=_positive_int, help="Frames per second (default: 30; 12 for gif, at most 50)"
    )
    g.add_argument(
        "--duration",
        type=_positive_float,
        default=10.0,
        metavar="S",
        help="Clip length in seconds",
    )
    g.add_argument(
        "--width",
        type=_positive_int,
        help="Frame width in px, 16:9 with --height (default: 1920; 640 for gif)",
    )
    g.add_argument(
        "--height",
        type=_positive_int,
        help="Frame height in px (default: 1080; 360 for gif)",
    )
    g.add_argument(
        "--preview",
        action="store_true",
        help="Render three stills (t = 0, 0.5 and 1) as PNG instead of the clip",
    )


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog=PROG,
        description="Render BVID-FE animations (1920 x 1080 MP4 by default). Every frame "
        "carries the citation of BVID-FE.",
        formatter_class=_HelpFormatter,
    )
    p.add_argument("--version", action="version", version=f"{PROG} {bvidfe.__version__}")
    sub = p.add_subparsers(dest="scene", metavar="SCENE")
    sub.required = True
    es = sub.add_parser(
        "energy-sweep",
        help="Damage growing with impact energy, with area, dent and knockdown curves",
        description="The delaminations (plan view), damage area, dent depth and "
        "knockdown as the impact energy rises: one analysis per keyframe energy "
        "(empirical or semi_analytical tier).",
        formatter_class=_HelpFormatter,
    )
    _add_config_arguments(es, mesh=False)
    g = es.add_argument_group("energy sweep")
    g.add_argument(
        "--energy-min",
        type=_non_negative,
        metavar="J",
        help="First keyframe energy in J (default: 0.8 x the onset energy)",
    )
    g.add_argument(
        "--energy-max",
        type=_positive_float,
        metavar="J",
        help="Last keyframe energy in J (default: --energy, or 4 x the onset energy "
        "when --energy is not more than 5%% above the onset)",
    )
    g.add_argument(
        "--n-energies",
        type=_positive_int,
        metavar="N",
        help="Number of keyframe energies (default: 60 empirical, 40 semi_analytical)",
    )
    _add_output_arguments(es, "energy_sweep.mp4")
    es.set_defaults(subparser=es)
    ds = sub.add_parser(
        "damage-stack",
        help="Exploded 3D stack of the delaminations, camera orbiting",
        description="The delaminations through the thickness as an exploded stack "
        "of plies, the camera orbiting 360 deg; damage from the impact model "
        "(--energy) or a C-scan (--cscan).",
        formatter_class=_HelpFormatter,
    )
    _add_config_arguments(ds, tier=False, mesh=False)
    ds.add_argument(
        "--no-intro",
        action="store_true",
        help="Leave out the plies dropping into place, for a loopable orbit",
    )
    _add_output_arguments(ds, "damage_stack.mp4")
    ds.set_defaults(subparser=ds)
    cr = sub.add_parser(
        "cai-ramp",
        help="fe3d load ramp to failure, elements coloured by their load ratio",
        description="The fe3d load ramp of the damaged panel to its residual "
        "strength: the panel in 3D, cut open through the first element to fail, "
        "each element coloured by its load ratio to local failure, beside the "
        "stress against end shortening. Two fe3d solves (four for a biaxial "
        "load), always fe3d whatever the analysis tier; linear elastic to "
        "first-ply failure.",
        formatter_class=_HelpFormatter,
    )
    _add_config_arguments(cr, tier=False)
    cr.add_argument(
        "--pointwise",
        action="store_true",
        help="Colour by each element's lowest Gauss point instead of the "
        "disk-averaged check that sets first-ply failure (it can exceed 1 first)",
    )
    _add_output_arguments(cr, "cai_ramp.mp4")
    cr.set_defaults(subparser=cr)
    bl = sub.add_parser(
        "blister",
        help="The film over a delamination buckling into a blister, until it grows",
        description="The thinner sublaminate over the weakest delamination, a "
        "film clamped along the delamination front, as the load rises: flat, "
        "then buckled into a blister whose energy release rate climbs to the "
        "toughness G_c, where the delamination grows. semi_analytical's "
        "post-buckled film whatever the analysis tier; about 270 solved states.",
        formatter_class=_HelpFormatter,
    )
    _add_config_arguments(bl, tier=False, mesh=False)
    bl.add_argument(
        "--interface",
        type=_non_negative_int,
        metavar="N",
        help="Delaminated interface to show (default: the weakest, whose growth "
        "stress is lowest)",
    )
    _add_output_arguments(bl, "blister.mp4")
    bl.set_defaults(subparser=bl)
    tc = sub.add_parser(
        "tier-comparison",
        help="Residual strength against energy by tier, and the mechanism that sets it",
        description="The residual strength against the impact energy, mechanism by "
        "mechanism: the empirical bound (Soutis in compression), the stress at which "
        "the weakest delamination grows, and optionally fe3d at a few energies; then "
        "semi_analytical as the lower of the first two, with the energies at which "
        "the governing mechanism changes and the barely visible range (damaged, the "
        "dent below 0.30 mm). An empirical run and a growth solve per energy; the "
        "tier is not an option. The fe3d mesh options apply to --fe3d-points.",
        formatter_class=_HelpFormatter,
    )
    _add_config_arguments(tc, tier=False)
    g = tc.add_argument_group("tier comparison")
    g.add_argument(
        "--energy-max",
        type=_positive_float,
        metavar="J",
        help="Last keyframe energy in J (default: --energy, or 4 x the onset energy "
        "when --energy is not more than 5%% above the onset)",
    )
    g.add_argument(
        "--n-energies",
        type=_positive_int,
        metavar="N",
        help="Number of keyframe energies, from half the onset energy (default: 32)",
    )
    g.add_argument(
        "--fe3d-points",
        type=_non_negative_int,
        default=0,
        metavar="N",
        help="Add fe3d at N energies (energy-max x k / N; two fe3d solves each, "
        "about 9 s on a 16-ply panel at 5 mm); at most 8",
    )
    _add_output_arguments(tc, "tier_comparison.mp4")
    tc.set_defaults(subparser=tc)
    be = sub.add_parser(
        "biaxial-envelope",
        help="Biaxial failure envelope, pristine and damaged (experimental)",
        description="The biaxial failure envelope in the (sigma_x, sigma_y) plane, "
        "traced by a load ray sigma_y / sigma_x from -1 to 1: the tension half, "
        "then the compression half, the pristine laminate's and the damaged "
        "panel's for each tier. Experimental and not validated: no biaxial "
        "residual-strength data exist. One analysis per ratio, tier and half; "
        "--loading and --transverse-stress-ratio are not read (the clip sweeps "
        "both).",
        formatter_class=_HelpFormatter,
    )
    _add_config_arguments(be, tier=False, mesh=False)
    g = be.add_argument_group("biaxial envelope")
    g.add_argument(
        "--tiers",
        type=_envelope_tiers,
        default=None,
        metavar="LIST",
        help="Comma-separated tiers to trace: empirical, semi_analytical or both "
        "(default: both; the semi_analytical compression half solves a biaxial "
        "growth per ratio, about 30 s at 21 ratios)",
    )
    g.add_argument(
        "--n-ratios",
        type=_positive_int,
        default=None,
        metavar="N",
        help="Number of load ratios per half, from -1 to 1, at least 3 (default: 21)",
    )
    _add_output_arguments(be, "biaxial_envelope.mp4")
    be.set_defaults(subparser=be)
    return p


def _envelope_tiers(spec: str) -> List[str]:
    from bvidfe.viz.anim.scenes.biaxial_envelope import SUPPORTED_TIERS

    tiers = [s.strip() for s in spec.split(",") if s.strip()]
    bad = [s for s in tiers if s not in SUPPORTED_TIERS]
    if not tiers or bad:
        raise argparse.ArgumentTypeError(
            f"expected some of {', '.join(SUPPORTED_TIERS)}, comma-separated (got {spec!r}); "
            "fe3d would solve four finite-element models per ratio"
        )
    return list(dict.fromkeys(tiers))


def _non_negative_int(spec: str) -> int:
    try:
        v = int(spec)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(f"expected an integer (got {spec!r})") from exc
    if v < 0:
        raise argparse.ArgumentTypeError(f"must be >= 0 (got {v})")
    return v


def _spec(parser: argparse.ArgumentParser, args: argparse.Namespace) -> AnimationSpec:
    try:
        return AnimationSpec(
            width=args.width,
            height=args.height,
            fps=args.fps,
            duration_s=args.duration,
            format=args.format,
        )
    except ValueError as exc:
        parser.error(str(exc))


def _progress(i: int, n: int) -> None:
    step = max(1, n // 10)
    if i == n or i % step == 0:
        sys.stderr.write(f"\r{PROG}: frame {i}/{n}")
        if i == n:
            sys.stderr.write("\n")
        sys.stderr.flush()


def energy_sweep_tiers() -> tuple:
    from bvidfe.viz.anim.scenes.energy_sweep import SUPPORTED_TIERS

    return SUPPORTED_TIERS


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)
    sub: argparse.ArgumentParser = args.subparser
    if args.scene == "energy-sweep":
        if args.cscan is not None:
            sub.error("--cscan has no impact energy to sweep; use damage-stack for a C-scan")
        if args.energy is None:
            if args.energy_max is None:
                sub.error("give --energy or --energy-max (the last energy of the sweep)")
            args.energy = args.energy_max
        if len(args.tier) > 1:
            sub.error("--tier takes one tier for an animation")
        if args.tier[0] not in energy_sweep_tiers():
            sub.error(
                f"--tier {args.tier[0]}: the energy sweep runs one analysis per keyframe "
                f"energy; use {' or '.join(energy_sweep_tiers())}"
            )
    if args.scene == "cai-ramp":
        args.tier = ["fe3d"]  # the ramp is fe3d's; the mesh options apply
    if args.scene == "blister":
        args.tier = ["semi_analytical"]  # the film is semi_analytical's
    if args.scene == "tier-comparison":
        if args.cscan is not None:
            sub.error("--cscan has no impact energy to sweep; give --energy or --energy-max")
        if args.energy is None:
            if args.energy_max is None:
                sub.error("give --energy or --energy-max (the last energy of the sweep)")
            args.energy = args.energy_max
        args.tier = ["fe3d"]  # the mesh options apply to --fe3d-points
    _check_config_args(sub, args)
    spec = _spec(sub, args)
    cfg = _config_from_args(sub, args)

    from bvidfe.viz.anim import encode_timeline, preview_frames
    from bvidfe.analysis.fe_tier import FE3DSizeError
    from bvidfe.viz.anim.scenes import (
        biaxial_envelope,
        blister,
        cai_ramp,
        damage_stack,
        energy_sweep,
        tier_comparison,
    )
    from bvidfe.viz.anim.timeline import Timeline

    tl: Timeline
    try:
        if args.scene == "energy-sweep":
            tl = energy_sweep.build_timeline(
                cfg,
                energy_min=args.energy_min,
                energy_max=args.energy_max,
                n_energies=args.n_energies,
            )
        elif args.scene == "damage-stack":
            tl = damage_stack.build_timeline(cfg, intro=not args.no_intro)
        elif args.scene == "blister":
            tl = blister.build_timeline(cfg, args.interface)
        elif args.scene == "biaxial-envelope":
            tl = biaxial_envelope.build_timeline(
                cfg,
                args.tiers or biaxial_envelope.SUPPORTED_TIERS,
                n_ratios=args.n_ratios or biaxial_envelope.DEFAULT_N_RATIOS,
            )
        elif args.scene == "tier-comparison":
            if args.energy_max is None:
                assert cfg.impact is not None  # --cscan is refused above
                last = tier_comparison.default_energy_max(cfg)
                if last != cfg.impact.energy_J:
                    sys.stderr.write(
                        f"{PROG}: note: --energy {cfg.impact.energy_J:g} J is not more than 5% "
                        f"above the onset energy; the sweep ends at 4 x the onset, {last:.3g} J "
                        "(give --energy-max to choose)\n"
                    )
            tl = tier_comparison.build_timeline(
                cfg,
                energy_max=args.energy_max,
                n_energies=args.n_energies or tier_comparison.DEFAULT_N_ENERGIES,
                fe3d_points=args.fe3d_points,
            )
        else:
            tl = cai_ramp.build_timeline(cfg, ratio="pointwise" if args.pointwise else "averaged")
    except (ValueError, FE3DSizeError) as exc:
        sys.stderr.write(f"{PROG}: error: {exc}\n")
        return 1

    out = Path(args.out)
    if args.preview:
        times = (0.0, 0.5, 1.0)
        directory = out.parent
        preview_frames(tl, times, spec, out_dir=directory, stem=out.stem)
        paths: List[Path] = [directory / f"{out.stem}_t{t:.2f}.png" for t in times]
        for p in paths:
            print(p)
        return 0
    from bvidfe.viz.anim.writer import FFmpegNotFoundError

    try:
        result = encode_timeline(tl, out, spec, progress=_progress)
    except FFmpegNotFoundError as exc:
        sys.stderr.write(f"{PROG}: error: {exc}\n")
        return 1
    size_mb = result.size_bytes / 1e6
    sys.stderr.write(
        f"{PROG}: wrote {result.path} ({result.format}, {result.width} x {result.height}, "
        f"{result.n_frames} frames at {result.fps} fps, {size_mb:.1f} MB) in "
        f"{result.elapsed_s:.1f} s\n"
    )
    print(result.path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
