# Animations

BVID-FE renders 1920 × 1080 videos of the damage it predicts, for talks,
reports and teaching. Six scenes are available:

- **Energy sweep**: the delaminations of every interface growing as the
  impact energy rises, beside the damage area, the dent depth and the
  knockdown against energy.
- **Damage stack**: the delaminations through the thickness, as an exploded
  3D stack of plies with the camera orbiting it.
- **fe3d load ramp**: the damaged panel loaded to its residual strength in
  the fe3d model, each element coloured by how close it is to failing,
  until the first ply fails.
- **Delamination blister**: the thin film over the weakest delamination,
  flat, then buckled into a blister as the load rises, until it releases
  enough energy for the delamination to grow.
- **Tier comparison**: the residual strength against the impact energy,
  mechanism by mechanism and tier by tier, with the energies at which the
  governing mechanism changes and the range in which the damage is barely
  visible.
- **Biaxial envelope** (experimental): the failure stress in the
  (σx, σy) plane, pristine and damaged, traced by a load ray σy/σx from
  −1 to 1, first in tension, then in compression.

Each is rendered by the `bvidfe-animate` command, from Python, or in the
Streamlit app's **Animate** tab. The
default output is an MP4 (H.264, `yuv420p`, 30 fps, CRF 18, `+faststart`),
which plays in PowerPoint, browsers, Teams and GitHub. A PNG sequence and a
reduced-size GIF preview are also available.

Every frame carries the citation of BVID-FE and its version in the footer.
If you show or publish an animation, please also cite the software (see
[Citation](#citation)).

## Install

MP4 output needs an ffmpeg executable. The `anim` extra installs one
(through `imageio-ffmpeg`, a bundled ffmpeg binary):

```bash
pip install "bvidfe[anim] @ git+https://github.com/elhajjar1/BVID-FE.git"
```

BVID-FE looks for ffmpeg in this order:

1. the `BVIDFE_FFMPEG` environment variable (an error if it names no
   executable);
2. matplotlib's `rcParams["animation.ffmpeg_path"]`, when it is set to a
   path that exists;
3. `ffmpeg` on `PATH`;
4. the binary of `imageio-ffmpeg` (the `anim` extra).

Without ffmpeg, `--format mp4` stops with an error that names the extra,
and `--format auto` writes a PNG sequence instead, with a warning. GIF and
PNG output need no ffmpeg.

## Energy sweep

<video src="../animations/energy_sweep.mp4" controls autoplay loop muted playsinline width="100%">
  Energy sweep preview (MP4): docs/animations/energy_sweep.mp4
</video>

*Preview: 1920 × 1080, 30 fps, 10 s, 0.7 MB (full screen shows every pixel).
The MP4 the command writes is about 1.9 MB.*

```bash
bvidfe-animate energy-sweep --material IM7/8552 \
    --layup 0,45,-45,90,0,45,-45,90,0,45,-45,90,0,45,-45,90 \
    --thickness 0.152 --panel 150x100 --energy-max 40 --out energy_sweep.mp4
```

The preview above is that MP4, re-encoded smaller for the web with
`ffmpeg -i energy_sweep.mp4 -c:v libx264 -crf 26 -preset veryslow -tune animation -pix_fmt yuv420p -movflags +faststart -an docs/animations/energy_sweep.mp4`.

What the frame shows:

- **Left**: the plan view of the panel from the impact face. Each
  interface's delamination ellipse is drawn in its own colour, with a line
  style as well beyond the third interface. An interface that has not yet
  delaminated is muted in the key. When the impact was applied on a window
  (`AnalysisConfig.impact_panel`), its outline is drawn. When even the
  largest damage is small on the panel, the view zooms in on it, and the
  title says so.
- **Right**: the projected damage area, the dent depth and the knockdown
  (CAI or TAI) against energy. The curve up to the current energy is solid,
  the rest faint, and a marker follows the energy. The dent panel has the
  0.30 mm detectability threshold (`BVID_DENT_THRESHOLD_MM`) and says
  "now visible" once the dent reaches it. Where the predicted dent is only
  a lower bound (`AnalysisResults.dent_basis`: past the fibre-failure knee
  of a material with no measured dent there), it shows "≥" before the
  depth and "a lower bound: the dent may be visible" instead of "below
  the threshold". In the preview that is from 13.8 J.
- **Top**: the material, layup, impactor and panel, the current energy and
  the model tier.

The sweep runs one `BvidAnalysis` per keyframe energy: by default 60
(`empirical`) or 40 (`semi_analytical`) energies from 0.8 × the onset
energy to `--energy-max` (or `--energy`; when that is not more than 5%
above the onset, 4 × the onset energy), plus the onset energy itself and
an energy just past it. The damage area steps there from zero to several
hundred mm² (317 on the preview), so the clip shows the step, not a
growth through it.
`--energy-min`, `--energy-max` and `--n-energies` change the grid. The clip
holds at the first energy, sweeps to the last and holds there. The `fe3d`
tier is refused: it would solve two finite-element models per energy.

## Damage stack

<video src="../animations/damage_stack.mp4" controls autoplay loop muted playsinline width="100%">
  Damage stack preview (MP4): docs/animations/damage_stack.mp4
</video>

*Preview: 1920 × 1080, 30 fps, 10 s, 1.7 MB. The MP4 the command writes is
about 4.5 MB.*

```bash
bvidfe-animate damage-stack --material IM7/8552 \
    --layup 0,45,-45,90,0,45,-45,90,0,45,-45,90,0,45,-45,90 \
    --thickness 0.152 --panel 150x100 --energy 30 --out damage_stack.mp4
```

The preview above is that MP4, re-encoded smaller for the web with
`ffmpeg -i damage_stack.mp4 -c:v libx264 -crf 26 -preset veryslow -tune animation -pix_fmt yuv420p -movflags +faststart -an docs/animations/damage_stack.mp4`.

What the frame shows:

- Every ply as a sheet, the impact face (ply 0) on top. The delamination at
  each interface lies between its two plies, filled in its interface colour
  (the colours of the energy sweep). It elongates along the fibres of the
  ply below it, so the stack shows the helix that the plan view hides.
- Short lines in each ply's fibre direction, on the corner of the ply
  farthest from the camera, where they do not cover the delaminations.
  Stacked, these corners read as the stacking sequence.
- The impactor above the dent on the impact face.
- On the right, the damage area, dent depth, onset energy and each
  interface's ellipse size. A dent that is only a lower bound is labelled
  so and shown with "≥" (the preview's 30 J is past IM7/8552's dent knee).

The intro drops the plies into place one by one, from the back face up;
then the camera orbits 360°. `--no-intro` leaves the intro out, for an orbit
that loops. With `--cscan FILE` the stack shows a measured damage state
instead of the impact model's (a C-scan has no impactor, so none is drawn).
Its dent is drawn at the centre the delaminations share; when they have
several, or there is none, the frame says that the dent is not drawn. A
fibre-break core is drawn on the back face where fe3d places it: at every
delamination's centre, or at the panel's when there is none.

## fe3d load ramp

<video src="../animations/cai_ramp.mp4" controls autoplay loop muted playsinline width="100%">
  fe3d load ramp preview (MP4): docs/animations/cai_ramp.mp4
</video>

*Preview: 1920 × 1080, 30 fps, 10 s, 0.7 MB. The MP4 the command writes is
about 1.5 MB.*

```bash
bvidfe-animate cai-ramp --material IM7/8552 \
    --layup 0,45,-45,90,0,45,-45,90,0,45,-45,90,0,45,-45,90 \
    --thickness 0.152 --panel 150x100 --energy 20 --in-plane-size 5 \
    --out cai_ramp.mp4
```

The preview above is that MP4, re-encoded smaller for the web with
`ffmpeg -i cai_ramp.mp4 -c:v libx264 -crf 26 -preset veryslow -tune animation -pix_fmt yuv420p -movflags +faststart -an docs/animations/cai_ramp.mp4`.
The render takes about 1.5 min on one core: about 12 s for the two fe3d
solves, then 0.25 s per frame.

The load on the damaged panel rises from zero to its residual strength,
and each element of the fe3d mesh is coloured by its **load ratio to local
failure**, λ / c_e: the applied load over the load at which that element
fails. The first element to reach 1 is where fe3d puts first-ply failure.
`--tier` is not an option: the ramp is always fe3d's, on the mesh of
`--in-plane-size` and `--elements-per-ply` (default 5 mm, one element per
ply). It works for CAI and TAI (`--loading tension`), for an impact or a
C-scan, and for a biaxial load.

What the frame shows:

- **Left, in 3D**: the damaged panel, impact face up, cut open along the
  load through the first element to fail. Only the faces the camera sees
  are drawn (the impact face, the cut face and one end of the block that
  is kept), so the drawing cannot put a face in front of one it is
  behind; the cut face shows every ply. The displacement and the
  thickness are exaggerated, both factors printed under the view. The
  outline on the impact face is the delamination footprint (the union of
  every interface's ellipse: fe3d's damage zone). The first element to
  fail is outlined, in red once it fails, with its ply and angle.
- **Left, below**: top views of the highest ratio through the thickness,
  of the damaged panel and of the undamaged one at the same applied
  stress (it stays far from 1), the footprint and the cut on the first.
  A top view has no depth to sort, so it is the check on the 3D view.
- **Right**: the stress against the end shortening (or extension in TAI)
  of both panels, with the first-ply-failure point; the highest ratio of
  each panel against 1; the residual strength, knockdown, pristine
  strength and governing channel of the fe3d result.
- **Top**: the applied stress, rising frame by frame.

The clip holds unloaded briefly, ramps the stress (eased) and holds 1.5 s
at the end. When **delamination growth governs** (its closed-form stress is
below first-ply failure, as `bvidfe` decides), the ramp ends at the growth
stress and says so: the growth has no FE field, so no element reaches 1,
and the first-ply-failure point is marked "not reached".

`--pointwise` colours by each element's lowest Gauss point instead of the
disk-averaged check that sets first-ply failure; that ratio can pass 1
before the end of the ramp.

The 3D view draws at most 12,000 faces (`cai_ramp.MAX_FACES`; a
150 × 100 mm, 16-ply panel draws about 1,100 at 5 mm and 2,800 at 2.5 mm);
a finer mesh is refused before solving, with the fe3d size cap
(`BVIDFE_FE3D_MAX_DOF`) as for `bvidfe`. Frame time hardly depends on the
mesh: 0.26 s at 5 and at 2.5 mm, 0.30 s at 5,200 faces.

## Delamination blister

<video src="../animations/blister.mp4" controls autoplay loop muted playsinline width="100%">
  Delamination blister preview (MP4): docs/animations/blister.mp4
</video>

*Preview: 1920 × 1080, 30 fps, 10 s, 0.6 MB. The MP4 the command writes is
about 1.6 MB.*

```bash
bvidfe-animate blister --material IM7/8552 \
    --layup 0,45,-45,90,0,45,-45,90,0,45,-45,90,0,45,-45,90 \
    --thickness 0.152 --panel 150x100 --energy 20 --out blister.mp4
```

The preview above is that MP4, re-encoded smaller for the web with
`ffmpeg -i blister.mp4 -c:v libx264 -crf 26 -preset veryslow -tune animation -pix_fmt yuv420p -movflags +faststart -an docs/animations/blister.mp4`.
The model part takes about 5 s, then about 0.3 s per frame.

In compression the `semi_analytical` tier lets a delamination grow when
the thinner sublaminate over it, buckled into a blister, releases the
delamination toughness `G_c` (see [Physics models](physics_models.md#semi-analytical-tier)). The
clip loads the panel from zero to that growth stress, and marks on the way
the stress at which the first point of the delamination's front can grow
([first growth](physics_models.md#first-growth-of-a-delamination)). It shows the
weakest delamination, the one whose growth stress is lowest and which
`bvidfe` reports; `--interface N` shows another delaminated interface.
The film is always `semi_analytical`'s, so `--tier` is not an option. It
works for an impact or a C-scan, and for a biaxial load. Under uniaxial
tension no film is compressed, so the command stops with an error that
says so.

What the frame shows:

- **Left, in 3D**: the film over the delamination on the flat laminate
  face, the camera turning slowly. Its height is exaggerated by the
  printed factor; the plan is to scale. The colour is the height, light
  where the film is flat. The dashed outline is the delamination front,
  where the film stays clamped; the part the blister hides is not drawn.
  Past first growth, red dots mark the points of it that grow first (one
  may be hidden behind the blister). It turns red when the whole front
  grows. A film on the back face is
  seen from behind, where an ellipse at 30° appears at −30°; the title
  says so.
- **Left, below**: a section through the centre along the axis that
  grows: the film lifting off the rest of the laminate, at true scale
  unless the axis label says otherwise.
- **Right**: the energy release rates for growing the major axis (`G_a`)
  and the minor axis (`G_b`), and the largest over every direction, which
  sets the growth, against `G_c`, the blister's peak height
  against the film thickness, and the film and the tier's results: the
  buckling, first-growth and growth stresses, and the residual strength with the bound
  that sets it.
- **Top**: the laminate stress |σx|, rising frame by frame, and the
  interface.

The clip holds unloaded briefly, rises to the buckling stress with the
film flat, then follows the buckled film to the growth stress (eased) and
holds 1.5 s there, the front in red. Each frame draws one of about 270
solved states of the film, with no interpolation between them.

Where another bound is lower than the growth stress (the Soutis bound,
on every measured coupon), the frames past it say that the panel fails
there first; the blister is the model's all the same.

## Tier comparison

<video src="../animations/tier_comparison.mp4" controls autoplay loop muted playsinline width="100%">
  Tier comparison preview (MP4): docs/animations/tier_comparison.mp4
</video>

*Preview: 1920 × 1080, 30 fps, 10 s, 0.3 MB. The MP4 the command writes is
about 0.6 MB.*

```bash
bvidfe-animate tier-comparison --material AS4/3501-6 \
    --layup 0,45,-45,90,90,-45,45,0 \
    --thickness 0.152 --panel 150x100 --energy 30 --fe3d-points 4 \
    --out tier_comparison.mp4
```

The preview above is that MP4, re-encoded smaller for the web with
`ffmpeg -i tier_comparison.mp4 -c:v libx264 -crf 26 -preset veryslow -tune animation -pix_fmt yuv420p -movflags +faststart -an docs/animations/tier_comparison.mp4`.
The model part takes about 50 s for the closed-form tiers on this 8-ply
panel, whose films snap from one shape to another (20 s on the 16-ply one), plus about 4 s per fe3d point at 5 mm
(9 s on the 16-ply panel).

The three tiers bound the residual strength by different mechanisms:

- `empirical`: the Soutis bound on the projected damage area (in
  tension, the fibre-damage hole, from the damage width across the load);
- `semi_analytical`: the lower of that bound and the stress at which the
  weakest delamination grows (the buckled film reaching `G_c`, see
  [Delamination blister](#delamination-blister));
- `fe3d`: the lower of first-ply failure in the 3D model and the same
  growth stress.

The clip draws them against the impact energy in that order: the
empirical bound, the growth stress, the fe3d points (with
`--fe3d-points N`, at the energies `energy-max × k / N`), then the
`semi_analytical` tier as the lower of the first two. On this panel, of a
material with a low interlaminar toughness, delamination growth governs
from the onset (0.64 J) to 7.2 J and the Soutis bound from there on. On
IM7/8552, which is tougher, growth governs the same panel only up to
0.92 J, from an onset of 0.84 J, and on the 16-ply `[0/45/-45/90]4` the
Soutis bound governs at every energy, so `semi_analytical` equals
`empirical` there.

What the frame shows:

- **Left**: the residual strength (MPa, knockdown on the right axis)
  against the impact energy, the pristine strength dashed. The grey band
  is the *barely visible* range: damaged, the dent still below the 0.30 mm
  detectability threshold (`BVID_DENT_THRESHOLD_MM`) and not a mere lower
  bound. It ends at the dotted line, labelled with what ends it: the dent
  reaching the threshold, as in the preview (2.6 J), or the energy from
  which the predicted dent is only a lower bound (`dent_floor_J`; 4.9 J
  for this panel in IM7/8552). The
  dashed vertical lines are the crossovers, where the governing mechanism
  changes.
- **Below the plot**: what sets the `semi_analytical` strength, energy by
  energy.
- **Right**: at the frame's energy, the damage area and dent, each
  mechanism's strength, and each tier's residual strength with the
  mechanism that sets it.

The keyframes are one `empirical` run and one growth solve per energy:
`--n-energies` (default 32) from half the onset energy to `--energy-max`
(default `--energy`; when that is not more than 5% above the onset, there
is little damage to compare, so 4 × the onset energy, and the command
says so), plus the onset, an energy just past it (the damage area steps
there), a few more above it (up to 2.5 ×, where growth mostly governs, if
it does) and the energies solved to find
each crossover.
fe3d points that would all fall at or below the onset are refused with an
error, not left out silently. `semi_analytical` is exactly the lower of
the two, as `run()` computes it. The crossovers and the energy at which
the dent reaches the threshold are refined by bisection, so every number
printed is a model output. A crossover is looked for between neighbouring
energies (from the onset on) that different mechanisms govern, so two
crossovers inside one step are missed. A C-scan has no energy to sweep; the fe3d mesh options apply to the fe3d points.

## Biaxial envelope

<video src="../animations/biaxial_envelope.mp4" controls autoplay loop muted playsinline width="100%">
  Biaxial envelope preview (MP4): docs/animations/biaxial_envelope.mp4
</video>

*Preview: 1920 × 1080, 30 fps, 10 s, 0.3 MB. The MP4 the command writes is
about 0.5 MB.*

```bash
bvidfe-animate biaxial-envelope --material IM7/8552 \
    --layup 0,45,-45,90,0,45,-45,90,0,45,-45,90,0,45,-45,90 \
    --thickness 0.152 --panel 150x100 --energy 20 \
    --out biaxial_envelope.mp4
```

The preview above is that MP4, re-encoded smaller for the web with
`ffmpeg -i biaxial_envelope.mp4 -c:v libx264 -crf 26 -preset veryslow -tune animation -pix_fmt yuv420p -movflags +faststart -an docs/animations/biaxial_envelope.mp4`.

**Experimental, not validated.** No biaxial residual-strength data
exist to check this against, and every frame says so. In tension the
residual strength is TAI, which is fitted to tests on one material.

A load ray σy/σx = β turns counterclockwise through the (σx, σy) plane:
the tension half (σx > 0, β from −1 to 1), then the compression half
(σx < 0, β from −1 to 1). Along each ray the clip draws the failure
points of `sweep_transverse_ratios`:

- **pristine** (dashed): the undamaged laminate's, the same for every
  tier;
- **damaged**, one curve per tier (`--tiers`, default `empirical` and
  `semi_analytical`; fe3d would solve four finite-element models per
  ratio).

The grey sectors, where |σy| > |σx|, are outside the ratio range the
model takes (β in [−1, 1]); the ray crosses them without data. Beside the
plot, the frame prints the ray's β and, for the pristine laminate and
each tier, σx, σy and the knockdown, with a note where the tiers differ.
On this 16-ply panel at 20 J they agree on every ray but one:
`semi_analytical` is lower at equibiaxial compression (0.357 at β = 1,
against 0.367), where the delamination grows first. In tension the hole
grown by the 20 J impact governs every ray (0.20 at β = −1, 0.26 at 0);
at `E / h^1.5` = 5.3 it is just above the tested range, and the notes
say so.

The keyframes are `--n-ratios` load ratios per half (default 21), one
analysis per ratio, tier and half: 84 by default, about 50 s on this
panel, most of it the `semi_analytical` compression half (a biaxial
growth solve per ratio). Between two rays only the traced curve is
interpolated; every number printed is the nearest ray's.
`--loading` and `--transverse-stress-ratio` are not read, since the
clip sweeps both. A C-scan (`--cscan`) works as well.

## Validation build-up (repository tool)

<video src="../animations/validation.mp4" controls autoplay loop muted playsinline width="100%">
  Validation build-up preview (MP4): docs/animations/validation.mp4
</video>

*Preview: 1920 × 1080, 30 fps, 14 s, 0.3 MB.*

For talks, a clip of the validation: predicted against measured residual
strength, one measured dataset at a time, with the 1:1 line and the ±15%
band. A table beside it fills in with each dataset's number of cases and
mean absolute error, then the fe3d points join as open markers. It is a
script in the repository, not part of the package, because the datasets
ship with the repository:

```bash
python validation/animate_validation.py --out validation.mp4
```

It reads the per-coupon CSV of `validation/plot_validation.py`
(`docs/validation_plots/validation_points.csv`, or `--points`), so its
numbers are that run's, the ones in `validation/README.md`. The frames
carry the same caveats: the gated MAEs are in-sample (`soutis_k_s` is
fitted to the two gated datasets), fe3d is qualitative, and Portanova's
TAI set is in-sample too (the growth of the TAI hole is fitted to it).

## In the app

The Streamlit app's **Animate** tab renders the same six scenes from the
sidebar's configuration, at 1080p:

1. Pick the scene: *Damage vs impact energy* (Impact event mode; the tab
   picks `empirical` or `semi_analytical` for the sweep), *Exploded
   delamination stack* (impact or C-scan) or *fe3d load ramp to first-ply
   failure* (the sidebar config solved with fe3d, on the sidebar's fe3d
   mesh when the tier is fe3d and the 5 mm default otherwise; the same
   mesh cap as an fe3d run), *Delamination blister, buckling to growth*
   (the weakest delamination of the sidebar config; compression, or a
   biaxial load that compresses a film) or *Strength by tier, and the
   mechanism that sets it* (Impact event mode, from half the onset energy
   to the sidebar's energy, or 4 × the onset when that energy is not more
   than 5% above it; **Add fe3d at 4 energies** adds fe3d, about
   35 s on a 16-ply panel, under the fe3d mesh cap) or *Biaxial failure
   envelope (experimental)* (both closed-form tiers, 21 ratios per half;
   the sidebar's loading and transverse ratio are not used).
2. **Preview stills** runs the model and shows the frames at t = 0, 0.5
   and 1, with an estimate of the render time timed on the server.
3. **Render 1080p MP4** encodes the 10 s clip with a progress bar, then
   plays it, with a **Download MP4** button. A session renders one video
   at a time.

Rendering needs ffmpeg on the server: `requirements.txt` installs
`imageio-ffmpeg`, and on Streamlit Community Cloud `packages.txt` installs
the system ffmpeg (see [Deployment](deployment.md)). Without it the tab
says how to install it; the stills work regardless.

## Output options

| Flag | Default | Meaning |
|---|---|---|
| `--out PATH` | `energy_sweep.mp4`, `damage_stack.mp4`, `cai_ramp.mp4`, `blister.mp4`, `tier_comparison.mp4`, `biaxial_envelope.mp4` | Output file. A PNG sequence goes into `<stem>_frames/` (or `PATH` itself when it has no suffix) |
| `--format` | `mp4` | `mp4`, `gif` (a preview), `png` (one file per frame) or `auto` (MP4 if ffmpeg is found, else PNG) |
| `--fps N` | 30 (GIF 12) | Frames per second, at most 120 (GIF 50) |
| `--duration S` | 10 | Clip length in seconds |
| `--width`, `--height` | 1920 × 1080 (GIF 640 × 360) | Frame size: 16:9, even. Give one, and the other follows |
| `--preview` | off | Write three stills (t = 0, 0.5 and 1) as `<stem>_t0.00.png` ... instead of the clip |
| `--energy-min`, `--energy-max`, `--n-energies` | see above | The keyframe energies of `energy-sweep` (`tier-comparison`: `--energy-max` and `--n-energies`) |
| `--no-intro` | off | `damage-stack` without the assembly intro |
| `--pointwise` | off | `cai-ramp` coloured by the lowest Gauss point of each element |
| `--interface N` | the weakest | `blister`: the delaminated interface to show |
| `--fe3d-points N` | 0 | `tier-comparison`: add fe3d at N energies (at most 8) |
| `--tiers LIST` | `empirical,semi_analytical` | `biaxial-envelope`: the tiers to trace |
| `--n-ratios N` | 21 | `biaxial-envelope`: load ratios per half, from −1 to 1 (at least 3) |

The analysis options are those of `bvidfe` (`--material`, `--layup`,
`--thickness`, `--panel`, `--boundary`, `--loading`,
`--transverse-stress-ratio`, `--energy` or `--cscan`, `--impactor-*`,
`--mass`, `--location`; `--tier` for `energy-sweep`, the fe3d mesh
options `--in-plane-size` and `--elements-per-ply` for `cai-ramp` and
`tier-comparison`), with
the same validation. Rendering takes about 0.2 s per 1080p frame, so about a minute
for 10 s at 30 fps, plus a few seconds for the analyses (about 0.4 s per
energy for `semi_analytical`). Smaller frames render faster.

## From Python

```python
from bvidfe.viz.anim import (
    AnimationSpec,
    render_blister,
    render_cai_ramp,
    render_damage_stack,
    render_energy_sweep,
    render_tier_comparison,
    render_biaxial_envelope,
)

render_energy_sweep(config, path="energy_sweep.mp4")
render_damage_stack(config, path="damage_stack.mp4", spec=AnimationSpec(duration_s=8))
render_cai_ramp(config, path="cai_ramp.mp4")
render_blister(config, path="blister.mp4")
render_tier_comparison(config, path="tier_comparison.mp4", fe3d_points=4)
render_biaxial_envelope(config, path="biaxial_envelope.mp4")
```

See [Python API → Animations](python_api.md#animations) for the timeline
and still-preview functions.

## What the frames say, and what they do not

- **The numbers are model outputs.** The model runs once per keyframe
  energy. Between two keyframes only the drawing is interpolated (the
  ellipses' size, the marker's position, an interface fading in as it
  first delaminates). Every number printed on a frame, the energy
  included, is the nearest keyframe's model output. The footer gives the
  number of model runs.
- **The model tier** is on every frame of the energy sweep. The damage
  stack shows the impact model's damage, which is the same for every tier.
  The load ramp is fe3d's, and its footer gives the mesh.
- **The load ramp is linear elastic to first-ply failure**, with no
  progressive damage and nothing after the first failure; fe3d is
  qualitative. Every frame says so. Its frames are exact scalings of one
  solve per panel (the model is linear), not interpolations; the stresses
  are on the scale `bvidfe` reports (fe3d's applied stress times the
  pristine strength over the undamaged panel's first-ply failure, the
  factor printed), so the residual strength and knockdown on the frame are
  `BvidAnalysis(config).run()`'s with `tier="fe3d"`. The deformation and the
  thickness are exaggerated by the printed factors.
- **The blister is a thin film on a rigid substrate** (Chai & Babcock
  1985): the rest of the laminate does not deform, and the model has no
  contact. A long, narrow film can buckle in lobes, some of them into
  the substrate; the frames draw those in yellow and say so. Contact
  would raise the growth stress of such a film, by up to about 14% on
  the films studied (see
  [Physics models](physics_models.md#semi-analytical-tier)). Its energy
  release rate is that of a front that stays an ellipse, and the clip stops where growth starts: nothing after it is
  modelled.
- **Below the onset energy** the plan view says "below damage onset
  (x.x J)", and so does the stack. Above it, a panel that cannot
  delaminate (a single ply) is labelled "no delamination": it still has a
  dent.
- **Biaxial loads** (`--transverse-stress-ratio`, β ≠ 0, and the whole
  biaxial envelope) carry "experimental, not validated" on every frame,
  and TAI "fitted to tests on one material".
- **The stack is not to scale through the thickness.** The plies are spread
  apart (the frame gives the factor) and the dent is drawn on the impact
  face only, its depth shortened. In plan, ellipses, panel and impactor are
  to scale.
- **The delamination shapes are the model's**: one ellipse per interface
  from the impact mapping's template, not a measured or simulated shape.
  A C-scan input is drawn as supplied.
- **The same inputs give the same frames** on a given platform.
  Videos are made on demand and are not kept in the repository. The
  previews on this page are full 1080p clips, re-encoded at a lower
  bitrate (H.264 CRF 26 instead of 18) to keep them small.

## Citation

```text
Elhajjar, R. (2026). BVID-FE: Barely Visible Impact Damage residual-strength
analysis for composite laminates. https://github.com/elhajjar1/BVID-FE
```

The BibTeX entry is in the [README](https://github.com/elhajjar1/BVID-FE#citation),
and `CITATION.cff` is in the repository. The footer text comes from
`bvidfe.citation`, which a test keeps in step with `CITATION.cff`.
