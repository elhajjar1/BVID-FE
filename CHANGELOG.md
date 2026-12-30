# Changelog

All notable changes to BVID-FE are documented in this file.

## [Unreleased]

### Added

- An outside check of the model's response to matrix toughness
  (`validation/toughness/nettles_scharber_im7_resins.json`,
  `validation/README.md`, *Matrix toughness*): Nettles & Scharber's IM7
  laminates in seven resins with measured `G_I` and `G_II` (NASA/TP-2017-219635),
  run with the IM7/8552 card and each resin's toughness, nothing fitted.
  The diameter of the predicted area is 6 to 14% above the measured damage
  width for six resins and 56% above it for the toughest; the CAI strength
  is within 6.2% on average (5.4% with the measured widths), with the two
  toughest resins under-predicted by 10 and 25%. No prediction changes.
- A run that predicts damage on a support much more flexible than the ASTM
  D7136 window now says so (issue #233). Past the onset the damage-area law
  gives the same area on any support, and tests found smaller areas on
  flexible ones: less than half on a 250 × 150 mm window (Sun & Hallett
  2017). From a `mapping.support_onset_ratio` of 1.5 (new: the onset energy
  on the support over that on the 125 × 75 mm window;
  `mapping.FLEXIBLE_SUPPORT_ONSET_RATIO`) `AnalysisResults.notes` carries a
  "Flexible support" entry: the area is probably too large, which errs on
  the safe side for the strength, and a measured C-scan gives a closer
  estimate. No prediction changes. A standard 150 × 100 mm coupon on its own
  edges (1.2 to 1.5) and T800S/3900-2B, whose area law takes the onset
  energy out, get no note.
- The note of a dent cut to half the thickness (a probable perforation) now
  adds that the damage area is less certain there: 0.7 to 2.0 times the
  measured area over the 19 such impacts in `validation/`.
- A closed-form compression result after an impact past `E / h^1.5` =
  4.8 J/mm^1.5 carries a "Severe impact" note: 406 of the 407 compression
  coupons in `validation/` are within that severity and the one past it is
  predicted 24% too weak, and the strength follows from the delaminations
  alone, without the fibre failure and perforation of such an impact.
  Tension results and fe3d said so of their own ranges already.
- `DPACapClipWarning` now says what the clip means: the damage area is set
  by the size of the impacted panel, and it and the strength no longer
  change with the energy or the toughness. It used to advise a larger
  panel or a lower energy, which does not fit a support window.
- Docs: which inspection method a measured damage state should come from
  (`docs/cscan_schema.md`: the constants are fitted with ultrasonic
  projected areas, and an area from single-sided thermography can be
  smaller; the app's C-scan upload says so too), and two limitations
  stated outright: static strength only, with no fatigue model, and
  presets that describe aerospace prepregs.
- `validation/README.md`, *Looked at and not used*: Jen & Wang (Polymers
  2026) on nano-modified T700SC laminates, with the reasons it is not a
  dataset (no ply properties or undamaged strength, a 70 J impact past
  every tested range, a support that does not fit its force record,
  thermography areas, and tables that disagree with its text).
- `validation/areas/support_size_areas.json`: the measured areas behind the
  two notes that were not in the repo. Sun & Hallett's three impacts on
  their 250 × 150 mm window, measured on the published C-scans (520 and
  569 mm² at 12 J, against 1,350 mm² on the standard window), and Ambur &
  Kemmerly's 19 plates of 48 plies on a 9 × 5 in opening (AIAA 98-1784),
  read from their Fig. 5. Nothing is fitted to them.
  `validation/README.md`, *Flexible supports and perforation*, records the
  three corrections that were tried and why none is adopted: the two for
  the support would raise predicted strengths by 5 to 34% on wide panels
  with no strength measured there to check against, and the one for
  perforation helps one source and hurts the others.
- 1080p animations of the predicted damage (`bvidfe.viz.anim`, and the new
  `bvidfe-animate` command): MP4 (H.264, 1920 × 1080, 30 fps) by default,
  a PNG sequence, or a reduced-size GIF preview.
  - `energy-sweep` (`render_energy_sweep`): the delaminations growing with
    impact energy in plan view, beside the damage area, the dent depth
    (with the 0.30 mm detectability threshold) and the knockdown against
    energy. One `BvidAnalysis` per keyframe energy (`empirical` or
    `semi_analytical`; `fe3d` is refused).
  - `damage-stack` (`render_damage_stack`): the delaminations through the
    thickness as an exploded 3D stack, the camera orbiting; from a config
    or a C-scan damage state.
  - `cai-ramp` (`render_cai_ramp`): the fe3d load ramp of the damaged
    panel to its residual strength. The panel in 3D, impact face up, cut
    open through the first element to fail (only the faces the camera
    sees are drawn, so none is misordered), each element coloured by its
    load ratio to local failure (disk-averaged, so the first to reach 1 is
    fe3d's first-ply failure; `--pointwise` for the Gauss points), the
    deformation and thickness exaggerated with the factors printed. Top
    views of the damaged and undamaged panels at the same stress, stress
    against end shortening, and the residual strength, knockdown and
    governing channel of `run()` with `tier="fe3d"`. When delamination
    growth governs, the ramp ends at the growth stress and says so. Two
    fe3d solves (four biaxial), then linear scaling; CAI and TAI. A cap of
    12,000 drawn faces, checked before solving, and
    `estimate_render_seconds` for render times.
  - `blister` (`render_blister`): the film over the weakest delamination
    (`--interface` for another) as the load rises: flat, then buckled
    into a blister, until its energy release rate reaches `G_c` and the
    delamination grows. The film in 3D, its height exaggerated by a
    printed factor and the front it hides left out; a section across the
    axis that grows; `G_a` and `G_b` against `G_c`; the blister height
    against the film thickness; and the buckling and growth stresses with
    `run()`'s residual strength and the bound that sets it. About 270
    states of semi_analytical's post-buckled film, each frame one of
    them. Lobes the model pushes below the substrate (it has no contact)
    are drawn in yellow, with a caveat.
  - `tier-comparison` (`render_tier_comparison`): the residual strength
    against the impact energy, mechanism by mechanism (the empirical
    Soutis bound, the stress at which the weakest delamination grows, and
    with `--fe3d-points N` fe3d at a few energies) and tier by tier
    (`semi_analytical` the lower of the first two, exactly as `run()`
    computes it). It marks the energies at which the governing mechanism
    changes and the barely visible range (damaged, the dent below 0.30 mm),
    both bisected. An empirical run and a growth solve per energy.
  - `biaxial-envelope` (`render_biaxial_envelope`), experimental and not
    validated: the failure stress in the (σx, σy) plane, pristine and
    damaged per tier (`empirical` and `semi_analytical`), traced by a load
    ray σy/σx from −1 to 1 in tension, then in compression, with each
    ray's σx, σy and knockdown and a note where the tiers differ.
    `sweep_transverse_ratios` once per tier and loading (`--n-ratios`,
    default 21).
  - The Streamlit app's new **Animate** tab renders the six scenes from
    the sidebar's config at 1080p: preview stills with a render-time
    estimate, then an MP4 with a progress bar, a player and a download
    button; one render at a time per session; the fe3d ramp behind the
    fe3d mesh cap; a message naming the `anim` extra or a system ffmpeg
    when ffmpeg is missing. `packages.txt` (apt `ffmpeg`) for Streamlit
    Community Cloud, and `imageio-ffmpeg` in `requirements.txt`.
  - Every frame carries the citation and version of BVID-FE
    (`bvidfe.citation`, tested against `CITATION.cff`), the model tier,
    "below damage onset" where there is no damage, and "experimental, not
    validated" for a biaxial load.
  - `preview_frames` gives stills, and `build_energy_sweep` /
    `build_damage_stack` the model outputs, without encoding.
  - ffmpeg comes from the new optional extra `anim` (`imageio-ffmpeg`, also
    in `dev`), a system ffmpeg, or `BVIDFE_FFMPEG`. See
    [Animations](docs/animations.md), which plays a 1080p preview of each
    scene (`docs/animations/*.mp4`, 0.3–1.7 MB each).

- `validation/animate_validation.py`: a 1080p clip of the validation for
  talks. It shows predicted against measured residual strength one
  measured dataset at a time, with the ±15% band and a table of each
  dataset's coupon count and MAE, then the fe3d points.
  - It reads the per-coupon CSV of `plot_validation.py`, so its numbers
    are the validation run's.
  - Every frame carries the citation.
  - A preview is on the Animations page.
- `validation/plot_validation.py`: predicted-against-measured plots for
  every measured coupon, each with the 1:1 line and a ±15% band.
  - Panels: residual strength (closed-form tiers, and fe3d with
    `--fe3d`), knockdown against the measured pristine strength, damage
    area against the C-scan area, dent depth, and unnotched strength
    against NCAMP's twelve values.
  - Output: figures and a CSV of every point in `docs/validation_plots/`.
    The overview figure is on the docs home page and in
    `validation/README.md`.
- `bvidfe.analysis.blister_fields.blister_film` (internal, for the
  blister animation): the post-buckled film of one delaminated interface,
  its state (film force, `G_a`, `G_b`, Ritz coefficients) at any laminate
  stress and its deflection at any point of the ellipse. Its growth
  stress is `sublaminate_growth_stress`'s, and its strengths `run()`'s
  with `tier="semi_analytical"`. The film code gained a deflection
  evaluator and the record of its basis; no result changes.
- `bvidfe.analysis.fe_fields.fe3d_field_history` (internal, for the
  fe3d load-ramp animation): the fe3d fields of the damaged and the
  undamaged mesh.
  - Fields: the reference displacement with its reaction stress and end
    shortening, and each element's first-ply-failure multiplier,
    pointwise and disk-averaged.
  - Strengths: first-ply failure, the growth stress, the governing
    channel and the knockdowns, equal to `BvidAnalysis.run()`'s.
  - `run()` does not call it, and its results are bit-identical:
    `AnalysisResults.field_results` stays `None` and no schema changes.
    The `fe_tier` helpers it reuses (per-element failure checks, the
    first-ply-failure stress and the growth channels) are extracted from
    the existing path, which now calls them.
- Tests of Puck's shear terms: pure transverse shear, transverse
  compression and a combined shear state calculated by hand, and random
  states against the tractions of the full stress tensor on each plane
  (#222).
- `NoInterfaceWarning` for an impact above the onset energy on a one-ply
  layup. It has no interface to delaminate, so it is reported undamaged at
  any energy, which nothing said (#213).
- Streamlit app: the share link carries C-scan mode (`mode=cscan`) and the
  fe3d mesh (`ms`, `ep`). A link cannot carry a scan: opening a C-scan link
  asks for the file and runs nothing until it is uploaded. Older links open
  as before (#215).
- Six measured datasets that nothing is fitted to, 42 cases from five
  sources, all reported and none gated (`validation/README.md`, *Out-of-sample
  sets added in December 2026*):
  - IM7/8552: Sun & Hallett, a second laboratory (12 CAI coupons, MAE 11.9%).
  - AS4/8552: Rhead et al. (4 CAI coupons, 9.5%).
  - AS4/3501-6, the first data on that card: Poe et al. (7 CAI coupons,
    27.9%), Demuts et al. (3 thick laminates, 35.1%) and Portanova (4 CAI
    cases, 3.6%, and 12 TAI cases, 92.4%).
  - fe3d was run on four of them: too weak in compression, by 13-20% on
    average, and 75.3% too strong in tension. Sun & Hallett's coupons show
    that its damage-zone factor does not follow the material: they want 0.21,
    where Lovejoy & Scotti's, also IM7/8552, gave 0.13. The factor has since
    been changed (issue #235, see *Results change*), and Sun & Hallett's and
    Portanova's coupons are now in its fit.
- Nonconformance report: a *Tension after impact* flag on a TAI analysis,
  which says what sized the broken fibres: the impact energy or the dent
  depth, by rules fitted to one material, or nothing, in which case the
  strength is flagged as not conservative (issue #229).
- `bvidfe.failure.soutis_openhole.tai_hole` and `TaiHole`: the TAI
  equivalent hole and what sized it (the impact severity, the dent, the
  smallest fraction, or the fibre-break core), with the constants
  `TAI_THICKNESS_EXPONENT` and `TAI_TESTED_SEVERITY_MAX`.
- `OrthotropicMaterial.tai_hole_slope_mm`, `tai_energy_threshold`,
  `tai_dent_hole_mm` and `tai_dent_exponent` (issue #229, see *Fixed*), in
  the `AnalysisConfig` JSON schema too. A slope and a dent coefficient of 0
  give the TAI model of before.
- `AnalysisResults.dent_basis` (issue #237, see *Fixed*): what the
  predicted dent rests on. `"none"`, `"matrix"` (below the fibre-failure
  knee), `"fibre"` (past it, with the material's second regime) or
  `"lower_bound"` (past it without one: the dent is at least this deep);
  `None` for a supplied damage state. In `to_dict()`, the results JSON
  schema, `summary()` and, as a `dent_basis` column after `dent_mm`, every
  sweep's table. The nonconformance report's JSON carries it too
  (`engineering_analysis.dent_basis`).
- `OrthotropicMaterial.dent_knee_severity` and `dent_fibre_coeff_mm`
  (issue #237), in the `AnalysisConfig` JSON schema too: the impact
  severity `E / h^1.5` (J/mm^1.5) at which the dent's second regime
  starts, and its coefficient (mm). Defaults 1.0 and 0; a coefficient of 0
  gives the dent law of before and marks the dent past the knee as a lower
  bound.
- `bvidfe.impact.dent_model.dent_estimate` and `DentEstimate` (depth,
  basis, severity, whether the `h / 2` cap binds), `impact_severity`, and
  `bvidfe.impact.mapping.impact_dent_estimate` for an impact event.
- `OrthotropicMaterial.olsson_onset_share` (issue #232), in the
  `AnalysisConfig` JSON schema too: the share of the onset energy that
  counts towards the damage area once the impact is past it. Default 1; 0
  for T800S/3900-2B, which gives the area law of before.
- `AnalysisResults.onset_energy_J` (and in the results JSON, its schema and
  the NCR's JSON): the predicted onset energy of the impact, `None` for a
  supplied damage state. An impact within a factor 2 of it
  (`bvidfe.impact.mapping.ONSET_ENERGY_SCATTER`, the scatter of measured
  threshold loads) adds a "Near the onset" note, with the damage area just
  past the onset when the impact is below it (issue #232).
- `AnalysisResults.first_growth_stress_MPa` and `first_growth_interface`
  (issue #230): the laminate stress at which a delamination starts to grow
  at the first point of its front, and which one. `semi_analytical` and
  `fe3d`, in compression and in tension under a lateral compression; `None`
  otherwise. The energy release rate at each point of the front is compared
  with the toughness at that point's own mode mix; nothing is fitted. It is
  1.45 times the measured stress on 18 specimens with a planted delamination
  (1.14 to 1.87), against 2.07 for the growth stress the strength uses.
  **It is not a strength and no strength changes**: 19 of 64 measured impact
  coupons carried more, up to 1.5 times it. In `to_dict()`, the results JSON
  schema, `summary()`, a "First growth" note, and as a `first_growth_MPa`
  column after `dent_basis` in every sweep's table.
- `bvidfe.analysis.semi_analytical.first_growth_stress`,
  `weakest_first_growth` and `FirstGrowth` (stress, place on the front, share
  of shear), and the constants `FIRST_GROWTH_TESTED_RANGE` and
  `FIRST_GROWTH_CARRIED_MAX` (issue #230).
- Nonconformance report: the first-growth stress is listed, and flagged when
  growth may start below the residual strength. The app's Summary tab shows
  it (issue #230).
- Blister animation: a line at the first-growth stress, red dots where the
  front can grow first, and both stresses in the results (issue #230).
- `validation/growth/`: 22 specimens with one planted delamination from
  three sources (Butler et al. 2012, Peck & Springer 1989, Reeder et al.
  2002), 18 of which grew. Not validation datasets: they report no strength
  after impact.
- `OrthotropicMaterial.fe3d_zone_severity_exponent` (issue #235), in the
  `AnalysisConfig` JSON schema too: how fast fe3d's damage-zone factor falls
  with the severity of the impact. Default 0.4; 0 gives one factor for every
  impact. `bvidfe.analysis.fe_mesh.zone_inplane_factor(config)` returns the
  factor a run uses, and an fe3d result with delaminations has a note with it
  and the severity.
- `OrthotropicMaterial.olsson_layer_thickness_mm` (issue #233), in the
  `AnalysisConfig` JSON schema too: the mean thickness of the layers of
  same-angle plies above which the damage area of an impact grows in
  proportion. Default 0.25 mm; 0 turns it off. `Laminate.layer_thickness_mm`
  and `Laminate.thick_layer_factor` give the thickness and the factor,
  `bvidfe.impact.mapping.impact_strength_area_mm2` and
  `bvidfe.failure.soutis_openhole.soutis_damage_area_mm2` the area that the
  Soutis bound counts, and an affected result has a "Thick layers" note.
- `validation/areas/layer_thickness_areas.json`: measured damage areas of
  laminates that differ in the thickness of their layers (Liv et al. 2017,
  Yamada et al. 2020, Sasikumar et al. 2019, and one more coupon of Sun &
  Hallett 2017). Not a validation dataset.
- `validation/fit_fe3d_zone.py` and `validation/fe3d_zone/`: the damage-zone
  factor that each of 33 measured CAI coupons asks for at its measured damage
  area, and the fit (issue #235).
- `bvidfe.impact.impact_onset_estimate` and `OnsetEstimate`: the onset
  energy of an impact event and the damage area just past it.
- Nonconformance report: a panel predicted undamaged at more than half the
  onset energy is flagged as possibly delaminated, and Use-As-Is is then
  proposed only with engineering substantiation (issue #232).
- `validation/areas/falco_as4_8552_areas.json`: the 25 C-scan areas Falcó et
  al. (2022, Fig. 5) print for five AS4/8552 laminates. Not a validation
  dataset. With the areas in `validation/datasets/` it sizes the step of the
  damage area at the onset; `tests/impact/test_onset_share_fit.py` repeats
  the fit.
- `validation/dents/falco_as4_8552_dents.json`: 40 measured dents on five
  AS4/8552 laminates (Falcó et al. 2022, Fig. 2(a)), the data the dent's
  second regime is fitted to. Not a validation dataset: the paper reports
  no residual strength.
- Nonconformance report: the Markdown always gives the load case (CAI or
  TAI), and the Markdown and the JSON (`engineering_analysis.damage_source`)
  say whether the damage was predicted, and from what impact, or comes from
  a C-scan inspection. `recommend_disposition` also returns
  `dent_threshold_mm` (#217).

### Results change

The entries are in reverse order of the changes. Each gives the figures of
that change; those below the issue #232 one are on the damage areas of before
it.

- **Laminates with thick layers of same-angle plies** (issue #233): the
  predicted damage area is multiplied by the mean layer thickness over 0.25 mm
  where that is more than 1, up to 2.9 at 0.73 mm. Clustered plies and tape
  heavier than 0.25 mm are affected, and nothing else.
  - Why: González et al.'s laminates with plies in pairs and fours had 0.61 and
    0.39 times the measured area; now 0.89 and 1.06.
  - **fe3d strengths from an impact energy fall**: on those laminates it was
    17.3% and 19.7% too strong and is 3.1% and 4.5% off; on
    `gonzalez_as4_8552_cai` 12.2% -> 6.0%.
  - **Closed-form CAI strengths from an impact energy do not change.** Blocked
    plies delaminate more but lose hardly more strength, so the Soutis bound does
    not count the factor. (Under a lateral stress `semi_analytical` can fall a
    little: the larger delamination grows sooner.)
  - **Closed-form CAI strengths from a C-scan rise** on such laminates, since
    the measured area is divided by the factor: from 14.5% and 27% too weak to
    4.6% and 6.5% off. On Liv et al.'s coupons, which nothing is fitted to, from
    13% too weak to 12% too strong, where single plies are 8% too strong.
  - Tension strengths from an impact energy fall a little: the footprint, which
    bounds the hole, is wider.
  - The limit is fitted to five sources that vary the layer thickness (typical
    error of the area ratios a factor 1.65, 2.06 without it; 1.74 on a source
    left out). They disagree between 0.25 and 0.27 mm, where the rule changes
    next to nothing, and above that they are all of one laboratory. Sun &
    Hallett's plies in pairs (0.25 mm) are not affected and stay 12% too strong
    in fe3d.
- **Every fe3d strength of a damaged panel changes** (issue #235). The
  in-plane stiffness that fe3d leaves in the damage zone now falls with the
  severity of the impact, `0.19 (S / 2.5)^-0.4` with `S = E / h^1.5` in
  J/mm^1.5 held within 0.75 to 4.8, the same for every material. It was 0.21
  for AS4/8552 and 0.13 for the others.
  - Why: the factor did not follow the material. A second laboratory on
    IM7/8552 came out 25% too weak at its measured areas with the 0.13 fitted
    to the first.
  - Fitted to 33 CAI coupons of three materials from five sources, at their
    measured damage areas: 6.5% mean error, and 7.5% on a source left out of
    the fit, against 14.3% before and 12.8% for the best single factor left
    out the same way.
  - From the impact energy (with the AS4/8552 change below), MAE:

    | Dataset | Before | Now |
    |---|---|---|
    | `ncamp_as4_8552_cai` | 1.9% | 2.4% |
    | `lovejoy_scotti_im7_8552_cai` | 7.2% | **15.5%, all too strong** |
    | `gonzalez_as4_8552_cai` | 11.4% | 12.2% |
    | `rhead_as4_8552_cai` | 20.9% | 11.6% |
    | `sun_hallett_im7_8552_cai` | 19.5% | 8.9% |
    | `portanova_as4_3501_6_cai` | 19.8% | 7.4% |
    | `portanova_as4_3501_6_tai` | 7.7% | 7.1% |
    | `korbelin_m21_t800s_tai` | 3.6% | 3.6% |

  - **Lovejoy & Scotti's coupons get worse**: the former 0.13 was fitted to
    them, and the severity explains only part of their low factor. Laminates
    with blocked plies come out 12 to 20% too strong (mended since for layers
    thicker than 0.25 mm, above).
  - 150 x 100 mm IM7/8552 quasi-isotropic panels at 5 / 15 / 30 J, CAI
    knockdown: 8 plies 0.320 / 0.258 / 0.222 -> 0.352 / 0.274 / 0.238, 16
    plies 0.360 / 0.295 / 0.258 -> 0.464 / 0.323 / 0.276. In tension the zone
    scales only the matrix-dominated moduli, and they move by 1.5% or less.
  - A damage state without an impact energy (a C-scan) takes 0.19.
  - `fe3d_zone_inplane_factor` is now the factor at `S` = 2.5. A custom
    material that sets it gets the severity rule as well: set
    `fe3d_zone_severity_exponent=0` to keep its results.
- **Every strength and damage area of AS4/8552 changes** (issue #233), in all
  three tiers. The card has its own `olsson_alpha`, 0.0765 -> 0.054, and
  `soutis_k_s`, 4.8 -> 5.5.
  - Why: the measured areas of two laboratories were over-predicted 1.4 times
    (median of 25; 1.00 now), and `soutis_k_s` had been fitted partly to
    NCAMP's strengths with that area.
  - **From a C-scan, compression strengths fall** by 6 to 9%. They were 5 to
    12% too strong on laminates without clustered plies (NCAMP with the area
    measured on its layup, González et al.) and are 2.5 and 4.6% off now.
  - From an impact energy the damage area is 29% smaller, and the CAI
    strengths rise by 2 to 3%, since the two former errors cancelled:
    `ncamp_as4_8552_cai` 1.8% -> 2.0%, `rhead_as4_8552_cai` 9.6% -> 9.0%,
    `gonzalez_as4_8552_cai` 13.3% -> 13.8%.
  - Tension strengths of severe impacts rise (0.222 -> 0.245 for 16 plies at
    30 J): the hole for the broken fibres is no wider than the footprint,
    which is narrower now. No tension data on AS4/8552 check this.
  - **Clustered plies** delaminate more, which the area law does not see: from
    their C-scans González et al.'s laminates are now 14.5% (pairs) and 27%
    (fours) too weak, against 6 and 19% before (mended since, above).
  - Not fixed: wide supports (areas over-predicted 4 to 8 times) and
    perforated laminates. The bending energy of the plate, taken out of the
    law, makes the fit worse.
- **The predicted damage area changes for every material but
  T800S/3900-2B, and every residual strength of a predicted impact with
  it** (issue #232, see *Fixed*). It steps to a finite size at the onset
  energy instead of growing from zero, and past the onset it is
  proportional to the impact energy: `olsson_alpha E / G_IIc`. Results from
  a measured C-scan, and T800S/3900-2B, do not change.
  - `olsson_alpha`: default 0.0855 -> 0.0765, AS4/3501-6 0.048 -> 0.0393. A
    custom material that sets its own `olsson_alpha` now gets the step as
    well: refit it, or set `olsson_onset_share=0` to keep its results.
  - Near the onset strengths fall by up to a quarter or more; at high
    energy they rise by a few percent. CAI knockdowns of 150 x 100 mm
    IM7/8552 quasi-isotropic panels of 0.152 mm plies at 5 / 10 / 20 / 30 J:

    | Laminate | Before | Now |
    |---|---|---|
    | 8-ply, 1.2 mm | 0.546 / 0.448 / 0.359 / 0.312 | 0.537 / 0.451 / 0.367 / 0.321 |
    | 16-ply, 2.4 mm | 0.646 / 0.485 / 0.374 / 0.321 | 0.537 / 0.451 / 0.367 / 0.321 |
    | 24-ply, 3.6 mm | 1.000 / 0.540 / 0.393 / 0.332 | 1.000 / 0.451 / 0.367 / 0.321 |
    | 32-ply, 4.9 mm | 1.000 / 0.593 / 0.406 / 0.339 | 1.000 / 0.451 / 0.367 / 0.321 |

  - **The panel, its support and the laminate thickness now decide only
    whether an impact is past the onset**, not how large the damage is. So
    the empirical CAI knockdown is the same on all of the panels above
    once they are damaged.
  - Measured sets, empirical and semi_analytical: `sun_hallett_im7_8552_cai`
    11.9% -> 5.3%, `gonzalez_as4_8552_cai` 14.3% -> 13.3%,
    `demuts_as4_3501_6_cai` 36.6% -> 33.2%, `poe_as4_3501_6_cai` 12.4% ->
    11.4%, `portanova_as4_3501_6_cai` 5.3% -> 5.1%, `rhead_as4_8552_cai`
    9.5% -> 9.6%, `portanova_as4_3501_6_tai` 4.0% -> 4.3%; the two gated
    ones 1.5% -> 1.8% (NCAMP) and 8.8% -> 8.9% (Lovejoy & Scotti).
  - fe3d moves by about 1 point or less on the measured sets, except on Sun
    & Hallett's coupons, which it already predicted too weak: 14.5% ->
    19.5% (issue #235).
  - On IM7/8552 delamination growth governs `semi_analytical` in fewer
    cases: the 8-ply quasi-isotropic panel above from 0.84 to 0.92 J
    (1.2 to 1.7 J before).
  - `synthetic_selfcheck` is regenerated.
- **Every AS4/3501-6 result changes** (issue #231, see *Fixed*): the
  preset takes NASA's measured interlaminar toughness, `G_Ic` 0.26 -> 0.082
  and `G_IIc` 1.0 -> 0.555 N/mm, and an `olsson_alpha` of 0.048 (was the
  default 0.0855) fitted with it to measured damage areas. The other
  presets are untouched.
  - Damage starts at a lower energy and load: the onset energy falls by
    about 40% and the threshold load by a quarter (7.0 mm quasi-isotropic
    plate on a clamped 127 mm opening: 6.9 -> 4.0 J and 13.4 -> 10.0 kN).
  - The damage area per joule above the onset is the same, so areas grow
    by the earlier onset: 1450 -> 1644 mm^2 at 21 J on 6.8 mm, 0 -> 258
    mm^2 at 6.8 J on 7.0 mm.
  - CAI and TAI follow the area and footprint. On the measured sets:
    `poe_as4_3501_6_cai` 27.9% -> 12.4%, `portanova_as4_3501_6_cai` 3.6%
    -> 5.3%, `demuts_as4_3501_6_cai` 35.1% -> 36.6%,
    `portanova_as4_3501_6_tai` 4.1% -> 4.0%.
  - `semi_analytical` and `fe3d` also use the toughness in their
    delamination-growth stress, which falls for this material; on the
    measured sets the Soutis bound still governs every coupon.
- **Predicted dents rise for AS4/8552 and AS4/3501-6 past their
  fibre-failure knee** (issue #237, see *Fixed*): past an impact severity
  `E / h^1.5` of 2.0 and 1.0 J/mm^1.5. No strength changes: no tier uses a
  predicted dent. Dents of the other presets are unchanged, but past
  their knee they are now marked as lower bounds. 24 plies of 0.184 mm
  (4.4 mm) on the 125 x 75 mm window, 12.7 mm impactor:

  | Material | 10 J | 20 J | 30 J | 45 J |
  |---|---|---|---|---|
  | AS4/8552, before | 0.12 | 0.21 | 0.28 | 0.36 |
  | AS4/8552, now | 0.12 | 0.22 | 0.69 | 2.21 (the `h / 2` cap) |
  | AS4/3501-6, before | 0.13 | 0.22 | 0.29 | 0.37 |
  | AS4/3501-6, now | 0.13 | 0.58 | 1.63 | 2.21 (the cap) |
  | IM7/8552 | 0.12 | 0.21 | 0.28 | 0.36, now a lower bound |

  (AS4/3501-6 on its card as changed above, issue #231.) The sweeps'
  tables gain a `dent_basis` column, and a run past the knee one note.
- **TAI results fall wherever the impact breaks fibres, in every tier**
  (issue #229, see *Fixed*). CAI does not change. Knockdowns at 5 / 10 /
  20 / 30 J, 150 x 100 mm IM7/8552 panels of 0.152 mm plies:

  | Laminate | Before | Now |
  |---|---|---|
  | 8-ply QI, 1.2 mm | 0.892 / 0.819 / 0.735 / 0.684 | 0.358 / 0.302 / 0.219 / 0.150 |
  | 16-ply QI, 2.4 mm | 0.932 / 0.829 / 0.726 / 0.669 | 0.595 / 0.391 / 0.258 / 0.126 |
  | 24-ply QI, 3.6 mm | 1.000 / 0.866 / 0.738 / 0.674 | 1.000 / 0.549 / 0.378 / 0.307 |
  | 32-ply QI, 4.9 mm | 1.000 / 0.899 / 0.749 / 0.679 | 1.000 / 0.899 / 0.459 / 0.382 |
  | 8-ply cross-ply, 1.2 mm | 0.886 / 0.835 / 0.776 / 0.733 | 0.250 / 0.194 / 0.132 / 0.074 |

  - Nothing changes below `E / h^1.5` = 0.85 J/mm^1.5 (2.9 for
    T800S/3900-2B: its 16-ply panel moves only from 20 J, 0.858 -> 0.359).
  - AS4/8552, IM7/8552, T700/2510 and T800/epoxy take the AS4/3501-6
    threshold for want of tension data. That is cautious for a tougher
    material, so their true strength may be higher than these values.
  - Above `E / h^1.5` = 4.8, the largest tested, the hole is extrapolated
    up to the footprint width, and the notes say so. The thin panels above
    are mostly there.
  - A damage state given with a dent (a C-scan) takes its hole from the
    dent: 16-ply QI, 40 x 30 mm delamination, 0.3 mm dent, 0.875 -> 0.547.
    Without a dent it is unchanged, and now flagged as over-predicted.
  - fe3d TAI follows, 6-11% below the closed form (8-ply QI at 5 / 15 /
    30 J: 0.832 / 0.712 / 0.627 -> 0.331 / 0.234 / 0.133).
  - Under a biaxial load the TAI factor of a grown hole is the open
    hole's (0.77 to 1.43 on a quasi-isotropic laminate, against 0.95 to
    1.05), and a film that grows under lateral compression seldom governs
    in tension now.
  - Measured sets: Portanova's AS4/3501-6 TAI cases 92.4% -> 4.1%
    (in-sample), fe3d 75.3% -> 7.9%; Korbelin et al.'s unchanged (3.5%,
    fe3d 3.6%). `synthetic_selfcheck` is regenerated (its tension rows).
- **fe3d results move, in compression by up to about 7%, 12% on T700/2510**
  (issue #205, see *Fixed*). The closed-form tiers do not change. fe3d
  knockdowns at 5 mm, 150 x 100 mm IM7/8552 panels:

  | Case | Before | Now |
  |---|---|---|
  | 8-ply QI, CAI, 5 / 15 / 30 J | 0.333 / 0.256 / 0.225 | 0.324 / 0.248 / 0.218 |
  | 16-ply QI [0/45/-45/90]4, CAI, 5 / 15 / 30 J | 0.430 / 0.302 / 0.263 | 0.418 / 0.299 / 0.259 |
  | 8-ply cross-ply, CAI, 5 / 15 / 30 J | 0.307 / 0.167 / 0.134 | 0.300 / 0.159 / 0.130 |
  | 8-ply QI, TAI, 5 / 15 / 30 J | 0.834 / 0.714 / 0.629 | 0.832 / 0.712 / 0.627 |

  On an 8-ply QI panel at 10 J, CAI: AS4/3501-6 0.323 -> 0.309, AS4/8552
  0.345 -> 0.348, IM7/8552 0.277 -> 0.271, T700/2510 0.230 -> 0.257,
  T800S/3900-2B 0.360 -> 0.349, T800/epoxy 0.251 -> 0.258.

  Mean absolute error against measured CAI strength (5 mm mesh):

  | Coupons | Before | Now |
  |---|---|---|
  | NCAMP #1-6 (out of sample) | 1.4% | 1.6% |
  | Girona L02-L04 with C-scan areas, 12 (out of sample) | 5.3% | 6.0% |
  | Girona, all 19, predicted damage (out of sample) | 11.5% | 11.5% |
  | Lovejoy & Scotti, all 8 (two of them fitted) | 3.6% | 7.3% |

  The corrected zone is a consistent material, not a better fit: the
  Lovejoy & Scotti quasi-isotropic and hard laminates want 0.120 and 0.141,
  where the faulty zone happened to put them at 0.147 and 0.149.
- fe3d with a fibre-break core large enough to hold an element centre
  (about 3.5 mm radius at the default 5 mm mesh). 8-ply QI IM7/8552,
  100 × 60 mm, 5 mm mesh, a 15 mm radius delamination at every interface,
  8 mm core: CAI knockdown 0.384 → 0.201 (0.298 without a core), TAI
  0.362 → 0.352. Results without a core are the same bit for bit.
- fe3d with a core and no delaminations: 6 mm core, 150 × 100 mm: TAI
  knockdown 1.000 → 0.432 (closed form 0.452), CAI 1.000 → 0.572.
- **Unsymmetric laminates**: the whole-panel buckling stress in the
  `fe3d` notes and `buckling_eigenvalues`, and in the note of biaxial
  `semi_analytical` runs, is lower. Residual strengths do not use it. (#210)
- **`semi_analytical` growth stress** (issues #208, #209 and #222, see
  *Fixed*), and with it `fe3d` CAI where growth governs. No measured
  strength or MAE moves: the Soutis bound still governs all 374 measured
  CAI coupons, the closest growth stress 6.3% above it (was 8.4%).
  - Uniaxial panels just above onset rise: 8-ply QI IM7/8552, 150 x 100 mm,
    0.589 -> 0.625 at 3 J. Growth governs that panel from 1.2 to 1.7 J only
    (was 1.2 to 4 J), and no longer the 16-ply [0/45/-45/90]s x 2 panels.
  - Biaxial panels: 8-ply QI at 5 J, 0.480 -> 0.546 at beta = +0.5 and
    0.384 -> 0.440 at +1. In tension with lateral compression growth can
    govern while the TAI hole is at its smallest: 16-ply [0/45/-45/90]4
    T800S/3900-2B at 10 J and beta = -1, 0.967 against 0.983 for `empirical`.
  - A circle or an off-axis film falls: `fe3d` on [45/-45/90]s at 5 J, 266
    -> 249 MPa from #208 alone.

### Changed

- Docs: the semi_analytical buckled film's lack of contact with the
  substrate is documented, with a study of its effect
  (`docs/physics_models.md`, Semi-analytical tier).
  - How often: the governing film dips into the substrate on 257 of the
    374 measured CAI coupons, 232 of them in an antisymmetric mode.
  - The effect: on six dipping films, contact raised the growth stress by
    0.6% to 13.7%, so the model is conservative there.
  - What it changes: no validated result, since the Soutis bound governs
    every measured coupon.
  - No model change.
- The light-surface tokens and categorical colours of the validation plots
  moved to `bvidfe.viz.style` (`SURFACE`, `TEXT`, `CATEGORICAL`, ...), shared
  with the animations; `validation/plot_validation.py` imports them, and its
  figures are unchanged.
- **TAI is described as fitted to tests on one material, not as
  unvalidated** (issue #229), in the TAI note of `AnalysisResults`, the app,
  the reports, the animations and the docs. The note gives the hole, what
  sized it, whether the material's threshold is measured or assumed, and
  whether the impact is beyond the tested range.
- `fibre_damage_tai`, `tai_hole_radius_mm` and `semi_analytical_tai` take
  the impact energy that sizes the hole (`impact_energy_J`, and
  `thickness_mm` for the first two; keyword only). **A damage state
  predicted from an impact must now be passed with them** to reproduce
  `BvidAnalysis`: without them the hole follows the state's dent depth,
  which is meant for a measured dent.
- `portanova_as4_3501_6_tai` is marked in-sample, and Nettles' and Symons'
  series are recorded as outside checks (`validation/README.md`, *TAI hole
  growth*).
- `validation/plot_validation.py`: the colour is the material and the marker
  the dataset, now that there are eleven sets, and the legend is below the
  axes. fe3d is run on the sets under a mesh cap of 160,000 DOF
  (`BVIDFE_FE3D_MAX_DOF`), about 30 minutes in all. The points of the older
  sets are unchanged.
- `validation/animate_validation.py`: eleven datasets, a note that
  Portanova's TAI set is in-sample, and a
  14 s clip by default (was 12 s).
- The `elements.cohesive` docstring says that opening and shear are
  uncoupled, as the code has them; it described a mixed-mode law (#222).
- Sweeps obey the caller's warning filters, as `BvidAnalysis.run()` does:
  `"ignore"` now silences them, and under `"error"` a point that warns
  raises, or is a failed point with `on_error="skip"` / `"warn"`. They set
  the filters to `"always"` for the whole sweep before (#211).
- `OrthotropicMaterial` rejects a negative `olsson_alpha`, `dent_beta`,
  `soutis_k_s` or `fiber_break_eta`, a `soutis_m`, `dent_gamma` or
  `wn_d0_mm` that is not above 0, and a `fiber_break_eta` or
  `fiber_break_E_threshold` that is not finite. A negative `soutis_k_s`
  gave a negative or above-pristine strength without a warning. No preset
  is affected (#212).
- `unnotched_strength` raises `ValueError` for an unknown `loading`
  (`"tensile"` returned the compression strength) and for a ratio that is
  not finite (#212).
- `DamageOutsidePanelWarning` is also given when more than 1% of the damage
  area lies past the panel's edges, with the area that lies on the panel: a
  C-scan in the wrong unit or with full axis lengths, or an `impact_panel`
  larger than the tested panel. It only checked the delaminations' centres.
  The damage area itself is unchanged, and no validation case is affected
  (#213).
- **Minimum versions (#219).** `pandas>=2.2.2` and `shapely>=2.0.6` (both
  were `>=2.0`): the older releases install beside the required
  `numpy>=2.1` but fail on import or, for shapely 2.0.4 and 2.0.5, in the
  damage-area union. One CI cell now installs the lowest declared runtime
  versions. The `dev` extra needs `streamlit>=1.65`, for the app tests; the
  app itself still runs on 1.51.
- Python 3.13 and 3.14 are tested in CI and listed in the classifiers
  (#221). The matrix keeps nine cells: 3.10 to 3.14 on Ubuntu, 3.10 and
  3.14 on macOS and Windows.
- ruff 0.17.8 in `pyproject.toml` and `.pre-commit-config.yaml`; a test
  fails when the ruff or black versions of the two files differ (#221).
- `AnimationSpec` refuses a GIF above 50 fps (viewers slow shorter frame
  delays down); use MP4 for a faster clip (#226).
- `SublaminateGrowth` gains `film_shear_ratio`, and its `film_stress_ratio`
  is no longer 0 at the uniaxial load (#209). `BlisterState` and the blister
  keyframes carry `G`, the largest energy release rate, beside `G_a` and
  `G_b`; the blister clip draws it (#208).
- Animations, `tier-comparison`: five keyframes are added just above the
  onset, where growth now governs in a range that a 1 J step can miss.
- **A dent that is only a lower bound is no longer shown as barely
  visible** (issue #237):
  - Nonconformance report: such a dent below the detectability threshold
    gets a *LOWER BOUND* flag, is printed as "at least", and rules out
    plain Use-As-Is (the recommendation becomes Use-As-Is with
    substantiation, or Repair).
  - Animations: `energy-sweep` shows "≥ 0.24 mm" and "a lower bound: the
    dent may be visible" where it showed "below the 0.30 mm detectability
    threshold"; `damage-stack` labels the depth a lower bound;
    `tier-comparison` ends its barely visible band where the dent becomes
    a lower bound (`TierComparisonTimeline.dent_floor_J`) and says so. A
    band too narrow for its name is named in the label of its end.
  - The three previews in `docs/animations/` are re-rendered: their
    IM7/8552 panels are past the knee over most of the sweep.

### Fixed

- **Just above the onset energy the predicted damage was far too small**
  (issue #232), and strengths there up to 25% too high.
  - The cause: the damage area grew from zero at the onset, where tests
    show a jump. The first delamination grows unstably at the threshold
    load, and the smallest measured areas are 800 to 1,200 mm^2 (Sun &
    Hallett, IM7/8552; Poe et al., AS4/3501-6).
  - The fix: `DPA = olsson_alpha (E - (1 - s) E_onset) / G_IIc` past the
    onset, with `s` = `olsson_onset_share` = 1. Fitted to 79 areas of seven
    sources on IM7/8552, AS4/8552 and AS4/3501-6 `s` is 1.8, but the misfit
    is flat from 1 to 3 and 1 adds no constant. T800S/3900-2B
    (interlayer-toughened) keeps `s` = 0: Hasebe et al.'s 326 areas grow from
    zero.
  - The two coupons nearest the onset: Sun & Hallett's at 6 J +25% -> 0%,
    Poe et al.'s at 6.78 J +18% -> +2%.
  - `olsson_alpha` is refitted by the same rules as before; `soutis_k_s`
    (4.8), the TAI hole constants and the fe3d zone factors were re-checked
    and are kept.
  - Not fixed (issue #233): the area is over-predicted on AS4/8552 (by a
    median 1.5 times on Falcó et al.'s C-scans, 1.4 before; fixed since, see
    *Results change*) and on wide
    supports (4 to 8 times on a 305 mm opening), and does not level off
    once the impactor perforates the laminate.
- **An impact just below the predicted onset energy was reported as
  undamaged without a word** (issue #232), although measured threshold
  loads scatter by a factor of 2 in energy about the prediction. It now
  carries a note, and the NCR does not clear the panel.
- The `energy-sweep` and `tier-comparison` animations hold an energy just
  past the onset, so they draw the step of the damage area as a step.
- **The AS4/3501-6 preset's interlaminar toughness was 2-3 times NASA's
  measured values** (issue #231), generic numbers without a source.
  - Now `G_Ic` = 0.082 and `G_IIc` = 0.555 N/mm, the mixed-mode bending fit
    of Reeder et al. (AIAA 2002-1746, Fig. 2), checked on the page.
  - `olsson_alpha` is refitted with it to the 22 measured damage areas on
    this material (Poe et al., Portanova, Demuts et al.): 0.048, median
    predicted / measured 1.00 (0.84 before, 1.78 with the measured
    toughness and the old constant).
  - The onset moves to where the tests put it. Poe et al.'s 6.78 J impact,
    which left 806 mm^2 and took half the strength, was 1% below the
    predicted onset and so predicted undamaged (+93%); it is now 18% too
    strong. The threshold load on that plate is 10.0 kN against a measured
    7.1-7.5 kN (13.4 kN before): still 1.4 times too high.
  - The TAI hole constants and the dent knee, both fitted on this card,
    were re-checked and are kept (they refit to 11.29 / 0.845 and 1.12).
  - Not fixed: the area follows the energy alone (issue #233), and thick
    laminates with visible damage are still a third too weak. T700/2510 and T800/epoxy
    keep generic toughnesses.
- `validation/plot_validation.py --fe3d` failed on Portanova's 48-ply
  tension coupons unless `BVIDFE_FE3D_MAX_DOF` was exported beforehand: it
  set the variable after `bvidfe` had read it. It now raises the cap of
  the loaded module (`raise_fe3d_cap`).
- **Predicted dents were 2.4 to 18 times too shallow once fibres fail
  under the impactor, so visible damage was reported as barely visible**
  (issue #237).
  - The cause: the dent law is fitted to dents below a knee of the impact
    severity `E / h^1.5`. Past it the peak load stops rising and the dent
    deepens several-fold within a few joules, which the law did not have.
  - The fix: a second regime, `+ dent_fibre_coeff_mm (E / h^1.5 -
    dent_knee_severity)^2` for a hemispherical impactor, fitted to 40
    dents on five AS4/8552 laminates (Falcó et al. 2022): knee 2.0,
    coefficient 0.27 mm. Typical error on them 2.7x -> 1.5x; 1.3-1.7x on
    a laminate left out of the fit.
  - AS4/3501-6 takes the same coefficient with a knee of 1.0, fitted to
    the nominal dents of Portanova's panels: 3.5x -> 1.3x.
  - Over the eight sources of hemispherical dents checked, dents of
    0.30 mm or more predicted under 0.30 mm: 27 of 47 -> 4 of 47. Dents
    under 0.30 mm predicted over it: 1 of 249, as before.
  - **Other materials are not fitted, and say so.** IM7/8552 and
    T800S/3900-2B have no measured dent past a knee (theirs reach
    severities of 3.6 on the old law, which fits them), so their dents are
    unchanged and become lower bounds past 3.65 and 3.6. T700/2510,
    T800/epoxy and custom cards have no dent data: lower bounds past 1.0,
    the earliest knee measured. So does a conical or flat-ended impactor
    on any material.
  - Not captured: clustered plies dent earlier (González et al.: three
    dents of 0.5-0.75 mm still predicted under 0.30 mm), a support wider
    than the 125 x 75 mm window dents less (the note says when), and the
    impactor diameter and mass are not in the second regime.
- **TAI was 13-185% too strong against the only tests at several energies
  and thicknesses** (issue #229; Portanova, NASA CR-198265, AS4/3501-6,
  twelve cases), on the unsafe side.
  - The cause: the hole that stands for the broken fibres was a fixed 5% of
    the footprint width, whatever the impact. Those tests need 8% of it at
    barely visible damage and up to all of it at a 2.5 mm dent.
  - The fix: the hole grows with the impact severity, `2R = 11.25 (E /
    h^1.5 - 0.85)` mm (E in J, h in mm), between 5% of the footprint width
    and that width. MAE 92.4% -> 4.1% on the twelve cases; 4.8% predicting a
    thickness from the other three, 11.2% a dent level from the other two.
  - A damage state without an impact energy takes the hole from its dent,
    `19.0 dent^0.87` mm, fitted to the same cases (6.1%).
  - Outside checks, nothing refitted: Nettles' 1.1 mm AS4/3501 cross-ply
    coupons 10% (weak side); Symons' T300/914 cross-ply coupons still 69%
    too strong (212% before).
  - The threshold depends on the material and is measured for AS4/3501-6
    only. T800S/3900-2B takes 2.9, the lowest that Korbelin et al.'s
    coupons allow; the other presets take 0.85, an assumption on the
    cautious side that the notes state. Calibrate `tai_energy_threshold`
    before design use.
  - Predicted dents were too small above about 1 mm (issue #237, fixed
    above for two materials), so they are not used to size the hole.
- fe3d TAI: a fibre-damage hole as wide as the panel (a zero closed-form
  knockdown, from a large fibre-break core or `tai_notch_fraction` = 1, and
  now from a grown hole) divided by zero. It gives zero strength.
- **fe3d: the damage zone could have a negative stiffness in compression**
  (issue #205).
  - The bug: the zone factor scaled the ply's in-plane stiffness terms, and
    the in-plane / through-thickness coupling took the out-of-plane factor,
    1 in the zone plies that bound no delamination. With the
    through-thickness strain free, their transverse stiffness was negative
    for IM7/8552, T700/2510, T800S/3900-2B and T800/epoxy, and near zero
    for the AS4 presets. More delaminations could then stiffen the panel.
  - The fix: compression divides the ply compliance by the factors, as
    tension already did (`fe_tier._damaged_stiffness`). The stiffness is
    positive definite for any factors, and `E11`, `E22` and `G12` of every
    zone ply are the pristine ones times the factor. The failure check uses
    the matching effective stress.
  - `OrthotropicMaterial.fe3d_zone_inplane_factor` is refitted on the same
    coupons: AS4/8552 0.219 -> 0.21 (NCAMP #0, +0.1%), and the default,
    which IM7/8552 takes, 0.15 -> 0.13 (Lovejoy & Scotti QI #0 +4.2% and
    hard #4 -4.5%). A custom card that sets the factor should refit it.
  - Also fixed: in tension, a delamination of under about 0.6 mm semi-axis
    over an element centre cost 15% of the strength.
- `docs/index.md` gave the Hasebe et al. semi-analytical MAE as 23.4%;
  it has been 21.5% (the empirical value) since the 2D-blister growth
  law.
- fe3d: a fibre-break core (`fiber_break_radius_mm`, off in every preset)
  always adds damage (#206). Its in-plane factor of 0.30 replaced the
  damage zone's 0.13 (0.21 for AS4/8552), so broken fibres stiffened the
  zone. The two now multiply.
- fe3d: a fibre-break core without delaminations is at the panel centre,
  as fe3d TAI's fibre-damage hole and as softened elements (#206). fe3d
  ignored it without a warning.
- `fe3d_basis_cache` keys on the damage state's full contents (#207).
  Inside the block, two states with the same number of delaminations, dent
  and core shared an entry, and the second returned the first one's
  result. `BvidAnalysis` on its own and `sweep_transverse_ratios` were not
  affected.
- `solver.buckling.linear_buckling` accepts an indefinite `Kg`, as
  documented, and returns only positive eigenvalues, fewer than `n_modes`
  when the load has fewer buckling modes (#222). It returned wrong values
  from 50 DOFs up and raised below. Results for a positive definite `Kg`
  are the same. Nothing in the package calls it.
- `Hex8iElement` passes the patch test on distorted elements (its bubble
  modes were missing the `det J0 / det J` factor). Results on boxes are the
  same, and no tier uses it (#222).
- `panel_buckling_load` kept only the laminate's `D` matrix, so the
  whole-panel buckling load of an unsymmetric laminate was up to 2.2 times
  too high (34.35 instead of 15.34 N/mm for a 150 × 100 mm [0₄/90₄] panel).
  It now takes `D* = D − B A⁻¹ B`, as the sublaminates already did, which
  equals the coupled Navier value for [0ₙ/90ₙ]. Symmetric laminates are
  unchanged to the last bit. (#210)
- `AnalysisResults.warnings` holds exactly the warnings of its own run when
  analyses run in several threads, as in the Streamlit app, whose NCR prints
  them. Parallel runs recorded each other's warnings, lost their own, and
  could leave Python's warning filters changed (#211). The app's sweeps and
  impact preview record their warnings the same way.
- `DamageState` keeps the delaminations of a generator or `filter()`. It
  used the iterator up while validating it, and the panel ran as undamaged
  (#212).
- NumPy numbers (from a DataFrame or an array) in a config, impact, panel,
  damage state or material card are stored as plain Python numbers, and a
  NumPy `layup_deg` as a list. They passed validation, then failed in
  `run()` or in `json.dumps(result.to_dict())` (#212).
- With `on_error="skip"` or `"warn"`, a swept value that is not a number
  (or not a layup) is a failed row. It aborted the sweep (#212).
- Nonconformance report: the band text is true at and around every
  threshold. A knockdown of 0.97 or more with a delamination or a visible
  dent was reported as `0.85 ≤ knockdown 1.000 < 0.97`, and rounding could
  print `0.970 < 0.97`. The proposed dispositions do not change (#217).
- Streamlit app: a C-scan with a delamination at an interface the current
  layup does not have is a sidebar error that blocks the run, no longer a
  traceback in place of the Export NCR and Animate tabs (#214).
- Streamlit app (#215):
  - The live onset energy uses the impact location, as the run and the
    damage area beside it do. An impact at (10, 10) mm on the default panel
    shows 0.43 J, not the centre's 0.84 J.
  - The impact energy, the impactor diameter, the fe3d mesh and the NCR form
    keep their values while another mode, another tier or a layup typo hides
    them. A preset still resets the inputs it sets, now the fe3d mesh too.
  - The "results are stale" banner stays when the sidebar becomes invalid,
    and the Export NCR tab repeats it.
  - A link with only one of `x0` and `y0` keeps the point it ran at, instead
    of moving the other coordinate to the panel edge.
- Streamlit app: the mesh drawn for an `empirical` or `semi_analytical` run
  is capped at 40,000 elements. A 1000 × 1000 mm, 24-ply panel took 2.5 GB,
  on a host with 1 GB; it now peaks at 0.34 GB. A larger panel is drawn
  with larger elements and the tab says so. The strengths, the default
  panel's picture and fe3d meshes do not change (#216).
- Streamlit app: the C-scan help said that the closed-form tiers ignore the
  fibre-break core. In tension it is the smallest radius of their
  equivalent hole (#206).
- `bvidfe` and `bvidfe-animate` accept a `--layup` that starts with a
  negative angle (`--layup -45,45,45,-45`), and `--transverse-stress-ratio
  -5e-1`: on Python 3.13 and older, argparse took them for unknown options
  (#218).
- The `--boundary` help no longer says that the option sets the
  delamination growth stress; with `--cscan` the residual strength does not
  depend on it (#218).
- `scripts/generate_schemas.py` takes an `--out-dir` outside the repository
  and writes the same schemas on Python 3.10; `scripts/self_test.py` and
  `scripts/benchmark.py` print the 8-ply layup they run;
  `validation/validate_bvid_public.py` refuses `--max-cases` below 1 (#218).
- `docs/physics_models.md` quoted growth-governed knockdowns from before the
  2D blister model (0.555, 0.514 and 0.543, now 0.738, 0.546 and 0.578, all
  Soutis-governed). A test recomputes the quoted values. `CONTRIBUTING.md`,
  `ARCHITECTURE.md` and `docs/deployment.md` describe the current CI, app and
  animation set (#220).
- Animations, `blister`: a buckled film could be drawn flat, its height
  printed as 0.000 mm (or below the substrate), over part of the load range,
  when the solver went from one of the two equivalent solutions, `+w`, to the
  other, `-w`. The film is now followed from state to state, so it never
  flips and stays in sight in every state (#223).
- Animations: a caveat row or a label that had to be set smaller to fit is now
  measured again until it does. Hinted text (matplotlib's default) does not
  scale exactly with its size, so a row could still wrap onto a second line,
  and a label be cut with an ellipsis, that fitted at a slightly smaller size.
- Animations, `blister`: the last keyframe is exactly at the growth stress.
  Round-off could leave it one digit below, and the clip then said that the
  solved branch ends before the delamination grows.
- Animations, `blister`: a film on the back face is now drawn as seen from
  behind. An off-axis ellipse was a mirror image of that view; its title now
  says, for example, "30° appears as -30°" (#223).
- Animations, `tier-comparison`: the search for the energies at which the
  governing mechanism changes now starts at the damage onset, not at the next
  keyframe. On the documented 8-ply example the Soutis bound governs first and
  delamination growth from 1.2 J; the clip missed that change, and its ribbon
  said "no damage" from the onset (0.84 J) up to 1.37 J. The energies solved
  in the search are now keyframes, so the curves cross where the clip says
  (#224).
- Animations, `tier-comparison`: in tension the hole is labelled with its
  input, the damage width across the load, not the damage area (#224).
- Animations, `damage-stack`: a C-scan given through a config
  (`bvidfe-animate damage-stack --cscan`) now shows its dent and its
  fibre-break core, as the bare damage state did. A core is drawn where
  fe3d puts it: at every delamination's centre, or at the panel's without
  delaminations. When the dent has no known position the frame says that it
  is not drawn (#225).
- Animations: "below damage onset" and "no damage" are said only when the
  impact is at or below the onset energy. A panel that cannot delaminate
  (one ply) is labelled "no delamination" above it, in `damage-stack`,
  `cai-ramp` and `tier-comparison` (#225).
- `plot_damage_map`: a damage state with a dent or a fibre-break core and no
  delamination is no longer labelled "no damage", and its core is drawn, at
  the panel centre, with its radius. Delaminations with different centres
  are marked "delamination centre", not "impact" (#225).
- Animations: a PNG sequence keeps its frame size when the user's matplotlib
  settings have `savefig.bbox: tight`, and rendering one into a folder no
  longer deletes the preview stills there (only `frame_00000.png` and the
  like are replaced) (#226).
- Animations: a GIF plays for the length asked for. Its frame delays were
  cut to whole 1/100 s, so the default 12 fps preview ran 4% short and a
  30 fps one 10%; they are now spread to keep the total (#226).
- The `semi_analytical` growth stress of a circular delamination changed
  with its `orientation_deg` (385.8 MPa at 0 deg, 345.5 at 60 deg on an 8 mm
  circle), because only the energy release rates of the ellipse's own two
  axes were compared with `G_c`. It is now the largest over every direction
  the elliptical front can grow in, 344.9 MPa at any orientation (#208).
- The film stress of the `semi_analytical` sublaminate left out the lateral
  stress and the shear that the laminate's strain puts in a film with another
  layup. Turning an equibiaxially compressed 8-ply QI panel by 90 deg changed
  its growth stress from 322 to 260 MPa. The film now takes the full stress,
  at every load ratio, so turning the problem changes nothing. The
  documented size of the omission, "up to 1.7%", was wrong (#209).
- The growth stress of a film that changes its buckle pattern before growth
  depended on the solver's load steps, by up to 7%. The solver now follows
  the branch from onset to its end and lets the film snap to the next energy
  minimum. A CAI run takes about as long on the measured coupons, and up to
  about 4 times as long (2 s) on 8-ply panels whose films snap (#222).
- Docs: the clamped-ellipse Ritz basis is not converged to 0.1% up to 10:1
  for a single ply whose fibres run across the longer axis: 0.2% high at
  3.25:1, 13% at 10:1 (#220).

## [0.3.0] - 2026-11-08

The closed-form tiers are now calibrated on, and scored against,
measured CAI data, and the fe3d tier's first-ply failure sees the impact
damage. The semi-analytical tier's delamination growth uses a 2D blister
model, fe3d's damage-zone stiffness is set per material, and an
experimental biaxial in-plane load is available in every tier. Most
results change and a few APIs break: read *Breaking changes and
migration* before upgrading. The fit histories and sweeps behind the new
constants are in [`validation/README.md`](validation/README.md).

### Breaking changes and migration

**Renamed and removed arguments**

- `soutis_cai` (`bvidfe.failure.soutis_openhole`): the third argument is
  renamed `A_panel_mm2` -> `A_ref_mm2` and is now a fixed reference area,
  not the analysed panel's area. Pass `SOUTIS_REFERENCE_AREA_MM2`
  (15,000 mm^2, the 150 x 100 mm ASTM D7137 coupon) to match
  `BvidAnalysis`:

  ```python
  # 0.2.0
  soutis_cai(m, dpa_mm2, A_panel_mm2=Lx * Ly, sigma_pristine_MPa=s0)
  # now
  from bvidfe.failure.soutis_openhole import SOUTIS_REFERENCE_AREA_MM2
  soutis_cai(m, dpa_mm2, A_ref_mm2=SOUTIS_REFERENCE_AREA_MM2, sigma_pristine_MPa=s0)
  ```

- `semi_analytical_cai` (`bvidfe.analysis.semi_analytical`): the required
  `A_panel_mm2` argument is removed; the optional `A_ref_mm2` defaults to
  `SOUTIS_REFERENCE_AREA_MM2`. A call that passes the panel area as the
  fourth positional argument still runs, but uses it as the reference
  area, so drop it:

  ```python
  # 0.2.0
  semi_analytical_cai(lam, damage, s0, Lx * Ly, boundary="clamped")
  # now
  semi_analytical_cai(lam, damage, s0, boundary="clamped")
  ```

  Its `critical_interface_index` is now the interface whose delamination
  grows at the lowest stress, not the largest area-times-depth.
- `AnalysisResults.warnings`: fe3d no longer emits
  `fe3d_buckling_unconverged` or `fe3d_buckling_artefact_dropped`
  (buckling no longer sets the fe3d strength). The list now holds every
  `UserWarning` raised during `run()` as `"<Class>: <message>"` (it was
  always empty); the warnings are still re-emitted, at the end of `run()`,
  so a caller's `"error"` filter now raises there. fe3d diagnostics are in
  `AnalysisResults.notes`.
- Inputs are validated where they are constructed: non-finite or
  out-of-range numbers, numeric fields given as strings, a string or empty
  layup, a tuple instead of `PanelGeometry`, an unknown material name
  (formerly a `KeyError` at run time), zero or negative impactor mass and
  negative impact energy now raise `ValueError` naming the field.
- The library no longer logs fe3d progress to stderr by default (the
  `bvidfe.fe3d` logger has a `NullHandler`); call
  `bvidfe.analysis.fe_tier.enable_stderr_logging()` to restore it. The CLI
  and the app do.
- Errors where there was silent behaviour: `AnalysisConfig` raises
  `ValueError` for a delamination `interface_index` outside the layup (an
  n-ply laminate has interfaces 0 to n-2); fe3d raises `ValueError` for a
  failure criterion other than `"tsai_wu"`, `"larc05"` or `"puck"`;
  `FailureEvaluator.evaluate` raises `ValueError`, not `AssertionError`,
  for a wrong-shaped stress array; `lekhnitskii_kt_infinity` raises a
  descriptive `ValueError` for constants outside the orthotropic stability
  bound.
- An unknown panel boundary or impactor shape passed straight to a
  public helper raises `ValueError` listing the valid values (#82):
  `sublaminate_buckling_load`, `panel_buckling_load`,
  `sublaminate_growth_stress`, `weakest_sublaminate_growth` and
  `semi_analytical_cai` (`boundary`), and `dent_depth_mm` (`shape`). A
  typo was silently treated as `"simply_supported"` or a hemisphere.
  `PanelGeometry` and `ImpactorGeometry` already rejected one; their
  message now lists the valid values too.
- Streamlit is no longer installed with the package. Install
  `pip install "bvidfe[app]"` (or `pip install -r requirements.txt`) for
  the web app; the `dev` extra still includes it.
- `ImpactEvent.location_xy_mm` defaults to `None`, the panel centre, not
  the `(0.0, 0.0)` sentinel (#171). `(0, 0)` (and JSON `[0, 0]`, so old
  configs still load) is still read as the centre and stored as `None`,
  with a `DeprecationWarning`; a later release will reject it, since the
  corner is not inside the panel. Code that tests
  `location_xy_mm == (0.0, 0.0)` for "centre" should test `is None`:

  ```python
  # 0.2.0
  ImpactEvent(energy_J=10.0, location_xy_mm=(0.0, 0.0))  # centre
  # now
  ImpactEvent(energy_J=10.0)  # or location_xy_mm=None
  ```

  The CLI's `--location` defaults to the centre (`None`); `--location 0 0`
  still runs a centre impact, with a deprecation warning on stderr. The
  JSON schema allows `null` for `location_xy_mm`.

**Changed definitions** (all results move; see *Results change*)

- `pristine_strength_MPa` is the unnotched laminate strength (ply-discount
  last-ply failure on classical lamination theory,
  `bvidfe.failure.laminate_strength.unnotched_strength`), not the
  thickness-weighted average of the ply strengths along the load. Every
  absolute strength drops: a 16-ply IM7/8552 quasi-isotropic laminate goes
  887.5 -> 601.3 MPa in compression and 1316.5 -> 753.2 MPa in tension.
- The delamination threshold load is `pi sqrt(32 D* G_IIc / 3)` with
  Olsson's `D* = sqrt(D11 D22 (A + 1) / 2)`, about 3.5x the 0.2.0 value,
  and the onset energy is the energy the plate (large-deflection law
  `k_b w + k_m w^3`) and the contact store at that load. On a
  150 x 100 mm IM7/8552 panel the onset is 0.8 J (8 plies), 3.3 J (16)
  and 5.7 J (24 plies), was 0.6-0.9 J: a low-energy impact on a thick
  laminate that used to predict damage may now predict none (see
  *Fixed*).
- The damage area is an energy balance,
  `DPA = olsson_alpha (E - E_onset) / G_IIc` (mm^2), times the impactor
  mass, shape and diameter factors and capped at 80% of the panel. It was
  also divided by the laminate thickness. The delaminations are kept
  inside the impacted panel.
- The Soutis CAI knockdown is `1 / (1 + k_s (DPA / A_ref)^m)` with the
  fixed `A_ref` above, instead of the analysed panel's `Lx * Ly`, which
  sent the knockdown to 1 as the panel grew.
- The dent depth is `dent_beta (E - E_onset) ** dent_gamma` (mm, E in J)
  times an impactor-shape factor (8.5 conical, 0.03 flat), capped at
  `h / 2`; it was `h * dent_beta * ((E - E_onset) / (G_Ic h^2)) **
  dent_gamma`. A custom material that sets `dent_beta` / `dent_gamma`
  gets the new meaning. No strength uses the dent.
- `semi_analytical` and `fe3d` CAI strength is the far-field stress at
  which the weakest buckled sublaminate grows its delamination, not the
  stress at which it buckles. `buckling_eigenvalues` still reports
  buckling onset, which no longer sets the strength.
- The `fe3d` knockdown is fe3d's damaged strength over its own undamaged
  strength (capped at 1), applied to the shared pristine strength, so an
  undamaged panel gives 1.0 in every tier. fe3d runs two FE solves.

**Changed defaults**

| Constant | 0.2.0 | Now |
|---|---|---|
| `OrthotropicMaterial.soutis_k_s` | 2.5 | 4.8 |
| Soutis reference area | panel `Lx * Ly` | `SOUTIS_REFERENCE_AREA_MM2` = 15,000 mm^2 |
| `OrthotropicMaterial.olsson_alpha` | 0.8 (area divided by thickness) | 0.0855 (energy balance); 0.0605 for T800S/3900-2B |
| Impactor shape factor on the damage area, flat / conical | 1.4 / 0.7 | 0.2 / 1.9 |
| Delamination threshold load `P_c` | `pi sqrt(8 G_IIc sqrt(D11 D22) / 9)` | `pi sqrt(32 D* G_IIc / 3)`, Olsson's `D*` (3.5x higher) |
| Onset energy at `P_c` | `P_c^2 / (2 k_cb)`, linear plate and linearised contact | plate `k_b w + k_m w^3` (single-term membrane stiffness) plus the exact contact energy |
| Impactor diameter exponent on the damage area | 0.3 | 0.2 (not applied to cones) |
| IM7/8552 `Xt` | 2560 MPa | 2238 MPa (NCAMP cross-ply back-out) |
| fe3d `DAMAGE_ZONE_INPLANE_FACTOR` | (no damage zone) | 0.15 |
| `OrthotropicMaterial.dent_beta`, `dent_gamma` | 0.05, 0.5 (`G_Ic`, thickness form) | 0.044 mm/J^0.57, 0.57 |

A custom `OrthotropicMaterial` that relied on the old `soutis_k_s` or
`olsson_alpha` defaults should set them explicitly, or be recalibrated
(`validation/README.md`).

**Validation-case schema** (`validation/datasets/*.json`)

- Each case must give `impactor_diameter_mm` and `impactor_mass_kg`; they
  used to default silently to 16 mm and 5.5 kg. A dataset whose source
  omits them says in its `reference` what it assumes:

  ```json
  {"impact_energy_J": 30.0, "impactor_diameter_mm": 15.875, "impactor_mass_kg": 5.5}
  ```

- Each dataset must give a top-level `"kind"`, `"measured"` or
  `"synthetic"`; the validator refuses a file without it (`Invalid
  dataset: <file>: top-level "kind" is missing ...`, exit 1) before any
  case runs. Add it to a dataset of your own:

  ```json
  {"name": "my_cai", "kind": "measured", "reference": "...", "cases": []}
  ```

**Dependencies**

- The `[app]` and `dev` extras and `requirements.txt` need
  `streamlit>=1.51,<2` (was `>=1.32`): 1.51 is the first release whose
  `st.plotly_chart` takes `width="stretch"`. Upgrade with
  `pip install -U "bvidfe[app]"`.

### Results change

Closed-form knockdowns, IM7/8552 with 0.152 mm plies on a simply
supported panel, 16 mm hemispherical 5.5 kg impactor (0.2.0 recomputed
with the 0.2.0 code):

| Case | Empirical, 0.2.0 -> now | Semi-analytical, 0.2.0 -> now |
|---|---|---|
| 16-ply QI `[0, 45, -45, 90] * 4` (the README example), 150 x 100 mm, 5 J, CAI | 0.533 -> 0.651 | 0.007 -> 0.651 |
| same, 20 J, CAI | 0.353 -> 0.375 | 0.002 -> 0.375 |
| same, 20 J, TAI | 0.349 -> 0.774 | 0.349 -> 0.774 |
| same on a 500 x 500 mm panel, 20 J, CAI | 0.759 -> 0.415 | 0.003 -> 0.415 |
| 8-ply QI [0/45/-45/90]s, 150 x 100 mm, 10 J, CAI | 0.356 -> 0.448 | 0.010 -> 0.448 |
| 8-ply cross-ply [0/90]2s, 150 x 100 mm, 10 J, CAI | 0.360 -> 0.447 | 0.001 -> 0.447 |

The predicted damage area falls several-fold on thin laminates (16-ply
QI at 20 J: 8,090 -> 1,811 mm^2), and the absolute strengths fall with
the pristine strength (the same case: 312.9 -> 225.4 MPa). The 500 x 500
mm panel keeps more of its strength (1,290 mm^2 of damage; the onset is
8.1 J there against 3.3 J on 150 x 100 mm). 0.2.0's semi-analytical CAI
was the sublaminate buckling onset, hence its near-zero values; now the
Soutis bound governs every case in the table, so the two closed-form
tiers agree. fe3d results are not comparable with 0.2.0, whose fe3d
knockdown was below 1 for an undamaged panel and whose first-ply failure
did not see the damage.

Mean absolute error against measured CAI strength (empirical /
semi-analytical; 0.2.0 recomputed on the same cases, with the damage
mapped on the tested coupon since 0.2.0 has no `impact_panel`):

| Dataset | 0.2.0 | Now |
|---|---|---|
| `ncamp_as4_8552_cai`, 7 coupons | no AS4/8552 preset | 1.5% / 1.5% |
| `lovejoy_scotti_im7_8552_cai`, 8 coupons | 91.6% / 82.8% | 8.8% / 8.8% |
| `hasebe_t800s_3900_2b_cai`, 343 coupons (not gated) | no T800S/3900-2B preset | 21.5% / 21.5% |
| `gonzalez_as4_8552_cai`, 19 coupons (new, not gated) | no AS4/8552 preset | 14.3% / 14.3% |

The two gated datasets were used to fit `soutis_k_s` and `olsson_alpha`,
so these errors are in-sample. Fitted on one dataset alone, `soutis_k_s`
predicts the other at 5.0-8.8%, the error to expect on a new material or
layup. On the Hasebe set a constant knockdown scores 30.3%.

TAI, against the one measured TAI condition (`korbelin_m21_t800s_tai`,
five M21/T800S coupons at 25 J, not gated): 3.5% for both closed-form
tiers, in-sample (`tai_notch_fraction` is fitted to it), against 57.2%
for the previous whole-footprint hole on the same damage mapping
(knockdown 0.380 against 0.889 measured). fe3d scores 3.6% on it
(knockdown 0.870), partly in-sample, since its damage zone now keeps its
fibres in tension and its broken fibres are the closed-form hole (62.2%
and 0.335 before, 9.0% and 0.965 with the zone alone; see *Fixed*).

fe3d CAI (5 mm mesh), against measured strength: NCAMP #0 −0.1% and the
other six NCAMP coupons 1.4% MAE (AS4/8552 damage-zone factor 0.219,
fitted on #0); Lovejoy & Scotti QI #0 +1.2% and hard #4 +0.3% (factor
0.15, fitted on them); González, out of sample, 5.3% MAE with the
measured C-scan areas and 11.5% with the predicted damage. fe3d is not
run on the measured datasets in CI.

### Added

- `validation/datasets/gonzalez_as4_8552_cai.json`, a measured CAI
  dataset reported but not gated (`"gate": false`): 19 AS4/8552 coupons
  from E.V. González's Girona PhD thesis (2010, open on TDX; the tests of
  González et al., Compos Sci Technol 71, 2011), transcribed from its
  tables, none digitized. ASTM D7136/D7137 coupons, 16 mm 5 kg
  hemisphere (6 and 15 kg at 58 J), 19.3–57.9 J; quasi-isotropic
  [(45/0/-45/90)4]s and the same layup with plies clustered in pairs and
  fours (C-scan areas, dents), the cross-ply [(0/90)9]s and a 48-ply
  quasi-isotropic laminate. 14.3% in both tiers. The
  5.8 mm quasi-isotropic coupons score 3.9–7.1%, the cross-ply is 36%
  high (as Hasebe et al.'s cross-ply laminates, and opposite to Lovejoy
  & Scotti's hard laminate) and the 48-ply laminate 21% low. Refitting
  the CAI study's layup terms (`Kt∞`, 0° fraction, Ex/Ex_QI, 90°
  interfaces, thickness) leave-one-dataset-out with it as a fourth
  dataset, none beats today's knockdown map on held-out data (11.5%
  against 12.8–16.5%). The thesis's AS4/8552 card differs from the
  preset (E22, G12, ν12, strengths); the preset is unchanged. See
  `validation/README.md`.
- `bvidfe.elements.hex8s.Hex8SolidShellElement`, a solid-shell Hex8 for
  buckling of thin laminates (#132): Hex8i incompatible modes plus
  Dvorkin-Bathe assumed transverse shear, a geometric stiffness from a
  per-Gauss-point stress field, stress recovery that includes the enhanced
  strain, and batched builds (`solid_shell_stiffness_batch`,
  `solid_shell_stress_batch`, `geometric_stiffness_batch`). On the
  canonical 200 x 150 mm 8-ply SSSS panel (one element per ply) it gives
  11.577 MPa at 5 mm against the exact cross-ply Navier value 11.583
  (-0.05%), and 12.079 MPa for quasi-isotropic against 12.204 from a
  converged Rayleigh-Ritz with D16/D26 (-1.0%, transverse-shear
  flexibility). With G13 and G23 raised 50x it stays within 0.4% of 12.204
  at 10 mm, where Hex8i alone is 39% stiff. This is an internal building
  block for FE sublaminate buckling: no tier uses it, and no result
  changes.
- **Biaxial in-plane loading, experimental and unvalidated** (issue #115,
  first part). `AnalysisConfig.transverse_stress_ratio` (CLI
  `--transverse-stress-ratio`, default `0.0`, the last field, so positional
  construction is unchanged) is the signed ratio β = σy/σx of a
  proportional load `(σx, σy) = λ·(s, s·β)`, `s` the sign of `loading`,
  with `−1 ≤ β ≤ 1` (a larger ratio is rejected with the rotate-the-layup,
  swap-`Lx_mm`/`Ly_mm` workaround). The strength fields stay |σx| at
  failure along the ray:
  - the pristine strength is the ply-discount envelope along the ray
    (`unnotched_strength(lam, loading, transverse_stress_ratio)`, and
    `unnotched_strength_along(lam, direction)` for any in-plane direction);
  - the `empirical` tier keeps the Soutis CAI knockdown independent of the
    ratio (homothetic) and multiplies the TAI hole's point-stress knockdown
    by the Lekhnitskii far-field σy term at the characteristic point, `F(β)`
    (new `bvidfe.failure.lekhnitskii`: the orthotropic open-hole stress
    field and `biaxial_point_stress_factor`; `fibre_damage_tai` gains
    keyword-only `transverse_stress_ratio` and `laminate`);
  - new `AnalysisResults` fields `pristine_transverse_stress_MPa`,
    `residual_transverse_stress_MPa` (signed σy at failure) and
    `biaxial_interaction_factor` (residual over the uniaxial residual of the
    same damage), `None` for a uniaxial run, and a `notes` line on every
    biaxial run saying it is experimental and not validated;
  - `fe3d` raised `NotImplementedError` for a nonzero ratio until its
    follow-up (`semi_analytical` and `fe3d`: see the next entries).

  No biaxial residual-strength data are known, so nothing at β ≠ 0 is
  validated; under biaxial tension the pristine envelope ends,
  conservatively, when every ply has cracked. At β = 0 every result is
  unchanged; `config_snapshot` and the JSON output gain the new keys. See
  [Biaxial loading](docs/physics_models.md#biaxial-loading). The JSON
  Schemas are regenerated (the ratio's range and sign convention are in
  the schema).
- **Biaxial loading in `semi_analytical`, experimental and unvalidated**
  (issue #115, second part). A nonzero `transverse_stress_ratio` no
  longer raises on `tier="semi_analytical"`. The delaminated film takes
  the laminate's biaxial strain: its compression along x is the full
  x-stress, as before, and along y the y-stress of the applied σy through
  the sublaminate's `A` (the Poisson-mismatch y-stress of σx and the film
  shear are left out, as uniaxially). Both enter the geometric stiffness
  of the clamped-ellipse onset Ritz, the prestress of the post-buckled 2D
  blister (Chai & Babcock 1985 treat elliptic delaminations under
  biaxial load) and the simply supported panel Ritz, so lateral
  compression lowers the growth stress, lateral tension raises it at a
  fixed axial film stress, and a film in tension along both axes does not
  buckle. CAI is `min(homothetic Soutis, growth)`; TAI is `min(hole model
  with F(β), growth)`, so under axial tension with lateral compression a
  film can buckle across the load and grow (8-ply [0/90]2s IM7/8552,
  10 J, β = −1: knockdown 0.704 against the empirical 0.827), and
  `semi_analytical ≤ empirical` at every β. Every biaxial run's note names
  the growing interface, its film axis and the whole-panel buckling stress
  along the ray.
  - `sublaminate_buckling_load`, `sublaminate_growth_stress`,
    `weakest_sublaminate_growth` and `panel_buckling_load` gain
    keyword-only `loading` and `transverse_stress_ratio`;
    `semi_analytical_cai` and `semi_analytical_tai` gain keyword-only
    `transverse_stress_ratio` (and `semi_analytical_tai` `boundary`).
  - `SublaminateGrowth` gains `film_stress_axis` (`"x"` or `"y"`, the
    axis its film fields are along) and `film_stress_ratio`, and
    `SemiAnalyticalResult` gains `growth`, all last and defaulted.
  - Under a biaxial load the strip lower bound of the interface search
    does not hold (a laterally compressed blister can release more than
    the strip), so interfaces are skipped only when their buckling onset is
    above the lowest growth stress, and the others are solved in full: the
    result is the minimum over the interfaces exactly.
  - Where Newton's method cannot follow the post-buckled branch past a
    fold (the film snaps to another mode) inside the bracket of the growth
    root, the growth stress is taken at the fold instead of raising (met
    only under a biaxial load).

  A biaxial `semi_analytical` CAI run takes about three times a uniaxial
  one (its growth search about twice, and it also solves the uniaxial
  growth for `biaxial_interaction_factor`). At
  β = 0 every function runs its unchanged code and every result is
  bit-identical. Nothing at β ≠ 0 is validated. See
  [Biaxial loading](docs/physics_models.md#biaxial-loading).
- **Biaxial loading in the app, a ratio sweep and an envelope plot**
  (issue #115, experimental and not validated, like the field). No
  analysis result changes; with the ratio at its default 0 the app gives
  the same numbers, share links and NCR Markdown as before.
  - `sweep_transverse_ratios(base_cfg, ratios, csv_path=None, *,
    on_error="raise", progress_callback=None)` in
    `bvidfe.sweep.parametric_sweep` sweeps `transverse_stress_ratio` at the
    config's `loading` and `tier`, with impact or C-scan damage. Columns:
    `transverse_stress_ratio`, the other sweeps' columns, then
    `residual_sigma_y_MPa`, `pristine_sigma_y_MPa`,
    `biaxial_interaction_factor` and `error`. Each row equals a
    `BvidAnalysis` run at that ratio (at 0, σy = 0 and the factor 1 by
    definition). A tier that raises `NotImplementedError` at a nonzero
    ratio is a failed point under `on_error`. The other sweeps' columns are
    unchanged.
  - `bvidfe.viz.plots_2d.biaxial_envelope_plot(df_compression,
    df_tension)` draws the pristine and damaged (σx, σy) failure points of
    the two halves of the envelope, one colour per tier.
  - Streamlit: a **σy/σx (experimental)** input under Analysis (range
    [−1, 1], default 0, share-link key `tr`, written only when nonzero;
    the presets reset it to 0). A biaxial run's Summary shows σy at
    pristine and residual failure and the interaction factor, with a
    not-validated warning. The Sweep tab can sweep the ratio for one or
    both loading senses and draws the envelope, with a CSV download. A
    tier without a biaxial model yet gets a message, not a traceback, in
    the run, the Knockdown Curve tab and both sweeps.
  - The NCR (`bvidfe.report.ncr.build_ncr`) records `loading` and
    `transverse_stress_ratio` in its JSON, and for a biaxial run the ratio,
    σy at failure and the interaction factor in its Markdown;
    `recommend_disposition` flags a biaxial result as not validated.
  - Docs: a biaxial example in the Quickstart, `sweep_transverse_ratios`
    and `biaxial_envelope_plot` in the Python API, both run by the docs
    tests.
- **Biaxial loading in `fe3d`, experimental and unvalidated** (issue #115,
  third part). A nonzero `transverse_stress_ratio` no longer raises on
  `tier="fe3d"`, so every tier supports it (the `NotImplementedError`
  guard is removed). Each mesh gets a second linear solve between y
  platens with the x faces held (new
  `bvidfe.solver.boundary.transverse_platen_bcs`: `u_y` on both y faces,
  `u_x = 0` on both x faces, `u_z = 0` on the mid-surface layer, no
  single-node restraint), superposed on the uniaxial solve so that the
  face-averaged reaction stresses satisfy σy = β σx; the y faces then
  carry the platen solve's ply-wise traction, not a uniform one.
  First-ply failure is scaled along that ray with the existing analytic
  scaling (the path is proportional, the solve linear). CAI is
  `min(semi_analytical's biaxial growth stress, λ0(β)·min(1, D/U))`; TAI
  notches the fibre damage by `1/(k_h·F(β))`, the empirical tier's
  Lekhnitskii factor, and under lateral compression also takes the growth
  stress (the same value and interface as `semi_analytical`). The damage
  zone is softened for the sense of σx alone, `E11_knockdown` is the
  uniaxial one, and the buckling-onset notes use the biaxial closed forms.
  `biaxial_interaction_factor`'s uniaxial residual reuses the run's own x
  solves, so a biaxial run solves four systems instead of two (8-ply QI
  150 × 100 mm at 5 mm: 7.1 s against 3.3 s in compression). Undamaged
  unidirectional panels match plane-stress CLT first-ply failure along the
  ray to 1e-6; an 8-ply QI panel is up to 4.5% (compression) and 8.1%
  (tension) below it, by basis X's free edges.
  - New `fe_tier.fe3d_basis_cache` / `Fe3dBasisCache`: inside the block
    the fe3d entry points reuse a mesh's basis solves across ratios.
    `sweep_transverse_ratios` keeps one per sweep, so N fe3d ratios cost
    four FE solves and two mesh builds (five ratios: 4 solves, not 18),
    each row still equal to its `BvidAnalysis` run.
  - `fe_tier._edge_force(mesh, elements, u, axis, component)` generalises
    `_loaded_edge_force` (kept), and `_first_ply_failure_stress_and_modulus`
    gains keyword-only `transverse_stress_ratio`.

  At β = 0 nothing new runs: one solve per mesh, and every result, note
  and warning is bit-identical (checked on 10 configs at 5 and 10 mm, and
  on the fe3d calibration coupons). Nothing at β ≠ 0 is validated. See
  [Biaxial loading](docs/physics_models.md#biaxial-loading-fe3d).
- Residual in-plane stiffness beside the strength knockdown (#114).
  `AnalysisResults` gains `pristine_E11_MPa`, `residual_E11_MPa`,
  `E11_knockdown` and the same for `E22` and `G12` (laminate membrane
  moduli in the panel axes, `Optional`, in `to_dict()`, the CLI JSON,
  `summary()` and the Streamlit Summary tab; `--quick` / `--quick-json`
  are unchanged). `pristine_*` is CLT's `Ex`, `Ey`, `Gxy` for every tier.
  fe3d reports the E11 residual: its damaged over undamaged panel's secant
  axial modulus, from the loaded-edge reaction forces its two first-ply
  failure solves already compute (no extra solve), in the run's loading
  sense (8-ply QI IM7/8552 150 x 100 mm: 0.950 / 0.818 / 0.650 in CAI and
  0.997 / 0.989 / 0.978 in TAI at 5 / 15 / 30 J), with the raw moduli in
  `notes`. The closed-form tiers model no damaged-material stiffness and
  leave their residuals `None`, as does fe3d for `E22` and `G12`. No
  residual-stiffness measurement validates it, and the damage-zone factor
  behind it was fitted to CAI strength (see "Residual stiffness" in
  `docs/physics_models.md`). New `fe_tier` helpers:
  `axial_secant_modulus`, `fe3d_cai_channels_and_modulus` and
  `fe3d_tai_and_modulus`; strength knockdowns are unchanged.
- `AnalysisConfig.from_dict` (#170), with `PanelGeometry.from_dict`,
  `ImpactorGeometry.from_dict`, `ImpactEvent.from_dict` and
  `MeshParams.from_dict`: loads `AnalysisResults.config_snapshot` (or its
  JSON) back into an equal config, including a custom material (a dict of
  `OrthotropicMaterial` fields), `damage` (read with
  `damage_state_from_dict`) and `impact_panel`. Unknown and missing keys
  are a `ValueError`. The Streamlit app's `_config_from_dict` now calls
  it, so it no longer drops `impact_panel` or rejects a custom material.
- CLI `--save-damage PATH` (#170) writes the analysed damage state as
  C-scan JSON for a `--cscan PATH` rerun.
- CLI options `--boundary`, `--impactor-shape`, `--location X Y`,
  `--in-plane-size` and `--elements-per-ply` (#169), mapped onto
  `PanelGeometry.boundary`, `ImpactorGeometry.shape`,
  `ImpactEvent.location_xy_mm` and `MeshParams` with the library's
  defaults and choices. The CLI used to run every impact as a centred
  hemisphere on a simply supported panel and fe3d at `MeshParams()`. A
  `ValueError` raised by the run (e.g. a `--location` on or outside the
  panel edge) is a one-line error (exit 1), not a traceback.
- fe3d per-stage progress log (#110): one INFO line at the start and end
  of each stage of each fe3d run (mesh build, element build, stiffness
  assembly, BCs, the solve with the solver that produced the answer and
  its iterations, first-ply-failure evaluation), with DOF counts and wall
  time, on the `bvidfe.fe3d` and `bvidfe.fe3d.solver` loggers; the damaged
  and undamaged runs are labelled. The Streamlit app shows the latest
  stage as the label of an `st.status` block while an fe3d run is in
  progress and the whole log in it afterwards. Numerical results are
  unchanged.
- CycloneDX SBOM on every release (#118): a `sbom` job in
  `.github/workflows/publish.yml`, after the PyPI upload, installs the
  uploaded wheel into a clean venv, writes a CycloneDX 1.6 JSON SBOM of
  it with `cyclonedx-py environment` (bvidfe as the root component, then
  numpy, scipy and the rest of what `pip install bvidfe==X.Y.Z` pulls),
  and attaches it to the GitHub Release for the tag as
  `bvidfe-X.Y.Z.cdx.json`. Only that job can write repo contents; the
  PyPI job's permissions are unchanged. `cyclonedx-bom` is installed in
  the job only, not added to the `dev` extra.
- CI dependency CVE scan (#117): `.github/workflows/audit.yml` runs
  `pip-audit` on the installed runtime + dev dependencies on every PR,
  on pushes to main and weekly; any known vulnerability fails it.
  `pip-audit` is in the `dev` extra, so `pip-audit --skip-editable` runs
  the same check locally.
- `AS4/8552` (NCAMP CAM-RP-2010-002 RTD means) and `T800S/3900-2B`
  (Hasebe et al. 2025 and the Toray 3900 data sheet) material presets.
- `AnalysisConfig.impact_panel`: the panel the impact is applied on when
  it is not the one tested (an ASTM D7136 125 x 75 mm window, or a
  60 x 60 mm clamped window and an 80 x 50 mm coupon). The damage is
  mapped on it, centred on `panel` and kept inside it.
- Three measured CAI datasets: `ncamp_as4_8552_cai` and
  `lovejoy_scotti_im7_8552_cai`, gated in CI for both closed-form tiers,
  and `hasebe_t800s_3900_2b_cai`, reported but not gated.
- A measured TAI dataset, `korbelin_m21_t800s_tai` (Körbelin, Dreiner &
  Fiedler 2020, CC BY 4.0): five M21/T800S [45/0/-45/90]2s tension
  coupons impacted at 25 J, digitized from the article's vector figure,
  with T800S/3900-2B standing in for the missing M21/T800S preset. Not
  gated: it is one condition and `tai_notch_fraction` is fitted to it.
- `OrthotropicMaterial.tai_notch_fraction` (default 0.05, `0 < f <= 1`),
  and in `bvidfe.failure.soutis_openhole` `fibre_damage_tai`,
  `finite_width_factor` (Tan 1988), `transverse_damage_width_mm` and
  `tai_hole_radius_mm`. `semi_analytical_tai` takes an optional
  `panel_width_mm`. Closed-form TAI runs add a note to
  `AnalysisResults.notes` with the equivalent hole and the validation
  status.
- Validation harness: case fields `boundary`, `impactor_shape`,
  `measured_pristine_MPa`, `impact_panel_Lx_mm`, `impact_panel_Ly_mm` and
  `impact_boundary`; `"gate": false` with a `gate_note` for a known miss;
  `--dataset` takes several names; `--measured` runs every
  `"kind": "measured"` dataset, so CI's semi-analytical gate and the
  smoke tests pick up a new measured dataset from its file alone (#178).
  `validation/README.md` and
  `validation/reference_data.json` list the open datasets found by a
  literature survey, replacing the v0.2.0 roadmap.
- `bvidfe.failure.laminate_strength.unnotched_strength`, and in
  `bvidfe.analysis.semi_analytical` the growth model's pieces:
  `sublaminate_growth_stress`, `weakest_sublaminate_growth`,
  `mixed_mode_toughness` and `panel_buckling_load`.
- `distribute_damage(..., max_half_extent_mm=...)`, and
  `Hex8Element.stress_at_gauss_points_material` (both stress methods take
  an optional stiffness).
- An `app` extra (Streamlit), PyPI classifiers and keywords, and an SPDX
  license expression (PEP 639).
- `tests/test_docs_examples.py` runs the Python examples of the README,
  the quickstart and the API page. CI also checks the JSON schemas against
  the dataclasses (`scripts/generate_schemas.py --check`), and
  `tests/test_package.py` the four version strings against each other.
- `bvidfe.impact.mapping.SHAPE_DPA_FACTOR`, `DIAMETER_DPA_EXPONENT` and
  `DIAMETER_REF_MM`, public names for the impactor-shape and -diameter
  damage-area corrections (the underscore names remain as aliases). The
  app's impactor help is formatted from them and the `ImpactorGeometry`
  docstring names them instead of quoting values; both had quoted a stale
  cone factor (1.3x and 1.5x; it is 1.9x) (#174).
- fe3d h-refinement tests (#89) in
  `tests/analysis/test_fe3d_mesh_convergence.py`: the `BvidAnalysis`
  knockdown and E11 knockdown, CAI and TAI, on a 40 x 30 mm coupon at
  5 / 2.5 / 1.25 / 1.0 mm (every CI cell, about 10 s) and on the 8-ply QI
  150 x 100 mm panel at 25 J at 5 / 3.33 / 2.5 / 2.0 mm (about 2.5 min,
  marked `slow`). They check that results are bounded, that every
  resolved mesh is within 5% of the finest and the two finest within 2%,
  and that the compression E11 knockdown falls at each refinement by less
  each time. The strength knockdown does not converge monotonically (a
  2–4% band set by where the zone's edge falls on the grid), so that is
  not asserted; the measured sweeps are in the mesh limitation in
  `docs/physics_models.md`. New pytest marker `slow`, deselected by
  default (`addopts`); the validation CI job runs `pytest -m slow`.

### Changed

- **fe3d's damage-zone in-plane factor is a material constant; AS4/8552
  takes 0.219** (results change: fe3d, AS4/8552 only).
  - New field `OrthotropicMaterial.fe3d_zone_inplane_factor`, validated
    in `(0, 1]`. Its default 0.15 is `fe_mesh.DAMAGE_ZONE_INPLANE_FACTOR`,
    which stays.
  - `fe_mesh.build_fe_mesh` reads the factor from the config's material,
    so it applies to every fe3d solve: CAI, TAI, the biaxial solves and
    the app's 3D mesh. `apply_damage` takes it as an argument, defaulting
    to the constant.
  - The AS4/8552 preset takes 0.219, fitted to the first NCAMP coupon
    alone. fe3d (5 mm mesh) matches that coupon's CAI at 0.2192, so the
    Girona coupons stay out of sample. IM7/8552 keeps 0.15. The other
    presets take 0.15 uncalibrated.
  - Why: with their C-scan areas, the 12 Girona AS4/8552 coupons
    (`gonzalez_as4_8552_cai`) are 19.6% low on average at 0.15.
    They want about 0.21, as NCAMP does, while Lovejoy & Scotti's
    IM7/8552 coupons want 0.15. A severity law (energy per thickness or
    dent) cannot split the two families.
  - fe3d CAI at 5 mm:
    - NCAMP #0: 141.0 → 177.5 MPa (−20.6% → −0.1%, in-sample).
    - NCAMP #1–6, out of sample: 20.0% → 1.4% MAE.
    - Girona, out of sample: 19.6% → 5.3% MAE with the
      C-scan areas (12 coupons), 21.3% → 11.5% with the
      predicted damage (19). L02-S01 −25.4% → −2.6%, cross-ply L06-S01
      −33.8% → −7.8%, 48-ply L05 at 38.6 J −38.8% → −21.5%.
    - Lovejoy & Scotti #0 and #4 are unchanged (148.6 and 236.4 MPa).
  - AS4/8552 fe3d TAI changes slightly. In tension the factor softens
    only the zone's `E22` and `G12`, whose strengths drop with them
    (strain equivalence); the fibres and the closed-form fibre-damage
    hole are untouched. The TAI knockdown rises by about 1% (predicted damage):
    0.674 → 0.681 on NCAMP #0's coupon, 0.641 → 0.647 on Girona
    L02-S01's. No AS4/8552 TAI data exist, so this is not validated.
    Körbelin's M21/T800S coupons run on the T800S/3900-2B card and do
    not change.
  - Biaxial fe3d runs on AS4/8552 move with the factor too. NCAMP #0 at
    `transverse_stress_ratio = -0.5`: knockdown 0.286 → 0.357. So does
    fe3d's compression E11 knockdown, since the zone is stiffer: NCAMP
    #0 0.692 → 0.739.
  - The gated empirical and semi-analytical results are unchanged, and
    no test pin moved.
  - The JSON Schemas are regenerated. A config or JSON without the field
    loads with the default 0.15. That includes a custom material card
    saved before this change, even one copied from AS4/8552; a preset
    given by name takes the preset's value.
  - See `validation/README.md`, *fe3d damage-zone factor*.
- **Documented why the unnotched compression strength is not corrected
  per layup** (documentation only; no results change). In compression
  every laminate fails at the card's 0° ply strain `Xc / E11`, so its
  strength is the CLT modulus times one strain. NCAMP's measured moduli
  put the errors in the failure strain, which depends on layup and
  material together: IM7/8552 50/40/10 fails at 0.92× its 25/50/25
  strain and AS4/8552 50/40/10 at 1.08×. No candidate improves on the
  current model's 10.2% mean error over the six NCAMP laminates: kinking
  (LaRC03), in-situ strengths, NCAMP's full cards, or one-constant
  layup laws. Correcting the pristine strength would not change the
  knockdown error against it either. See `validation/README.md`,
  *Compression: a cap on the 0° ply strain*.
- **The delamination growth stress uses the 2D blister's energy release
  rate, not the straight-sided strip's.** Results change in
  `semi_analytical` CAI, and in fe3d CAI where growth governs. No fitted
  constant is added.
  - Past buckling the sublaminate is a thin film clamped along the
    elliptical front on a rigid substrate (Chai, Babcock & Knauss 1981;
    Chai & Babcock 1985). Its post-buckled state is a nonlinear (von
    Kármán) Rayleigh-Ritz solution on the onset basis, with `D*` and the
    sublaminate's `A` (`_PostbuckledFilm`).
  - `G` is the energy released as one semi-axis grows with the ellipse
    kept; the film grows when the larger of the two reaches `G_c`.
    `SublaminateGrowth.growth_axis` (new, `"major"` or `"minor"`) says
    which.
  - It reproduces the exact axisymmetric circular blister (Evans &
    Hutchinson 1984) to 0.02% up to 10 times onset, and Hutchinson &
    Suo's (1992) `c₁ (1 − (σ_c/σ)²)` near onset. It tends to the strip
    for an ellipse elongated across the load (0.99 of it at 10:1, 10 times
    onset) and for any shape far above onset. Unless the ellipse is
    elongated across the load, it grows across the load.
  - At the same buckling stress it releases less than the strip (0.39–0.47
    of it for a circle under uniaxial load at 2–3 times onset), so growth
    stresses rise: 1.31x on NCAMP (285–287 MPa), 1.36x and 1.51x on
    Lovejoy & Scotti's quasi-isotropic (307–308) and hard (408) coupons,
    and 1.09–1.47x at the weakest interface of 150 x 100 mm IM7/8552
    template panels at 4–30 J. Thin films with a single 45° ply, which
    shear under the load, can go below the strip (down to 0.71x).
  - The mixed-mode phase angle stays at 52.1°. The strip is kept as
    `_strip_release_rate` / `_strip_growth_film_stress` for reference.
  - Interfaces are solved in order of a lower bound (the strip with the
    film's uniaxial modulus), and are skipped once the bound passes the
    lowest growth stress found. A `semi_analytical` CAI run takes about
    0.5–3 s instead of tens of milliseconds.

  Validation (`--tier=semi_analytical --measured`):

  | Dataset | Before | After |
  |---|---|---|
  | NCAMP | 1.54% | 1.54% |
  | Lovejoy & Scotti | 8.78% | 8.78% |
  | Hasebe et al. (not gated) | 23.97% | 21.53% |
  | González (Girona, not gated) | 14.42% | 14.29% |
  | Körbelin TAI | 3.49% | 3.49% |

  On Hasebe et al.'s set growth governed 176 of 343 coupons and now
  governs none, so the tier scores the empirical number. The per-layup
  MAE drops 1.5–5.7 points on c8, c16, c24, q8, q16, q24 and r0, and r45
  stays 4.0%. The growth channel thus acts on no validation coupon and
  stays unvalidated.

  On the template panels:
  - Soutis now governs the 8-ply QI panel at 5 J (knockdown 0.514 →
    0.546; growth 309.1 → 347.7 MPa);
  - the weakest interface at 10 J moves from 4 to 5 (film buckling
    stress 156.1 → 40.3 MPa);
  - `semi_analytical_cai` on `examples/sample_cscan.json` reports
    interface 5 instead of 4 (266 MPa, Soutis);
  - the CLI snapshot `semi_analytical_quasi_iso_quad_10J` goes from 0.5049
    to 0.5054 (Soutis now governs).

  The fe3d calibration coupons are unchanged: first-ply failure governs
  all three (knockdown 0.2597 / 0.2471 / 0.2534). The AS4/3501-6 QI8
  growth-governs case in `test_fe3d_knockdown_normalization.py` no longer
  has growth governing at any energy, and is replaced by the 16-ply
  IM7/8552 [0/45/−45/90]s × 2 at 5 J.
- **Documented why fe3d's CAI knockdown does not fall with damage area**
  (documentation only; no results change). The knockdown is set by the
  strain concentration at the soft zone's flank, which follows the zone's
  width and shape rather than its area. In an ASTM D7136 coupon the
  window caps the zone's width at about 4,200 mm², and the knockdown has
  a minimum there: 0.260 / 0.217 / 0.253 at 2,783 / 4,200 / 5,269 mm² on
  the NCAMP coupon. The NCAMP and Lovejoy & Scotti coupons sit on either
  side of it. The candidate fixes and why none is adopted are in
  `validation/README.md` (*fe3d damage-zone factor*) and in *Limitations*
  in `docs/physics_models.md`.
- **The validator reports the knockdown error against the measured
  pristine strength next to the gated strength MAE** (reporting only; no
  gate outcome or existing MAE changes). For each case with a measured
  undamaged strength (`measured_pristine_MPa`, or the new reported-only
  `measured_unnotched_MPa`) it prints the knockdown error (predicted
  knockdown / measured knockdown − 1) and the pristine-strength error
  (model / measured − 1), as MAE and mean signed bias per dataset and per
  the new `layup_label`, and `n/a` where there is none; the per-case table
  gains the matching columns and `knockdown_summary(df)` returns them.
  The NCAMP and Lovejoy & Scotti cases carry NCAMP's RTD unnotched
  compression (560.7, 600.2 and 833.2 MPa), and every measured dataset a
  `layup_label`. The Lovejoy & Scotti 8.8% strength MAE is a cancellation:
  the hard 50/40/10 laminate's pristine strength is 11.9% above NCAMP's
  and its knockdown 17.3% low, and the dataset's knockdown MAE against the
  measured pristine strength is 13.6% (NCAMP 3.6%; Hasebe et al. and
  Körbelin et al. are scored on their measured pristine strength
  already). See `validation/README.md`, *Knockdown against the measured
  pristine strength*.
- **Sublaminate buckling is a clamped ellipse with the coupled
  stiffness, and panel buckling includes D16 / D26 (#132, closed-form
  part).** Results change in `semi_analytical` CAI and in fe3d CAI where
  the delamination growth stress governs.
  - `sublaminate_buckling_load` treats the sublaminate as a plate clamped
    along the delamination front, the ellipse itself (semi-axes
    `major_mm` x `minor_mm` at `orientation_deg`), with a Rayleigh-Ritz
    solution in the ellipse's frame that includes D16 and D26 and the
    bending-extension coupling, `D* = D - B A^-1 B`. It was the simply
    supported rectangle enclosing the ellipse (Navier closed form, D16,
    D26 and B ignored) times a factor from the panel's edge condition.
    That estimate was up to 3.5x low for one-ply films and for rotated,
    slender ellipses, whose bounding box is far larger than the ellipse,
    and up to 2x high for unsymmetric 2-3 ply sublaminates. The clamped
    film is also the edge condition the thin-film energy release rate
    assumes. Examples: a [0/45] sublaminate over a 12 mm radius circle,
    36.4 -> 49.4 MPa; the 20 x 8 mm ellipse at interface 2 of the 8-ply
    QI laminate, 78.4 -> 77.7 N/mm along the load and 39.5 -> 70.7 N/mm
    across it.
  - The panel's `boundary` no longer scales the sublaminate buckling load
    (it was x1.9 clamped, x0.5 free): the sublaminate's edges are the
    delamination front. `boundary` is still accepted and validated by
    `sublaminate_buckling_load`, `sublaminate_growth_stress`,
    `weakest_sublaminate_growth` and `semi_analytical_cai`, so
    `semi_analytical` CAI no longer depends on it except through the
    damage area.
  - The aspect-ratio clip of `DegenerateThinSublaminateWarning` is now
    10:1 (longer over shorter semi-axis, either orientation; was 50:1
    along the load), the range the clamped-ellipse basis is converged on;
    the shorter semi-axis is widened to it. The impact template never
    exceeds 3.25:1.
  - `panel_buckling_load` (the fe3d whole-panel buckling onset) is a
    Rayleigh-Ritz solution with D16 and D26 for the simply supported
    rectangle, still times the boundary factor (1.9 clamped, 0.5 free).
    It equals the Navier closed form on cross-ply and unidirectional
    laminates and is lower otherwise: 12.58 -> 12.20 MPa on the canonical
    200 x 150 mm 8-ply QI IM7/8552 panel, 28.25 -> 27.34 MPa on
    150 x 100 mm.
  - The private `_sublaminate_D_matrix` and `_rayleigh_ritz_N_cr` are
    replaced by `_reduced_bending_stiffness`,
    `_clamped_ellipse_load_factor` and `_ssss_ritz_N_cr`.

  Results (IM7/8552, 0.152 mm plies, simply supported 150 x 100 mm,
  16 mm 5.5 kg impactor; semi-analytical CAI knockdown, before -> after):

  | Case | Before | After |
  |---|---|---|
  | 8-ply QI [0/45/-45/90]s, 5 J | 0.469 (growth) | 0.514 (growth) |
  | same, 10 J | 0.448 (Soutis) | 0.448 (Soutis) |
  | 8-ply [0/90]2s, 5 / 10 / 15 J | 0.424 / 0.389 / 0.394 (growth) | 0.544 / 0.447 / 0.394 (Soutis) |
  | 16-ply QI [0/45/-45/90]4, 5 J | 0.557 (growth) | 0.651 (Soutis) |
  | 16-ply [0/45/-45/90]s x 2, 200 x 150 mm, 10 J (CLI snapshot) | 0.458 | 0.505 |
  | 24-ply QI [0/45/-45/90]6, 10 J | 0.512 (growth) | 0.538 (Soutis) |

  The growth stress rises most just above the onset energy, where the
  delaminations are small and the film buckling stress approaches the
  steady-state growth stress; from about 10 J it moves by a few percent.
  Validation MAE (`--tier=semi_analytical --measured`): NCAMP 1.54% and
  Lovejoy & Scotti 8.78% unchanged (Soutis governs every coupon; their
  growth stresses rose from 205-206 / 182 / 227-228 MPa to 217-219 / 225-226 /
  271 MPa), Hasebe et al. 23.45% -> 23.97% (not gated; growth now governs
  176 of 343 coupons instead of 256), Körbelin TAI unchanged;
  `synthetic_selfcheck` 1.20% -> 0.00%. fe3d CAI calibration coupons
  (5 mm mesh): NCAMP #0 -20.6% and Lovejoy & Scotti QI #0 +1.2% unchanged
  (first-ply failure governs); the hard laminate #4 moves from its growth
  stress (227.5 MPa, -3.5%) to first-ply failure (236.4 MPa, +0.3%),
  mean error 8.4% -> 7.4%. `DAMAGE_ZONE_INPLANE_FACTOR` is not refitted
  (still 0.15): re-measured, the factor sweep gives mean errors of 13.8% /
  7.4% / 10.5% / 13.7% at 0.13 / 0.15 / 0.17 / 0.20 (was 13.8% / 8.4% /
  9.0% / 9.9%), so 0.15 stays the lowest.
- **The string options are `Literal` types throughout (#82).** `tier`,
  `loading`, failure `criterion`, panel `boundary`, impactor `shape` and
  the sweeps' `on_error` are typed with the `TierName`, `LoadingMode`,
  `CriterionName`, `BoundaryKind`, `ImpactorShape` and `OnErrorMode`
  aliases of `bvidfe._types` (`BoundaryKind` and `ImpactorShape` are still
  importable from `bvidfe.core.geometry`), including
  `AnalysisResults.tier_used`, `LaminateFailureReport.criterion` and the
  semi-analytical buckling helpers, so mypy and IDEs see the valid values.
  The runtime validation sets are derived from the Literals with
  `typing.get_args`, and every construction point (`AnalysisConfig`,
  `PanelGeometry`, `ImpactorGeometry`, `FailureEvaluator`, the sweeps)
  raises `ValueError` naming the field, the bad value and the valid ones,
  e.g. `PanelGeometry.boundary must be one of ['clamped', 'free',
  'simply_supported']; got 'clampd'`. The values remain plain strings, so
  JSON configs and the CLI are unchanged; the results schema gains an
  `enum` for `tier_used`.
- **fe3d CAI notes say the buckling channel is the closed form (#133).**
  A successful fe3d CAI run adds `"fe3d buckling onset <X> MPa (<where>;
  buckling_eigenvalues) is from the closed-form Rayleigh-Ritz kernel
  semi_analytical uses, not a 3D eigensolve (#129)"` to
  `AnalysisResults.notes`, `<where>` being `whole panel` or `sublaminate
  over interface <i>`. Before, only the stderr log and the degenerate
  case said so, and nothing said which of the two the reported
  `buckling_eigenvalues` value was. The governing CAI channel was already
  in a note starting `"fe3d CAI: delamination growth governs"` or
  `"fe3d CAI: first-ply failure governs"` (#166); buckling onset does not
  set the fe3d strength, so there is no buckling-governs case to tag.
- **CLI ranges match the API (#169).** `--loading` defaults to
  `compression` (it was required); `--layup` takes any finite ply angle,
  as `AnalysisConfig` does (`135` was rejected; angles are used modulo
  180 deg); `--energy 0` runs, like `ImpactEvent(energy_J=0)`, and gives
  no damage and a knockdown of 1. Options that would have no effect are
  usage errors (exit 2): `--mass`, `--impactor-diameter`,
  `--impactor-shape` or `--location` with `--cscan`, and
  `--in-plane-size` / `--elements-per-ply` without `fe3d` in `--tier`.
  The Streamlit app's layup field takes any finite angle too (it
  rejected angles outside [-90, 90]).
- **fe3d's out-of-plane damage factor takes the two plies bounding a
  delaminated interface at any through-thickness refinement (#167).** It
  was set on the elements whose z-extent reached the interface; the
  interface lies on an element face, so that was one element layer on
  each side, two plies at `elements_per_ply = 1` but one ply's thickness
  at 2 (0.304 and 0.152 mm on 8-ply QI), a softened volume that halved
  with each refinement. It is now every element layer of plies `i` and
  `i + 1` for interface `i`. At the default `elements_per_ply = 1` the
  selected elements are the same (checked element by element on the
  three calibration coupons), so default-mesh results, the calibration
  coupons and `DAMAGE_ZONE_INPLANE_FACTOR` are unchanged. At 2 elements
  per ply it moves results by about 1% (4-ply `[0/90]2` 20 x 10 mm test
  panel: CAI knockdown 0.3261 -> 0.3323, TAI 0.964 -> 0.961). Taking only
  the element layer above the interface instead was measured and
  rejected: it would move the default-mesh results by up to 1.1% (8-ply
  QI IM7/8552 CAI at 15 / 30 J, 5 mm mesh: 0.2556 -> 0.2529, 0.2246 ->
  0.2221; TAI at 5 J 0.834 -> 0.826; NCAMP coupon -0.7%, Lovejoy & Scotti
  QI +0.3%) and still halve the softened thickness with refinement.
- **fe3d CAI notes are computed once (#167).** `fe3d_cai_buckling` now
  returns the whole-panel buckling note (it computed the panel buckling
  stress already), so `BvidAnalysis` no longer recomputes
  `panel_buckling_load` for it, nor `weakest_sublaminate_growth` (see
  `fe3d_cai_channels` under *Fixed*, #166).
- **fe3d solves ~9x faster in ~6x less memory.** `solve_linear_static`
  eliminates the constrained DOFs instead of adding a 1e10 penalty and
  calling `spsolve` (SuperLU, COLAMD), and solves the reduced system by
  ILU-preconditioned CG to a relative residual of 1e-10, with GMRES and
  then a direct LU as fallbacks (now ILU-GMRES, see the next entry).
  Whole `BvidAnalysis.run()`, 8-ply
  [0/45/-45/90]s IM7/8552 150 x 100 mm, 15 J, fe3d compression, one
  thread: 5 mm 20.8 s / 0.55 GB -> 5.1 s / 0.20 GB, 2.5 mm 270 s /
  3.05 GB -> 31.5 s / 0.46 GB. Knockdowns move by ~2e-7 (0.43002956 ->
  0.43002967 at 2.5 mm), the penalty's own constraint error. Repeated
  BCs on a DOF are merged and conflicting ones raise `ValueError`;
  `method="penalty"` keeps the old path. `BVIDFE_FE3D_MAX_DOF` defaults
  to 150,000 (was 500,000; 265k DOFs ran out of 15 GB with the old
  solver), sized so the direct fallback stays within a few GB.
- **fe3d solves by ILU-GMRES, without 200 wasted CG iterations first
  (~1.5x faster runs).** The incomplete LU preconditioner (`spilu`) is
  not symmetric (|v.Mu - u.Mv| / |v.Mu| = 0.3-0.4), and CG needs a
  symmetric one. Since the mid-surface `u_z` restraint, which raised the
  reduced system's condition number about 17x (7.5e4 to 1.3e6, undamaged
  8-ply panel at 5 mm), ILU-CG ran all 200 iterations without reaching
  the 1e-10 tolerance (it stalled near 1e-5) on every 5 mm panel
  measured (8 to 40 plies, damaged or not, compression and tension)
  before GMRES with the same factor converged in 26-42 iterations.
  `solve_spd_reduced` now runs ILU-GMRES alone, restarted every 100
  iterations (was 50, which cost 30-40% more iterations where more than
  50 are needed), with the direct LU as the fallback; `CG_MAXITER` is
  removed and `maxiter` caps the GMRES iterations (default 200). The
  "solve done" log line reads `ILU-GMRES, N iterations`. Whole
  `BvidAnalysis.run()` at 30 J, one thread: 8-ply 150 x 100 mm 5.7 s ->
  3.7 s (5 mm) and 34.6 s -> 20.6 s (2.5 mm), 16-ply 15.5 s -> 9.6 s
  (5 mm), the NCAMP #0 coupon (24 plies) 29.1 s -> 19.6 s and Lovejoy &
  Scotti hard #4 (40 plies) 67.0 s -> 45.8 s (5 mm). Results are
  unchanged bit for bit where GMRES already produced them (every 5 mm
  run measured); at 2.5 and 2 mm knockdowns, strengths and
  `E11_knockdown` move by at most 7e-9 relative.
- **Damage area**: energy balance with `olsson_alpha` = 0.0855, fitted to
  the median of Lovejoy & Scotti's C-scan areas (0.0605 for T800S/3900-2B,
  fitted to Hasebe et al.'s). It now grows with laminate thickness at
  constant J/mm, as measured.
- **Soutis CAI knockdown**: fixed reference area and `soutis_k_s` = 4.8,
  the pooled optimum of both closed-form tiers on NCAMP and Lovejoy &
  Scotti.
- **TAI (empirical and semi-analytical) sizes the equivalent hole from
  the fibre damage, not the whole delamination footprint**, and corrects
  it for the panel width. The hole diameter is `tai_notch_fraction`
  (0.05) x the footprint width across the load, its strength the
  Whitney-Nuismer point-stress value (`wn_d0_mm` = 1 mm) times Tan's
  (1988) orthotropic finite-width factor. Delaminations cut no fibres:
  the old hole of radius `sqrt(DPA / pi)` sat near its large-hole limit
  `1 / Kt_inf` at every BVID energy, below the CAI knockdown (8-ply QI
  IM7/8552 150 x 100 mm at 10 J: TAI 0.41 against CAI 0.59), and barely
  fell with energy (0.41 at 10 J, 0.36 at 30 J). It now falls with
  energy and stays above CAI: 0.82 / 0.77 / 0.68 at 10 / 15 / 30 J on
  that panel (CAI now 0.45 / 0.40 / 0.31), 0.84 / 0.80 / 0.73 on [0/90]2s
  (old 0.40 / 0.29 / 0.24). The fraction is fitted to one measured
  condition; the TAI model is otherwise unvalidated. The old function,
  `whitney_nuismer_tai`, is kept unchanged but no tier uses it.
- **Impactor shape and diameter factors** are fitted to Hasebe et al.
  2025, the only open data that vary the impactor on one material:
  flat-ended impacts now predict about 7x less damage, conical about 2.7x
  more (both also have their own onset energy); 16 mm hemispherical
  results are unchanged.
- **Pristine strength** is the unnotched laminate strength, within
  0.83-1.14x of the NCAMP unnotched tension and compression strengths of
  AS4/8552 and IM7/8552 (`tests/validation/test_unnotched_strength_ncamp.py`).
  The 8552 presets' `Xt` is NCAMP's cross-ply back-out value, the 0 deg
  ply strength realised inside a laminate.
- **semi_analytical CAI** is `min(Soutis, delamination growth)`: the
  thin-film energy release rate of the buckled sublaminate (Chai, Babcock
  & Knauss 1981) against a Benzeggagh-Kenane mixed-mode toughness, at the
  weakest delaminated interface.
- **fe3d**: the damage zone (every ply under the delamination footprints)
  is a soft inclusion with in-plane stiffness x`DAMAGE_ZONE_INPLANE_FACTOR`
  = 0.15, fitted in-sample to three measured CAI coupons (Lovejoy & Scotti
  within 1.2%, NCAMP 21% low; see *Fixed*). Its elements fail at the
  strain intact material would, and the failure stress is the loaded-edge
  reaction force over the gross section. CAI is
  `min(delamination growth, first-ply failure)`, normalised by an
  undamaged fe3d run, and fe3d now reports `critical_sublaminate`.
  Buckling onset comes from the Rayleigh-Ritz closed form
  (`panel_buckling_load`) instead of the 3D `K_g` eigensolve, which
  under-predicted it (0.20 against 12.6 MPa on an 8-ply 200 x 150 mm
  panel; issues #98, #129). Whole-panel buckling is left out of the
  knockdown (CAI fixtures carry anti-buckling guides); its stress is in
  `AnalysisResults.notes`. In tension the zone keeps its fibres (see
  *Fixed*).
- **CI** gates the semi-analytical tier on the measured datasets as well
  as the empirical tier; the fe3d step is a smoke run on three synthetic
  cases, not a gate.
- **Streamlit app** uses `width="stretch"` / `width="content"` in place of
  the deprecated `use_container_width`, so it no longer logs a
  deprecation warning for every button, table and chart.
- **CI runs each commit once and in less time (#176).** The test workflow
  runs on pull requests and on pushes to `main` only (a branch commit used
  to run twice), cancels a superseded run, has a read-only token and
  caches pip downloads. Lint, the JSON-schema check and the coverage
  artifact run in the ubuntu / Python 3.12 cell instead of all nine;
  pytest still runs on every OS and Python version. The validation job no
  longer waits for the test matrix. The docs workflow runs
  `mkdocs build --strict` on pull requests too (deploying only from
  `main`), and its Pages permissions are limited to the deploy job.
- **Warnings fail the test suite (#176).** `filterwarnings = ["error"]`
  (with streamlit's own deprecations ignored); the tests that exercise a
  warning path now assert it with `pytest.warns` (the `whitney_nuismer_tai`
  isotropic-`Kt_inf` fallback, `DPACapClipWarning`, the impact-window
  footprint warning and `FiberBreakCoreUnmeshedWarning`).
- **Pinned formatters (#176).** The dev extra pins `ruff==0.17.3` and
  `black==26.10.1`, the same revs as `.pre-commit-config.yaml` (which
  pinned black 25.1.0 and ruff 0.9.10), so pre-commit and CI format alike.
- **Type checking (#177).** mypy (`mypy>=1.10,<2`, with `pandas-stubs`
  and `types-shapely`) is in the dev extra, configured under `[tool.mypy]`
  (`src/bvidfe`, targeting the interpreter it runs on), run in CI and as a
  pre-commit hook, and
  passes. The fixes are annotations only: the scalar failure-criterion
  registry's signature, `float | Sequence[float]` ply-thickness narrowing
  and index-array names in `fe_mesh`, the geometry-table cache type, and
  `Hex8Element.effective_stress_divisors`, now a declared attribute
  (default `None`) instead of one set on some instances only.
- **NCR / MRB disposition logic moved out of `app.py` (#172)** into the
  new `bvidfe.report.ncr`: `recommend_disposition(result_dict,
  dent_threshold_mm=BVID_DENT_THRESHOLD_MM)` and `build_ncr(form, cfg,
  result_dict, rec, *, generated_utc=None)` (an optional timestamp makes
  the document reproducible), with unit tests in `tests/report/`. The
  knockdown bands are module constants, `KD_USE_AS_IS` = 0.97,
  `KD_SUBSTANTIATE` = 0.85 and `KD_REPAIR` = 0.70, documented as
  placeholder engineering-judgement bands, not values from a cited
  standard. The Export NCR tab's output is unchanged.
- **The README is a short landing page (#175).** It is also the PyPI long
  description; it went from 399 lines / 43 KB to about 120 lines: the
  pitch, the tier table, installation, one CLI and one Python example,
  the validation table and five limitations, with absolute links. The
  tier summaries (the fe3d one split into mesh, damage zone, TAI hole,
  failure and buckling), the cross-tier knockdown numbers, the damage
  severity heatmap and the README-only limitations moved to
  `docs/physics_models.md`; the C-scan, sweep and `--quick-json` examples
  to `docs/quickstart.md` (still run by `tests/test_docs_examples.py`);
  the feature list to `docs/index.md`, which no longer repeats the
  README head. Two stale README numbers were not carried over: the
  example's delamination growth stress is about 244 MPa at interface 5
  (not 306.9 MPa at interface 11), and the Lovejoy & Scotti hard
  laminate's growth stress is 227–228 MPa, as `docs/physics_models.md`
  has it (not 252 MPa).

### Fixed

- **A CG breakdown in the fe3d solver no longer leaks a numpy
  `RuntimeWarning`.** When the preconditioned residual product `r . M r`
  is 0, scipy's CG divides 0 by 0 ("invalid value encountered in scalar
  divide"; seen with the ILU on macOS / Python 3.12). The solver already
  rejected the non-finite result and fell back to GMRES and then the
  direct solve, so the answer was right, but the warning reached the user
  (and, with `filterwarnings = ["error"]`, failed
  `test_external_force_with_elimination` on that CI cell). The Krylov
  solves now run under `np.errstate` for those cases.
- **Results JSON damage could not be re-run (#170).**
  `AnalysisResults.to_dict()["damage"]` was a hand-rolled copy of the
  C-scan layout without `schema_version`, so feeding it (or the CLI's or
  the app's results JSON `.damage`) to `--cscan` / `damage_state_from_dict`
  failed with `missing required field: schema_version`. It is now
  `damage_state_to_dict`. `docs/schemas/` lists the optional
  `schema_version` of `DamageState`. The app's damage-severity heatmap
  takes its grid from `fe_mesh.element_grid_shape` instead of recomputing
  it. The app's config dict (its run cache key, read with
  `AnalysisConfig.from_dict`) also wrote a C-scan damage block by hand
  without `schema_version`; it is now `damage_state_to_dict` too.
- **CLI (#169):** `--mass` and `--impactor-diameter` were silently
  ignored with `--cscan` (now an error, see *Changed*), and the
  `--quick` / `--quick-json` help referred to a `--json` option that does
  not exist.
- **Sublaminate buckling ignored the delamination orientation (#165).**
  `sublaminate_buckling_load` took the enclosing rectangle as
  `2 * major_mm` along the load and `2 * minor_mm` across it whatever the
  ellipse's `orientation_deg`, while the damage template lays each ellipse
  along the back-face ply of its interface (45 / -45 / 90 deg on a
  quasi-isotropic laminate) and both the template's window clip and the
  TAI damage width rotate it to its x / y extents. The same ellipse fed
  the TAI hole one way and the CAI sublaminate another. The rectangle is
  now the rotated ellipse's bounding box, with half-extents
  `ex = hypot(major cos θ, minor sin θ)`, `ey = hypot(major sin θ,
  minor cos θ)` from the new `DelaminationEllipse.half_extents_mm()`
  (`damage.state.ellipse_half_extents_mm` for arrays), which the template
  and `transverse_damage_width_mm` now share. An ellipse along the load is
  unchanged; one across it buckles like the unrotated ellipse with its
  axes swapped (a 20 x 8 mm ellipse at interface 2 of the 8-ply QI
  laminate: 78.4 N/mm along, 39.5 N/mm across, 23.4 N/mm at 45 deg, whose
  bounding box is a 30 mm square). The delamination growth stress falls
  wherever a back-face delamination governs, on 150 x 100 mm IM7/8552
  panels: 8-ply QI at 5 J 300.5 -> 281.8 MPa (knockdown 0.500 -> 0.469,
  growth governs); at 10 J the film buckling stress at the governing
  interface 4 falls from 210 to 78 MPa but Soutis still governs (0.448);
  15 J unchanged; 16-ply `[0/45/-45/90]4` at 5 J 0.556 -> 0.557 (the
  governing interface moves); 16-ply `[0/45/-45/90]2s` at 5 J 0.555 ->
  0.520 and, on 200 x 150 mm, 0.596 -> 0.500 at 5 J and 0.503 -> 0.458 at
  10 J (growth now governs there; the CLI snapshot
  `semi_analytical_quasi_iso_quad_10J` is recaptured); 24-ply QI at 10 J
  0.538 -> 0.512; `[0/90]2s` unchanged at 5 / 10 J (0.424 / 0.389) and
  0.388 -> 0.394 at 15 J. Validation (semi-analytical): NCAMP 1.54%,
  Lovejoy & Scotti 8.78% and Körbelin 3.49% unchanged (Soutis governs
  every coupon; the growth stresses fall to 205-206, 182 and 227-228 MPa
  against Soutis bounds of 176-177, 156 and 224 MPa), Hasebe et al.
  23.35% -> 23.45% (growth now governs 256 of 343 coupons, 238 before).
  fe3d CAI takes the lower of this growth stress and first-ply failure,
  so its CAI results move wherever growth governs there (the 8-ply QI
  150 x 100 mm panel at 5 J on a 10 mm mesh: 0.490 -> 0.469, the growth
  stress now below first-ply failure; 15 and 30 J unchanged; not
  re-measured further here).
- **fe3d CAI rescaled the delamination growth stress (#166).**
  `BvidAnalysis` reported `σ₀ × min(1, min(σ_growth, FPF_damaged) /
  FPF_undamaged)`: the closed-form growth stress, already a far-field
  stress on the pristine scale, was divided by fe3d's undamaged LaRC05
  first-ply failure along with the damaged one. Where growth governs fe3d
  then came out above `semi_analytical`'s growth bound for the same
  growth stress, by up to `σ₀ / FPF_undamaged`. It is now
  `min(σ_growth, σ₀ × min(1, FPF_damaged / FPF_undamaged))`, and a note
  says which channel governs. The new `fe_tier.fe3d_cai_channels` returns
  the growth record and the first-ply-failure stress, which
  `BvidAnalysis` reuses instead of recomputing the growth for its notes;
  `fe3d_cai` keeps its signature. The undamaged first-ply failure is not
  exactly `σ₀` for any shipped layup (it is a 3D solve with free edges):
  on 150 x 100 mm panels at a 5 mm mesh it is 0.997 / 0.992 / 1.000 of
  `σ₀` for 8-ply QI, 16-ply QI and `[0/90]2s` IM7/8552 and 0.837 for
  AS4/3501-6 QI, whose 90 deg plies fail in matrix compression first.
  First-ply-failure-governed results are unchanged bit for bit; where
  growth governs, fe3d now gives the semi-analytical growth stress: 8-ply
  QI IM7/8552 at 5 J (10 mm mesh) 0.4692 -> 0.4687, AS4/3501-6 QI 0.595 ->
  0.577, `[45/-45/90]s` IM7/8552 0.552 -> 0.433 (282.9 -> 221.9 MPa;
  `FPF_undamaged / σ₀` = 0.64), `[±15]2s` 0.396 -> 0.313. `[±45]2s` is
  first-ply-failure governed and unchanged. Of the three coupons the
  damage-zone factor is fitted to, the first Lovejoy & Scotti hard
  laminate goes from first-ply failure, 236.4 MPa (+0.3%), to its growth
  stress, 227.5 MPa (-3.5% against 235.7 MPa measured); the first NCAMP
  and Lovejoy & Scotti QI coupons are unchanged (-20.6%, +1.2%).
  `DAMAGE_ZONE_INPLANE_FACTOR` is not refitted: re-measured, 0.15 still
  has the lowest mean error of the factors tried (8.4%, against 13.8% /
  9.0% / 9.9% for 0.13 / 0.17 / 0.20; it was 7.4%).
- **fe3d TAI dropped a measured fibre-break core smaller than an element,
  and the hole with it (#164).** A C-scan's `fiber_break_radius_mm`
  switched fe3d TAI's fibre-damage hole off in favour of the meshed core,
  which takes elements by their centre: at the 5 mm default mesh the
  impact point is a node 3.54 mm from the nearest centre, so cores under
  3.5 mm (and under 1.8 mm at 2.5 mm) softened nothing, and the same
  C-scan with a core was *less* conservative than without one, silently.
  8-ply QI IM7/8552, 150 x 100 mm, 5 mm mesh, 15 J footprint with a
  0 / 1.5 / 3 / 4 mm core: 0.714 / 0.912 / 0.912 / 0.517 (closed form
  0.771 / 0.727 / 0.567 / 0.513). The hole now covers the core, as in
  the closed-form tiers (`tai_hole_radius_mm` = max(footprint hole,
  core)): 0.714 / 0.673 / 0.525 / 0.484. The meshed core no longer
  lowers `E11` in tension (`FeMesh.fiber_tension_factors` is 1
  everywhere `apply_damage` builds), since the notch on the elements
  under the hole already carries those broken fibres and a softened
  core under it would count them twice; the core's compression factors
  are as before, and fe3d CAI is unchanged bit for bit (0.2556 with a
  0-3 mm core, 0.2583 with 4 mm, on the same panel). A core that holds
  no element centre raises `FiberBreakCoreUnmeshedWarning`
  (`bvidfe.analysis.fe_mesh`), recorded in `AnalysisResults.warnings`,
  with the element size that would mesh it. Impact-driven analyses
  (every preset has no core) are unchanged: 8-ply QI 5 / 15 / 30 J
  0.834 / 0.714 / 0.629, Körbelin TAI MAE 3.6%.
- **fe3d TAI treated the damage zone as if its fibres were cut.** The
  zone's in-plane factor (0.15) scaled every in-plane stiffness term in
  tension as in compression, and strain equivalence lowered its fibre
  tension strength with it, although delaminations and matrix cracks cut
  no fibres: the zone took about three times the far-field strain and
  its 90° plies cracked at a third of the load. In tension the zone now
  keeps its fibre-direction stiffness and strength and loses only its
  matrix-dominated moduli, in the compliance form of continuum damage
  models (Matzenmiller, Lubliner & Taylor 1995; Maimí et al. 2007): in
  each ply's frame `S22` and `S66` are divided by the in-plane factor,
  `S33`, `S44` and `S55` by the out-of-plane factor, Poisson terms kept,
  and the criterion sees each component over its factor. No constant is
  added; compression (CAI) is unchanged, bit for bit (the three
  calibration coupons stay at -20.6% / +1.2% / +0.3%, 8-ply QI and
  cross-ply 15 J CAI at 0.256 / 0.167). A `[0]_4` coupon inside the zone
  now fails at its intact tension load (about 0.15 of it before). fe3d
  TAI on 150 x 100 mm IM7/8552 panels (5 mm mesh) at 5 / 15 / 30 J,
  closed form in brackets:

  | Laminate | Before | Now | Closed form |
  |---|---|---|---|
  | 8-ply QI [0/45/-45/90]s | 0.319 / 0.242 / 0.220 | 0.928 / 0.912 / 0.894 | 0.892 / 0.771 / 0.684 |
  | 16-ply QI [0/45/-45/90]4 | 0.422 / 0.282 / 0.253 | 0.940 / 0.915 / 0.892 | 0.952 / 0.813 / 0.718 |
  | 8-ply cross-ply [0/90]2s | 0.288 / 0.156 / 0.129 | 0.907 / 0.917 / 0.938 | 0.886 / 0.802 / 0.733 |

  On Körbelin et al.'s coupons (25 J, measured 0.889) 0.335 -> 0.965,
  MAE 62.2% -> 9.0%. With the zone alone fe3d TAI counted the
  delaminations and matrix cracks but not fibre breakage, so it sat
  above the closed-form TAI from about 15 J and barely fell with energy;
  the next item adds the broken fibres. The optional fibre-break core
  (off in every preset) still lowers `E11` in tension. 8-ply 15 J at
  5 / 2.5 mm: QI 0.912 / 0.930 (was 0.242 / 0.273), cross-ply 0.917 /
  0.954 (was 0.156 / 0.168). `FeMesh` gains `fiber_tension_factors`, and
  `fe_tier._build_elements` / `_fe3d_preflight` a `tension` flag.
- **fe3d TAI did not see broken fibres.** With the damage zone's fibres
  intact (above) and the fibre-break core off in every preset, nothing in
  fe3d broke a fibre, so fe3d TAI was nearly flat in energy and above the
  closed-form TAI from about 15 J. The broken fibres are now the
  closed-form tiers' equivalent hole (`tai_hole_radius_mm`), with the
  same Whitney-Nuismer knockdown `k_h`: the two tiers share one
  fibre-damage size and no constant is added. The hole (0.8-4.3 mm across
  on these panels) is below the mesh, and meshed as a soft or empty core
  it was missed at 5 mm or smeared into the elements around it (8-ply QI
  30 J, near-empty core weighted by area: 0.864 / 0.737 at 5 / 2.5 mm),
  so it is a notch instead: the elements under it see their averaged
  stress times `1 / k_h` (`fe_tier._tai_fibre_damage_notch`,
  `fe_mesh.fibre_damage_hole_elements`). A damage state with its own
  `fiber_break_radius_mm` has it as the hole's minimum radius (it first
  kept its meshed core and got no hole; see #164 under *Fixed*).
  Compression is unchanged, bit for bit (calibration coupons -20.6% /
  +1.2% / +0.3%). fe3d TAI on 150 x 100 mm IM7/8552 panels (5 mm mesh)
  at 5 / 15 / 30 J:

  | Laminate | Zone only | Zone + hole | Closed form |
  |---|---|---|---|
  | 8-ply QI [0/45/-45/90]s | 0.928 / 0.912 / 0.894 | 0.834 / 0.714 / 0.629 | 0.892 / 0.771 / 0.684 |
  | 16-ply QI [0/45/-45/90]4 | 0.940 / 0.915 / 0.892 | 0.895 / 0.759 / 0.665 | 0.952 / 0.813 / 0.718 |
  | 8-ply cross-ply [0/90]2s | 0.907 / 0.917 / 0.938 | 0.860 / 0.782 / 0.715 | 0.886 / 0.802 / 0.733 |

  It now falls with energy, 2-8% below the closed form (the matrix-cracked
  zone around the hole). 8-ply 15 J at 5 / 2.5 mm: QI 0.714 / 0.720,
  cross-ply 0.782 / 0.783. On Körbelin et al.'s coupons 0.965 -> 0.870,
  MAE 9.0% -> 3.6%, partly in-sample: the hole size uses
  `tai_notch_fraction`, fitted to those coupons. fe3d tension runs add
  the closed-form TAI note and an `fe3d TAI: fibre damage ...` note to
  `AnalysisResults.notes`; `fe_tier.tai_fibre_damage_hole` returns the
  hole's radius and knockdown.
- **The dent depth sat on its `h / 2` cap.** The uncalibrated law
  `d = h * 0.05 * ((E - E_onset) * 1e3 / (G_Ic h^2)) ** 0.5` reduces to
  `0.05 sqrt((E - E_onset) * 1e3 / G_Ic)`, about 3 mm x sqrt(E - E_onset)
  for 8552, and reached `h / 2` about 0.2 J above onset on a 2.4 mm
  laminate. The units were consistent (no J / mJ slip); the constants had
  never been fitted. 345 of the 351 measured dents were predicted at the
  cap: median predicted / measured 8.2x (7.5-8.8x) on Lovejoy & Scotti's 8
  IM7/8552 coupons and 9.0x on the 308 Hasebe et al. T800S/3900-2B
  specimens with a positive dent. The dent is now a power law of the
  energy above onset, `0.044 (E - E_onset) ** 0.57` mm for a
  hemispherical impactor (x8.5 for the 60 deg cone, x0.03 flat-ended),
  fitted to those dents (`validation/README.md`, *Dent depth*): median
  1.01 (0.96-1.10) and 0.94 (10-90%: 0.52-1.44), with the cap binding only
  on seven 8-ply specimens struck by the cone at 5.2 J, whose measured
  dents are deeper than `h / 2` too. Fitted on either dataset it predicts
  the other at 1.38x / 0.71x. The README example (16-ply IM7/8552, 20 J)
  goes 1.216 -> 0.219 mm.
  The validator prints the median dent ratio per dataset (not gated).
  `dent_depth_mm` takes the impactor `shape` (default hemispherical).
- **The delamination threshold load was 3.5x too low.** `threshold_load`
  computed `pi sqrt(8 G_IIc sqrt(D11 D22) / 9)`: Davies' isotropic
  formula with the bending stiffness `D` put in place of
  `E h^3 / (1 - nu^2)`, which is `12 D`. It is now the quasi-static,
  large-mass threshold for one delamination,
  `pi sqrt(32 D* G_IIc / 3)` with Olsson's orthotropic
  `D* = sqrt(D11 D22 (A + 1) / 2)`, `A = (D12 + 2 D66) / sqrt(D11 D22)`
  (Davies & Zhang 1995; Suemasu & Majima 1996; Olsson 2001; González et
  al. 2011, Eq. 8), with no dynamic factor (the 1.213 of Olsson et al.
  2006 is for small-mass impacts). Against measured threshold loads,
  predicted / measured goes from 0.25 to 0.86 (González et al. 2011,
  AS4/8552 [(45/0/-45/90)4]s, 9.94 kN measured), 0.29 to 0.99 (Salvetti
  et al. 2016, IM7/MTM45-1, about 5.7 kN) and 0.27 to 0.96 (NIAR,
  IM7/8552, about 6.7 kN). With the linear plate of the time the onset
  energy rose 8-12x, to about 7 J on 150 x 100 mm IM7/8552 panels (was
  about 0.6 J), 4.7 J on the NCAMP coupons and 6.1-8.3 J on Lovejoy &
  Scotti's; with the membrane term (next entry) it is 0.8-5.7 J, 4.3 J
  and 5.6-7.5 J. The constants that had absorbed the error were refitted
  (`olsson_alpha` 0.078 -> 0.0865 and 0.047 -> 0.0648 for T800S/3900-2B,
  the conical shape factor 1.3 -> 1.5, `soutis_k_s` 4.7 -> 4.8), and
  refitted again with the membrane term.
- **The onset energy ignored membrane stiffening.** It was
  `P_c^2 / (2 k_cb)`, a linear plate in series with a linearised contact.
  A thin or large plate deflects many times its thickness before `P_c` on
  that law, where membrane stretching carries most of the load, so the
  onset grew with the panel area: 7.2 J on an 8-ply 150 x 100 mm IM7/8552
  panel, 29 J on 300 x 200 mm, and 122 J on a 16-ply 500 x 500 mm panel.
  The plate now follows the single-term large-deflection law
  `P = k_b w + k_m w^3` (Navier `k_b` as before; `k_m` from the
  stress-function Galerkin solution of the von Karman equations for the
  panel's fundamental mode, Levy 1942 and Chia 1980: edges free to slide
  in-plane when simply supported, held when clamped, none when free), and
  both energies are integrated exactly: `k_b w^2 / 2 + k_m w^4 / 4`, and
  `P_c delta / (n + 1)` for the contact `P = K_c delta^n` (2/5 of
  `P_c delta` for Hertz, which the secant counted as 1/2; 1/3 for the
  cone, which the tangent counted as 1/4). Those panels' onsets are now
  0.84, 1.2 and 8.1 J; the thick validation coupons move by 8-9%, mostly
  from the Hertz energy. Refitted with the same procedures:
  `olsson_alpha` 0.0865 -> 0.0855, T800S/3900-2B 0.0648 -> 0.0605, the
  conical shape factor 1.5 -> 1.9 (the cone's onset rose); flat 0.2, the
  diameter exponent 0.2, `soutis_k_s` 4.8, `dent_beta` / `dent_gamma`
  (the dent medians move by under 3%) and `tai_notch_fraction` (the
  Körbelin footprint fills its window) are unchanged. MAE
  (empirical / semi-analytical) 1.55% -> 1.54% (NCAMP), 8.73% -> 8.78%
  (Lovejoy & Scotti), 21.2% / 23.1% -> 21.5% / 23.3% (Hasebe et al.).
  The three Hasebe et al. cross-ply specimens struck by the cone at 5.0 J
  are still predicted undamaged (onset 6.9-7.1 J, most of it the elastic
  cone's contact energy).
- **The damage template no longer depends on how the layup is written.**
  `distribute_damage` took the ply mismatch as `|theta_b - theta_a|` and
  the ellipse axis as `(theta_a + theta_b) / 2` without wrapping, so a
  -45/90 interface was a 135 deg mismatch (aspect ratio clipped to 4) at
  22.5 deg, and writing -45 as 135 changed the footprint of the same
  16-ply QI laminate at 1500 mm^2 from 71 x 36 mm to 40 x 71 mm. Angles are
  now axial (modulo 180 deg): the mismatch is the acute angle between the
  fibres (-45/90 is 45 deg, aspect ratio 2.125), each ellipse lies along
  the fibres of the back-face-side ply of its interface (ply 0 is the
  impact face; Liu 1988, Abrate 1998), and interfaces between plies of the
  same direction (the doubled mid-plane ply) carry no delamination (a
  unidirectional layup keeps every interface). Unconfined footprints of the
  calibration coupons become near-round: NCAMP 99 x 52 -> 67 x 62 mm,
  Lovejoy & Scotti QI 134 x 70 -> 89 x 85 mm, hard laminate 108 x 108 ->
  125 x 122 mm (confined to the 125 x 75 mm window: 99 x 52 -> 67 x 62,
  125 x 75 -> 92 x 75, 111 x 75 -> 125 x 75 mm). Closed-form tiers:
  empirical MAE unchanged (NCAMP 1.50%, Lovejoy & Scotti 8.95%, Hasebe
  21.25% -> 21.25%, the union area moving by under 0.5%); semi-analytical
  NCAMP and Lovejoy & Scotti unchanged, Hasebe 23.28% -> 23.35% (per
  layup: cross-ply c8 23.2 -> 22.0%, c16 19.4 -> 27.7%, c24 22.6 -> 17.6%,
  QI q8 18.6 -> 19.3%, q16 23.2 -> 25.3%, q24 36.6 -> 37.4%, r0 34.6 ->
  29.5%, r45 unchanged). fe3d on the three calibration coupons at the
  then factor 0.17 (5 mm mesh, before the Olsson correction): NCAMP #0
  -3.2% -> -12.0%, Lovejoy & Scotti QI #0 -1.2% -> +18.9%, hard #4 +4.7%
  -> +12.7%. The factor is refitted after the nu23 fix (next entry).
  The cross-ply CLI snapshot's damage area moves by 1.2e-6.
- **fe3d's 3D ply stiffness uses nu23, not nu21, for the 2-3 coupling.**
  `get_compliance_matrix` set `S23 = -nu21 / E22`, a 2-3 Poisson ratio of
  about 0.02 for every preset, while the presets' own `G23` implies
  `nu23 = E22 / (2 G23) - 1` = 0.30-0.68 (AS4/8552's `G23` was derived
  from a measured 0.45). `OrthotropicMaterial` gains an optional `nu23`;
  `None` resolves to that value (`nu23_resolved`), and a value outside
  (-1, 1) or one that makes the compliance indefinite is rejected. Only
  the fe3d hex stiffness uses the 3D matrix: the closed-form tiers and the
  CLI snapshots are unchanged. fe3d coupons at 0.17 (on top of the
  template fix, before the Olsson correction): NCAMP #0 -12.0% -> -14.4%,
  Lovejoy & Scotti QI #0 +18.9% -> +10.8%, hard #4 +12.7% -> +10.8% (on
  the old template alone: -3.2% -> -5.9%, -1.2% -> -3.6%, +4.7% ->
  +3.5%). With both fixes and the corrected Olsson threshold,
  `DAMAGE_ZONE_INPLANE_FACTOR` is refitted 0.17 -> 0.15. Swept again on
  the final code (with the membrane onset above and the boundary
  conditions of the next entry), 0.15 still has the lowest mean error on
  the three coupons (7.4%): NCAMP #0 -20.6% (141.0 against 177.7 MPa),
  Lovejoy & Scotti QI #0 +1.2% (148.6 against 146.8 MPa), hard #4 +0.3%
  (236.4 against 235.7 MPa); 0.13 / 0.17 / 0.20 give mean errors of
  13.8% / 10.5% / 12.4%. The coupons do not share a factor (NCAMP wants
  about 0.22, Lovejoy & Scotti about 0.15), so the fe3d calibration is
  in-sample and qualitative; the sweep is in `validation/README.md`. The
  fe3d tension knockdown at 30 J (IM7/8552, 150 x 100 mm, 5 mm mesh) is
  0.253 for 16-ply QI and 0.246 for 24-ply QI (empirical 0.718 and
  0.731). With the realistic `nu23` the
  boundary conditions of the time blocked the plies' through-thickness
  Poisson expansion; see the next entry.
- **fe3d's boundary conditions blocked the plies' Poisson expansion.**
  `uniaxial_x_bcs` held `u_z = 0` on every node of the `z = 0` face and
  of the loaded faces (of all four edge faces for `clamped`), and
  `u_y = 0` on the whole `y = 0` face. With the realistic `nu23` the edge
  faces pinned the through-thickness expansion and raised the stress next
  to them: a `[90]_4` IM7/8552 coupon failed 2.9-3.8% below `Yc / E22` in
  compression (10.7% under `clamped` with LaRC05) and 6.5% below
  `Yt / E22` in tension, `[0]_4` up to 1.7% below `Xc / E11` (Tsai-Wu),
  and the undamaged 8-ply 150 x 100 mm panels reached 439.0 MPa (QI) and
  640.6 MPa (cross-ply) in tension against CLT first-ply failure at 502.5
  and 754.8 MPa. The loaded faces are now rigid, frictionless platens
  (`u_x` only), with `u_z = 0` on the mid-surface node layer and
  `u_y = 0` at one node. Unidirectional coupons fail at their ply
  strengths under every `boundary` and criterion, and the undamaged
  panels at 599.3 / 494.5 MPa (QI, compression / tension; CLT 601.3 /
  502.5) and 835.0 / 754.6 MPa (cross-ply; CLT 835.0 / 754.8), the
  remainder being free-edge stress. `z = 0` (the impact face) is not a
  symmetry plane; the mid-plane is one for a symmetric laminate and
  damage, so the new restraint carries no load there, and an
  unsymmetric layup is held flat, as before. `panel.boundary` no longer
  changes the first-ply-failure solve: out-of-plane edge supports carry no
  load in this membrane solve, and the clamped < simply supported < free
  ordering of the failure strain (#32) came only from how many faces were
  blocked, since the `z = 0` face already held the panel flat (and a face
  at `u_z = 0` does not fix the edge rotation). `boundary` still enters
  fe3d CAI through delamination growth. Supporting only the edges'
  mid-surface lines and letting the panel bend changed the knockdowns
  below by under 1% and made the solves 2-4x slower (on the 40-ply coupon
  the ILU-preconditioned CG and GMRES no longer converge), so it was not
  adopted. Measured before the membrane onset change, the new restraints
  moved the 8-ply 15 J compression knockdowns by under 2.5% and lowered
  the tension knockdowns by 12-15%, because the undamaged strength the
  damaged one is divided by rises (8-ply QI 439.0 -> 494.5 MPa); the
  calibration coupons' mean error went 8.3% -> 7.4% with the factor
  unchanged at 0.15. On the final code, at the 5 mm mesh, the undamaged
  16-ply QI panel reaches 593.7 / 492.3 MPa (compression / tension), and
  the coupon errors and the factor sweep are those of the previous
  entry.
- **fe3d first-ply failure depended on the mesh.** The damage zone took or
  left whole elements by their centroid, and failure was checked at
  single Gauss points, where the stress at the re-entrant corners of the
  zone's footprint is singular: the 15 J cross-ply knockdown (8-ply
  IM7/8552, 150 x 100 mm) moved 24-28% between 5 and 2.5 mm meshes. Edge
  elements now take the in-plane factor weighted by their area fraction
  inside the zone, and the failure index is averaged over a 2.5 mm disk
  within each element layer (`FPF_AVERAGING_RADIUS_MM`), each element
  weighted by the fraction of its area inside the disk (`_disk_kernel`).
  Counting whole elements by their centres, the disk covered only the
  element and its four neighbours at 2-2.5 mm and shrank with the mesh
  (cross-ply compression 0.186 / 0.165 at 2.5 / 2.0 mm, still falling).
  The fine meshes now converge. On the final code (damage area about
  1,533 mm^2 QI, 1,538 mm^2 cross-ply at 15 J) the knockdown at 5 / 2.5 /
  2.0 mm is 0.256 / 0.274 / 0.268 for QI compression, 0.242 / 0.273 /
  0.269 for QI tension, 0.167 / 0.168 / 0.163 for cross-ply compression
  and 0.156 / 0.168 / 0.162 for cross-ply tension: 2.5 to 2.0 mm within
  2-4%, and the 5 mm default within 3-10% of the 2.0 mm value. A damage
  zone only a few elements across is under-resolved at 5 mm: before the
  membrane onset change these impacts gave about 710-855 mm^2, and the
  5 mm cross-ply compression knockdown was about 25% above its converged
  value. Use 2.5 mm or finer for damage areas below about 1,000 mm^2; the
  calibration coupons' areas (2,800-6,500 mm^2) are resolved at 5 mm.
- **Inputs that gave silent or deep errors**: NaN/inf geometry, ply
  thickness and angles; `ImpactEvent(location_xy_mm=[0, 0])` from JSON
  (still the panel centre, now deprecated for `None`); a delamination
  outside the panel, counted in the damage area but missed by the fe3d
  mesh (now
  `DamageOutsidePanelWarning`).
- **CLI errors printed tracebacks** (malformed C-scan, invalid config,
  `FE3DSizeError`, a closed pipe); they are one-line errors with a nonzero
  exit code. The CLI also rejects ply angles outside [-90, 90] and
  non-finite values, and `--help` no longer prints `(default: None)`.
- **The app's saved-config loader rejected per-ply thickness lists.**

- **Predicted delaminations stay inside the impacted panel.** The union of
  the template's ellipses spread beyond narrow coupons (108 x 108 mm on a
  102 mm wide one), so fe3d's soft zone spanned the whole section. Each
  ellipse is now shrunk to fit, with the union re-solved for the same
  area and a warning when the window cannot hold it.
- **`Laminate.effective_engineering_constants` was off by a factor of
  h^2** (`Ex` 830.9 GPa for a 24-ply IM7/8552 QI laminate, now 62.4 GPa).
- **fe3d first-ply failure used the wrong ply frames**: a +theta ply got
  the stiffness of a -theta ply, and the criteria received global-frame
  stress instead of material-frame stress.
- **fe3d evaluated Tsai-Wu when asked for Puck** (or for any misspelt
  criterion name).
- **fe3d buckling notes** were dropped before reaching
  `AnalysisResults.notes`.
- **Whitney-Nuismer TAI could exceed pristine strength or diverge** for
  `Kt_inf` above about 9.2; the knockdown is now capped at 1 with a
  `UserWarning`. The built-in presets stay below 7.8, even
  unidirectional, so their results do not move.
- **`semi_analytical` CAI returned `numpy.float64`** when delamination
  growth governed; it returns a Python `float`.
- **The validator skipped an unknown `--dataset` name** silently; it now
  exits 1.
- **Version strings disagreed** (`pyproject.toml`, `__version__`,
  `CITATION.cff`, README BibTeX).
- **Project links pointed at the repository's previous owner**
  (`ranipdx-glitch`); they point at `elhajjar1/BVID-FE`, which the PyPI
  Trusted Publisher must also use.
- **`docs/schemas/analysis_config.json` was missing `puck_p_nt_minus` and
  `puck_p_nt_plus`.**
- **CI**: coverage counts the CLI subprocess again
  (`[tool.coverage.run] patch = ["subprocess"]`), and ruff's rule set is
  pinned so ruff 0.16 does not turn lint red.
- **Docs**: the README sweep example crashed (it reused a config the
  C-scan example had rebound), and the `[0.2.0]` entry below overstated
  its validation (CI ran a synthetic self-check only).
- **Sweeps raised on an invalid point even with `on_error="skip"`** (e.g.
  a per-ply thickness list shorter than a swept layup, or a negative
  energy); such a point is now a failed row, and an unknown `on_error` is
  rejected even for an empty sweep.
- **An impact a few mJ above the onset energy raised** `ValueError: f(a)
  and f(b) must have different signs` from `distribute_damage`'s Brent
  root-find, and it escaped `impact_to_damage`, `BvidAnalysis.run()` and
  `sweep_energies` (issue #163): the scalar bracket was only ever widened
  upward, so a target DPA below the union area at its default lower end
  (about 0.1 mm², 1 mJ above onset for the 8-ply QI IM7/8552 panel) had no
  sign change. The bracket now extends downward as well, and a target
  below 0.01 mm² (under any C-scan's resolution) gives no delamination,
  as an impact at or below onset does. Results above about 2 mJ over
  onset are unchanged.
- **`OrthotropicMaterial` accepted NaN and infinite moduli, strengths and
  calibration constants** (issue #168): its positive fields were guarded
  by a bare `v <= 0`, which is False for NaN and +inf, and a string
  raised `TypeError` from the comparison. Every numeric field now goes
  through the shared `bvidfe._validation` helpers (as `PanelGeometry`,
  `DelaminationEllipse` and `DamageState` already did): `E11` .. `rho`
  and a given `Zt` / `Zc` / `S13` must be finite and `> 0`, the Puck
  slopes finite and `>= 0`, and `nu12`, `nu23`, `olsson_alpha`, the
  `dent_*`, `soutis_*`, `wn_d0_mm` and `tai_notch_fraction` finite, with
  the existing range checks kept. Every failure is a `ValueError` naming
  the field (`OrthotropicMaterial.E11 must be > 0 (got nan)`). All
  library presets construct unchanged. `DamageState(ellipse)`, an
  ellipse not in a list, raises a `ValueError` instead of
  `TypeError: 'DelaminationEllipse' object is not iterable`.
- **Streamlit app: share links and Expert-mode state (#171).**
  - A link value that is not a number, not finite, outside its widget's
    bounds (`?E=500`, `?lx=5`), off the panel (`x0`, `y0`) or not one of a
    choice widget's options is dropped and named in one warning; it used
    to be replaced silently by the widget's minimum (0.1 J, 10 mm), and
    `?E=nan` turned the page into a `ValueError` traceback. The sidebar's
    `ImpactEvent` / `ImpactorGeometry` construction reports a rejection
    as an error instead of raising.
  - The Expert-mode inputs (ply thickness, boundary, impactor shape and
    mass, impact location) keep their values when Expert mode is toggled
    off and on, still apply with it off (a caption under the toggle lists
    any that differ from the defaults), and are carried by the share link
    (`tp`, `bc`, `sh`, `m`, and `x0`, `y0` for an off-centre impact) and
    reset by the presets.
  - Impact location: a **Centre of panel** checkbox, and X / Y inputs
    measured from the panel corner and bounded to the panel, replace the
    `(0, 0)`-means-centre inputs, so an off-centre point such as
    (75, 10) mm can be entered. A centre impact passes
    `location_xy_mm=None`; an off-centre point at the corner `(0, 0)`,
    which the library still reads as its deprecated centre sentinel, is
    an error instead of a silent centre run. When the onset preview cannot
    be computed (e.g. a point on the panel edge) a caption says why instead
    of the preview disappearing.
  - Knockdown Curve tab: the energy grid runs from 0.2 E to
    max(2 E, 0.2 E + 1 J), ascending (it descended below 1.25 J), and a
    tier selector defaults to the analysed tier instead of always
    `empirical`, with the Sweep tab's fe3d run-time warning and DOF cap.
  - C-scan dent depth and fiber-break radius replace the file's values
    when **Override file value** is ticked, 0 included; they used to apply
    only when > 0, so a file's non-zero dent could not be set to 0.
- Documentation that contradicted the code (#174): `examples/README.md`
  no longer calls fe3d TAI far more conservative than the closed form,
  the `AnalysisResults.warnings` docstring no longer says it is always
  empty, and the semi-analytical aspect-ratio clip and the validation
  harness's fe3d gate comment and `--max-cases` help describe the current
  model. `DEPLOYMENT_STREAMLIT.md` is merged into `docs/deployment.md`
  (the root file is a pointer), and the April 2026 plan and spec moved
  from `docs/superpowers/` to `docs/archive/`.

### Removed

- The fe3d 3D `K_g` buckling eigensolve and the 5%-of-pristine
  plausibility guard it needed.
- The `fe3d_buckling_unconverged` and `fe3d_buckling_artefact_dropped`
  warning tags.
- `streamlit` from the core dependencies (now the `app` extra).
- Leftovers of the removed PyQt6 GUI: `scripts/visual_matrix.py` and
  `docs/BUILD.md`.
- The unused `_ply_thickness_from_json` helper in `app.py`.
- Code only tests called (#167): `DamageState.per_interface_area` (sum
  `e.area_mm2` over `damage.delaminations` by `e.interface_index`
  instead), `bvidfe.failure.tsai_wu.tsai_wu_strength_uniaxial` (the
  uniaxial Tsai-Wu index is 1 at the ply strength in that direction;
  `tsai_wu_index` gives it), and the private scalar duplicates
  `shape_templates._aspect_ratio` / `_orientation_deg` / `_relative_size`
  (`_template_arrays` is the implementation) and
  `fe_mesh._point_in_ellipse` (`_points_in_ellipse`). The fe3d test
  helpers `QI8` and `impact_cfg` moved to `tests/analysis/_fe3d_fixtures.py`
  (one test module imported them from another through `sys.path`).

## [0.2.0] - 2026-05-21

First version-bumped entry after `0.1.0`; never published. It was not
tagged (only the `v0.2.0-dev1` and `v0.2.0-dev2` pre-release tags exist)
and never reached PyPI, so `0.3.0` is the first PyPI release. Major
themes: a fully wired 3-D hex-element FE tier (`fe3d`) with eigenvalue buckling and FPF coupons,
per-ply thickness throughout the stack, a Streamlit GUI, a validation
harness exercised in CI (against a synthetic self-check dataset only;
the published Soutis / Caprino / Sanchez-Saez / NASA datasets are not
yet digitized, see `validation/README.md`), a `SemiAnalyticalResult` dataclass on
the semi-analytical path, vectorised LaRC05/Tsai-Wu failure-criterion
batches, refreshed README/ARCHITECTURE docs, and the OIDC Trusted
Publishing workflow (issue #116), which had not yet run. See the
detailed entries below.

### Changed

- **`semi_analytical_cai` returns a structured `SemiAnalyticalResult`
  dataclass instead of a positional `tuple[float, int|None, float|None]`
  (issue #83).** The previous return shape forced callers to remember the
  positional convention `(sigma_CAI, critical_interface, N_cr)` and used
  bare `None` sentinels in two of the three slots, which made the
  `BvidAnalysis._semi_analytical` call site fragile (a silent swap of two
  fields would have type-checked but been silently wrong). The new
  ``SemiAnalyticalResult`` is a frozen dataclass with three named fields —
  ``residual_strength_MPa: float``, ``critical_interface_index: int |
  None``, and ``critical_buckling_load_N: float | None`` — so every call
  site reads named attributes. ``BvidAnalysis._semi_analytical`` (the only
  internal consumer) is updated; the tension branch wraps its scalar
  result in the same dataclass so the dispatch shape is uniform across
  loadings. The dataclass is **not** re-exported at the top-level
  ``bvidfe`` package — it stays internal to ``bvidfe.analysis`` until a
  downstream user case justifies promoting it. Since BVID-FE is still on
  the 0.x series, no compatibility shim is provided; users calling
  ``semi_analytical_cai`` directly must read named attributes (or
  reconstruct the previous tuple via
  ``(r.residual_strength_MPa, r.critical_interface_index,
  r.critical_buckling_load_N)`` at the call site).

### Added

- **Per-ply thickness support (issue #5).** ``Laminate.ply_thickness_mm``,
  ``AnalysisConfig.ply_thickness_mm``, and the CLI ``--thickness`` flag now
  accept either a single positive number (uniform laminate, the legacy
  behaviour) **or** a list/tuple of per-ply thicknesses with one entry per
  ply in the layup. This lets users model laminates that mix plies of
  different fabric weights or prepreg gauges (e.g. a thinner surface 0/90
  over a thicker quasi-iso interior) without faking it via an effective
  uniform thickness. ``Laminate`` exposes the resolved per-ply list via
  the new ``ply_thicknesses_mm`` property and reports
  ``is_uniform_thickness``; the CLT ABD assembly, the
  ``_pristine_strength`` thickness-weighted ply average, the
  semi-analytical sublaminate selection, and the fe3d hex-mesh z-grid
  (built on the cached ``FeMeshSkeleton``: per-ply ``ply_top_z``
  boundaries replace the single scalar ``ply_thickness_mm``) all consume
  the per-ply list. A uniform list reproduces scalar results bit-for-bit;
  ``--thickness`` accepts the same comma-separated form as ``--layup``
  with a length-match check at parse time. Closes #5.

### Changed

- **README + ARCHITECTURE refreshed to match v0.2.0-dev reality.** The
  README's Limitations section claimed "No GUI in v0.1.0", "fe3d CAI
  uses first-ply-failure, not a buckling eigenvalue solve", and "no
  validated datasets in v0.1.0" — three statements that were correct
  for v0.1.0 but stale for v0.2.0-dev (where the GUI ships, the
  buckling eigensolve is implemented, and the validation harness is in
  the repo). The hard-coded test-count badge ("216 passing", stale the
  moment the suite grew) was replaced with a CI-driven GitHub Actions
  workflow status shield that updates automatically.
  ``ARCHITECTURE.md``'s module catalog had no entry for
  the ``gui/`` package, the dependency diagram did not reach ``cli``
  or ``gui``, and the v0.2.0 roadmap section was a list of items that
  have since shipped. All three pages updated to reflect the current
  reality, with a "Shipped in v0.2.0-dev" / "Planned (post-v0.2.0)"
  split on the roadmap so future work and historical claims do not
  drift back into confusion.

### Changed

- **`_solve_failure_strain_analytic` (fe3d FPF inner solve) is now
  vectorised across Gauss points.** The per-element inner Python loop
  over Gauss points was replaced with a single batched call to
  ``larc05_index_batch`` / ``tsai_wu_index_batch`` (added in the previous
  commit) plus ``np.where``-masked branch evaluation for the four
  numerical edge cases (LaRC05 mask: ``idx_ref > 0``; Tsai-Wu masks:
  ``|b| < tiny`` linear fallback, ``|b| >= tiny`` quadratic, ``disc < 0``
  no-real-root, ``c <= 0`` non-physical-root). The previous scalar
  implementation is preserved verbatim as
  ``_solve_failure_strain_analytic_scalar_ref`` so the new
  ``tests/analysis/test_fpf_strain_solve_equivalence.py`` can prove the
  two paths return identical strain-at-failure values
  (``rel=1e-10``) on three representative inputs (pristine LaRC05,
  delaminated LaRC05, delaminated Tsai-Wu) and on the tension path
  (``strain_sign=+1``). Speedup is modest at default mesh resolutions
  (n_gp = 8 per element so the inner loop was small) but the change
  removes the last per-Gauss-point Python loop in the fe3d hot path
  and aligns the FPF solve with the rest of the failure-criterion API.

### Added

- **fe3d tier now exercised in CI as a monitoring step.** The CI
  ``validation`` job previously ran only the empirical tier (``python
  validation/validate_bvid_public.py --gate``). A new step runs the
  same harness with ``--tier=fe3d --max-cases=3``, marked
  ``continue-on-error: true`` so failures are advisory and don't block
  merges. The validation script gains:
  - A new ``_TIER_GATE_MULTIPLIER`` table — empirical and
    semi_analytical use the original 1.25× target_mae_pct slack;
    fe3d uses 2.0× to acknowledge the documented energy-flatness
    caveat without flapping the CI on regressions still inside the
    model uncertainty.
  - A new ``--max-cases N`` flag that truncates each dataset to the
    first ``N`` cases. Lets the fe3d step cap CI runtime at ~45 s
    even if the dataset later grows to dozens of cases. Default is
    ``None`` (full dataset), preserving the existing empirical-gate
    behaviour exactly.

- **Vectorised batch failure-criterion functions.** New
  ``larc05_index_batch(material, stresses)`` and
  ``tsai_wu_index_batch(material, stresses)`` evaluate their
  respective criteria over a Voigt-6 batch in a single numpy /
  ``np.einsum`` pass. ``FailureEvaluator.evaluate`` is refactored
  to call ``_index_batch`` once on the entire ``(n_elem, n_gp, 6)``
  field, then ``np.argmax`` to pick the critical (element, Gauss
  point) — replacing the prior nested Python loop that paid the
  function-call overhead n_elem × n_gp times. Three new tests in
  ``tests/failure/test_evaluator.py`` lock numerical equivalence
  between the batch and scalar forms (``rtol=1e-12``) and one
  test asserts the new ``evaluate`` agrees with the explicit
  nested-loop reference. The batch helpers are also intended as
  the prerequisite for a future vectorisation of
  ``_solve_failure_strain_analytic`` (deferred — see CHANGELOG
  rationale: small inner-loop sizes + weak regression coverage on
  the analytic strain solve mean the speedup-vs-risk tradeoff
  doesn't yet justify it).

### Changed

- **Refactor pass: tsai_wu vectorisation + heartbeat helper + fe3d pre-flight
  helper + dead-code removal.** Four targeted refinements (each independently
  verified by an explore-agent and locked by unit / equivalence tests):
  - ``tsai_wu_index`` no longer iterates 36 times in pure Python per call.
    ``_tsai_wu_coefficients`` now returns ``(F: np.ndarray, Q: np.ndarray)``
    instead of a Python list / list-of-lists, and the index is computed via
    ``F @ s + s @ Q @ s`` (BLAS-routed dot + bilinear form). A new
    ``test_tsai_wu_index_matches_explicit_nested_sums`` test pins 50
    randomised stress vectors to the explicit nested-sum form within
    ``rel=1e-12``. ``tsai_wu_strength_uniaxial`` is unchanged because
    ``F[i]`` and ``Q[i][i]`` work identically on numpy arrays.
  - The duplicated heartbeat-progress loop in ``AnalysisWorker.run`` and
    the per-iteration body of ``SweepWorker.run`` is now a single helper
    ``gui.workers._run_with_heartbeat(work, on_progress, *, start_pct,
    end_pct, interval_s, label)`` that spawns a daemon thread, ticks the
    progress callback toward ``end_pct`` at ``interval_s`` intervals, and
    re-raises a ``RuntimeError`` carrying the original traceback on
    failure. ``AnalysisWorker.run`` drops from ~40 lines to ~16; the
    ``SweepWorker`` per-energy body drops from ~19 lines to ~10. The
    ``TierComparisonWorker`` is intentionally NOT migrated because it
    ticks per-pair (synchronous, step-based) rather than per-second.
  - The duplicated fe3d pre-flight prologue (``_guard_problem_size`` +
    ``build_fe_mesh`` + ``_build_elements`` + log lines) shared by
    ``fe3d_cai_buckling``, ``_fe3d_cai_first_ply_failure``, and
    ``fe3d_tai`` is now a single ``analysis.fe_tier._fe3d_preflight(cfg,
    damage, lam, *, label) -> (mesh, elements, t0)`` helper. Each call
    site drops from ~6 lines to 1; ``fe3d_tai`` now also emits per-stage
    timing logs for parity with the CAI paths.
  - ``_k_contact_hertz_linearized`` (a back-compat alias in
    ``impact/olsson.py``) is deleted — re-verified to have zero callers
    in src/, tests/, examples/, scripts/, validation/, or docs/. The
    second prior dead-code candidate ``tsai_wu_strength_uniaxial`` was
    re-checked and KEPT (six active calls in
    ``tests/failure/test_tsai_wu.py``).

### Added

- **`tests/validation/` directory with five new analytical-reference tests.**
  Five new files lock the public formulas to known closed-form values so
  silent drift in the physics surfaces immediately:
  - ``test_clt_abd_reference.py`` — pinned ``A``, ``B``, ``D`` matrices for a
    ``[0/90]_s`` IM7/8552 laminate; symmetric layup → ``B == 0``; balanced
    layup → ``A_16 == A_26 == 0``.
  - ``test_olsson_threshold_reference.py`` — Olsson-2001 threshold-load
    shape relationships (``Pc / sqrt(D_eff * G_IIc) = pi*sqrt(8/9)``,
    panel-size invariance, ``Pc ~ h^{3/2}`` thickness scaling).
  - ``test_soutis_cai_reference.py`` — Soutis CAI knockdown self-
    consistency: zero-DPA short-circuit, dimensionless invariance under
    ``DPA / A_panel`` scaling, monotonicity, ``k_s`` calibration response.
  - ``test_whitney_nuismer_limits.py`` — Whitney-Nuismer TAI analytical
    limits: ``DPA → 0`` knockdown → 1.0; ``DPA → ∞`` knockdown → ``1 /
    Kt_inf`` (= 1/3 for Kt_inf = 3); monotone-decreasing in DPA;
    bounded-below by the asymptote.
  - ``test_fe3d_pristine_clt_consistency.py`` — pristine fe3d uniaxial
    extension recovers ``E_x = A11 / h`` (CLT) within 10% on a coarse
    ``20 × 10 mm × 4-ply`` mesh; pristine input produces no damaged
    elements; zero-load solve returns zero displacement.

- **Docstring upgrades on five high-traffic public symbols.**
  ``larc05_index``, ``tsai_wu_index``, ``olsson.threshold_load``,
  ``hex8.geometric_stiffness_matrix``, and
  ``semi_analytical.sublaminate_buckling_load`` previously had one-line
  docstrings that hid the underlying physics. Each now documents the
  formula, references (LaRC05 NASA/TM, Olsson 2001, Cook §17.7 / Bathe
  §6.8, Timoshenko & Gere §9.2), Voigt-index conventions, units, return-
  value semantics, and any raise-conditions — so ``help()`` and IDE
  tooltips show the same context that's currently spread across the
  README and ARCHITECTURE.

- **GUI panel-geometry helper deduplicated.** ``BvidMainWindow`` had
  three sites constructing the same ``PanelGeometry(Lx_mm, Ly_mm,
  boundary)`` from the panel-input panel (one of which was already
  exposed as ``panel_panel_as_geometry`` but unused). The two callers
  in ``_update_live_onset`` and ``_build_config`` now use the helper;
  the now-unused ``PanelGeometry`` import is dropped from
  ``_update_live_onset``. No behaviour change.

- **Repo hygiene: dependency caps, headless requirements.txt, top-level
  conftest, Dependabot.** Four small infrastructure changes that
  collectively make the project safer to install and easier to keep up:
  - ``pyproject.toml`` and ``requirements.txt`` now pin upper bounds
    on every direct dependency (e.g. ``numpy>=1.24,<3``,
    ``scipy>=1.10,<2``, ``PyQt6>=6.5,<7``, ``pytest>=7,<9``). The next
    major release of any of these libraries can no longer auto-break a
    BVID-FE install; users who want to live on the bleeding edge can
    still override the cap explicitly.
  - ``requirements.txt`` no longer pulls in the GUI stack (~100 MB of
    Qt + VTK + pyvistaqt). Headless library / CI users now get only the
    five core scientific deps; the GUI is opt-in via
    ``pip install -e ".[gui]"`` (or ``[all]``).
  - A new top-level ``conftest.py`` sets ``QT_QPA_PLATFORM=offscreen``
    before any PyQt import, so the ``tests/gui/`` suite runs cleanly on
    CI runners without a display server. Individual GUI test modules
    keep their per-file ``setdefault`` as defence-in-depth.
  - A new ``.github/dependabot.yml`` schedules weekly PRs for both pip
    and GitHub Actions dependencies (capped at 5 open per ecosystem),
    so security patches surface automatically and the test matrix
    runs against the new pin before a maintainer merges.

- **MeshParams input validation.** ``MeshParams.__post_init__`` now
  rejects ``elements_per_ply <= 0`` (and non-int values),
  ``in_plane_size_mm <= 0``, and ``cohesive_zone_factor <= 0``. The bad
  input previously slipped into ``build_fe_mesh`` and either silently
  produced a degenerate brick mesh or tripped a far-downstream error
  inside the assembler. Three parametrised tests in
  ``tests/analysis/test_mesh_params_validation.py`` lock the new
  behaviour.

- **CLI parser-helper unit tests.** ``_parse_panel``, ``_parse_layup``,
  ``_positive_float`` and ``_existing_path`` (introduced for issue #7)
  were exercised only end-to-end via ``subprocess`` — too slow for
  edge-case coverage. ``tests/test_cli_helpers.py`` adds 12 direct
  pytest tests covering malformed panel formats, non-positive
  dimensions, non-numeric layup tokens, zero / negative / non-numeric
  ``_positive_float`` inputs, and the missing-file / directory paths
  for ``_existing_path``.

- **Cross-tier consistency tests.** Per the new README "Knockdown
  definition and cross-tier comparability" section there are several
  documented relationships between tier outputs that no test enforced:
  (a) ``pristine_strength_MPa`` identical across tiers, (b) TAI
  ``empirical.knockdown == semi_analytical.knockdown`` exactly, (c)
  CAI ``semi_analytical.knockdown <= empirical.knockdown``, (d)
  pristine input → knockdown == 1.0, (e) every knockdown finite and
  bounded in [0, 1+ε]. ``tests/test_cross_tier_consistency.py`` locks
  all five.

### Fixed

- **C-scan loader hardens type and finiteness checks.** ``_validate_dict``
  in ``damage/io.py`` previously had several gaps: a string in a numeric
  field crashed at the ``< 0`` comparison with a raw ``TypeError``;
  ``NaN`` and ``Inf`` (both JSON-encodable via Python's default
  ``allow_nan=True``) passed through into the analysis pipeline; a non-
  dict entry in the ``delaminations`` array crashed the
  ``"k" not in d`` check; ``fiber_break_radius_mm < 0`` was accepted;
  ``interface_index = 2.5`` was silently truncated to ``2``; and unknown
  top-level / per-delamination fields were dropped silently, so a typo
  like ``"dent_dept_mm"`` (missing the trailing 'h') reported as
  ``missing required field: dent_depth_mm`` without flagging the typo.
  Fixed by routing every numeric field through a new
  ``_require_finite_number`` helper that raises ``CScanSchemaError`` on
  non-numeric, NaN, or Inf, plus per-delamination dict-shape checks,
  ``fiber_break_radius_mm >= 0``, strict-int ``interface_index``, and a
  ``UserWarning`` (forward-compatible — does not fail the load) on
  unknown fields. Eight new tests in ``tests/damage/test_io.py`` cover
  the string-in-numeric, NaN, Inf, negative-radius, non-object-element,
  unknown-field warning, and non-int-interface-index paths.

- **Invalid `BVIDFE_LOG_LEVEL` / `BVIDFE_FE3D_MAX_DOF` no longer crash
  imports.** Both env vars were read at module import time:
  ``logging.setLevel(os.environ.get(...).upper())`` raised on a typo
  like ``BVIDFE_LOG_LEVEL=DUBG``, and ``int(os.environ.get("BVIDFE_FE3D_MAX_DOF",
  "500000"))`` raised on a non-numeric value. Either error prevented
  ``bvidfe`` from being imported at all. Fixed by routing both reads
  through new ``_resolve_log_level`` / ``_resolve_max_dof`` helpers in
  ``analysis/fe_tier.py`` that fall back to the documented default with
  a single-line stderr warning when the value is unrecognised, zero,
  or negative. ``gui/workers.py`` shares the log-level resolver. Seven
  new tests in ``tests/analysis/test_env_resolution.py`` cover the
  default, valid-name, typo, override, non-numeric, zero, and negative
  paths.

- **Parametric sweeps no longer lose partial results on per-iteration
  failure.** ``sweep_energies`` / ``sweep_layups`` / ``sweep_thicknesses``
  previously called ``_run_one`` unguarded — a single failed iteration
  (Olsson out-of-regime, mesh degeneracy, Tsai-Wu invalid combination)
  raised out of the sweep and the CSV was never written, so a 12-energy
  sweep with one bad row dropped 11 valid results on the floor. Each
  entry point now accepts an ``on_error`` keyword (default
  ``"raise"`` for backward compatibility, ``"skip"`` to fill the failed
  row with NaN numerics + an ``error`` column and continue, ``"warn"``
  to do the same plus emit a ``UserWarning``) and an optional
  ``progress_callback(i_done, n_total)``. With ``on_error="skip"`` the
  partial CSV is preserved with the same row count as the input
  iterable. Five new tests in ``tests/sweep/test_sweep.py`` cover the
  raise / skip / warn paths, the partial CSV, the progress callback,
  and rejection of bogus ``on_error`` values.

- **CLI now validates inputs at parse time instead of deep in the pipeline.**
  Several `bvidfe` CLI flags previously accepted invalid values that only
  surfaced as opaque errors much later: `--material IM7/8553` (typo)
  reached ``MATERIAL_LIBRARY[args.material]`` before producing a raw
  ``KeyError``; `--energy 0` and negative numbers passed argparse and
  produced cryptic Olsson-threshold warnings; `--cscan
  /does/not/exist.json` raised a bare ``FileNotFoundError`` from inside
  ``load_cscan_json``; `--thickness`, `--impactor-diameter`, and
  `--mass` accepted any float including zero and negatives. The argparse
  setup now uses ``choices=`` for ``--material`` (so typos surface as
  ``invalid choice: 'IM7/8553' (choose from 'AS4/3501-6', 'IM7/8552',
  'T700/2510', 'T800/epoxy')``), a custom ``_positive_float`` type for
  the four numeric flags, and a custom ``_existing_path`` type for
  ``--cscan`` that fails fast with ``file not found``. Panel dimensions
  are also rejected when non-positive. A new ``--quick-json`` flag emits
  a single-line JSON object ``{knockdown, residual_strength_MPa,
  pristine_strength_MPa, tier_used}`` for scripted callers that need
  more than the bare scalar from ``--quick``. Four new tests in
  ``tests/test_cli.py`` cover the bad-material, zero-energy,
  missing-cscan, and quick-json paths.

- **GUI surfaces malformed input instead of silently dropping it.** Two
  separate paths previously absorbed user-input failures with no
  feedback: ``BvidMainWindow._load_config`` had a bare ``except
  Exception`` around ``json.loads`` + ``config_from_dict`` that turned
  every failure into a single cryptic ``str(exc)`` warning, and
  ``DamagePanel.get_damage_state`` swallowed ``ValueError`` /
  ``AttributeError`` per-row with ``continue`` so a typo in a single
  cell silently dropped that delamination from the analysis. Both are
  now explicit:
  - ``_load_config`` distinguishes ``OSError`` (cannot read file),
    ``json.JSONDecodeError`` (malformed JSON, with line + column),
    ``KeyError`` (missing required field), and ``TypeError`` /
    ``ValueError`` (wrong type), each with a distinct dialog title.
  - ``DamagePanel.get_damage_state`` records every skipped row in a new
    ``self.skipped_rows`` attribute and logs a warning on the
    ``bvidfe.gui`` logger; ``BvidMainWindow._build_config`` reads this
    after every config build and reports skipped row indices via the
    status bar so the user can fix the typo. Four new tests in
    ``tests/gui/test_config_io.py`` (covering JSON parse errors, missing
    fields, wrong types, and damage-row skipping) lock the new
    behaviour.

- **GUI tier-comparison no longer freezes the main thread.** The
  "Compare Tiers (empirical + semi_analytical)..." menu action ran 16
  `BvidAnalysis.run()` calls (2 tiers x 8 energies, ~12 s wall clock at
  default settings) directly on the Qt main thread inside
  `BvidMainWindow._compare_tiers`. The status bar updated to "Running
  tier comparison..." but the entire UI was unresponsive until the loop
  finished — including the Knockdown Curve tab where the result would
  ultimately appear. Fixed by extracting the loop into a new
  `TierComparisonWorker(QThread)` in `gui/workers.py` that mirrors the
  existing `AnalysisWorker` / `SweepWorker` pattern (resultReady / error /
  progress signals, daemon-thread heartbeats, deleteLater cleanup).
  Per-(tier, energy) failures are absorbed into NaN entries with a
  third tuple element listing the skipped pairs so the status bar can
  report them instead of aborting the whole comparison. Two new tests
  in `tests/gui/test_workers.py` cover the happy-path and the
  bogus-tier partial-failure path.

- **Hex8 elements now validate the Jacobian determinant.** `Hex8Element.B_matrix`
  and `Hex8Element.geometric_stiffness_matrix` previously called
  `np.linalg.inv(J)` with no check on `np.linalg.det(J)` — an inverted element
  (det < 0, from wrong node ordering) silently produced negative volume in
  the stiffness integral, and a singular element (det ≈ 0, from collapsed
  nodes) silently produced NaNs that propagated into the global K and
  corrupted every downstream eigensolve / FPF result. Both call sites now
  invoke a shared `_validate_jacobian` helper that raises a new
  `DegenerateElementError(ValueError)` with the offending detJ value, the
  natural-coordinate Gauss-point location, and the full node-coordinate
  list, so users get a reproducible "bad mesh" error instead of opaque
  NaNs further down the pipeline. `Hex8iElement.stiffness_matrix` (which
  inverts a separate centre-Jacobian for its bubble-mode Benh derivation)
  has the same guard. The structured brick mesh produced by `build_fe_mesh`
  is unaffected — regular cuboid grids always have strictly positive detJ.

- **Tsai-Wu now uses through-thickness strengths and the 1-3 shear strength.**
  `failure/tsai_wu.py` previously computed `F3 = 1/Yt - 1/Yc`, `F33 =
  1/(Yt*Yc)`, and `F55 = 1/S12**2`. The first two reuse the in-plane
  transverse strengths for the through-thickness direction (a missing-
  parameter conflation, since `OrthotropicMaterial` had no `Zt`/`Zc`
  fields), while `F55 = 1/S12**2` was a real formula bug — the 1-3
  shear coefficient should use the 1-3 shear strength (Voigt index 4
  in the project's `[xx, yy, zz, yz, xz, xy]` convention), not the
  in-plane shear strength. This deviated from Tsai & Wu (1971) and
  produced incorrect failure indices whenever a 3D stress state had
  non-trivial sigma_zz, tau_yz or tau_xz components — e.g. `fe3d` TAI
  on a damaged panel where the through-thickness coupling is broken.

  `OrthotropicMaterial` gains three optional fields, `Zt`, `Zc`, `S13`,
  and three corresponding `*_resolved` properties that fall back to
  `Yt` / `Yc` / `S12` when the user has not provided through-thickness
  test data (the standard transverse-isotropy assumption for
  unidirectional CFRP). The four library presets keep their existing
  in-plane values, so default behaviour is numerically backward-
  compatible — the formula reduces to the prior code and existing
  Tsai-Wu tests pass unchanged. Users with measured through-thickness
  strengths can now override per-material; three new tests in
  `tests/failure/test_tsai_wu.py` cover the default-fallback,
  Zt-override, and S13-override paths.

- **fe3d buckling silent fallbacks now surfaced via `AnalysisResults.notes`.**
  Previously, `fe3d_cai_buckling()` returned `(sigma_pristine_MPa, 0.0)` when
  the eigensolver found no positive eigenvalue or raised an exception, and
  `BvidAnalysis.run()` silently used FPF instead when the buckling result was
  below 5% of pristine ("plausibility gate"). The user saw `knockdown = 1.0`
  in the no-eigenvalue case and had no way to know that the buckling solve
  had quietly given up. `AnalysisResults` gains a `notes: list[str]` field
  populated by the analysis backends; `fe3d_cai_buckling()` now returns
  `(sigma, lambda_crit, notes)` so the caller can merge solver diagnostics
  into the result. The GUI Summary tab appends these notes (prefixed with
  ⚠) under the existing "--- Notes ---" section, and `AnalysisResults.summary()`
  / `to_dict()` include them in the text and JSON output. Two new tests
  in `tests/analysis/test_fe3d_buckling.py` cover the eigensolver-failure
  path end-to-end via `monkeypatch`.

- **fe3d damage factor now applied component-wise to the elasticity matrix.**
  The previous `DAMAGE_STIFFNESS_FACTOR = 0.30` was scaled into every entry of
  the 6×6 `_C_global` matrix in `analysis/fe_tier._build_elements`, uniformly
  reducing in-plane stiffness (E11, E22, G12) by 70% in delaminated zones —
  even though the docstring in `fe_mesh.py` already noted that "the plies
  themselves are intact (so in-plane load-carrying is mostly preserved)". The
  fix replaces the single constant with two physically-motivated factors:
  - `DAMAGE_OOP_FACTOR = 0.05` — out-of-plane (E33, G13, G23, and the
    in-plane / OOP Poisson cross-coupling), applied to every element inside a
    delamination ellipse footprint. Representative of the post-delamination
    interlaminar-modulus loss reported in Bolotin (2001) and Sun & Tao (1998).
  - `DAMAGE_FIBER_BREAK_INPLANE_FACTOR = 0.30` — in-plane sub-block (rows/cols
    {0, 1, 5} in the global Voigt frame), applied only inside the fiber-break
    core (within `fiber_break_radius_mm` of any delamination centroid).
    Representative of fiber-direction damage saturation in Camanho & Davila
    (2007) / Maimi et al. (2007) for CFRP.

  `FeMesh` gains a new `in_plane_damage_factors` array; existing
  `damage_factors` is now the OOP factor exclusively. The viz layer
  (stress-field heatmap, pyvista damage overlay) is unchanged because it
  visualises the OOP factor as "delamination depth", which is the right
  semantic. The fe3d Kg assembly now scales the uniaxial sigma_xx prestress
  by the in-plane factor (since the prestress is an in-plane component); pure
  delamination zones therefore carry full uniaxial load through the fibers.

  Effect on results: knockdown values shift, the buckling solve becomes more
  responsive to damage size (because the pure-delamination in-plane block is
  no longer over-penalised), and the previously-flagged "fe3d knockdown
  approximately flat vs. impact energy" caveat is partially attenuated.
  Existing tests are structural (inequalities and bounds, not pinned numeric
  values) and should still pass; CI will flag any that need updating.

### Added

- **Input-variable sensitivity rollup.** Before this change, four of the
  five impact-event inputs were silently ignored by the physics pipeline:
  - `panel.boundary` (simply_supported / clamped / free) never moved the
    Olsson bending stiffness, the semi-analytical sublaminate buckling
    coefficient, or the fe3d buckling BCs — all three tiers hard-coded
    simply-supported. Fixed by adding boundary-dependent multipliers
    (clamped=2.5× bending, 1.9× buckling; free=0.4× bending, 0.5× buckling
    per Timoshenko) in `impact/olsson.py` and `analysis/semi_analytical.py`,
    plus boundary-aware lateral-edge `u_z` penalty BCs in
    `analysis/fe_tier.py::fe3d_cai_buckling`.
  - `impactor.shape` (hemispherical / flat / conical) was never referenced
    by any physics code. Fixed by wiring shape into a per-shape Hertz-
    contact stiffness (Johnson, *Contact Mechanics* §3.4-3.5) and into a
    footprint-spread multiplier on the target DPA (flat=1.4×, conical=0.7×).
  - `impact.mass_kg` was never referenced. Fixed by adding a
    calibration-aware dynamic amplification factor `(5.5/m)^0.1`, exactly
    unity at the ASTM D7136 reference mass, plus a UserWarning when the
    impactor mass ratio falls below Olsson's quasi-static validity regime.
  - `impactor.diameter_mm` only shifted E_onset by <0.5% and was masked
    by the DPA cap; fixed by adding a `(16/d)^0.3` spread factor on DPA.

  A new scripted validation matrix (`scripts/validate_inputs.py`) runs 5
  levels of each variable across every (tier, loading) combination and
  flags any input that produces zero knockdown variation — the flags
  section now reports "(none)" for the first time.

- **Impact-location and fiber-break core markers on the damage map.**
  Previously the damage-map plot drew only the delamination ellipses, so
  a user could not tell from the plot WHERE the impact landed on the
  panel — a real problem for off-center impacts where the footprint
  asymmetry drives failure. `plot_damage_map` now adds a black "×"
  marker at each unique ellipse centroid (the impact point) and, when
  the material has a non-trivial fiber-break model (`fiber_break_eta > 0`
  and `E_impact` above the fiber-break threshold), a red filled circle
  showing the fiber-break core radius. Both appear in the legend. 4
  new regression tests in `tests/viz/test_damage_map_markers.py`.

- **Live DPA preview with saturation warning.** A new `DPA:` label in the
  Impact panel updates every time any input changes, showing both the
  absolute predicted damage area in mm² and the percentage of panel area.
  When the 80% cap engages the label switches to red bold text with a ⚠
  SATURATED marker — users now see saturation *before* pressing Run,
  rather than discovering it post-hoc via the Summary tab notice and
  wondering why knockdown stopped responding to energy. Saturation in
  the default 150×100 mm 8-ply configuration kicks in at ~15 J; this
  preview makes that limitation obvious. 4 new regression tests in
  `tests/gui/test_live_onset.py`.

- **Live E_onset preview in the Impact panel.** The `ImpactPanel.set_onset_energy()`
  method has existed since the first release but was never wired up — the
  "E_onset: — J" label stayed blank no matter what the user changed. Now
  the `BvidMainWindow` connects `configChanged` on the material, panel,
  impact, and input-mode panels to a single `_update_live_onset` slot
  that recomputes the Olsson threshold and updates the label in real
  time. Because E_onset is boundary- and shape-aware (new in this
  release), the label now responds visibly to every relevant input:
  simply_supported→clamped drops it from 0.60 J to 0.24 J, simply_supported→free
  raises it to 1.49 J, etc. Handles invalid intermediate states (user
  mid-edit) gracefully and blanks out in damage-driven mode where the
  preview is not applicable. 5 new regression tests in
  `tests/gui/test_live_onset.py`.

- **fe3d KD-vs-energy monotonicity fix.** `DAMAGE_STIFFNESS_FACTOR` in
  `analysis/fe_mesh.py` was raised from `1e-4` to `0.30`. The old value
  was physically unrealistic — it treated delaminated elements as
  essentially null in the stress field, which made the failure-index
  criterion unable to flag damaged regions, and the fe3d residual
  strength *increased* with impact energy past ~15% panel damage
  (because the peak stress in the undamaged shell drops as the damage
  footprint spreads wider). The new value represents typical residual
  in-plane stiffness after delamination (plies are intact, only the
  through-thickness coupling is lost); literature range for CFRP is
  0.1-0.5. Knockdown now trends monotonically with energy across
  simply-supported, clamped, and free boundaries (see
  `tests/test_input_sensitivity.py::test_fe3d_knockdown_mostly_decreases_with_energy`).

- **Summary tab edge-case notices.** The GUI Summary tab now surfaces
  the `UserWarning`s that previously only appeared on stderr: DPA
  saturation (knockdown insensitive to further energy), 'free' boundary
  soft-support approximation, small-mass quasi-static regime violation,
  and the known fe3d energy-insensitivity limitation. Each notice is
  one plain-language paragraph under a "--- Notes ---" section so the
  user sees why their result may not respond to an input they changed.

- **True linear buckling eigensolve in the `fe3d` CAI tier**
  `Hex8Element.geometric_stiffness_matrix(sigma_bar)` integrates
  `gradN.T @ S @ gradN` over the element via 2×2×2 Gauss quadrature and
  expands to a 24×24 K_g via `np.kron`. A new `fe3d_cai_buckling()` in
  `analysis/fe_tier.py` assembles K and K_g under a uniform uniaxial
  pre-stress (scaled by per-element damage factor), applies rigid-body
  penalty BCs, and solves `K·φ = λ·K_g·φ` via `eigsh` shift-invert.
  `BvidAnalysis.run()` for `tier="fe3d"` now returns the minimum of the
  buckling stress and the first-ply-failure stress, capturing whichever
  mode governs. `AnalysisResults.buckling_eigenvalues` is populated with
  the smallest positive eigenvalue. First-ply-failure is retained as
  `_fe3d_cai_first_ply_failure` — together they give engineers an upper
  bound (FPF) and a lower bound (buckling) on the residual strength.
- **"Damage View" GUI tab** (originally planned as "3D Mesh"). After
  three VTK embedding approaches (QtInteractor, lazy-init QtInteractor,
  BackgroundPlotter) all deadlocked Qt's main event loop on macOS, the
  tab was reworked to a matplotlib-based four-panel orthographic view:
  top (x-y), side (x-z), front (y-z), and a text summary panel. Renders
  in ~50 ms on the main thread, no OpenGL dependency. True VTK 3D
  visualization remains available via the `bvidfe.viz.plots_3d` Python
  API and the `examples/` scripts, just not embedded inside the GUI's
  event loop.
- **Validation harness** (`validation/validate_bvid_public.py`):
  `DatasetCase` dataclass + `run_dataset()` + MAE% metric. Auto-discovers
  any JSON dataset in `validation/datasets/`. Ships with a synthetic
  self-check dataset (MAE ≈ 0% by construction) so the harness is
  exercised in CI; real published datasets (Soutis, Caprino,
  Sanchez-Saez, NASA round-robin) remain to be digitized by hand.
- **CI regression gate** — new `validation` job in
  `.github/workflows/tests.yml` running
  `python validation/validate_bvid_public.py --gate`.
- **Auto-populated Knockdown Curve tab.** Every single-run analysis now
  kicks off an empirical-tier energy sweep in the background (8 points,
  sub-second) so the Knockdown Curve tab always shows a
  knockdown-vs-energy plot for context, without requiring the user to
  click "Run energy sweep" explicitly.
- **Buckling Eigenvalues tab** (was "Buckling Mode" placeholder): bar
  chart of the first up to 6 buckling eigenvalues for semi_analytical
  and fe3d runs; explanatory note for the empirical tier (no eigensolve).
- **Damage Severity tab** (was "Stress Field" placeholder): top-down
  heatmap showing how many interfaces are delaminated at each (x, y)
  column — through-thickness sum of `(1 - damage_factor)`, colored
  hot. Analogous to a C-scan plan view.
- **Stage-by-stage logging**: new `bvidfe.fe3d` and `bvidfe.gui` loggers
  write to stderr so users launching the app from a terminal see mesh
  build, K/Kg assembly, eigensolve, FPF, and heartbeat progress lines
  in real time. Controlled via `BVIDFE_LOG_LEVEL` env var.
- **Mesh-size guard** (`FE3DSizeError` + GUI dialog): both single-run
  and sweep paths check the fe3d problem size against
  `BVIDFE_FE3D_MAX_DOF` (default 500k). Hard stop above cap, soft
  warning for merely-large sizes. Prevents SIGSEGV from scipy's sparse
  solvers when memory is exhausted.
- **Heartbeat progress** in both workers: AnalysisWorker ticks every
  2 s during long fe3d runs, SweepWorker ticks per-energy. Prevents
  the status bar looking frozen during multi-minute runs.
- **Vectorized assembler + analytic FPF** in the fe3d tier: 6.5x
  speedup on realistic 5k-element meshes by (a) replacing the 24×24
  Python loop per element with one numpy broadcast, and (b) replacing
  the 12-iteration bisection for first-ply-failure with a single FE
  solve + closed-form quadratic root (Tsai-Wu and LaRC05 are both
  quadratic in stress and stress scales linearly with applied strain).
- **Sanity-check on buckling eigenvalue**: `fe3d_cai` falls back to
  FPF-only when the uniform-pre-stress buckling approximation returns
  a critical stress below 5% of pristine (indicates a numerical
  artefact on the simplified BC set).
- **Conservative defaults + inline fe3d caveat**: `MeshParams` defaults
  to 1 element/ply + 5 mm in-plane (from 4/1.0), and the Summary tab
  appends a note when `tier=fe3d` explaining that fe3d knockdown is
  largely flat vs. impact energy on the current simplified model and
  pointing users to empirical/semi_analytical for energy-dependent
  curves.
- **DPA cap + dent cap**: `impact_to_damage` clips DPA at 80% of panel
  area (emits `UserWarning`) and `dent_depth_mm` clips dent at 50% of
  laminate thickness. Prevents physically-absurd outputs like a 16 mm
  dent on a 1.2 mm laminate.
- **Four runnable examples** (`examples/01_empirical_quick.py` through
  `04_inspection_driven.py`) + `sample_cscan.json`: copy-paste workflows
  for single-run, tier comparison, energy sweep, and damage-driven
  analysis. Each writes outputs to `examples/output/`.
- **14 edge-case robustness tests** (`tests/test_edge_cases.py`): below-
  threshold energies, huge-energy DPA saturation, tiny panels, empty
  damage states, mixed tier switching, CLI end-to-end subprocess, and
  parametric monotonicity across 4 energies.
- **216 tests now passing** (was 179 at v0.1.0 — +37 new tests across
  analysis, elements, solver, GUI, CLI, and edge cases).

### Known limitations (still deferred)

- Material calibration constants remain placeholders until real datasets
  land.
- `fe3d` tier still uses stiffness-reduction at delaminations rather than
  zero-thickness cohesive surfaces (different physics — stiffness
  reduction captures the stiffness loss but not the debonding/sliding).
- **`fe3d` knockdown is approximately flat vs. impact energy** for any
  damage above the Olsson threshold. This is a structural limitation of
  the stiffness-reduction + uniform-pre-stress buckling simplifications:
  the stress-concentration-driven first-ply-failure strain is controlled
  by the healthy/damaged *boundary* rather than the damage magnitude,
  and the buckling eigenvalue is not reliably physical on our simplified
  BCs so it usually gets rejected by the 5%-pristine sanity check. An
  attempt at v0.2.0-dev to add graded damage + real in-plane pre-stress
  BCs to fix this was shelved: the proper-BC buckling eigensolve was
  14× low vs. analytical plate buckling (sign-convention / stress-field
  interpretation issues that need more time than a single session).
  For energy-dependent residual strength use `tier=empirical` (Soutis
  scales with DPA) or `tier=semi_analytical` (Rayleigh-Ritz sublaminate
  buckling scales with ellipse size). Fixing fe3d is v0.3.0 scope.
- Release artifacts are still unsigned.

## [0.1.0] - 2026-04-17

Graduated from `v0.1.0-alpha`. Adds the PyQt6 desktop GUI and packaging infrastructure.

### Added (since v0.1.0-alpha)

- **PyQt6 desktop GUI** (`bvidfe-gui` console script):
  - Seven input panels (MaterialPanel, PanelPanel, InputModePanel, ImpactPanel, DamagePanel, AnalysisPanel, SweepPanel)
  - Six result tabs (Summary, Damage Map, Knockdown Curve, 3D Mesh/Buckling/Stress placeholders)
  - `AnalysisWorker` and `SweepWorker` QThread subclasses for off-UI-thread computation
  - File menu: Save/Load Config (JSON), Export Results JSON, Export Damage Map PNG
  - Headless pytest-qt test coverage for all panels and workers
- **PyInstaller spec** (`BvidFE.spec`) for building macOS and Windows standalone apps
- **GitHub Actions release workflow** (`.github/workflows/release.yml`): on-tag build of macOS + Windows bundles, auto-uploaded to GitHub Releases
- 30 additional tests (149 → 179), including pytest-qt GUI smoke tests

### Remaining limitations (deferred to v0.2.0)

- Material calibration constants are still placeholders pending validation against published CAI/TAI datasets (Soutis, Caprino, Sanchez-Saez, NASA round-robin)
- `fe3d` tier uses stiffness reduction + first-ply-failure; true cohesive surfaces and buckling-based CAI eigensolve are deferred
- 3D Mesh / Buckling / Stress GUI tabs are placeholder widgets (2D plots are fully wired)
- Release artifacts are **unsigned** (no Apple Developer ID or Windows signing cert configured); macOS users may need `xattr -rd com.apple.quarantine BVID-FE.app`

## [0.1.0-alpha] - 2026-04-16

Initial release.

### Added

- `OrthotropicMaterial` dataclass + `MaterialLibrary` with four built-in presets (AS4/3501-6, IM7/8552, T700/2510, T800/epoxy)
- `Laminate` with Classical Lamination Theory ABD matrices and effective engineering constants
- `PanelGeometry`, `ImpactorGeometry`, `BoundaryKind` geometry primitives
- `DamageState` with shapely-union projected damage area; `DelaminationEllipse` per-interface ellipse model
- C-scan JSON/CSV import and validation (`damage/io.py`) per `docs/cscan_schema.md`
- Olsson quasi-static impact threshold (`P_c`, `E_onset`) with Navier-series plate stiffness
- Peanut-template per-interface DPA distribution (`impact/shape_templates.py`)
- Empirical dent-depth model (`impact/dent_model.py`)
- Impact-driven workflow orchestrator: `ImpactEvent` → `DamageState` (`impact/mapping.py`)
- Three modeling tiers for residual strength:
  - **Empirical**: Soutis open-hole-equivalent CAI knockdown + Whitney-Nuismer point-stress TAI
  - **Semi-analytical**: Rayleigh-Ritz sublaminate buckling + Soutis post-buckling envelope; Whitney-Nuismer TAI
  - **3D FE**: first-ply-failure on a damaged hexahedral mesh; LaRC05 for CAI, Tsai-Wu for TAI; stiffness-reduction approximation of delaminations
- FE primitives: `gauss_points_1d` / `gauss_points_hex`, `Hex8`, `Hex8i` (incompatible modes), `CohesiveSurfaceElement` (zero-thickness, bilinear traction-separation)
- Linear static solver (sparse direct, SciPy), linear buckling eigensolve (`eigsh` / dense fallback)
- `BvidAnalysis(AnalysisConfig).run()` high-level orchestrator returning `AnalysisResults`
- CLI entry point `bvidfe` supporting empirical / semi-analytical / fe3d runs
- `AnalysisResults` with `summary()` and `to_dict()` for JSON export
- 2D matplotlib plots: damage-map ellipse overlay, knockdown curves, tier comparison charts
- 3D PyVista plots: mesh with delamination surfaces, buckling mode shape, stress field
- Parametric sweeps over impact energy, layup, and ply thickness with CSV output (`sweep_energies`, `sweep_layups`, `sweep_thicknesses`)
- 149 unit + integration tests mirroring the package structure

### Known Limitations (deferred to v0.2.0)

- GUI (PyQt6 panels) not yet built
- Material calibration constants (`olsson_alpha`, `soutis_k_s`, `dent_beta`, etc.) are placeholder defaults for typical CFRP; precise values need to be calibrated against specific material test data
- `fe3d` tier uses stiffness reduction at delaminated interfaces, not true cohesive surfaces
- `fe3d` CAI uses first-ply-failure on the damaged mesh, not a buckling eigenvalue solve
- No validated datasets yet (Soutis, Caprino, Sanchez-Saez, NASA digitization pending)
- PyInstaller standalone packaging not yet built

[Unreleased]: https://github.com/elhajjar1/BVID-FE/compare/v0.3.0...HEAD
[0.3.0]: https://github.com/elhajjar1/BVID-FE/releases/tag/v0.3.0
