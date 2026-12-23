# BVID-FE

Residual compression (CAI) and tension (TAI) strength of fibre-reinforced
composite laminates with Barely Visible Impact Damage (BVID), from an
impact energy or a C-scan, in three modelling tiers.

## Why this tool?

Low-velocity impacts on composite structures can create internal delaminations
that are invisible to the naked eye yet significantly degrade compression and
tension strength. Engineers certifying composite airframes and pressure vessels
need quick estimates of how much strength is lost and how the knockdown
(residual strength divided by undamaged strength) depends on layup, panel
size, and impact energy. BVID-FE provides three modeling tiers — from
closed-form estimates that run in tens of milliseconds to a 3D
finite-element solution that takes tens of seconds — so the level of
fidelity can be chosen for each stage of the design process.

BVID-FE is the third in a family of defect-specific composite tools, joining
**PorosityFE** (porosity defects) and **WrinkleFE** (fiber waviness). The three
tools share material models, laminate theory, failure criteria, and
documentation conventions.

## Features

- **Two workflow paths** converging on a shared `DamageState`:
    - *Impact-driven*: Olsson quasi-static threshold + energy-balance damage
      area + peanut-template distribution over the interfaces + empirical
      dent model
    - *Inspection-driven*: C-scan JSON import per the documented
      [schema](cscan_schema.md)
- **Three modeling tiers** for residual strength after BVID:
    - *Empirical*: Soutis CAI knockdown + Whitney-Nuismer TAI on an
      equivalent hole for the fibre damage (tens of milliseconds)
    - *Semi-analytical*: buckling-driven delamination growth (Rayleigh-Ritz
      sublaminate buckling + the energy release rate of the post-buckled
      elliptical film (2D blister) + Benzeggagh-Kenane mixed-mode
      toughness, weakest interface governs), capped by Soutis; the
      empirical TAI model (about a second)
    - *3D FE*: first-ply failure on a hexahedral mesh with the damage zone
      modelled as a soft inclusion (fibres intact in tension) and, in
      tension, the closed-form fibre-damage hole as a notch at the impact
      site, normalised by an undamaged fe3d run; LaRC05 for CAI, Tsai-Wu
      for TAI (about 4 s for an 8-ply 150 × 100 mm panel at the default
      5 mm mesh, about 20 s at 2.5 mm; see
      [Tier choice](python_api.md#tier-choice))
- **CAI and TAI loading modes** (Compression-After-Impact and
  Tension-After-Impact)
- **Pristine (unnotched) laminate strength** from classical lamination
  theory with ply-discount last-ply failure, within 0.83–1.14× of NCAMP
  unnotched tension and compression strengths
- **Per-interface ellipse damage model** using `DelaminationEllipse` with
  shapely-union projected damage area
- **Six material presets**: AS4/3501-6, AS4/8552, IM7/8552, T700/2510,
  T800S/3900-2B, T800/epoxy
- **Validation harness** (`validation/`) that scores the tiers against
  four measured CAI datasets (NCAMP AS4/8552 and Lovejoy & Scotti
  IM7/8552, gated in CI; Hasebe et al. T800S/3900-2B and González's
  AS4/8552, reported only) and
  two TAI ones (Körbelin et al. M21/T800S and Portanova AS4/3501-6, reported
  only); see
  [Validation](#validation) below
- **CLI** for single runs, several tiers in one call
  (`--tier empirical,semi_analytical`), and shell pipelines (`--quick`,
  `--quick-json`); see the [CLI reference](python_api.md#cli)
- **Streamlit web app** with sidebar-driven `AnalysisConfig` and result
  tabs — Summary, Damage Map, Knockdown Curve (live empirical sweep around
  the current energy), 3D Damage (Plotly hex mesh coloured by damage
  factor), Buckling (tier-specific buckling indicator: `N_cr` in N/mm for
  `semi_analytical`, `σ_crit` in MPa for `fe3d`), Damage Severity
  (through-thickness sum of per-element `1 − damage_factor`; see
  [Damage severity heatmap](physics_models.md#damage-severity-heatmap)),
  Sweep (CSV-exportable parametric energy sweep), and Export NCR (a
  nonconformance report in Markdown or JSON with a *proposed* disposition
  that a Material Review Board must review). Cached runs, fe3d mesh-size
  guards, JSON/CSV downloads; see [Deployment](deployment.md)
- **Parametric sweeps** over impact energy, layup, or ply thickness with
  CSV output
- **2D plots**: damage map, knockdown curves, tier comparison charts
- **Plotly 3D viz** for the damaged hex mesh (`bvidfe.viz.plotly_3d`)

## Installation

BVID-FE is not on PyPI yet: install the library and the `bvidfe` command
with `pip install git+https://github.com/elhajjar1/BVID-FE.git`, or clone
the repository for the examples, the notebook, the validation harness and
the Streamlit app. [Quickstart → Install](quickstart.md#1-install) has the
commands.

## Validation

Nine measured CAI datasets and two TAI ones are in the repository's
validation harness. The first two (ASTM D7136/D7137) are gated in CI and
in-sample; the calibration did not use the strengths of the other CAI sets:

| Dataset | Material | Coupons | Empirical MAE | Semi-analytical MAE |
| --- | --- | --- | --- | --- |
| NCAMP CAM-RP-2010-002 | AS4/8552 [45/0/-45/90]3s, about 30 J | 7 | 2.0% | 2.0% |
| Lovejoy & Scotti (NASA LaRC 2019) | IM7/8552 quasi-isotropic at 54 J and hard laminate at 68 J | 8 | 8.9% | 8.9% |
| Hasebe et al. 2025 (not gated) | T800S/3900-2B, 8 layups, 3 hemispheres, a flat-ended impactor and a cone, 80 × 50 mm JIS K 7089 coupons, 2–21 J | 343 | 21.5% | 21.5% |
| González 2010 thesis, Girona (not gated) | AS4/8552 quasi-isotropic (unclustered and clustered, 32 and 48 plies) and cross-ply, ASTM D7136/D7137, 19–58 J | 19 | 13.8% | 13.8% |
| Sun & Hallett 2017/2018 (not gated) | IM7/8552 quasi-isotropic, plies blocked in pairs or not, 6–20 J | 12 | 5.3% (3.7% unblocked, 7.0% blocked) | 5.3% |
| Rhead et al. 2011 (not gated) | AS4/8552, three 32-ply laminates at 8 J | 4 | 9.0% | 9.0% |
| Poe et al. 1991, NASA (not gated) | AS4/3501-6 quasi-isotropic, 7 mm, 7–61 J | 7 | 11.4%, all too strong | 11.4% |
| Demuts et al. 1992, US Air Force (not gated) | AS4/3501-6, 48 to 96 plies, 124–136 J (means of 5–8 coupons) | 3 | 33.2%, all too weak | 33.2% |
| Portanova 1995, NASA (not gated) | AS4/3501-6 uniweave, 32 and 48 plies, 10–85 J (means of 2) | 4 | 5.1% | 5.1% |

MAE is the mean absolute error between predicted and measured CAI strength.
For NCAMP and Lovejoy & Scotti the predicted strength is the knockdown
times the model's pristine strength, and the two errors partly cancel:
against NCAMP's measured unnotched compression the knockdown MAE is 4.8%
and 13.7% (the hard laminate's pristine strength is 11.9% high, its
knockdown 17.4% low).
These errors are in-sample: the default Soutis constant `soutis_k_s` = 4.8
and damage-area constant `olsson_alpha` = 0.0765 were fitted to these two
datasets, and AS4/8552's own (5.5 and 0.054) to NCAMP's strengths and to the
areas and strengths of González's four unclustered coupons. The coupons whose
strengths nothing is fitted to give
4–11% on quasi-isotropic laminates of ASTM size or larger, 5–7% on blocked
plies, and 21–47% on cross-plies and on laminates thicker than 6 mm with
visible damage. On the Hasebe coupons the predicted damage area matches the C-scans,
but the tiers beat a constant knockdown (30.3%) only by 7–9 points: the
damage-area-based knockdown misses the strong effect of layup.

**TAI is calibrated on one material.** The hole that stands for the broken
fibres grows with the impact severity `E / h^1.5` above a threshold, fitted
to the only data at several energies and thicknesses (Portanova 1995,
AS4/3501-6, 24 coupons): 4.3% in-sample, 4.9% on a thickness left out. With
a fixed hole the model was 13–30% too strong at barely visible damage and
80–185% above it
([issue #229](https://github.com/elhajjar1/BVID-FE/issues/229)). The
threshold depends on the material: the presets without tension data take
the AS4/3501-6 value, an assumption on the cautious side, and an
independent T300/914 cross-ply series is still 69% too strong. See
[`validation/README.md`](https://github.com/elhajjar1/BVID-FE/blob/main/validation/README.md)
for the data sources and the calibration.

**The predicted dent is a lower bound for most materials once the impact
is severe.** Past a knee of the impact severity, fibre failure under the
impactor deepens the dent several-fold. That regime is fitted to one
AS4/8552 study (within 1.5× typically; the earlier law was 2.7× off and
called 15 of its 23 visible dents barely visible) and carried to
AS4/3501-6. For the other presets and for custom materials the dent past
the knee is reported as a lower bound
([issue #237](https://github.com/elhajjar1/BVID-FE/issues/237)): it is not
proof that damage is barely visible. No strength uses a predicted dent.

Every measured coupon, predicted against measured, with the 1:1 line and a
±15% band (`python validation/plot_validation.py --fe3d`):

![Predicted against measured: residual strength (closed-form tiers and fe3d), knockdown, damage area, dent depth and unnotched strength](validation_plots/validation_overview.png)

## Where to next

- [Quickstart](quickstart.md) — run your first analysis in under a minute.
- [Python API](python_api.md) — script BVID-FE workflows beyond the GUI/CLI.
- [C-Scan Schema](cscan_schema.md) — load inspection data from JSON.
- [Physics Models](physics_models.md) — what each tier solves.
- [Deployment](deployment.md) — publish the Streamlit app to a public URL.

## JSON Schemas

Auto-generated JSON Schemas (draft 2020-12) for the public data contracts are
published with this site:

- [`analysis_config.json`](schemas/analysis_config.json) — `AnalysisConfig`
- [`analysis_results.json`](schemas/analysis_results.json) — `AnalysisResults`

The schemas are regenerated from the in-tree dataclasses by
`scripts/generate_schemas.py`.

## Citation

If you use BVID-FE in your research, please cite the project (see the
[CITATION.cff](https://github.com/elhajjar1/BVID-FE/blob/main/CITATION.cff)
at the repository root).

## License

MIT License. See
[LICENSE](https://github.com/elhajjar1/BVID-FE/blob/main/LICENSE) for
details.
