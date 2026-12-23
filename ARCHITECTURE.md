# BVID-FE Architecture

## Module Dependency Diagram

```
core, damage, solver          (no internal dependencies)
  │
  ├─► impact     (core, damage)
  ├─► elements   (core)
  ├─► failure    (core)
  ▼
analysis         (core, damage, elements, failure, impact, solver)
  │
  ├─► viz        (analysis, core, damage; viz.anim also report, sweep)
  ├─► sweep      (analysis, impact)
  ▼
cli.py, app.py   (user-facing entry points; viz/anim/cli.py: bvidfe-animate)
```

`core`, `damage` and `solver` import nothing else from `bvidfe` (`solver`
works on any element objects that provide a stiffness matrix). `analysis`
is the only package that pulls the physics layers together.
The two user-facing entry points are the `bvidfe` CLI (`src/bvidfe/cli.py`)
and the Streamlit web app (`app.py` at the repo root). Both run analyses
through `analysis.BvidAnalysis`; they also import `core`, `damage` and
`impact` directly to build inputs, and `app.py` also uses `sweep` and `viz`
for its sweep tab and plots. The shared `Literal` aliases live in
`bvidfe/_types.py`.

## Module Catalog

| Module | Submodule | Role |
|--------|-----------|------|
| `_types.py` | — | Shared `Literal` aliases `TierName`, `LoadingMode`, `CriterionName`, `BoundaryKind`, `ImpactorShape`, `OnErrorMode` and their runtime-validation frozensets (`_TIER_NAMES`, `_LOADING_MODES`, `_CRITERION_NAMES`, `_BOUNDARY_KINDS`, `_IMPACTOR_SHAPES`, `_ON_ERROR_MODES`), derived from the Literals with `typing.get_args` so the two cannot drift. Each construction point (`AnalysisConfig`, `PanelGeometry`, `ImpactorGeometry`, `FailureEvaluator`, the sweeps' `on_error`) rejects an unknown value with a `ValueError` listing the valid ones. |
| `_diagnostics.py` | — | `warn` (used instead of `warnings.warn` in code that runs inside an analysis) and `record_warnings`, which collects a run's warnings per thread for `AnalysisResults.warnings`; `once_per_category` drops the repeats in a sweep. |
| `core/` | `material.py` | `OrthotropicMaterial` dataclass (moduli, strengths, toughnesses, density in kg/mm^3, impact-mapping and knockdown calibration constants such as `soutis_k_s` = 4.8 and `olsson_alpha` = 0.0765) + the `MATERIAL_LIBRARY` dict with six presets (AS4/3501-6, AS4/8552, IM7/8552, T700/2510, T800S/3900-2B, T800/epoxy). Ported from WrinkleFE. |
| | `laminate.py` | `Laminate`: Classical Lamination Theory ABD matrices, effective engineering constants, flexural rigidity; uniform or per-ply thicknesses. Ported from WrinkleFE. |
| | `geometry.py` | `PanelGeometry`, `ImpactorGeometry`; re-exports `BoundaryKind` (`clamped` / `simply_supported` / `free`) and `ImpactorShape` (`hemispherical` / `flat` / `conical`) from `_types.py`. |
| `impact/` | `olsson.py` | Quasi-static delamination threshold load (`threshold_load`, `π √(32 D* G_IIc / 3)` with Olsson's orthotropic `D*`) and onset energy (`onset_energy`): the energy stored at `P_c` by the plate (large-deflection law `k_b w + k_m w³`, Navier bending plus single-term membrane stiffness) and the contact (Hertz, flat punch or cone); boundary- and impactor-shape-aware. |
| | `shape_templates.py` | Layup-dependent per-interface "peanut" templates that distribute the total DPA into per-interface elliptical delaminations (`distribute_damage`). With `max_half_extent_mm` each ellipse is shrunk, aspect ratio kept, to fit a window about the impact point, and the union is re-solved for the same area. |
| | `dent_model.py` | Empirical dent depth in two regimes (`dent_estimate`, `dent_depth_mm`): a power law of the energy above onset, plus a fibre-failure term past a material's knee of the impact severity `E / h^1.5`; the estimate says what it rests on (`DentEstimate.basis`, a lower bound where the second regime is not measured). Also the fiber-break core radius (`fiber_break_radius_mm`). |
| | `mapping.py` | `ImpactEvent` and `impact_to_damage`: `ImpactEvent` → `DamageState`. The DPA is an energy balance, `olsson_alpha (E − (1 − s) E_onset) / G_IIc` past the onset (`s` = `olsson_onset_share`, 1 by default: the area steps at the onset; `impact_onset_estimate` gives the step), with impactor-mass, shape and diameter corrections and an 80%-of-panel cap. The delaminations are kept inside the impacted panel (`impact_panel`, else `panel`; for an ASTM D7136 coupon the 125 × 75 mm support window), measured from the impact point. |
| `damage/` | `state.py` | `DamageState` dataclass + `DelaminationEllipse`; shapely-union projected damage area. |
| | `io.py` | C-scan JSON import/export and validation (`load_cscan_json`, `save_cscan_json`, `damage_state_from_dict`, `CScanSchemaError`) per `docs/cscan_schema.md`. |
| `elements/` | `hex8.py` | 8-node isoparametric hexahedral element: shape functions, B-matrix, 24x24 stiffness, ply-frame stress (`stress_at_gauss_points_material`); `DegenerateElementError` on non-positive `det(J)`. Used by the `fe3d` tier. |
| | `hex8i.py` | Incompatible-modes hex element (Wilson modes) for improved bending accuracy. Not used by the `fe3d` tier. |
| | `hex8s.py` | `Hex8SolidShellElement`: solid-shell Hex8 for thin-laminate buckling (#132). Incompatible modes (as `hex8i.py`, with the `det J0 / det J` scaling) plus Dvorkin-Bathe assumed transverse shear; geometric stiffness from a per-Gauss-point stress field; stress recovery with the enhanced strain; batched builds over a shared `SolidShellTable` with per-element `C`. Verified on patch tests and pristine SSSS plate buckling (`tests/elements/test_hex8s.py`). Not used by the `fe3d` tier yet. |
| | `gauss.py` | Gauss-Legendre quadrature points and weights: `gauss_points_1d`, `gauss_points_hex`. |
| | `cohesive.py` | Zero-thickness cohesive surface element with a bilinear traction-separation law (pointwise constitutive model only; opening and shear uncoupled). Not used by the `fe3d` tier, which models delaminations by stiffness reduction. |
| `solver/` | `static.py` | `solve_linear_static`: sparse-direct linear static solve (SciPy). |
| | `assembler.py` | COO → CSC global stiffness matrix assembly from element contributions. |
| | `boundary.py` | `BoundaryCondition`, `apply_dirichlet_penalty`, `uniaxial_x_bcs`: penalty-method Dirichlet BCs for displacement-controlled compression and tension; `transverse_platen_bcs`, the y-platen basis solve of a biaxial fe3d run. |
| | `buckling.py` | Generic linear eigenvalue buckling utility (`scipy.sparse.linalg.eigsh`). Not called from the `fe3d` tier since #129; kept, with `elements/hex8s.py`, should FE sublaminate buckling (#132, not planned) be revisited. |
| `failure/` | `laminate_strength.py` | `unnotched_strength(lam, loading)`: unnotched laminate strength by ply-discount last-ply failure on CLT (max-stress per ply, cracked plies keep 1% of E22 and G12). This is `pristine_strength_MPa` for every tier. |
| | `larc05.py` | Minimal LaRC05 composite failure criterion (Hashin-3D reduction); scalar + batch index. |
| | `tsai_wu.py` | Full 3D Tsai-Wu failure criterion with interaction terms; scalar + batch index. |
| | `puck.py` | Puck action-plane inter-fiber failure + max-stress fiber failure; scalar + batch index. |
| | `soutis_openhole.py` | Soutis CAI knockdown (`soutis_cai`; DPA scaled by the fixed 150 × 100 mm ASTM D7137 coupon area `SOUTIS_REFERENCE_AREA_MM2`), Whitney-Nuismer point-stress TAI on an equivalent hole for the fibre damage, which grows with the impact severity `E / h^1.5` or the dent (`tai_hole`), with Tan's finite-width correction (`fibre_damage_tai`; the earlier whole-footprint `whitney_nuismer_tai` is kept) and Lekhnitskii `Kt_inf` (`lekhnitskii_kt_infinity`). |
| | `evaluator.py` | `FailureEvaluator`: applies a registered criterion across an (element, Gauss point) stress field; produces `LaminateFailureReport`. Standalone utility; the `fe3d` tier calls the criterion functions directly. |
| `analysis/` | `config.py` | `AnalysisConfig` + `MeshParams` dataclasses (material, layup, panel, loading, tier, impact or damage; mesh resolution for fe3d). `MeshParams` validates positive `elements_per_ply` / `in_plane_size_mm` / `cohesive_zone_factor` at construction. |
| | `bvid.py` | `BvidAnalysis(AnalysisConfig).run()`: main orchestrator. Resolves the material and damage, computes the pristine strength (`unnotched_strength`), dispatches to the tier, and sets `knockdown = residual / pristine`. For fe3d it runs the tier twice (damaged and undamaged) and applies the ratio to the pristine strength. |
| | `results.py` | `AnalysisResults` dataclass (`residual_strength_MPa`, `pristine_strength_MPa`, `knockdown`, `buckling_eigenvalues`, `critical_sublaminate`, `notes`, `warnings`, `field_results`, ...) with `summary()` and `to_dict()`. `FieldResults` is reserved; `field_results` is always `None` today. |
| | `semi_analytical.py` | Semi-analytical tier. CAI: min of the Soutis knockdown and the far-field stress at which the weakest delamination grows by sublaminate buckling (`weakest_sublaminate_growth`, `sublaminate_growth_stress`: the energy release rate of the post-buckled elliptical film, a nonlinear Rayleigh-Ritz solution (`_PostbuckledFilm`), against a Benzeggagh-Kenane mixed-mode toughness). Also the Rayleigh-Ritz buckling kernels (`sublaminate_buckling_load`, `panel_buckling_load`). TAI: Whitney-Nuismer. |
| | `fe_tier.py` | 3D FE tier. `fe3d_cai` = min(delamination growth from `weakest_sublaminate_growth`, first-ply failure on the damaged mesh); `fe3d_tai` = first-ply failure (Tsai-Wu), with the damage zone softened only in its matrix-dominated moduli (`_build_elements(..., tension=True)`, continuum-damage compliance: the zone's fibres are intact) and the broken fibres as the closed-form equivalent hole, a notch on the elements under it, not meshed (`_tai_fibre_damage_notch`). First-ply failure uses one static solve with analytic load scaling per criterion, effective stresses in the damage zone (`_failure_stress_material`: strain equivalence in compression, stress over damage factor in tension), and the reaction force on the loaded edge over the gross section. `fe3d_cai_buckling` (Rayleigh-Ritz closed form, #129) gives buckling onset for `buckling_eigenvalues` only. Biaxial (experimental): a second, y-platen solve superposed to the load ratio (`_ratio_displacement`); `fe3d_basis_cache` shares the basis solves across ratios. |
| | `fe_mesh.py` | Damaged hexahedral mesh construction from `DamageState`. Carries two per-element factors: `damage_factors` (out-of-plane, `DAMAGE_OOP_FACTOR` inside delamination footprints) and `in_plane_damage_factors` (`zone_inplane_factor(config)`, `DAMAGE_ZONE_INPLANE_FACTOR` = 0.19 at an impact severity `E / h^1.5` of 2.5 and falling with it, fitted to 33 measured CAI coupons, through the thickness over the damage zone, a soft inclusion; multiplied by `DAMAGE_FIBER_BREAK_INPLANE_FACTOR` inside the optional fiber-break core). |
| `viz/` | `plots_2d.py` | Damage-map ellipse overlay (with impact location + fiber-break-core markers), knockdown curves, per-tier comparison charts and the experimental biaxial failure envelope (`biaxial_envelope_plot`) (matplotlib). |
| | `plotly_3d.py` | Plotly 3D figures of the hex mesh coloured by damage factor (`mesh_damage_figure`) or any per-element scalar (`stress_field_figure`), for the Streamlit app. |
| | `style.py` | Styling constants shared by the plots, the validation plots and the animations: the light-surface tokens (`SURFACE`, `TEXT`, ...), the eight-slot `CATEGORICAL` colours with `series_color` / `series_linestyle` (a line style past the third series), fonts, DPI. |
| | `anim/` | 1080p animations (`bvidfe-animate`, `anim/cli.py`): `spec.py` (`AnimationSpec`), `writer.py` (ffmpeg discovery, MP4 / GIF / PNG sinks), `frame.py` (the frame template: title band, caveats, citation footer), `timeline.py` (schedules, easing), and six scenes in `scenes/`: `energy_sweep.py`, `damage_stack.py`, `cai_ramp.py` (the fe3d load ramp, from `analysis/fe_fields.py`), `blister.py` (the post-buckled delamination film, from `analysis/blister_fields.py`), `tier_comparison.py` and `biaxial_envelope.py`. Each scene's `build_timeline` runs the model once; `draw_frame(fig, timeline, t)` calls no model. |
| `citation.py` | — | The citation burned into every animation frame (`frame_credit`), checked against `CITATION.cff` by `tests/test_citation.py`. |
| `report/` | `ncr.py` | Nonconformance Report for the app's Export NCR tab: `recommend_disposition` (proposed MRB path from the knockdown, dent and fibre-break bands; the `KD_*` bands are placeholders, not from a cited standard) and `build_ncr` (Markdown + dict). Pure functions. |
| `sweep/` | `parametric_sweep.py` | `sweep_energies`, `sweep_layups`, `sweep_thicknesses`, `sweep_transverse_ratios` (biaxial ratio, experimental; fe3d basis solves cached per sweep) with `on_error` (`raise`/`skip`/`warn`) and optional `progress_callback`; CSV output, partial-result preserving. |
| `cli.py` | — | `bvidfe` entry point; argparse with `choices=` for `--material` / `--loading` / `--boundary` / `--impactor-shape` (from the library's literals), comma-separated `--tier` list, impact (`--mass`, `--location`, ...) and fe3d mesh options mapped onto `ImpactEvent` / `MeshParams` with the library defaults, custom positive-float / existing-path types, `--quick` (bare scalar) and `--quick-json` (single-line object) output modes, `--list-materials`. |

Outside the package:

| Path | Role |
|------|------|
| `app.py` | Streamlit web app (`streamlit run app.py`): sidebar inputs, tabs for Summary, Damage Map, Knockdown Curve, 3D Damage, Buckling, Damage Severity, Sweep, Export NCR and Animate. |
| `validation/validate_bvid_public.py` | Validation harness: runs each case in `validation/datasets/*.json` through one tier and reports MAE against measured strength; `--gate` fails CI. See `validation/README.md`. |
| `scripts/generate_schemas.py` | Writes `docs/schemas/*.json` from the dataclasses; `--check` fails if they are stale (run in CI). |
| `scripts/self_test.py`, `scripts/benchmark.py`, `scripts/validate_inputs.py` | Install self-test, per-tier timing, and an input-sensitivity sweep. |

## Public API

```python
# Most-used types are re-exported at the top level
from bvidfe import (
    AnalysisConfig, AnalysisResults, BvidAnalysis, MeshParams,
    ImpactEvent, ImpactorGeometry, PanelGeometry,
    MATERIAL_LIBRARY, OrthotropicMaterial,
    DamageState, DelaminationEllipse, load_cscan_json,
)

# The deep import paths work too
from bvidfe.analysis import AnalysisConfig, BvidAnalysis, AnalysisResults
from bvidfe.core.geometry import PanelGeometry, ImpactorGeometry
from bvidfe.impact.mapping import ImpactEvent, impact_to_damage
from bvidfe.damage.state import DamageState, DelaminationEllipse
from bvidfe.damage.io import load_cscan_json, save_cscan_json

# Lower-level access (advanced use)
from bvidfe.impact.olsson import threshold_load, onset_energy
from bvidfe.failure.laminate_strength import unnotched_strength
from bvidfe.failure.soutis_openhole import soutis_cai, fibre_damage_tai
from bvidfe.failure.evaluator import FailureEvaluator
from bvidfe.sweep.parametric_sweep import sweep_energies, sweep_layups, sweep_thicknesses
```

## Data-Flow Diagram

```
  ┌─────────────────────┐     ┌──────────────────────┐
  │   ImpactEvent        │     │   C-scan JSON / dict  │
  │  (energy, impactor,  │     │  (delaminations,      │
  │   mass, location)    │     │   dent, fiber break)  │
  └────────┬────────────┘     └──────────┬────────────┘
           │  impact/mapping.py           │  damage/io.py
           │  Olsson threshold            │  load_cscan_json()
           │  shape_templates DPA         │
           │  dent_model                  │
           └───────────┬──────────────────┘
                       ▼
              ┌─────────────────┐
              │   DamageState   │
              │  delaminations  │
              │  dent_depth_mm  │
              │  dpa_mm2        │
              └────────┬────────┘
                       │  analysis/bvid.py  BvidAnalysis.run()
                       │
                       │  pristine = unnotched_strength()  (failure/laminate_strength.py)
          ┌────────────┼────────────────────┐
          ▼            ▼                    ▼
    empirical    semi_analytical          fe3d
    (Soutis CAI, (min of Soutis and   (hex mesh: min of
    WN TAI; ms)   delamination         delamination growth
                  growth; WN TAI)      and first-ply failure;
                                       damaged / undamaged
                                       run; tens of s)
          │            │                    │
          └────────────┴────────────────────┘
                       ▼
              ┌─────────────────────┐
              │   AnalysisResults   │
              │  residual_strength  │
              │  pristine_strength  │
              │  knockdown          │
              │  damage (echoed)    │
              │  buckling_eigenvals │
              │  critical_sublam.   │
              │  notes / warnings   │
              └─────────────────────┘
```

## Roadmap

### Shipped in v0.2.0
- **Streamlit web app** (`app.py`), which replaced the PyQt6 desktop GUI (#57): sidebar inputs, result tabs, parametric sweeps, shareable URL state.
- **Per-ply thickness** throughout CLT, the closed-form tiers and the fe3d mesh.
- **Component-wise fe3d damage scaling** (in-plane vs out-of-plane) replacing the prior uniform `DAMAGE_STIFFNESS_FACTOR`.
- **Through-thickness strengths and 1-3 shear strength** (`Zt`, `Zc`, `S13`) on `OrthotropicMaterial` with transverse-isotropy fallback to `Yt` / `Yc` / `S12`.
- **Hex8 Jacobian validation** raising `DegenerateElementError` on non-positive `det(J)`.
- **Robust CLI input validation**: `choices=` materials, positive-float numeric flags, existing-path C-scan.
- **Sweep `on_error` / `progress_callback`** preserving partial results on per-iteration failure.
- **Validation harness** in CI, against a synthetic self-check dataset only.

### v0.3.0 (see CHANGELOG)
- **Rayleigh-Ritz closed-form buckling** in the `fe3d` tier (`fe3d_cai_buckling`, delegated to `semi_analytical.panel_buckling_load`, #129), replacing the 3D K_g eigensolve. It reports buckling onset only.
- **Pristine strength** is the unnotched laminate strength from ply-discount last-ply failure (`failure/laminate_strength.py`), not a thickness-weighted ply-strength average.
- **Delamination-growth CAI** in `semi_analytical` and `fe3d`: compression strength is the stress at which a buckled sublaminate grows its delamination, not the stress at which it buckles.
- **fe3d sees impact damage**: soft-inclusion damage zone, strain-equivalent failure stresses, reaction-force first-ply-failure stress, and knockdown = damaged / undamaged fe3d run.
- **AS4/8552 preset** and the first **measured validation datasets** (`ncamp_as4_8552_cai`, `lovejoy_scotti_im7_8552_cai`); `soutis_k_s` calibrated on them (3.5, then 4.7).
- **T800S/3900-2B preset** and the Hasebe et al. CAI dataset (reported, not gated); impactor shape and diameter factors fitted to it.
- **Energy-balance damage area** (`DPA = olsson_alpha (E − E_onset) / G_IIc`, default `olsson_alpha` 0.078 fitted to Lovejoy & Scotti's C-scans) and a **fixed reference area** in the Soutis knockdown; `soutis_k_s` 4.7.
- **Corrected Olsson threshold load** (`π √(32 D* G_IIc / 3)`; it was 3.5× too low), with `olsson_alpha` refitted to 0.0865 (0.0648 for T800S/3900-2B), the conical shape factor to 1.5 and `soutis_k_s` to 4.8.
- **Membrane stiffening in the onset energy**: the plate follows `P = k_b w + k_m w³` (single-term von Kármán membrane stiffness for the panel's edge condition) and the contact energy is integrated exactly; `olsson_alpha` refitted to 0.0855 (0.0605 for T800S/3900-2B) and the conical shape factor to 1.9.
- **Delaminations confined to the impacted panel** (`distribute_damage(max_half_extent_mm=...)`); the NCAMP and Lovejoy & Scotti cases are impacted on the ASTM D7136 125 × 75 mm window.
- **fe3d damage-zone in-plane factor** 0.30 -> 0.20 -> 0.17 -> 0.15, fitted to the first NCAMP, Lovejoy & Scotti quasi-isotropic and Lovejoy & Scotti hard CAI coupons. 0.15 followed the axial damage template (ply angles modulo 180°), `ν23` in the 3D ply compliance and the corrected Olsson threshold, and was kept after the membrane onset and the mid-surface `u_z` restraint; it has the lowest mean error (8.4%; 7.4% before fe3d stopped rescaling the growth stress, #166) but no longer fits both families (Lovejoy & Scotti +1.2% / −3.5%, NCAMP −20.6%). It is fitted on CAI only. In tension it softens only the zone's matrix-dominated moduli (`E22`, `G12`), since delaminations and matrix cracks cut no fibres; softened in every direction, as before, fe3d TAI was about a third of the closed-form TAI and 62% low on the one measured TAI dataset.
- **fe3d damage-zone factor per material** (`OrthotropicMaterial.fe3d_zone_inplane_factor`, read by `fe_mesh.build_fe_mesh`): the Girona AS4/8552 coupons with their C-scan areas want about 0.21, like NCAMP, while Lovejoy & Scotti's IM7/8552 coupons want 0.15, and no severity law (energy per thickness, dent) splits them. AS4/8552 takes 0.219, fitted to the first NCAMP coupon alone, which predicts the Girona coupons out of sample at 5.3% MAE with their C-scan areas (19.6% at 0.15); IM7/8552 and the uncalibrated presets keep 0.15.
- **fe3d damage on the ply compliance in compression too** (`fe_tier._damaged_stiffness`, #205). The stiffness mask it replaces left the through-thickness coupling whole in zone plies that bound no delamination, which made their transverse stiffness negative for four of the six presets. The factors are refitted: AS4/8552 0.219 -> 0.21, IM7/8552 and the default 0.15 -> 0.13 (Girona out of sample 6.0% MAE; Lovejoy & Scotti 7.3%, 3.6% before). A second IM7/8552 laboratory (Sun & Hallett) wants 0.21, so the factor does not follow the material (#235, below).
- **TAI hole that grows with the impact** (`soutis_openhole.tai_hole`, #229): `2R = tai_hole_slope_mm (E / h^1.5 − tai_energy_threshold)` between `tai_notch_fraction` of the footprint width and that width, fitted to Portanova's AS4/3501-6 coupons (4.0%; 91% with the fixed fraction), or `tai_dent_hole_mm · dent^tai_dent_exponent` for a damage state without an impact energy. The threshold is material-dependent and measured for AS4/3501-6 only (T800S/3900-2B: 2.9, a lower bound from one condition; the other presets assume 0.85). The energy is threaded from `AnalysisConfig.impact` (`fe_tier.tai_hole_inputs`), not stored in `DamageState`, so the fibre-break core, the C-scan format and fe3d CAI are untouched.
- **Damage area that steps at the onset** (`OrthotropicMaterial.olsson_onset_share`, #232): `DPA = olsson_alpha (E − (1 − s) E_onset) / G_IIc` past the onset, `s` = 1 for the untoughened epoxies (fitted on 79 areas of seven sources; 1.8 is best, 1 to 3 as good within 3%) and 0 for T800S/3900-2B. `olsson_alpha` refitted to 0.0765 (AS4/3501-6: 0.0393); `soutis_k_s` kept at 4.8. Past the onset the area depends on the energy, the material and the impactor only. The onset energy is good to a factor of 2 (`ONSET_ENERGY_SCATTER`), which results and the NCR flag.
- **AS4/8552's own area and strength constants** (#233): `olsson_alpha` 0.054, fitted to 25 C-scan areas from two laboratories (they were over-predicted 1.4 times), and `soutis_k_s` 5.5, fitted at measured areas; the default 4.8 had been fitted partly to NCAMP's strengths with that area too large. Wide supports are still off, `validation/README.md`.
- **Thick layers of same-angle plies** (`Laminate.thick_layer_factor`, #233): the area law is multiplied by the mean layer thickness over `olsson_layer_thickness_mm` (0.25 mm) above it, held at 0.73 mm. The Soutis bound does not count it (`soutis_openhole.soutis_damage_area_mm2`): the energy law's area without it for an impact (`mapping.impact_strength_area_mm2`, so a footprint that fills the window does not stop the strength from falling), a C-scan's area divided by it. fe3d sees the whole area: González's clustered laminates 17% and 20% → 3% and 4.5% off. Fitted to five sources that vary the layer thickness (`validation/areas/layer_thickness_areas.json`), of one laboratory above 0.27 mm.
- **fe3d damage-zone factor by impact severity** (`fe_mesh.zone_inplane_factor`, #235): `0.19 (S / 2.5)^−0.4`, `S = E / h^1.5` held within 0.75 to 4.8, for every preset, in place of a factor per material. Fitted by `validation/fit_fe3d_zone.py` at the measured areas of 33 coupons from five sources: 6.5% mean error, 7.5% on a source left out, 14.3% before. Lovejoy & Scotti, which the former 0.13 was fitted to, come out 12% too strong at their areas and 16% from the energy. The severity comes from `AnalysisConfig.impact`; a damage state without one takes 0.19.
- **Solid-shell element** `elements/hex8s.py` (Hex8 incompatible modes + assumed transverse shear, #132), verified on SSSS plate buckling; an internal building block, not used by any tier.
- **2D blister delamination growth** in `semi_analytical` (and fe3d where growth governs): the post-buckled elliptical film's energy release rate replaces the straight-sided strip's; with it the Soutis bound or first-ply failure governs every measured coupon.
- **Biaxial in-plane loading** (`AnalysisConfig.transverse_stress_ratio`, #115) in every tier, experimental and not validated, with a ratio sweep, an envelope plot and an app input.
- **fe3d failure-index averaging disk weighted by element overlap** (`_disk_kernel`), so it keeps its area as the mesh is refined.
- CI checks the generated JSON schemas (`scripts/generate_schemas.py --check`) and gates the semi-analytical tier on the measured datasets.

### Planned
- **True cohesive surfaces**: replace the stiffness-reduction approximation with a bilinear traction-separation law in the `fe3d` tier, which would also give fe3d first-ply failure a characteristic length.
- **More validated datasets**: the candidates and what each needs are listed in `validation/README.md` ("Next datasets").
- **Calibrated material constants**: the dent's fibre-failure knee for the presets other than AS4/8552 and AS4/3501-6 (`dent_knee_severity`, `dent_fibre_coeff_mm`), and related parameters against material test data (`soutis_k_s`, `olsson_alpha`, the impactor shape and diameter factors and the fe3d damage-zone factor are done), with held-out data to check them.
- **fe3d on measured data in CI**: CI runs fe3d on three synthetic cases as an ungated smoke run, because each measured coupon takes 40-80 s.

### Not planned
- **FE sublaminate buckling** for fe3d (#132, closed): a windowed buckling model with node-split delaminations on the solid-shell element would feed only the delamination-growth channel, which governs no measured coupon since the 2D blister. The closed-form fixes and the element shipped in v0.3.0; the rest is worth revisiting only with growth-governed data.
