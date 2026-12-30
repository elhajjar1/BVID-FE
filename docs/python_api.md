# BVID-FE Python API quick reference

For users who want to script BVID-FE workflows beyond what the Streamlit
app and CLI provide. Covers the public types, typical idioms, and where to
find more.

## Top-level entry points

```python
from bvidfe.analysis import (
    AnalysisConfig,      # config dataclass — material, layup, panel, tier, ...
    BvidAnalysis,        # orchestrator — .run() executes a single analysis
    AnalysisResults,     # result dataclass — knockdown, damage, eigs, notes, ...
    MeshParams,          # fe3d-only mesh resolution (elements_per_ply, in_plane_size_mm)
    FieldResults,        # reserved for fe3d field output; not populated yet (always None)
)
```

The most used types are also re-exported from the package root:
`from bvidfe import AnalysisConfig, AnalysisResults, BvidAnalysis,
MeshParams, ImpactEvent, ImpactorGeometry, PanelGeometry,
MATERIAL_LIBRARY, OrthotropicMaterial, DamageState, DelaminationEllipse,
load_cscan_json`.

The core idiom is:

```python
from bvidfe import AnalysisConfig, BvidAnalysis, ImpactEvent, PanelGeometry

config = AnalysisConfig(material="IM7/8552", layup_deg=[0,45,-45,90,90,-45,45,0],
                        ply_thickness_mm=0.152, panel=PanelGeometry(150, 100),
                        loading="compression", tier="empirical",
                        impact=ImpactEvent(energy_J=10))
result = BvidAnalysis(config).run()
print(f"{result.knockdown:.3f}")   # 0.451
```

## Workflow paths

### Impact-driven (the most common)

```python
from bvidfe.analysis import AnalysisConfig, BvidAnalysis
from bvidfe.impact.mapping import ImpactEvent
from bvidfe.core.geometry import ImpactorGeometry, PanelGeometry

config = AnalysisConfig(
    material="IM7/8552",
    layup_deg=[0, 45, -45, 90, 90, -45, 45, 0],
    ply_thickness_mm=0.152,
    panel=PanelGeometry(Lx_mm=150, Ly_mm=100),
    impact=ImpactEvent(
        energy_J=10.0,
        impactor=ImpactorGeometry(diameter_mm=16),
        mass_kg=5.5,
    ),
    loading="compression",
    tier="empirical",
)
result = BvidAnalysis(config).run()
print(result)
# AnalysisResults(tier='empirical', kd=0.451, sigma=270.9/601.3MPa, dpa=968.4mm2, notes=1, warnings=0)
```

Internally `BvidAnalysis.run()` dispatches `impact_to_damage()` (Olsson
threshold + energy-balance damage area + peanut-template distribution +
dent model) to build a `DamageState`, then runs the selected tier's
residual-strength engine. The predicted damage area is capped at 80% of
the panel area, with a `DPACapClipWarning` (the area and the strength then
no longer change with the energy), and the delaminations are kept
inside the impacted panel. On this panel no damage is predicted below
the onset energy (0.84 J, `result.onset_energy_J`, good to about a factor
of 2); past it the area is about 97 mm² per joule of impact energy, so it
starts at 81 mm²; from about 119 J the footprint fills what the panel can hold (about
11,500 mm², with a `UserWarning`), before the 12,000 mm² cap. A one-ply
layup has no interface to delaminate, so it takes no damage at any energy
(`NoInterfaceWarning`): give the laminate ply by ply.

`ImpactorGeometry` defaults to the ASTM D7136 impactor (`diameter_mm=16.0`,
`shape="hemispherical"`; also `"flat"` and `"conical"`), and `ImpactEvent`
to `mass_kg=5.5` at the panel centre. `PanelGeometry` takes
`boundary="simply_supported"` (default), `"clamped"` or `"free"`. State the
impactor explicitly when you know it: diameter, mass and shape all change
the predicted damage area.

### Inspection-driven (you have a C-scan)

```python
from bvidfe.analysis import AnalysisConfig, BvidAnalysis
from bvidfe.core.geometry import PanelGeometry
from bvidfe.damage.io import load_cscan_json

damage = load_cscan_json("examples/sample_cscan.json")
cscan_config = AnalysisConfig(
    material="IM7/8552",
    layup_deg=[0, 45, -45, 90, 90, -45, 45, 0],
    ply_thickness_mm=0.152,
    panel=PanelGeometry(Lx_mm=150, Ly_mm=100),
    damage=damage,            # note: provide damage OR impact, not both
    loading="compression",
    tier="semi_analytical",
)
cscan_result = BvidAnalysis(cscan_config).run()
print(cscan_result)
# AnalysisResults(tier='semi_analytical', kd=0.442, sigma=265.5/601.3MPa, dpa=1040.8mm2, notes=0, warnings=0)
print(cscan_result.critical_sublaminate)   # 4: the interface whose delamination grows first
```

`DamageState` and `DelaminationEllipse` are the universal handoff types
— see the [C-scan schema](cscan_schema.md) for the JSON format.
`AnalysisConfig` raises `ValueError` unless exactly one of `impact` and
`damage` is set, and for an unknown `tier` or `loading`.
`ply_thickness_mm` may also be a list with one thickness per ply.
`impact_panel` (a `PanelGeometry`, with `impact` only) is the panel the
impact was applied on when it is not the one tested, e.g. a 60 × 60 mm
clamped window and an 80 × 50 mm compression coupon: the damage is mapped
on `impact_panel` and centred on `panel`. For an ASTM D7136 coupon it is
the 125 × 75 mm support window (`PanelGeometry(125, 75)`). It also bounds
the damage footprint: every delamination ellipse is kept inside it,
measured from the impact point. Without `impact_panel` the tested panel
bounds it.

## Configuration reference

`AnalysisConfig` fields (lengths in mm, angles in degrees):

| Field | Default | Meaning |
|---|---|---|
| `material` | required | Preset name from `MATERIAL_LIBRARY` or an `OrthotropicMaterial` |
| `layup_deg` | required | Ply angles in stacking order; `0` is the load direction (x) |
| `ply_thickness_mm` | required | One thickness for every ply, or a list with one per ply (`len(layup_deg)` entries) |
| `panel` | required | `PanelGeometry(Lx_mm, Ly_mm, boundary="simply_supported")`, the tested panel; x is the load direction |
| `loading` | `"compression"` | `"compression"` (CAI) or `"tension"` (TAI) |
| `tier` | `"empirical"` | `"empirical"`, `"semi_analytical"` or `"fe3d"` |
| `impact` | `None` | `ImpactEvent(energy_J, impactor=ImpactorGeometry(), mass_kg=5.5, location_xy_mm=None)`; `location_xy_mm` is the impact point `(x, y)` in mm from the panel corner, strictly inside the panel, and `None` is the panel centre (the old `(0, 0)` centre still works, with a `DeprecationWarning`) |
| `damage` | `None` | A `DamageState` in the frame of `panel` (exactly one of `impact` and `damage`) |
| `mesh` | `None` | `MeshParams` for fe3d; filled with `MeshParams()` when `tier="fe3d"`, ignored by the other tiers |
| `impact_panel` | `None` | The panel the impact was applied on, when it is not `panel` (see above); its `boundary` is the one the impact model uses |
| `transverse_stress_ratio` | `0.0` | **Experimental, unvalidated.** Signed σy/σx of a proportional biaxial load `(σx, σy) = λ·(s, s·β)` (`s` = −1 for compression, +1 for tension), `−1 ≤ β ≤ 1`; every tier supports a nonzero ratio (`"fe3d"` with four FE solves instead of two). See [Biaxial loading](physics_models.md#biaxial-loading) |

`MeshParams` fields (fe3d only):

| Field | Default | Meaning |
|---|---|---|
| `elements_per_ply` | `1` | Hex elements through each ply (a positive `int`) |
| `in_plane_size_mm` | `5.0` | Target element edge; the mesh has `ceil(Lx_mm / size)` × `ceil(Ly_mm / size)` equal elements |
| `cohesive_zone_factor` | `1.0` | Reserved for cohesive surfaces; validated (> 0) but not used |

The first-ply failure index is averaged over a 2.5 mm disk
(`FPF_AVERAGING_RADIUS_MM` in `bvidfe.analysis.fe_tier`), so at the
default 5 mm mesh it is checked element by element; finer meshes average
over neighbouring elements. Check the size of a mesh before running it:

```python
from dataclasses import replace
from bvidfe import MeshParams
from bvidfe.analysis.fe_mesh import estimate_fe_mesh_size

fine = replace(config, tier="fe3d", mesh=MeshParams(in_plane_size_mm=2.5))
print(estimate_fe_mesh_size(fine)["n_dof"])   # 67527 (fe3d refuses more than 150,000)
```

## Results

`AnalysisResults` fields:

| Field | Meaning |
|---|---|
| `residual_strength_MPa` | Damaged strength from the selected tier |
| `pristine_strength_MPa` | Unnotched laminate strength (same for every tier) |
| `knockdown` | `residual_strength_MPa / pristine_strength_MPa` |
| `damage`, `dpa_mm2` | The `DamageState` used and its projected damage area (mm²) |
| `tier_used`, `config_snapshot` | Provenance |
| `buckling_eigenvalues` | Buckling *onset*, not strength, as a one-element list: sublaminate `N_cr` (N/mm) for `semi_analytical` CAI, lower of panel and sublaminate buckling stress (MPa) for `fe3d` CAI; `None` for `empirical`, for TAI (except `semi_analytical` under a lateral compression, `transverse_stress_ratio < 0`, where a film can buckle and grow) and for `semi_analytical` without delaminations |
| `critical_sublaminate` | `semi_analytical` and `fe3d` CAI, and their TAI under a lateral compression (`transverse_stress_ratio < 0`) when a film grows: interface whose delamination grows at the lowest stress; else `None` |
| `notes` | Human-readable diagnostics; fe3d records its raw damaged / undamaged stresses here (and, for CAI, the delamination-growth and whole-panel buckling stresses). Impact-mapping regimes are Python warnings, not notes |
| `warnings` | Every `UserWarning` raised during the run, as `"<WarningClass>: <message>"` (also emitted as Python warnings, under your warning filters). Runs in parallel threads each record their own |
| `field_results` | Always `None` for now |
| `pristine_E11_MPa`, `pristine_E22_MPa`, `pristine_G12_MPa` | CLT membrane moduli of the intact laminate (MPa) in the panel axes (`Ex`, `Ey`, `Gxy` of `Laminate.effective_engineering_constants`), every tier |
| `residual_E11_MPa`, `E11_knockdown` | `fe3d` only: the damaged over undamaged panel's secant axial modulus, in the run's loading sense, applied to `pristine_E11_MPa`; `None` for the closed-form tiers. Not validated against stiffness data ([Residual stiffness](physics_models.md#residual-stiffness)) |
| `residual_E22_MPa`, `E22_knockdown`, `residual_G12_MPa`, `G12_knockdown` | Not computed by any tier yet: `None` |
| `pristine_transverse_stress_MPa`, `residual_transverse_stress_MPa` | Biaxial runs only (`transverse_stress_ratio ≠ 0`, experimental): the signed σy at pristine and damaged failure along the load ray; `None` otherwise. The strength fields are then \|σx\| at failure along the ray |
| `biaxial_interaction_factor` | Biaxial runs only: `residual_strength_MPa` over the same damage's uniaxial residual strength (1 = no effect of the lateral stress); `None` otherwise |
| `onset_energy_J` | Predicted onset energy (J) of the impact, below which no damage is predicted; good to about a factor of 2. `None` for a supplied damage state |
| `first_growth_stress_MPa`, `first_growth_interface` | `semi_analytical` and `fe3d`, in compression and in tension under a lateral compression: the laminate stress (\|σx\|, MPa) at which a delamination starts to grow, and which one. Not a strength and not in the knockdown; tests started at 0.53 to 0.88 of it ([First growth](physics_models.md#first-growth-of-a-delamination)). `None` otherwise |
| `dent_basis` | What the predicted dent `damage.dent_depth_mm` rests on: `"none"` (no dent), `"matrix"` (below the fibre-failure knee), `"fibre"` (past it, with the material's second regime) or `"lower_bound"` (past it without one: the dent is at least this deep and the damage may be visible). `None` for a supplied damage state. See [the dent depth](physics_models.md#impact-to-damage-mapping) |

`result.summary()` returns a printable block and `result.to_dict()` a
JSON-serialisable dict (every field but `field_results`, the damage in the
[C-scan layout](cscan_schema.md) with its `schema_version`; the CLI prints
it). Both halves load back:

```python
from bvidfe import AnalysisConfig
from bvidfe.damage.io import damage_state_from_dict

d = result.to_dict()
assert damage_state_from_dict(d["damage"]) == result.damage   # or --cscan / load_cscan_json
assert AnalysisConfig.from_dict(d["config_snapshot"]) == config
```

`AnalysisConfig.from_dict(d)` takes the field names as keys, a preset
name or a dict of `OrthotropicMaterial` fields for `material`, dicts for
the nested dataclasses (`PanelGeometry.from_dict`, `ImpactEvent.from_dict`,
`MeshParams.from_dict`, ...) and a C-scan dict (`schema_version` optional)
for `damage`, and raises `ValueError` for an unknown or missing key.

## Tier choice

| tier | Runtime | Validation status | Good for |
|---|---|---|---|
| `empirical` | Tens of milliseconds | CAI calibrated (`soutis_k_s` and the default `olsson_alpha`) on two measured datasets: MAE 2.0% (NCAMP AS4/8552) and 8.9% (Lovejoy & Scotti IM7/8552); 4–11% on quasi-isotropic coupons of ASTM size or larger whose strengths nothing is fitted to, and 22% on Hasebe et al.'s T800S/3900-2B coupons (not gated; a constant knockdown scores 30%). **TAI**: the hole for the broken fibres grows with the impact energy (`tai_hole_slope_mm`, `tai_energy_threshold`), fitted to NASA's AS4/3501-6 coupons (4.3% in-sample, 4.9% on a thickness left out); 69% too strong on an independent T300/914 cross-ply series; for the presets without tension data the threshold is the AS4/3501-6 value, an assumption on the cautious side. | Energy sweeps, quick screening. Soutis scales with DPA. |
| `semi_analytical` | About 0.5–3 s (a nonlinear post-buckling solve per candidate interface) | Same datasets: MAE 2.0% and 8.9% (21.5% on Hasebe et al.'s coupons; the Soutis bound governs every coupon of the three). Identical to `empirical` for TAI. | Checking whether delamination growth governs before the Soutis bound; never less conservative than `empirical` for CAI. |
| `fe3d` | Seconds to a minute (two FE solves; about 4 s for the 8-ply 150×100 mm panel at the default 5 mm mesh, about 20 s at 2.5 mm, longer for thick laminates) | **Qualitative** — the damage-zone stiffness is × `fe3d_zone_inplane_factor · (S / 2.5)^−fe3d_zone_severity_exponent` = 0.19 `(S / 2.5)^−0.4`, `S = E / h^1.5` in J/mm^1.5 held within 0.75 to 4.8 (0.19 for a damage state without an impact energy): one rule for every preset, fitted to 33 measured CAI coupons of three materials from five sources (issue #235). At the measured damage areas it is 7.5% off on average on a source left out of the fit; from the impact energy 2.4% (NCAMP) to 15.5% (Lovejoy & Scotti, all too strong) per CAI dataset, 8.7% on average. The run's notes give the factor used. Not run on the measured datasets in CI. **TAI:** the damage zone keeps its fibres in tension (delaminations cut none), and the broken fibres are the closed-form equivalent hole, applied as a notch at the impact site (not meshed): 0.872 against 0.889 on Körbelin et al.'s M21/T800S coupons (MAE 3.5%) and 7.1% on NASA's AS4/3501-6 ones, nearly all on the weak side (both in-sample for the hole), falling with energy 6–11% below the closed-form TAI (0.965 and nearly flat in energy without the hole; 0.335, 62% low, when the zone was softened in every direction) | Stress-field context, damage-through-thickness (CAI). Knockdown falls with damage area but has no notch-size effect. For damage areas below about 1,000 mm² use `MeshParams(in_plane_size_mm=2.5)` or finer: at 5 mm such a zone is under-resolved (knockdown up to about 25% high); at about 1,500 mm² 5 mm is within about 8% of 2 mm. |

## Knockdown semantics

`AnalysisResults.knockdown == residual_strength_MPa / pristine_strength_MPa`.
The pristine strength is the unnotched laminate strength (ply-discount
last-ply failure on classical lamination theory) and is **identical for all
three tiers** — only the residual-strength numerator differs:

- `empirical`: Soutis (CAI; the damage area without the factor for thick layers of same-angle plies) / Whitney-Nuismer point stress on an equivalent hole for the fibre damage (TAI), closed-form.
- `semi_analytical`: `min(Soutis, delamination growth)` for CAI, where
  delamination growth is the far-field stress at which the weakest buckled
  sublaminate grows its delamination; delegates to the empirical TAI model
  (so its TAI knockdown is mathematically identical to `empirical`).
- `fe3d`: `min(delamination growth, first-ply-failure)` for CAI and
  first-ply failure for TAI, each divided by the same quantity on the
  undamaged panel (capped at 1) and applied to the pristine reference.
  First-ply failure runs on a mesh whose damage zone (the delamination
  footprints, every ply) is softened in-plane by a factor that falls with
  the severity of the impact (×0.31 to ×0.15, ×0.19 without an impact
  energy; `fe_mesh.zone_inplane_factor`) with strain-equivalent
  strengths, an element partly inside the zone softened by its area
  fraction; in tension only its matrix-dominated moduli and strengths
  are, its fibres staying intact. The failure index is averaged over a 2.5 mm disk in each layer,
  each element weighted by its overlap with the disk, before it is checked, and the stress is the reaction force at failure
  over the gross section. Buckling onset (Rayleigh-Ritz closed form, issue #129) is
  reported in `result.buckling_eigenvalues` but does not set the strength;
  whole-panel buckling is left out because CAI fixtures carry anti-buckling
  guides, and its stress is recorded in `result.notes`.

Cross-tier expectations:

- For **CAI**, `semi_analytical.knockdown ≤ empirical.knockdown` always
  (the growth stress only lowers the residual). `fe3d` is independent
  and can sit above or below `empirical`.
- For **TAI**, `empirical.knockdown == semi_analytical.knockdown` exactly
  (under a biaxial load with lateral compression, `transverse_stress_ratio
  < 0`, `semi_analytical` can be lower: a laterally compressed film grows);
  `fe3d` differs: it uses the same fibre-damage hole and adds the
  matrix-cracked zone around it, so it falls with energy like the closed
  form and sits 6–11% below it (see the tier table).
- All three are on the same scale and qualitatively comparable, but
  numerical agreement is not guaranteed.

See [Physics Models → Knockdown definition and cross-tier
comparability](physics_models.md#knockdown-definition-and-cross-tier-comparability)
for the full breakdown and the limitations.

## Parametric sweeps

```python
from bvidfe.sweep.parametric_sweep import (
    sweep_energies, sweep_layups, sweep_thicknesses,
)

# Each returns a pandas DataFrame with columns
# [energy_J, knockdown, residual_MPa, pristine_MPa, dpa_mm2, dent_mm,
#  dent_basis, first_growth_MPa, n_delaminations, tier_used, error]
df = sweep_energies(config, energies_J=[5, 10, 15, 20, 25, 30])  # the impact-driven config above
df.to_csv("sweep.csv")
```

`sweep_energies` needs a config with `impact` set. `sweep_layups(config,
layups=[...])` and `sweep_thicknesses(config, ply_thicknesses_mm=[...])`
put `layup` or `ply_thickness_mm` in the first column instead. All three
take `csv_path=` to write the CSV directly (no index column), `on_error=`
(`"raise"` (default), `"skip"` or `"warn"`; a failed point keeps its input,
NaN numbers, `n_delaminations=0`, `dent_basis=""`, `tier_used=""` and the message in
`error`, which is NaN on success; a point whose config fails validation,
such as a layup that does not match a per-ply thickness list, fails the
same way), and `progress_callback=` (called as
`cb(i, n)` or `cb(i, n, inputs)`, where `inputs` is e.g.
`{"energy_J": 10.0}`). `sweep_thicknesses` sets a uniform thickness, so it
replaces a per-ply list. Each impact warning category is shown once per
sweep.

`sweep_transverse_ratios(config, ratios)` sweeps the biaxial ratio
`transverse_stress_ratio` (σy/σx, each in [−1, 1]) at the config's
`loading` and `tier`; it is **experimental and not validated**, like the
field. It takes the same `csv_path=`, `on_error=` and
`progress_callback=` (`inputs` is `{"transverse_stress_ratio": β}`) and
works with impact or C-scan damage. Its columns are
`transverse_stress_ratio`, the columns above (`residual_MPa` and
`pristine_MPa` are |σx| at failure along the load ray), then
`residual_sigma_y_MPa` and `pristine_sigma_y_MPa` (the signed σy at
damaged and pristine failure), `biaxial_interaction_factor` and `error`.
A row equals a `BvidAnalysis` run at that ratio; at β = 0, whose result
fields are `None`, the sweep writes σy = 0 and an interaction factor of
1. For `tier="fe3d"` the sweep keeps the basis solves of the damaged and
the undamaged mesh (they do not depend on the ratio), so any number of
ratios costs four FE solves and two mesh builds (for a loop of your own,
`with bvidfe.analysis.fe_tier.fe3d_basis_cache():` around the runs does
the same). A tier that raises
`NotImplementedError` at a ratio (none at present) is a failed point
under `on_error="skip"` or `"warn"`.
Run it once per `loading` for both halves of the envelope:

```python
from dataclasses import replace
from bvidfe.sweep.parametric_sweep import sweep_transverse_ratios

ratios = [-1, 0, 1]
df_c = sweep_transverse_ratios(config, ratios)   # config is loading="compression"
df_t = sweep_transverse_ratios(replace(config, loading="tension"), ratios)
print(df_c[["transverse_stress_ratio", "residual_MPa", "residual_sigma_y_MPa"]].round(1))
#    transverse_stress_ratio  residual_MPa  residual_sigma_y_MPa
# 0                     -1.0         184.2                 184.2
# 1                      0.0         269.1                   0.0
# 2                      1.0         379.7                -379.7
```

## Visualization

```python
from bvidfe.viz.plots_2d import (
    plot_damage_map,           # ellipse footprints + panel outline
    plot_knockdown_curve,      # single tier
    plot_tier_comparison,      # overlaid multi-tier
    biaxial_envelope_plot,     # (sigma_x, sigma_y) failure points of a ratio sweep
)

fig = plot_damage_map(result.damage, config.panel)
fig.savefig("damage_map.png", dpi=300)
biaxial_envelope_plot(df_c, df_t).savefig("biaxial_envelope.png")   # the ratio sweeps above
```

`plot_knockdown_curve(energies_J, knockdowns, tier_label="")` and
`plot_tier_comparison(energies_J, {"empirical": [...], ...})` take plain
sequences, for example two columns of a sweep DataFrame.
`biaxial_envelope_plot(df_compression=None, df_tension=None)` takes
`sweep_transverse_ratios` frames run with `loading="compression"` (the
σx < 0 half) and `"tension"` (σx > 0), either of them optional: the
pristine envelope in grey and the damaged one in each `tier_used`'s
colour, failed rows left out; experimental and not validated, so not an
allowable. All four return a matplotlib Figure and take `fig=` to draw
into an existing one.

For an interactive 3D view of the damaged hex mesh (the same figure the
Streamlit app's "3D Damage" tab shows), build the mesh and render it with
Plotly:

```python
from bvidfe.analysis.fe_mesh import build_fe_mesh
from bvidfe.viz.plotly_3d import mesh_damage_figure  # FeMesh -> plotly Figure

mesh = build_fe_mesh(config, result.damage)
mesh_damage_figure(mesh).write_html("damage_3d.html")
```

The colour is `1 − damage_factor`, where `damage_factor` is each element's
out-of-plane stiffness factor (0.05 at delaminated interfaces). The
in-plane damage-zone factor is in `mesh.in_plane_damage_factors`, and
the factor on the fibre-direction modulus in tension (1 in every mesh
`build_fe_mesh` builds) in `mesh.fiber_tension_factors`; fe3d TAI's
sub-mesh fibre-damage hole, which carries the broken fibres, an explicit
fibre-break core (`DamageState.fiber_break_radius_mm`) included, is not
in the mesh (see `bvidfe.analysis.fe_tier.tai_fibre_damage_hole`);
`stress_field_figure(mesh, element_scalar, label=...)` renders any
per-element array.

## Animations

`bvidfe.viz.anim` renders 1920 × 1080 videos of the damage (see
[Animations](animations.md) for the scenes and `bvidfe-animate`). Each scene
works in two steps: `build_*` runs the model once and returns a timeline of
its outputs, and drawing a frame at clip time `t` (0 to 1) calls no model.
`preview_frames` draws stills without encoding anything:

```python
from bvidfe import AnalysisConfig, ImpactEvent, PanelGeometry
from bvidfe.viz.anim import build_damage_stack, build_energy_sweep, preview_frames

cfg = AnalysisConfig(material="IM7/8552", layup_deg=[0, 45, -45, 90] * 4,
                     ply_thickness_mm=0.152, panel=PanelGeometry(150, 100),
                     impact=ImpactEvent(energy_J=30))
sweep = build_energy_sweep(cfg, n_energies=12)   # 12 energies and the onset: 13 BvidAnalysis runs
print(len(sweep.keyframes), round(sweep.onset_J, 2))   # 13 3.27
k = sweep.keyframes[-1]                          # the outputs at 30 J
print(round(k.dpa_mm2), round(k.dent_mm, 3), round(k.knockdown, 3))   # 2905 0.286 0.321
stills = preview_frames(sweep, t=(0.0, 0.5, 1.0))   # three (1080, 1920, 4) RGBA arrays
stack = build_damage_stack(cfg)                  # runs the impact mapping only
print(stills[0].shape, len(stack.damage.delaminations))   # (1080, 1920, 4) 15
```

The fe3d load ramp solves the config's fe3d meshes once (two solves; the
config's `tier` is not read) and scales them; its numbers are
`BvidAnalysis.run()`'s with `tier="fe3d"`:

<!-- docs-test: skip (two fe3d solves, about 10 s) -->
```python
from dataclasses import replace
from bvidfe.viz.anim import build_cai_ramp, estimate_render_seconds

ramp = build_cai_ramp(replace(cfg, impact=ImpactEvent(energy_J=20)))
f = ramp.fields                                  # bvidfe.analysis.fe_fields.Fe3dFields
print(f.governing, round(f.residual_strength_MPa, 1), round(f.knockdown, 3))
# first_ply_failure 163.3 0.272
print(round(ramp.max_ratio(ramp.end_stress_MPa), 9))   # 1.0: the first element fails at the end
print(ramp.view.n_faces, round(estimate_render_seconds(ramp)))   # 1124 88
```

The blister solves the post-buckled film of the weakest delamination at
every keyframe stress, from zero to the stress at which it grows (the
config's `tier` is not read; the film is `semi_analytical`'s):

```python
from bvidfe.viz.anim import build_blister

blister = build_blister(cfg, n_buckled=40)       # 30 flat states, then 40 buckled
f = blister.film                                 # bvidfe.analysis.blister_fields.BlisterFilm
print(f.interface_index, f.film_plies, f.side, round(f.h_mm, 3))   # 1 (0, 1) impact 0.304
print(round(f.sigma_cr_MPa, 1), round(f.sigma_g_MPa, 1), f.growth.growth_axis)
# 114.9 378.4 minor: it buckles at 114.9 MPa and grows along its minor axis at 378.4
print(f.governing, round(f.residual_strength_MPa, 1))   # soutis 193.2: run()'s
k = blister.keyframes[-1]                        # the state at growth
print(round(k.G / f.G_c, 6), round(k.w_max_mm, 3))   # 1.0 0.384
```

Rendering a clip takes one to two minutes at 1080p (0.2–0.3 s per frame):

<!-- docs-test: skip (renders seven videos, about seven minutes, and needs ffmpeg) -->
```python
import numpy as np
from bvidfe import load_cscan_json
from bvidfe.viz.anim import (
    AnimationSpec,
    render_blister,
    render_cai_ramp,
    render_damage_stack,
    render_energy_sweep,
    render_tier_comparison,
    render_biaxial_envelope,
)

render_energy_sweep(cfg, energies=np.linspace(2, 40, 80), path="energy_sweep.mp4")
render_damage_stack(cfg, path="damage_stack.mp4", spec=AnimationSpec(duration_s=8))
render_damage_stack(load_cscan_json("examples/sample_cscan.json"),
                    layup_deg=[0, 45, -45, 90, 90, -45, 45, 0], ply_thickness_mm=0.152,
                    path="cscan_stack.gif", spec=AnimationSpec(format="gif"))
render_cai_ramp(cfg, path="cai_ramp.mp4")
render_blister(cfg, path="blister.mp4")
render_tier_comparison(cfg, path="tier_comparison.mp4", fe3d_points=4)
render_biaxial_envelope(cfg, path="biaxial_envelope.mp4")
```

- `render_energy_sweep(cfg, energies=None, path="energy_sweep.mp4", spec=None, *, energy_min=None, energy_max=None, n_energies=None, progress=None)`
  and `render_damage_stack(source, path="damage_stack.mp4", spec=None, *, layup_deg=None, ply_thickness_mm=None, panel=None, intro=True, progress=None)`
  write the clip and return the timeline. `progress(i, n)` is called after
  each frame. The energy sweep takes an impact-driven config of the
  `empirical` or `semi_analytical` tier (`ValueError` otherwise); the
  damage stack a config or a `DamageState`.
- `render_cai_ramp(cfg, path="cai_ramp.mp4", spec=None, *, damage=None, ratio="averaged", progress=None)`
  and `build_cai_ramp(cfg, damage=None, *, ratio="averaged")`: the fe3d
  load ramp. The timeline (`CaiRampTimeline`) holds the fe3d fields
  (`fields`), `stress_at(t)` (fe3d's applied stress), `reported_stress_at(t)`
  (the scale `run()` reports) and `load_ratio(stress)` per element.
  `ValueError` when the 3D view would draw more than
  `bvidfe.viz.anim.scenes.cai_ramp.MAX_FACES` faces (12,000; checked before
  solving), `FE3DSizeError` above the fe3d size cap.
- `render_blister(cfg, path="blister.mp4", spec=None, *, interface_index=None, progress=None)`
  and `build_blister(cfg, interface_index=None, *, n_buckled=240)`: the
  delamination blister. The timeline (`BlisterTimeline`) holds the film
  (`film`, a `BlisterFilm` with the buckling, first-growth and growth
  stresses, `G_c`
  and `run()`'s residual strength) and one keyframe per solved state
  (`keyframes`: the stress, `G_a`, `G_b` and the largest rate `G`, the
  peak deflection and the
  deflection on the drawing grid); `stress_at(t)` and `keyframe_at(t)`
  map the clip time onto them. `ValueError` when there is no
  delamination, `interface_index` is not delaminated, or no film buckles
  under the load (uniaxial tension).
- `render_tier_comparison(cfg, path="tier_comparison.mp4", spec=None, *, energy_max=None, n_energies=32, fe3d_points=0, progress=None)`
  and `build_tier_comparison(cfg, *, energy_max=None, n_energies=32, fe3d_points=0)`:
  the residual strength by mechanism and tier against the impact energy.
  The timeline (`TierComparisonTimeline`) holds one keyframe per energy
  (`keyframes`: the empirical bound, the growth stress and its interface,
  `semi_MPa` and the mechanism that sets it, the damage area and dent),
  the `crossovers` (J), `visible_J` (where the dent reaches the
  detectability threshold), `dent_floor_J` (from where the predicted dent
  is only a lower bound, when that comes first) and the optional `fe3d`
  points. `ValueError`
  for a C-scan config or `fe3d_points` outside 0 to 8; `FE3DSizeError`
  above the fe3d size cap.
- `render_biaxial_envelope(cfg, path="biaxial_envelope.mp4", spec=None, *, tiers=("empirical", "semi_analytical"), n_ratios=21, progress=None)`
  and `build_biaxial_envelope(cfg, tiers=("empirical", "semi_analytical"), *, n_ratios=21)`:
  the biaxial failure envelope, pristine and damaged (experimental, not
  validated). `sweep_transverse_ratios` runs once per tier and loading;
  `cfg.loading`, `cfg.tier` and `cfg.transverse_stress_ratio` are not
  read. The timeline (`BiaxialEnvelopeTimeline`) holds the `rays` by
  angle, each with its `loading`, `beta`, the `pristine` failure point,
  the `damaged` point and `knockdown` per tier (points are signed
  (σx, σy) in MPa); `angle_at(t)` and `ray_at(t)` give the ray drawn and
  the ray whose numbers are printed. `ValueError` for `fe3d` or no tier,
  or `n_ratios` below 3.
- `estimate_render_seconds(timeline, spec=None, frame_seconds=None)`: a
  rough wall time for `encode_timeline`, from the scene's measured frame
  time or the `frame_seconds` you timed (the app times its stills).
- `AnimationSpec(width=1920, height=1080, fps=30, duration_s=10.0, codec="libx264", crf=18, pix_fmt="yuv420p", format="mp4")`:
  `format` is `"mp4"`, `"gif"` (default 640 × 360 at 12 fps), `"png"` (a
  directory of frames) or `"auto"` (MP4 if ffmpeg is found, else PNG with
  an `FFmpegFallbackWarning`). Frames are 16:9 with even sides;
  `ValueError` otherwise.
- `encode_timeline(timeline, path, spec=None, progress=None)` encodes a
  timeline you built, and returns a `RenderResult` (`path`, `format`,
  `width`, `height`, `fps`, `n_frames`, `elapsed_s`, `size_bytes`).
- `find_ffmpeg()` returns the ffmpeg it would use (`BVIDFE_FFMPEG`, then
  matplotlib's `animation.ffmpeg_path`, `PATH`, then `imageio-ffmpeg`), or
  `None`; an MP4 render without one raises `FFmpegNotFoundError`, naming
  the `anim` extra.
- `bvidfe.citation` holds the citation every frame's footer carries
  (`frame_credit()`).

## Failure criteria and building blocks

The ply failure indices take a material and a material-frame Voigt stress
`[σ1, σ2, σ3, τ23, τ13, τ12]` (MPa); an index ≥ 1 means failure:

```python
from bvidfe import MATERIAL_LIBRARY
from bvidfe.failure.tsai_wu import tsai_wu_index
from bvidfe.failure.larc05 import larc05_index
from bvidfe.failure.puck import puck_index

m = MATERIAL_LIBRARY["IM7/8552"]
s = [-800.0, 20.0, 0.0, 0.0, 0.0, 30.0]
print(f"{tsai_wu_index(m, s):.3f} {larc05_index(m, s):.3f} {puck_index(m, s):.3f}")
# 0.705 0.253 0.503
```

`FailureEvaluator(material, criterion)` (`bvidfe.failure.evaluator`;
`criterion` is `"tsai_wu"`, `"larc05"` or `"puck"`) applies one to an
`(n_elem, n_gp, 6)` stress array and reports the maximum index and where
it occurs.

The closed-form pieces behind the tiers can be called directly:

```python
from bvidfe import MATERIAL_LIBRARY, load_cscan_json
from bvidfe.core.laminate import Laminate
from bvidfe.failure.laminate_strength import unnotched_strength
from bvidfe.analysis.semi_analytical import weakest_sublaminate_growth

lam = Laminate(MATERIAL_LIBRARY["IM7/8552"], [0, 45, -45, 90, 90, -45, 45, 0], 0.152)
print(unnotched_strength(lam, "compression"))    # 601.28... MPa (pristine strength)
print(lam.effective_engineering_constants())     # (Ex, Ey, Gxy, nu_xy): 62434 MPa, 62434 MPa, 23885 MPa, 0.307

g = weakest_sublaminate_growth(lam, load_cscan_json("examples/sample_cscan.json"))
print(g.interface_index, g.growth_stress_MPa)    # 4 340.1... MPa

from bvidfe.analysis.semi_analytical import weakest_first_growth

f = weakest_first_growth(lam, load_cscan_json("examples/sample_cscan.json"))
print(f.interface_index, f.stress_MPa, f.front_angle_deg)    # 0 259.4... MPa 90.0
```

`weakest_sublaminate_growth` returns a `SublaminateGrowth` with the
interface, its buckling load (N/mm), the film buckling and growth stresses
and the far-field growth stress (MPa); see
[Physics Models](physics_models.md#semi-analytical-tier).
`weakest_first_growth` returns a `FirstGrowth`: the interface whose front
starts to grow at the lowest stress, that stress in the laminate and in the
film (MPa), where on the front (degrees from x) and the share of shear in
the energy release rate there. It is not a strength; see
[First growth](physics_models.md#first-growth-of-a-delamination).
`first_growth_stress(lam, ellipse)` is the same for one delamination.

The tiers' residual-strength functions take the laminate, the damage and
the pristine strength (MPa):

```python
from bvidfe.failure.soutis_openhole import SOUTIS_REFERENCE_AREA_MM2, soutis_cai
from bvidfe.analysis.semi_analytical import semi_analytical_cai

damage = load_cscan_json("examples/sample_cscan.json")
sigma_0 = unnotched_strength(lam, "compression")
dpa = damage.projected_damage_area_mm2
print(SOUTIS_REFERENCE_AREA_MM2)                  # 15000.0 (the 150 x 100 mm coupon)
print(f"{soutis_cai(lam.material, dpa, SOUTIS_REFERENCE_AREA_MM2, sigma_0):.0f}")   # 266 MPa
r = semi_analytical_cai(lam, damage, sigma_0)
print(f"{r.residual_strength_MPa:.0f}", r.critical_interface_index)   # 266 4
```

`soutis_cai(m, dpa_mm2, A_ref_mm2, sigma_pristine_MPa)` is the empirical
CAI strength `sigma_pristine_MPa / (1 + m.soutis_k_s * (dpa_mm2 /
A_ref_mm2) ** m.soutis_m)`; `BvidAnalysis` passes
`SOUTIS_REFERENCE_AREA_MM2` (15,000 mm², fixed, not the panel area).
`semi_analytical_cai(lam, damage, sigma_pristine_MPa,
A_ref_mm2=SOUTIS_REFERENCE_AREA_MM2, boundary="simply_supported")` returns
a `SemiAnalyticalResult` (`residual_strength_MPa`,
`critical_interface_index`, `critical_buckling_load_N` in N/mm), the
lower of that Soutis bound and the delamination growth stress; `boundary`
is validated but does not change the result (the sublaminate is clamped
by its delamination front; until #132 it scaled the sublaminate buckling
load by 1.9 for clamped and 0.5 for free panels).
`fibre_damage_tai(m, damage, sigma_pristine_MPa, Kt_inf, panel_width_mm)`
(same module) is the TAI counterpart: Whitney-Nuismer point stress on the
hole of `tai_hole(m, damage, panel_width_mm, impact_energy_J=..., thickness_mm=...)`,
times Tan's finite-width factor `finite_width_factor(2R / W, Kt_inf)`; pass
`Kt_inf=lekhnitskii_kt_infinity(lam)` and the panel width across the load
(`panel.Ly_mm`). The hole grows with `impact_energy_J / thickness_mm ** 1.5`
from `m.tai_notch_fraction` × `transverse_damage_width_mm(damage)` up to
that width. Give both keywords for a damage state predicted from an impact
(`BvidAnalysis` does); without them the hole follows the state's
`dent_depth_mm`, which is meant for a measured dent, so a predicted state
passed without its energy does not reproduce `BvidAnalysis`. `whitney_nuismer_tai(m, dpa_mm2, sigma_pristine_MPa, Kt_inf)`
is the earlier model, a hole of the whole damage area in an infinite plate;
no tier uses it.

`impact_to_damage(event, lam, panel)` (`bvidfe.impact.mapping`) is the
impact model on its own, and `save_cscan_json(damage, path)`
(`bvidfe.damage.io`) writes any `DamageState`, for example
`result.damage`, as C-scan JSON for an inspection-driven rerun.

## CLI

`bvidfe` (or `python -m bvidfe.cli`) runs one analysis per tier and prints
the result:

```
bvidfe --material IM7/8552 --layup 0,45,-45,90,90,-45,45,0 --thickness 0.152 \
       --panel 150x100 --loading compression --energy 10 --quick
# 0.451 (printed to six decimals)
```

| Flag | Default | Meaning |
|---|---|---|
| `--material NAME` | required | Preset: `AS4/3501-6`, `AS4/8552`, `IM7/8552`, `T700/2510`, `T800/epoxy`, `T800S/3900-2B` |
| `--layup A,B,...` | required | Comma-separated ply angles in degrees (any finite angle, as in `AnalysisConfig`; `135` is `-45`) |
| `--thickness T` | required | Ply thickness in mm, or a comma-separated list with one per ply |
| `--panel 150x100` | required | Panel size in mm, e.g. `150x100` |
| `--boundary` | `simply_supported` | `PanelGeometry.boundary`: `clamped`, `simply_supported` or `free` |
| `--loading` | `compression` | `compression` or `tension` |
| `--transverse-stress-ratio BETA` | `0.0` | **Experimental, unvalidated** biaxial load: `AnalysisConfig.transverse_stress_ratio`, signed σy/σx in [−1, 1]; every tier |
| `--tier` | `empirical` | One tier, or a comma-separated list such as `empirical,semi_analytical,fe3d` |
| `--energy J` | — | Impact energy in J, `>= 0` (impact-driven); exactly one of `--energy` and `--cscan` |
| `--cscan PATH` | — | C-scan JSON file (inspection-driven) |
| `--impactor-diameter D` | `16.0` | Impactor diameter in mm |
| `--impactor-shape` | `hemispherical` | `hemispherical`, `flat` or `conical` |
| `--mass M` | `5.5` | Impactor mass in kg |
| `--location X Y` | panel centre | Impact point in mm from the panel corner, strictly inside the panel (`ImpactEvent.location_xy_mm`; left out, `None`, is the centre; `0 0` for the centre is deprecated) |
| `--in-plane-size MM` | `5.0` | fe3d `MeshParams.in_plane_size_mm` |
| `--elements-per-ply N` | `1` | fe3d `MeshParams.elements_per_ply` |
| `--quick` | off | Print only the knockdown (6 decimals) |
| `--quick-json` | off | Print `{knockdown, residual_strength_MPa, pristine_strength_MPa, tier_used}` as one-line JSON |
| `--save-damage PATH` | — | Also write the analysed damage state to `PATH` as C-scan JSON (re-run it with `--cscan PATH`) |
| `--list-materials` | — | List the presets (E11, E22, Xt, Xc, Yt, Yc in MPa) and exit |
| `--version`, `-h/--help` | — | Print the version or the help and exit |

Without `--quick` / `--quick-json` the full result is printed as JSON
(`AnalysisResults.to_dict()`). With several tiers the output is a JSON
array, one JSON line per tier (`--quick-json`), or `tier<TAB>knockdown`
lines (`--quick`). `--quick` and `--quick-json` cannot be combined. The
`damage` object of the JSON output is itself a valid `--cscan` file.
Options that would have no effect are usage errors (exit code 2):
`--impactor-diameter`, `--impactor-shape`, `--mass` and `--location`
with `--cscan`, and the two mesh options without `fe3d` in `--tier`.

## Adding a custom material

Presets: `AS4/3501-6`, `AS4/8552`, `IM7/8552`, `T700/2510`, `T800S/3900-2B`, `T800/epoxy`
(`MATERIAL_LIBRARY`, or `bvidfe --list-materials`).

```python
from bvidfe import AnalysisConfig, BvidAnalysis, ImpactEvent, PanelGeometry
from bvidfe.core.material import OrthotropicMaterial

my_mat = OrthotropicMaterial(
    name="my_cfrp",
    E11=150e3, E22=9e3, nu12=0.32,
    G12=4.5e3, G13=4.5e3, G23=3.2e3,
    Xt=2200, Xc=1500, Yt=65, Yc=180, S12=85, S23=55,
    G_Ic=0.27, G_IIc=0.85, rho=1.58e-6,  # rho in kg/mm^3 (1.58 g/cm^3)
    # Optional impact/calibration constants (defaults shown):
    olsson_alpha=0.0765,  # fraction of the impact energy that delaminates (DPA)
    olsson_onset_share=1.0,  # share of the onset energy that counts in it (0: DPA grows from zero)
    olsson_layer_thickness_mm=0.25,  # thicker layers of same-angle plies: larger DPA (0: off)
    soutis_k_s=4.8,       # Soutis CAI constant (calibrated on measured CAI data)
    soutis_m=0.5,         # Soutis exponent
    wn_d0_mm=1.0,         # Whitney-Nuismer characteristic distance
    tai_notch_fraction=0.05,  # smallest TAI hole diameter / footprint width
    tai_hole_slope_mm=11.25,  # TAI hole growth, mm per J/mm^1.5 of E / h^1.5
    tai_energy_threshold=0.85,  # E / h^1.5 at which it starts (AS4/3501-6; calibrate)
    tai_dent_hole_mm=19.0,    # TAI hole of a C-scan: 19.0 * dent^0.87 mm
    tai_dent_exponent=0.87,
    dent_beta=0.044,      # Dent depth d = dent_beta (E - E_onset)^dent_gamma, mm (E in J)
    dent_gamma=0.57,      # Dent-depth exponent (both fitted to measured dents)
    dent_knee_severity=1.0,   # E / h^1.5 past which fibre failure deepens the dent
    dent_fibre_coeff_mm=0.0,  # 0: no second regime, the dent past the knee is a lower bound
)

config = AnalysisConfig(
    material=my_mat,  # pass the object directly instead of a preset name
    layup_deg=[0, 45, -45, 90, 90, -45, 45, 0],
    ply_thickness_mm=0.152,
    panel=PanelGeometry(150, 100),
    impact=ImpactEvent(energy_J=10),
)
print(BvidAnalysis(config).run().knockdown)
```

Moduli and strengths are in MPa, toughnesses `G_Ic` / `G_IIc` in N/mm.
Other optional fields: `Zt`, `Zc`, `S13` (through-thickness strengths;
default to `Yt`, `Yc`, `S12`), `nu23` (transverse Poisson ratio of the fe3d
3D stiffness; defaults to `E22 / (2 G23) - 1`, 0.41 above),
`puck_p_nt_plus` / `puck_p_nt_minus` (0.30 /
0.25), and `fiber_break_eta` / `fiber_break_E_threshold` (fibre-break core,
off by default). The defaults of `soutis_k_s` and `olsson_alpha` are
calibrated against measured CAI data on the 8552-matrix presets (AS4/8552
and IM7/8552), and `olsson_alpha` for T800S/3900-2B (0.0605, with
`olsson_onset_share` = 0), AS4/8552 (0.054) and AS4/3501-6 (0.0393) against
measured damage areas of those materials. AS4/8552 also has its own
`soutis_k_s` (5.5), fitted at measured areas. Set `olsson_alpha` and
`olsson_onset_share` together, and refit `soutis_k_s` when the area changes;
treat the others as defaults. fe3d's damage-zone factor has two,
`fe3d_zone_inplane_factor` (0.19) and `fe3d_zone_severity_exponent` (0.4; 0
for one factor at every impact), fitted to coupons of three materials.
`olsson_layer_thickness_mm` (0.25; 0 turns it off) is the mean thickness of the
layers of same-angle plies above which the damage area grows in proportion
([Impact-to-damage mapping](physics_models.md#impact-to-damage-mapping)).

## Logging

The fe3d tier logs one INFO line at the start and one at the end of each
stage under the `bvidfe.fe3d` logger (the solver's lines under its child
`bvidfe.fe3d.solver`): mesh build, element build, stiffness assembly,
BCs, the linear solve (the solver that produced the answer and its
iterations), first-ply-failure evaluation and the run's result, for the
damaged and the undamaged run alike, with DOF counts and wall time; then
the closed-form buckling stress. The empirical and semi-analytical tiers
do not log. The `bvidfe` CLI and the Streamlit app print these lines to
stderr, and the app also shows them in a status block during an fe3d
run; as a library, bvidfe attaches only a
`NullHandler`, so from Python call
`bvidfe.analysis.fe_tier.enable_stderr_logging()` (or configure `logging`
yourself) to see them.

```bash
BVIDFE_LOG_LEVEL=WARNING bvidfe ...    # DEBUG, INFO (default), WARNING, ERROR
```

## Environment variables

- `BVIDFE_FE3D_MAX_DOF` — hard cap on fe3d problem size (default 150,000).
  Above it `BvidAnalysis.run()` raises `FE3DSizeError`
  (`bvidfe.analysis.fe_tier`). Raise at your own risk: a run needs about
  0.5 GB at 67k DOFs and ~1 GB at 150k, but the direct-solver fallback
  (taken only if the iterative solve fails) needs several times more, and
  an out-of-memory error inside scipy's native code kills the process. A
  value that is not a positive integer falls back to the default with a
  warning on stderr. It is read once, at import.
- `BVIDFE_LOG_LEVEL` — level of the `bvidfe.fe3d` logger; see above. An
  invalid value falls back to `INFO` with a warning on stderr.
- `BVIDFE_FFMPEG` — the ffmpeg executable for MP4 animations, ahead of
  any other (see [Animations](#animations)); a path that is not an
  executable is an error.

## See also

- `examples/01_empirical_quick.py` — minimal end-to-end
- `examples/02_tier_comparison.py` — all three tiers on one damage
- `examples/03_energy_sweep.py` — sweep + plot
- `examples/04_inspection_driven.py` — C-scan JSON loading
- `examples/05_tier_comparison_sweep.py` — empirical vs. semi_analytical over energies
- [C-scan schema](cscan_schema.md) — C-scan JSON format spec
- [Physics Models](physics_models.md) — equations, defaults and limitations
- `validation/README.md` — measured datasets and the `soutis_k_s` and `olsson_alpha` calibration
- `ARCHITECTURE.md` — module dependency graph and data flow
- `CHANGELOG.md` — what changed in each release, with measured effects
