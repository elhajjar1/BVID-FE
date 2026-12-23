# Quickstart

The fastest path from a fresh clone to a residual-strength estimate.

## 1. Install

```bash
git clone https://github.com/elhajjar1/BVID-FE.git
cd BVID-FE
pip install -e ".[dev]"
```

`pip install git+https://github.com/elhajjar1/BVID-FE.git` installs the
library and the `bvidfe` command alone, without a clone; once 0.3.0 is on
PyPI, `pip install bvidfe` will do the same (`pip install "bvidfe[app]"`
adds Streamlit). The examples, the sample
C-scan, the notebook, the validation harness and the Streamlit app
(`app.py`) are only in the clone.

To also build this documentation site locally, install the `docs` extras:

```bash
pip install -e ".[docs]"
mkdocs serve     # http://127.0.0.1:8000
```

## 2. Try it in Jupyter

The fastest tour of the physics is
[`examples/quickstart.ipynb`](https://github.com/elhajjar1/BVID-FE/blob/main/examples/quickstart.ipynb)
— a runnable notebook that walks through:

- the Olsson quasi-static damage threshold,
- the peanut-template DPA distribution across ply interfaces,
- the Soutis CAI knockdown formula,
- the Whitney-Nuismer TAI point-stress criterion on an equivalent hole for the fibre damage,

with LaTeX derivations and inline Plotly damage map / knockdown sweep / 3D
damage mesh visualisations.

```bash
pip install jupyter
jupyter notebook examples/quickstart.ipynb
```

## 3. Run from Python

```python
from bvidfe.analysis import AnalysisConfig, BvidAnalysis
from bvidfe.core.geometry import PanelGeometry, ImpactorGeometry
from bvidfe.impact.mapping import ImpactEvent

cfg = AnalysisConfig(
    material="IM7/8552",
    layup_deg=[0, 45, -45, 90] * 4,
    ply_thickness_mm=0.152,
    panel=PanelGeometry(Lx_mm=150, Ly_mm=100),
    impact=ImpactEvent(
        energy_J=20,
        impactor=ImpactorGeometry(diameter_mm=16),
        mass_kg=5.5,
    ),
    loading="compression",
    tier="semi_analytical",
)
result = BvidAnalysis(cfg).run()
print(result.summary())
```

This prints:

```text
BVID Analysis Results
  tier_used              : semi_analytical
  pristine_strength_MPa  : 601.3
  residual_strength_MPa  : 220.7
  knockdown              : 0.367
  dpa_mm2                : 1936.7
  dent_depth_mm          : 0.219  (lower bound)
  n_delaminations        : 15
  first_growth_stress_MPa: 296.2 (interface 1; not a strength)
  E11_MPa                : 62434 pristine, residual not modelled by this tier
  E22_MPa                : 62434 pristine, residual not modelled by this tier
  G12_MPa                : 23885 pristine, residual not modelled by this tier
  notes:
    - First growth: the delamination at interface 1 is predicted to start growing at 296.2 MPa, above the residual strength of 220.7 MPa, but it may start lower, from 157.0 MPa. Planted delaminations in tests started to grow at 0.53 to 0.88 of the predicted stress. Growth is not failure: measured impact coupons carried up to 1.5 times it. Where no growth is allowed, substantiate it by test.
    - Dent: at least 0.22 mm, a lower bound. E / h^1.5 = 5.27 J/mm^1.5 is past 3.65, where fibre failure under the impactor can set in, and no dent past it is measured for IM7/8552. On the two materials tested there (AS4/8552, AS4/3501-6) the measured dents of 1 mm or more are 2.4 to 18 times this law. The damage may be visible.
```

`knockdown` is `residual_strength_MPa / pristine_strength_MPa`, and
`dpa_mm2` is the projected damage area. The `E11` / `E22` / `G12` lines
are the laminate's CLT membrane moduli; only the fe3d tier estimates a
residual (E11 only, see [Residual stiffness](physics_models.md#residual-stiffness)).
The pristine strength is the
unnotched laminate strength from classical lamination theory. In this case
the Soutis bound (220.7 MPa) is below the delamination growth stress, so
the semi-analytical result equals the empirical one. Below the onset
energy (about 3.3 J here, `result.onset_energy_J`) no damage is predicted
and the knockdown is 1. That energy is good to about a factor of 2, and the
damage steps to several hundred mm² at it, so within that factor (1.6 to
6.5 J here) `result.notes` says so: a panel reported undamaged there may
be delaminated. The weakest sublaminate here grows its delamination at
about 385 MPa (interface 0). That is the whole front; a first point of a
delamination can grow at about 296 MPa (interface 1,
`result.first_growth_stress_MPa`), which is a limit where no growth is
allowed but not a strength
(see [First growth](physics_models.md#first-growth-of-a-delamination)). The per-interface ellipses are in
`result.damage.delaminations`, the governing interface in
`result.critical_sublaminate`, and the runtime notes in `result.notes`.

The dent is marked a lower bound because 20 J on these 2.4 mm is a severe
impact (`E / h^1.5` = 5.3 J/mm^1.5): past about 3.65 no dent is measured
for IM7/8552, and on the materials where one is, fibre failure under the
impactor makes the dent several times deeper. `result.dent_basis` is then
`"lower_bound"`, and the damage should not be taken as barely visible on
the strength of this number. At 10 J the same panel gives 0.13 mm with
`dent_basis == "matrix"` and no note. See
[the dent depth](physics_models.md#impact-to-damage-mapping).

### Inspection-driven path (C-scan import)

```python
from bvidfe.damage.io import load_cscan_json
from bvidfe.analysis import AnalysisConfig, BvidAnalysis
from bvidfe.core.geometry import PanelGeometry

damage_state = load_cscan_json("examples/sample_cscan.json")

cscan_cfg = AnalysisConfig(
    material="AS4/3501-6",
    layup_deg=[0, 45, -45, 90] * 4,
    ply_thickness_mm=0.125,
    panel=PanelGeometry(Lx_mm=200, Ly_mm=150),
    damage=damage_state,
    loading="compression",
    tier="empirical",
)
cscan_result = BvidAnalysis(cscan_cfg).run()
print(f"Knockdown: {cscan_result.knockdown:.3f}")
# Knockdown: 0.442
```

See the [C-scan schema](cscan_schema.md) for the JSON format.

### Parametric sweep

`sweep_energies` reruns an impact-driven config (here `cfg` from
above) at each energy and returns a pandas DataFrame:

```python
from bvidfe.sweep.parametric_sweep import sweep_energies

results_df = sweep_energies(
    cfg,
    energies_J=[10, 20, 30, 40, 50],
    csv_path="knockdown_vs_energy.csv",
)
print(results_df[["energy_J", "knockdown", "dpa_mm2"]].round(3))
```

### Biaxial loading (experimental, not validated)

`transverse_stress_ratio` adds a lateral stress σy proportional to σx:
the load is `(σx, σy) = λ·(s, s·β)` with `s` the sign of `loading` and
`β` between −1 and 1. No biaxial residual-strength data exist to check
it, so treat the numbers as a trend, never as an allowable. Every tier
supports it. Here an axial
compression with a lateral tension of half its size (β = −0.5), on the
16-ply panel above:

```python
from dataclasses import replace

biax = replace(cfg, tier="empirical", transverse_stress_ratio=-0.5)
biax_result = BvidAnalysis(biax).run()
print(f"|σx| {biax_result.residual_strength_MPa:.1f} MPa, "
      f"σy {biax_result.residual_transverse_stress_MPa:.1f} MPa, "
      f"interaction {biax_result.biaxial_interaction_factor:.3f}")
# |σx| 187.8 MPa, σy 93.9 MPa, interaction 0.851
```

The strengths are |σx| at failure along the load ray, the σy fields are
signed, and `biaxial_interaction_factor` is the residual strength over
the uniaxial residual of the same damage (220.7 MPa here): the lateral
tension costs 15%. `sweep_transverse_ratios` runs a list of ratios, one
`loading` at a time, and `biaxial_envelope_plot` draws the pristine and
damaged failure points of both halves:

```python
from bvidfe.sweep.parametric_sweep import sweep_transverse_ratios
from bvidfe.viz.plots_2d import biaxial_envelope_plot

ratios = [-1, -0.5, 0, 0.5, 1]
df_compression = sweep_transverse_ratios(biax, ratios)
df_tension = sweep_transverse_ratios(replace(biax, loading="tension"), ratios)
print(df_compression["biaxial_interaction_factor"].round(3).tolist())
# [0.685, 0.851, 1.0, 1.17, 1.411]
biaxial_envelope_plot(df_compression, df_tension).savefig("biaxial_envelope.png")
```

In the app, the same input is **σy/σx (experimental)** under Analysis,
and the Sweep tab's **σy/σx ratio** sweep draws the envelope. See
[Biaxial loading](physics_models.md#biaxial-loading) for the models and
their assumptions.

### Which tier?

| Tier | Runtime | Validation status | Use it for |
|---|---|---|---|
| `empirical` | Tens of milliseconds | CAI calibrated on two measured datasets (NCAMP AS4/8552 and Lovejoy & Scotti IM7/8552; in-sample MAE 1.8% and 8.9%, about 6–9% cross-dataset). 22% on Hasebe et al.'s T800S/3900-2B coupons (reported, not gated). **TAI**: the hole for the broken fibres grows with the impact energy, fitted to NASA's AS4/3501-6 coupons (4.3% in-sample, 4.9% on a thickness left out); 69% too strong on an independent T300/914 cross-ply series; for the presets without tension data the fibre-damage threshold is the AS4/3501-6 value, an assumption on the cautious side. | Screening, energy sweeps, design trade studies |
| `semi_analytical` | About 0.5–3 s (a nonlinear post-buckling solve per candidate interface) | Same CAI datasets and errors (the Soutis bound governs every one of their coupons, and of Hasebe et al.'s: 22%). TAI identical to `empirical` (except under a lateral compression, see the biaxial row). | Checking whether delamination growth governs (thin laminates of low toughness) |
| `fe3d` | About 4 s for an 8-ply 150 × 100 mm panel at the default 5 mm mesh (two FE solves), about 20 s at 2.5 mm; longer for thick laminates | **Qualitative.** Its damage-zone stiffness is a material constant fitted in-sample to measured CAI coupons: IM7/8552 to Lovejoy & Scotti (within 5%), AS4/8552 to one NCAMP coupon, which predicts the Girona AS4/8552 coupons out of sample at 6.0% MAE with their C-scan areas (20.8% at the IM7/8552 value, 0.13); the other presets take the IM7/8552 value, uncalibrated. On the other sets it is not fitted to it is too weak in compression, by 18–21% on average, and the IM7/8552 value does not carry over to a second laboratory (issue #235). Not run on the measured datasets in CI. **TAI** keeps the zone's fibres intact (delaminations cut none) and takes the broken fibres from the closed-form equivalent hole, so it follows the closed-form TAI, 6–11% below it: 7.7% MAE on NASA's AS4/3501-6 coupons, all on the weak side, and 3.6% on the M21/T800S ones; both sets are in-sample for the hole. Use a 2.5 mm mesh or finer for damage areas below about 1,000 mm², and 1.25 mm for a zone under about 20 mm across in a coupon only 30–40 mm wide | Stress-field context and damage through the thickness; not for allowables |
| Biaxial (`transverse_stress_ratio ≠ 0`), every tier | As the tier (`semi_analytical` CAI about twice: it also solves the uniaxial growth; `fe3d` about twice: four FE solves instead of two, which a `sweep_transverse_ratios` shares across its ratios) | **Experimental, not validated**: no biaxial residual-strength data exist to validate it. The pristine envelope is CLT ply discount along the load ray, the empirical CAI knockdown is assumed independent of the ratio, and TAI adds the Lekhnitskii lateral-stress term at the hole. `semi_analytical` adds the film's lateral stress to the sublaminate buckling and 2D blister growth; in tension a laterally compressed film can grow, so its TAI can fall below `empirical`'s. `fe3d` superposes two linear solves (x platens with free y edges, y platens) to the ratio of the face-averaged stresses, softens its damage zone for the sense of σx alone and takes `semi_analytical`'s growth stress ([Biaxial loading](physics_models.md#biaxial-loading)) | How a lateral stress might move the residual strength: `AnalysisConfig.transverse_stress_ratio`, the CLI's `--transverse-stress-ratio`, the `sweep_transverse_ratios` sweep and `biaxial_envelope_plot`, and the app's **σy/σx (experimental)** input and ratio sweep; not for allowables |

See [Python API → Tier choice](python_api.md#tier-choice) and
[Physics Models](physics_models.md) for what each tier solves.

## 4. Run from the command line

```bash
bvidfe --material IM7/8552 \
       --layup "0,45,-45,90,90,-45,45,0" \
       --thickness 0.152 \
       --panel 150x100 \
       --loading compression \
       --energy 10
```

All lengths are in **millimetres**. `--panel` is `<Lx>x<Ly>` (literal `x`
separator, no spaces — e.g. `150x100` is `Lx = 150` mm, `Ly = 100` mm).
`--thickness` is the per-ply thickness in mm (one value, or one per ply);
`--layup` is a comma-separated list of ply angles in degrees; `--energy` is
the impact energy in joules. The command prints the full results JSON from
the default `empirical` tier. Add `--tier empirical,semi_analytical` to
compare tiers, `--quick-json` for a one-line result, or `--list-materials`
to see the six presets. `bvidfe --help` lists every option. For example:

```bash
bvidfe --material IM7/8552 --layup "0,45,-45,90,90,-45,45,0" \
       --thickness 0.152 --panel 150x100 --loading compression --energy 10 \
       --tier empirical,semi_analytical --quick-json
```

prints one JSON line per tier (full precision; rounded here):

```text
{"knockdown": 0.451, "residual_strength_MPa": 270.9, "pristine_strength_MPa": 601.3, "tier_used": "empirical"}
{"knockdown": 0.451, "residual_strength_MPa": 270.9, "pristine_strength_MPa": 601.3, "tier_used": "semi_analytical"}
```

The [CLI reference](python_api.md#cli) lists every option with its default.

## 5. Streamlit web app

```bash
streamlit run app.py
```

Opens the BVID-FE web UI at <http://localhost:8501>. Configure the material,
layup, panel, impact (or C-scan), pick a tier, click **Run analysis**. Results
appear across the Summary / Damage Map / Knockdown Curve / 3D Damage /
Buckling / Damage Severity / Sweep / Export NCR tabs, with JSON / CSV
download buttons to export results. Export NCR writes a
nonconformance report (Markdown or JSON) with a *proposed* disposition; a
Material Review Board must review and approve it.

See [Deployment](deployment.md) for publishing this app to a public URL on
Streamlit Community Cloud.

## 6. Compare with measured data

The validation harness runs a tier on every dataset in
`validation/datasets/` (three measured CAI datasets and a synthetic
self-check) and prints each prediction next to the test result:

```bash
python validation/validate_bvid_public.py --tier empirical
```

The empirical tier's mean absolute error is 1.8% on the NCAMP AS4/8552
coupons and 8.9% on the Lovejoy & Scotti IM7/8552 coupons. Both datasets
were used to fit `soutis_k_s` (and Lovejoy & Scotti's C-scan areas to fit
the default `olsson_alpha`), so the fair measure is the data outside them:
4–11% on quasi-isotropic coupons of ASTM size or larger, 5–7% on blocked
plies, and 23–47% on cross-plies and thick laminates with visible damage. Tension
(TAI) is calibrated on one material (AS4/3501-6, 4.3% in-sample); for the
others the energy at which fibres start to break is an assumption on the
cautious side. See
[`validation/README.md`](https://github.com/elhajjar1/BVID-FE/blob/main/validation/README.md).

## More examples

The repository's [`examples/`](https://github.com/elhajjar1/BVID-FE/tree/main/examples)
folder contains five end-to-end scripts:

- `01_empirical_quick.py` — minimal one-shot empirical analysis.
- `02_tier_comparison.py` — all three tiers on the same damage state.
- `03_energy_sweep.py` — parametric sweep + plot.
- `04_inspection_driven.py` — C-scan JSON loading.
- `05_tier_comparison_sweep.py` — empirical vs. semi-analytical across
  impact energies.
