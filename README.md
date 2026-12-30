# BVID-FE

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](https://www.python.org/downloads/)
[![Tests](https://github.com/elhajjar1/BVID-FE/actions/workflows/tests.yml/badge.svg)](https://github.com/elhajjar1/BVID-FE/actions/workflows/tests.yml)
[![Docs](https://img.shields.io/badge/docs-mkdocs--material-blue)](https://elhajjar1.github.io/BVID-FE/)

**Documentation: <https://elhajjar1.github.io/BVID-FE/>** (Quickstart, Python API, C-scan schema, physics models, deployment and the [JSON Schemas](https://elhajjar1.github.io/BVID-FE/schemas/analysis_config.json)).

BVID-FE predicts the residual compression (CAI) and tension (TAI) strength of fibre-reinforced composite laminates with Barely Visible Impact Damage (BVID). Give it a material, layup, panel and impact energy, or a C-scan of the damage, and it returns the knockdown: the residual strength divided by the strength of the undamaged laminate. Three modelling tiers trade runtime for fidelity, from closed-form estimates in tens of milliseconds to a 3D finite-element solution in seconds, through a Python API, a CLI and a Streamlit app. It is the third of a family of defect-specific composite tools, with **PorosityFE** (porosity) and **WrinkleFE** (fibre waviness).

## Which tier?

| Tier | Runtime | Validation status | Use it for |
|---|---|---|---|
| `empirical` | Tens of milliseconds | CAI calibrated on two measured datasets (NCAMP AS4/8552 and Lovejoy & Scotti IM7/8552; in-sample MAE 2.0% and 8.9%). 22% on Hasebe et al.'s T800S/3900-2B coupons (reported, not gated). **TAI**: the hole for the broken fibres grows with the impact energy, fitted to NASA's AS4/3501-6 coupons (4.3% in-sample, 4.9% on a thickness left out); 69% too strong on an independent T300/914 cross-ply series; for the presets without tension data the fibre-damage threshold is the AS4/3501-6 value, an assumption on the cautious side. | Screening, energy sweeps, design trade studies |
| `semi_analytical` | About 0.5–3 s (a nonlinear post-buckling solve per candidate interface) | Same CAI datasets and errors (the Soutis bound governs every one of their coupons, and of Hasebe et al.'s: 22%). TAI identical to `empirical` (except under a lateral compression, see the biaxial row). | Checking whether delamination growth governs (thin laminates of low toughness) |
| `fe3d` | About 4 s for an 8-ply 150 × 100 mm panel at the default 5 mm mesh (two FE solves), about 20 s at 2.5 mm; longer for thick laminates | **Qualitative.** Its damage-zone stiffness falls with the severity of the impact, `0.19 (S / 2.5)^−0.4` with `S = E / h^1.5`, one rule for every preset fitted to 33 measured CAI coupons of three materials from five sources (issue #235). At the measured damage areas it is 7.5% off on average on a source left out of the fit; from the impact energy 2.4% (NCAMP) to 15.5% (Lovejoy & Scotti, all too strong) per CAI dataset, 8.7% on average. Not run on the measured datasets in CI. **TAI** keeps the zone's fibres intact (delaminations cut none) and takes the broken fibres from the closed-form equivalent hole, so it follows the closed-form TAI, 6–11% below it: 7.1% MAE on NASA's AS4/3501-6 coupons, nearly all on the weak side, and 3.5% on the M21/T800S ones; both sets are in-sample for the hole. Use a 2.5 mm mesh or finer for damage areas below about 1,000 mm², and 1.25 mm for a zone under about 20 mm across in a coupon only 30–40 mm wide | Stress-field context and damage through the thickness; not for allowables |
| Biaxial (`transverse_stress_ratio ≠ 0`), every tier | As the tier (`semi_analytical` CAI about three times: its growth search takes about twice as long, and it also solves the uniaxial one; `fe3d` about twice: four FE solves instead of two, which a `sweep_transverse_ratios` shares across its ratios) | **Experimental, not validated**: no biaxial residual-strength data exist to validate it. The pristine envelope is CLT ply discount along the load ray, the empirical CAI knockdown is assumed independent of the ratio, and TAI adds the Lekhnitskii lateral-stress term at the hole. `semi_analytical` adds the film's lateral stress to the sublaminate buckling and 2D blister growth; in tension a laterally compressed film can grow, so its TAI can fall below `empirical`'s. `fe3d` superposes two linear solves (x platens with free y edges, y platens) to the ratio of the face-averaged stresses, softens its damage zone for the sense of σx alone and takes `semi_analytical`'s growth stress | How a lateral stress might move the residual strength: `AnalysisConfig.transverse_stress_ratio`, the CLI's `--transverse-stress-ratio`, the `sweep_transverse_ratios` sweep and `biaxial_envelope_plot`, and the app's **σy/σx (experimental)** input and ratio sweep; not for allowables |

All three report the knockdown against the same pristine strength; see
[Knockdown definition](https://elhajjar1.github.io/BVID-FE/physics_models/#knockdown-definition-and-cross-tier-comparability)
and [Validation](https://github.com/elhajjar1/BVID-FE#validation).

## Installation

BVID-FE is not on PyPI yet. Install it from GitHub:

```bash
pip install git+https://github.com/elhajjar1/BVID-FE.git                # library and the `bvidfe` command
pip install "bvidfe[app] @ git+https://github.com/elhajjar1/BVID-FE.git"  # also installs Streamlit, for the web app
```

Once 0.3.0 is on PyPI, `pip install bvidfe` (or `pip install "bvidfe[app]"`)
will do the same. From 0.3.0, each [GitHub release](https://github.com/elhajjar1/BVID-FE/releases)
carries a CycloneDX SBOM (`bvidfe-X.Y.Z.cdx.json`) of what `pip install bvidfe` installs.

The package contains the library and the CLI. The Streamlit app
(`app.py`), the example scripts and data (`examples/`, including the
`sample_cscan.json` used in the [Quickstart](https://elhajjar1.github.io/BVID-FE/quickstart/)), the Jupyter notebook and the validation
harness and datasets are in the repository, so clone it to use those:

```bash
git clone https://github.com/elhajjar1/BVID-FE.git
cd BVID-FE
pip install -e ".[dev]"       # tests, linters and Streamlit
pytest -v
```

## Quick start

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

Lengths are in mm (`--thickness` is per ply) and `--energy` in J; `bvidfe --help` lists every option. From Python, on a 16-ply panel at 20 J:

```python
from bvidfe.analysis import AnalysisConfig, BvidAnalysis
from bvidfe.core.geometry import ImpactorGeometry, PanelGeometry
from bvidfe.impact.mapping import ImpactEvent

config = AnalysisConfig(
    material="IM7/8552",
    layup_deg=[0, 45, -45, 90] * 4,
    ply_thickness_mm=0.152,
    panel=PanelGeometry(Lx_mm=150, Ly_mm=100),
    impact=ImpactEvent(energy_J=20, impactor=ImpactorGeometry(diameter_mm=16), mass_kg=5.5),
    loading="compression",
    tier="semi_analytical",
)
result = BvidAnalysis(config).run()
print(f"knockdown {result.knockdown:.3f}, DPA {result.dpa_mm2:.0f} mm²")  # knockdown 0.367, DPA 1937 mm²
```

To see the damage, `bvidfe-animate` renders 1080p videos of it (the `anim` extra installs ffmpeg): the delaminations growing with impact energy, an exploded 3D stack of them, the fe3d load ramp to first-ply failure, the film over a delamination buckling into a blister until it grows, the residual strength by tier against energy with the mechanism that sets it, and the biaxial failure envelope, pristine and damaged (experimental); the app's **Animate** tab renders them too; see [Animations](https://elhajjar1.github.io/BVID-FE/animations/).

The [Quickstart](https://elhajjar1.github.io/BVID-FE/quickstart/) covers C-scan import, parametric sweeps, [biaxial loading](https://elhajjar1.github.io/BVID-FE/quickstart/#biaxial-loading-experimental-not-validated) (experimental, not validated), the Streamlit app (`streamlit run app.py`) and the [Jupyter notebook](https://github.com/elhajjar1/BVID-FE/blob/main/examples/quickstart.ipynb).

## Validation

`validation/validate_bvid_public.py` scores a tier against measured residual strengths (mean absolute error, MAE). `validation/plot_validation.py` plots every coupon's predicted against measured strength, knockdown, damage area and dent depth with the 1:1 line ([figure](https://github.com/elhajjar1/BVID-FE/blob/main/docs/validation_plots/validation_overview.png)):

| Dataset | Material and layup | Coupons | Measured strength (MPa) | Empirical MAE | Semi-analytical MAE |
|---|---|---|---|---|---|
| `ncamp_as4_8552_cai` (NCAMP CAM-RP-2010-002) | AS4/8552 [45/0/-45/90]3s, about 30 J | 7 | 171–182 | 2.0% (max 4.2%) | 2.0% (max 4.2%) |
| `lovejoy_scotti_im7_8552_cai` (NASA LaRC 2019) | IM7/8552 [45/0/-45/90]4s at 54 J; hard [45/0/90/0/-45/0/45/0/-45/0]2s at 68 J | 8 | 133–147; 236–249 | 8.9% (max 17.5%) | 8.9% (max 17.5%) |
| `hasebe_t800s_3900_2b_cai` (Hasebe et al. 2025), not gated | T800S/3900-2B, 8 layups (8–24 plies), 12.7–31.8 mm hemispheres, a 15.9 mm flat-ended impactor and a 60° cone at 2–21 J; 80×50 mm JIS K 7089 coupons | 343 | 81–592 | 21.5% (max 143.1%) | 21.5% (max 143.1%) |
| `korbelin_m21_t800s_tai` (Körbelin et al. 2020), TAI, not gated | M21/T800S [45/0/-45/90]2s at 25 J, 250×60 mm tension coupons (T800S/3900-2B card) | 5 | 884–1014 (tension) | 3.5% (max 9.9%), in-sample | 3.5% (max 9.9%) |
| `gonzalez_as4_8552_cai` (González 2010 thesis, Girona), reported, not gated | AS4/8552 quasi-isotropic (32 plies, unclustered and with plies clustered ×2 and ×4; 48 plies) and cross-ply [(0/90)9]s, 19–58 J, ASTM D7136/D7137 | 19 | 153–231 | 13.8% (max 35.9%): quasi-isotropic 5.8 mm 4.6–6.8%, cross-ply 34% high, 48-ply 21% low | 13.8% (max 35.9%) |
| `sun_hallett_im7_8552_cai` (Sun & Hallett 2017/2018), not gated | IM7/8552 quasi-isotropic, 32 plies, blocked in pairs or not, 6–20 J | 12 | 185–311 | 5.3% (max 28.4%): 3.7% unblocked, 7.0% blocked | 5.3% (max 28.4%) |
| `rhead_as4_8552_cai` (Rhead et al. 2011), not gated | AS4/8552, three 32-ply laminates at 8 J | 4 | 244–349 | 9.0% (max 24.1%) | 9.0% (max 24.1%) |
| `poe_as4_3501_6_cai` (Poe et al. 1991, NASA), not gated | AS4/3501-6 [45/0/-45/90]6s, 6.8–61 J | 7 | 128–260 | 11.4% (max 19.4%), all too strong | 11.4% (max 19.4%) |
| `demuts_as4_3501_6_cai` (Demuts et al. 1992, US Air Force), not gated | AS4/3501-6, 48 to 96 plies, 124–136 J | 3 means | 114–140 | 33.2% (max 46.8%), all too weak | 33.2% (max 46.8%) |
| `portanova_as4_3501_6_cai` (Portanova 1995, NASA), not gated | AS4/3501-6 uniweave, 32 and 48 plies, 10–85 J | 4 means | 123–256 | 5.1% (max 12.0%) | 5.1% (max 12.0%) |
| `portanova_as4_3501_6_tai` (Portanova 1995, NASA), TAI, not gated | AS4/3501-6 uniweave, 16 to 48 plies, 4–85 J | 12 means | 238–656 (tension) | 4.3% (max 9.1%), in-sample (92.4% before the hole grew with the impact) | 4.3% (max 9.1%) |

The NCAMP and Lovejoy & Scotti strengths are the predicted knockdown times the model's pristine strength, so the two errors can cancel. Scored as a knockdown against NCAMP's measured unnotched compression, the knockdown MAE is 4.8% (NCAMP) and 13.7% (Lovejoy & Scotti): the hard 50/40/10 laminate's pristine strength is 11.9% high and offsets a knockdown 17.4% too low. Hasebe and Körbelin are already scored on their measured pristine strength. The validator prints both numbers.

These errors are in-sample: the default `soutis_k_s` and `olsson_alpha` were fitted to the two gated datasets, AS4/8552's own two constants to NCAMP's strengths and to the areas and strengths of González et al.'s unclustered coupons (with Falcó et al.'s areas, issue #233), the smallest TAI hole (`tai_notch_fraction`) to Körbelin et al.'s coupons and its growth with the impact to Portanova's; the coupons whose strengths nothing is fitted to score 4–11% on quasi-isotropic laminates of ASTM size or larger and 5–7% on blocked plies, but 21–47% on cross-plies and on laminates thicker than 6 mm with visible damage. Sources, calibration and the fe3d results are in [`validation/README.md`](https://github.com/elhajjar1/BVID-FE/blob/main/validation/README.md).

## Limitations

- **Static strength only**: no fatigue life, and no growth of the damage under cyclic loading.
- **The presets are aerospace prepregs.** Another process or matrix (hand lay-up, a toughened or nano-modified resin) needs its own material card and a measured undamaged strength; a tougher matrix enters the model through the damage area alone.
- The strength constants are fitted to three CAI datasets on the 8552 matrix (AS4/8552 and IM7/8552); the AS4/3501-6 preset carries NASA's measured toughness and a damage-area constant fitted to 22 measured areas (issue #231), but nothing in its strength model is fitted to it (11% too strong on NASA's own CAI coupons, 33% too weak on thick laminates with visible damage), and T700/2510 and T800/epoxy have generic toughnesses and no measured residual-strength comparison. Calibrate against coupon data for the material before using results in certification.
- **TAI is calibrated on one material**: the hole for the broken fibres grows with the impact severity `E / h^1.5` above a threshold, fitted to NASA's AS4/3501-6 coupons (4.3% in-sample; it was 13–185% too strong with a fixed hole, issue #229). The threshold depends on the material: AS4/8552, IM7/8552, T700/2510 and T800/epoxy have no tension data and take the AS4/3501-6 value, which is cautious for a tougher material and not measured. An independent T300/914 cross-ply series is still 69% too strong. A C-scan without a dent depth keeps the smallest hole, which over-predicts. Calibrate `tai_energy_threshold` on tension tests of the material before design use.
- **Whether a light impact does damage is predicted only to about a factor of 2 in energy**: measured delamination threshold loads are 0.66 to 1.43 times the predicted ones. The damage area steps from zero to several hundred mm² at the predicted onset, so near it an undamaged result says little: the result then carries a note, and the NCR asks for an inspection (issue #232). Past the onset the area follows the energy alone; it is over-predicted several times on wide supports (issue #233).
- **Thick layers of same-angle plies delaminate more**, and the area law counts that above 0.25 mm per layer (clustered plies, heavy tape): the predicted area grows in proportion, while the closed-form strength, which tests show hardly falls with it, does not count it. Above 0.27 mm this rests on one laboratory's tests, of layers up to 0.73 mm; between 0.25 and 0.27 mm three sources range from half to four times the area, and the rule changes next to nothing there. An affected result carries a note.
- **The predicted dent is a lower bound for most materials once the impact is severe**: past a knee of the impact severity `E / h^1.5`, fibre failure under the impactor deepens the dent several-fold. That regime is fitted for AS4/8552 (one study, within 1.5× typically) and carried to AS4/3501-6; for the other presets, custom materials and conical or flat-ended impactors the dent past the knee is reported as a lower bound (`AnalysisResults.dent_basis`), and should not be read as proof that damage is barely visible (issue #237). No strength uses a predicted dent.
- **Biaxial loading is experimental and not validated** (`AnalysisConfig.transverse_stress_ratio`, `--transverse-stress-ratio`; every tier): no biaxial CAI/TAI data exist, the empirical CAI knockdown is assumed independent of the lateral stress, `fe3d` softens its damage zone for the sense of σx alone, and under biaxial tension the pristine strength ends when every ply has cracked, which is conservative. See [Physics Models → Biaxial loading](https://elhajjar1.github.io/BVID-FE/physics_models/#biaxial-loading).
- On Hasebe et al.'s coupons the damage area matches the C-scans, but the damage-area-based knockdown misses the effect of layup.
- `fe3d` is qualitative: a component-wise stiffness reduction instead of cohesive surfaces, with a damage-zone factor that falls with the severity of the impact, fitted to 33 CAI coupons (issue #235). It is 12–16% too strong on Lovejoy & Scotti's, which the severity does not explain, and a damage state without an impact energy takes the value of a middling impact. Its "LaRC05" is a quadratic Hashin-type index, not full LaRC05.
- The delamination growth stress is a thin-film estimate (the post-buckled elliptical film on a rigid substrate), and the Soutis bound governs every coupon of the measured datasets, so the growth channel is unvalidated.
- **A delamination may start to grow below the residual strength.** `AnalysisResults.first_growth_stress_MPa` (`semi_analytical` and `fe3d`) gives the predicted stress, with a note. In tests on 18 planted delaminations growth started at 0.53 to 0.88 of it. It is not a strength (measured impact coupons carried up to 1.5 times it) and does not enter the knockdown (issue #230).

The full list, with numbers, is in [Physics Models → Limitations](https://elhajjar1.github.io/BVID-FE/physics_models/#limitations).

## Citation

If you use BVID-FE in your research, please cite:

```bibtex
@software{elhajjar2026bvidfe,
  author    = {Elhajjar, Rani},
  title     = {{BVID-FE}: Barely Visible Impact Damage residual-strength analysis
               for composite laminates},
  year      = {2026},
  version   = {0.3.0},
  publisher = {GitHub},
  url       = {https://github.com/elhajjar1/BVID-FE},
  note      = {University of Wisconsin-Milwaukee}
}
```

## Contributing and license

See [CONTRIBUTING.md](https://github.com/elhajjar1/BVID-FE/blob/main/CONTRIBUTING.md) for reporting bugs, suggesting features and submitting pull requests. MIT License; see [LICENSE](https://github.com/elhajjar1/BVID-FE/blob/main/LICENSE).
