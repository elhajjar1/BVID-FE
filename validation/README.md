# BVID-FE Validation

This directory anchors BVID-FE's validation credibility against published
composite-after-impact test data.

## Datasets

| Dataset | Material | Loading | Cases | Target MAE | Empirical | Semi-analytical | Calibration role |
|---|---|---|---|---|---|---|---|
| `ncamp_as4_8552_cai` | AS4/8552 | CAI | 7 | 15% | 2.0% | 2.0% | In-sample for the AS4/8552 `soutis_k_s` (at another laboratory's area for its layup) and, one coupon, for the fe3d zone factor; damage area out of sample |
| `lovejoy_scotti_im7_8552_cai` | IM7/8552 | CAI | 8 | 15% | 8.9% | 8.9% | In-sample for the default `soutis_k_s` and `olsson_alpha` (areas); 4 of its coupons are in the fit of the fe3d zone factor |
| `hasebe_t800s_3900_2b_cai` (not gated) | T800S/3900-2B | CAI | 343 | 15% | 21.5% | 21.5% | Areas in-sample (T800S `olsson_alpha`, impactor shape and diameter factors); strengths not fitted |
| `korbelin_m21_t800s_tai` (not gated) | M21/T800S (T800S/3900-2B card) | TAI | 5 | 15% | 3.5% | 3.5% | In-sample for `tai_notch_fraction` (the smallest TAI hole) and for the T800S/3900-2B `tai_energy_threshold` |
| `gonzalez_as4_8552_cai` (reported, not gated) | AS4/8552 | CAI | 19 | 15% | 13.8% | 13.8% | Its four coupons without clustered plies are in the fit of the AS4/8552 `olsson_alpha` (areas) and `soutis_k_s`, 12 in the fit of the fe3d zone factor, the eight with clustered plies in that of `olsson_layer_thickness_mm` (areas); the rest out of sample |
| `sun_hallett_im7_8552_cai` (not gated) | IM7/8552 | CAI | 12 | 15% | 5.3% | 5.3% | Out of sample for the strength; its damage areas helped to set `olsson_onset_share` |
| `rhead_as4_8552_cai` (not gated) | AS4/8552 | CAI | 4 | 15% | 9.0% | 9.0% | Out of sample |
| `poe_as4_3501_6_cai` (not gated) | AS4/3501-6 | CAI | 7 | 15% | 11.4% | 11.4% | Out of sample for the strength; its damage areas are in the fit of the card's `olsson_alpha` |
| `demuts_as4_3501_6_cai` (not gated) | AS4/3501-6 | CAI | 3 means | 15% | 33.2% | 33.2% | Out of sample for the strength; areas as above |
| `portanova_as4_3501_6_cai` (not gated) | AS4/3501-6 | CAI | 4 means | 15% | 5.1% | 5.1% | Out of sample for the strength; areas as above |
| `portanova_as4_3501_6_tai` (not gated) | AS4/3501-6 | TAI | 12 means | 15% | 4.3% | 4.3% | In-sample for the TAI hole growth (`tai_hole_slope_mm`, `tai_energy_threshold`) |
| `synthetic_selfcheck` | IM7/8552 | CAI + TAI | 12 | 1% | 0.0% (by construction) | 0.0% (not gated) | Tautological (empirical-tier output) |

These are the MAEs `validate_bvid_public.py` prints (rounded). Three
things the gate does not show:
- **The gated strength MAEs are in-sample.** `soutis_k_s` = 4.8 was the
  pooled optimum over NCAMP and Lovejoy & Scotti, and AS4/8552's 5.5 is
  fitted to NCAMP and González et al., so both gated MAEs are
  in-sample; the fair measure is the cross-dataset check under
  [Calibration of `soutis_k_s`](#calibration-of-soutis_k_s) (6.3–9.0%).
  Hasebe et al.'s strengths are not fitted, but the model is known to
  miss them and they are not gated.
- **The semi-analytical growth channel is not exercised by any
  dataset.** On every NCAMP and Lovejoy & Scotti coupon the Soutis bound
  is lower than the delamination growth stress (174–175 against
  281–283 MPa on NCAMP; 157 against 303–304 MPa and 223 against
  416 MPa on Lovejoy & Scotti), and with the energy release rate of the 2D
  blister (the post-buckled elliptical film) it is lower on every Hasebe
  et al. coupon too, so the two tiers give identical numbers on all
  three. The growth channel is therefore unvalidated here. On 18 planted
  delaminations (`validation/growth/`) its growth stress is 2.07 times the
  measured one. The first-growth stress that is reported beside the
  strength, and does not enter it, is 1.45 times (issue #230). With the
  straight-sided strip's energy release rate the growth stresses were
  217–219, 225–226 and 271 MPa, and growth governed 176 of the 343
  Hasebe coupons (94 of 157 cross-ply c8/c16/c24, 15 of 27 hard r0, 67
  of 132 quasi-isotropic, no soft r45), where it made the prediction
  worse: 28.6% against 23.9% empirical (both 19.1% on the other 167),
  24.0% over the set. Per layup the semi-analytical MAE went from 19.8%
  to 14.1% (c8), 33.0% to 31.1% (c16), 20.7% to 18.2% (c24), 21.6% to
  19.8% (q8), 26.5% to 24.2% (q16), 39.0% to 37.5% (q24) and 17.8% to
  15.4% (r0), the empirical numbers; r45 stayed 4.0%. (Before the
  clamped-ellipse sublaminate of #132 the growth stresses were 205–206,
  182 and 227–228 MPa, and growth governed 256 Hasebe coupons: 25.6%
  against 23.0%, 17.2% on the other 87.)
- **Both TAI sets are in-sample.** The smallest hole (`tai_notch_fraction`)
  is fitted to one impact condition (`korbelin_m21_t800s_tai`, five
  coupons), and the growth of the hole with the impact to
  `portanova_as4_3501_6_tai` (three damage levels, four thicknesses), which
  the fixed hole over-predicted by 13–185% (issue #229). The fair measures
  are 4.9% (a thickness left out), 11.2% (a damage level left out) and two
  outside series that are in no dataset: 10% on Nettles' AS4/3501
  cross-ply coupons and 69% too strong on Symons' T300/914 ones; see
  [TAI hole growth](#tai-hole-growth). fe3d scores 3.6% and 7.7% on the
  two sets (`--tier=fe3d`, not run in CI): its fibre-damage hole is the
  closed-form one.

The Lovejoy & Scotti strength MAE also rests on a cancellation between
the knockdown and the pristine strength. Against the measured pristine
strength its knockdown MAE is 13.7%, not 8.9%; see [Knockdown against the
measured pristine strength](#knockdown-against-the-measured-pristine-strength).

**`ncamp_as4_8552_cai`** is measured data: NCAMP CAM-RP-2010-002 Rev A
(2011), the Hexcel 8552 AS4 unitape qualification report, sections 2.3.31
and 4.31. It has seven [45/0/-45/90]3s coupons (24 plies, 4.5 mm), tested
to ASTM D7136/D7137 at RTD and impacted at 1500 in-lbf/in (about 30 J). The
measured CAI is 171–182 MPa and every coupon failed through the impact damage
(failure code LDM). Each case uses its own measured thickness and impact
energy. The report does not give the impactor mass or tup, so the ASTM
D7136 standard values (5.5 kg, 0.625 in hemispherical) are used, and the
plate is impacted on the standard's 125 × 75 mm support window
(`impact_panel_*`), which also confines the predicted delaminations. It
reports no dent depth or damage area. The fe3d tier scores 2.4% MAE on the
seven coupons (+2.0% bias; 180.2 against 177.6 MPa on the first). At about
20 s per coupon it is not run in CI.

**`lovejoy_scotti_im7_8552_cai`** is measured data: Lovejoy & Scotti, NASA
LaRC 2019 (NTRS 20200002432), Tables 1 and 4. It has the eight standard-ply
(190 gsm) coupons, 4 x 6 in, impacted and tested at NIAR to ASTM D7136/D7137:
- four quasi-isotropic [45/0/-45/90]4s coupons (32 plies, 6.1 mm) at 40 ft-lb
  (54 J), 133–147 MPa;
- four hard [45/0/90/0/-45/0/45/0/-45/0]2s coupons (40 plies, 7.6 mm) at
  50 ft-lb (68 J), 236–249 MPa.

Each case carries the measured thickness, dent depth and C-scan damage area.
The areas and dents are recorded, not scored. The predicted areas
(about 5,260 and 6,570 mm²) are in-sample, since `olsson_alpha` is fitted
to their median. The predicted dents (0.40 and 0.45 mm) are 0.95–1.10×
the measured ones, also in-sample (see *Dent depth* below).
The impactor is not described, so the ASTM D7136 standard is assumed.
Like the NCAMP cases, each is impacted on the ASTM D7136 125 × 75 mm
support window (`impact_panel_*`), which also confines the predicted
delaminations. The hybrid thin-ply coupons are omitted, because a case has
a single ply thickness.

### fe3d damage-zone factor

fe3d softens the in-plane stiffness of every ply under the damage
footprint by a factor that falls with the severity of the impact (see *The factor
follows the severity of the impact* below; this section keeps the history
that led to it). It was an unfitted 0.30. With
the energy-balance damage area the zone shrank, and 0.30 put the
quasi-isotropic coupons 30–36% high. A first sweep on three coupons (error
of the fe3d strength against the measured CAI), with the delaminations
not yet confined:

| Factor | NCAMP #0 | Lovejoy & Scotti QI #0 | Lovejoy & Scotti hard #4 |
|---|---|---|---|
| 0.30 | +30.2% | +35.5% | −14.1% |
| 0.25 | +18.3% | +16.7% | −31.1% |
| 0.20 | +4.8% | −2.0% | −47.1% |
| 0.15 | −8.9% | −20.4% | −62.1% |

No factor fitted both families: the hard laminate wanted more than 0.30
while the quasi-isotropic coupons wanted about 0.20. The cause was the
footprint, not the factor. The union of the template's differently
oriented ellipses spreads well beyond the circle of the same area: on the
hard laminate it was 108 × 108 mm (same-area circle 92 mm) on a 102 mm
wide coupon, so fe3d's soft zone spanned the whole section and the 0°
fibres failed at the coupon's side edge (2.4 mm from it). On the
quasi-isotropic coupons it was 99 × 52 mm (NCAMP, circle 61 mm) and
134 × 70 mm (Lovejoy & Scotti, circle 82 mm). The delaminations are now
kept inside the impacted panel, here the ASTM D7136 125 × 75 mm support
window, and the sweep with that confinement gives:

| Factor | NCAMP #0 | Lovejoy & Scotti QI #0 | Lovejoy & Scotti hard #4 |
|---|---|---|---|
| 0.20 | +4.7% | +6.6% | +12.4% |
| 0.17 (then the default) | −3.5% | −4.4% | +1.9% |
| 0.15 | −9.0% | −11.7% | not run |

At 0.17 the three coupons gave 171.4 MPa (177.7 measured), 140.4 MPa
(146.8) and 240.2 MPa (235.7): both laminate families fit within 5%, with
a mean error of 3.3% (18.0% at 0.20 before the confinement). The three
coupons are in-sample. The closed-form tiers barely move with the
confinement: NCAMP 1.54% → 1.50%, Lovejoy & Scotti 8.97% → 8.95%.

Since then the zone is weighted by element area fraction and the failure
index is averaged over a 2.5 mm disk (see `docs/physics_models.md`).
0.17 still fitted: the coupons give 171.9 MPa
(−3.2%), 145.1 MPa (−1.2%) and 246.8 MPa (+4.7%), a mean error of 3.0%,
still in-sample. fe3d has not been run on the other 12 measured NCAMP
and Lovejoy & Scotti coupons, so it has no out-of-sample check.

Three physics fixes then moved the coupons. The first two, measured at
0.17 before the Olsson threshold was corrected (*4.7 to 4.8* below): the
damage template now
takes ply angles modulo 180° (a −45/90 interface is a 45° mismatch, not
135°; each ellipse lies along the back-face-side ply; no delamination
between plies of the same direction): 156.3 MPa (−12.0%), 174.6 MPa
(+18.9%) and 265.6 MPa (+12.7%). The 3D ply stiffness then uses
`ν23 = E22 / (2 G23) − 1` instead of `ν21` for the 2-3 coupling:
152.1 MPa (−14.4%), 162.6 MPa (+10.8%) and 261.2 MPa (+10.8%), a mean
error of 12.0%. The NCAMP coupon now wants a stiffer zone and both
Lovejoy & Scotti coupons a softer one. With the corrected Olsson
threshold, the membrane stiffening in the onset energy and the
mid-surface `u_z` restraint as well (the final code; coupon damage areas
2,783, 5,269 and 6,542 mm²) the factor was swept again (5 mm mesh):

| Factor | NCAMP #0 | Lovejoy & Scotti QI #0 | Lovejoy & Scotti hard #4 | Mean error |
|---|---|---|---|---|
| 0.13 | −26.7% | −6.8% | −7.9% | 13.8% |
| 0.15 (kept) | −20.6% | +1.2% | +0.3% | 7.4% |
| 0.17 | −14.6% | +9.0% | +7.9% | 10.5% |
| 0.20 | −5.6% | +20.6% | +15.0% | 13.7% |

0.15 was kept, with the lowest mean error, 7.4%: 141.0 MPa (177.7
measured), 148.6 MPa (146.8) and 236.4 MPa (235.7). First-ply failure
sets all three up to 0.17; at 0.20 the hard laminate is set by its
delamination growth stress (270.9 MPa), which the factor does not change.
With the enclosing-rectangle sublaminate before issue #132 that growth
stress was 227.5 MPa and set the hard laminate from 0.15 up (−3.5% at
0.15 / 0.17 / 0.20, mean errors 8.4% / 9.0% / 9.9%; the factor was not
refitted, and 0.15 stays the lowest either way); before issue #166 fe3d
rescaled it by σ0 / FPF_undamaged and first-ply failure set it. No single factor fits
both families within 5%: NCAMP wants 0.219 and Lovejoy & Scotti
0.147–0.149, and any factor that moves one family towards its measured
strength moves the other away. The earlier fit of all three within 5%
(0.17: −3.2%, −1.2%, +4.7%) rested on the old template, whose ply
mismatch was not wrapped modulo 180° and whose −45/90 interfaces were
elongated ellipses at 22.5°; with the near-round footprints of the
corrected template the two families part. Which part of the model
separates them (material, thickness, energy or damage area: 2,783 mm² on
the NCAMP coupon against 5,269 and 6,542 mm²) could not be told from
these two datasets. fe3d takes about 20 s on the 24-ply NCAMP coupon
and about 45 s on the 40-ply hard laminate (5 mm mesh).

**A corrected zone, and a refit (issue #205).** The zone above scaled
each ply's in-plane *stiffness* terms and left the in-plane /
through-thickness coupling whole in the zone plies that bound no
delamination. With the realistic `ν23` their transverse stiffness was then
negative for four of the six presets (IM7/8552 among them) and near zero
for AS4/8552, so all the factors above were fitted to a zone softer than
its factor. Compression now divides the ply *compliance* by the factor,
as tension already did, and `E11`, `E22` and `G12` of every zone ply are
the pristine ones times the factor. The sweep again (5 mm mesh):

| Factor | NCAMP #0 | Lovejoy & Scotti QI #0 | Lovejoy & Scotti hard #4 | Mean error |
|---|---|---|---|---|
| 0.11 | −29.4% | −4.7% | −12.8% | 15.6% |
| 0.13 (default) | −23.4% | +4.2% | −4.5% | 10.7% |
| 0.15 | −17.4% | +12.8% | +3.7% | 11.3% |
| 0.17 | −11.5% | +20.3% | +11.6% | 14.5% |

NCAMP wants 0.210, the quasi-isotropic coupon 0.120 and the hard laminate
0.141. The two Lovejoy & Scotti laminates, which agreed before (0.147 and
0.149), now sit on either side of 0.13. That agreement came from the
faulty zone: over all eight of their coupons the error rises from 3.6% to
7.3%, and no single factor lowers it by much, since the quasi-isotropic
coupons are high and the hard ones low. First-ply failure governs all
three coupons at these factors.
The split does not depend on how the damage is written: scaling the
stiffness by `D C D` (coupling terms × the root of the two factors, also
positive definite) gives +3.8% and −5.3% at 0.13.

**Why fe3d's knockdown does not fall with damage area.** fe3d's CAI
knockdown is set by the strain concentration at the soft zone's flank,
where a 0° ply fails in fibre compression. That concentration depends on
the zone's width and aspect ratio, not its area. In a wide panel the same
zone gives the same knockdown from 700 to 5,269 mm². On the NCAMP coupon
the template grows self-similarly until its width reaches the 75 mm
impact window at about 4,200 mm². Beyond that, all further area goes
along the load direction, which lowers the flank concentration. fe3d on
the NCAMP coupon therefore gives a knockdown with a minimum at the cap
(at a fixed factor of 0.21):

| Damage area (mm²) | 1,400 | 2,783 | 3,500 | 4,200 | 5,269 | 6,023 |
|---|---|---|---|---|---|---|
| fe3d knockdown | 0.396 | 0.327 | 0.307 | **0.285** | 0.331 | 0.316 |

The studies in the bullets below were run before issue #205, at the
factor 0.15.

- **The coincidence:** the NCAMP coupon (2,783 mm²) and the Lovejoy &
  Scotti coupons (5,269–6,991 mm²) sit on either side of the minimum, so
  their near-equal fe3d knockdowns are a coincidence, not a material or
  laminate effect.
- **Without the window cap** (the zone bounded only by the coupon edges)
  the knockdown keeps falling: 0.260 / 0.188 / 0.133 at 2,783 / 5,269 /
  6,991 mm².
- **What is not the cause:**
  - The 2.5 mm averaging disk: radii of 0–20 mm change the 2,783 to
    5,269 mm² ratio only to 0.97–1.17, against 1.34 measured.
  - A characteristic-length (Whitney-Nuismer) hole: it is flat above
    about 1,400 mm² for d0 = 1–4 mm.
- **What the data cannot separate:** with the width pinned by the window,
  no elastic zone model makes the knockdown fall with area. The measured
  fall between NCAMP and Lovejoy & Scotti needs damage wider than the
  window, damage severity that rises with energy (6.7 J/mm on the NCAMP
  coupon, 8.9 J/mm on the Lovejoy & Scotti QI), or a difference between
  the materials. The two datasets move all three together and cannot
  tell them apart.
- **What would decide it:** measured damage widths from large-area ASTM
  C-scans, and an energy series on a single laminate and coupon. The
  Girona AS4/8552 coupons below are such a series, with C-scan areas.
  Their clustered laminates need no damage wider than the window. With two
  more laboratories the severity turned out to matter
  ([below](#fe3d-damage-zone-factor), issue #235).
- **What is not adopted:**
  - Bounding the footprint by the coupon edges (with the factor refitted
    to 0.22) brings back the area dependence. It scores NCAMP +0.2%,
    Lovejoy & Scotti QI +7.0% and hard −14.2%, a 7.1% mean against 7.4%
    at the time. It is not adopted: it undoes the confinement that fixed the
    hard laminate, and no measured widths support it.
  - Softening only the plies bounding a delamination gives no size
    effect in 3D.

**The factor follows the severity of the impact (issue #235).** From then
until issue #235 the factor was a material constant: 0.21 for AS4/8552, fitted
to the first NCAMP coupon, and 0.13 for the others, fitted to Lovejoy &
Scotti's IM7/8552 coupons. A second IM7/8552 laboratory, Sun & Hallett, did
not agree: fe3d was 25% too weak on its unblocked laminate. Nor did Portanova's
AS4/3501-6 coupons, 20% too weak. The factor is now

```text
f = 0.19 (S / 2.5)^−0.4,    S = E / h^1.5 in J/mm^1.5, held within 0.75 to 4.8
```

for every preset: `fe3d_zone_inplane_factor` (`DAMAGE_ZONE_INPLANE_FACTOR`) at
the reference severity 2.5, and `fe3d_zone_severity_exponent`. `S` is the
severity that the dent and the TAI hole already use. A damage state without an
impact energy (a C-scan) takes 0.19. A run's notes say which factor it used.

*The fit.* `validation/fit_fe3d_zone.py` finds the factor f\* at which fe3d (5 mm
mesh) gives each coupon's measured strength **at its measured damage area**, so
that errors of the area law stay out of it: the predicted delaminations are
scaled to the C-scan area, inside the impact window, and f\* is interpolated
between runs at 0.15 and 0.25. NCAMP reports no area; its first coupon takes
the one Falcó et al. measured on the same layup. Poe et al.'s coupons are above
fe3d's size cap. The records are in `validation/fe3d_zone/matching_factors.json`,
and `tests/analysis/test_fe3d_zone_severity.py` repeats the fit: 0.189 and
0.39 by log least squares over 33 coupons (90% intervals 0.18–0.20 and
0.29–0.51).

| Set | n | `S` | f\* | Before | Rule | Rule, set left out | One factor, set left out |
|---|---|---|---|---|---|---|---|
| González et al., AS4/8552 | 12 | 1.4–2.8 | 0.169–0.257 | 6.1% (+3.2%) | 3.6% (+0.5%) | 3.7% (+0.3%) | 4.6% (−3.5%) |
| NCAMP #0, AS4/8552 | 1 | 3.2 | 0.170 | 11.4% (+11.4%) | 1.0% (+1.0%) | 0.9% (+0.9%) | 7.2% (+7.2%) |
| Sun & Hallett, IM7/8552 | 12 | 0.75–2.5 | 0.156–0.301 | 24.4% (−24.4%) | 8.6% (−1.6%) | 8.7% (−2.5%) | 13.4% (−12.1%) |
| Lovejoy & Scotti, IM7/8552 | 4 | 3.2–3.6 | 0.122–0.157 | 5.9% (−3.8%) | 11.7% (+11.7%) | 16.6% (+16.6%) | 25.5% (+25.5%) |
| Portanova, AS4/3501-6 | 4 | 1.0–4.8 | 0.147–0.302 | 23.8% (−23.8%) | 7.4% (−5.5%) | 7.4% (−6.7%) | 13.4% (−7.0%) |
| Mean of the sets | | | | 14.3% | 6.5% | 7.5% | 12.8% |

(MAE and bias of fe3d at the measured area.)

- **It is not the material.** Each of the three that has two sets or a range
  of energies spans much the same f\*.
- **It holds within a laboratory.** On the same laminate and rig f\* falls as
  the energy rises: 0.301 to 0.229 from 10 to 20 J on Sun & Hallett's
  unblocked laminate, 0.302 to 0.147 from 10 to 41 J on Portanova's 32 plies.
  The exponent is 0.29 on González's coupons, 0.17 on Sun & Hallett's and
  0.33 on Portanova's, against 0.39 between them all.
- **It does not explain all of Lovejoy & Scotti.** Their impacts are among the
  most severe, and their low factors are what fixed 0.13; the severity
  accounts for part of that. Their quasi-isotropic laminate wants 0.12 to
  0.13 where the rule gives 0.16.
- **This replaces an earlier conclusion.** With González's series alone the
  exponent (0.28 on `E / h`) was judged too weak to matter, because it could
  not reach Lovejoy & Scotti. Two more laboratories show that it does matter,
  and that Lovejoy & Scotti are the exception.
- **The thickness exponent is not resolved.** `E / h` and `E / h²` fit about as
  well (left-out errors within about a point); 1.5 is kept because the dent and
  the TAI hole use it.

*From the impact energy*, with the predicted damage areas (all coupons, 5 mm
mesh; AS4/8552 also with its new area constant, [below](#as48552-its-own-area-and-strength-constants)):

| Dataset | n | Before | Now |
|---|---|---|---|
| `ncamp_as4_8552_cai` | 7 | 1.9% (0.0%) | 2.4% (+2.0%) |
| `lovejoy_scotti_im7_8552_cai` | 8 | 7.2% (+0.4%) | 15.5% (+15.5%) |
| `gonzalez_as4_8552_cai` | 19 | 11.4% (−1.1%) | 6.0% (−2.1%); 12.2% before the rule for [thick layers](#layers-of-same-angle-plies) |
| `rhead_as4_8552_cai` | 4 | 20.9% (−20.9%) | 11.6% (−5.9%) |
| `sun_hallett_im7_8552_cai` | 12 | 19.5% (−18.9%) | 8.9% (+2.7%) |
| `portanova_as4_3501_6_cai` | 4 | 19.8% (−18.1%) | 7.4% (+0.4%) |
| Mean of the CAI sets | | 13.5% | 8.7%; 9.7% before it |
| `portanova_as4_3501_6_tai` | 12 | 7.7% (−7.7%) | 7.1% (−6.8%) |
| `korbelin_m21_t800s_tai` | 5 | 3.6% (−2.2%) | 3.5% (−1.7%) |

- **Lovejoy & Scotti get worse**, 15.5% too strong: 21.6% on the
  quasi-isotropic laminate and 9.5% on the hard one. The former factor was
  fitted to them.
- **Laminates with blocked plies were too strong** from the impact energy:
  17% and 20% on González's pairs and fours and 12% on Sun & Hallett's pairs,
  because the area law gave them too little damage. The
  [rule for thick layers](#layers-of-same-angle-plies) mends González's
  (3% and 4.5%; 6.0% on all 19); Sun & Hallett's are at its limit and stay.
- **In tension** the zone scales the matrix-dominated moduli only, and the
  hole for the broken fibres sets the strength, so little changes. The rule is
  not fitted to tension.

*What fe3d does with a measured area, at any fixed factor* (González's
laminates): it gives most of the fall in strength with energy, and the
near-constant strength of the clustered laminates, whose area doubles beyond
the impact window's width, within 3%. An area law, as in the closed-form tiers,
puts the most clustered one 25% low. The factor is fitted at the default 5 mm
mesh; at 2.5 mm the knockdowns are 6 to 7% lower on two of these coupons.

### Calibration of `soutis_k_s`

The empirical CAI knockdown is `1 / (1 + k_s (DPA/A_ref)^m)`, with
`A_ref` = 15,000 mm², the 150 × 100 mm ASTM D7137 coupon. `m` = 0.5 has
been kept; `soutis_k_s` has been calibrated twice, and AS4/8552 has had its
own value since issue #233 ([5.5](#as48552-its-own-area-and-strength-constants)).
The scans below are from before that, with 4.8 and one damage-area constant for
both materials.

**2.5 to 3.5.** `soutis_k_s` was an uncalibrated 2.5, which overpredicted
the Lovejoy & Scotti strengths by 29–56% although the undamaged strength
was right (601 MPa against 600 MPa measured by NCAMP). The damage area
was then `α (E − E_onset) / (G_IIc h)` with α = 0.8, and the knockdown
scaled it by the analysed panel's area. 3.5 fitted both datasets:

| `k_s` | NCAMP empirical | Lovejoy empirical | NCAMP semi-analytical | Lovejoy semi-analytical |
|---|---|---|---|---|
| 2.5 | 15.9% | 39.9% | 11.6% | 23.5% |
| 3.5 | 7.3% | 10.9% | 7.3% | 10.8% |

Fitted on NCAMP alone (3.1) it predicted Lovejoy & Scotti at 16–21% MAE,
and fitted on Lovejoy & Scotti alone (4.0) it predicted NCAMP at 15.7%.
The Lovejoy & Scotti damage area was overpredicted (about 8,900 mm²
against 5,190–7,530 mm²).

**3.5 to 4.7.** Two changes to the model made the datasets agree
(numbers in this step are with the onset energy of the time, about 10×
too low; see *4.7 to 4.8* below):
- The damage area is an energy balance, `α (E − E_onset) / G_IIc` in mm²,
  with α = 0.078 fitted to the median of Lovejoy & Scotti's eight C-scan
  areas. Dividing by the thickness as well left the area flat in
  thickness at constant J/mm, where the measured area grows with it:
  Lovejoy & Scotti's 7.6 mm coupons had 1.21× the C-scan area of their
  6.1 mm coupons at the same 8.9 J/mm. The predicted areas became
  5,304 mm² (quasi-isotropic) and 6,616 mm² (hard), against 5,190–5,740
  and 6,260–7,530 mm² measured. NCAMP reports no damage area, so its
  predicted area (about 2,900 mm² then, was about 6,650 mm²; 2,050 mm² since
  issue #233) is an independent prediction.
- The knockdown scales the damage area by the fixed coupon area instead of
  the analysed panel's. The panel area sent the knockdown to 1 as the
  panel grew, although impact damage is a local notch, and over-penalised
  Hasebe et al.'s 80 × 50 mm coupons.

With both, the empirical MAE against `k_s` (the semi-analytical tier gives
the same on these datasets, because the Soutis bound governs every
coupon), rerun with the delaminations confined to the impact window:

| `k_s` | NCAMP | Lovejoy & Scotti |
|---|---|---|
| 4.0 | 11.4% | 15.5% |
| 4.5 | 3.2% | 9.2% |
| 4.7 | 1.5% | 9.0% |
| 5.0 | 4.0% | 8.6% |
| 5.2 | 6.5% | 8.4% |
| 5.5 | 10.2% | 10.4% |

4.7 was the pooled optimum of both tiers. Neither change was enough alone.
With the thickness-divided area and the fixed reference area the two
datasets wanted different `k_s` (NCAMP 7.3% and Lovejoy & Scotti 9.6% at
3.5; 15.7% and 4.6% at 4.0). With the energy-balance area and the panel
area, `k_s` ≈ 4.7 fitted both (3.5% and 9.7%) but put the Hasebe set at
31–34%.

**4.7 to 4.8.** The Olsson threshold load was 3.5× too low (see
`docs/physics_models.md`), so the onset energy was about 10× too low:
0.4 J on the NCAMP coupons and 0.8 J on Lovejoy & Scotti's, now 4.7 J
and 6.1–8.3 J. With the corrected onset `olsson_alpha` was refitted to the
median of Lovejoy & Scotti's C-scan areas (0.078 → 0.0865), the
T800S/3900-2B value and the cone factor to Hasebe et al. (below), and
`k_s` again to the pooled empirical and semi-analytical MAE over NCAMP (7
coupons) and Lovejoy & Scotti (8), weighted by coupon count (the two tiers
agree on both datasets):

| `k_s` | NCAMP | Lovejoy & Scotti | Pooled |
|---|---|---|---|
| 4.5 | 4.9% | 9.1% | 7.1% |
| 4.6 | 3.4% | 9.0% | 6.4% |
| 4.7 | 2.3% | 8.8% | 5.8% |
| 4.8 (default) | 1.6% | 8.7% | 5.4% |
| 4.9 | 1.8% | 8.6% | 5.4% |
| 5.0 | 2.3% | 8.5% | 5.6% |
| 5.2 | 4.9% | 8.3% | 6.7% |
| 5.5 | 8.5% | 10.1% | 9.4% |

Keeping 4.7 with the refitted `olsson_alpha` would cost 0.8 points on
NCAMP. The NCAMP damage area falls from about 2,900 to 2,790 mm².

**4.8 kept (membrane-stiffened onset).** The onset energy then gained the
plate's membrane stiffness (`P = k_b w + k_m w³`) and the exact contact
energy (2/5 of `P_c δ` for Hertz instead of 1/2), see
`docs/physics_models.md`. On these thick coupons (deflection at `P_c`
0.1–0.3 of the thickness) the onset falls by 8–9%, mostly from the
contact energy: 4.65 → 4.27 J (NCAMP) and a median 7.2 → 6.5 J (Lovejoy &
Scotti). With the same procedure `olsson_alpha` refits to 0.0855 (from
0.0865; median of Lovejoy & Scotti's areas), the T800S/3900-2B value to
0.0605 and the cone factor to 1.9 (below), and the `k_s` scan again
puts the pooled optimum at 4.8:

| `k_s` | NCAMP | Lovejoy & Scotti | Pooled |
|---|---|---|---|
| 4.5 | 4.8% | 9.1% | 7.1% |
| 4.6 | 3.3% | 9.0% | 6.3% |
| 4.7 | 2.2% | 8.9% | 5.8% |
| 4.8 (default) | 1.5% | 8.8% | 5.4% |
| 4.9 | 1.8% | 8.7% | 5.5% |
| 5.0 | 2.4% | 8.6% | 5.7% |
| 5.2 | 5.0% | 8.3% | 6.8% |
| 5.5 | 8.6% | 10.1% | 9.4% |

Before the refit (linear plate, the constants above) the MAEs were
1.55% (NCAMP), 8.73% (Lovejoy & Scotti) and 21.19% / 23.07% (Hasebe et
al., empirical / semi-analytical); after it they are 1.54%, 8.78% and
21.53% / 23.35% (23.45% semi-analytical once the sublaminate buckling
rectangle followed the ellipse orientation, #165, 23.97% with the
clamped-ellipse sublaminate, #132, and 21.53% with the 2D blister energy
release rate). The NCAMP damage area
is about 2,790 mm² either way.

**4.8 kept (area stepping at the onset, issue #232).** With
`olsson_onset_share` = 1 the default `olsson_alpha` refits to 0.0765
([below](#damage-area-at-the-onset)); the area is unchanged on Lovejoy &
Scotti (their median sets it) and 4% larger on NCAMP, 2,910 mm². The
scan is then flat between 4.7 and 4.8:

| `k_s` | NCAMP | Lovejoy & Scotti | Pooled |
|---|---|---|---|
| 4.5 | 3.3% | 9.3% | 6.5% |
| 4.6 | 2.2% | 9.1% | 5.9% |
| 4.7 | 1.5% | 9.0% | 5.5% |
| 4.8 (kept) | 1.8% | 8.9% | 5.6% |
| 4.9 | 2.5% | 8.8% | 5.8% |
| 5.0 | 3.8% | 8.7% | 6.4% |
| 5.2 | 6.3% | 8.4% | 7.5% |

4.8 is kept: 4.7 gains 0.06 points here, would change every result on a
measured C-scan and on T800S/3900-2B, and goes the wrong way for the
measured areas. Put in place of the predicted ones, they ask for a median
`k_s` of 4.9 (Lovejoy & Scotti) and 5.2 (González's unclustered laminate,
Poe et al. and Portanova) on laminates without blocked plies, so a run
from a C-scan is on average up to 10% too strong on those. NCAMP reports no
area; Falcó et al.'s 2,011 mm² on the same laminate at 30 J would ask for
5.7. Issue #233 followed that for AS4/8552
([below](#as48552-its-own-area-and-strength-constants)). 4.8 now stands
for the other materials on Lovejoy & Scotti alone, whose own optimum (5.2,
8.4%) is half a point better.

The in-sample numbers flatter the model. The fair measure is
cross-dataset (with one area constant for both):
- `k_s` fitted on NCAMP alone (4.7) predicts Lovejoy & Scotti at 9.0% MAE.
- `k_s` fitted on Lovejoy & Scotti alone (5.2) predicts NCAMP at 6.3%.

That is the best case for a new material or layup tested to ASTM
D7136/D7137: the [sets added since](#out-of-sample-sets-added-in-december-2026)
score 4–33%, and both of these datasets share the 8552 matrix. `olsson_alpha` was fitted on Lovejoy & Scotti's areas, so only the
NCAMP damage area is out of sample, and NCAMP reports no area to check
it against.

An equivalent-open-hole model (Whitney-Nuismer point stress with a
finite-width correction) was also tried, with the thickness-divided damage
area. Its characteristic distance calibrates cleanly from the NCAMP
open-hole compression data (d0 = 0.7–1.8 mm). But the predicted damage
spanned 78–126 mm of a 100 mm wide coupon, so the equivalent hole filled
the specimen. It has not been retried with the energy-balance area (about
2,800 mm² on the NCAMP coupons, against about 6,650 mm² then).

**`hasebe_t800s_3900_2b_cai`** is measured data the model is known to miss,
so it is not gated: Hasebe, Higuchi, Yokozeki & Takeda, *Data in Brief* 60
(2025) 111509, with the per-specimen spreadsheets on Mendeley Data
(10.17632/8scdmfdcfb.3, CC BY 4.0). Toray T800S/3900-2B in 8 layups:
cross-ply c8/c16/c24 [0/90]ns, quasi-isotropic q8/q16/q24 [45/0/-45/90]ns,
hard r0 and soft r45 (20 plies). Plates 80 × 80 mm were impacted clamped on
a 60 × 60 mm window (`impact_panel_*`, `impact_boundary`), then trimmed to
80 × 50 mm and tested to JIS K 7089. The 343 specimens struck by a
hemispherical impactor (12.7, 25.4 and 31.8 mm), the 15.9 mm flat-ended
impactor or the 60° cone (2–21 J) are carried, each with its measured
thickness, coupon size, C-scan area and dent. Notes:
- The impactor mass is not reported; 5.5 kg is assumed (DPA scales with
  `(5.5/m)^0.1`).
- In the impact sheet the `[J/mm]` and `[J]` labels are swapped;
  `impact_energy_J` is the column equal to energy per mm × thickness.
- The undamaged coupons fail at 0.4–0.6× the unnotched laminate strength,
  and lower the thinner they are (261–277 MPa for 8 plies, 434–528 MPa for
  24), so the JIS fixture, not the material, limits them. Each case
  therefore carries `measured_pristine_MPa` (the layup's mean undamaged
  strength, the basis of the dataset's own reduction ratio) and is scored
  on predicted knockdown × that strength.
- The 120° cone is left out (the model's cone has a 30° half-angle). The
  cones' shank diameter is not given; 12.7 mm is entered, which the model
  does not use for a conical impactor.
- The model's impactor factors are fitted to these data, the only open set
  that varies the impactor on one material. Over same-layup, same-energy
  groups, against the 12.7 mm hemisphere, the 25.4 and 31.8 mm hemispheres
  left 0.88× and 0.87× the C-scan area (diameter exponent 0.2, was 0.3),
  the 15.9 mm flat-ended impactor 0.20× and the 60° cone 1.20×. Relative
  to a 16 mm hemisphere that is a shape factor of 0.2 (flat) and 1.3
  (conical), where the unsourced previous values were 1.4 and 0.7. With
  the corrected onset energy the tip also changes the onset (through the
  contact stiffness; the linearised cone contact is the softest, so the
  cone's onset is the highest), and the factors were refitted so that,
  in each same-layup, same-energy group, the model's predicted / measured
  area for a tip matches that of the 12.7 mm hemisphere (median over
  groups). That ratio moved from 0.99 to 0.84 for the cone (37 groups)
  and from 0.83 to 0.95 for the flat-ended impactor (11 groups), giving
  1.54 (then 1.5) and 0.21 (kept at 0.2). For the 25.4 and 31.8 mm
  hemispheres it moved by under 5% (1.01 → 1.04, 30 groups; 1.25 → 1.27,
  6 cross-ply groups), so the exponent stays 0.2. With the
  membrane-stiffened onset and the exact contact energy (the elastic
  cone's contact now stores a third of `P_c δ`, not a quarter, which
  raises the cone's onset further) the same procedure moved the cone's
  ratio from 0.97 to 0.81 and the flat-ended impactor's from 0.95 to
  0.92, giving 1.86 (now 1.9) and 0.22 (kept at 0.2); the 25.4 and
  31.8 mm hemispheres moved to 1.03 and 1.26 (the fitted exponent would be
  0.30, but as before a change under 5% keeps 0.2).

The `T800S/3900-2B` preset takes its elastic constants and toughness from
Hasebe's Table 1 and its strengths from the Toray 3900 data sheet (Hasebe's
Xc of 719 MPa is under half the data sheet's ASTM D6641 1779 MPa).
`olsson_alpha` = 0.0605 is fitted to the C-scan areas of the
quasi-isotropic laminates struck by the 12.7 mm hemisphere (median of 38
specimens), with the area growing from zero at the onset
(`olsson_onset_share` = 0, unlike the default; the
material is interlayer-toughened; it was 0.0648 against a default of
0.0865 with the linear plate, and 0.047 against 0.078 while the onset
energy was about 10× too low). It predicts the area of the 329 specimens
with a measured area (11 flat-impactor and 3 25.4 mm hemisphere
specimens show none) at a median 1.03× (per-layup medians 0.77–1.26×,
the highest on the 8-ply cross-ply c8; per-impactor 0.94–1.07×), and the
mean area per impactor over all 343 within 2% for the flat-ended
impactor and the 12.7 and 25.4 mm hemispheres, 13% high for the cone and
18% low for the 31.8 mm hemisphere: 410 against 364 mm² for the 60° cone,
52 against 52 mm² for the flat-ended impactor, and 282 against 281, 280
against 277 and 205 against 251 mm² for the 12.7, 25.4 and 31.8 mm
hemispheres. The onset energy is a median 2.3 J here (0.9–7.3 J): three
24-ply cross-ply specimens struck by the cone at 1.1 J/mm (5.0 J) fall
below it (6.9–7.1 J, most of it the elastic cone's contact energy) and
are predicted undamaged, against 62–72 mm² measured. The 14 specimens
with no measured damage were struck at 2.2–5.9× the predicted onset,
so the data do not test the onset itself.
These area checks are in-sample: `olsson_alpha` and the impactor shape
and diameter factors are fitted to the same specimens. The predicted
dent is a median 0.94× the measured dent over the 308 with a positive one
(in-sample, see *Dent depth* below).

Why the model misses: the damage area is right, but the knockdown map is
not. A constant knockdown (the set's mean, 0.73) scores 30.3%, against
21.5% (empirical and semi-analytical; 24.0% semi-analytical with the
straight-sided strip's energy release rate). The empirical MAE per
layup is 14% (c8), 31% (c16), 18% (c24), 20% (q8), 24% (q16), 37% (q24),
15% (r0) and 4% (r45). The predicted knockdown averages 0.63 against 0.73
measured. Two things remain:
- Layup. At similar delamination area, cross-ply c16 keeps 0.64 of its
  strength and quasi-isotropic q16 0.84; the DPA-based knockdown gives
  both about 0.64.
- Thin, fixture-limited coupons. The undamaged reference is itself
  limited by the JIS fixture (see above), and a `k_s` fitted per layup
  rises with thickness within each family (q8 1.4, q16 1.5, q24 3.2).
  That looks like the fixture, not the material.

A layup factor from Lekhnitskii's `Kt_inf` was tried and helps little
(about 1.6 points with the measured areas) and points the wrong way for
the soft r45 laminate, so no layup term was added. Replicate scatter alone
accounts for about 6–9%.

**`korbelin_m21_t800s_tai`** is measured TAI data: Körbelin, Dreiner &
Fiedler, *Composites Part C: Open Access* 3 (2020) 100074
(doi:10.1016/j.jcomc.2020.100074, CC BY 4.0; TUHH Open Research
hdl 11420/8990). Hexcel M21/T800S [45/0/−45/90]2s, 4.08 mm (16 plies of
0.255 mm). The tension coupons are 250 × 60 mm, impacted on a 40%
scaled-down ASTM D7136 support (a 50 × 30 mm window, `impact_panel_*`)
by a 5.34 kg, 12 mm hemispherical impactor at 25 J (Table 2; the text
says 12.5 mm), and tested at 20 °C in a jig that clamps 5 mm of each
edge against free-edge delamination. The five coupons impacted at 20 °C
are scored; each strength, and the mean of the five unimpacted coupons
(1045.3 MPa, `measured_pristine_MPa`), is read from the coordinates of
the vector markers of the article's Fig. 17, with the y axis set by its
700–1100 MPa tick labels. The digitized means reproduce the reductions
the text states (11.1% at 20 °C, 18.58% at 80 °C, and 25.01% for the
three lowest 80 °C coupons). The mean C-scan area (1,199 mm², Fig. 8)
and dent (0.151 mm, Fig. 7) are recorded on every case, not scored. The
five coupons impacted at 80 °C, three with fibre failure on the impacted
face (736.8–958.5 MPa), are left out, because the model has no impact
temperature.

There is no M21/T800S preset, so the T800S/3900-2B card stands in (same
fibre, also interlayer-toughened). The cases are scored on knockdown ×
`measured_pristine_MPa`, so the card enters only through the damage
mapping and `K_T∞` (3.0, quasi-isotropic), and the predicted footprint
(895 mm², against the measured 1,199) fills the 30 mm window either way:
with `G_IIc` = 1.0 N/mm and an `olsson_alpha` of 0.0855 the area is
1,119 mm² and the width and knockdown do not change.

The coupons keep 0.889 of their strength on average (0.85–0.97).
`tai_notch_fraction` is fitted to that mean: with `wn_d0_mm` = 1 mm the
30 mm footprint needs a 1.4 mm hole, `f` = 0.046; 0.05 is adopted,
knockdown 0.875, MAE 3.5% for both closed-form tiers (the coupons'
scatter about their mean is 3.7%). The fit is in-sample on one energy,
one layup and one thickness, and with the footprint fixed by the window
it constrains only `f · w / d₀`. The previous TAI model, a hole of the
whole damage area in an infinite plate, gave 0.380 here (MAE 57.2%).

The fe3d tier gives 0.872 here (911.1 MPa against 884–1014 MPa, MAE
3.5%, 5 mm mesh). In tension its damage zone keeps its fibre-direction
stiffness and strength (delaminations and matrix cracks cut no fibres)
and loses only its matrix-dominated moduli, and the broken fibres are
the closed-form equivalent hole (1.5 mm across here, below the mesh),
applied as a Whitney-Nuismer notch on the stress of the elements under
it. The result is therefore partly in-sample: the hole size uses
`tai_notch_fraction`, fitted to these coupons; only the zone around it
(fitted on CAI) is out of sample, and it costs little here (0.872
against the closed form's 0.875). Without the hole fe3d gave 0.965 (MAE
9.0%): the zone's matrix cracking alone, nearly flat in energy. Before
the zone kept its fibres, it was softened in every direction in tension
too and failed as if its fibres were cut: 0.335 (MAE 62.2%). See
`docs/physics_models.md`, *Limitations*.

With the hole growing with the impact (below), these coupons sit at
`E / h^1.5` = 3.03. The T800S/3900-2B card's `tai_energy_threshold` of 2.9
is the value at which their grown hole equals this smallest one (1.503
against 1.5 mm), so their score does not move. It is a lower bound from
one condition on a proxy card.

### TAI hole growth

`portanova_as4_3501_6_tai` (issue #229) is the only data at several
energies and thicknesses: twelve means of two AS4/3501-6 coupons, 2.3 to
6.8 mm thick, at nominal dents of 0.13, 1.0 and 2.5 mm. With the fixed 5%
hole the model was 13–30% too strong at the first level and 80–185% at the
other two (MAE 92.4%). The hole each case needs in the model's own formula
runs from 2.4 to 45 mm, from 8% of the footprint width to all of it.

**What the needed hole follows.** Each rule below is fitted to the twelve
knockdowns by least squares on their logarithm, with the hole kept between
5% of the footprint width and that width:

| Hole diameter | Constants | MAE | One thickness left out | One dent level left out |
|---|---|---|---|---|
| 5% of the footprint width (the model until now) | – | 92.4% | – | – |
| A refitted share of the footprint width | 33% | 26.0% | 26.6% | 37.5% |
| `a (E / h − x₀)` | 4.57, 1.39 | 12.5% | 18.1% | 23.2% |
| A share of the width that grows with `E / h^1.5` | 0.159, 0.43 | 10.2% | 13.2% | 19.8% |
| **`a (E / h^1.5 − x₀)`** | **11.25, 0.845** | **4.0%** | **4.8%** | **11.2%** |
| `a (E / h^n − x₀)`, `n` free | 10.6, 0.90, 1.45 | 3.5% | 5.5% | 10.5% |
| `c · dent^p`, the nominal dent | 19.0, 0.87 | 6.1% | 7.0% | 18.6% |

- **Adopted:** `2R = 11.25 (E / h^1.5 − 0.85)` mm (`tai_hole_slope_mm`,
  `tai_energy_threshold`), 4.1% with the rounded constants, and no bias at
  any dent level (+0.1%, +2.6%, +1.3%). The free exponent does not earn
  its third constant. The per-case table is in `docs/physics_models.md`,
  *Empirical tier*.
- **Re-checked with the card's measured toughness** (issue #231, below) and
  the area stepping at the onset (issue #232).
  The table above was computed with the AS4/3501-6 card of the time, whose
  toughness and `olsson_alpha` have changed since; that moves the predicted
  footprints, which bound the hole, by a few percent. On today's card the
  rule refits to 11.26 and 0.845 and scores **4.3%** as used (4.9% a
  thickness left out, 11.2% a dent level left out); the dent rule refits to
  19.05 and 0.87 and scores 6.2% (7.2%, 18.4%); the fixed 5% hole is at
  93.1% (11–188%). The constants are kept.
- **The dent rule** is kept for damage states that have no impact energy
  (a C-scan), with a measured dent.
- **Assumed inputs:** the coupon width (101.6 mm; 76.2 and 127 mm give
  9.0 / 0.78 and 13.3 / 0.88, MAE 4.4% and 5.1%) and the undamaged
  strength (844 MPa, from printed percentages; 5% either way gives
  10.5 / 0.90 and 12.2 / 0.83).

**Outside checks**, on series that are in no dataset here because they
need a stand-in card or a fixture the format does not have. Nothing is
refitted:

| Series | Cases | Fixed 5% hole | Grown hole |
|---|---|---|---|
| Nettles, NASA TP-2981 (1990): AS4/3501 [0/90]2s, 1.1 mm, a 4.2 mm tup over a 10.3 mm hole; five energies read from the plot of Appendix D | 5 | 14% (+12%) | 10.3% (−10.3%) |
| Symons, Oxford thesis (1998), Table 5.4: T300/914 21-ply cross-ply, 2.8 mm, on a 45 mm window, AS4/3501-6 card | 4 | 212% (+212%) | 69% (+69%) |

- **Nettles:** no loss of strength up to 0.8 J and a quarter lost from
  1.5 J, where the report's sections show broken fibres. The model's
  threshold is 0.99 J there. The same material as Portanova's at a sixth
  of the thickness and in another fixture, so the `h^1.5` scaling carries.
- **Symons:** half the strength is lost at 4.4 J, `E / h^1.5` = 0.94, where
  the model has barely passed its threshold (0.90 against 0.54), and it is
  49–87% too strong above. The undamaged coupons failed at their tabs, so
  the true knockdowns are no higher. Fibres break earlier here than in
  AS4/3501-6.

**The threshold depends on the material.** With Portanova's slope, the
threshold that fits each series is 0.85 (Portanova), about 1.1 (Nettles),
0 (Symons, which still leaves 25%) and 2.9 or more (Körbelin et al.). The
presets without tension data (AS4/8552, IM7/8552, T700/2510, T800/epoxy)
take 0.85: cautious for a tougher material, and not measured for any of
them. In the same report as the AS4/3501 series, Nettles' IM7/8551
cross-ply loses strength from about 1.3–1.5 J, against 1.1–1.45 J for
AS4/3501: not far apart.

**fe3d** takes the same hole as a notch on the elements under it and
scores 7.7% on Portanova's cases, all on the weak side (−7.7%; 75.3% too
strong with the 5% hole), and 3.6% on Körbelin et al.'s, as before.

**Not solved:** the threshold of every material but one; laminates other
than quasi-isotropic (Symons' and Nettles' cross-plies bracket the model
from both sides); `E / h^1.5` above 4.8, where the hole is extrapolated up
to the footprint width; and the dent of a predicted damage state, which
past the fibre-failure knee is fitted for two materials only (issue #237,
*Dent depth* below) and is not used.

Other TAI sources looked at and not used as datasets: NASA TP-2981
(Nettles 1990) tests eight-ply coupons over a 10.3 mm hole with a 4.2 mm
tup, a puncture test, and reports its results only as plots (its
AS4/3501 [0/90]2s series is the outside check above); Lovejoy &
Scotti 2019 has no TAI tests; Kötter's 2021 TUHH thesis has fatigue after
impact at one energy only; Itakura et al. 2022 (JSME) is gas-gun
penetration; Poe's NASA reports cover thick filament-wound rocket motor cases;
Körbelin's 2022 TUHH thesis
([hdl.handle.net/11420/12183](https://hdl.handle.net/11420/12183)) has no
TAI test at another energy, layup or thickness.

**`gonzalez_as4_8552_cai`** is measured data, reported but not gated
(`"gate": false`) until the maintainer decides: E.V. González's PhD
thesis (Universitat de Girona, 2010; open on TDX,
[hdl.handle.net/10803/22834](http://hdl.handle.net/10803/22834)), which
tabulates per coupon the tests behind González et al., *Compos Sci
Technol* 71 (2011) 805–817 (ply clustering) and *Compos Struct* 94 (2012)
3364–3378 (simulation). Only the thesis was read in full; the two papers
were read as abstracts. Hexply AS4/8552 tape, 150 × 100 mm coupons
impacted on the ASTM D7136 125 × 75 mm window (four rubber-tipped
clamps, `impact_panel_*`) by a 16 mm hemispherical tup of 5 kg, then
tested in an ASTM D7137 fixture. 19 coupons on 5 laminates:
- L02 quasi-isotropic [(45/0/-45/90)4]s, 32 plies, 5.8 mm, at 38.6, 28.6
  and 19.3 J (4 coupons);
- L03 [(45₂/0₂/-45₂/90₂)2]s and L04 [45₄/0₄/-45₄/90₄]s, the same
  in-plane layup with plies clustered in pairs and fours (4 each);
- L06 cross-ply [(0/90)9]s, 36 plies, 6.8 mm (4);
- L05 quasi-isotropic [(45/0/-45/90)6]s, 48 plies, 8.8 mm, at 38.6 J
  (5 kg) and 58 J (6 and 15 kg) (3).

What is measured and what is not:
- Every value is transcribed from a table or the text; nothing is
  digitized. CAI loads: Tables 4.4 and 4.8, L05 from Table 4.13 and
  section 4.4.4. Laminates, cured ply and plate thickness: Table 3.12.
  C-scan projected areas: Table 4.3, for L02–L04 only (12 coupons).
  Dents: the maximum indentation printed over each contour plot
  (Figs. 4.17 and 4.32), carried on the 9 coupons where the plotted
  specimen is the CAI specimen.
- The strength is the failure load over the nominal 100 mm width times
  the laminate's cured thickness, as the thesis does; per-coupon
  dimensions are not reported. The thesis's Tables 4.9 and 4.13 print
  the result a factor 10 low (16.6 for 96 kN / (100 × 5.8 mm) =
  165.5 MPa).
- No undamaged compression strength is reported, and the L05 and L06
  C-scans are images without a scale. The L05 coupons at 38.6 J and the
  58 J pair are one value each, with the specimen not named.
- The 16-ply L01 (3.0 mm) is left out: the thesis reports global
  buckling in the CAI fixture, and its 197 MPa is near the plate's
  buckling stress.

The thesis's AS4/8552 card (Table 7.1, partly measured on the same
prepreg roll) differs from the `AS4/8552` preset (NCAMP), which is not
changed: E22 7.63 against 9.24 GPa, G12 4.36 against 4.83 GPa, ν12 0.35
against 0.30, Xt 2300 against 1872 MPa (the preset uses NCAMP's
cross-ply back-out), Xc 1531 against 1398 MPa, Yt 26 against 64 MPa (the
thesis applies in-situ factors to it), Yc 200 against 268 MPa and S12 78
against 92 MPa. E11 (128.0 against 127.3 GPa), ν23 (0.45), G_Ic (0.28),
G_IIc (0.79 N/mm) and the density agree.

Scores (MAE, signed bias, AS4/8552's constants of issue #233, which L02's
areas and strengths helped to fit; nothing is fitted to the other
laminates). "Measured area" puts the C-scan area in place of the predicted
one; "vs NCAMP pristine" is the knockdown error against NCAMP's measured
25/50/25 unnotched compression (560.7 MPa; the model gives 543.2 MPa):

| Laminate | n | h (mm) | Empirical MAE (bias) | Semi-analytical MAE | Predicted / C-scan area | Bias with measured area | Knockdown bias vs NCAMP pristine | One scale per laminate |
|---|---|---|---|---|---|---|---|---|
| L02 quasi-isotropic | 4 | 5.8 | 4.6% (−2.5%) | 4.6% | 0.99× | −3.7% | +0.6% | 0.98 |
| L03 clustered ×2 | 4 | 5.8 | 6.8% (+1.3%) | 6.8% | 0.89× | −2.6% | +4.6% | 0.95 |
| L04 clustered ×4 | 4 | 5.8 | 5.3% (+2.6%) | 5.3% | 1.06× | +6.5% | +5.9% | 0.98 |
| L06 cross-ply | 4 | 6.8 | 33.6% (+33.6%) | 33.6% | no C-scan | – | no pristine | 0.74 |
| L05 quasi-isotropic, 48 plies | 3 | 8.8 | 20.6% (−20.6%) | 20.6% | no C-scan | – | −18.0% | 1.26 |
| All | 19 | | 13.8% (max 35.9%) | 13.8% (max 35.9%) | | | | 3.6% MAE |

The replicate floor (coupons at the same laminate and energy) is 2.1%
over 10 coupons. Which channel governs: in the semi-analytical tier the
Soutis bound governs all 19 coupons, so the two tiers agree. (With the
straight-sided strip's energy release rate, before the 2D blister,
delamination growth governed 3: L03 at 28.6 and 19.3 J and L06 at
19.3 J, making L03 at 19.3 J worse, −17% against −8%, and the other two
3–4 points better; semi-analytical MAE 14.4%.) fe3d at the default 5 mm
mesh scores 6.0% MAE on all 19 coupons with the predicted damage, and
3.6% on the 12 with C-scan areas, which are in the fit of its zone factor
(3.7% when they are left out of it). First-ply failure
governs every run, and fe3d is not run in CI.
- L02-S01: 165.8 against 160.3 MPa (+3.4%).
- L06-S01: 153.6 against 166.2 MPa (−7.6%).
- L05 at 38.6 J: 186.8 against 206.0 MPa (−9.3%).

See *fe3d damage-zone factor* above for fe3d with the C-scan areas.

The per-layup pattern:
- **Clustering.** The 5.8 mm laminates score within 5–7%. The C-scans grow
  as the plies are clustered, from 2,878 to 4,273 and 6,100 mm² at 38.6 J,
  and the CAI strength does not change (the papers' conclusion). The
  [rule for thick layers](#layers-of-same-angle-plies) follows both: it
  predicts 2,664, 3,862 and 6,991 mm², and the strength does not count the
  difference. L04-S05 (19.3 J, +13.7%) is the one
  coupon the thesis singles out as low.
- **Cross-ply.** The model keeps too much strength: 33.6% high, one
  scale of 0.74 fits all four coupons (1.2%). The measured CAI of L06
  is the same as L02's (166–167 against 160–171 MPa at 38.6 J), while
  the model's pristine strength is 749 against 543 MPa and its
  knockdowns nearly equal. This agrees with Hasebe et al., whose
  cross-ply laminates need about 25% less strength than their
  quasi-isotropic ones relative to the model, and here the coupons are
  ASTM coupons, so it is not the JIS fixture. It is the opposite of
  Lovejoy & Scotti's hard 50/40/10 laminate, which needs about 26% more
  than its quasi-isotropic coupons. fe3d does not show the cross-ply
  excess: at 38.6 J it gives 151.2 MPa on L06-S01 and 155.3 MPa on
  L02-S01, so it puts the cross-ply 3% below the quasi-isotropic coupon,
  where the measurement is 4% above and the closed-form tiers 38% above.
- **Thickness.** The 48-ply laminate keeps more strength than the model
  gives (23% low). Its C-scans are not tabulated; the thesis says that
  at equal impact they are "quite similar" to L02's, as the model has it
  past the onset (3,774 mm² on both at 38.6 J, against L02's measured
  3,022 mm²), so the miss is mostly in the knockdown map, not the area.

Cross-validation of the layup terms with this dataset as a fourth set
(the CAI study's levers, refitted leave-one-dataset-out: fit on three
datasets with equal weight, score the fourth; validator scoring,
predicted area, on the areas of before issue #232, where "today" scores
as shown). The last column fits on two of the three ASTM datasets
(NCAMP, Lovejoy & Scotti, González) and scores the third, leaving
Hasebe's fixture-limited coupons out:

| Knockdown map | New constants | Held out: NCAMP / L&S / Hasebe / González | Mean | Exponent by fold (without NCAMP / L&S / Hasebe / González) | ASTM-only mean |
|---|---|---|---|---|---|
| Today (`k_s` 4.8, m 0.5) | 0 | 1.5 / 8.8 / 21.5 / 14.3 | 11.5 | – | 8.2 |
| Refit `k_s` | 0 | 2.2 / 8.7 / 21.6 / 14.2 | 11.7 | – | 8.4 |
| `k_s (Kt∞/3)^p` | 1 | 2.2 / 13.9 / 22.8 / 17.9 | 14.2 | +0.40 / +0.76 / +0.75 / −0.37 | 11.8 |
| `k_s (f0/0.25)^p`, 0° fraction | 1 | 2.2 / 21.0 / 22.5 / 15.7 | 15.4 | −0.15 / +0.56 / −0.15 / −0.12 | 14.0 |
| `k_s (Ex/Ex_QI)^p` | 1 | 4.2 / 24.2 / 22.3 / 15.3 | 16.5 | −0.31 / +1.16 / −0.24 / −0.18 | 15.1 |
| `k_s (1 + p f90)`, 90° interfaces | 1 | 1.5 / 12.3 / 22.1 / 16.2 | 13.0 | +0.44 / +0.51 / +0.48 / −0.10 | 13.7 |
| `k_s (h/4.5 mm)^q`, thickness | 1 | 3.5 / 10.1 / 23.0 / 14.8 | 12.8 | −0.09 / +0.22 / −0.20 / −0.14 | 14.0 |

No layup term survives: each one makes the held-out mean worse, by 1.3
to 5.0 points with four datasets and by 3.6 to 6.9 points on the ASTM
sets alone, and each makes the held-out González error worse too (14.8–17.9%
against 14.3%). Fitted on all four, `Kt∞` and the 90°-interface fraction
take González from 14.3% to 10.3% and 7.9% in-sample, but Lovejoy &
Scotti from 8.8% to 11.6–11.7%. The exponents still change sign between
folds: the `Kt∞` and 90°-interface exponents are positive whenever
González's cross-ply is in the fit and negative without it, and the 0°
fraction and Ex exponents are negative whenever Lovejoy & Scotti's hard
laminate is in the fit and positive without it. In every candidate the
hard and the cross-ply laminates sit on the same side of the
quasi-isotropic one (both have more 0° plies, a higher `Kt∞` and a higher
Ex), and the data want them moved in opposite directions, the hard
laminate up and the cross-ply down, so no monotone term in these
quantities can fit both. The result holds with
the measured areas (held-out mean 11.5% today against 11.9–16.7%), and
without L04-S05. Knockdown against NCAMP's measured pristine cannot test
the layup terms here, as the cross-ply has no measured pristine strength.
(Computed with the CAI accuracy study's lever scripts, which are not in
the repository; with the original three datasets they give its 10.6%
held-out mean.)

**`synthetic_selfcheck`** is tautological: each case is produced by running
the empirical tier at a known input, so its MAE is ~0% by construction.
The semi-analytical tier scores 0.0% on it (TAI is the same model, and
Soutis governs every compression case; before the clamped-ellipse
sublaminate of #132 the delamination growth stress was 14.5% lower at
5 J, 1.2% MAE), but CI does not run that tier on it. It
exercises the harness end-to-end and gates regressions in the empirical
pipeline. Regenerate it when the empirical tier changes on purpose; there
is no generator script, so rerun each case through the empirical tier and
write the predicted residual strength into `measured_strength_MPa`.

### Out-of-sample sets added in December 2026

Six sets, 42 cases from five sources, that nothing was fitted to when they
were added. (The growth of the TAI hole has since been fitted to the TAI
set, issue #229; its row below gives both scores.) Every value
was read from the source's own tables, or from its figures where said, and
checked against them. None is gated. Four of them, from three sources, are
the first data on the AS4/3501-6 card.

| Dataset | What it tests | MAE (bias) |
|---|---|---|
| `sun_hallett_im7_8552_cai` | A second IM7/8552 laboratory; ply blocking | 11.9% (+11.7%) when added; 5.3% (+1.7%) now |
| `rhead_as4_8552_cai` | A third AS4/8552 laboratory; stacking sequence | 9.5% (−2.5%) when added; 9.0% (−4.5%) now |
| `poe_as4_3501_6_cai` | Onset energy; 7 mm laminate, 6.8–61 J | 27.9% (+27.9%) when added; 11.4% (+11.4%) now |
| `demuts_as4_3501_6_cai` | Thickness, 6–13 mm, 124–136 J | 35.1% (−35.1%) when added; 33.2% (−33.2%) now |
| `portanova_as4_3501_6_cai` | 4.6 and 6.8 mm, barely visible and visible damage | 3.6% (+0.2%) when added; 5.1% (+0.9%) now |
| `portanova_as4_3501_6_tai` | TAI against energy and thickness | 92.4% (+92.4%) when added; 4.3% (+1.5%) now, in-sample |

The "now" scores of the four AS4/3501-6 sets are with the card's measured
toughness and refitted `olsson_alpha` (issue #231,
[below](#as43501-6-measured-toughness)), which fits the area model to
their damage areas, and with the area stepping at the onset (issue #232,
[below](#damage-area-at-the-onset)), which the areas of all but Rhead's
set helped to size; the strengths remain out of sample for CAI.

The two closed-form tiers are identical on all of them. What they show:

- **Quasi-isotropic laminates without blocked plies are predicted within
  4–11% on average**: 3.7% on Sun & Hallett's sublaminate-scaled laminate,
  5.1% on Portanova's, 9% on Rhead's control, 11.4% on Poe's seven
  coupons (all too strong, by 2% at 6.8 J to 19% at 13.6 J).
- **The model does not follow the stacking order.** Rhead's three laminates
  hold the same plies and were struck at the same 8 J. Their measured
  strengths run from 244 to 349 MPa, the predicted one is 265 MPa on all
  three: 9% too strong on the control, 24% too weak with ±45° plies
  outermost, 1% too weak with 90° plies outermost.
- **Ply blocking.** Sun & Hallett's laminate with plies in pairs is
  predicted 7% too strong (20% before issue #232). Its layers are 0.25 mm
  thick, the limit of the [rule for thick layers](#layers-of-same-angle-plies),
  so its area is the same as the other laminate's, about 0.8 of the measured
  one.
- **Portanova's CAI strengths agree better than the knockdowns**: against
  the report's undamaged strength the knockdowns are 19–32% too low. That
  strength (361 MPa, derived from printed percentages) is low for the
  laminate, where the card gives 501 MPa, and its coupon is not described.
- **Near the onset the model missed the damage altogether** (issue
  #232): Poe's 6.78 J coupon lost half its strength, and with the card's
  generic toughness the predicted onset was 6.85 J, so it was predicted
  undamaged (+93%). With the measured toughness (onset 4.0 J) it was 18%
  too strong, and with the area stepping at the onset it is 2% too strong.
  The onset energy itself is still good only to about a factor of 2, so an
  impact within that range carries a note.
- **Demuts' thick laminates with visible damage are predicted too weak**, by
  24% at 48 plies to 47% at 96, as on González's 48-ply coupons.
- **TAI failed with its fixed hole** (issue #229): 13–30% too strong at
  barely visible damage, 80–185% at a 1 to 2.5 mm dent. The predicted area
  was right at the first level (82–87% of the measured one; 88–127% now)
  and CAI on the same plates within 6%, so the fault was in the TAI
  model: its hole was
  a fixed 5% of the damage width, and these data need 8–18% at barely
  visible damage and over 30% above it. The hole now grows with the impact
  and is fitted to these cases: see [TAI hole growth](#tai-hole-growth).
- **fe3d was about 20% too weak in compression on all three sets it was run
  on** (5 mm mesh), which is what showed that its damage-zone factor does not
  follow the material (issue #235, and
  [fe3d damage-zone factor](#fe3d-damage-zone-factor)). With the factor that
  follows the severity: 8.9% (+2.7%) on Sun & Hallett's coupons, 11.6%
  (−5.9%) on Rhead's and 7.4% (+0.4%) on Portanova's CAI cases; Sun &
  Hallett's and Portanova's are in its fit. On Portanova's TAI cases it was 75.3% too
  strong with the fixed hole and is 7.1% off, too weak, with the grown one. Poe's and Demuts'
  coupons are over the mesh cap.

**`sun_hallett_im7_8552_cai`**: X.C. Sun & S.R. Hallett, *Int J Impact Eng*
109 (2017) 178–195 and *Composites Part A* 104 (2018) 41–59 (Bristol,
accepted manuscripts). IM7/8552, 32 plies of 0.125 mm, plies blocked in
pairs [45₂/0₂/90₂/−45₂]2s ("Ps", 6–16 J) or not [45/0/90/−45]4s ("Ss",
10–20 J), 150 × 100 mm on the ASTM D7136 window, 16 mm tup, 6.35 kg. The
strengths are read from two figures that agree within 0.7 MPa. The CAI
paper does not print each coupon's energy: it follows from matching the
damage area to the impact paper, which prints it per energy (8 of 12) or
plots the diameter (4 of 12). The tup shape (hemispherical) is assumed.

**`rhead_as4_8552_cai`**: A.T. Rhead, R. Butler & N. Baker, *Appl Compos
Mater* 18 (2011) 85–100 (Bath, author manuscript), Tables 1 and 4: four
single coupons of three 32-ply laminates at 8 J, strengths and thicknesses
printed. The impactor mass (5.5 kg) is assumed; the damage is given only as
an enclosing circle, so no area is entered. The text swaps the loads of the
two 90-outer replicates against the table.

**`poe_as4_3501_6_cai`**: C.C. Poe et al., First NASA ACT Conference, 1991
(NTRS 19930021659), Table I: [45/0/−45/90]6s, 7.0 mm, struck by 4.63 kg on a
clamped 127 × 127 mm opening, seven coupons, each with its peak force, C-scan
area and strength. The report's static-indentation coupons of the same
laminate bracket the first delamination at 7.1–7.5 kN; the model's threshold
load is 10.0 kN (13.4 kN with the generic toughness the card had, issue
#231).

**`demuts_as4_3501_6_cai`**: E. Demuts, R.S. Sandhu & J.A. Daniels (Wright
Laboratory), Ninth DoD/NASA/FAA Conference, 1992 (NTRS 19950022064), Table
I: means of 5 to 8 coupons of 48-, 74- and 96-ply laminates of about
12.5/75/12.5, scored on knockdown with the undamaged strength of the same
coupon and fixture. The impactor mass (from energy and velocity), the ply
thickness (from the 9-ply laminate) and the stress (from N per ply) are
derived. The 9- and 26-ply laminates are left out: their undamaged coupons
buckle.

**`portanova_as4_3501_6_tai`** and **`portanova_as4_3501_6_cai`**: M.A.
Portanova, NASA CR-198265, 1995 (NTRS 19960012496), Tables 3, 4 and A1–A3,
the unstitched uniweave laminates [45/0/−45/90]ns of 16 to 48 plies at three
damage levels (nominal dents of 0.13, 1.0 and 2.5 mm). Each case is the mean
of two coupons. The material is AS4 with a light glass fill yarn, resin
transfer moulded with 3501-6, not prepreg tape. The undamaged tension
strength is not printed: the printed percentages give 122.4 ksi (844 MPa) in
all twelve cases, and the TAI cases are scored on knockdown with it. The
tension coupon's width (4 in) is assumed. The 16- and 24-ply CAI coupons are
left out, because the report calls their strengths suspect (buckling).

**Looked at and not added**, from the same search:
- *Usable, with a stand-in card or a conflict to settle first:* Symons
  (Oxford thesis, 1998, Table 5.4), TAI of T300/914 at four energies, over-
  predicted by 68% at a 0.09 mm dent and by 49–87% above it (199–333% with
  the fixed hole; see [TAI hole growth](#tai-hole-growth)); Falcó et al.,
  *Compos Struct* 287 (2022) 115278, AS4/8552, 19 CAI coupons plotted, one
  laminate of which differs by about 20% from another paper of the same
  campaign, and which prints C-scan areas (Fig. 5) typically 1.6 times those
  it plots (Fig. 6); Komus (Manitoba thesis, 2011), CAI of an unnamed T800/epoxy;
  Körbelin's thesis (TUHH, 2022), CAI of M21/T800S at 8–21 J.
- *Withdrawn:* NCAMP's 2008 IM7/8552 CAI values. The impact carriage braked,
  which gave too little damage (CAM-RP-2013-020; removed in CAM-RP-2009-015
  Rev B). Older copies still quote them.
- *Too weak:* DOT/FAA/AR-01/24 (AS4/3501-6): coupons that fail by gross
  buckling, no replicate count, two undamaged strengths that disagree.

### AS4/3501-6: measured toughness

The AS4/3501-6 card had `G_Ic` = 0.26 and `G_IIc` = 1.0 N/mm, generic
values without a source. NASA measured this material in mixed-mode
bending: Reeder, Song, Chunchu & Ambur (AIAA 2002-1746, NTRS 20030005487,
Fig. 2) fit `G_c = 0.082 + 0.473 (G_shear / G_T)^1.75` kJ/m² to the data
of Reeder (1992), re-reduced to ASTM D6671. The card now carries those:
`G_Ic` = 0.082 and `G_IIc` = 0.555 N/mm, a third and a half of what it had
(issue #231). The equation is printed in the figure and was checked on the
page.

The figures in this section are those of that change, on the area law of
the time; the area has since been made to step at the onset (issue #232,
[next section](#damage-area-at-the-onset)), with `olsson_alpha` = 0.0393
on this card.

**What the toughness moves is the onset.** The threshold load scales with
`√G_IIc` and the damage area with `olsson_alpha / G_IIc`. The area per
joule is fixed by measured areas, so `olsson_alpha` is refitted with the
toughness, and the pair gives the same slope as before (0.048 / 0.555
against 0.0855 / 1.0, within 1%).

1. **`olsson_alpha`**: the value that puts the median predicted / measured
   area at 1 over the 22 measured areas on this material, 0.0479, used as
   **0.048**.

   | Areas | n | Before (0.26, 1.0, 0.0855) | Measured toughness, old alpha | With 0.082, 0.555, 0.048 |
   |---|---|---|---|---|
   | Poe et al., 7.0 mm, 6.8–61 J | 7 | 0.81 (0–1.68) | 1.65 | 0.93 (0.32–1.81) |
   | Portanova, 2.3–6.8 mm, 4–85 J | 12 | 1.18 (0.80–2.09) | 2.01 | 1.25 (0.85–2.26) |
   | Demuts et al., 6.3–12.7 mm, 124–136 J | 3 | 0.72 (0.69–0.76) | 1.11 | 0.77 (0.75–0.80) |
   | All | 22 | 0.84, typical 1.41× | 1.78 | 1.00, typical 1.39× |

   The scatter is not reduced: the fit sets the level, and what the
   toughness changes is which impacts leave damage at all.
2. **The threshold load.** Poe et al.'s static-indentation coupons bracket
   the first delamination of the 7.0 mm plate at 7.1–7.5 kN: the model
   gives 10.0 kN (was 13.4 kN), still 1.4 times too high. Kwon & Sankar
   (NASA CR-187624, 1992) pressed three 32-ply AS4/3501-6 laminates on
   rings to their first load drop, 54 tests: the model's threshold is 1.1
   to 1.5 times the mean first-drop load of each laminate (was 1.5 to 2.1)
   at the 3.8 mm the report gives, and 1.5 to 2.0 times at the 4.54 mm NASA
   quotes for the same laminates elsewhere. That set is a check, not a
   dataset: the two thicknesses disagree.
3. **The onset energy.** On Poe's plate, 4.0 J (was 6.85 J). Their 6.78 J
   impact left 806 mm² and took half the strength; it was predicted
   undamaged, and is now predicted with 258 mm² and 18% too strong.

**Strength**, both closed-form tiers (identical on these sets):

| Dataset | Before | With the measured toughness |
|---|---|---|
| `poe_as4_3501_6_cai` | 27.9% (+27.9%), max 92.6% | 12.4% (+12.4%), max 24.2% |
| `portanova_as4_3501_6_cai` | 3.6% (+0.2%) | 5.3% (−2.2%) |
| `demuts_as4_3501_6_cai` | 35.1% (−35.1%) | 36.6% (−36.6%) |
| `portanova_as4_3501_6_tai` (in-sample) | 4.1% (+1.3%) | 4.0% (+1.2%) |

fe3d, re-run on Portanova's 16 coupons (5 mm mesh; Poe's and Demuts' are
over the mesh cap): CAI 19.7% (−19.7%) before and 20.9% (−20.9%) now, TAI
7.9% (−7.9%) and 8.0% (−8.0%).

**What else is fitted on this card**, re-checked and kept:

- The TAI hole growth: it refits to 11.29 and 0.845 (11.25 and 0.85 in
  use); see [TAI hole growth](#tai-hole-growth).
- The dent knee: least squares 1.12 on Portanova's nominal dents (1.01
  before), 1.32× either way at the 1.0 in use; see *Dent depth* below.
- The outside TAI checks: Nettles' cross-ply coupons 10.3% as before,
  Symons' 69% (68.7%, was 69.4%).

**Not solved.** The threshold load is still above the measured ones. The
area follows the energy alone (issue #233), and Demuts' thick laminates
are as far off as before. T700/2510 and T800/epoxy
keep generic toughnesses: no measured values were found for them.

### Damage area at the onset

The model's damage area grew from zero at the onset energy,
`α (E − E_onset) / G_IIc`. Tests show no small areas on the untoughened
epoxies: the first delamination appears at several hundred mm² (issue
#232). At the lowest energies with damage it was 814 mm² (6 J, blocked
plies) and 1,187 mm² (10 J) on Sun & Hallett's IM7/8552, with clean
C-scans below, and 806 mm² on Poe et al.'s AS4/3501-6 at 6.78 J, where the
model gave a quarter to a half of that and strengths up to 25% too high.

The area law now counts a share `s` (`olsson_onset_share`) of the onset
energy once the impact is past it:

```text
A = α (E − (1 − s) E_onset) · 10³ / G_IIc      E > E_onset, else 0
```

**The fit.** 79 measured areas above the onset from seven sources: IM7/8552
(Lovejoy & Scotti 8, Sun & Hallett 12), AS4/8552 (González 12, Falcó et
al. 25, `validation/areas/`) and AS4/3501-6 (Poe et al. 7, Portanova 12,
Demuts et al. 3), one `α` per material refitted at each `s`, so that the
shape of the law is compared and not its level. Typical error (the mean
factor off, either way):

| `s` | 0 (before) | 0.5 | 1 (now) | 1.5 | 2 | 3 |
|---|---|---|---|---|---|---|
| IM7/8552 (20) | 1.26 | 1.18 | 1.12 | 1.08 | 1.09 | 1.12 |
| AS4/8552 (37) | 1.46 | 1.44 | 1.42 | 1.40 | 1.40 | 1.40 |
| AS4/3501-6 (22) | 1.40 | 1.35 | 1.32 | 1.30 | 1.29 | 1.30 |
| The three, rms of the log error | 0.398 | 0.351 | 0.331 | 0.323 | 0.322 | 0.332 |
| T800S/3900-2B (326) | 1.36 | 1.38 | 1.43 | 1.47 | 1.50 | 1.55 |

- **Every untoughened material wants the step**, with a best `s` of 1.7 (IM7/8552),
  1.6 (AS4/8552) and 1.9 (AS4/3501-6), 1.78 together. Leaving out any one
  of the seven sources gives 1.5 to 2.2.
- **1 is used, not 1.8.** The misfit is flat from 1 to 3, 1 gives 88%
  of the gain, and it needs no constant: all of the impact energy
  counts once the threshold load is reached. It also gives the better
  strengths on the coupons that nothing is fitted to (Sun & Hallett 5.3%
  against 7.5% at 1.8, both with `k_s` = 4.8), which was known when 1 was
  chosen.
- **It is not ply blocking.** Blocked plies leave larger areas (1.5 to 1.7 times
  for pairs and 2.1 to 3.1 times for fours on González's laminates, but not
  consistently on Sun & Hallett's), and two of the sets have some. On the 56 areas of
  laminates without blocked plies and without a perforated coupon the best
  `s` is 1.81.
- **T800S/3900-2B keeps `s` = 0** (best 0.09): the areas of Hasebe et al.'s
  interlayer-toughened laminates grow from zero, and `s` = 1 would raise
  their typical error. T700/2510 and T800/epoxy have no measured areas and
  take the default.

`tests/impact/test_onset_share_fit.py` repeats the fit from the data in
this directory.

**`olsson_alpha`** is refitted with it by the rules it had: the default to a
median predicted / measured area of 1 on Lovejoy & Scotti's coupons, 0.0855
→ **0.0765**; AS4/3501-6 to a median of 1 on its 22 areas, 0.048 →
**0.0393**; T800S/3900-2B unchanged. `soutis_k_s` stays at 4.8 (see
[Calibration of `soutis_k_s`](#calibration-of-soutis_k_s)), and so do the
constants of the TAI hole and the fe3d zone.

| Median predicted / measured area | n | Before | Now |
|---|---|---|---|
| Lovejoy & Scotti, IM7/8552 (fitted) | 8 | 1.00 | 1.00 |
| Sun & Hallett, IM7/8552 | 12 | 0.58 (0.24–0.79) | 0.82 (0.55–0.99) |
| González, AS4/8552, unclustered / ×2 / ×4 | 4 / 4 / 4 | 1.25 / 0.80 / 0.52 | 1.40 / 0.86 / 0.55 |
| Falcó et al., AS4/8552 | 25 | 1.44 (0.55–2.16) | 1.49 (0.83–2.66) |
| Poe et al., AS4/3501-6 (fitted) | 7 | 0.93 (0.32–1.81) | 0.90 (0.62–1.62) |
| Portanova, AS4/3501-6 (fitted) | 12 | 1.25 (0.85–2.26) | 1.14 (0.74–2.00) |
| Demuts et al., AS4/3501-6 (fitted) | 3 | 0.77 | 0.67 |

**Strength**, both closed-form tiers (identical on every set):

| Dataset | Before | Now |
|---|---|---|
| `ncamp_as4_8552_cai` (gated) | 1.5% (+0.4%) | 1.8% (−1.1%) |
| `lovejoy_scotti_im7_8552_cai` (gated) | 8.8% (+1.4%) | 8.9% (+1.3%) |
| `sun_hallett_im7_8552_cai` | 11.9% (+11.7%) | 5.3% (+1.7%) |
| `rhead_as4_8552_cai` | 9.5% (−2.5%) | 9.6% (−6.4%) |
| `gonzalez_as4_8552_cai` | 14.3% (+4.5%) | 13.3% (+1.5%) |
| `poe_as4_3501_6_cai` | 12.4% (+12.4%) | 11.4% (+11.4%) |
| `portanova_as4_3501_6_cai` | 5.3% (−2.2%) | 5.1% (+0.9%) |
| `demuts_as4_3501_6_cai` | 36.6% (−36.6%) | 33.2% (−33.2%) |
| `portanova_as4_3501_6_tai` (in-sample) | 4.0% (+1.2%) | 4.3% (+1.5%) |
| Hasebe et al., Körbelin et al. (T800S/3900-2B) | 21.5%, 3.5% | the same |

The two coupons nearest the onset: Sun & Hallett's at 6 J, 25% too strong
before, is within 1%, and Poe et al.'s at 6.78 J, 18% too strong before, is
within 2%.

fe3d (5 mm) goes from 14.5% to 19.5% on Sun & Hallett's coupons, which it
predicted too weak already (issue #235), and moves by about 1 point or
less elsewhere: NCAMP 1.4% → 1.9%, Lovejoy & Scotti 7.3% → 7.2%, González
11.5% → 11.4%, Rhead 20.1% → 20.9%, Portanova CAI 20.9% → 19.8% and TAI
8.0% → 7.7%.

**What follows from `s` = 1.** Past the onset the area is `α E / G_IIc`: it
depends on the energy, the material and the impactor, not on the panel,
its support or the laminate's thickness, which decide only whether the
impact is past the onset. The strength therefore steps at the onset, and
the onset is known only to about a factor of 2 in energy (measured
threshold loads are 0.66 to 1.43 times the predicted ones,
`docs/physics_models.md`), so every result within that factor carries a
note, and an NCR does not clear a panel reported undamaged there.

**Solved since:** AS4/8552, whose areas were over-predicted by 1.4 to 1.5,
[has its own constants](#as48552-its-own-area-and-strength-constants).

**Not solved**, and noted on a run instead (issue #233):

- **Supports more flexible than the window** and **perforation:** the law
  over-predicts the area on the first and is less certain near the
  second. Three corrections were tried and none adopted, see
  [Flexible supports and perforation](#flexible-supports-and-perforation).
- **The stacking sequence** is not in the law, but for
  [thick layers of same-angle plies](#layers-of-same-angle-plies).

### Layers of same-angle plies

Plies of one direction stacked together act as one thick layer. González et
al.'s C-scans grow 1.6 and 2.7 times when the same plies come in pairs and
fours; the area law did not see it (issue #233). Five sources varied the
thickness of the layers and nothing else (areas over those of the thinner layers
at the same energy; layers from the measured laminate thickness where printed):

| Source | Layers (mm) | Energies (J) | Area ratio | Rule |
|---|---|---|---|---|
| Yamada et al., 4.4 mm, stacks of 0.02 mm sheets | 0.14 → 0.27 | 13–30 | 0.55, 0.56, 0.56 | 1.08 |
| Sun & Hallett, IM7/8552, pairs | 0.125 → 0.25 | 10–20 | 1.05, 0.88, 0.80, 1.61, 1.37 | 1.00 |
| Sasikumar et al., T700/M21, 1.7–1.9 mm, single plies | 0.13 → 0.26 | 5, 10.5 | 4.15, 2.70 | 1.06 |
| González et al., AS4/8552, pairs | 0.18 → 0.36 | 19–39 | 1.69, 1.66, 1.48 | 1.45 |
| Liv et al., T800S/M21, threes, dry | 0.18 → 0.55 | 12–30 | 3.62, 3.65, 2.21 | 2.21 |
| Liv et al., the same, wet | 0.18 → 0.55 | 12, 20 | 1.70, 1.43 | 2.21 |
| González et al., AS4/8552, fours | 0.18 → 0.73 | 19–39 | 3.09, 2.86, 2.12 | 2.90 |

**The rule:** the predicted area is multiplied by

```text
f = max(1, t_layer / 0.25 mm)
```

with `t_layer` the laminate's mean layer thickness (`Laminate.layer_thickness_mm`),
held at the thickest tested, 0.73 mm. A layer across the mid-plane counts as two,
since every symmetric laminate has one there. The limit is
`OrthotropicMaterial.olsson_layer_thickness_mm`, the same for every preset; 0 turns
the rule off. A laminate of single plies of usual tape does not change.

- **How good it is:** the typical error of the ratios is a factor 1.65, against
  2.06 without the rule (1.40 against 1.82 without Sasikumar et al.'s thin
  panels). For a source left out of the fit it is 1.74 against 2.06, and the best
  limit runs from 0.22 to 0.27 mm. `tests/impact/test_thick_layers.py` repeats
  the fit from `validation/areas/layer_thickness_areas.json` and the datasets.
- **Below about 0.3 mm the sources disagree**, from half to four times the area, so
  the rule says nothing there. A power of the layer thickness fits as well
  (`t^0.7`, 1.68), but would change every laminate of thicker or thinner tape on
  that evidence.
- **Above 0.27 mm there is one laboratory.** González et al.'s, Liv et al.'s and
  Sasikumar et al.'s coupons are all Girona's.

**The strength hardly falls with the extra area.** González et al. conclude that
clustering does not change the strength after impact, and Liv et al.'s thick
layers lose 5 to 19% for 2.2 to 3.6 times the area. So the Soutis bound does not
count the factor (`soutis_damage_area_mm2`): for an impact it takes the area of the
energy law without `f`, and a measured area is divided by `f`. fe3d sees the whole
area; its strength depends less on it.

| MAE (bias) | | González, pairs | González, fours |
|---|---|---|---|
| Predicted / C-scan area | before | 0.61× | 0.39× |
| | now | 0.89× | 1.06× |
| fe3d, from the impact energy | before | 17.3% (+17.3%) | 19.7% (+19.7%) |
| | now | 3.1% (+3.0%) | 4.5% (+2.2%) |
| Closed form, from the C-scan | before | 14.5% (−14.5%) | 27.2% (−27.2%) |
| | now | 4.6% (−2.6%) | 6.5% (+6.5%) |
| Closed form, from the impact energy | unchanged | 6.8% (+1.3%) | 5.3% (+2.6%) |

- **González et al.'s coupons are in the fit** of the limit, so the first three
  rows are not independent. Liv et al.'s strengths are fitted to nothing: from the
  measured areas the closed form is 13.3% too weak on the thick layers without the
  rule and 11.7% too strong with it, where it is 7.6% too strong on the single plies
  (T800S/3900-2B card as a proxy for T800S/M21; dry coupons).
- **Sun & Hallett's pairs do not change.** They are at the limit (0.25 mm). Their area
  jumps at 16 J, which the law misses, and fe3d stays 12% too strong on them.
- **A severe impact keeps losing strength** once its footprint fills the support
  window, because the bound follows the energy, not the predicted area divided by `f`.
- **In tension** the wider footprint of an impact makes the smallest hole, and the
  largest it may grow to, wider. Nothing was tested.

### AS4/8552: its own area and strength constants

AS4/8552 used the constants of IM7/8552, which shares its resin, until issue
#233. Its measured areas are smaller:

| Source | n | Predicted / measured area at 0.0765 | At 0.054 | `olsson_alpha` for a median of 1 |
|---|---|---|---|---|
| Falcó et al., not perforated | 21 | 1.42 (0.83–2.66) | 1.05 (0.58–1.88) | 0.051 |
| González et al., unclustered (L02) | 4 | 1.40 (1.24–1.46) | 0.99 (0.87–1.03) | 0.055 |
| Both | 25 | 1.41 | 1.00 | 0.054 |
| González et al., clustered ×2 / ×4 | 4 / 4 | 0.86 / 0.55 | 0.61 / 0.39 | 0.089 / 0.141 |

Two laboratories agree within 7%, so the card takes **`olsson_alpha` =
0.054**. The clustered laminates are left out: they have
[a factor of their own](#layers-of-same-angle-plies) (the ratios here are without
it). Falcó et al. also plot areas about 0.6 times these for the same tests
(`caveats` in the file): the measured area depends on the threshold of the scan.

`soutis_k_s` then has to follow. It was fitted partly to NCAMP's strengths with
areas 1.4 times too large, so it was too low, and a run from a real C-scan came
out too strong. It is refitted where the area is measured: NCAMP's seven
coupons with Falcó et al.'s area for the same layup (2,011 mm² at 30 J) ask for
5.7, González's four unclustered ones for 5.2. The card takes **5.5**:

| `k_s` | NCAMP, predicted area | NCAMP, Falcó's area | L02, C-scan area | Rhead | González, all 19 |
|---|---|---|---|---|---|
| 4.8 | 11.0% (+11.0%) | 11.7% (+11.7%) | 6.2% (+5.3%) | 11.5% (+2.1%) | 18.5% (+14.0%) |
| 5.2 | 5.4% (+5.4%) | 6.1% (+6.1%) | 3.5% (0.0%) | 9.3% (−1.8%) | 15.2% (+8.1%) |
| 5.4 | 2.9% (+2.8%) | 3.5% (+3.5%) | 4.1% (−2.5%) | 9.1% (−3.6%) | 14.2% (+5.4%) |
| **5.5** | 2.0% (+1.5%) | 2.5% (+2.2%) | 4.6% (−3.7%) | 9.0% (−4.5%) | 13.8% (+4.1%) |
| 5.6 | 1.5% (+0.3%) | 1.7% (+1.0%) | 5.2% (−4.9%) | 9.2% (−5.4%) | 13.5% (+2.9%) |
| 5.8 | 2.2% (−2.1%) | 1.9% (−1.4%) | 7.1% (−7.1%) | 9.9% (−7.1%) | 13.3% (+0.4%) |

- **From an impact energy** little changes: NCAMP 1.8% → 2.0%, Rhead 9.6% →
  9.0%, González 13.3% → 13.8%. The former two errors, area too large and
  `k_s` too low, cancelled there.
- **From a C-scan** the result is right on laminates without blocked plies,
  where it was 5 to 12% too strong. On clustered plies it was 14.5% (pairs)
  and 27% (fours) too weak, until the
  [rule for thick layers](#layers-of-same-angle-plies): 3% too weak and 7% too
  strong now.
- **In tension** a severe impact now leaves more strength (0.245 of the
  pristine one on 16 plies at 30 J, was 0.222): the hole for the broken fibres
  is no wider than the footprint, which is narrower. No tension data on
  AS4/8552 check this.
- **The other materials keep 4.8.** Their measured areas ask for 4.9 (Lovejoy
  & Scotti) and 5.2 (Poe et al., Portanova), and 4.3 (Sun & Hallett).

### Flexible supports and perforation

Past the onset the area law gives the same area on any support (with `s`
= 1, [above](#damage-area-at-the-onset)). Tests say that a support more
flexible than the ASTM D7136 window leaves less damage at the same energy:

| Source | Support | Laminate | Predicted / measured area |
|---|---|---|---|
| Sun & Hallett (2017), `areas/support_size_areas.json` | 250 × 150 mm window, twice the standard one | ply-blocked IM7/8552, 4 mm | 2.2 at the centre and 2.0 offset along the length, both at 12 J: 520 and 569 mm² measured on the published C-scans, against the 1,350 mm² printed for the same laminate at 12 J on the standard window (0.85 there). 0.9 at 5 J beside the window's edge, where the plate is as stiff as on the standard window |
| Ambur & Kemmerly (1998), same file | 9 × 5 in opening, simply supported | 48-ply quasi-isotropic AS4/3502, run with the AS4/3501-6 card and an assumed 0.127 mm ply | 1.2 over 17 plates at 14 to 34 J (0.86 to 1.85) |
| Nettles & Douglas (NASA/TP-2000-210481), not in the repo | 305 mm square openings | IM7/8552, 2 and 6 mm | 4.1 to 6.8 by group. X-ray areas; their 51 and 102 mm openings are at 1.6 to 3.3 already |
| Demuts et al., `datasets/demuts_as4_3501_6_cai.json` | 127 × 127 mm | AS4/3501-6, 6 to 13 mm, 124 to 136 J | 0.68: under-predicted |

Two more studies say the same in kind. Jackson & Poe (NASA TM-104189,
1992) found the delamination diameter of AS4/3501-6 plates set by the
impact force alone, whatever the plate size, the support or the way of
impacting, and conclude that at a given kinetic energy the damage
decreases with increasing plate size. Minak & Ghelli (Composites Part B
39 (2008) 962–972; the numbers are from chapter 3 of Ghelli's Bologna
thesis) give 570 mm² for the largest delamination of a T300/epoxy plate
clamped on a 76 mm opening and 428 mm² on a 200 mm one after the same
1.5 m drop.

`mapping.support_onset_ratio` measures the support in the model's own
terms: the onset energy on the support over that of the same laminate and
impactor on the window. It is 2.3 and 1.7 for Sun & Hallett's two
over-predicted impacts and 0.84 for the one beside the edge, 2.2 for Ambur
& Kemmerly's plates, 1.7 to 5.3 for Nettles & Douglas's 305 mm openings,
1.3 to 1.6 for Demuts' three thicknesses, and 1.2 to 1.5 for a standard
150 × 100 mm coupon resting on its own edges.

**Tried, and not adopted:**

1. *The same first delamination on every support.* The step at the onset
   is taken as that on the window: `α (E − E_onset + E_onset,window) /
   G_IIc`, with no new constant. Sun & Hallett's two impacts go from 2.2
   and 2.0 to 1.2 and 1.5 and Ambur & Kemmerly's plates from 1.20 to 0.93.
   Nettles & Douglas's 305 mm groups stay at 3.8 to 6.3, Demuts' at 0.66.
2. *The force keeps rising past the onset.* The energy the more flexible
   plate stores as the load rises past the threshold is taken out as well,
   with the measured rise of the peak force (`F / P_c = (E / E_onset)^0.36`
   on the window, from the peak forces of 74 impacts of two studies, rms
   log error 0.15). Sun & Hallett's go to 1.1 and 1.3 and Nettles &
   Douglas's 305 mm groups to 2.3 to 5.2, but Ambur & Kemmerly's fall to
   0.68 and Demuts' to 0.58: the unsafe side.
3. *No growth past perforation.* The area is held at the energy at which
   the predicted dent reaches half the thickness. Falcó et al.'s seven
   such coupons improve (typical error a factor of 1.4 → 1.2); with
   Portanova's and Demuts', twelve in all, it gets worse (1.4 → 1.5):
   Falcó's laminates 351 and 361 and Portanova's 48-ply one stop growing
   there, the thinner ones do not.

**Why not.** Rules 1 and 2 raise the predicted strength of a panel on a
wide support, by 5 to 18% and 12 to 34% on four panels of 250 × 150 to
500 × 300 mm struck at 12 to 30 J, and no strength measured after an
impact on such a support is at hand to check that. Demuts' coupons are
under-predicted in area and strength already (−33%). Ambur & Kemmerly's
failure loads are in the data file but cannot be used: the paper gives
neither the width nor the thickness of the plates, and the two plates
with no C-scan damage failed at the load of plates with 850 to 1,200 mm²
of it. The present error is on the safe side. Rule 1 is the lead to
follow once a strength series on a wide support turns up.

**What a run does.** From a `support_onset_ratio` of 1.5
(`mapping.FLEXIBLE_SUPPORT_ONSET_RATIO`) a run that predicts damage notes
"Flexible support": the area is probably too large, which errs on the safe
side, and a measured C-scan gives a closer estimate. T800S/3900-2B, whose
`s` is 0, gets no such note: its law takes the support's onset energy out.
A dent cut to half the thickness was noted already as a probable
perforation. The note now adds that the area is less certain there: over
the 19 measured impacts in `validation/` whose predicted dent is on that
bound the law gives 0.7 to 2.0 times the measured area (median 1.0).
`tests/impact/test_support_size_areas.py` repeats the comparisons with the
data in the repo.

### Matrix toughness

In the model a tougher matrix acts through `G_IIc`: the damage area goes as
`1 / G_IIc`, the onset comes later, and the strength follows the area.
Nettles & Scharber (NASA/TP-2017-219635) give an outside check of that:
IM7 fibre in seven epoxy resins whose `G_II` runs from 840 to 2,275 J/m²
(IM7/8552's card has 790), as 32-ply quasi-isotropic laminates struck at
about 11 J on a clamped 63.5 mm opening, with the damage width and the CAI
strength of each (`toughness/nettles_scharber_im7_resins.json`). The
resins are anonymous, so the comparison takes the IM7/8552 card and
changes only `G_Ic` and `G_IIc` to each resin's measured values. Nothing is
fitted.

| Resin | `G_II` (J/m²) | Damage width (mm) | Diameter of the predicted area / width | CAI measured (MPa) | From the impact | From the measured width |
|---|---|---|---|---|---|---|
| 1 | 2,275 | 14.2 | 1.56 | 452 | 339 (−25%) | 403 (−11%) |
| 2 | 1,995 | 21.1 | 1.12 | 365 | 330 (−10%) | 347 (−5%) |
| 3 | 1,487 | 25.1 | 1.08 | 304 | 309 (+2%) | 321 (+6%) |
| 4 | 1,452 | 25.4 | 1.08 | 303 | 308 (+2%) | 319 (+5%) |
| 5 | 1,120 | 29.7 | 1.06 | 288 | 288 (0%) | 296 (+3%) |
| 6 | 857 | 31.2 | 1.14 | 279 | 269 (−4%) | 289 (+3%) |
| 7 | 840 | 32.8 | 1.12 | 269 | 264 (−2%) | 281 (+4%) |

- **Damage size.** For six of the seven resins the diameter of a circle of
  the predicted area is 6 to 14% above the measured width. The measured
  width falls as `G_II^−0.69`, the predicted diameter as `G_II^−0.49` (the
  area as `1 / G_IIc`), so the model under-states the gain of the toughest
  resin: 1.56 times at 2.9 times IM7/8552's toughness.
- **Strength.** 6.2% mean absolute error from the impact (bias −5.2%), and
  5.4% (+0.8%) with a circular delamination of the measured width as the
  damage. Five resins are within 4% from the impact; the two toughest are
  under-predicted, by 10 and 25%, which is the safe side. Measured strength
  goes as `G_II^0.43`, predicted as `G_II^0.25`.
- **What it does not show.** The damage is a width on a flash thermography
  image, compared with the diameter of an area. The elastic constants and
  strengths are IM7/8552's for every resin, the CAI strengths are
  normalised to 60% fibre volume by the authors, and the impactor's mass
  is not given (2 to 10 kg moves the predicted strength by 4%). One energy
  and one laminate.

`tests/analysis/test_toughness_check.py` repeats the table.

### Dent depth

The validator prints, for each dataset that records `measured_dent_mm`,
the median predicted / measured dent (and its 10–90% band) over the cases
with a positive measured dent. It is reported, not gated.

The dent law `d = dent_beta (E − E_onset)^dent_gamma · S_shape`
(`src/bvidfe/impact/dent_model.py`, `docs/physics_models.md`) is fitted
as follows:

1. Take every Lovejoy & Scotti and Hasebe et al. case with a measured dent
   (351; 316 positive, 34 of the 40 flat-ended Hasebe dents and one
   hemispherical one are recorded as 0). Compute `E_onset` with the code
   (`bvidfe.impact.olsson.onset_energy` on the case's impact panel,
   boundary and impactor, at the panel centre), so a later onset change
   is refitted by rerunning the fit.
2. `dent_beta`, `dent_gamma`: least squares on
   `log d = log dent_beta + dent_gamma log(E − E_onset)` over the
   hemispherical cases with a positive dent above onset (8 Lovejoy &
   Scotti, 210 Hasebe), each dataset weighted equally (weight
   1 / n_dataset). Result 0.0441 mm/J^0.569 with the linear-plate onset
   energy, used as 0.044 and 0.57 (unweighted: 0.0416, 0.609). With the
   membrane-stiffened onset the refit is 0.0390 mm/J^0.601 (unweighted
   0.0338, 0.686); the constants as used still score within 6% of 1 per
   dataset (table below), so they are kept.
3. Shape factors (Hasebe only), relative to the hemispherical law: the 60°
   cone's median measured / predicted (8.57 with the linear-plate onset,
   used as 8.5; 9.83 against the refitted law above), and the flat-ended
   impactor's mean measured over mean predicted (0.027, used as 0.03;
   0.028 refitted; most of its dents are 0, so a median or log fit is
   undefined).
4. Score: median predicted / measured and log-sd per dataset, material,
   impactor and layup; fit on one dataset and predict the other; refit
   with `E_onset` scaled by 0.5 and 1.5.

Results with the constants as used:

| Cases | n | Median pred / meas | 10–90% | log-sd |
|---|---|---|---|---|
| Lovejoy & Scotti, IM7/8552, hemispherical | 8 | 1.01 | 0.96–1.10 | 0.06 |
| Hasebe et al., T800S/3900-2B, all positive dents | 308 | 0.94 | 0.52–1.44 | 0.57 |
| Hasebe, 12.7 / 25.4 / 31.8 mm hemisphere | 98 / 95 / 17 | 0.78 / 1.12 / 1.44 | | 0.45 / 0.50 / 0.62 |
| Hasebe, 60° cone | 92 | 0.91 | 0.47–1.12 | 0.44 |
| Hasebe, flat-ended (positive dents only) | 6 | 0.18 | | |

Per Hasebe layup (hemispherical) the median is 0.74 (q8) to 1.13 (c8).
The mean flat-ended dent is 0.0039 mm predicted against 0.0034 mm
measured. Cross-dataset: fitted on Hasebe alone (0.0313, 0.732) the law
predicts Lovejoy & Scotti at 1.38×; fitted on Lovejoy & Scotti with
Hasebe's exponent (0.0225), Hasebe's hemispherical dents at 0.71×
(Lovejoy & Scotti's two energies alone give an exponent of 0.81 and
Hasebe at 0.61×). The earlier form scaled by `G_Ic` and thickness,
`d / h = β ((E − E_onset) / (G_Ic h²))^γ`, refitted the same way, gives
1.54× on Lovejoy & Scotti from Hasebe, so neither is in the law and one
pair serves both materials. With `E_onset` halved the refit is (0.034,
0.63) and the constants as used score 1.04 / 1.09 (Lovejoy & Scotti /
Hasebe); with it 1.5× higher, (0.048, 0.55) and 0.97 / 0.77. The `h / 2`
cap binds on 7 of the 351 cases, all 8-ply specimens struck by the cone at
5.1–5.2 J (uncapped, up to 1.04× the cap), whose measured dents
(1.3–1.9 mm) are themselves deeper than `h / 2`; 18 thin-laminate cone
dents exceed `h / 2`.

Before the fit the law was `h · 0.05 · ((E − E_onset) · 10³ / (G_Ic h²))^0.5`,
on the `h / 2` cap for 345 of the 351 cases (the other six were three
below onset and three 4.6 mm cross-ply specimens at 0.95 of the cap):
median 8.2× (7.5–8.8×) on Lovejoy & Scotti and 9.0× on Hasebe. Its units
were consistent (J → N·mm against `G_Ic` in N/mm); the constants had never
been fitted, and uncapped it was 33× (Hasebe) and 51× (Lovejoy & Scotti)
the measured dents.

#### Past the fibre-failure knee (issue #237)

Every dent in the fit above is at an impact severity `E / h^1.5` of 3.6
J/mm^1.5 or less (E in J, h in mm) and below a knee. Past the knee the
peak load stops rising, fibres fail under the impactor, and the dent
deepens several-fold within a few joules. The law above does not have
that: over the hemispherical dents in the table below, 27 of the 47 of
0.30 mm or more were predicted under 0.30 mm, and on the two materials
with a series the dents of 1 mm or more were 2.4 to 18 times the
prediction. A second term is added,

```
d = dent_beta (E − E_onset)^dent_gamma · S_shape
    + dent_fibre_coeff_mm · max(0, E / h^1.5 − dent_knee_severity)²
```

for a hemispherical impactor, still capped at `h / 2`
(`dent_model.dent_estimate`).

**Data.** `validation/dents/falco_as4_8552_dents.json`: Falcó et al.
(Compos. Struct. 287, 2022, 115278), 40 dents on five AS4/8552 laminates
of 2.9 to 6.3 mm (16 to 34 plies of 0.184 mm), one coupon per energy from
6 to 70 J, a 12.7 mm hemispherical impactor on the 125 × 75 mm window.
The dents are read from the vector markers of Fig. 2(a) (0.01 mm, 0.1 J);
thicknesses, layups, window and impactor are printed. The figure prints
the energy at which each laminate reaches 1 mm (21, 23, 33, 35, 60 J);
the series read off cross 1 mm within 1 J of each. A 41st point (laminate
181 at 27 J) sits on the top edge of the axis and is left out. The paper
reports no residual strength, so this is not a validation dataset.

**Fit.**

1. `E_onset` from the code, on the window, as above; the first term with
   the constants as used.
2. Log least squares on the 40 dents for the coefficient and the knee,
   with the exponent on the excess fixed at 2 and the severity exponent
   at 1.5: 0.276 mm and 1.99 J/mm^1.5 (0.272 and 2.00 with a soft-L1
   loss). Used as **0.27 and 2.0** for AS4/8552.
3. The two fixed exponents. Free, the exponent on the excess is 1.87
   (typical error 1.44× either way, off the cap). With the severity as
   `E / h^n`, the typical error is 1.57× at n = 1, 1.48× at 1.25, 1.44× at
   1.5, 1.41× at 1.75 and 1.47× at 2 (1.61 fitted free): 1.5 is kept, the
   exponent the TAI hole rule found on another material.
4. Leave one laminate out, refit, predict it: 1.54×, 1.52×, 1.30×, 1.58×
   and 1.72× (181, 181T, 252, 351, 361), with knees of 1.89 to 2.18;
   without the second term those laminates are at 2.1× to 3.2×.

"Typical error" is `exp(mean |ln(predicted / measured)|)`: 1 is exact, 2
a factor of two either way.

**AS4/3501-6.** Portanova's panels (NASA CR-198265, `[45/0/−45/90]ns`
of 2.3 to 6.8 mm, the TAI dataset) were impacted to three damage levels
at nominal dents of 0.005, 0.04 and 0.10 in (0.13, 1.0, 2.5 mm): targets
per level, not measurements per panel. With the AS4/8552 coefficient, the
least-squares knee on those twelve is 1.12 (any knee from 0.85 to 1.3 is
within 4% of it); **1.0** is used. One thickness left out of that fit at
a time: 1.56×, 1.16×, 1.17× and 1.59× on it (2.8× to 5.0× without the
second term). (On the card with NASA's toughness, issue #231; with the
card's earlier toughness the knee was 1.01.)

**The other presets.** IM7/8552 and T800S/3900-2B have no dent past a
knee: Lovejoy & Scotti's reach a severity of 3.63 and Hasebe et al.'s
3.58 on the first term alone (1.01× and 0.99×). Applying the AS4/8552
knee to them would over-predict Lovejoy & Scotti 2.3× and Körbelin et
al.'s M21/T800S dent 3.6×. So their cards carry no coefficient, and a
knee just past their data (3.65 and 3.6). T700/2510, T800/epoxy and the
default card have no dent data at all and take the earliest knee measured
(1.0), also without a coefficient. Past the knee of a card without a
coefficient, and for a conical or flat-ended impactor on any card, the
dent is the first term alone and is reported as a **lower bound**
(`AnalysisResults.dent_basis`, the run's notes, the sweeps' `dent_basis`
column, the NCR and the animations).

**Results**, hemispherical impactors, with the constants as used.
"Missed" counts dents of 0.30 mm or more predicted under 0.30 mm.

| Dents | n | Severity | Typical error, before → after | Median pred / meas | Missed |
|---|---|---|---|---|---|
| Falcó et al., AS4/8552 (the fit) | 40 | 0.6–5.9 | 2.67× → 1.48× | 0.42 → 1.05 | 15 → 0 of 23 |
| Portanova, AS4/3501-6, nominal dents (the knee) | 12 | 1.0–4.8 | 3.50× → 1.32× | 0.24 → 1.03 | 5 → 0 of 8 |
| González et al., AS4/8552 (out of sample) | 9 | 1.1–2.8 | 1.61× → 1.54× | 0.76 → 0.76 | 3 → 3 of 4 |
| Symons, T300/914 on the AS4/3501-6 card (out of sample, not in the repository) | 4 | 0.9–2.6 | 6.1× → 2.4× | 0.15 → 0.42 | 3 → 0 of 3 |
| Lovejoy & Scotti, IM7/8552 | 8 | 3.2–3.6 | 1.05× (unchanged) | 1.01 | 0 of 8 |
| Sun & Hallett, IM7/8552 | 12 | 0.8–2.5 | 1.37× (unchanged) | 1.23 | none ≥ 0.30 |
| Hasebe et al., T800S/3900-2B | 210 | 0.5–3.6 | 1.43× (unchanged) | 0.99 | 1 of 1 |
| Körbelin et al., M21/T800S on the T800S/3900-2B card | 1 | 3.0 | 1.71× (unchanged) | 1.71 | none ≥ 0.30 |

Over all of these, 27 of the 47 dents of 0.30 mm or more were predicted
under 0.30 mm before and 4 are now; 1 of the 249 smaller ones is
predicted over it, as before.

**What it does not capture.**

- *Ply clustering.* González et al.'s three missed dents are on their
  clustered laminates (`[(45₂/0₂/−45₂/90₂)₂]s` and `[45₄/0₄/−45₄/90₄]s`):
  0.48, 0.75 and 0.49 mm at severities of 1.4 to 2.0, below the knee
  fitted on unclustered laminates. Their unclustered one is on the curve
  (0.21 mm at 1.4 and 2.0; 0.84 mm at 2.8, predicted 0.48 mm).
- *The support.* Both fits are on a 125 × 75 mm window (127 × 76 mm).
  Nettles & Douglas (NASA/TP-2000-210481) impacted `[45/90/−45/0]ns`
  IM7/8552 plates of 1 to 6 mm on square openings of 51 to 305 mm, with
  51 dents printed (Tables 15–20), measured 24 h after the impact. On the
  152 and 305 mm openings the 1 and 2 mm plates kept dents of 0.05 to
  0.4 mm at severities of 6 to 11; on the 51 and 102 mm openings the
  2 mm plates reached 0.28 to 0.46 mm at 2.8 to 3.7 and one was
  penetrated at 4.1. The report does not give the tup diameter, so the
  set is a check and not a dataset: with 12.7 mm assumed the first term
  alone is at a median 1.34× on the 50 that have a drop mass (typical
  1.75×). A run notes a support more than 1.5× the fitted window.
- *The impactor.* 12.7 mm hemispheres in both fits; the first term's
  diameter bias (above) carries over. Symons' light impactor (0.24 kg) on
  a 45 mm ring gave 0.75 to 5.6 mm at severities of 1.9 to 2.6, 1.7 to
  6 times what the AS4/3501-6 card predicts for them.
- *Perforation.* The `h / 2` cap binds on 4 of the 40 fitted dents, whose
  measured values are 0.87 to 3.2 times `h / 2`. Off the cap the fit is at
  1.44×.
- *Time.* Falcó et al. do not say when the dent was measured; dents
  relax (above).

A published form exists for this regime (Caprino, Langella & Lopresto,
Composites B 34, 2003: indentation against the impact energy over the
penetration energy, the latter a power of thickness × tup diameter). Its
constants could not be retrieved while this was written, so none of them
is used here; the severity `E / h^1.5` has the same thickness scaling.

CI gates the empirical tier on every dataset and the semi-analytical tier on
the measured ones, at 1.25x each dataset's target. A dataset may set
`"gate": false` with a `gate_note` for a known miss: it is still run and its
error printed, but it cannot fail the gate. `hasebe_t800s_3900_2b_cai` does. The fe3d tier
is run on the first three synthetic cases as a smoke run, not a gate: the
synthetic set is empirical-tier output, so its error there (29.2%) measures
the difference between the tiers, not fe3d's accuracy.

### Knockdown against the measured pristine strength

The gated MAE scores a strength. A case without `measured_pristine_MPa`
(NCAMP, Lovejoy & Scotti) is scored on the predicted knockdown times the
model's own pristine (unnotched) strength, so an error in that pristine
strength can hide an error in the knockdown, or the other way round. For
each case with a measured undamaged strength `P`, the validator therefore
also reports, without gating them:
- **knockdown error** = predicted knockdown / (measured residual / `P`) − 1;
- **pristine error** = model pristine strength / `P` − 1.

Each is printed as MAE and mean signed bias, per dataset and per
`layup_label` (a `knockdown (reported, not gated)` line after the MAE
line, one `layup` line per group), next to the gated strength MAE and its
bias. Where no case has a `P` it prints `n/a`. The per-case table gains
the columns `layup`, `predicted_pristine_MPa`, `measured_pristine_MPa`
(the `P` used), `measured_knockdown`, `knockdown_error_pct` and
`pristine_error_pct` (signed), and `knockdown_summary(df)` returns the
same numbers as a dict. `P` is `measured_pristine_MPa` when the case has
one (an undamaged coupon of the same test), else `measured_unnotched_MPa`.
That field is reported only, never scored: the measured unnotched strength
of the same material and layup family from another source. NCAMP and
Lovejoy & Scotti test no undamaged coupons, so their cases carry NCAMP's
RTD unnotched compression, normalized to the cured ply thickness (the
values of `tests/validation/test_unnotched_strength_ncamp.py`): AS4/8552
25/50/25 560.7 MPa (CAM-RP-2010-002), IM7/8552 25/50/25 600.2 MPa and
50/40/10 833.2 MPa (CAM-RP-2009-015). The Lovejoy & Scotti hard laminate
has the 50/40/10 ply fractions in another stacking, which the ply-discount
pristine strength does not depend on. The reference comes from other
coupons and another laboratory than the CAI tests, so the knockdown error
carries a few percent of that uncertainty.

Empirical tier (semi-analytical identical on every dataset):

| Dataset / layup | Cases | Strength MAE / bias (gated) | Knockdown MAE / bias vs measured pristine | Pristine error |
|---|---|---|---|---|
| NCAMP, 25/50/25 | 7 | 2.0% / +1.5% | 4.8% / +4.8% | −3.1% |
| Lovejoy & Scotti, all | 8 | 8.9% / +1.3% | 13.7% / −3.7% | MAE 6.1% / bias +6.1% |
| Lovejoy & Scotti, QI 25/50/25 | 4 | 10.2% / +10.2% | 10.0% / +10.0% | +0.2% |
| Lovejoy & Scotti, hard 50/40/10 | 4 | 7.6% / −7.6% | 17.4% / −17.4% | +11.9% |
| Hasebe et al. (scored on `P`) | 343 | 21.5% / −6.6% | the same | +101% (−7% r45 to +237% c8) |
| Körbelin et al., TAI (scored on `P`) | 5 | 3.5% / −1.4% | the same | −3.9% (proxy card) |

On Lovejoy & Scotti the 8.9% is a cancellation. The model puts the hard
laminate's pristine strength at 932.6 MPa, 11.9% above NCAMP's 833.2 MPa,
and its knockdown (0.239) 17.4% below the measured one (0.283–0.299
against NCAMP's pristine strength); the product is 7.6% low. The
quasi-isotropic coupons have the right pristine strength (+0.2%) and a
knockdown 10.0% high. Against the measured pristine strength the dataset's
knockdown MAE is 13.7%, and the knockdown map has a +10% / −17% split
between the two layups that the strength MAE shows only as +10% / −8%.
On NCAMP the two errors offset a little the other way: pristine −3.1%,
knockdown +4.8%, strength bias +1.5%. On a case scored on
`measured_pristine_MPa` the knockdown error is the signed strength error,
and the pristine error measures the test rather than the model: Hasebe
et al.'s undamaged coupons are fixture-limited (above), and only the soft
r45 laminate, which the fixture does not limit, has a pristine strength
near the model's.

The IM7/8552 card's `Xc` (1590 MPa, a generic value) is not NCAMP's, and
the pristine compression strength of every layup scales with it. The
NCAMP data do not give one `Xc` for both laminates: 1420 MPa puts the
50/40/10 laminate on 833.2 MPa but the 25/50/25 laminate 10.5% low, and
1587 MPa fits 25/50/25 only. The pristine error of the hard laminate is
therefore a layup error of the ply-discount strength as much as a
material constant.

## Unnotched (pristine) strength

Every tier divides by the same pristine strength, the unnotched laminate
strength from ply-discount last-ply failure on classical lamination
theory. `tests/validation/test_unnotched_strength_ncamp.py` checks it
against the NCAMP RTD unnotched tension and compression strengths of
AS4/8552 (CAM-RP-2010-002) and IM7/8552 (CAM-RP-2009-015) in the
25/50/25, 10/80/10 and 50/40/10 layups, twelve values in all
(predicted / measured):

| Pristine strength | Range | Mean | Mean \|log error\| |
|---|---|---|---|
| Thickness-weighted ply-strength average (v0.2.0) | 1.17–2.85× | 1.75× | |
| Laminate strength, unidirectional-coupon `Xt` | 0.83–1.19× | 1.00× | 10.9% |
| Laminate strength, NCAMP cross-ply back-out `Xt` (current) | 0.83–1.14× | 0.97× | 8.4% |

The 0.2.0 average treated the plies as sharing stress; they share strain,
so the off-axis plies were credited with strength they never reach before
the 0° fibres break. With the unidirectional-coupon `Xt` (AS4/8552
1996 MPa, IM7/8552 2560 MPa) the 0° plies outlived the ±45 cracking and
the fibre-governed tension strengths came out 5–19% high; NCAMP's
cross-ply back-out value (1872 and 2238 MPa) is the 0° ply strength
realised inside a laminate and puts the 50/40/10 laminates at
0.99–1.02×. Where the ±45 plies cracking in shear sets the strength, one
`S12` cannot fit both families: 25/50/25 tension is 4% (IM7/8552) and 14%
(AS4/8552) high, 10/80/10 tension 10% low and 10/80/10 compression
15–17% low.

### Compression: a cap on the 0° ply strain

In compression no ply cracks before the 0° fibres fail, so the model is a
cap on the 0° ply strain. Every laminate fails at the card's `Xc / E11`
(1.098% for AS4/8552 and 0.964% for IM7/8552; within 0.6% in the NCAMP
layups and the [90/0/90]ns cross-ply). Its strength is therefore the
CLT modulus times one strain.

NCAMP's measured unnotched compression moduli split each error into a
stiffness part and a failure-strain part. Measured failure strain is
strength over the measured modulus; the brackets give it relative to the
material's 25/50/25:

| Material | Cross-ply (UNC0) | 25/50/25 | 50/40/10 | 10/80/10 | Card `Xc / E11` | NCAMP `F1cu / E1c` |
|---|---|---|---|---|---|---|
| AS4/8552 | 1.288% (1.02) | 1.265% (1) | 1.361% (1.08) | 1.452% (1.15) | 1.098% | 1.254% |
| IM7/8552 | 1.265% (1.14) | 1.108% (1) | 1.015% (0.92) | 1.356% (1.22) | 0.964% | 1.242% |

- **The stiffness part is not the problem.** With NCAMP's compression
  constants (`E1c` 111.5 and 138.2 GPa, where the cards use the tension
  `E11`), CLT reproduces the measured moduli within 2% on the
  multidirectional laminates and within 4% on the cross-plies. The cards'
  moduli are 9–19% stiff and their failure strains low, and the two
  roughly cancel.
- **The failure strain depends on layup and material together.**
  - IM7/8552's 50/40/10 fails at 0.92× its 25/50/25 strain, the lowest of
    any IM7/8552 laminate. AS4/8552's fails at 1.08×, with the same
    stacking, resin, lab and method. That is about a 17% gap, against
    standard errors of the means of 0.7–2.3%, and NCAMP lists no outliers
    for either.
  - The 10/80/10 laminates fail 15–22% above their 25/50/25 strain. That
    is the opposite of what kinking under the transverse tension their
    Poisson mismatch puts in the 0° plies predicts.
- **So no layup-only correction can fix it.** None of the following
  improves on the current model's 10.2% mean |log error| over the six
  laminates, with literature constants and no per-layup fitting:
  - ply-discount factor, first-fibre against last-ply failure, in-situ
    matrix strengths, or a Budiansky-Fleck shear term: unchanged, because
    the 0° plies carry no shear;
  - LaRC03 kinking: 14.1%;
  - LaRC03 with in-situ shear strength: 15.8%;
  - NCAMP's full cards: 10.8%;
  - one-constant laws in the ±45 fraction, the 0° fraction or the Poisson
    mismatch: 8.4% at best held out, against 8.6% unchanged, and each
    leaves IM7/8552 50/40/10 13–28% high. The Poisson-mismatch law also
    puts the cross-plies 16–20% low.

**What a pristine correction would do to CAI.** The knockdown error
against the measured pristine strength does not depend on the model's
pristine strength. Lovejoy & Scotti stays at 13.7% (QI +10.0%, hard
−17.4%), so correcting the pristine strength alone only moves the gated
strength MAE:
- with the measured pristine strength in place of the model's, NCAMP goes
  from 2.0% to 4.8% and Lovejoy & Scotti from 8.9% to 13.7%;
- with NCAMP-consistent IM7/8552 constants (`E1c` 138.2 GPa, `F1cu` 1716
  MPa), the IM7/8552 pristine strengths become 10% (QI) and 21% (hard)
  high, and the synthetic self-check fails its gate.

The fix belongs in the knockdown map. It would need IM7/8552's hard
laminate about a third higher relative to its quasi-isotropic laminate
(measured knockdown against NCAMP's pristine 0.290 hard, 0.237 QI; the
model gives 0.240 and 0.260). The leave-one-dataset-out cross-validation of the layup terms (in the
González dataset's section) rejects such a layup term, because the
cross-plies want the opposite move. `Xc` stays at the card's 1590 MPa.

**Data that would decide it:**
- Undamaged D7137 coupons of Lovejoy & Scotti's two layups, from the same
  panels.
- A second-source IM7/8552 50/40/10 unnotched compression strength with
  its modulus.
- The failure modes of NCAMP's 50/40/10 laminates.

Sources: NCAMP NCP-RP-2009-028 Rev B (IM7/8552) and NCP-RP-2010-008 Rev D
(AS4/8552) statistical analysis reports, and the NCP-RP-2013-015 IM7/8552
shared database, whose 11 units reproduce the cross-ply strength.

## Next datasets

From the literature survey of open CAI/TAI data, in priority order. Each
needs the inputs listed before it can be scored.

| Dataset | Material | Loading | Needs |
|---|---|---|---|
| Sánchez-Sáez et al. 2008 (UC3M open manuscript) | AS4/3501-6 | CAI | Thin, stability-limited 78 mm coupons |
| NASA TP-3102, drop-weight point | T800/3900-2 | CAI | Single point |
| Falcó et al. 2014, *Compos Struct* 116, 94–103 (Girona, tow-drop gaps in variable-stiffness panels) | AS4/8552? (only the abstract was seen) | CAI | The full text (the Girona repository blocks automated downloads); only its straight-fibre baseline laminates can be modelled |

González et al. 2011 is now `gonzalez_as4_8552_cai`, from the thesis
that tabulates its coupons. A Girona dataset with a hard (50/40/10-type)
laminate and a measured undamaged strength would be the most useful next
step: it is the combination that separates the cross-ply and hard
laminate corrections above.

The v0.2.0 roadmap this table replaces named four sources that cannot be
used as listed:
- Soutis & Curtis 1996 is paywalled and re-analyses earlier studies.
- Caprino 1984 is paywalled and covers tension only.
- Sánchez-Sáez et al. 2005 tested AS4/3501-6, not IM7/8552.
- No "NASA/TM-2007" CAI round robin was found on NTRS.

### Looked at and not used

- **Jen & Wang, Polymers 18 (2026) 3220** (open access). T700SC fabric in a
  solvent-based epoxy, hand lay-up, `[0/90/90/0]2S`, 4.5 mm; six matrices
  (neat, and 0.5 wt% of carbon nanotubes and graphene platelets in five
  ratios); one impact energy, 70 J; then CAI (n = 5) and compression
  fatigue at 80% and 85% of each laminate's CAI strength. It is not a
  dataset and nothing is fitted to it:
  - It gives no ply properties, no fracture toughness and no undamaged
    compression strength, and the material has no preset.
  - 70 J on 4.5 mm is `E / h^1.5` = 7.3, with 92 to 94% of the energy
    absorbed and back-face fibre breakage: visible damage, past every
    range tested here.
  - The specimen was clamped under a plate with a 60 mm circular opening,
    on a base that is not described. The force record is about 1 kN/mm,
    an order of magnitude softer than a 4.5 mm plate clamped on that
    opening.
  - The damage areas are from back-face thermography, and the outlines of
    its Fig. 6, scaled by their own bars, enclose 0.9 to 2.1 times the
    areas of its Table 3.
  - Table 3 prints the rows of the 9:1 and 1:9 laminates under each
    other's label (the text and Figs 7 and 11 give the 159.67 MPa row to
    9:1), the abstract quotes the 10:0 laminate's gains for 9:1, and the
    neat laminate's lives in Table 4 average 33,087 cycles, not the
    printed 36,421.

  Its direction holds: the nanotube-rich matrices gave 10 to 18% higher
  CAI strength, with 10 to 12% less damage area. With those areas as input
  the closed-form tiers give 1 to 3% (T700/2510 card as a stand-in): in
  this model a tougher matrix raises the strength through the damage area
  alone (see *Limitations* in `docs/physics_models.md`).

Each case record requires: `material` (a preset name), `layup_deg`,
`ply_thickness_mm`, `panel_Lx_mm`, `panel_Ly_mm`, `impactor_diameter_mm`
and `impactor_mass_kg` (no defaults: a dataset whose source omits them
must say in its `reference` what it assumes), `impact_energy_J`, and
`measured_strength_MPa`. Optional: `loading` (`compression`, the default,
or `tension`), `boundary` (`simply_supported`, the default, `clamped`,
`free`), `impactor_shape` (`hemispherical`, the default, `flat`,
`conical`), `measured_dent_mm` and `measured_dpa_mm2` (recorded, not
scored), `measured_pristine_MPa` (scores the case on predicted knockdown ×
this undamaged strength, for fixtures that cap the undamaged coupon),
`measured_unnotched_MPa` (the measured unnotched strength of the same
material and layup family from another source, for a dataset with no
undamaged coupons; reported against the knockdown, not scored),
`layup_label` (the group the knockdown errors are broken down by),
`impact_panel_Lx_mm`, `impact_panel_Ly_mm` and `impact_boundary` (the
window the plate was impacted on, when it is not the test panel), and
`note`. Give a new dataset a measured pristine strength (either field)
where the source has one, so its knockdown is checked as well as its
strength.

## Running

```bash
python validation/validate_bvid_public.py              # empirical tier, all datasets, print table
python validation/validate_bvid_public.py --gate       # exit non-zero if a gated MAE exceeds 1.25 * target
python validation/validate_bvid_public.py --dataset synthetic_selfcheck
python validation/validate_bvid_public.py --tier semi_analytical --measured   # every dataset with "kind": "measured"
python validation/validate_bvid_public.py --tier fe3d --dataset synthetic_selfcheck --max-cases 3
```

`--tier` is `empirical` (default), `semi_analytical` or `fe3d`. The gate
multiplier is 1.25 for the closed-form tiers and 2.0 for fe3d.
`--dataset` takes one or more file stems; a name that matches no file is
an error (exit 1). `--max-cases N` runs only the first N cases of each
dataset.

### Predicted-against-measured plots

```bash
python validation/plot_validation.py          # closed-form panels, about 30 s
python validation/plot_validation.py --fe3d   # also fe3d residual strength, about 30 min
```

The script plots each model output against its measured value, one point
per coupon, with the 1:1 line and a ±15% band:
- residual strength (closed-form tiers, and fe3d with `--fe3d`);
- knockdown against the measured pristine strength;
- projected damage area against the C-scan area;
- dent depth;
- unnotched strength against NCAMP's twelve values.

The figures and a CSV of every point go to `docs/validation_plots/`, and
`--cache DIR` reuses per-dataset results from an earlier run. A zero value
cannot be drawn on the logarithmic damage-area and dent panels, so those
coupons are left off them. That is 17 of Hasebe et al.'s 343 coupons for
the area (14 with no measured C-scan area, 3 with none predicted) and 38
for the dent (35 with no measured dent, 3 with none predicted).

![Predicted against measured](../docs/validation_plots/validation_overview.png)

### Animation for talks

```bash
python validation/animate_validation.py               # validation.mp4, 1920 x 1080, 14 s
python validation/animate_validation.py --preview     # three stills
```

The clip draws the residual-strength panel above one dataset at a time.
A table beside it fills in with each dataset's number of cases and MAE, and
the fe3d points come last. It reads the CSV that `plot_validation.py`
writes, so its numbers are those above. Every frame carries the
citation of BVID-FE. A preview is on the
[Animations](../docs/animations.md#validation-build-up-repository-tool) page.

## Adding a new dataset

1. Create `datasets/<name>.json` with top-level `name`, `kind`
   (`"measured"` for test data from a cited source, `"synthetic"` for data
   generated by the model; required, the validator refuses a file without
   it), `reference` (the citation, tables used, and every assumed value),
   `target_mae_pct` (defaults to 100 if omitted) and `cases` (fields above;
   they map onto the `DatasetCase` dataclass in `validate_bvid_public.py`).
   The material must be a preset in `MATERIAL_LIBRARY`; add one first if
   needed (cited constants only).
2. The validator auto-discovers any `*.json` file in `datasets/`, so the
   CI empirical gate picks it up, and a `"kind": "measured"` file is also
   picked up by `--measured` (the CI semi-analytical gate). Run both
   closed-form tiers on it and record the MAE in the table above.
3. If the model is known to miss it, set `"gate": false` and a
   `gate_note` saying why, rather than loosening `target_mae_pct`.
4. Do not tune calibration constants (`soutis_k_s`, ...) on the new
   dataset alone. If it motivates a recalibration, fit on part of the data
   and report the error on data held out from the fit (the cross-dataset
   check above), and rerun every other dataset.
5. There is no list to edit: `tests/test_validation_smoke.py` reads the
   same files and runs the closed-form gates on every gated measured
   dataset.
6. Commit the dataset, any recalibration, and the updated numbers in a
   single PR.
