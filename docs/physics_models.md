# Physics Models

BVID-FE exposes three residual-strength modeling tiers that share a common
data contract (`DamageState` → tier engine → `AnalysisResults`) but differ in
fidelity, runtime, and the failure mechanisms they capture. This page
summarises what each tier solves, and the impact-to-damage mapping that
feeds them; see the [Python API reference](python_api.md) for usage.

Units throughout: lengths in mm, stresses and moduli in MPa, toughness in
N/mm, impact energy in J (multiplied by 10³ to get N·mm where it meets a
toughness).

<!-- Tier summaries: moved from README.md (issue #175). The sections below give the full derivations. -->

## Tier summaries

The three tiers in brief; [Empirical tier](#empirical-tier),
[Semi-analytical tier](#semi-analytical-tier) and [3D FE tier](#3d-fe-tier)
below give the details.

### Empirical tier in brief

For CAI, the Soutis knockdown (after Soutis & Curtis 1996) scales the pristine strength by `1 / (1 + k_s·(DPA/A_ref)^m)`, where DPA is the projected damage area and `A_ref` = 15,000 mm² is the area of the 150 × 100 mm ASTM D7137 coupon (`SOUTIS_REFERENCE_AREA_MM2`). The reference area is fixed because impact damage is a local notch: it used to be the analysed panel's area, which sent the knockdown to 1 as the panel grew. The material constants `soutis_k_s` and `soutis_m` default to 4.8 and 0.5; `k_s` = 4.8 is fitted to the two gated measured CAI datasets, and AS4/8552 has its own 5.5, fitted at measured damage areas (issue #233; see [`validation/README.md`](https://github.com/elhajjar1/BVID-FE/blob/main/validation/README.md)). For TAI, the fibre damage is treated as an equivalent circular hole. Delaminations cut no fibres, so below a threshold of the impact severity `E / h^1.5` the hole is `tai_notch_fraction` (0.05) times the width of the delamination footprint across the load; above it the hole grows with `E / h^1.5`, up to that width (`tai_hole_slope_mm`, `tai_energy_threshold`). A damage state given without an impact energy takes its hole from its dent depth. The Whitney-Nuismer point-stress criterion gives its notched strength, with the orthotropic stress concentration `Kt_inf` from Lekhnitskii, a material characteristic distance `wn_d0_mm` (1 mm) and Tan's (1988) orthotropic finite-width correction for the panel width. The growth is fitted to one measured dataset (Portanova 1995, AS4/3501-6: 4.0% in-sample, 4.6% on a thickness left out) and the smallest hole to one condition (Körbelin et al. 2020); the threshold of the presets without tension data is the AS4/3501-6 value, an assumption on the cautious side. On 150 × 100 mm IM7/8552 panels the TAI knockdown is 0.90 / 0.46 / 0.38 at 10 / 20 / 30 J on a 32-ply QI laminate (CAI 0.59 / 0.41 / 0.34) and 0.39 at 10 J on a 16-ply one (CAI 0.49). Both models are closed-form.

### Semi-analytical tier in brief

At each delaminated interface the thinner sublaminate over the largest delamination is treated as a plate clamped along the delamination's elliptical front, and a Rayleigh-Ritz solution gives its buckling load (with the bending-twisting terms D16 and D26 and the bending-extension coupling B). Buckling alone does not fail the laminate (the one at the governing interface typically buckles at 20-430 MPa on IM7/8552 150×100 mm panels at 10-30 J); the CAI strength is the far-field stress at which the buckled sublaminate grows its delamination. Past buckling the sublaminate is a 2D blister, a thin film clamped along the elliptical front on a rigid substrate (Chai, Babcock & Knauss 1981; Chai & Babcock 1985), post-buckled by a nonlinear Rayleigh-Ritz solution; the energy it releases as one semi-axis of the ellipse grows is set equal to a Benzeggagh-Kenane mixed-mode toughness (`G_Ic`/`G_IIc` at a 52.1° phase angle, η = 2; 0.48 N/mm for IM7/8552). The weakest interface governs, and the result is capped by the Soutis empirical strength. Whitney-Nuismer is retained for TAI. The governing interface is `AnalysisResults.critical_sublaminate` and its buckling load (N/mm) is in `AnalysisResults.buckling_eigenvalues`.

### 3D FE tier in brief

#### Mesh and delaminated interfaces

A structured hexahedral mesh is built for the damaged laminate. Delaminated interfaces are approximated by a **component-wise stiffness-reduction model** (true cohesive surfaces deferred to a future release): elements at a delaminated interface carry an out-of-plane factor (`DAMAGE_OOP_FACTOR ≈ 0.05`) that scales the through-thickness and transverse-shear stiffness.

#### Damage zone

The damage zone as a whole (every ply under the projected delamination footprint, where matrix cracks and fibre damage accompany the delaminations) is a soft inclusion (Soutis & Curtis 1996) with in-plane moduli × a factor that falls with the severity of the impact, `0.19 (S / 2.5)^−0.4` with `S = E / h^1.5` in J/mm^1.5 held within 0.75 to 4.8 (`fe_mesh.zone_inplane_factor`; the constants are `fe3d_zone_inplane_factor` and `fe3d_zone_severity_exponent`, the same for every preset). It is fitted to 33 measured CAI coupons of three materials from five sources, at their C-scan areas (issue #235; see [Limitations](#limitations)). A damage state without an impact energy takes 0.19. The delaminations, and so the zone, are kept inside the impacted panel (`impact_panel`, else `panel`; for an ASTM D7136 coupon the 125 × 75 mm support window): each template ellipse is shrunk, aspect ratio kept, until it fits, and the union is re-solved for the same area. Elements straddling the zone's edge take the factor weighted by their area fraction inside it.

#### TAI fibre-damage hole and fibre-break core

In tension the broken fibres under the impactor are the closed-form tiers' equivalent hole (`tai_hole`: 1–4 mm across below the fibre-damage threshold, too small for the mesh, and tens of mm once the impact has grown it). It is not meshed at either size: its Whitney-Nuismer knockdown is applied as a stress concentration to the elements under it. The optional fiber-break core under the impact site (`fiber_break_eta`, off in every preset, or `DamageState.fiber_break_radius_mm`) reduces in-plane stiffness the same way, on top of the damage zone (the factors multiply); in tension its broken fibres are part of the hole, whose radius is at least the core's, and a core smaller than an element (none at 5 mm below a 3.5 mm radius) is reported in `AnalysisResults.warnings`.

#### Failure

First-ply failure is evaluated on stress rotated into each ply's material frame, using LaRC05 (CAI) and Tsai-Wu (TAI), with the failure index averaged over a 2.5 mm disk within each element layer, each element weighted by the fraction of its area inside the disk (`FPF_AVERAGING_RADIUS_MM`; average-stress criterion, Whitney & Nuismer 1974), so the result converges as the mesh is refined. A damage zone only a few elements across is under-resolved at the default 5 mm mesh (see [Limitations](#limitations)). Damage-zone elements fail at the strain intact material would (strain equivalence; Lemaitre 1992): the criterion sees their effective stress, the in-plane stress the pristine ply would carry at the same strain, so their strength drops with their stiffness. The failure stress is the reaction force on the loaded edge at failure over the gross section, so a softened panel is not credited with load it cannot carry. For CAI, the lower of first-ply failure and the semi-analytical delamination growth stress governs.

#### What buckling does and does not do

Buckling onset (whole panel or sublaminate, from the Rayleigh-Ritz closed forms of the semi-analytical tier, issue #129 — the 3D K_g eigensolve previously used here was retired because 3D Hex on thin laminates locks too aggressively at affordable mesh sizes) is reported in `AnalysisResults.buckling_eigenvalues` but does not set the strength. Whole-panel buckling is left out of the knockdown because CAI fixtures carry anti-buckling guides; its stress is recorded in `AnalysisResults.notes`.

FE sublaminate buckling (issue #132) is not built: it would feed only the delamination-growth channel, which governs no measured coupon since the 2D blister. Its building block is in place, a solid-shell element, `bvidfe.elements.hex8s.Hex8SolidShellElement`, on the same one-element-per-ply mesh, used by no tier. It is a Hex8 with incompatible (bubble) modes, which carry the bending, and Dvorkin-Bathe assumed transverse shear, which removes the shear locking the bubbles alone show when the plies' transverse shear is stiff. Its geometric stiffness takes the stress at each Gauss point, so the prestress can come from a static solve. The #129 eigensolve's failure came from plain Hex8 and its boundary conditions, not from 3D solids as such. On the canonical 200 × 150 mm 8-ply SSSS panel with proper simply supported eigen-BCs the element converges to the exact cross-ply Navier value (11.853 / 11.642 / 11.577 MPa at 20 / 10 / 5 mm against 11.583). For quasi-isotropic it reaches 12.168 / 12.079 MPa at 10 / 5 mm against 12.204 from a converged Rayleigh-Ritz with D16/D26. The 1% gap is the plies' transverse-shear flexibility: with G13 and G23 raised 50×, it gives 12.257 / 12.211 MPa, while Hex8i alone gives 16.94 MPa at 10 mm. The Navier value without D16/D26 is 12.58 MPa; D16/D26 lower it by 3%. These cases are pinned in `tests/elements/test_hex8s.py`, the 5 mm ones in the `slow` suite.

<!-- End of tier summaries moved from README.md. -->

## Impact-to-damage mapping

When an `AnalysisConfig` carries an `ImpactEvent` rather than a measured
`DamageState`, `impact_to_damage()` (`src/bvidfe/impact/`) builds the damage
state in five steps. It uses `AnalysisConfig.impact_panel` when the plate
was impacted on a different panel or window than the one tested (for
example the 125 × 75 mm ASTM D7136 support window and a 150 × 100 mm CAI
coupon, or a 60 × 60 mm clamped window and an 80 × 50 mm coupon); the
damage is then moved to the centre of the test panel. The impacted panel
also bounds the delamination footprint (step 5).

1. **Onset energy.** The threshold load in N is the quasi-static,
   large-mass load at which one delamination grows unstably in a centrally
   loaded plate (Davies & Robinson 1992; Davies & Zhang 1995; Suemasu &
   Majima 1996), with Olsson's effective stiffness for orthotropic plates
   (Olsson 1992, 2001):

    ```text
    P_c = π √(32 D* G_IIc / 3)
    D*  = √(D11 D22 (A + 1) / 2),   A = (D12 + 2 D66) / √(D11 D22)
    ```

   (`impact/olsson.py:threshold_load`), with `G_IIc` in N/mm and the CLT
   bending stiffnesses in N·mm. It is the `n` = 1 case of
   `π √(32 D* G_IIc / (n + 2))` for `n` delaminations (González et al.
   2011, Eq. 8; Salvetti et al. 2016, Eq. 4), and for an isotropic plate
   it is Davies' `P_c² = 8 π² E h³ G_IIc / (9 (1 − ν²))`. `D*` is the
   harmonic mean over directions of the directional bending stiffness,
   which sets the static point-load deflection (exact for `D11 = D22`):
   `A` = 1.0–1.2 and `D* ≈ √(D11 D22)` on quasi-isotropic laminates, and
   `D*` = 0.77 √(D11 D22) on a [0/90]2s cross-ply (`A` = 0.17). No
   dynamic factor is applied: the 1.213× of Olsson, Donadon & Falzon
   (2006) is for small-mass, inertia-governed impacts, and ASTM D7136 drop
   weights are large-mass. Up to 0.2.0 the code used
   `π √(8 G_IIc √(D11 D22) / 9)`, Davies' form with `D` written for
   `E h³ / (1 − ν²)` (which is `12 D`), so `P_c` was √12 = 3.5× and the
   onset energy 8–12× too low.

   Against measured threshold loads (the first large load drop of
   instrumented drop-weight tests), predicted / measured:

   | Laminate | Measured | 0.2.0 | Now |
   |---|---|---|---|
   | González et al. 2011, AS4/8552 [(45/0/−45/90)4]s, 5.8 mm, `G_IIc` 0.79 | 9.94 kN | 2.45 kN (0.25×) | 8.58 kN (0.86×) |
   | Salvetti et al. 2016, IM7/MTM45-1 QI, 32 plies, 4.13 mm, `G_IIc` 0.8 assumed | about 5.7 kN | 1.64 kN (0.29×) | 5.67 kN (0.99×) |
   | NIAR (CAM-RP-2013-020), IM7/8552 QI, 4.45 mm (24 plies assumed) | about 6.7 kN | 1.83 kN (0.27×) | 6.45 kN (0.96×) |
   | Falcó et al. 2022, AS4/8552, five laminates, 2.9–6.3 mm | 4.0–13.5 kN | – | 3.1–9.4 kN (0.70–0.76×) |

   The González row uses the AS4/8552 preset; the other two the paper's
   ply properties (Salvetti) or the IM7/8552 preset (NIAR). Clustered plies
   lower the measured load (González's 2- and 4-ply clusters: 7.6 and
   5.5 kN, predicted 1.11× and 1.51×), which the single-delamination
   formula does not see. `P_c` does not depend on the panel or the
   impactor. (Falcó et al.'s loads are read from their Fig. 6(b), the
   median of 6 to 9 energies per laminate.)

   On AS4/3501-6 the threshold is high against static indentation, where
   the first delamination is read off a slow load-displacement curve: 1.4
   times the 7.1–7.5 kN that brackets it on Poe et al.'s 7.0 mm plate
   (10.0 kN), and 1.1 to 1.5 times the first load drop of Kwon & Sankar's
   three 32-ply laminates. That is with the toughness NASA measured for
   this material (`G_IIc` = 0.555 N/mm; issue #231). With the generic 1.0
   the card had it was 1.8 times and 1.5 to 2.1 times, and an impact that
   left 806 mm² of damage on Poe's plate was below the predicted onset
   (`validation/README.md`, *AS4/3501-6: measured toughness*).

   Taken together the measured loads are 0.66 to 1.43 times the predicted
   ones, and the onset energy goes nearly with the square of the load, so
   it is good to **about a factor of 2** (`ONSET_ENERGY_SCATTER`). An
   impact within that factor of the predicted onset adds a note to the
   result: below it, that the panel may be delaminated all the same, with
   the damage area the model gives just past the onset; above it, that the
   panel may be undamaged and the result conservative. The NCR flags a
   panel reported undamaged in that range and does not propose Use-As-Is
   without substantiation (issue #232). The onset energy is
   `AnalysisResults.onset_energy_J`.

   The onset energy is the energy the plate and the contact store when
   the load reaches `P_c` (`impact/olsson.py:onset_energy`):

    ```text
    P = k_b w + k_m w³        plate: deflection w under the impactor
    P = K_c δⁿ                contact: indentation δ
    E_onset = k_b w_c² / 2 + k_m w_c⁴ / 4 + P_c δ_c / (n + 1)
    ```

   where `w_c` is the real root of `k_b w + k_m w³ = P_c` and `δ_c` the
   indentation at `P_c`. Both energies are the exact integrals `∫ P dw`
   and `∫ P dδ`.
    - `k_b` is the point-load bending stiffness of the simply supported
      panel at the impact site (Navier series, 11 × 11 modes, using D11,
      D12, D22 and D66 only: D16, D26 and the coupling matrix B are
      ignored), times 1.0 (`simply_supported`), 2.5 (`clamped`) or 0.4
      (`free`, with a `UserWarning`). The 2.5 and 0.4 are uncalibrated
      round numbers, not solutions for those edges.
    - `k_m` is the membrane (large-deflection) stiffness: the single-term
      solution of the von Kármán plate equations for the panel deflected
      in an assumed mode, with the stress function solved exactly for
      that mode and the equilibrium equation satisfied in the Galerkin
      sense (Levy 1942 for the isotropic simply supported plate; Chia 1980
      for orthotropic laminates). Shivakumar, Elber & Illg (1985) and
      Olsson use the same `k_b w + k_m w³` law for impacted plates. With
      `a = A⁻¹` the membrane compliance, `α = π/Lx` and `β = π/Ly`:
      - `simply_supported`: mode `sin(αx) sin(βy)`, edges free to move
        in-plane but kept straight (an ASTM D7136 coupon lies on its
        support window under four toggle clamps):
        `k_m = (Lx Ly / 64) (α⁴ / a11 + β⁴ / a22)`. For an isotropic
        square plate of side `L` this is `π⁴ E h / (32 L²)`.
      - `clamped`: mode `sin²(αx) sin²(βy)`, edges held in-plane (gripped
        between plates): a sum over the seven Fourier terms of the
        mode's stress function plus the edge forces that cancel the edge
        shortening, `(9 Lx Ly / 512) (A11 α⁴ + 2 A12 α² β² + A22 β⁴)`
        (the formula is in `olsson.py`).
      - `free`: `k_m` = 0.

      An independent Ritz minimisation of the membrane energy over the
      in-plane displacements gives the same coefficients
      (`tests/impact/test_olsson_membrane.py`). Approximations: one
      assumed mode (a point load deflects the plate more locally, and the
      shape changes as membrane action grows); the membrane part uses the
      mode while the bending part keeps the Navier `k_b`; A16, A26 and B
      are ignored; the central-load value is used at every impact point
      (one mode cannot represent a deflection concentrated near an edge);
      and `P_c` is the small-deflection threshold load.
    - The contact law is Hertz sphere-on-flat,
      `P = (4/3) E* √R δ^1.5`, for `hemispherical` (`R` = diameter / 2),
      a flat punch, `P = 2 E* R δ`, for `flat`, and Love's cone,
      `P = (2 E* tan α / π) δ²` with `α` = 30° from the axis, for
      `conical` (Johnson 1985). `E*` combines a steel impactor (200 GPa,
      ν = 0.3) with the ply's `E22` (ν = 0.3). The contact energy
      `P_c δ_c / (n + 1)` is `2 P_c δ_c / 5` for Hertz, `P_c δ_c / 2` for
      the punch and `P_c δ_c / 3` for the cone.

    Below `E_onset` the damage state is empty. Until the membrane term was
    added the plate was linear, `E_onset = P_c² / (2 k_cb)` with
    `k_cb = 1 / (1/k_b + 1/k_c)` and a contact stiffness linearised at
    `P_c` (the Hertz secant, which stores `P_c δ / 2` instead of
    `2 P_c δ / 5`, and the cone's tangent, `P_c δ / 4` instead of
    `P_c δ / 3`). A thin or large plate deflects many times its thickness
    before `P_c` on the linear law, where membrane stretching carries most
    of the load, so the linear onset grew with the panel area. IM7/8552,
    16 mm hemisphere, simply supported unless noted (`w_c / h` is the
    deflection at `P_c` over the thickness, linear law in brackets):

    | Laminate, panel | `w_c / h` | `E_onset` linear | Now |
    |---|---|---|---|
    | 8-ply QI [0/45/−45/90]s, 150 × 100 mm | 2.6 (13.9) | 7.2 J | 0.84 J |
    | 8-ply [0/90]2s, 150 × 100 mm | 2.4 (15.8) | 8.5 J | 0.79 J |
    | 16-ply QI [0/45/−45/90]4, 150 × 100 mm | 1.2 (2.0) | 6.6 J | 3.3 J |
    | 24-ply QI [0/45/−45/90]3s, 150 × 100 mm | 0.64 (0.77) | 7.4 J | 5.7 J |
    | 16-ply QI, 150 × 100 mm, clamped | 0.66 (0.80) | 2.8 J | 2.1 J |
    | 8-ply QI, 300 × 200 mm | 4.4 (56) | 29 J | 1.2 J |
    | 16-ply QI, 500 × 500 mm | 4.4 (38) | 122 J | 8.1 J |
    | NCAMP AS4/8552 coupons, 125 × 75 mm window (median) | | 4.65 J | 4.27 J |
    | Lovejoy & Scotti IM7/8552 coupons, same window (median) | | 7.2 J | 6.5 J |
    | Hasebe et al. T800S/3900-2B, 60 × 60 mm clamped window (median) | | 2.5 J | 2.3 J |

    The onset now grows with thickness (`P_c² ∝ h³` while the membrane
    stiffness grows only as `h`) and only slowly with the panel size. The
    validation coupons are thick for their windows (`w_c / h` = 0.28 on
    NCAMP's, 0.10–0.12 on Lovejoy & Scotti's, a median 0.16 on Hasebe
    et al.'s), so their onset falls by 5–10%, mostly from the exact Hertz
    energy: of the median drop, the membrane term is 0.21 of 0.38 J
    (NCAMP), 0.03 of 0.67 J (Lovejoy & Scotti) and 0.02 of 0.23 J (Hasebe
    et al.). Up to 0.2.0, with `P_c` 3.5× too low, the onset was
    0.6–0.9 J on 150 × 100 mm panels.

    The cone's contact is the softest, and with the exact contact energy
    its onset is now further above the hemisphere's: 7.0 J against 5.7 J
    before on the 24-ply Hasebe et al. cross-ply specimens, where the
    elastic cone indents 1.7 mm at `P_c` and the contact stores 5.2 J.
    Three of those specimens struck by the 60° cone at 1.1 J/mm (5.0 J)
    show 62–72 mm² of damage where the model predicts none, as it did
    before (the membrane term is negligible there, `w_c / h` = 0.09). The
    data have no specimen near the predicted onset to check it against:
    Hasebe et al.'s lowest level is 1.1 J/mm (24-ply only), and their 14
    undamaged specimens (11 struck by the flat-ended impactor, 3 by the
    25.4 mm hemisphere) were struck at 2.2–5.9× the predicted onset (the
    model predicts damage for all of them, as it did with the linear
    plate).

2. **Damage area.** The target projected damage area is

    ```text
    DPA = α (E − (1 − s) E_onset) · 10³ / G_IIc × (5.5 / m)^0.1 × f_shape × (16 / D)^0.2 × f_layer
    ```

    in mm², for `E` above `E_onset`, and 0 below it. It is an energy
    balance: a fraction `α = olsson_alpha` of the impact energy goes into
    mode-II delamination, and `s = olsson_onset_share` is the share of the
    onset energy that counts. With `s` = 1, the default, the area is
    `α E / G_IIc` and steps from 0 to `α E_onset / G_IIc` at the onset
    (435 mm² on a 3.0 mm quasi-isotropic IM7/8552 panel): the first
    delamination grows unstably at the threshold load (issue #232).
    Measured areas show the step: the smallest are 814 and 1,187 mm² on
    Sun & Hallett's two IM7/8552 laminates, with no damage one energy level
    below. Fitted to 79 areas of seven sources on IM7/8552, AS4/8552 and
    AS4/3501-6, `s` is 1.8, but any value from 1 to 3 fits as well within
    3%, and 1 is used because it adds no constant. T800S/3900-2B, whose
    interlayers are toughened, has `s` = 0: Hasebe et al.'s areas grow from
    zero (`validation/README.md`, *Damage area at the onset*). Until issue
    #232 every material had `s` = 0.

    The default `α` = 0.0765 is fitted to the median of Lovejoy & Scotti's
    eight IM7/8552 C-scan areas (0.0855 with `s` = 0). T800S/3900-2B has 0.0605, fitted
    to Hasebe et al.'s quasi-isotropic laminates struck by the 12.7 mm
    hemisphere; over the 329 of their 343 specimens with a measured area
    the median predicted / measured area is 1.03× (per-layup medians
    0.77–1.26×, the highest on the thinnest cross-ply, c8). AS4/3501-6
    has 0.0393, fitted with NASA's measured toughness (`G_IIc` = 0.555
    N/mm; issue #231) to 22 measured areas from three sources (median 1.00;
    0.90, 1.14 and 0.67 per source). AS4/8552 has 0.054, fitted to 25 areas
    from two sources (median 1.00; 1.05 and 0.99 per source; 1.4 at the
    default it used until issue #233), without clustered plies. The default and the T800S/3900-2B
    value were refitted when the threshold load of step 1 was corrected (they were
    0.078 and 0.047 with an onset energy about 10× too low; most test
    energies are 5–20× the onset, so `α` absorbed most of the error), and
    again when the membrane term and the exact contact energy were added
    to the onset (0.0865 and 0.0648 with the linear plate). The fit and the check share data: only the 291 specimens
    outside the 38 used for `α` are out of sample, and the same specimens
    set the impactor factors below.

    `f_layer = max(1, t_layer / 0.25 mm)` is for thick layers of same-angle
    plies, clustered or of heavy tape (issue #233), with `t_layer` the
    laminate's mean layer thickness (a layer across the mid-plane counting as
    two), held at the thickest tested, 0.73 mm. Such layers delaminate over a
    larger area: 1.6, 2.3 and 2.7 times on layers of 0.36, 0.55 and 0.73 mm
    against 0.18 mm at the same energy, all in one laboratory (Girona). Between
    0.25 and 0.27 mm three sources disagree (0.55 to 3.3 times), and the factor
    is 1 to 1.1. The limit is `olsson_layer_thickness_mm`, and 0 turns the
    factor off (`validation/README.md`, *Layers of same-angle plies*). The
    strength after impact hardly falls with the extra area, so the Soutis bound
    does not count it, see [Empirical tier](#empirical-tier).

    The area used to be divided by the laminate thickness `h` as well. That
    gave mm rather than mm² and left the area flat in thickness at constant
    energy per thickness, where measured areas grow with thickness:
    Hasebe et al.'s 8- to 24-ply laminates at fixed J/mm, and Lovejoy &
    Scotti's 7.6 mm coupons, which had 1.21× the C-scan area of their
    6.1 mm coupons at the same 8.9 J/mm. Thickness now enters only through
    `E_onset`.

    The support enters only through `E_onset` too, and with `s` = 1 not at
    all past it. Measured areas are smaller on supports more flexible than
    the ASTM D7136 window the law is fitted on: less than half on a window
    twice the size (Sun & Hallett's ply-blocked IM7/8552 at 12 J, where the
    law gives 2.2 and 2.0 times the measured area). From a
    `mapping.support_onset_ratio` of 1.5 (the onset energy on the support
    over that on the window; 1.2 to 1.5 for a 150 × 100 mm coupon on its own
    edges, 2.3 for that window) a run notes "Flexible support": the area is
    probably too large, which errs on the safe side for the strength. Near
    perforation, where the predicted dent is cut to half the thickness, the
    law is less certain (0.7 to 2.0 times the measured area at 19 impacts)
    and the dent's note says so. Two corrections for the support and one
    for perforation were tried and not adopted (issue #233;
    `validation/README.md`, *Flexible supports and perforation*).

    `m` is the impactor mass (kg), `D` its diameter (mm; the diameter
    factor is 1 for a cone, whose contact is set by its angle) and
    `f_shape` = 1.0 (hemispherical), 0.2 (flat) or 1.9 (conical). `f_shape`
    and the exponent 0.2 are fitted to Hasebe et al. (2025), the only open
    data that vary the impactor on one material: over same-layup,
    same-energy groups a 15.9 mm flat-ended impactor left 0.20× and a 60°
    cone 1.20× the C-scan area of a 12.7 mm hemisphere, and 25.4 and
    31.8 mm hemispheres 0.88× and 0.87×. The tip also sets the onset
    energy through the contact energy (the cone's is the highest), so the
    factors are fitted to make the model's predicted / measured area for
    each tip match the 12.7 mm hemisphere's in the same groups: 0.22 → 0.2
    (flat), 1.86 → 1.9 (cone; 1.54 → 1.5 with the linearised contact,
    whose cone stored a quarter of `P_c δ` rather than a third); the
    diameter ratios moved by under 5% with the corrected onset (1.03 and
    1.26 for the 25.4 and 31.8 mm hemispheres now), so the exponent stays
    0.2. The per-impactor median predicted / measured area is then
    0.94–1.07×. At the ASTM D7136 reference
    (5.5 kg, 16 mm, hemispherical) the three correction factors are 1. DPA
    is capped at 80% of the panel area (`DPACapClipWarning`): the area is
    then set by the size of the impacted panel, and it and the strength no
    longer change with the energy or the toughness. On a
    150 × 100 mm IM7/8552 panel the area is about 97 mm² per joule of
    impact energy whatever the laminate, once past its onset: 484 mm² at
    5 J, 968 mm² at 10 J and 2,905 mm² at 30 J. The footprint confinement of step 5 then caps it below
    the 12,000 mm² limit, at a value set by the layup: about 11,500 mm²
    from about 119 J on symmetric quasi-isotropic laminates, 10,410 mm²
    from about 108 J on [0/45/−45/90]4 and 6,490 mm² from about 67 J on
    [0/90]2s. The
    mass factor uses the impacted panel's mass (`rho · Lx · Ly · h`), and
    a `SmallMassQuasiStaticWarning` is raised when the impactor is lighter
    than it.

3. **Dent depth**, in two regimes (`dent_model.dent_estimate`):

   ```
   d = β (E − E_onset)^γ · S_shape  +  c · max(0, E / h^1.5 − x_k)²
   ```

   in mm, with energies in J and the thickness `h` in mm; zero at or below
   onset and capped at `h / 2`. The first term is the dent of matrix
   damage, the second the dent of fibre failure under the impactor, which
   sets in past a knee `x_k` of the impact severity `E / h^1.5` (below).

   *Below the knee.* `β = dent_beta`
   (0.044 mm/J^0.57), `γ = dent_gamma` (0.57) and `S_shape` 1 for a
   hemispherical impactor, 8.5 for the 60° cone and 0.03 for a flat-ended
   one. A power law of the impact energy is the usual empirical
   indentation law; Caprino & Lopresto (Compos. Sci. Technol. 60, 2000)
   found theirs scarcely affected by fibre type, orientation or matrix,
   and the measured dents here agree: one `(β, γ)` serves the untoughened
   IM7/8552 and the interlayer-toughened T800S/3900-2B, and neither
   thickness nor `G_Ic` is in the law. On a 16-ply (2.4 mm) IM7/8552
   panel at 10 J (3.3 J onset) the dent is 0.13 mm; on Lovejoy & Scotti's
   6.1 and 7.6 mm coupons at 54 and 68 J, 0.40 and 0.46 mm (measured
   0.36–0.41 and 0.43–0.48 mm).
   The constants are a log least-squares fit to the positive measured
   dents of the hemispherical cases (8 Lovejoy & Scotti coupons, 210
   Hasebe et al. specimens, each dataset weighted equally), with `E_onset`
   computed by the code (`validation/README.md`, *Dent depth*); they were
   fitted with the linear-plate onset energy and kept with the
   membrane-stiffened one, which moves the fit to 0.039 mm/J^0.60 but the
   medians below by under 3%. Median
   predicted / measured is 1.01 on Lovejoy & Scotti (0.96–1.10) and 0.94
   on the 308 Hasebe et al. specimens with a positive dent (10–90%:
   0.52–1.44; hemispherical 0.99, cone 0.91). Fitted on Hasebe et al.
   alone, the law predicts Lovejoy & Scotti at 1.38×; fitted on Lovejoy &
   Scotti (with Hasebe's exponent), Hasebe at 0.71×. The scatter within
   Hasebe et al. is a factor of about 1.7 (log-sd 0.54), and the law does
   not carry the impactor diameter: the 12.7, 25.4 and 31.8 mm
   hemispheres are predicted at 0.78, 1.12 and 1.44× their dents. The
   cap binds on seven of the measured cases (the cone on the 1.5 mm 8-ply
   laminates at 5.2 J, up to 1.04× the cap uncapped); 18 of those cone
   dents exceed `h / 2` (up to 1.2 h), so on thin laminates struck by a
   sharp impactor the cap under-predicts. The dent is the
   as-measured depth: dents relax with time, moisture and temperature
   (by up to 3× in some studies), and certification criteria for "barely
   visible" (about 0.3–0.5 mm, often after relaxation) refer to the
   relaxed dent. Before this fit the law was
   `d = h · 0.05 · ((E − E_onset) · 10³ / (G_Ic h²))^0.5` (dimensionally
   consistent, but never calibrated): about 3 mm × √(E − E_onset) for
   8552, on its `h / 2` cap for 345 of the 351 measured cases and
   7.5–8.8× the measured dents (uncapped, a median 33× on Hasebe et al.
   and 51× on Lovejoy & Scotti).

   *Past the knee* (issue #237). The first term is fitted to dents at
   severities up to 3.6 J/mm^1.5, none of them past a knee. Once the peak
   load stops rising (fibres fail under the impactor and it starts to
   penetrate) the dent deepens several-fold within a few joules, and the
   first term, which knows nothing of that, falls 2.4 to 18 times short of
   the measured dents of 1 mm or more. Falcó et al. (Compos. Struct. 287,
   2022, 115278) measured it on five AS4/8552 laminates of 2.9 to 6.3 mm:
   the dent turns up at one severity for all five, about 0.2 mm deep, and
   reaches 1 mm at 21 to 60 J. `E / h^n` collapses the five for `n` from
   1.25 to 2 (1.6 fitted); 1.5 is used, the exponent of the TAI hole
   rule. The second term is fitted to their 40 dents
   (`validation/dents/falco_as4_8552_dents.json`): `x_k =
   dent_knee_severity` = 2.0 J/mm^1.5 and `c = dent_fibre_coeff_mm` =
   0.27 mm (log least squares: 1.99 and 0.276; a free exponent on the
   excess gives 1.9 with the same error). It takes the typical error on
   those dents from 2.7× to 1.5×, the median predicted / measured from 0.42
   to 1.05, and the dents of 0.30 mm or more that are predicted below
   0.30 mm from 15 of 23 to none; with each laminate left out of the fit
   in turn, 1.3–1.7× on the one left out.

   The knee belongs to the material, and it is measured for two:

   | Preset | `dent_knee_severity` | `dent_fibre_coeff_mm` | Basis |
   |---|---|---|---|
   | AS4/8552 | 2.0 | 0.27 | fitted to Falcó et al. |
   | AS4/3501-6 | 1.0 | 0.27 | the knee fitted to the nominal dents of Portanova's panels (0.13, 1.0 and 2.5 mm), with the AS4/8552 coefficient: 1.3× typically, 3.5× without |
   | IM7/8552 | 3.65 | 0 | Lovejoy & Scotti's dents reach 3.63 on the first term alone (1.01×): no knee up to there |
   | T800S/3900-2B | 3.6 | 0 | Hasebe et al.'s reach 3.58 likewise (0.99×) |
   | T700/2510, T800/epoxy, the default | 1.0 | 0 | no dent data: the earliest knee measured |

   A coefficient of 0 means no second term. Past its knee such a
   material's dent is the first term alone, and that is a **lower bound**.
   The result says so: `AnalysisResults.dent_basis` is `"lower_bound"`,
   with a note, the sweeps carry a `dent_basis` column, and the
   nonconformance report and the animations do not call such a dent
   barely visible. The same holds for a conical or flat-ended impactor on
   any material, since no dent past the knee is measured for either. A
   20 J impact on 16 plies (2.4 mm) of IM7/8552 has a severity of 5.3, so
   its 0.22 mm is a lower bound; the same impact on AS4/8552 is predicted
   on the `h / 2` cap (1.2 mm).

   What the second term does not see:

   - **The support.** It is fitted on the 125 × 75 mm window (Portanova's
     is 127 × 76 mm). A wider plate stores more of the energy elastically:
     Nettles & Douglas's 1 and 2 mm IM7/8552 plates on 152 and 305 mm
     openings (NASA/TP-2000-210481; the tup diameter is not reported) kept
     dents of 0.05–0.4 mm at severities of 6 to 11. The note says when the
     support is more than 1.5× that window.
   - **Ply clustering.** González et al.'s clustered AS4/8552 laminates
     dent 0.48–0.75 mm at severities of 1.4–2.0, below the knee fitted on
     unclustered ones; those three dents are still predicted under
     0.30 mm. Their unclustered laminate (0.84 mm at 2.8) is predicted at
     0.48 mm.
   - **The impactor.** 12.7 mm hemispheres in both fits; and Symons'
     T300/914 cross-plies, struck by 0.24 kg on a 45 mm ring, dent 0.75 to
     5.6 mm at severities of 1.9–2.6, 1.7 to 6 times what the AS4/3501-6
     card gives them.
   - **Perforation.** The `h / 2` cap binds on 4 of Falcó et al.'s 40
     dents, all at or near perforation (measured 0.87 to 3.2 times
     `h / 2`).

4. **Fibre-break radius**: `r_fb = η √max(0, E − E_fb)` with
   `η = fiber_break_eta` and `E_fb = fiber_break_E_threshold`. `η` is 0 in
   every preset, so the fibre-break core is off unless a custom material
   or a C-scan file sets it.

5. **Distribution over interfaces** ("peanut" template). Ply 0 of
   `layup_deg` (at `z = −h/2`) is the impacted face, and interface `i`
   (`0 … n_plies − 2`) lies between ply `i` (impact side) and ply `i + 1`
   (back-face side). Fibre directions are axial, so every angle is taken
   modulo 180°: `−45` and `135`, or `90` and `−90`, give the same
   footprint. Each interface whose two plies differ in direction gets one
   ellipse centred on the impact point. Its orientation is the fibre
   angle of the back-face-side ply `i + 1`: a peanut-shaped delamination
   elongates along the fibres of the ply below the interface (Liu 1988;
   Abrate 1998). Its aspect ratio is `1 + 0.025 Δθ`, where `Δθ` ∈ [0°, 90°]
   is the acute angle between the two fibre directions (1 to 3.25; a
   −45/90 interface is 45°, AR 2.125). Its size weight
   `0.3 + 0.7 (i + 1) / n_interfaces` grows from the impact face to the
   back face. Interfaces between plies of the same direction (the doubled
   mid-plane ply of a symmetric laminate) carry no delamination: there is
   no bending-stiffness mismatch to drive one (Liu 1988), and
   delaminations are observed only between plies of different orientation
   (Abrate 1991). A layup whose plies all share one direction keeps a
   circle at every interface. One scale factor is solved so the union of
   the footprints equals the target DPA within 1%. The weights take ply 0
   (the first entry of `layup_deg`, at `z = −h/2` in the CLT stack and at
   `z = 0` in the fe3d mesh) as the impact face, so interface 0 gets the
   smallest delamination; list the layup from the impacted face.

   Every ellipse is kept inside the impacted panel (`impact_panel`, else
   `panel`): an ellipse whose bounding box would reach past the panel edge
   nearest the impact point is shrunk, keeping its aspect ratio, and the
   scale factor is re-solved for the same union area. If the panel cannot
   hold the target area, the largest footprint that fits is used with a
   `UserWarning`. The union of differently oriented ellipses spreads
   beyond the circle of the same area: unconfined, the template footprint
   is 67 × 62 mm on the NCAMP quasi-isotropic coupon (same-area circle
   61 mm), 89 × 85 mm on Lovejoy & Scotti's quasi-isotropic coupon
   (circle 82 mm) and 125 × 122 mm on their hard laminate (circle 92 mm),
   wider than the 102 mm coupon. (Before the angles were taken modulo
   180°, the −45/90 interfaces of the quasi-isotropic coupons were
   ellipses of aspect ratio 4 at 22.5°, and the footprints were 99 × 52
   and 134 × 70 mm; the hard laminate's was 108 × 108 mm.) For an ASTM
   D7136 coupon the impacted panel is the 125 × 75 mm support window,
   which is where the damage stays.

The dent depth is carried in `DamageState` and reported, but no tier uses
a predicted dent in the residual-strength calculation (a measured dent
sizes the TAI hole of a damage state that comes without an impact energy).

## Empirical tier

Both models are closed-form and run in milliseconds. CAI sees the damage
only through its projected area `DPA` (the union of all ellipse
footprints), TAI only through the width of that footprint across the
load.

**CAI** (after Soutis & Curtis 1996):

```text
σ_CAI = σ₀ / (1 + k_s · (DPA / A_ref)^m)
```

`σ₀` is the pristine strength (see
[Knockdown definition](#knockdown-definition-and-cross-tier-comparability)),
`A_ref` = 15,000 mm² is the area of the 150 × 100 mm ASTM D7137 coupon
(`SOUTIS_REFERENCE_AREA_MM2` in `bvidfe.failure.soutis_openhole`), on which
`k_s = soutis_k_s` (default 4.8, and 5.5 for AS4/8552; calibrated on
measured CAI data, see `validation/README.md`) is calibrated, and `m = soutis_m` (default 0.5).
`A_ref` does not change with the analysed panel. It used to be the panel
area `Lx · Ly`, which sent the knockdown to 1 as the panel grew, although
impact damage is a local notch, and over-penalised Hasebe et al.'s
80 × 50 mm coupons. The panel size still enters the onset energy, the 80%
area cap, the semi-analytical growth check and fe3d.

For a laminate with thick layers of same-angle plies (`f_layer` > 1,
[step 2](#impact-to-damage-mapping)) `DPA` here is the area without that
factor (issue #233): tests show that blocked plies delaminate more but lose
hardly more strength. For a predicted impact it is the area of the energy law
without `f_layer`, so the strength keeps falling with the energy once the
footprint fills the support window; a measured area is divided by `f_layer`.
fe3d and the delamination growth stress see the whole area.

This is an empirical power-law curve, not Soutis & Curtis's model. They
treat the impact damage as an equivalent open hole and predict its
compressive strength with a fracture-mechanics (damage-zone) model; the
code borrows only the idea that the damage size sets the knockdown. The
form `1 / (1 + k_s (DPA/A_ref)^m)` and both constants are BVID-FE's
own, fitted to the measured datasets.

**TAI**: Whitney-Nuismer point-stress criterion on an equivalent circular
hole that stands for the fibre damage, with a finite-width correction
(`fibre_damage_tai` in `bvidfe.failure.soutis_openhole`):

```text
2R = a · (E / h^1.5 − x₀)      damage predicted from an impact
2R = c · dent^p                a given damage state (a C-scan)
f · w ≤ 2R ≤ w
σ_TAI / σ₀ = 2 / (2 + ξ² + 3ξ⁴ − (K_T∞ − 3)(5ξ⁶ − 7ξ⁸)) · (K_T∞ / K_T)(2R / W),   ξ = R / (R + d₀)
```

Tension strength after impact is controlled by the broken fibres, which
sit under the impactor; the delaminations around them cut no fibres, and
the delaminated plies still carry tension. The hole is therefore not the
footprint. It is sized by `tai_hole`:

- **Below a threshold of the impact severity** `E / h^1.5` (`E` the impact
  energy in J, `h` the laminate thickness in mm) few fibres break, and the
  hole is a small fraction `f = tai_notch_fraction` (0.05) of `w`, the
  width of the delamination footprint across the load (the y extent of the
  union of the ellipses, at most the panel width `W = Ly`).
- **Above it the hole grows in proportion**, with `a = tai_hole_slope_mm`
  (11.25 mm per J/mm^1.5) and `x₀ = tai_energy_threshold` (0.85 J/mm^1.5;
  2.9 for T800S/3900-2B), until it is as wide as the footprint.
- **A given damage state has no impact energy**, so its dent sizes the
  hole: `c = tai_dent_hole_mm` (19.0) and `p = tai_dent_exponent` (0.87),
  the dent in mm. Without a dent it is the smallest hole, and the notes say
  that the strength is then over-predicted if fibres are broken. A dent
  without a delamination still has a hole.
- A damage state with a fibre-break core (`fiber_break_radius_mm > 0`)
  sets a minimum `R`.

A state predicted from an impact must be given its energy
(`fibre_damage_tai(..., impact_energy_J=..., thickness_mm=...)`;
`BvidAnalysis` does): its predicted dent is not a measured one.

`d₀ = wn_d0_mm` (default 1.0 mm) is the characteristic distance, and
`K_T∞ = 1 + √(2(√(Ex/Ey) − ν_xy) + Ex/Gxy)` is Lekhnitskii's
infinite-plate stress concentration for the orthotropic laminate (3.0 for a
quasi-isotropic one). `Ex`, `Ey`, `Gxy` and `ν_xy` come from the
average-stress compliance `a* = h A⁻¹`. When `K_T∞ ≳ 9.2` the polynomial
would give a residual above `σ₀` (or diverge for `K_T∞ ≳ 20.3`), so the
ratio is capped at 1 with a `UserWarning`. The built-in presets stay below
`K_T∞ ≈ 7.8` (the highest is an all-0° T800S/3900-2B laminate; 5.2 for
IM7/8552 [0/90]2s).

`K_T∞ / K_T` is Tan's (1988) finite-width correction for a central hole
in an orthotropic strip, with `x = 2R / W`:

```text
K_T∞ / K_T = 3(1 − x) / (2 + (1 − x)³) + ½ (xM)⁶ (K_T∞ − 3)(1 − (xM)²)
M² = (√(1 − 8(3(1 − x) / (2 + (1 − x)³) − 1)) − 1) / (2x²)
```

For a quasi-isotropic laminate it is the isotropic factor
`3(1 − x) / (2 + (1 − x)³)`, the inverse of `[2 + (1 − 2R/W)³] / [3(1 − 2R/W)]`.
It tends to 1 for a small hole and to 0 as the hole fills the panel: below
0.5% at the smallest hole, and 19% for a 40 mm hole in a 100 mm panel. A
hole as wide as the panel leaves no strength.

**Calibration** (issue #229). The growth of the hole is fitted to
Portanova's AS4/3501-6 coupons (NASA CR-198265, 1995;
`portanova_as4_3501_6_tai`): [45/0/−45/90]ns laminates of 16 to 48 plies,
each struck at three energies chosen to leave dents of 0.13, 1.0 and
2.5 mm, twelve means of two coupons. Knockdowns, with the error of the
model in brackets:

| Plies (mm) | Nominal dent (mm) | E (J) | E / h^1.5 | Measured | Fixed 5% hole | Grown hole |
|---|---|---|---|---|---|---|
| 48 (6.78) | 0.13 | 20.9 | 1.18 | 0.647 | 0.786 (+21%) | 0.674 (+4%) |
| 48 (6.78) | 1.0 | 53.0 | 3.00 | 0.372 | 0.674 (+81%) | 0.372 (0%) |
| 48 (6.78) | 2.5 | 85.2 | 4.83 | 0.282 | 0.669 (+138%) | 0.284 (+1%) |
| 32 (4.57) | 0.13 | 9.9 | 1.01 | 0.778 | 0.865 (+11%) | 0.841 (+8%) |
| 32 (4.57) | 1.0 | 25.4 | 2.60 | 0.391 | 0.766 (+96%) | 0.394 (+1%) |
| 32 (4.57) | 2.5 | 41.0 | 4.20 | 0.306 | 0.709 (+132%) | 0.314 (+3%) |
| 24 (3.43) | 0.13 | 7.4 | 1.17 | 0.748 | 0.891 (+19%) | 0.683 (−9%) |
| 24 (3.43) | 1.0 | 18.0 | 2.84 | 0.349 | 0.808 (+132%) | 0.380 (+9%) |
| 24 (3.43) | 2.5 | 28.6 | 4.51 | 0.314 | 0.755 (+141%) | 0.300 (−4%) |
| 16 (2.34) | 0.13 | 4.1 | 1.14 | 0.731 | 0.934 (+28%) | 0.707 (−3%) |
| 16 (2.34) | 1.0 | 10.1 | 2.82 | 0.378 | 0.872 (+131%) | 0.381 (+1%) |
| 16 (2.34) | 2.5 | 16.1 | 4.51 | 0.287 | 0.827 (+188%) | 0.310 (+8%) |

The table and the two bullets after it are on today's AS4/3501-6 card,
which has taken NASA's measured toughness (issue #231) and a damage area
that steps at the onset (issue #232) since the rule was fitted. That moves
the predicted footprints, which bound the hole, by a few percent, and the
constants in use not at all (they were fitted as 11.25 and 0.845 then,
with 92.4% and 4.1% for the two columns). The comparisons with other
rules and the width sensitivity below date from the fit.

- **The fit:** least squares on the logarithm of the twelve knockdowns
  gives 11.26 and 0.845; 11.25 and 0.85 are used. The mean absolute error
  falls from 93.1% to 4.3%, with no bias left at any dent level (+0.1%,
  +2.6% and +1.8%).
- **Left-out checks:** predicting each thickness from the other three gives
  4.9%, and each dent level from the other two 11.2%.
- **Why `h^1.5`:** it is the exponent that brings the four thicknesses onto
  one line. Left free it fits 1.45. `E / h` leaves 12.5%, and a hole
  proportional to the footprint width 10.2%.
- **What is assumed:** the report does not print the coupon width, taken as
  101.6 mm. With 76.2 or 127 mm the constants become 9.0 / 0.78 or
  13.3 / 0.88, and the fit stays within 5.1%. The undamaged strength
  (844 MPa) follows from printed percentages.
- **The smallest hole** (`f` = 0.05, with `d₀` = 1 mm) is fitted to the
  other measured condition: Körbelin, Dreiner & Fiedler (2020), five
  M21/T800S [45/0/−45/90]2s coupons 60 mm wide impacted at 25 J on a
  50 × 30 mm window, which keep 0.889 of their tension strength
  (0.85–0.97). Their footprint fills the 30 mm window, so the hole is
  1.5 mm (knockdown 0.875).

**The threshold depends on the material**, and is measured for one:

| Material | `tai_energy_threshold` | From |
|---|---|---|
| AS4/3501-6 | 0.85 | Portanova's twelve cases |
| T800S/3900-2B | 2.9 | One condition on a proxy card: Körbelin et al.'s coupons, at `E / h^1.5` = 3.03, keep the smallest hole. 2.9 is the lowest threshold that allows (to two digits); with 0.85 they would keep 0.33 instead of 0.889 |
| AS4/8552, IM7/8552, T700/2510, T800/epoxy | 0.85 | Nothing: no tension-after-impact data. The AS4/3501-6 value is assumed, on the cautious side, and `AnalysisResults.notes` says so |

A tougher material than AS4/3501-6 breaks fibres later, so 0.85 probably
under-predicts its tension strength after impact. Calibrate
`tai_energy_threshold` on tension tests of the material before relying on
either.

**Outside checks**, with nothing refitted:

- **Nettles' AS4/3501 [0/90]2s coupons** (NASA TP-2981, 1990):
  1.1 mm thick, punctured over a 10 mm hole by a 4.2 mm tup, five energies
  read from a figure. MAE 10.3%, all on the weak side. A different fixture
  and a sixth of Portanova's thickness, so the `h^1.5` scaling carries.
- **Symons' T300/914 cross-ply coupons** (Oxford thesis, 1998, Table 5.4;
  no preset, AS4/3501-6 standing in): four energies on 2.8 mm. Still 69%
  too strong (212% with the fixed hole): they lose half their strength at
  `E / h^1.5` = 0.94, near the threshold. Cross-plies and this older
  material break fibres earlier than the rule allows.

**The dent rule** for a given damage state is fitted to the same twelve
cases with their nominal dents: 19.0 and 0.87, MAE 6.1% (7.0% and 18.6%
left out as above). On Körbelin et al.'s coupons, with their measured
0.15 mm dent, it is 24% too weak, and on Symons' 32% too strong. A
predicted dent is not used: past the fibre-failure knee it is fitted for
two materials only and is a lower bound for the others (issue #237, the
dent depth above).

On 150 × 100 mm IM7/8552 panels (0.152 mm plies, 16 mm hemisphere,
5.5 kg; the 24- and 32-ply laminates are below their onset energy at 5 J,
and past it the CAI knockdown follows the energy alone, not the laminate).
In brackets, `E / h^1.5` is above the tested 4.8 and the hole is
extrapolated:

| Laminate | Loading | 5 J | 10 J | 20 J | 30 J |
|---|---|---|---|---|---|
| 8-ply QI [0/45/−45/90]s, 1.2 mm | TAI | 0.353 | (0.304) | (0.228) | (0.165) |
| | CAI | 0.537 | 0.451 | 0.367 | 0.321 |
| 16-ply QI [0/45/−45/90]2s, 2.4 mm | TAI | 0.595 | 0.391 | (0.258) | (0.126) |
| | CAI | 0.537 | 0.451 | 0.367 | 0.321 |
| 24-ply QI [0/45/−45/90]3s, 3.6 mm | TAI | 1.000 | 0.549 | 0.378 | 0.307 |
| | CAI | 1.000 | 0.451 | 0.367 | 0.321 |
| 32-ply QI [0/45/−45/90]4s, 4.9 mm | TAI | 1.000 | 0.791 | 0.459 | 0.382 |
| | CAI | 1.000 | 0.451 | 0.367 | 0.321 |
| 8-ply cross-ply [0/90]2s, 1.2 mm | TAI | 0.250 | (0.196) | (0.139) | (0.088) |
| | CAI | 0.537 | 0.451 | 0.367 | 0.321 |

- **Below the threshold** TAI stays well above CAI, the usual trend at
  barely visible damage (32-ply at 10 J: 0.791 against 0.451).
- **Once fibres break** it falls to the CAI knockdown and below, as on
  Portanova's coupons with dents of 1 mm and more (0.28–0.39).
- **Thin laminates** reach the threshold at a few joules: 1.1 J on the
  8-ply panel, which these energies would perforate.
- **Above the tested range** the hole keeps growing to the footprint
  width. That is an extrapolation on the cautious side: a perforated
  laminate keeps the strength of a hole about the size of the impactor.
  The notes flag every such result.
- **A cross-ply keeps less than a quasi-isotropic laminate** once the hole
  has grown, since its stress concentration is higher (`K_T∞` = 5.2
  against 3).

Earlier models: until issue #229 the hole was the fixed fraction `f · w`
alone, which the fit above shows to be 13–185% too strong on Portanova's
coupons. Before that it was the whole footprint (`R = √(DPA / π)`,
infinite plate; still available as `whitney_nuismer_tai`), whose knockdown
sat near the large-hole limit `1 / K_T∞` at every BVID energy and scored
57% against the Körbelin coupons.

## Semi-analytical tier

For TAI this tier calls the same fibre-damage open-hole model as the
empirical tier, so its tension results are identical (under a biaxial
load with lateral compression it adds the growth bound below; see
[Biaxial loading](#biaxial-loading)). For CAI it adds a
delamination growth bound.

At each delaminated interface the thinner sublaminate (by thickness; on
a tie, plies 0 … i, the impact side) over the largest delamination at
that interface is treated as a plate **clamped** along the delamination
front: the ellipse itself, with semi-axes `major_mm` and `minor_mm`
rotated by `orientation_deg` from the load axis x. The front is held by
the substrate, so its edges are near-clamped (Chai & Babcock 1985;
Shivakumar & Whitcomb 1985), which is also the edge condition the energy
release rate below assumes. The panel's `boundary` does not enter: the
sublaminate's edges are the delamination front, not the panel edges.
A Rayleigh-Ritz solution in the ellipse's frame (trial functions
`(1 − (x'/a)² − (y'/b)²)² P_i(x'/a) P_j(y'/b)`, Legendre `P_i`, of total
degree 8 on a circle and up to 40 along the longer axis of a 10:1
ellipse) gives its buckling load per unit width `N_cr` under the film
stress that the laminate's strain puts in it (along x, along y and in
shear, see "Film stress and laminate stress" below), with the sublaminate's
full bending stiffness, D16 and D26 included, reduced for its bending-extension
coupling:

```text
D* = D − B A⁻¹ B
```

with `A`, `B`, `D` of the sublaminate on its own. A sublaminate cut from
a symmetric laminate is in general unsymmetric, and the coupling lowers
its buckling load a lot: a [0/45] sublaminate over a clamped 12 mm
radius circle buckles at 49 MPa with `D*` against 104 MPa with `D`.
`D* = D` for a symmetric stack. The isotropic clamped circle is
reproduced exactly (`14.68 D/R²` under radial compression; `27.2 D/R²`
uniaxial), and an elongated ellipse tends to the clamped strip. An
aspect ratio (longer over shorter semi-axis) above 10 is clipped to 10
by widening the shorter semi-axis (`DegenerateThinSublaminateWarning`).
The film buckling stress is `σ_c = N_cr / h`, where `h` is the
sublaminate thickness.

Until issue #132 the sublaminate was the simply supported rectangle
enclosing the ellipse (its bounding box in the panel frame), with the
Navier closed form, D16, D26 and B ignored, times a factor from the
**panel's** `boundary` (1.0 simply supported, 1.9 clamped, 0.5 free).
Against the clamped ellipse that was low by up to 3.5× for a one-ply
film and for rotated, slender ellipses (the bounding box of a slender
ellipse at ±45° is far larger than the ellipse) and high by up to 2×
for 2-3 ply unsymmetric sublaminates (B ignored). The two errors cancel
to 15–20% for 2-3 ply sublaminates over circles, but not in general.

Buckling alone does not fail the laminate: the sublaminate keeps
carrying load after it buckles. The CAI strength is the far-field stress
at which the buckled sublaminate grows its delamination. A thin film
over a large delamination buckles at a few tens of MPa but needs a high
film stress to release `G_c`. At the governing interface the film
buckling stress is about 40–430 MPa on 150 × 100 mm IM7/8552 panels at
10–30 J (8-ply [0/45/−45/90]s 44–204 MPa, where the two-ply film at
interface 5 is the weakest up to 10 J; 16-ply [0/45/−45/90]4
134–433 MPa; 8-ply [0/90]2s 112–308 MPa), 49–50 MPa on the NCAMP
coupons and 27 MPa (quasi-isotropic) and 174 MPa (hard) on Lovejoy &
Scotti's (the value is in `AnalysisResults.notes` for fe3d).

**Energy release rate of the 2D blister.** Past buckling the
sublaminate is a thin film clamped along the elliptical front on a rigid
substrate, the thin-film model of Chai, Babcock & Knauss (1981) in two
dimensions (Chai & Babcock 1985). Its post-buckled state minimises the
von Kármán potential energy

```text
Π = ½∫ κ·D*·κ dA − ½ N ∫ n·(∇w ∇w) dA + ½∫ ε·A·ε dA,   ε = sym ∇u + ½ ∇w ∇w
```

- `D*` and `A` are the sublaminate's reduced bending and extensional
  stiffnesses in the ellipse's frame. Bending is decoupled from
  stretching through `D*`, as at onset; the cubic coupling through `B`
  is left out.
- `N = σh` is the film force along x, `n` the film stress over its
  x-component, in the ellipse's frame, as at onset.
- The deflection `w` and the in-plane displacement `u` vanish on the
  front (the substrate is rigid and holds the front fixed).

The solution is a nonlinear Rayleigh-Ritz one (`_PostbuckledFilm`). The
deflection uses the onset basis restricted to the parity of the lowest
mode, so the buckling stress is the onset one. The in-plane
displacements are `(1 − (x'/a)² − (y'/b)²) P_i P_j`, at 1.5 times the
bending basis's degree. Newton's method follows the branch from onset:
the first step uses Koiter's initial post-buckling amplitude, and each
later step at most triples `N − N_cr`. A step that lands on another branch
(another buckle pattern) is shortened, so the film is on the branch that a
slowly rising load reaches, whatever the steps (issue #222; before, the
growth stress of a film that changes pattern could move by several per
cent with them). Where that branch ends, the film snaps to the next minimum
of its energy, and the delamination grows there if `G` passes `G_c` in the
jump.

The delamination grows by one semi-axis with its elliptical shape kept
(Chai & Babcock 1985). The energy released per unit of new delaminated
area is

```text
G_a = −(∂Π/∂a) / (π b),   G_b = −(∂Π/∂b) / (π a)
```

at fixed load. It comes from the explicit dependence of `Π` on `a` and
`b` at the converged state: the state is stationary in every Ritz
coefficient, so no re-solve is needed. The front can also grow into an
ellipse with turned axes. The energy released by any small elliptical
growth is a quadratic form of the matrix `[[G_a, G_ab], [G_ab, G_b]]`,
whose cross term is

```text
G_ab = −(∂Π/∂s) / (2π a b)
```

for the shear `(ξ, η) → (ξ + sη, η + sξ)` of the unit disk
`(ξ, η) = (x'/a, y'/b)`, again from the explicit dependence of `Π`. The
film grows when the largest eigenvalue, the most energy that an elliptical
front healing nowhere can release, reaches `G_c`:

```text
½(G_a + G_b) + √(¼(G_a − G_b)² + G_ab²) = G_c
```

It is `max(G_a, G_b)` when `G_ab = 0` and above it otherwise.
`SublaminateGrowth.growth_axis` is the semi-axis nearer to that direction.
Until issue #208 the film grew at `max(G_a, G_b) = G_c`. That depends on
the frame, so a circle's growth stress changed with `orientation_deg` (8 mm
radius at interface 1 of 8-ply QI with 0.19 mm plies: 385.8 MPa at 0°,
345.5 at 60°; now 344.9 at any angle). The change lowers the growth stress
by 0–11% on the validation coupons (0.4% at the median) and no measured
strength moves.

Limits, pinned in `tests/analysis/test_blister_energy_release.py`:

- **Circle under equibiaxial compression.** `G` is the exact
  axisymmetric circular blister (Evans & Hutchinson 1984), solved there
  independently as a boundary value problem. It matches to 0.02% up to
  10 times onset, and to 0.06% at 20. Near onset it is Hutchinson &
  Suo's (1992) closed form `G/G₀ = c₁(1 − (σ_c/σ)²)`, with
  `G₀ = (1 − ν)hσ²/E` and `c₁ = 1/(1 + 0.9021(1 − ν))`.
- **Onset.** `G = 0` at buckling and rises with the film stress.
- **Against the straight-sided strip.** At the same buckling stress, an
  isotropic film releases less energy than the strip
  `h/(2Ē)·(σ − σ_c)(σ + 3σ_c)`, because it stretches across the load as
  it deflects. Under uniaxial compression the circle releases 0.39 of
  the strip's `G` at 2 times onset and 0.47 at 3, growing across the
  load. An ellipse elongated across the load comes closer: growth along
  the load releases 0.50 (2:1) and 0.73 (3.25:1) of it at 3 times onset,
  and 0.99 at 10:1 and 10 times onset. Far above onset every shape tends
  to the strip (the circle: 0.98 at 100 times onset).
- **Direction.** Unless the ellipse is elongated across the load, it
  grows across the load, as buckled thin-film delaminations do under
  uniaxial compression (Chai & Babcock 1985; Whitcomb 1989).
- **Energy derivative.** `G_a`, `G_b` and `G_ab` are the derivatives of
  the post-buckled energy, checked by finite differences of re-solved
  films (on a sheared ellipse for `G_ab`).
- **Circle in any frame.** The matrix turns with the frame as a tensor, so
  a circle's growth stress does not depend on `orientation_deg`.

**No contact with the substrate.** The film can deflect into the
substrate: the model has no contact. Many governing films do, because
their lowest buckling mode has a lobe on the substrate's side:

- **How often.** On the measured CAI coupons (the 374 compression cases
  of the validation datasets that delaminate), the governing film dips
  below the substrate by more than 2% of its peak at growth in 262. In
  84 the lowest mode is antisymmetric (the odd parity), with two equal
  and opposite lobes. On the 16- and 8-ply quasi-isotropic IM7/8552
  panels (3–40 J, β from −1 to 1, compression and tension) 54 of 105
  films dip, elongated ones whose mode has several lobes along the major
  axis.
- **What contact would do.** It only raises the growth stress. A
  one-off study solved the film on the full Ritz basis (both parities,
  on a full-disk quadrature) with a one-sided penalty on `w < 0`, stiff
  enough to leave a dip under 1% of the peak. Without the penalty it
  reproduces the growth load above to four digits. On six dipping films
  the growth stress (before issues #208 and #209) rose by 0.6%
  to 13.7%:
  - the 16-ply panel at 30 J, a three-lobe film: +13.7%;
  - a 32-ply Gonzalez et al. coupon, antisymmetric: +10.4%;
  - the 8-ply panel at 30 J: +6.2%;
  - an 8-ply Hasebe et al. coupon, antisymmetric: +4.0%.

  On a film that does not dip it is unchanged. Without contact the
  model is conservative.
- **What it changes.** No validated result. The Soutis bound governs
  every measured coupon, and the growth stress closest to it is 6.3%
  above it (a Hasebe coupon whose film dips; contact adds about 4%).
  On the panels above growth governs at 18 of the 105 points, all with
  a biaxial load (experimental). In 13 of them the film dips, so contact
  would raise their residual strength.

The [blister animation](animations.md#delamination-blister) draws the
lobes below the substrate in yellow and says so.

**Mixed-mode toughness.** `G_c` is the Benzeggagh-Kenane mix
`G_Ic + (G_IIc − G_Ic)(sin²ψ)^η` at the thin-film phase angle ψ = 52.1°
(Hutchinson & Suo's value for a film loaded by an edge force alone),
with η = 2. It is 0.478 N/mm for IM7/8552 and AS4/8552, which share the
8552 toughness values. The phase angle is not tracked.

**Film stress and laminate stress.** Film and laminate share the
far-field strain `ε = a*·(σx, 0, 0)` (`a* = h A⁻¹` of the laminate), so the
film stress is `A_sub ε / h_sub`: along x, but also along y and in shear,
since the film's Poisson's ratio and shear coupling are not the laminate's.
In the 8-ply [0/45/−45/90]s laminate the [0/45] film is compressed along x
by 1.63 times the laminate stress, along y by 0.12 of that, and sheared by
0.13 of it, towards the fibres of its 45° ply; a 90° film carries a lateral
tension of several times its x-compression. All three components load the
film, at onset and past it. `σ` is the film stress along x: with `E_f` the
film's x-stress per unit laminate x-strain, the laminate stress at growth
is `Ex · σ_g / E_f`. The weakest interface governs, and the result is
capped by the Soutis empirical strength:
`σ_CAI = min(Soutis, σ_growth)`. A biaxial load only changes `ε`; see
[Biaxial loading](#biaxial-loading-semi_analytical).

Until issue #209 the film was compressed along x alone. On the measured
CAI coupons the other two components move the growth stress by −4% to +53%
(0% at the median) and no measured strength. On 8-ply QI at 5 J they raise
it from 336.0 to 365.6 MPa: the lateral compression alone would lower it to
317.1 MPa, but the shear turns the film's compression towards the major
axis of its 45° ellipse, off the short span that buckles.

**Numerical limits.**

- The buckling load is converged to 0.1% up to the 10:1 aspect-ratio clip,
  except for a single ply whose fibres run across the longer axis of an
  ellipse that is compressed along it. It is 0.2% high at 3.25:1 and 13% at
  10:1 under that compression alone, and 17% at 3.25:1 with the lateral
  tension of its film stress. The impact model makes this film from a 90°
  face ply over a 0° one. On three such laminates at 4–30 J it grew at more
  than five times the stress of the weakest delamination, so it set no
  strength (issue #220).
- The continuation stops at 100 times onset, or earlier if Newton's
  method loses the branch. On the exact circle the Ritz `G` is within
  0.2% up to there. Beyond it `G` is continued with the strip's shape
  `(σ − σ_c)(σ + 3σ_c)`, scaled to match at the last state. A very large
  delamination therefore grows at a size-independent stress, as the
  strip's does: 1.08 times the strip's `√(2E_f G_c/h)` on a 4-ply
  quasi-isotropic film.
- Interfaces are solved in order of a lower bound on their growth
  stress: the strip's, at the same buckling stress and with the same strain
  energy per area of the flat film. Interfaces whose bound is above the lowest
  growth stress found are skipped, and the others are not solved past
  that stress. On all 964 interfaces of 61 damage states (one in six of
  the measured coupons and three panels at 2–30 J) the 2D growth stress was
  at or above its bound, and the result was the full minimum.
- A `semi_analytical` CAI run takes about 0.5–3 s with first growth, against tens of
  milliseconds with the strip. The slowest are films that snap.

**Before the 2D blister**, `G` was the straight-sided (1D) strip's,

```text
G = h / (2 E_f) · (σ − σ_c)(σ + 3σ_c),    σ_g = −σ_c + √(4σ_c² + 2 E_f G_c / h)
```

(Chai, Babcock & Knauss 1981; Hutchinson & Suo 1992; `_strip_release_rate`),
with the clamped ellipse's `σ_c` and `E_f` in place of the plane-strain
modulus. At the same interface the 2D growth stress is 1.00–1.85 times
the strip's on the validation coupons, never below it (with the film
compressed along x alone it was, down to 0.68, on films of 45° plies). At
the weakest interface it is 1.04–1.47 times the strip's on the panels below.

The governing interface is `AnalysisResults.critical_sublaminate` and its
buckling load `N_cr` (N/mm) is in `AnalysisResults.buckling_eigenvalues`.
With an empty damage state the tier returns `σ₀`.

With the calibrated `soutis_k_s`, the Soutis bound governs on almost
every configuration. Take 150 × 100 mm IM7/8552 panels: 8-ply QI
[0/45/−45/90]s, 16-ply QI [0/45/−45/90]4 as in the synthetic dataset,
16-ply [0/45/−45/90]s × 2, and 8-ply cross-ply [0/90]2s, with 0.152 mm
plies. The onset energy is 0.8 J on the 8-ply and 3.3 J on the 16-ply
panels. At 10–30 J:

- the growth knockdown is 0.54–0.66 and the Soutis knockdown 0.32–0.45;
- Soutis governs every one of these panels.

Growth still governs the 8-ply panels just above their onset: the QI one
from 0.84 to 0.92 J (0.733 against 0.738 at 0.85 J) and the cross-ply from
0.79 to 1.3 J (0.709 against 0.732 at 0.9 J). At 1.5 J both keep 0.679 in
both tiers, and neither 16-ply panel is governed by growth. (While the
damage area grew from zero at the onset, until issue #232, growth governed
the 8-ply panels from about 1.2 J to 1.7 and 1.9 J.)

Growth takes over on a laminate of low toughness. The AS4/3501-6 card has
`G_Ic` = 0.082 and `G_IIc` = 0.555 N/mm against IM7/8552's 0.28 and 0.79,
and growth governs its 8-ply QI panel from the onset (0.64 J) to about 7 J
(0.598 against 0.636 at 3 J) and its cross-ply to about 14 J (0.468
against 0.576 at 5 J). Neither its 16-ply [0/45/−45/90]4 panel nor any
measured coupon is governed by growth.

**The growth channel is unvalidated, and on the validation data it no
longer acts.** It asks when the whole front grows. On 18 specimens with one
planted delamination that is about twice the stress at which growth was
seen; [first growth](#first-growth-of-a-delamination) below is closer, and
is reported beside the strength (issue #230). On the NCAMP
and Lovejoy & Scotti validation cases (`validation/datasets/`), the two
gated measured datasets, Soutis governs every coupon, by a wide margin:

| Dataset | Growth stress (MPa) | Soutis bound (MPa) | Strip growth stress (MPa) |
|---|---|---|---|
| NCAMP | 282–284 | 176–177 | 217–219 |
| Lovejoy & Scotti, quasi-isotropic | 303–304 | 156 | 225–226 |
| Lovejoy & Scotti, 40-ply hard | 417–418 | 224 | 271 |

The two tiers therefore give the same CAI strengths there, and the gate
never exercises the growth stress. On Hasebe et al.'s 343 coupons growth
now governs none, so the semi-analytical tier scores the empirical
21.5%. With the strip, growth governed 176 coupons and made them worse:
28.6% against 23.9% for the empirical tier on those coupons, and 24.0%
over the whole set. Before issue #132 it governed 256 coupons.

### First growth of a delamination

A buckled delamination does not grow all round at once. The energy release
rate peaks where the film's edge carries the largest moment and force,
usually at the sides of a delamination under uniaxial compression, at up to
three times the average that the growth stress above uses. So the model
also gives the stress at which the first point of the front can grow
(`first_growth_stress`, `weakest_first_growth`; issue #230). `run()` reports
the lowest over the delaminations as `AnalysisResults.first_growth_stress_MPa`,
for `semi_analytical` and `fe3d` in compression, and in tension under a
lateral compression.

**It is not a strength**, and it does not enter the knockdown (see below).
It is a limit only where no growth is allowed.

**The rate at a point of the front.** The film is clamped there, so its
deflection and in-plane displacement vary only across the front. What the
front lets go of when it moves is the edge's bending and membrane strain
energy,

```text
G = ½ κ·D*·κ + ½ e·A·e
```

with `κ` the curvature and `e` the membrane strain against the flat film,
both from the same post-buckled solution. Averaged with the weights of an
elliptical growth, it gives back `G_a`, `G_b` and `G_ab` above, which come
from the derivative of the film's energy instead.

**The mode mix at that point.** The bending part is a normal moment `M`.
The membrane part is a normal force `T` with no strain along the front, and
a tearing rest (mode III). For a thin film on a thick substrate of the same
material (Suo & Hutchinson 1990), with `ω` = 52.1°,

```text
G_I = (m sin ω − p cos ω)²,   m = ±√(bending part),  p = ±√(½ T² / A_nn)
```

where `m` is positive when the moment opens the front and `p` when the
film pulls inwards, as a compressed film does once it is let go. `G_I` is
zero when the bracket is negative: the faces are then pressed together. The
rest of `G` is shear. A film can grow where

```text
G = G_Ic + (G_IIc − G_Ic) ((G_II + G_III) / G)²
```

the Benzeggagh-Kenane toughness at that point's own mode mix. Nothing is
fitted, and the front is checked every degree. Reeder et al. (2002) use the
same criterion with a nonlinear shell finite element model, which predicts
their growth loads within 10%.

Checks, pinned in `tests/analysis/test_first_growth.py`:

- the average of the local rate against the energy derivative: equal to
  0.5% of the larger rate at a basis degree of 12, on films with
  bending-stretching and shear coupling. At the default degree of 8 they
  can differ by 10% of it, and the first-growth stress is converged to 3%
  (1% on average over the specimens below);
- the side of an 8:1 ellipse against the straight-sided blister: `G` to 2%
  and the shear share to 0.02 of Hutchinson & Suo's (1992) phase angle, at
  2, 4 and 8 times the buckling stress;
- the axisymmetric blister: the same rate and mix all round;
- the search over the interfaces, which skips those whose lower bound is
  above the best found, against solving them all.

**Against tests** (`validation/growth/`): 18 specimens with one planted
delamination, loaded in compression until it grew, each with the ply card
its source prints. Predicted over measured growth stress, mean and range:

| Source | Specimens | First growth | Whole front |
|---|---|---|---|
| Butler et al. (2012), T700/M21 | 8 | 1.54 (1.19–1.87) | 2.08 (1.60–2.70) |
| Peck & Springer (1989), T300/976 | 8 | 1.46 (1.33–1.71) | 2.14 (1.54–2.51) |
| Reeder et al. (2002), AS4/3501-6 | 2 (three panels each) | 1.22 (1.14–1.29) | 2.03 (1.96–2.10) |

Over all of them it is 1.45 times the measured stress, against 2.07.
**So growth may start at 0.53 to 0.88 of the predicted stress**, and the
notes, the nonconformance report and the app say so. What is left over is
not explained, and depends on the toughness:

- Reeder's is the only one measured in mixed mode on the tested material,
  and there the prediction is closest.
- Butler's `G_IIc` is an input of their model. At half of it the mean is
  1.32.
- Peck's is second-hand. With the 0.2 to 0.3 in·lbf/in² that the report
  itself assumes, the mean is 0.85 to 0.97.
- The model leaves out contact, the residual stress of the cure and the
  give of the substrate.

**Why it is not used as a strength.** On the 64 measured compression coupons
besides Hasebe et al.'s, 19 carried more than their predicted first-growth
stress, up to 1.5 times it (Portanova's 32-ply coupon at 9.9 J), and by the
tests above growth may start earlier still. A film two to four plies deep
that starts to peel leaves the rest of a 24- to 48-ply laminate its load,
and Reeder et al. saw their delaminations grow stably as the load rose. Taken as
a bound on the strength it would move the mean error on those coupons from
10.1% to 11.6%, all on the weak side: Portanova from 5% to 15% and Sun &
Hallett from 5% to 10%, against gains of a third of a point or less on the
others. The gated datasets would not change.

On the panels above the lowest first-growth stress is 0.55 to 0.91 times the
lowest whole-front one, and often below the residual strength: on the 8-ply
IM7/8552 panel at 5 J it is 210 MPa against a strength of 323 MPa. Damage
that small may grow long before the panel fails.

## 3D FE tier

A structured hexahedral mesh of the whole panel is built for the damaged
laminate (`MeshParams`: `in_plane_size_mm`, default 5 mm, and
`elements_per_ply`, default 1). Ply interfaces lie on element faces.
Each ply's 3D stiffness is orthotropic with the 2-3 plane transversely
isotropic in its moduli: `E33 = E22`, `ν13 = ν12`, and the 2-3 Poisson
ratio `ν23` is `OrthotropicMaterial.nu23` or, unset, the value
`E22 / (2 G23) − 1` the preset's `G23` implies (0.30 to 0.68 over the
presets; 0.45 for AS4/8552, the measured value its `G23` was derived
from). Until this release the compliance used `ν21 = ν12 E22 / E11`
(about 0.02) for the 2-3 term. The plane-stress tiers do not use `ν23`.
Delaminated interfaces are approximated by a **component-wise
stiffness-reduction model** (true cohesive surfaces deferred to a future
release):

- The elements of the two plies bounding a delaminated interface (every
  element layer of both, so the softened thickness is two plies at any
  `elements_per_ply`) whose centroid lies inside that delamination's
  ellipse carry an out-of-plane factor `DAMAGE_OOP_FACTOR = 0.05`. It scales the
  through-thickness and transverse-shear moduli `E33`, `G13` and `G23`.
- The damage zone as a whole (every ply under the union of the
  delamination footprints, where matrix cracks and fibre damage accompany
  the delaminations; confined to the impacted panel, see
  [step 5](#impact-to-damage-mapping)) is a soft inclusion with in-plane
  moduli × `f = f₀ (S / 2.5)^−n`, `S = E / h^1.5` the severity of the
  impact in J/mm^1.5, held within the tested 0.75 to 4.8
  (`fe_mesh.zone_inplane_factor`, issue #235): 0.31 at the low end, 0.15 at the
  high one. `f₀ = fe3d_zone_inplane_factor` (0.19, `DAMAGE_ZONE_INPLANE_FACTOR`)
  and `n = fe3d_zone_severity_exponent` (0.4) are fitted to measured CAI
  coupons, see [Limitations](#limitations); Soutis & Curtis 1996. A damage
  state without an impact energy (a C-scan) takes `f₀`. The run's notes give
  the factor used.
  Without it, delaminations left the in-plane stress field unchanged and
  first-ply failure could not see the impact. An element straddling the
  zone's edge takes the factor weighted by the fraction of its area inside
  the zone (sampled on a 6 × 6 grid), so the zone does not move in
  element-sized steps as the mesh changes.
- The zone's in-plane softening depends on the sign of the fibre load.
  In compression (CAI) the factor scales `E11`, `E22` and `G12`:
  delaminated sublaminates buckle, and matrix cracks take away the
  lateral support that keeps the fibres from kinking; the factor is
  fitted to that case. In tension (TAI) the zone's fibres are intact,
  since delaminations and matrix cracks cut none, so only its
  matrix-dominated moduli `E22` and `G12` take the factor and `E11` keeps
  its pristine value, as in
  continuum damage models with a fibre-tension damage variable set only
  by fibre failure (Matzenmiller, Lubliner & Taylor 1995; Maimí et al.
  2007). This is the ply-discount picture
  (`E11` kept, `E22` and `G12` discounted) that the unnotched pristine
  strength already uses. Until this release the zone was softened in
  every in-plane direction in tension too, so it failed as if its fibres
  were cut (see [Limitations](#limitations)).
- The damage acts on the ply compliance (`fe_tier._damaged_stiffness`):
  in each ply's material frame `S22` and `S66`, and in compression `S11`,
  are divided by the in-plane factor, `S33`, `S44` and `S55` by the
  out-of-plane factor, and the Poisson compliances are kept. That adds a
  non-negative diagonal to the pristine compliance, so the damaged
  stiffness is positive definite for any factors, and a zone ply has its
  in-plane moduli times the factor whether or not it bounds a
  delamination. Until issue #205 compression scaled the in-plane
  *stiffness* terms instead and left the in-plane / through-thickness
  coupling whole in the zone plies that bound no delamination. With the
  through-thickness strain free, their transverse stiffness was then
  about `0.15·C22 − C23²/C33`: negative for IM7/8552, T700/2510,
  T800S/3900-2B and T800/epoxy, and near zero for the AS4 presets. More
  delaminations could then stiffen the panel (a T700/2510 cross-ply's E11
  knockdown rose from 0.721 to 0.787 from one to four delaminated
  interfaces; it is now 0.777 for each). The zone factors are refitted
  with the corrected zone.
- The optional fibre-break core (elements whose centre is within
  `fiber_break_radius_mm` of any delamination centroid; off in every
  preset) gets both factors: out-of-plane ×0.05 and in-plane
  ×`DAMAGE_FIBER_BREAK_INPLANE_FACTOR` (0.30, not calibrated). The
  in-plane factor multiplies the zone's, `1 − d = (1 − d_zone)(1 − d_core)`:
  the zone's loss (matrix cracks, delaminated plies without lateral
  support) and the broken fibres are separate damage modes, and the fibres
  that are left still have the zone's loss. Until issue #206 it replaced
  the zone's, and a core at 0.30 in a zone at 0.13 was stiffer than its
  surroundings: with a 15 mm radius delamination at every interface of an
  8-ply QI IM7/8552 100 × 60 mm panel (5 mm mesh) an 8 mm core raised the
  CAI knockdown from 0.298 to 0.384; it now lowers it to 0.201. The
  smaller of the two factors would leave such a core without any effect.
  A damage state without delaminations gives its core no position: it is
  then at the panel centre, where an impact with no location lands and
  where the closed-form tiers' finite-width correction puts the hole. Its
  broken fibres are not a
  third, fibre-direction softening in tension: they are the hole below,
  whose radius is at least the core's (issue #164). The impact mapping
  sets the core radius to `fiber_break_eta · √(E − fiber_break_E_threshold)`,
  zero for every preset, so only a damage state that gives
  `fiber_break_radius_mm` (a C-scan file, or a custom material card) has
  one. A core that holds no element centre (at 5 mm, one under 3.5 mm:
  the impact point is a node, 3.54 mm from the nearest centre) softens
  nothing and raises `FiberBreakCoreUnmeshedWarning`, recorded in
  `AnalysisResults.warnings`.
- In tension the broken fibres under the impactor are the closed-form
  tiers' equivalent hole (radius `tai_hole_radius_mm`, see the empirical
  TAI model above: the footprint's hole, or the fibre-break core when
  that is larger), with its
  Whitney-Nuismer point-stress knockdown `k_h` (`wn_d0_mm` = 1 mm, Tan's
  finite-width correction). Below the fibre-damage threshold the hole is
  about 1–4 mm across, below the mesh (2–5 mm elements and the 2.5 mm
  averaging disk); grown by the impact it spans many elements. It is not
  meshed at either size: every element whose footprint overlaps it
  (`fe_mesh.fibre_damage_hole_elements`, all plies) has its disk-averaged
  stress multiplied by `1 / k_h` before the failure check (Tsai-Wu index
  `a c / k_h + b c² / k_h²`; `fe_tier._tai_fibre_damage_notch`). The
  hole thus sits in the strain field of the matrix-cracked zone around it,
  and with the zone removed fe3d returns the closed-form knockdown. The
  two tiers share one fibre-damage size and notch law, and no constant is
  added. Compression has no hole.

The panel is loaded by a prescribed x displacement between rigid,
frictionless platens: `u_x = 0` on every node of the `x = 0` face and
`u_x = ε · Lx` on every node of the `x = Lx` face, with `u_y` and `u_z`
free there. The remaining rigid-body modes are removed by `u_z = 0` on
the mid-surface node layer and `u_y = 0` at one node (on the `x = 0` face,
mid-surface, nearest `y = Ly / 2`). The plies can therefore expand freely
by Poisson in y and through the thickness: an undamaged unidirectional
coupon fails at exactly its ply strength (`Xc / E11`, `Yc / E22`, and in
tension `Xt / E11`, `Yt / E22`), and an undamaged laminate at its CLT
first-ply failure load less the free-edge stresses at `y = 0` and
`y = Ly` (8-ply QI IM7/8552, 150 × 100 mm, 5 mm mesh: 599.3 against
601.3 MPa in compression, 494.5 against 502.5 MPa in tension). For a
laminate and damage symmetric about the mid-plane (the soft zone covers
every ply), the exact solution has `u_z = 0` on the mid-plane, so that
restraint is a symmetry condition and carries no load; an unsymmetric
layup is held flat instead of bending (with an odd number of element
layers the restrained layer is the one half an element below the
mid-plane). The solve is a membrane, pre-buckling state: bending is left
to the closed-form sublaminate growth and panel buckling, which use the
panel `boundary`, and `boundary` does not change these restraints, since
out-of-plane edge supports carry no load in it. Supporting only the
mid-surface lines of the edges and leaving the panel free to bend
changed the knockdowns below by under 1% and made the solves 2–4 times
slower (the ILU-preconditioned Krylov solve no longer converges on a
40-ply coupon), and the bending of fully integrated bricks this thin
would be locked. Until this release `u_z = 0` was held on the whole
`z = 0` face, on the whole loaded faces (`simply_supported`; all four
edge faces for `clamped`) and `u_y = 0` on the whole `y = 0` face; the
edge faces blocked the plies' through-thickness Poisson expansion
(`ν23` = 0.3–0.7), which lowered the undamaged 8-ply QI tension strength
12.6% (439.0 MPa) and made a `[90]_4` coupon fail 3–4% early.
One linear static solve at a reference strain of 5% gives the stress field;
because the response is linear, the load multiplier at which the failure
index first reaches 1 follows analytically (Tsai-Wu: root of a quadratic;
LaRC05: `1/√index`; Puck: `1/index`). If nothing fails up to 5% strain, the
5% state is used.

First-ply failure is evaluated on stress rotated into each ply's material
frame, using LaRC05 (CAI) and Tsai-Wu (TAI). The failure index is averaged
over each element's Gauss points (2 × 2 × 2) and then over a disk of
radius `FPF_AVERAGING_RADIUS_MM` = 2.5 mm in the same through-thickness
layer, each element weighted by the fraction of its area inside the disk
(16 × 16 sample points per element; after Whitney & Nuismer's 1974
average-stress criterion, though here the failure index is averaged,
not the stress), clipped at the panel edges; the averaged index is linear in
the coefficients of the load multiplier, so the analytic scaling above
still holds. A check at single Gauss points has no length scale: the stress
at the re-entrant corners of the zone's footprint is singular, and the
pointwise failure load kept moving as the mesh was refined. Counting
whole elements by their centres instead of weighting them by overlap, the
disk covered only the element and its four neighbours at 2–2.5 mm meshes
and shrank as the mesh was refined. 2.5 mm is within the 1-4 mm
characteristic distances of CFRP notched strength; at the default 5 mm
mesh the disk holds only the element itself, and a damage zone only a few
elements across is under-resolved (see [Limitations](#limitations)). The solver also implements Puck; `BvidAnalysis` does not
expose a criterion choice, and an unknown criterion name raises
`ValueError`.

- Damage-zone elements fail at the strain intact material would (strain
  equivalence; Lemaitre 1992). The criterion sees their effective stress,
  the continuum-damage one that goes with the compliance above: each
  ply-frame component divided by its factor (`σ₂₂ / f`, `τ₁₂ / f`, and
  `σ₁₁ / f` in compression), the out-of-plane tractions as they are. It is
  the in-plane stress the pristine ply would carry at the same in-plane
  strain. Their strength therefore
  drops with their stiffness; with full strengths, a zone spanning most of
  the panel lost its stress concentration and made the panel look stronger.
  In tension the fibre factor is 1, so the zone's
  fibres fail at the intact `Xt`: a `[0]₄` coupon inside the
  zone fails in tension at the load of the intact one, where it carried
  0.15 of it before. Only the matrix-dominated strengths drop.
- The failure stress is the reaction force on the loaded edge at failure
  over the gross section `Ly · h`, so a softened panel is not credited with
  load it cannot carry.

For CAI, the lower of first-ply failure (normalised by an undamaged fe3d
run, see [Knockdown definition](#knockdown-definition-and-cross-tier-comparability)) and the semi-analytical
delamination growth stress governs; `AnalysisResults.notes` says which, in a note that starts
`"fe3d CAI: delamination growth governs"` or `"fe3d CAI: first-ply failure governs"`. Buckling onset is reported in
`AnalysisResults.buckling_eigenvalues` (MPa) but does not set the strength.
It is the lower of whole-panel buckling (a Rayleigh-Ritz solution for
the simply supported `Lx × Ly` rectangle with the full laminate's D,
D16 and D26 included, times the panel boundary factor 1.9 for
`clamped` and 0.5 for `free`; 12.20 MPa on the canonical 200 × 150 mm
8-ply QI IM7/8552 panel, 3.0% below the Navier value 12.58 MPa that
ignores D16 and D26, and equal to Navier on symmetric cross-ply
laminates; for an unsymmetric laminate D is reduced for the
bending-extension coupling to `D* = D − B A⁻¹ B`, issue #210, which takes
a [0₄/90₄] 150 × 100 mm panel from 34.35 to 15.34 N/mm, the coupled
Navier value) and
sublaminate buckling (the clamped ellipse above) at
the interface with the largest delamination area × distance to the farther
laminate surface (`find_critical_interface`), which need not be
`critical_sublaminate`. The closed form replaced a 3D `K_g` eigensolve,
which locked too aggressively on thin laminates at affordable mesh sizes
(issue #129). Whole-panel buckling is left out of the knockdown because CAI
fixtures carry anti-buckling guides; its stress is recorded in
`AnalysisResults.notes`, as is the onset itself, where it occurs (whole
panel or the sublaminate over an interface) and that it comes from the
closed form `semi_analytical` uses (`"fe3d buckling onset ... is from the
closed-form Rayleigh-Ritz kernel semi_analytical uses, not a 3D
eigensolve"`, issue #133).

The linear solve eliminates the constrained DOFs and runs GMRES
preconditioned by an incomplete LU factorisation to a relative residual
of 1e-10, falling back to a direct sparse LU if it does not converge
(`bvidfe.solver.static`). The incomplete LU is not symmetric, so
conjugate gradients, which needs a symmetric preconditioner, is not used:
with it the solve ran 200 CG iterations without converging before GMRES
on every 5 mm panel measured. The fe3d run is refused with
`FE3DSizeError` above 150,000 degrees of freedom (`BVIDFE_FE3D_MAX_DOF`),
which admits an 8-ply 150 × 100 mm panel down to a ~1.7 mm mesh.

Because the response is linear up to first-ply failure, one reference
solve per mesh describes the whole load path. The internal function
`bvidfe.analysis.fe_fields.fe3d_field_history` (not public API; for the
planned load-ramp animation) returns, for the damaged and the undamaged
mesh:

- the reference displacement and the reaction stress σ_ref it carries,
  so the displacement at an applied stress σ is σ / σ_ref times it;
- each element's failure multiplier on that state, at its weakest Gauss
  point and disk-averaged as above.

The element with the smallest averaged multiplier is where first-ply
failure is set. Its first-ply failure, growth stress and knockdowns equal
`BvidAnalysis.run()`'s. `run()` does not call it, and
`AnalysisResults.field_results` stays `None`. The pointwise check fails
first, by 0.1–20% on the test panels; at a 5 mm or coarser mesh it does so
element by element.

### Failure criteria

All three take the ply-frame Voigt stress
`[σ1, σ2, σ3, τ23, τ13, τ12]` (`src/bvidfe/failure/`). Failure is at
index 1.

- **"LaRC05"** (`larc05.py`) is not LaRC05. It is a quadratic,
  Hashin-type index:
  `max((σ1 / X)², (σ2 / Y)² + (τ12 / S12)² + (τ23 / S23)²)`, with
  `X` = Xt or Xc and `Y` = Yt or Yc by the sign of σ1 and σ2. Fibre
  compression is therefore a maximum-stress check on Xc, with no
  fibre-kinking or misalignment analysis; matrix compression uses Yc
  directly, with no fracture-plane search and no friction (normal-stress)
  term; σ3 and τ13 are dropped; and in-situ strengths are not used. It is
  homogeneous of degree 2 in stress.
- **Tsai-Wu** (`tsai_wu.py`, Tsai & Wu 1971) is the full 3D form,
  `Fᵢ σᵢ + Fᵢⱼ σᵢ σⱼ`, with `F11 = 1/(Xt Xc)`, `F1 = 1/Xt − 1/Xc` (and
  likewise for 2 and 3), `F44 = 1/S23²`, `F55 = 1/S13²`, `F66 = 1/S12²`
  and the interaction terms `Fij = −½ √(Fii Fjj)`. Zt, Zc and S13 fall
  back to Yt, Yc and S12 when the material card leaves them unset (every
  preset does).
- **Puck** (`puck.py`) is a simplified Puck & Schürmann (1998)
  inter-fibre-failure check: the action-plane angle is swept in 5° steps
  over ±90°, one pair of inclination parameters (`p+` = 0.30,
  `p−` = 0.25) is used on every plane instead of Puck's interpolation
  between the ⊥∥ and ⊥⊥ values, and `R⊥⊥A = Yc / (2(1 + p−))`. Planes
  with σn ≥ 0 use Puck's mode-A envelope, and every plane with σn < 0
  uses one compressive envelope, with no separate mode-C branch. Fibre
  failure is maximum stress on Xt / Xc. It is homogeneous of degree 1.
  `BvidAnalysis` never selects it.

## Knockdown definition and cross-tier comparability

`AnalysisResults.knockdown` is computed in exactly one place —
`BvidAnalysis.run()` (`src/bvidfe/analysis/bvid.py`):

```python
knockdown = residual_strength_MPa / pristine_strength_MPa
```

**The denominator is identical across all three tiers.**
`_pristine_strength()` is the unnotched laminate strength from classical
lamination theory, by ply-discount last-ply failure
(`bvidfe.failure.laminate_strength`; Daniel & Ishai 2006):

- The laminate is loaded by a uniaxial average stress σₓ.
- A ply whose matrix fails (max stress: σ₂ against Yt/Yc, |τ₁₂| against
  S12) keeps 1% of its E22 and G12, and the load it sheds is redistributed
  at the same applied stress.
- The laminate fails when any ply's fibres fail (σ₁ against Xt/Xc), or when
  every ply has cracked (a [90]ₙ laminate fails at Yt/Yc).

Plies share the laminate strain, so the 0° plies carry most of an axial
load. The thickness-weighted average of the ply strengths used before,
`Σ tᵢ (X·cos²θᵢ + Y·sin²θᵢ) / Σ tᵢ`, credited the off-axis plies with
strength they never reach: it was 1.17–2.85× the NCAMP unnotched strengths
of AS4/8552 and IM7/8552 laminates. Ply-discount matches them within
0.83–1.14 (mean 0.97; `tests/validation/test_unnotched_strength_ncamp.py`):

| Material | Layup | Tension: NCAMP / model (MPa) | Compression: NCAMP / model (MPa) |
| --- | --- | --- | --- |
| AS4/8552 | 25/50/25 | 611 / 699 | 561 / 543 |
| AS4/8552 | 10/80/10 | 439 / 392 | 430 / 357 |
| AS4/8552 | 50/40/10 | 1050 / 1037 | 904 / 830 |
| IM7/8552 | 25/50/25 | 722 / 753 | 600 / 601 |
| IM7/8552 | 10/80/10 | 462 / 415 | 458 / 388 |
| IM7/8552 | 50/40/10 | 1211 / 1237 | 833 / 933 |

Xt for both presets is NCAMP's 0° tension strength derived from the
[0/90] cross-ply tests with the back-out factor, the strength the 0° plies
reach inside a laminate. The unidirectional-coupon value is 6% (AS4/8552)
and 12% (IM7/8552, against the previous generic 2560 MPa) higher, and with
it the 0° plies outlived the ±45 cracking and broke 5–19% above the
measured tension strengths. In the 50/40/10 laminates the 0° plies now
break at Xt after the ±45s crack (0.99–1.02). In the 25/50/25 and 10/80/10
laminates they break as soon as the ±45 plies crack in shear, so S12 sets
the strength: 25/50/25 is 4% (IM7/8552) and 14% (AS4/8552) high, 10/80/10
10% low in tension and 15–17% low in compression. One shear strength
cannot move these in opposite directions.

**The numerator (residual strength) is what differs between tiers:**

| Tier | CAI residual stress | TAI residual stress |
| --- | --- | --- |
| `empirical` | Soutis: `σ₀ / (1 + k_s·(DPA/A_ref)^m)`, `A_ref` = 15,000 mm² | Whitney-Nuismer point stress on a hole that grows with `E / h^1.5` from `tai_notch_fraction` × the footprint width up to that width, finite-width corrected |
| `semi_analytical` | `min(Soutis, σ_growth)` | Delegates to the empirical TAI model (identical to `empirical`; under a lateral compression, β < 0, also `min(…, σ_growth)`, see [Biaxial loading](#biaxial-loading)) |
| `fe3d` | `min(σ_growth, σ₀ × min(1, D/U))` with `D`, `U` = `FPF_LaRC05` on the damaged / undamaged panel | `σ₀ × min(1, D/U)` with `D`, `U` = `FPF_Tsai-Wu` damaged (fibre-damage hole as a notch at the impact site) / undamaged (under a lateral compression, β < 0, also `min(…, σ_growth)`, see [Biaxial loading](#biaxial-loading-fe3d)) |

fe3d's first-ply-failure stress is not the same kind of quantity as σ₀,
so it is normalised by an undamaged fe3d run of the same panel (a second
FE solve). The delamination growth stress is the closed-form far-field
stress of `semi_analytical` and is compared with the normalised first-ply
failure as it is. Until issue #166 it was normalised too
(`σ₀ × min(1, min(σ_growth, D) / U)`), which put fe3d above
`semi_analytical` wherever growth governs, by up to σ₀ / U: 1.001 on
an 8-ply QI IM7/8552 panel, where fibre compression sets both, but 1.17
on AS4/3501-6 QI and 1.57 on a [45/−45/90]s IM7/8552 laminate (10 mm
mesh), whose undamaged LaRC05 first-ply failure is a matrix mode well
below the ply-discount σ₀. The raw stresses, and which channel governs,
are recorded in `AnalysisResults.notes`.

**What this means for users:**

- All three tiers report knockdown on the **same scale** (ratio relative to
  the same pristine baseline), so values are *qualitatively comparable*.
- They are **not** numerically interchangeable: each tier captures
  different failure mechanisms.
    - For **TAI**, `empirical` and `semi_analytical` are mathematically
      identical (at β = 0 and under biaxial tension; under a lateral
      compression `semi_analytical ≤ empirical`); `fe3d` uses the same fibre-damage hole and adds the
      matrix-cracked zone around it, so it falls with energy like the
      closed form and sits 6–11% below it (8-ply QI 150 × 100 mm IM7/8552
      at 5 / 15 / 30 J: 0.329 / 0.240 / 0.150 against 0.353 / 0.264 /
      0.165; see [Limitations](#limitations)).
    - For **CAI**, `semi_analytical ≤ empirical` always (the growth stress
      only lowers the residual). `fe3d`'s first-ply failure is divided by
      its own undamaged first-ply failure (typically below σ₀), but its
      growth stress is not, so where growth governs `fe3d` gives the
      `semi_analytical` growth bound itself.
- For **energy-scaling studies**, prefer `empirical` (Soutis scales with
  DPA). `fe3d` CAI also falls with damage area, through its softened
  damage zone (16-ply QI at 5 / 15 / 30 J: 0.464 / 0.323 / 0.276, see
  [Limitations](#limitations)), whose stiffness also falls with the
  severity of the impact (issue #235); fe3d TAI follows the closed-form TAI, 6–11% below it. Where the delamination growth stress
  governs `semi_analytical`, that tier is flatter in energy: the growth
  stress changes little with delamination size once the sublaminate
  buckles well below it.

<!-- Cross-tier numbers: moved from README.md (issue #175). -->

### Cross-tier numbers and silent fallbacks

fe3d's normalisation by its own undamaged run means an undamaged panel
gives a knockdown of exactly 1.0 in every tier, and fe3d runs its solve
twice. In numbers:

- For **CAI**, `semi_analytical ≤ empirical` always (the growth stress only lowers the residual). `fe3d` divides by its own undamaged strength, which is below σ₀ (8-ply QI IM7/8552, 150×100 mm, 5 mm mesh: 599.3 vs 601.3 MPa in compression, 494.5 vs 753.2 MPa in tension; fe3d is first-ply failure, which CLT puts at 601.3 and 502.5 MPa). Only the first-ply failure is scaled by that ratio: where the delamination growth stress governs, `fe3d` gives the same strength as `semi_analytical`'s growth bound (issue #166).
- For **energy-scaling studies**, prefer `empirical` (Soutis scales with DPA). `fe3d` CAI also falls with damage area, through its softened damage zone (16-ply QI: 0.464/0.323/0.276 at 5/15/30 J, against empirical 0.537/0.401/0.321), whose stiffness also falls with the severity of the impact (issue #235); fe3d TAI follows the closed-form TAI (see [Limitations](#limitations)). The delamination growth stress changes little with delamination size once the sublaminate buckles well below it, so where it governs the knockdown is flatter in energy. On IM7/8552 it governs `semi_analytical` only just above the onset energy, and only on 8-ply 150×100 mm panels: QI from 0.84 to 0.92 J and cross-ply [0/90]2s from 0.79 to 1.3 J (0.709 against empirical 0.732 at 0.9 J). On a 16-ply [0/45/-45/90]s × 2 200×150 mm panel (0.537/0.514/0.451/0.401/0.367 at 5/6/10/15/20 J, the same on every panel that is past its onset), and on 16-ply [0/45/-45/90]4 and 24-ply [0/45/-45/90]6 150×100 mm panels, the Soutis bound governs from the onset energy. On AS4/3501-6, whose toughness is lower, it governs thin panels: 8-ply QI 150×100 mm from the onset to about 7 J (0.598 against empirical 0.636 at 3 J; Soutis at 10 J, 0.489), 8-ply cross-ply [0/90]2s to about 14 J (0.468 against empirical 0.576 at 5 J; Soutis at 15 J, 0.439), and the 16-ply [0/45/-45/90]s × 2 200×150 mm panel at 4 to 6 J (0.555 against 0.576 at 5 J).
- A few silent fallbacks affect interpretation:
    - `fe3d` CAI ignores whole-panel buckling (CAI fixtures carry anti-buckling guides). A slender panel without guides can buckle well below the reported residual; the panel buckling stress is recorded in `AnalysisResults.notes`.
    - DPA is globally capped at 80% of panel area (`src/bvidfe/impact/mapping.py`); above this damage threshold all three tiers saturate. The delaminations are also kept inside the impacted panel; on a 150×100 mm IM7/8552 panel that holds the area at about 11,500 mm² from about 119 J on symmetric quasi-isotropic laminates (with a `UserWarning`), before the cap.

<!-- End of cross-tier numbers moved from README.md. -->

## Residual stiffness

`AnalysisResults` reports in-plane stiffness beside the strength (issue
#114): `pristine_E11_MPa`, `residual_E11_MPa` and `E11_knockdown`, and the
same for `E22` and `G12`. These are the **laminate's** effective membrane
moduli in the panel axes, not the ply's: `E11` along x (the load direction
and the layup's 0° direction), `E22` along y, `G12` the in-plane shear
modulus, i.e. CLT's `Ex`, `Ey`, `Gxy` from the extensional compliance
`h·A⁻¹` (`Laminate.effective_engineering_constants`).

| | `pristine_*` | `residual_E11_MPa`, `E11_knockdown` | `residual_E22` / `G12` |
|---|---|---|---|
| `empirical`, `semi_analytical` | CLT | `None` | `None` |
| `fe3d` | CLT | `pristine_E11_MPa` × damaged / undamaged secant axial modulus | `None` |

**fe3d.** The first-ply failure solve is a linear membrane solve at a
prescribed end strain ε between frictionless platens
(`uniaxial_x_bcs`), and its loaded-edge reaction force `F` (already
computed for the failure stress) gives the whole panel's secant axial
modulus `E_x = F / (Ly·h·ε)` (`fe_tier.axial_secant_modulus`). fe3d runs
that solve on the damaged and on the undamaged mesh, so the ratio of the
two moduli, the E11 knockdown, costs nothing extra; it is applied to the
CLT modulus, as the strength ratio is to the pristine strength. On the
undamaged mesh `E_x` is CLT's `Ex` (62,382 against 62,434 MPa for the 8-ply
QI IM7/8552 panel at 5 mm, 0.08%): the platens leave the Poisson
contraction free and the mid-surface restraint holds the panel flat, as
CLT with no curvature does. `F·Lx·ε` is twice the strain energy, so `E_x`
is the energy-equivalent modulus of the panel, and it lies below the
Voigt-type estimate the issue proposed (the volume average of the damaged
element stiffness under the undamaged strain field), which is an upper
bound. The knockdown is a **panel** property: the same damage in a larger
panel softens it less.

The modulus is in the run's loading sense, because fe3d softens the
damage zone differently in the two: in compression all its in-plane
moduli × the zone's factor (0.16 at 5 J and 0.15 at 15 and 30 J on this
laminate), in tension only its
matrix-dominated terms (the fibres are intact). 8-ply QI IM7/8552,
150×100 mm, 5 mm mesh:

| Energy | DPA (mm²) | E11 knockdown, CAI | E11 knockdown, TAI | strength knockdown, CAI / TAI |
|---|---|---|---|---|
| 5 J | 484 | 0.950 | 0.997 | 0.352 / 0.329 |
| 15 J | 1,453 | 0.831 | 0.990 | 0.274 / 0.240 |
| 30 J | 2,905 | 0.682 | 0.979 | 0.238 / 0.150 |

It is insensitive to the mesh (15 J CAI: 0.831 at 5 mm, 0.822 at
2.5 mm; TAI 0.990 at both), since it integrates the whole field rather
than a peak. fe3d does not compute `E22` or `G12`: each would need two
more solves per run (a y-loaded and a shear load case, the second with
boundary conditions fe3d does not have), about 40% more run time.

**What it does not capture.**

- **No stiffness measurement validates it.** The repository holds no
  measured residual modulus, and the zone's factor was fitted
  to CAI *strength*, where it stands for the zone's lost
  strength as much as its stiffness. Treat the compression E11 knockdown
  as that strength-calibrated model's, and expect it to overstate the
  loss.
- It is the initial (pre-buckling) stiffness of a flat membrane: the
  solve holds the panel flat, so the extra compliance of buckled
  sublaminates after onset, and of panel bending, is not in it.
- The TAI fibre-damage hole is a notch on the stress only, so it does not
  lower the tension modulus.
- **The closed-form tiers report no residual.** They represent the damage
  by a strength equivalent: Soutis' equivalent hole of the DPA, the TAI
  notch, buckled sublaminates. None of these carries a stiffness of the
  damaged material, and with no stiffness data a DPA-based correlation
  would rest on invented constants. Homogenising fe3d's soft inclusion in
  closed form would only restate fe3d's strength-fitted factor in another
  tier, so these tiers report the CLT moduli and leave the residual
  `None`; run `fe3d` for a stiffness estimate.

## Biaxial loading

!!! warning "Experimental, not validated"
    No public biaxial CAI or TAI residual-strength data are known, so
    nothing at `transverse_stress_ratio ≠ 0` is validated. The results are
    verified (limits, symmetries, closed forms) but not checked against
    measurements. Every biaxial run says so in `AnalysisResults.notes`.
    Every tier supports a nonzero ratio (`fe3d` since the third PR of
    issue #115, [below](#biaxial-loading-fe3d)).

**Load path.** `AnalysisConfig.transverse_stress_ratio = β` (default `0.0`,
`−1 ≤ β ≤ 1`) makes the in-plane load a proportional (radial) ray

```
(σx, σy, τxy) = λ · (s, s·β, 0),   s = −1 (loading="compression") or +1 ("tension"),   λ ≥ 0
```

| `loading` | β > 0 | β < 0 |
|---|---|---|
| compression (σx < 0) | biaxial compression | axial compression with lateral tension (e.g. cabin pressure hoop stress on a crown panel in bending) |
| tension (σx > 0) | biaxial tension | axial tension with lateral compression |

σx stays the reference axis. For a load with |σy| > |σx|, rotate the layup
by 90° and swap `Lx_mm` and `Ly_mm`, so that x is the direction of the
larger stress, and use the inverse ratio; `AnalysisConfig` says so when it
rejects |β| > 1. In-plane shear is not in the load. The panel is impacted
unloaded and loaded afterwards; impact under preload is out of scope.

**Definitions.**

- λ0(β), `pristine_strength_MPa`: |σx| at pristine failure along the ray, by
  the same ply-discount last-ply failure as the uniaxial strength (see
  [Knockdown definition](#knockdown-definition-and-cross-tier-comparability)),
  with the load `h·(s, s·β, 0)` on the right-hand side of the CLT solve
  (`unnotched_strength(lam, loading, β)`;
  `unnotched_strength_along(lam, direction)` for any direction, τxy
  included). At β = 0 it is the uniaxial strength bit for bit.
- λd(β), `residual_strength_MPa`: |σx| at damaged failure along the ray,
  from the tier.
- `knockdown = λd / λ0`, the formula of every run. The damaged envelope
  point along the ray is `knockdown ×` the pristine one.
- `pristine_transverse_stress_MPa = s·β·λ0` and
  `residual_transverse_stress_MPa = s·β·λd`: the signed σy at failure.
- `biaxial_interaction_factor = λd(β) / λd(0)`: how the lateral stress
  changes the damaged axial strength against the uniaxial CAI or TAI value
  of the same damage (1 = no effect, below 1 = the lateral stress costs
  strength). λd(0) is a second closed-form evaluation in the same run
  (for `semi_analytical` a second growth solve; for `fe3d` it comes from
  the run's own x solves, at no extra solve).

The three new fields are `None` at β = 0, and a β = 0 run gives the same
results, notes and warnings as a config without the field
(`tests/test_biaxial_bit_identity.py`). The issue's
"interaction index" (0 safe, 1 on the envelope) needs an applied stress,
which the config does not hold, so it is not computed.

**Pristine envelope.** 8-ply QI [0/45/−45/90]s IM7/8552 (0.152 mm plies),
|σx| at last-ply failure (MPa):

| β | −1 | −0.5 | −0.25 | 0 | +0.25 | +0.5 | +1 |
|---|---|---|---|---|---|---|---|
| compression | 411.6 | 511.8 | 560.5 | 601.3 | 648.5 | 703.8 | 848.3 |
| tension | 411.6 | 645.3 | 692.9 | 753.2 | 886.0 | 889.6 | 580.8 (every ply cracked) |

β = −1 is pure shear on the ±45° planes, so QI loses 31% (compression) or
45% (tension) of its uniaxial strength. The envelope moves far more than
the damage does. A cross-ply [0/90]2s laminate in compression stays within
822–848 MPa over the range, its 0° fibres governing.

**Empirical CAI: homothetic.** The Soutis knockdown is a power law of the
damage area, not a hole model, so there is nothing in it to generalise; it
is taken as independent of β: `residual = kd_Soutis · λ0(β)`, so the
knockdown is the uniaxial one and `biaxial_interaction_factor =
λ0(β)/λ0(0)`. This is an assumption with no data behind it, and the
mechanisms point both ways: an equivalent open hole of the damage size
would give factors of 0.78–1.41 at β = ±1 (Kirsch, R = 20 mm), while
sublaminate buckling under biaxial compression lowers the strength.

**Empirical TAI: Lekhnitskii point stress.** The fibre-damage hole keeps
its uniaxial Whitney-Nuismer point-stress criterion on the axial stress at
the characteristic point (0, R + d0), and adds the far-field σy term there
from the exact orthotropic hole field (Lekhnitskii 1968; Kirsch for an
in-plane isotropic laminate; `bvidfe.failure.lekhnitskii`):

```
kd(β) = kd_WN × Tan finite-width factor × F(β),   F(β) = σx(0, R+d0; 1, 0) / σx(0, R+d0; 1, β)
```

F(0) = 1 exactly, so β = 0 is the uniaxial model. At the net-section edge
the field gives `σx(0, R)/σx∞ = 1 + n − k·β` (`k = √(Ex/Ey)`, `1 + n =`
`lekhnitskii_kt_infinity`), and for QI its exact `1/σx(0, R+d0)` is the
Konish-Whitney knockdown the TAI model uses. At the smallest holes (1–4 mm
across, below the fibre-damage threshold) F stays within about 5% of 1
(d0 = 1 mm). A hole grown by the impact tends to the open hole's factors,
`3 / (3 − β)` on a quasi-isotropic laminate, 0.75 at β = −1 and 1.5 at +1:

| Laminate | R (mm) | F(−1) | F(−0.5) | F(+0.5) | F(+1) |
|---|---|---|---|---|---|
| QI8 | 0.75 | 1.037 | 1.018 | 0.982 | 0.965 |
| QI8 | 2.0 | 0.953 | 0.976 | 1.025 | 1.051 |
| QI8 | 10 | 0.800 | 0.889 | 1.143 | 1.335 |
| QI8 | 25 | 0.770 | 0.870 | 1.176 | 1.426 |
| [0/90]2s | 0.75 | 1.007 | 1.004 | 0.996 | 0.993 |
| [0/90]2s | 10 | 0.885 | 0.939 | 1.070 | 1.150 |
| [0]8 | 0.75 | 1.061 | 1.029 | 0.972 | 0.946 |

Its effect changes sign near R = d0/(√3 − 1) ≈ 1.4 mm for QI: by Kirsch the
σy-induced σx at radius r is `σy (R²/r² − 3R⁴/r⁴)/2`, positive for r > √3·R.
Tan's finite-width correction stays the uniaxial one. Not modelled:
failure at the θ = 0 points of the hole (the y-direction concentration)
and matrix modes at the hole. A full envelope check on the characteristic
circle (BJSFM style) was rejected: at β = 0 it does not reduce to the
calibrated uniaxial model (QI 0.815 against 0.875; cross-ply 0.51 against
0.895).

**Example.** 8-ply QI IM7/8552, 150 × 100 mm, 15 J (16 mm hemisphere,
5.5 kg; damage area 1,453 mm²), `tier="empirical"`. At 15 J on 1.2 mm the
TAI hole is cut to the footprint width (`E / h^1.5` = 11.2, above the
tested range), so F is the large-hole one:

| β | CAI pristine (MPa) | CAI knockdown | CAI interaction factor | TAI pristine (MPa) | TAI knockdown | TAI interaction factor |
|---|---|---|---|---|---|---|
| −1 | 411.6 | 0.401 | 0.685 | 411.6 | 0.203 | 0.421 |
| −0.5 | 511.8 | 0.401 | 0.851 | 645.3 | 0.230 | 0.746 |
| 0 | 601.3 | 0.401 | — | 753.2 | 0.264 | — |
| +0.5 | 703.8 | 0.401 | 1.170 | 889.6 | 0.310 | 1.388 |
| +1 | 848.3 | 0.401 | 1.411 | 580.8 | 0.376 | 1.098 |

<a id="biaxial-loading-semi_analytical"></a>
**semi_analytical: the film's biaxial prestress.** The delaminated
sublaminate (the film) takes the laminate's strain `ε = a*·(s, s·β, 0)`
(`a* = h A⁻¹`). Per MPa of |σx| its compressive stresses (x, y, shear) are

```text
σf = −A_sub · a* · (s, s·β, 0) / h_sub
```

the film stress of the uniaxial model at β = 0. It turns with the panel
axes as a tensor, so turning the layup, the ellipses and the load together
changes no result. (Until issue #209 the y-stress was that of the applied
σy alone, the shear was left out, and an equibiaxially compressed 8-ply QI
panel grew at 260 instead of 322 MPa when it was turned by 90°.) For a
film with the laminate's own stiffness per unit thickness (an isotropic
ply, or [0/90] in [0/90]2s) `A_sub a* = h_sub I` and the film stress is
the laminate stress exactly. The components enter, as the uniform
prestress `N n` with `n` the unit film load in the ellipse's frame, the
geometric stiffness of the clamped-ellipse onset Ritz and the prestress
of the post-buckled film (`_PostbuckledFilm`), whose von Kármán energy
above already takes a general `n`. The 2D blister of Chai & Babcock
(1985) is their model of elliptic delaminations under biaxial load, so
nothing 1D is extrapolated. The film fields of `SublaminateGrowth` are
along the panel axis the film is more compressed along
(`film_stress_axis`), with `film_stress_ratio` the compression along the
other axis and `film_shear_ratio` the shear over it; `growth_stress_MPa` is
|σx| at growth. A film in tension along both axes is taken not to buckle
(`inf`); shear that would still compress it along a diagonal is left out.

- **CAI**: `min(kd_Soutis · λ0(β), σ_growth(β))`, the homothetic Soutis
  bound of the empirical tier and the biaxial growth stress, so
  `semi_analytical ≤ empirical` at every β.
- **TAI**: `min(fibre_damage_tai(…, β), σ_growth(β))` (D10 of the
  design). Under biaxial tension (β > 0) every film is in tension and
  the result is the empirical tier's. Under lateral compression (β < 0) a
  film can buckle across the load and grow; `critical_sublaminate` and
  `buckling_eigenvalues` are then filled in for TAI too.
- **Whole-panel buckling** along the ray (`panel_buckling_load(…,
  loading=, transverse_stress_ratio=)`, the simply supported Ritz with
  both axes in the geometric stiffness, times the uniaxial panel
  boundary factor) is in the note, not in the residual.

Lateral film compression lowers the onset and the growth load and
lateral film tension raises them, at a fixed axial film stress. At the
laminate level a lateral **tension** also raises the film's **axial**
compression by Poisson's effect (the laminate contracts along x, and a
0° surface ply takes 28% more axial stress at β = −1 in QI8), so on a
quasi-isotropic laminate the growth stress can fall under lateral
tension (8-ply QI, 5 J: 364.6 MPa at β = 0, 336.6 at −0.5, 307.4 at −1,
where interface 6, a single 0° ply, takes over from interface 5). There
the pristine strength falls more (to 411.6 MPa at β = −1), so the Soutis
bound governs. Under biaxial compression the pristine strength rises
(848.3 MPa at β = 1) while the growth stress hardly does (391.9 MPa at
0.5, 367.4 at 1), so at β = 1 growth governs and the knockdown falls.

Knockdowns, 150 × 100 mm IM7/8552 panels (0.152 mm plies, 16 mm
hemisphere, 5.5 kg); in bold where growth governs, with the empirical
value in brackets:

| Laminate, energy | Loading | β = −1 | −0.5 | 0 | +0.5 | +1 |
|---|---|---|---|---|---|---|
| 8-ply QI, 5 J | CAI | 0.537 | 0.537 | 0.537 | 0.537 | **0.433** (0.537) |
| 8-ply QI, 10 J | CAI | 0.451 | 0.451 | 0.451 | 0.451 | **0.396** (0.451) |
| [0/90]2s, 5 J | CAI | 0.537 | 0.537 | 0.537 | 0.537 | **0.484** (0.537) |
| [0/90]2s, 10 J | CAI | 0.451 | 0.451 | 0.451 | 0.451 | 0.451 |
| 8-ply QI, 5 J | TAI | 0.278 | 0.311 | 0.353 | 0.409 | 0.486 |
| 8-ply QI, 10 J | TAI | 0.235 | 0.265 | 0.304 | 0.355 | 0.428 |
| [0/90]2s, 5 J | TAI | 0.217 | 0.232 | 0.250 | 0.270 | 0.294 |
| [0/90]2s, 10 J | TAI | 0.169 | 0.182 | 0.196 | 0.213 | 0.234 |

In tension the hole grown by these impacts governs every case: the film
that would grow first, the cross-ply's [0/90] film at interface 1 under
lateral compression, does so at 583.1 MPa (β = −1, 10 J), where the hole
leaves 0.169 of the pristine strength. With the hole kept at 5% of the
footprint width (the model until issue #229) growth governs these two
cross-ply cases at β = −1 (0.822 and 0.709), and it still can below the
fibre-damage threshold:
a 16-ply [0/45/−45/90]4 T800S/3900-2B panel at 10 J and β = −1 gives
0.967 against 0.983 for `empirical`. The quasi-isotropic films grow far
above the hole model (2,633 MPa at β = −1, 10 J, against λ0 = 411.6 MPa).

**Interface search.** The uniaxial lower bound, the strip's growth stress
at the same buckling stress and flat-film strain energy, holds under a
biaxial load too: on 720 films (five layups, 3–20 J, six load rays) the
growth stress was 1.0001 times the bound or more. (With the strip's
uniaxial modulus instead of the strain energy it did not.) An interface is
skipped when that bound or its buckling onset is above the lowest growth
stress found. The others are solved in full, not stopped at the
lowest stress found as at β = 0, so the result is the minimum over every interface exactly, checked on
8-ply QI, [0/90]2s and 16-ply QI panels at 5, 10 and 20 J, both
loadings, β = −1, −0.5, −0.05, 0.5 and 1
(`tests/analysis/test_biaxial_semi_analytical.py`, slow). A biaxial `semi_analytical` CAI run, which also solves the uniaxial
growth for `biaxial_interaction_factor`, takes about twice as long as a
uniaxial one: 0.5–3.4 s at β = 1 against 0.1–2.0 s at β = 0 on 8- to 32-ply
panels at 5–40 J (single-threaded). A TAI run with lateral compression takes
0.1–2 s (the uniaxial TAI has no growth search); under biaxial tension
nothing is solved.

**Post-buckling fold.** The post-buckled branch can end at a fold, where
the film snaps to another buckle pattern, at any load ratio: on the 8-ply
QI panel at 10 J, β = 0, the film at interface 5 snaps at 8.6 times onset
and grows at 13.5. The solver locates the fold to 10⁻⁴ of the buckling
load, follows the energy downhill to the next minimum and continues from
there. If `G` passes `G_c` in the jump, the growth stress is the load of
the snap.

<a id="biaxial-loading-fe3d"></a>
**fe3d: two basis solves superposed.** Basis X is the uniaxial solve
(`uniaxial_x_bcs`: x platens, y faces free, `u_z = 0` on the mid-surface
layer). Basis Y (`transverse_platen_bcs`) holds `u_y = 0` on the y_min
face and `u_y = ε·Ly` on the y_max face (rigid, frictionless platens),
`u_x = 0` on both x faces and `u_z = 0` on the mid-surface layer; the two
pairs of platens leave no rigid-body mode, so no single node is
restrained. The solve is linear, so `u = u_X + b·u_Y` is an exact elastic
state in which the y faces carry `b` times basis Y's platen traction: the
ply-wise σy of a laminate under a lateral strain, which a uniform traction
through the thickness would not be (it would add load-introduction
stresses at the y edges). `b` comes from the face reactions (`F_Xx`,
`F_Xy` of X; `F_Yx`, `F_Yy` of Y; signed, on the x_max and y_max faces),
so that the face-averaged stresses are on the ray:

```text
b  = (β F_Xx/A_x − F_Xy/A_y) / (F_Yy/A_y − β F_Yx/A_x),   A_x = Ly·h,  A_y = Lx·h
σx = (F_Xx + b F_Yx)/A_x,    σy = (F_Xy + b F_Yy)/A_y = β σx
```

`F_Xy`, the free face's force, is zero to the solver tolerance; keeping it
makes the ratio exact to round-off. The denominator is about
`ε (Q22 − β Q12)` of the laminate, far from zero for |β| ≤ 1. The ratio
holds on average over each face; near the softened damage zone the local
ratio differs, by design. At β = 0 nothing of this runs: the one uniaxial
solve per mesh is today's, bit for bit, and no transverse solve is made.

- **First-ply failure** is scaled along the ray from the superposed
  reference state with the same analytic scaling as the uniaxial solve
  (Tsai-Wu quadratic, LaRC05 degree 2, Puck degree 1), which holds
  because the path is proportional and the solve linear; the failure
  stress is `c·|σx|`. As at β = 0, the damaged over the undamaged panel's
  first-ply failure scales λ0(β).
- **CAI**: `min(σ_growth(β), λ0(β)·min(1, D/U))`, where `σ_growth(β)` is
  `semi_analytical`'s biaxial growth stress (the same call, so the same
  value and `critical_sublaminate`).
- **TAI**: `λ0(β)·min(1, D/U)` with the fibre-damage notch `1/(k_h·F(β))`,
  the empirical tier's Lekhnitskii factor on the hole's knockdown (no new
  constant); under lateral compression (β < 0) also `min(…, σ_growth(β))`,
  as in `semi_analytical`, and `critical_sublaminate` is then filled in.
- The damage zone is softened for the sense of σx (`loading`) alone, as in
  the uniaxial model, so the solve stays linear and β = 0 unchanged (D9 of
  the design); see Limitations. `E11_knockdown` is basis X's, the
  uniaxial secant modulus. Buckling onset (notes and
  `buckling_eigenvalues` only) uses the biaxial `panel_buckling_load` and
  sublaminate kernel of `semi_analytical`.
- **Cost.** A β ≠ 0 run solves four systems instead of two (X and Y of the
  damaged and the undamaged mesh); the uniaxial residual of
  `biaxial_interaction_factor` reuses the x solves. On the 8-ply QI
  150 × 100 mm panel at 5 mm (17,577 DOFs, single-threaded): 3.3 s at
  β = 0 against 7.1 s at β = −1 in compression (with the biaxial growth
  search) and 2.9 against 6.0 s in tension; at 2.5 mm 18 s against 37 s.
  The basis solves do not depend on β, so `sweep_transverse_ratios` keeps
  them for the whole sweep (`fe_tier.fe3d_basis_cache`): five ratios cost
  four solves and two mesh builds (14 s in compression at 5 mm), not 18
  solves and 10 meshes.

Undamaged first-ply failure against plane-stress CLT first-ply failure
with the same criterion along the ray (60 × 40 mm, 5 mm mesh):
unidirectional [0]4 and [90]4 panels agree to 1e-6 (the uniform state
satisfies every boundary condition of both solves), [0/90]s to 0.03%. A
quasi-isotropic panel is below CLT by the free-edge stresses of basis X:

| 8-ply QI | β = −1 | −0.5 | 0 | +0.5 | +1 |
|---|---|---|---|---|---|
| compression (LaRC05) | −2.9% | −4.5% | −0.4% | −0.7% | −2.3% |
| tension (Tsai-Wu) | −0.8% | −1.1% | −1.7% | −2.9% | −8.1% |

The D/U normalisation cancels most of it. Knockdowns of the 8-ply QI
IM7/8552 panel, 150 × 100 mm, 10 J (16 mm hemisphere, 5.5 kg), fe3d at
5 mm (`tests/analysis/test_fe3d_biaxial.py`, slow), with the interaction
factor in brackets:

| Loading, tier | β = −1 | −0.5 | 0 | +0.5 | +1 |
|---|---|---|---|---|---|
| CAI, `fe3d` | 0.331 (0.779) | 0.324 (0.948) | 0.291 | 0.278 (1.119) | 0.187 (0.906) |
| CAI, `semi_analytical` | 0.451 | 0.451 | 0.451 | 0.451 | 0.396 |
| CAI, `empirical` | 0.451 | 0.451 | 0.451 | 0.451 | 0.451 |
| TAI, `fe3d` | 0.213 (0.419) | 0.241 (0.742) | 0.278 | 0.336 (1.427) | 0.437 (1.213) |
| TAI, `semi_analytical` and `empirical` | 0.235 | 0.265 | 0.304 | 0.355 | 0.428 |
| TAI, `fe3d`, hole at its smallest | 0.771 (0.551) | 0.764 (0.856) | 0.764 | 0.781 (1.207) | 0.833 (0.840) |
| TAI, closed form, hole at its smallest | 0.844 | 0.833 | 0.822 | 0.811 | 0.801 |

The last two rows are with the TAI hole kept at 5% of the footprint
width (`tai_hole_slope_mm` = 0), the model until issue #229: at 10 J on
1.2 mm the preset's hole is cut to the footprint width (`E / h^1.5` =
7.5, above the tested range).

First-ply failure governs fe3d on this panel at every β (in tension its
films grow far above, 2,633 MPa at β = −1). On the [0/90]2s panel at 10 J
in tension at β = −1 the grown hole governs both tiers (fe3d at 10 mm
0.159, `semi_analytical` 0.169); with the hole at its smallest growth
governs (583.1 MPa at interface 1) and both give the same 0.709. At
2.5 mm the fe3d knockdowns at β = −1 and +1 are 0.353 and 0.217 (CAI),
0.215 and 0.484 (TAI; 0.769 and 0.921 with the smallest hole): halving
the mesh moves them by up to 16%, against up to 4% for the uniaxial one,
since the 10 J damage zone is only a few elements across at 5 mm (see
[3D FE tier](#3d-fe-tier)).

**Verification** (in the tests): β = 0 bit-identity in all three tiers and
both load senses (and, in `semi_analytical`, that no biaxial code runs); continuity at β = ±1e−9; `unnotched_strength_along(lam,
(±1, 0, 0))` equal to the uniaxial strength for every preset; the 90°
rotation symmetry (λ0 along (s, sβ) of a layup equals λ0 along (sβ, s) of
the layup turned by 90°, and the equibiaxial strength does not change when
the layup turns); the hole field's uniaxial Kt, Kirsch for QI, the closed
form `1 + n − kβ`, a traction-free hole and the far field at 100 R. For
`semi_analytical`: the isotropic clamped circle under equibiaxial
compression (`j₁,₁² D/R²`, through the whole laminate path) and its
exact axisymmetric blister at the growth stress (`G = G_c` to 0.2%), the
isotropic ellipse's equibiaxial onset independent of its orientation and
between the Rayleigh-quotient bounds, the isotropic simply supported
square (`2π²D/a²` equibiaxial, half the uniaxial value) and the biaxial
Navier value for a cross-ply panel (minimiser inside the m, n range),
monotone lateral-tension stabilisation of the film, `inf` for a film in
tension along both axes, the 90° rotation of the load and the ellipse, an
equibiaxially compressed quasi-isotropic panel turned by any angle,
continuity at β = ±1e−9, the pruned search against the full minimum,
pinned knockdowns, and `semi_analytical ≤ empirical` on a β grid
(`tests/test_cross_tier_consistency.py`). For `fe3d`: β = 0 bit-identity
with one solve per mesh and β ≠ 0 with two (a counted
`solve_linear_static`), the achieved face-averaged σy/σx (to 1e−8, from
the combined displacement), the undamaged CLT comparison above, an
undamaged knockdown of exactly 1, the TAI notch `1/(k_h·F(β))`, the growth
stress and interface of `semi_analytical` in compression and in tension
with lateral compression, the 90° rotation symmetry on a square panel
(undamaged to 0.2%, damaged knockdown to 2%: the two basis solves' edges
are not each other's rotation), continuity at β = ±1e−9, the
`transverse_platen_bcs` DOF sets and rigid-body modes, and a sweep whose
rows equal the runs one by one with four solves for five ratios.

**Limitations.**

- **Unvalidated.** Only the pristine envelope can be checked against data
  (WWFE-I, Soden, Hinton & Kaddour 2002, has a QI σy–σx envelope); that
  check, which needs WWFE-I's lamina card, is a follow-up and checks λ0
  only, not the knockdown.
- **All plies cracked under biaxial tension.** The pristine envelope keeps
  the uniaxial rule that a laminate whose plies have all cracked fails at
  that load. It is right for uniaxial [90]n and [±45]s (no fibre path) but
  conservative under biaxial tension, where a fibre network could carry
  on: equibiaxial tension of QI8 stops at 580.8 MPa, below its β = 0.5
  strength, against about 1,120 MPa (Xt/2) if the fibres kept the load. A
  continuation to fibre failure needs a stability check on the discounted
  laminate (it would otherwise give [90]4 and [±45]s mechanism strengths),
  which is a separate physics change. Tension knockdowns at β > 0 are
  relative to this conservative pristine strength.
- **Homothetic empirical CAI** (above): could be wrong in either direction
  by tens of percent.
- **Max-stress plies**: no σ1–σ2 interaction, and fibre compression is
  maximum stress on Xc, so the lateral stress does not change the kinking
  strength (Budiansky & Fleck 1993 would make it depend on the transverse
  stress).
- The TAI factor neglects the `A16`/`A26` coupling of unbalanced layups
  (as `lekhnitskii_kt_infinity` does) and keeps the uniaxial finite-width
  correction.
- **semi_analytical growth** keeps an elliptical front and the fixed thin-film mode mix, as uniaxially; the uniaxial
  growth channel is itself effectively unvalidated. The first-growth
  stress is reported along the same load ray, with no biaxial test behind
  it. The whole-panel
  buckling in the note keeps the uniaxial clamped and free panel factors,
  and a free edge that carries σy is not free.
- **fe3d damage zone by the sense of σx.** The zone is softened as for
  compression (the whole in-plane stiffness) or tension (the
  matrix-dominated terms only, the fibres intact) by `loading` alone.
  Softening each ply by the sign of its own fibre strain would change β = 0
  results (90° plies have tensile fibre strain under uniaxial compression)
  and make the solve nonlinear. Under axial tension with lateral
  compression this keeps the intact fibre stiffness and strength of 90°
  plies whose fibres are compressed, which is unconservative.
- **fe3d ratio on average.** The ratio is that of the face-averaged
  reactions; near the damage zone the local ratio differs. Free-edge
  stresses of basis X lower the undamaged first-ply failure of a
  quasi-isotropic panel by up to 8% (tension, β = 1) against CLT, mostly
  cancelled by D/U. fe3d does not report a transverse modulus (basis Y
  could give one; a follow-up).

## Limitations

- **Static strength only.** BVID-FE predicts the strength under one
  monotonic loading after the impact. It has no fatigue model: it gives no
  life, no growth of the damage under cyclic loading and no strength after
  cycling, and its static strengths are not allowables for cyclic loading.
- **The presets are aerospace prepregs.** A laminate of another process or
  matrix (hand lay-up, infusion, a toughened or nano-modified resin) needs
  its own card: its ply stiffnesses and strengths, `G_Ic` and `G_IIc`,
  and a measured undamaged strength to check the card against. A tougher
  matrix enters the model through `G_IIc` (a smaller damage area and a
  later onset) and the growth toughness, and through nothing else. Where
  it also raises the compression strength of the laminate, that has to be
  in the card: in one study of nano-modified matrices the CAI strength
  rose by 18% with 12% less damage area, where the area alone gives 1 to
  3% here (`validation/README.md`, *Looked at and not used*). The response
  to `G_IIc` itself is checked on NASA's seven resins on IM7 fibre, with
  nothing fitted: the CAI strength is within 6.2% on average, and the two
  toughest resins (2.5 and 2.9 times IM7/8552's `G_IIc`) are
  under-predicted by 10 and 25% (`validation/README.md`, *Matrix
  toughness*).
- **Impacts past `E / h^1.5` = 4.8 J/mm^1.5 are outside the compression
  coupons the strength is checked against** (406 of 407 are within it;
  the one at 7.8 is predicted 24% too weak). The closed-form compression
  strength follows from the delaminations alone, without the fibre
  failure and perforation of such impacts, and a run notes "Severe
  impact"; fe3d holds its damage-zone factor at that severity and says so.
- **A measured damage state should come from an ultrasonic C-scan**: the
  strength constants are fitted with ultrasonic projected areas, and an
  area from single-sided thermography can be smaller
  (`docs/cscan_schema.md`, *Which inspection method*).
- `soutis_k_s` is calibrated on measured CAI data of the 8552 matrix (see
  `validation/README.md`): 5.5 for AS4/8552, on NCAMP's and González et al.'s
  coupons at measured damage areas, and the default 4.8, which rests on Lovejoy
  & Scotti's IM7/8552 ones. While one value served both, fitted on
  either dataset alone it predicted the other within 6.3–9.0%, so expect
  errors of that order on a new material or layup. The default
  `olsson_alpha` (0.0765) is fitted to Lovejoy & Scotti's C-scan areas, the
  AS4/8552 value (0.054) to Falcó et al.'s and González et al.'s, the
  AS4/3501-6 value (0.0393) to Poe's, Portanova's and Demuts' areas, the
  T800S/3900-2B value (0.0605) and the impactor shape and diameter factors
  to Hasebe et al.'s, and `dent_beta` and `dent_gamma` to both datasets'
  measured dents. The other calibration constants (`soutis_m`,
  `wn_d0_mm`, the impactor mass factor, the impact and whole-panel buckling boundary factors, the mixed-mode phase angle and B-K exponent, and the
  fe3d out-of-plane and fibre-break factors) are uncalibrated defaults
  chosen for typical CFRP systems. Precise values need calibration against
  material-specific coupon test data before use in certification.
- **Material presets.** AS4/8552 and T800S/3900-2B cite their sources in
  `src/bvidfe/core/material.py`; IM7/8552 cites NCAMP for Xt only and
  calls the rest generic values. AS4/3501-6 cites NASA for its
  interlaminar toughness (Reeder et al. 2002: 0.082 and 0.555 N/mm; issue
  #231) and its `olsson_alpha` is fitted to 22 measured damage areas; its
  elastic constants and strengths are generic. T700/2510 and T800/epoxy
  have no cited source.
- Validation covers CAI, and TAI on two materials (M21/T800S at one
  condition, and AS4/3501-6), and fe3d is not run on the measured datasets
  in CI. With the C-scan areas it is within 7.5% on average on a
  laboratory left out of the fit of its damage-zone factor, and with the
  predicted damage 2 to 16% off per CAI dataset, `validation/README.md`. On
  the TAI dataset it is partly fitted to it is 3.5% off; see the
  fe3d TAI item below.
- **The buckled film has no contact with the substrate.** Many governing
  films buckle with a lobe into it, and contact would raise their growth
  stress, by up to about 14% on the films studied: the model is
  conservative there. It changes no validated result, since the Soutis
  bound governs every measured coupon. See
  [No contact with the substrate](#semi-analytical-tier).
- **Biaxial loading (`transverse_stress_ratio ≠ 0`) is experimental and
  not validated**: no biaxial residual-strength data are known.
  Every tier supports it; the
  empirical CAI knockdown is assumed independent of the ratio, its TAI
  adds the Lekhnitskii far-field σy term at the characteristic point,
  `semi_analytical` puts the film stress of the biaxial strain into the
  sublaminate buckling and growth, `fe3d` superposes two
  basis solves and softens its damage zone for the sense of σx alone, and
  the pristine
  envelope ends, conservatively,
  when every ply has cracked under biaxial tension (equibiaxial QI8:
  580.8 MPa against about 1,120 MPa for the fibres). See
  [Biaxial loading](#biaxial-loading).
- **The TAI model is calibrated on one material** (issue #229). The
  growth of the fibre-damage hole with `E / h^1.5` is fitted to
  Portanova's AS4/3501-6 coupons (4.3% in-sample; 4.9% on a thickness
  left out, 9.7% on a dent level left out), and the smallest hole to one
  condition on M21/T800S (Körbelin et al. 2020). What is not covered:
  - **Other materials.** The threshold at which fibres start to break
    differs by material: AS4/3501-6 0.85, M21/T800S 2.9 or more. AS4/8552,
    IM7/8552, T700/2510 and T800/epoxy have no tension-after-impact data
    and take 0.85, which is cautious for a tougher material and not
    measured for any of them.
  - **An independent series is still over-predicted:** Symons' T300/914
    cross-ply coupons by 69% (212% before). Their fibres break below the
    AS4/3501-6 threshold.
  - **Above `E / h^1.5` = 4.8**, the largest tested, the hole is
    extrapolated up to the footprint width, and the notes say so. A
    perforated laminate keeps more strength than that.
  - **A damage state without an impact energy or a dent** keeps the
    smallest hole, which over-predicts the strength when fibres are
    broken. The notes and the nonconformance report say so.
  - **The dent itself.** The hole of a given damage state follows its
    measured dent. A predicted dent is not used for this: with an impact
    energy the hole follows the energy. Past the fibre-failure knee the
    predicted dent is fitted for two materials only and is a lower bound
    for the others (see the dent depth below).
  - **Also untested:** impact at elevated temperature (Körbelin et al.'s
    coupons impacted at 80 °C lost 0.19 instead of 0.11), sharper
    impactors, and the smallest holes, which lie within a few `d₀` of the
    edge, where the point-stress strength is sensitive to `d₀`.

  See [Empirical tier](#empirical-tier).
- **The CAI delamination-growth channel is unvalidated.**
  Soutis governs every coupon of the two gated measured datasets and,
  with the 2D blister energy release rate, of Hasebe et al.'s set too.
  With the straight-sided strip, growth governed 176 of Hasebe et al.'s
  343 coupons and raised the error (28.6% against 23.9% on those
  coupons); see [Semi-analytical tier](#semi-analytical-tier).
- **A delamination may start to grow well below the residual strength.**
  The knockdown does not show it; `AnalysisResults.first_growth_stress_MPa`
  does. That stress is itself 1.45 times the measured one on 18 planted
  delaminations (1.14 to 1.87 times), and no test on impact damage checks
  it. See [First growth](#first-growth-of-a-delamination).
- **The dent depth is an empirical fit with a factor-of-1.7 scatter, and
  past the fibre-failure knee it is measured for two materials only.**
  `dent_beta` and `dent_gamma` are fitted to two datasets (IM7/8552 and
  T800S/3900-2B; median predicted / measured 1.01 and 0.94), the shape
  factors to Hasebe et al. alone, and the impactor diameter is not in the
  law (step 3 of the [impact mapping](#impact-to-damage-mapping)). Past a
  knee of the impact severity `E / h^1.5` the dent deepens several-fold:
  the second regime is fitted to one AS4/8552 study (1.5× typically) and
  carried to AS4/3501-6 on nominal dents. For every other material, and
  for conical and flat-ended impactors, the dent past the knee is a lower
  bound and is reported as one (`AnalysisResults.dent_basis`): do not
  read it as proof that the damage is barely visible. The knee also moves
  with ply clustering, the support and the impactor, which the law does
  not see. It is the as-measured dent, before relaxation; no tier uses a
  predicted dent.
- **"LaRC05" is a quadratic Hashin-type index**, not LaRC05: no
  fibre-kinking analysis (fibre compression is maximum stress on Xc), no
  matrix fracture-plane search or friction term, no in-situ strengths,
  and σ₃ and τ₁₃ do not enter (see [Failure criteria](#failure-criteria)).
  It is used for fe3d CAI first-ply failure only.
- The `fe3d` tier uses component-wise stiffness reduction (out-of-plane at
  delaminated interfaces, in-plane over the damage zone) instead of true
  cohesive surfaces with bilinear traction-separation laws and a continuum
  damage model. Cohesive surfaces are deferred to a future release. The
  damage-zone in-plane factor is uniform over the footprint. It follows the
  severity of the impact (issue #235), `0.19 (S / 2.5)^−0.4`, `S = E /
  h^1.5`, fitted at the measured damage areas of 33 CAI coupons from five
  sources (`validation/fe3d_zone/`), the delaminations kept inside the
  ASTM D7136 impact window:
  - **How good it is:** at the measured areas fe3d is 6.5% off on average
    over the five sources, and 7.5% on a source left out of the fit; the best
    single factor gives 12.8% that way, and the former ones 14.3% (0.21 for
    AS4/8552 and 0.13 for the others). The factor falls with the energy
    within each source that varied it.
  - **Where it fails:** Lovejoy & Scotti's IM7/8552 coupons, the most severe
    impacts but for one, want 0.12–0.16 where the rule gives 0.16–0.17. fe3d is
    12% too strong on them at their measured areas and 16% from the impact
    energy (22% on the quasi-isotropic laminate).
  - **From the impact energy** the errors of the predicted area come on top:
    2.4% on NCAMP, 7.4% on Portanova, 8.9% on Sun & Hallett, 11.6% on Rhead,
    6.0% on González (12.2% before the area law saw
    [thick layers](#impact-to-damage-mapping)) and 15.5% on Lovejoy & Scotti.
    Sun & Hallett's laminate with plies in pairs, at the limit of that rule,
    comes out 12% too strong.
  - **Without an impact energy** the factor is 0.19 whatever the damage:
    too low for a light impact (0.31 at `S` = 0.75) and too high for a
    severe one (0.15 at 4.8). Set `fe3d_zone_inplane_factor` on a custom card
    when the energy is known.
  - **Outside the tested severities** it is held at the end value. A thin
    laminate gets there quickly: `S` = 4.8 is 6.4 J on 1.2 mm.
  - **What governs:** first-ply failure, on every one of these coupons.
  - **Still qualitative:** it is one number for the whole zone, fitted at the
    default 5 mm mesh (at 2.5 mm two of González's knockdowns are 6–7% lower),
    and not to tension, where it scales the matrix-dominated moduli only.
  - **History:** until issue #205 the factor scaled the ply's stiffness
    terms and left the through-thickness coupling whole, so the zone was
    softer than its factor and its transverse stiffness could be negative
    (see [3D FE tier](#3d-fe-tier)). The factors fitted to that zone were
    0.219 and 0.15. They matched the Lovejoy & Scotti coupons better
    (3.6% MAE) and the Girona ones about as well (5.3% with the C-scan
    areas). With the template before it took ply angles modulo 180°
    (step 5) and the ply stiffness before it used `ν23`, 0.17 fitted all
    three within 5%. Before the footprint was confined, the hard
    laminate's template footprint was 108 × 108 mm on a 102 mm wide
    coupon: the soft zone spanned the whole section, the 0° fibres failed
    at the coupon's side edge, and no single factor fitted both families
    (0.20 left the hard laminate 47% low). A damage area at the
    80%-of-panel cap would put the soft zone across the loaded edges.
- **fe3d's CAI knockdown follows mainly the damage zone's width and
  shape, not its area.**
  - **Mechanism:** the knockdown is set by the strain concentration at
    the soft zone's flank, which depends on the zone's aspect ratio and
    on its width relative to the panel.
  - **Effect of the window cap:** in an ASTM D7136 coupon the zone's
    width stops at the 75 mm impact window at about 4,200 mm². Beyond
    that, extra area lengthens the zone along the load and the knockdown
    rises again. On the NCAMP coupon, at a factor of 0.21, it is
    0.327 / 0.285 / 0.331 at 2,783 / 4,200 / 5,269 mm².
  - **What it means across datasets:** the NCAMP and Lovejoy & Scotti
    coupons sit on either side of that minimum. fe3d does not reproduce
    the fall in CAI between them at a fixed factor.
  - **What it means within one laminate and coupon:** Girona's energy
    series and clustered laminates (AS4/8552, with their C-scan areas)
    are the test. At a fixed factor fe3d gives most of the fall in CAI
    with energy below the cap. It also gives the near-constant CAI of the
    clustered laminates, whose area doubles past the cap, within 3%; an
    area law misses that by up to 25%. With the predicted damage, fe3d
    put the clustered laminates 17–20% too strong while the damage mapping
    gave all three one area; with the factor for thick layers they are 3%
    and 2% too strong. See `validation/README.md`, *fe3d
    damage-zone factor*.
- **`fe3d` TAI takes its fibre damage from the closed form, and is no
  better validated than it.** Tension strength after impact is
  set by the broken fibres under the impactor (Cantwell & Morton 1991);
  delaminations and matrix splits cut no fibres, and in notched tension
  they relieve the stress concentration rather than weaken the laminate
  (Hallett et al. 2009). fe3d's damage zone therefore keeps its fibres
  in tension, and the broken fibres are the closed-form equivalent hole,
  applied as a notch at the impact site, not meshed (see *3D FE*). Without
  the hole the knockdown was only the strain concentration of the
  matrix-cracked zone in the 90° plies: nearly flat in energy, since that
  depends on the zone's shape rather than its size, and above the closed
  form from about 15 J. On 150 × 100 mm IM7/8552 panels (5 mm mesh) the
  fe3d tension knockdown at 5 / 15 / 30 J is (the first three columns are
  earlier versions, on the damage areas of their time (450 / 1,533 /
  3,156 mm² on the QI panel, 484 / 1,453 / 2,905 mm² now), the first two
  at the zone factor 0.15; the third and its closed form with the hole a
  fixed 5% of the footprint width, until issue #229):

    | Laminate | Zone cut in tension | Zone only | Zone + 5% hole (closed form) | Now: zone + grown hole | Closed form |
    |---|---|---|---|---|---|
    | 8-ply QI [0/45/−45/90]s | 0.319 / 0.242 / 0.220 | 0.928 / 0.912 / 0.894 | 0.832 / 0.712 / 0.627 (0.892 / 0.771 / 0.684) | 0.329 / 0.240 / 0.150 | 0.353 / 0.264 / 0.165 |
    | 16-ply QI [0/45/−45/90]4 | 0.422 / 0.282 / 0.253 | 0.940 / 0.915 / 0.892 | 0.894 / 0.757 / 0.664 (0.952 / 0.813 / 0.718) | 0.560 / 0.291 / 0.175 | 0.595 / 0.324 / 0.196 |
    | 8-ply cross-ply [0/90]2s | 0.288 / 0.156 / 0.129 | 0.907 / 0.917 / 0.938 | 0.859 / 0.781 / 0.715 (0.886 / 0.802 / 0.733) | 0.227 / 0.152 / 0.082 | 0.250 / 0.165 / 0.088 |

    fe3d falls with energy like the closed form, 6–11% below it (2–8%
    with the 5% hole): at the zone's centre the matrix-cracked plies are
    strained a little more than intact ones, and the hole adds its notch
    on top. The 5% hole (0.8–4.3 mm across here, 1.5 mm on Körbelin et
    al.'s coupons) is far below the mesh; the grown one spans many
    elements and is a notch on all of them, so its strength is the closed
    form's, not a field that fe3d resolves. Meshed, the small hole did not
    work: the fibre-break core, which
    takes elements by their centroid, caught none of it at 5 mm (the
    impact point is a mesh node, 3.5 mm from the nearest element centres)
    and the four central elements at 2.5 mm once its radius passed
    1.8 mm (8-ply QI 30 J: 0.894 at 5 mm, 0.603 at 2.5 mm). Weighted by
    area fraction as a near-empty core (stiffness ×0.01) it was smeared
    into the elements around it and did not converge (8-ply QI 15 / 30 J:
    0.898 / 0.864 at 5 mm, 0.852 / 0.737 at 2.5 mm; ×0.30: 0.907 / 0.882
    and 0.881 / 0.807). As a notch on the elements under it, where the
    resolved field is smooth, it converges (see the mesh item below). On
    `korbelin_m21_t800s_tai` (M21/T800S at 25 J) fe3d gives 0.872 against
    the measured 0.889, an MAE of 3.5%
    (closed-form tiers 3.5%; 0.965 and 9.0% with the zone only, 0.335
    and 62.2% with the zone cut in tension). This is partly in-sample:
    the hole size uses `tai_notch_fraction`, fitted to the same coupons,
    and only the zone around it is fitted elsewhere (on CAI), so fe3d TAI
    is no better validated than the closed-form TAI. On Portanova's twelve AS4/3501-6 cases fe3d scores 7.1%, nearly all on the weak side (75.3% too strong with the 5% hole), against 4.3% for the closed form they are fitted with. The notch scales
    every stress component of the elements under the hole by the
    laminate-level factor, an approximation of the ply stresses at a hole
    edge. A damage state with its own fibre-break core
    (`DamageState.fiber_break_radius_mm`, a C-scan) has it as the hole's
    minimum radius, as in the closed-form tiers. (The numbers that follow
    are with the 5% hole, before a dent sized the hole of a given damage
    state.) Until issue #164 the
    core switched the hole off in favour of the meshed core, which held
    no element at 5 mm below a 3.5 mm radius, so a measured 1.5 mm core
    made the 8-ply QI 15 J knockdown 0.912 against 0.714 without one
    (closed form 0.727 / 0.771). Now the hole covers the core and the
    meshed core no longer softens the fibres as well (the same broken
    fibres would count twice): 0.671 for the 1.5 mm core, 0.524 / 0.468
    for 3 / 4 mm cores (closed form 0.567 / 0.513; the 4 mm core is
    meshed, four columns, and the hole's notch sits on those elements).
    A core without delaminations is a hole at the panel centre (issue #206;
    fe3d used to report full strength): with a 6 mm core on 150 × 100 mm
    fe3d gives 0.432, the closed form 0.452.
    Use the closed-form tiers for TAI design values.
- **The `fe3d` first-ply failure length scale is fixed, not fitted.** The
  failure index is averaged over a 2.5 mm disk
  (`FPF_AVERAGING_RADIUS_MM`, within the 1-4 mm characteristic distances
  of CFRP notched strength), each element weighted by its overlap with the
  disk. Apart from that length, the stress
  concentration at the edge of the soft damage zone depends on the zone's
  shape and on the panel width, not on its absolute size, so fe3d's
  notch-size effect is weaker than that of the empirical tier's Soutis and
  Whitney-Nuismer models. At the default 5 mm mesh the disk holds only
  the element itself. Cohesive surfaces and proper load-introduction BCs
  are left to a future release.
- **At the default 5 mm mesh a small `fe3d` damage zone is
  under-resolved.** On 8-ply IM7/8552 150 × 100 mm panels at 15 J (damage
  area 1,453 mm²) the knockdown is:

    | Case | 5 mm | 2.5 mm | 2.0 mm |
    |---|---|---|---|
    | QI [0/45/−45/90]s, tension | 0.240 | 0.245 | not run |
    | QI, compression | 0.274 | 0.287 | 0.277 |
    | Cross-ply [0/90/0/90]s, tension | 0.152 | 0.158 | not run |
    | Cross-ply, compression | 0.177 | 0.179 | 0.179 |

    In compression 2.5 mm is within about 4% of 2.0 mm, and the 5 mm
    default within about 1% (8% below it on the 1,533 mm² of before issue
    #232: the gap depends on where the zone's edge falls on the grid). In
    tension the fibre-damage hole sets the knockdown at the zone's smooth
    centre, and 5 mm is within 4% of 2.5 mm (within 1% while the hole was
    5% of the footprint width: 0.712 / 0.718 and 0.781 / 0.782, on the
    earlier areas); with the zone only the
    tension rows were 0.912 / 0.930 (QI) and 0.917 / 0.954 (cross-ply),
    5 mm 2–4% below 2.5 mm. Before the damage zone kept its fibres in
    tension they were 0.242 / 0.273 / 0.269 (QI) and 0.156 / 0.168 / 0.162
    (cross-ply).

    The h-refinement tests (`tests/analysis/test_fe3d_mesh_convergence.py`,
    issue #89) sweep the same QI panel at 5 J (484 mm²) and 25 J
    (2,421 mm²):

    | Case | 5 mm | 3.33 mm | 2.5 mm | 2.0 mm |
    |---|---|---|---|---|
    | QI 25 J, compression | 0.252 | 0.255 | 0.264 | 0.265 |
    | QI 25 J, tension | 0.176 | 0.180 | 0.181 | 0.180 |
    | QI 25 J, E11 knockdown (compression) | 0.726 | 0.720 | 0.717 | 0.714 |
    | QI 5 J, compression | 0.352 | not run | 0.337 | 0.331 |
    | QI 5 J, tension | 0.329 | not run | 0.332 | 0.331 |

    Once the zone is resolved the strength knockdown does not converge
    monotonically: it lies within a few per cent of the finest mesh, by an
    amount that depends on where the zone's edge falls on each grid
    (0.227 at 3.0 mm on the 2,615 mm² that 25 J gave before issue #232,
    below both the 3.33 and 2.5 mm values, 0.240 and 0.233). On small zones in 4-ply coupons it is up to about 4%
    (a 126 mm² ellipse in a 40 × 30 mm coupon: 0.364 / 0.355 / 0.371 /
    0.371 at 2.5 / 1.67 / 1.25 / 1.0 mm), and about ±5% where two ellipses cross at
    re-entrant corners. The E11 knockdown integrates the whole field: in
    compression it falls with each halving of the mesh, by less each
    time, as a displacement-based model softens when refined (between
    meshes that are not refinements of each other it can rise by up to
    0.1%); in tension it moves by under 0.1%.

    Smaller zones, only a few elements across at 5 mm, are less well
    resolved: at 484 mm² the 5 mm compression knockdown is 6% above the
    2.0 mm value. A zone that fills most of a narrow coupon's width needs
    finer still: a 304 mm² zone on a 60 × 40 mm [0/90]s coupon
    gives 0.427 / 0.374 / 0.234 / 0.219 at 5 / 2.5 / 1.25 / 1.0 mm, and
    498 mm² on a 60 × 30 mm 8-ply QI coupon 0.213 / 0.183 / 0.160 /
    0.157, so 2.5 mm there is 17–71% high and 1.25 mm 2–7% above
    1.0 mm, still falling. The calibration coupons' damage areas (2,800–6,500 mm²) are
    well resolved at 5 mm. Use 2.5 mm or finer when the damage area is
    below about 1,000 mm² (about 20 s for an 8-ply 150 × 100 mm panel),
    and 1.25 mm when the zone is under about 20 mm across in a coupon
    only 30–40 mm wide; `FE3D_MAX_DOF` (150,000) admits a 150 × 100 mm
    8-ply panel down to about 1.67 mm.
    Before the averaging disk was weighted by element overlap it counted
    whole elements by their centres and shrank with the mesh, and the
    cross-ply compression knockdown kept falling (0.186 / 0.165 at 2.5 /
    2.0 mm).

- **The delamination growth stress is a thin-film estimate.** Its
  energy release rate is that of the post-buckled elliptical film on a
  rigid substrate (the 2D blister; until this release the straight-sided
  strip). The rest of the laminate is rigid, and three simplifications
  remain. The mixed-mode phase angle is fixed at 52.1°: at a buckled
  film's edge it moves from about 38° near onset towards mode II as the
  stress rises. The bending-extension coupling enters
  only through `D*`. And `G` is that of a front that stays an ellipse, an
  average over the front rather than the local value at the point that
  grows first. Its buckling stress is the
  clamped ellipse on the rigid substrate: a 3D FE probe of single
  delaminations (#132) puts the substrate's compliance at 0.82–0.92× that
  value, and neighbouring delaminations at other interfaces, which the
  closed form cannot see, can lower it 2–4× more. It
  is least accurate when the weakest sublaminate is near the
  mid-plane. Once a sublaminate buckles far below its growth stress,
  that stress hardly depends on the delamination's size: the two-ply film
  at interface 5 of the 8-ply QI panel grows at a film stress of
  595–602 MPa from 5 to 10 J
  while its buckling stress falls from 90 to 45 MPa. The growth knockdown therefore follows impact energy mainly
  when a different interface becomes the weakest. On 150 × 100 mm
  IM7/8552 panels from 10 to 30 J it goes from 0.660 to 0.629 on 16-ply
  QI [0/45/−45/90]4 (0.645 at 15 J; the weakest interface moves from 0
  to 1), from 0.608 to 0.558 on 8-ply QI [0/45/−45/90]s and from 0.604
  to 0.537 on [0/90]2s (0.587 at 15 J).
  In `fe3d` the first-ply failure of the softened damage zone falls
  with energy as well: at 5 / 15 / 30 J (5 mm mesh, every energy above the
  onset) the fe3d CAI knockdown is 0.464 / 0.323 / 0.276 on 16-ply QI
  [0/45/−45/90]4, 0.352 / 0.274 / 0.238 on 8-ply QI and 0.302 / 0.177 /
  0.153 on [0/90]2s. The damage area is 484 / 1,453 / 2,905 mm² on all
  three, and the empirical knockdown 0.537 / 0.401 / 0.321.
- `fe3d` CAI ignores whole-panel buckling (CAI fixtures carry anti-buckling
  guides). A slender panel without guides can buckle well below the
  reported residual.
- **Calibration range.** The default `soutis_k_s` and `olsson_alpha` are calibrated on two CAI datasets (AS4/8552 and IM7/8552, 24- to 40-ply laminates impacted at 30–68 J): `soutis_k_s` on their strengths, `olsson_alpha` on Lovejoy & Scotti's C-scan areas. AS4/8552's own values (5.5 and 0.054, issue #233) are fitted to 25 measured areas from two laboratories and to NCAMP's and four of González et al.'s strengths. The predicted damage area is within 14% of every Lovejoy & Scotti C-scan (in-sample) and at a median 1.03× of Hasebe et al.'s, but on Hasebe et al.'s coupons the knockdown still misses the effect of layup. The sets whose strengths nothing is fitted to (Sun & Hallett, Rhead et al., Poe et al., Demuts et al., Portanova) score 4–11% on quasi-isotropic coupons of ASTM size or larger, 7% on blocked plies and 24–47% on 6–13 mm laminates with visible damage. The damage area follows the impact energy alone once past the onset (issue #232): the panel, its support and the laminate thickness decide only whether there is damage, but for thick layers of same-angle plies, which enlarge it, and the area is over-predicted on wide supports (issue #233). The AS4/3501-6 preset carries NASA's measured toughness and an `olsson_alpha` fitted to the measured areas of the last three (issue #231), with nothing in its strength model fitted to them; T700/2510 and T800/epoxy have generic toughnesses and no measured residual-strength comparison. Sources and candidate datasets are in [`validation/README.md`](https://github.com/elhajjar1/BVID-FE/blob/main/validation/README.md).
- **The onset energy uses a single-term large-deflection plate law**, `P = k_b w + k_m w³`: one assumed mode per edge condition, the membrane coefficient for a central impact used at every impact point, and edges free to slide in-plane on a simply supported panel (held on a clamped one). It is 0.8 J on an 8-ply, 3.3 J on a 16-ply and 5.7 J on a 24-ply 150 × 100 mm IM7/8552 panel, and 1.2 J on an 8-ply 300 × 200 mm one (29 J with the linear plate). The threshold load is checked against measured threshold loads on 4–7 mm quasi-isotropic laminates only (within 14% on three drop-weight series, 24–30% too low on five AS4/8552 laminates, 1.1 to 1.5 times too high on two static-indentation series on AS4/3501-6), so the onset energy is good to about a factor of 2 (see [Impact-to-damage mapping](#impact-to-damage-mapping)).

<!-- Damage severity heatmap: moved from README.md (issue #175). -->

## Damage severity heatmap

The "Damage Severity" tab in the Streamlit app is **not** a simple count of damaged interfaces, nor is it a continuous physical damage variable (e.g. a Kachanov-style scalar). It is a through-thickness accumulation of the per-element stiffness-reduction metric used by the `fe3d` mesh:

1. Each hex element in the damaged mesh carries an **out-of-plane** stiffness factor `damage_factor`: `1.0` if pristine, or `DAMAGE_OOP_FACTOR ≈ 0.05` if it is intersected by a delamination interface inside an ellipse footprint, or sits inside the fiber-break core. (Every element in a column under a delamination footprint also carries a reduced **in-plane** factor `in_plane_damage_factor`, `fe_mesh.zone_inplane_factor` (0.31 to 0.15, lower for a more severe impact; 0.19 without an impact energy), weighted by the fraction of its area inside the footprint where it straddles the edge, and multiplied by `DAMAGE_FIBER_BREAK_INPLANE_FACTOR = 0.30` in fiber-break-core elements.) The out-of-plane and fiber-break factors are **categorical per element** (geometric overlap tests in `bvidfe.analysis.fe_mesh.build_fe_mesh`), not a continuum damage variable.
2. The heatmap metric is `1 − damage_factor` (the OOP factor) — `0.0` for pristine, `0.95` for fully delaminated.
3. For each in-plane column `(x, y)` the metric is **summed over the through-thickness elements** to produce the heatmap value (see the "Damage Severity" tab in `app.py`).

The colorbar is therefore in units of "stacked OOP-stiffness loss contributions": `0` means no delamination at any interface in that column. A delaminated interface marks the two elements that touch it, so with one element per ply a column under a single delamination reads `1.9` (2 × 0.95), and a column under delaminations at all `n_plies − 1` interfaces reads `0.95 × n_plies` (7.6 for 8 plies). It is a visualization aid analogous to a C-scan operator's depth-projected damage map, not a quantitative continuum-damage field. The in-plane reduction is a separate channel (`mesh.in_plane_damage_factors`) and is not currently overlaid on the heatmap.

<!-- End of damage severity heatmap moved from README.md. -->

## References

- Davies, G.A.O. & Zhang, X. (1995). Impact damage prediction in carbon
  composite structures. *International Journal of Impact Engineering*,
  16(1), 149-170.
- Suemasu, H. & Majima, O. (1996). Multiple delaminations and their
  severity in circular axisymmetric plates subjected to transverse loading.
  *Journal of Composite Materials*, 30(4), 441.
- Olsson, R. (1992). Impact response of orthotropic composite plates
  predicted from a one-parameter differential equation. *AIAA Journal*,
  30(6), 1587-1596.
- Olsson, R. (2001). Analytical prediction of large mass impact damage in
  composite laminates. *Composites Part A*, 32(9), 1207-1215.
- Olsson, R., Donadon, M.V. & Falzon, B.G. (2006). Delamination threshold
  load for dynamic impact on plates. *International Journal of Solids and
  Structures*, 43(10), 3124-3141.
- González, E.V., Maimí, P., Camanho, P.P., Lopes, C.S. & Blanco, N.
  (2011). Effects of ply clustering in laminated composite plates under
  low-velocity impact loading. *Composites Science and Technology*, 71(6),
  805-817.
- Salvetti, M., Gilioli, A., Sbarufatti, C., Dragan, K., Chalimoniuk, M.,
  Manes, A. & Giglio, M. (2016). Analytical model to describe damage in
  CFRP specimen when subjected to low velocity impacts. *Procedia
  Engineering*, 167, 2-9.
- Levy, S. (1942). Bending of rectangular plates with large deflections.
  NACA Report 737.
- Chia, C.Y. (1980). *Nonlinear Analysis of Plates*. McGraw-Hill.
- Shivakumar, K.N., Elber, W. & Illg, W. (1985). Prediction of impact
  force and duration due to low-velocity impact on circular composite
  laminates. *Journal of Applied Mechanics*, 52(3), 674-680.
- Soutis, C. (1996). Compressive strength of unidirectional composites:
  measurement and prediction. *ASTM STP*, 1242, 168-176.
- Whitney, J.M. & Nuismer, R.J. (1974). Stress fracture criteria for
  laminated composites containing stress concentrations.
  *Journal of Composite Materials*, 8(3), 253-265.
- Tan, S.C. (1988). Finite-width correction factors for anisotropic plate
  containing a central opening. *Journal of Composite Materials*, 22(11),
  1080-1097.
- Körbelin, J., Dreiner, C. & Fiedler, B. (2020). Impact of temperature on
  LVI-damage and tensile and compressive residual strength of CFRP.
  *Composites Part C: Open Access*, 3, 100074 (CC BY 4.0).
- Tsai, S.W. & Wu, E.M. (1971). A general theory of strength for anisotropic
  materials. *Journal of Composite Materials*, 5(1), 58-80.
- Davila, C.G., Camanho, P.P., & Rose, C.A. (2005). Failure criteria for FRP
  laminates. NASA/TM-2005-213530 (LaRC05).
- Puck, A. & Schürmann, H. (1998). Failure analysis of FRP laminates by
  means of physically based phenomenological models. *Composites Science
  and Technology*, 58(7), 1045-1067.
- Daniel, I.M. & Ishai, O. (2006). *Engineering Mechanics of Composite
  Materials* (2nd ed.). Oxford University Press.
- Timoshenko, S.P. & Gere, J.M. (1961). *Theory of Elastic Stability*
  (2nd ed.). McGraw-Hill.
- Johnson, K.L. (1985). *Contact Mechanics*. Cambridge University Press
  (Hertz, flat-punch and conical contact).
- Chai, H., Babcock, C.D., & Knauss, W.G. (1981). One dimensional modelling
  of failure in laminated plates by delamination buckling. *International
  Journal of Solids and Structures*, 17(11), 1069-1083.
- Hutchinson, J.W. & Suo, Z. (1992). Mixed mode cracking in layered
  materials. *Advances in Applied Mechanics*, 29, 63-191.
- Chai, H. & Babcock, C.D. (1985). Two-dimensional modelling of
  compressive failure in delaminated laminates. *Journal of Composite
  Materials*, 19(1), 67-98.
- Shivakumar, K.N. & Whitcomb, J.D. (1985). Buckling of a sublaminate in a
  quasi-isotropic composite laminate. *Journal of Composite Materials*,
  19(1), 2-18.
- Lemaitre, J. (1992). *A Course on Damage Mechanics*. Springer.
- Matzenmiller, A., Lubliner, J. & Taylor, R.L. (1995). A constitutive
  model for anisotropic damage in fiber-composites. *Mechanics of
  Materials*, 20(2), 125-152.
- Maimí, P., Camanho, P.P., Mayugo, J.A. & Dávila, C.G. (2007). A
  continuum damage model for composite laminates: Part I – Constitutive
  model. *Mechanics of Materials*, 39(10), 897-908.
- Cantwell, W.J. & Morton, J. (1991). The impact resistance of composite
  materials – a review. *Composites*, 22(5), 347-362.
- Hallett, S.R., Green, B.G., Jiang, W.G. & Wisnom, M.R. (2009). An
  experimental and numerical investigation into the damage mechanisms in
  notched composites. *Composites Part A*, 40(5), 613-624.
- Liu, D. (1988). Impact-induced delamination — a view of bending stiffness
  mismatching. *Journal of Composite Materials*, 22(7), 674-692.
- Abrate, S. (1991). Impact on laminated composite materials. *Applied
  Mechanics Reviews*, 44(4), 155-190.
- Abrate, S. (1998). *Impact on Composite Structures*. Cambridge University
  Press.
- Soutis, C. & Curtis, P.T. (1996). Prediction of the post-impact
  compressive strength of CFRP laminated composites. *Composites Science
  and Technology*, 56(6), 677-684.
- Benzeggagh, M.L. & Kenane, M. (1996). Measurement of mixed-mode
  delamination fracture toughness of unidirectional glass/epoxy composites
  with mixed-mode bending apparatus. *Composites Science and Technology*,
  56(4), 439-449.
- NCAMP CAM-RP-2010-002 Rev A (2011). Hexcel 8552 AS4 unitape
  qualification, sections 2.3.31 and 4.31.
- Lovejoy & Scotti (2019). Potential Weight Benefits of IM7/8552 Hybrid
  Thin-Ply Composites for Aircraft Structures. NASA Langley Research
  Center, NTRS 20200002432.
- Hasebe, Higuchi, Yokozeki & Takeda (2025). Dataset of compression after
  impact testing on carbon fiber reinforced plastic laminates. *Data in
  Brief*, 60, 111509. Per-specimen data: Mendeley Data,
  doi:10.17632/8scdmfdcfb.3 (CC BY 4.0).
