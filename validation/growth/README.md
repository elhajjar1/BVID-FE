# Delamination growth tests

Compression tests on panels with one planted delamination, loaded until it
grew. They report no strength after impact, so they are not validation cases
(`validation/datasets/`). They check the first-growth stress
(`first_growth_stress`, issue #230); nothing in the model is fitted to them.
See *The delamination growth stress* in `docs/physics_models.md`.

| File | Source | Specimens |
|---|---|---|
| `butler_t700_m21_growth.json` | Butler et al., Phil. Trans. R. Soc. A 370 (2012), Tables 1 and 2 | 8 T700/M21 coupons, 39 mm circle |
| `peck_t300_976_growth.json` | Peck & Springer, NASA CR-184816 (1989), Table 6-1, Figs. 7-9 and 7-10 | 12 T300/976 facesheets, 51 mm circles and 51 × 38 mm ellipses; 8 grew |
| `reeder_as4_3501_6_growth.json` | Reeder et al., AIAA 2002-1746 (2002), Fig. 8 | 2 AS4/3501-6 configurations, three panels each, 64 mm circle |

Each file gives the ply card its source prints (`ply_card`; E in GPa, G in
N/mm), then per specimen the layup, the delaminated interface, the ellipse's
semi-axes `major_mm` and `minor_mm`, `orientation_deg` from the load, and the
measured buckling and growth points: far-field microstrain for Butler, stress
(MPa) for the others. A list with two values is a range, or two readings that
the source does not tell apart; the tests use its mean. `obtained` says what
is printed and what was read from a figure, `caveats` what weakens the
comparison.
