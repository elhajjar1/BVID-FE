# Matrix toughness series

One fibre in resins of different toughness, with the toughness measured.
The resins have no material preset, so these are not validation cases
(`validation/datasets/`). They check how the model responds to `G_IIc`
(`src/bvidfe/impact/mapping.py`: the damage area goes as `1 / G_IIc`) and
what that does to the strength; see *Matrix toughness* in
`validation/README.md`.

| File | Source | Used for |
|---|---|---|
| `nettles_scharber_im7_resins.json` | Nettles & Scharber, NASA/TP-2017-219635: IM7 in seven epoxy resins (`G_II` 840 to 2,275 J/m²), 32-ply quasi-isotropic laminates struck at about 11 J on a clamped 63.5 mm opening; `G_I`, `G_II`, damage width, CAI and open-hole compression strength per resin, all printed | nothing is fitted: the comparison in `tests/analysis/test_toughness_check.py`, with the IM7/8552 card and each resin's `G_Ic` and `G_IIc` |

Each resin gives its values as `[mean, standard deviation]`. `not_stated`
lists what the report leaves out and what the comparison assumes instead.
