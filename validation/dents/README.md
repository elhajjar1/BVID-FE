# Dent-depth series

Measured dent against impact energy from sources that report no residual
strength, so they are not validation cases (`validation/datasets/`). They
calibrate and check the dent law (`src/bvidfe/impact/dent_model.py`); see
*Dent depth* in `validation/README.md`.

| File | Source | Used for |
|---|---|---|
| `falco_as4_8552_dents.json` | Falcó et al., Compos Struct 287 (2022) 115278, Fig. 2(a): 40 dents on five AS4/8552 laminates, 6 to 70 J | the fit of the dent's second regime (`dent_knee_severity`, `dent_fibre_coeff_mm` of AS4/8552) |

Each file gives the material, ply thickness, support window, boundary and
impactor once, then per laminate its layup, thickness and
`dent_mm_by_energy_J`, a list of `[energy_J, dent_mm]`. `obtained` says
what was read from a figure and what is printed; `checks` how the reading
was verified.
