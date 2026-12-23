# Damage-area series

Measured damage areas against impact energy from sources that report no
residual strength per coupon, so they are not validation cases
(`validation/datasets/`). They check the damage-area law
(`src/bvidfe/impact/mapping.py`); see *Damage area at the onset* in
`validation/README.md`.

| File | Source | Used for |
|---|---|---|
| `falco_as4_8552_areas.json` | Falcó et al., Compos Struct 287 (2022) 115278, Fig. 5: 25 C-scan areas printed for five AS4/8552 laminates, 10 to 117 J | with the areas in `validation/datasets/`, the size of the step at the onset (`olsson_onset_share`) |

Each file gives the material, ply thickness, support window, boundary and
impactor once, then per laminate its layup, thickness and
`area_mm2_by_energy_J`, a list of `[energy_J, area_mm2]`. `obtained` says
what was read from a figure and what is printed; `checks` how the reading
was verified.
