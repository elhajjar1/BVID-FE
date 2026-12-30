# Damage-area series

Measured damage areas against impact energy from sources that report no
residual strength per coupon, so they are not validation cases
(`validation/datasets/`). They check the damage-area law
(`src/bvidfe/impact/mapping.py`); see *Damage area at the onset* in
`validation/README.md`.

| File | Source | Used for |
|---|---|---|
| `falco_as4_8552_areas.json` | Falcó et al., Compos Struct 287 (2022) 115278, Fig. 5: 25 C-scan areas printed for five AS4/8552 laminates, 10 to 117 J | with the areas in `validation/datasets/`, the size of the step at the onset (`olsson_onset_share`); the 21 coupons that were not perforated, with González et al.'s unclustered ones, AS4/8552's `olsson_alpha`; the 30 J area of the NCAMP layup, `soutis_k_s` and one point of the fe3d damage-zone factor |
| `layer_thickness_areas.json` | Liv et al. (2017), Yamada et al. (2020), Sasikumar et al. (2019) and one more coupon of Sun & Hallett (2017): laminates that differ in the thickness of their layers of same-angle plies, struck at the same energies | with González et al.'s and Sun & Hallett's areas in `validation/datasets/`, `olsson_layer_thickness_mm` (*Layers of same-angle plies* in `validation/README.md`) |
| `support_size_areas.json` | Sun & Hallett (2017), three impacts on a 250 × 150 mm window, measured on the published C-scans; Ambur & Kemmerly (1998), 19 plates of 48 plies on a 9 × 5 in opening, read from their Fig. 5, with the failure loads of Fig. 6 as read | nothing is fitted: the over-prediction on supports more flexible than the ASTM window and the "Flexible support" note of a run (*Flexible supports and perforation* in `validation/README.md`) |

`falco_as4_8552_areas.json` gives the material, ply thickness, support window, boundary and
impactor once, then per laminate its layup, thickness and
`area_mm2_by_energy_J`, a list of `[energy_J, area_mm2]`. `obtained` says
what was read from a figure and what is printed; `checks` how the reading
was verified. `layer_thickness_areas.json` gives the same per source, and
`area_mm2_by_energy_J` lists every coupon at an energy, dry or wet.
`support_size_areas.json` lists Sun & Hallett's `impacts` one by one, with
their location on the window, and Ambur & Kemmerly's plates per impactor
weight, as read (`read_area_in2_by_energy_ftlb`) and converted; `not_stated`
says what the paper leaves out.
