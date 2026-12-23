# fe3d damage-zone factors

`matching_factors.json` holds, for 33 measured CAI coupons from five sources,
the in-plane stiffness factor of fe3d's damage zone at which fe3d (5 mm mesh)
gives the coupon's measured strength at its measured damage area. The rule in
`src/bvidfe/analysis/fe_mesh.py` (`zone_inplane_factor`) is fitted to them; see
*fe3d damage-zone factor* in `validation/README.md` (issue #235).

`python validation/fit_fe3d_zone.py` repeats the fit from the file in a second.
`--run` first repeats the fe3d runs behind it, about 40 minutes on one core; `--part I/N` shares them between processes and `--merge` joins the parts.
