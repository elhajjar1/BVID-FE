"""The fe3d damage-zone factor that each measured CAI coupon asks for (issue #235).

fe3d softens the plies under the delaminations by a factor. For every coupon
with a measured damage area, this runs fe3d (default 5 mm mesh) at that area
with two factors, and interpolates (log-log) the one that gives the measured
strength. ``f = f0 (S / 2.5) ** -n`` is then fitted to those against the
impact severity ``S = E / h ** 1.5`` (J/mm^1.5):
``OrthotropicMaterial.fe3d_zone_inplane_factor`` and
``fe3d_zone_severity_exponent``.

    python validation/fit_fe3d_zone.py              # the fit, from the saved runs
    python validation/fit_fe3d_zone.py --run        # repeat the runs (about 40 min of CPU)
    python validation/fit_fe3d_zone.py --run --part 0/4   # a quarter of them, to a part file
    python validation/fit_fe3d_zone.py --merge      # part files into the saved runs

The delaminations are the impact mapping's, scaled to the measured area
through ``olsson_alpha``. NCAMP reports no area: its first coupon takes the
one Falco et al. (validation/areas/) measured on the same layup. Poe et
al.'s coupons are left out, as their mesh is above fe3d's size cap.
"""

from __future__ import annotations

import argparse
import json
import sys
from dataclasses import replace
from pathlib import Path
from typing import Iterator

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
DATA = HERE / "fe3d_zone" / "matching_factors.json"

from bvidfe import MATERIAL_LIBRARY, AnalysisConfig, BvidAnalysis, PanelGeometry  # noqa: E402
from bvidfe.analysis.fe_mesh import ZONE_REFERENCE_SEVERITY  # noqa: E402
from bvidfe.core.geometry import ImpactorGeometry  # noqa: E402
from bvidfe.core.laminate import Laminate  # noqa: E402
from bvidfe.impact.dent_model import impact_severity  # noqa: E402
from bvidfe.impact.mapping import ImpactEvent, impact_to_damage  # noqa: E402
from plot_validation import raise_fe3d_cap  # noqa: E402
from validate_bvid_public import DatasetCase, load_dataset  # noqa: E402

FACTORS = (0.15, 0.25)
SETS = (
    "gonzalez_as4_8552_cai",
    "ncamp_as4_8552_cai",
    "sun_hallett_im7_8552_cai",
    "lovejoy_scotti_im7_8552_cai",
    "portanova_as4_3501_6_cai",
)
# Two of each Lovejoy & Scotti laminate: the eight are two laminates at one energy.
ONLY = {"lovejoy_scotti_im7_8552_cai": (0, 1, 4, 5), "ncamp_as4_8552_cai": (0,)}
# Falco et al. 2022, Fig. 5: [45/0/-45/90]3s, 30 J (mm^2).
NCAMP_AREA_AT_30_J = 2011.2


def coupons() -> Iterator[tuple[str, int, DatasetCase, float]]:
    """``(dataset, case index, case, damage area)`` of each coupon."""
    for name in SETS:
        _, cases, _ = load_dataset(HERE / "datasets" / f"{name}.json")
        for k, c in enumerate(cases):
            if k not in ONLY.get(name, range(len(cases))):
                continue
            area = c.measured_dpa_mm2
            if name.startswith("ncamp"):
                area = NCAMP_AREA_AT_30_J * c.impact_energy_J / 30.0
            if area:
                yield name, k, c, float(area)


def run_coupon(name: str, k: int, c: DatasetCase, area: float) -> dict:
    """The coupon's record: severity, area, fe3d / measured at ``FACTORS``."""
    card = MATERIAL_LIBRARY[c.material]
    lam = Laminate(card, list(c.layup_deg), c.ply_thickness_mm)
    panel = PanelGeometry(c.panel_Lx_mm, c.panel_Ly_mm, boundary=c.boundary)
    window = PanelGeometry(
        c.impact_panel_Lx_mm or c.panel_Lx_mm,
        c.impact_panel_Ly_mm or c.panel_Ly_mm,
        boundary=c.impact_boundary or c.boundary,
    )
    event = ImpactEvent(
        c.impact_energy_J,
        ImpactorGeometry(c.impactor_diameter_mm, c.impactor_shape),
        mass_kg=c.impactor_mass_kg,
    )

    def config(material, impact=event, damage=None) -> AnalysisConfig:
        return AnalysisConfig(
            material=material,
            layup_deg=list(c.layup_deg),
            ply_thickness_mm=c.ply_thickness_mm,
            panel=panel,
            loading="compression",
            tier="empirical" if impact is not None else "fe3d",
            impact=impact,
            damage=damage,
            impact_panel=window if impact is not None else None,
        )

    predicted = impact_to_damage(event, lam, window).projected_damage_area_mm2
    scaled = replace(card, olsson_alpha=card.olsson_alpha * area / predicted)
    damage = BvidAnalysis(config(scaled)).run().damage
    ratios = []
    for factor in FACTORS:
        material = replace(card, fe3d_zone_inplane_factor=factor)
        r = BvidAnalysis(config(material, impact=None, damage=damage)).run()
        strength = r.residual_strength_MPa
        if c.measured_pristine_MPa is not None:
            strength = r.knockdown * c.measured_pristine_MPa
        ratios.append(strength / c.measured_strength_MPa)
    p = np.log(ratios[1] / ratios[0]) / np.log(FACTORS[1] / FACTORS[0])
    return {
        "dataset": name,
        "case": k,
        "material": c.material,
        "layup": c.layup_label,
        "energy_J": c.impact_energy_J,
        "thickness_mm": round(lam.thickness_mm, 3),
        "severity": round(impact_severity(c.impact_energy_J, lam.thickness_mm), 3),
        "area_mm2": round(damage.projected_damage_area_mm2, 1),
        "fe3d_over_measured": [round(float(x), 4) for x in ratios],
        "matching_factor": round(float(FACTORS[0] * ratios[0] ** (-1.0 / p)), 4),
    }


def load() -> list[dict]:
    return json.loads(DATA.read_text())["coupons"]


def save(records: list[dict]) -> None:
    order = {name: i for i, name in enumerate(SETS)}
    records = sorted(records, key=lambda r: (order[r["dataset"]], r["case"]))
    head = {
        "name": "fe3d_zone_matching_factors",
        "description": "fe3d CAI strength over the measured one at two damage-zone factors, at "
        "the measured damage area, and the factor that would match it. Written by "
        "validation/fit_fe3d_zone.py; see validation/README.md (fe3d damage-zone factor).",
        "factors": list(FACTORS),
    }
    rows = ",\n    ".join(json.dumps(r) for r in records)
    text = json.dumps(head, indent=2)[:-2] + ',\n  "coupons": [\n    ' + rows + "\n  ]\n}\n"
    DATA.parent.mkdir(exist_ok=True)
    DATA.write_text(text)


def fit(records: list[dict]) -> tuple[float, float]:
    """``(f0, n)`` of ``f0 (S / 2.5) ** -n``, log least squares."""
    x = np.log([r["severity"] / ZONE_REFERENCE_SEVERITY for r in records])
    y = np.log([r["matching_factor"] for r in records])
    slope, level = np.polyfit(x, y, 1)
    return float(np.exp(level)), float(-slope)


def error_pct(r: dict, factor: float) -> float:
    """Signed error (%) of fe3d on the coupon at ``factor``, interpolated."""
    a, b = r["fe3d_over_measured"]
    p = np.log(b / a) / np.log(FACTORS[1] / FACTORS[0])
    return float(100.0 * ((factor / r["matching_factor"]) ** p - 1.0))


def report(records: list[dict]) -> None:
    f0, n = fit(records)
    print(f"f = {f0:.3f} (S / {ZONE_REFERENCE_SEVERITY:g}) ^ -{n:.2f} over {len(records)} coupons")
    print(
        f"{'dataset':32s} {'n':>3s} {'severity':>11s} {'factor':>13s} {'in the fit':>12s} left out"
    )
    for name in SETS:
        rows = [r for r in records if r["dataset"] == name]
        rest = [r for r in records if r["dataset"] != name]
        g0, m = fit(rest)
        inside = [error_pct(r, f0 * (r["severity"] / ZONE_REFERENCE_SEVERITY) ** -n) for r in rows]
        out = [error_pct(r, g0 * (r["severity"] / ZONE_REFERENCE_SEVERITY) ** -m) for r in rows]
        s, f = [r["severity"] for r in rows], [r["matching_factor"] for r in rows]
        print(
            f"{name:32s} {len(rows):3d} {min(s):5.2f}-{max(s):4.2f}  {min(f):.3f}-{max(f):.3f} "
            f"{np.mean(np.abs(inside)):5.1f} ({np.mean(inside):+5.1f}) "
            f"{np.mean(np.abs(out)):5.1f} ({np.mean(out):+5.1f})"
        )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--run", action="store_true", help="run fe3d on every coupon")
    parser.add_argument("--part", metavar="I/N", help="with --run: only every N-th coupon")
    parser.add_argument("--merge", action="store_true", help="merge the part files")
    args = parser.parse_args(argv)
    if args.run:
        raise_fe3d_cap()
        i, n = (int(v) for v in (args.part or "0/1").split("/"))
        records = []
        for q, coupon in enumerate(coupons()):
            if q % n == i:
                records.append(run_coupon(*coupon))
                print(json.dumps(records[-1]), flush=True)
        if args.part:
            DATA.parent.mkdir(exist_ok=True)
            DATA.with_name(f"part_{i}.json").write_text(json.dumps(records))
            return 0
        save(records)
    if args.merge:
        parts = sorted(DATA.parent.glob("part_*.json"))
        save([r for p in parts for r in json.loads(p.read_text())])
        for p in parts:
            p.unlink()
    report(load())
    return 0


if __name__ == "__main__":
    sys.exit(main())
