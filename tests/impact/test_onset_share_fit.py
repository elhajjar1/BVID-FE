"""``olsson_onset_share`` refitted from the measured areas in the repository
(issue #232): 1 for the untoughened epoxies, 0 for T800S/3900-2B.

One ``olsson_alpha`` per material is fitted with each share, so that what is
compared is the shape of the area law, not its level. Every source counts as
the square root of its number of areas, every material the same.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import minimize_scalar

from bvidfe.core.geometry import ImpactorGeometry, PanelGeometry
from bvidfe.core.laminate import Laminate
from bvidfe.core.material import MATERIAL_LIBRARY
from bvidfe.impact.mapping import (
    _diameter_dpa_factor,
    _dynamic_amplification_factor,
    _shape_dpa_factor,
)
from bvidfe.impact.olsson import onset_energy

VALIDATION = Path(__file__).resolve().parents[2] / "validation"
UNTOUGHENED = {
    "IM7/8552": ("lovejoy_scotti_im7_8552_cai", "sun_hallett_im7_8552_cai"),
    "AS4/8552": ("gonzalez_as4_8552_cai", "falco"),
    "AS4/3501-6": (
        "poe_as4_3501_6_cai",
        "portanova_as4_3501_6_tai",
        "demuts_as4_3501_6_cai",
    ),
}


def _tests(source):
    """(material, layup, ply thickness, window, boundary, impactor, mass, E, area)."""
    if source == "falco":
        d = json.loads((VALIDATION / "areas/falco_as4_8552_areas.json").read_text())
        imp = d["impactor"]
        for lam in d["laminates"]:
            for E, area in lam["area_mm2_by_energy_J"]:
                yield (
                    d["material"],
                    lam["layup_deg"],
                    d["ply_thickness_mm"],
                    d["window_mm"],
                    d["boundary"],
                    ImpactorGeometry(imp["diameter_mm"], imp["shape"]),
                    imp["mass_kg"],
                    E,
                    area,
                )
        return
    for c in json.loads((VALIDATION / f"datasets/{source}.json").read_text())["cases"]:
        if c.get("measured_dpa_mm2"):
            yield (
                c["material"],
                c["layup_deg"],
                c["ply_thickness_mm"],
                (
                    c.get("impact_panel_Lx_mm") or c["panel_Lx_mm"],
                    c.get("impact_panel_Ly_mm") or c["panel_Ly_mm"],
                ),
                c.get("impact_boundary") or c.get("boundary", "simply_supported"),
                ImpactorGeometry(
                    c["impactor_diameter_mm"], c.get("impactor_shape", "hemispherical")
                ),
                c["impactor_mass_kg"],
                c["impact_energy_J"],
                c["measured_dpa_mm2"],
            )


# The scans that show a hole at the centre (caveats of the data file).
FALCO_PERFORATED = {("181", 30), ("181T", 40), ("252", 60), ("351", 90)}


def _falco_coupons():
    d = json.loads((VALIDATION / "areas/falco_as4_8552_areas.json").read_text())
    return [(lam["laminate"], E) for lam in d["laminates"] for E, _ in lam["area_mm2_by_energy_J"]]


def _areas(sources):
    """Columns: E, E_onset, area per joule at alpha = 1, cap, measured, weight."""
    rows = []
    for source in sources:
        block = []
        for mat, layup, t, window, boundary, imp, mass, E, area in _tests(source):
            lam = Laminate(MATERIAL_LIBRARY[mat], layup, t)
            panel = PanelGeometry(*window, boundary=boundary)
            E_on = onset_energy(lam, panel, imp)
            if E <= E_on:
                continue
            factors = _dynamic_amplification_factor(mass, lam, panel)[0]
            factors *= _shape_dpa_factor(imp.shape)
            factors *= _diameter_dpa_factor(imp.diameter_mm, imp.shape)
            per_J = factors * 1e3 / lam.material.G_IIc
            block.append((E, E_on, per_J, 0.8 * window[0] * window[1], area))
        rows += [(*r, len(block) ** -0.5) for r in block]
    return np.array(rows)


def _misfit(a, share):
    """Weighted rms log error of the area law, its level fitted."""
    E, E_on, per_J, cap, measured, w = a.T

    def cost(log_alpha):
        area = np.minimum(np.exp(log_alpha) * per_J * (E - (1 - share) * E_on), cap)
        return float(np.sum(w * np.log(area / measured) ** 2) / np.sum(w))

    return minimize_scalar(cost, bounds=(-6.0, 0.0), method="bounded").fun ** 0.5


@pytest.fixture(scope="module")
def untoughened():
    return {mat: _areas(sources) for mat, sources in UNTOUGHENED.items()}


def test_untoughened_epoxies_take_all_of_the_onset_energy(untoughened):
    assert sum(len(a) for a in untoughened.values()) == 79

    def pooled(share):
        return float(np.mean([_misfit(a, share) ** 2 for a in untoughened.values()])) ** 0.5

    best = minimize_scalar(pooled, bounds=(0.0, 6.0), method="bounded")
    assert best.x == pytest.approx(1.78, abs=0.05)
    assert pooled(0.0) == pytest.approx(0.398, abs=2e-3)
    assert pooled(1.0) == pytest.approx(0.331, abs=2e-3)
    assert best.fun == pytest.approx(0.322, abs=2e-3)
    # Each material on its own is better off with the step than without.
    for a in untoughened.values():
        assert _misfit(a, 1.0) < _misfit(a, 0.0)


def test_as4_8552_alpha_gives_its_measured_areas():
    """Issue #233: the median predicted / measured area of the two AS4/8552
    sources, without the clustered plies of Gonzalez et al. and the
    perforated coupons of Falco et al., is 1 at the card's olsson_alpha
    (1.4 at the default)."""

    def ratio(a, alpha):
        E, _, per_J, cap, measured, _ = a.T
        return np.minimum(alpha * per_J * E, cap) / measured

    gonzalez = _areas(["gonzalez_as4_8552_cai"])[:4]  # QI32; then the clustered ones
    clustered = _areas(["gonzalez_as4_8552_cai"])[4:]
    falco = np.array(
        [
            r
            for r, (*_, thickness, E) in zip(_areas(["falco"]), _falco_coupons())
            if (thickness, E) not in FALCO_PERFORATED
        ]
    )
    assert (len(gonzalez), len(clustered), len(falco)) == (4, 8, 21)
    alpha = MATERIAL_LIBRARY["AS4/8552"].olsson_alpha
    both = np.concatenate([gonzalez, falco])
    assert np.median(ratio(both, alpha)) == pytest.approx(1.0, abs=0.02)
    assert np.median(ratio(gonzalez, alpha)) == pytest.approx(0.99, abs=0.02)
    assert np.median(ratio(falco, alpha)) == pytest.approx(1.05, abs=0.02)
    assert np.median(ratio(both, 0.0765)) == pytest.approx(1.41, abs=0.02)
    # Blocked plies delaminate more than the law says.
    assert np.median(ratio(clustered, alpha)) < 0.7


def test_interlayer_toughened_t800s_starts_from_zero():
    a = _areas(["hasebe_t800s_3900_2b_cai"])
    assert len(a) == 326
    assert _misfit(a, 0.0) < _misfit(a, 0.5) < _misfit(a, 1.0)
