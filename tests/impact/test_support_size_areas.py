"""Damage areas on flexible supports and near perforation (issue #233).

The area law gives the same area on any support past the onset. Measured
areas on supports more flexible than the ASTM D7136 window are smaller
(``validation/areas/support_size_areas.json``), and near perforation the
law is less certain. Nothing is fitted to either: a run says so in a note.
These tests repeat the comparisons that ``validation/README.md`` and the
notes quote.
"""

from __future__ import annotations

import json
import warnings
from pathlib import Path

import numpy as np
import pytest

from bvidfe import MATERIAL_LIBRARY, PanelGeometry
from bvidfe.analysis import AnalysisConfig, BvidAnalysis
from bvidfe.analysis.bvid import _DENT_CAP_NOTE
from bvidfe.core.geometry import ImpactorGeometry
from bvidfe.core.laminate import Laminate
from bvidfe.impact.mapping import (
    AREA_FIT_WINDOW_MM,
    FLEXIBLE_SUPPORT_ONSET_RATIO,
    ONSET_ENERGY_SCATTER,
    ImpactEvent,
    impact_dent_estimate,
    impact_onset_estimate,
    impact_to_damage,
    support_onset_ratio,
)

VALIDATION = Path(__file__).resolve().parents[2] / "validation"
FT_LB = 1.3558179483  # J
IN2 = 645.16  # mm^2
#: Ply thickness assumed for Ambur & Kemmerly's plates (not stated) and the
#: card that stands in for their AS4/3502.
AMBUR_PLY_MM, AMBUR_CARD = 0.127, "AS4/3501-6"


@pytest.fixture(scope="module")
def sources():
    data = json.loads((VALIDATION / "areas/support_size_areas.json").read_text())
    return {s["source"]: s for s in data["sources"]}


def _panel(source) -> PanelGeometry:
    return PanelGeometry(*source["window_mm"], boundary=source["boundary"])


def _event(source, energy_J, mass_kg=None, location=None) -> ImpactEvent:
    tup = source["impactor"]
    return ImpactEvent(
        energy_J=energy_J,
        impactor=ImpactorGeometry(diameter_mm=tup["diameter_mm"], shape=tup["shape"]),
        mass_kg=mass_kg or tup["mass_kg"],
        location_xy_mm=tuple(location) if location else None,
    )


def _sun(sources):
    """(source, laminate, entry) of Sun & Hallett's large plate."""
    source = sources["sun_hallett_large_plate"]
    (entry,) = source["laminates"]
    n = len(entry["layup_deg"])
    lam = Laminate(
        MATERIAL_LIBRARY[source["material"]], entry["layup_deg"], entry["thickness_mm"] / n
    )
    return source, lam, entry


def _ambur(sources):
    """(source, laminate, [(mass_kg, energy_J, area_mm2)]) of Ambur & Kemmerly."""
    source = sources["ambur_kemmerly"]
    (entry,) = source["laminates"]
    lam = Laminate(MATERIAL_LIBRARY[AMBUR_CARD], entry["layup_deg"], AMBUR_PLY_MM)
    plates = [(s["mass_kg"], E, A) for s in entry["series"] for E, A in s["area_mm2_by_energy_J"]]
    return source, lam, plates


def test_the_ratio_is_one_on_the_fitted_window():
    lam = Laminate(MATERIAL_LIBRARY["IM7/8552"], [45, 0, -45, 90, 90, -45, 0, 45] * 2, 0.125)
    event = ImpactEvent(energy_J=10.0)

    def ratio(Lx, Ly, boundary):
        return support_onset_ratio(event, lam, PanelGeometry(Lx, Ly, boundary=boundary))

    assert ratio(*AREA_FIT_WINDOW_MM, "simply_supported") == pytest.approx(1.0)
    assert ratio(*AREA_FIT_WINDOW_MM, "clamped") < 1.0
    # A standard coupon resting on its own edges stays below the limit.
    assert 1.0 < ratio(150.0, 100.0, "simply_supported") < FLEXIBLE_SUPPORT_ONSET_RATIO
    assert ratio(250.0, 150.0, "simply_supported") > FLEXIBLE_SUPPORT_ONSET_RATIO


def test_the_ambur_readings_convert(sources):
    (entry,) = sources["ambur_kemmerly"]["laminates"]
    n = 0
    for series in entry["series"]:
        assert series["mass_kg"] == pytest.approx(
            series["impactor_weight_lb"] * 0.45359237, abs=1e-3
        )
        read, converted = series["read_area_in2_by_energy_ftlb"], series["area_mm2_by_energy_J"]
        assert len(read) == len(converted)
        for (ft_lb, in2), (E, A) in zip(read, converted):
            assert E == pytest.approx(ft_lb * FT_LB, abs=0.006)
            assert A == pytest.approx(in2 * IN2, abs=0.51)
            n += 1
    assert n == 19


def test_a_window_twice_the_size_more_than_halves_the_area(sources):
    """Sun & Hallett: the same laminate at the same 12 J, on a 250 x 150 mm
    window and on the standard one."""
    _, _, entry = _sun(sources)
    standard = entry["standard_window"]
    cases = json.loads((VALIDATION / f"datasets/{standard['dataset']}.json").read_text())["cases"]
    (area,) = {
        c["measured_dpa_mm2"]
        for c in cases
        if c["layup_label"] == standard["layup_label"]
        and c["impact_energy_J"] == standard["energy_J"]
    }
    assert area == standard["area_mm2"]
    at_12J = [i for i in entry["impacts"] if i["energy_J"] == standard["energy_J"]]
    assert len(at_12J) == 2
    for impact in at_12J:
        assert 0.34 < impact["area_without_rim_mm2"] / area < impact["area_mm2"] / area < 0.43


def test_the_law_does_not_see_the_support(sources):
    """Predicted over measured on the large plate: 2.2 (centre), 2.0 (offset
    along the length), 0.9 (5 J beside the edge, a lower bound)."""
    source, lam, entry = _sun(sources)
    window = PanelGeometry(*AREA_FIT_WINDOW_MM, boundary="simply_supported")
    ratios, onset_ratios = [], []
    for impact in entry["impacts"]:
        event = _event(source, impact["energy_J"], location=impact["location_xy_mm"])
        area = impact_to_damage(event, lam, _panel(source)).projected_damage_area_mm2
        on_window = impact_to_damage(_event(source, impact["energy_J"]), lam, window)
        assert area == pytest.approx(on_window.projected_damage_area_mm2, rel=0.01)
        ratios.append(area / impact["area_mm2"])
        onset_ratios.append(support_onset_ratio(event, lam, _panel(source)))
    assert ratios == pytest.approx([2.20, 2.01, 0.88], abs=0.02)
    assert onset_ratios == pytest.approx([2.27, 1.66, 0.84], abs=0.02)
    # The two the law over-predicts are the two past the limit of the note.
    assert [r >= FLEXIBLE_SUPPORT_ONSET_RATIO for r in onset_ratios] == [True, True, False]


def test_ambur_and_kemmerly(sources):
    """48 plies on a 9 x 5 in simply supported opening: 1.2 times the
    measured area typically, with a stand-in card and an assumed ply."""
    source, lam, plates = _ambur(sources)
    panel = _panel(source)
    assert support_onset_ratio(_event(source, 20.0, 5.0), lam, panel) == pytest.approx(
        2.17, abs=0.02
    )
    ratios = np.array(
        [
            impact_to_damage(_event(source, E, m), lam, panel).projected_damage_area_mm2 / A
            for m, E, A in plates
            if A > 0
        ]
    )
    assert len(ratios) == 17
    assert np.exp(np.log(ratios).mean()) == pytest.approx(1.19, abs=0.02)
    assert (ratios.min(), ratios.max()) == pytest.approx((0.86, 1.85), abs=0.02)
    # The two plates with no C-scan damage are within the scatter of the onset.
    undamaged = [(m, E) for m, E, A in plates if A == 0]
    assert len(undamaged) == 2
    for m, E in undamaged:
        onset = impact_onset_estimate(_event(source, E, m), lam, panel).energy_J
        assert 1.0 < E / onset < ONSET_ENERGY_SCATTER


def _run(panel, energy_J=12.0, material="IM7/8552", location=None, tier="empirical"):
    layup = [45, 45, 0, 0, 90, 90, -45, -45] * 2
    return BvidAnalysis(
        AnalysisConfig(
            material=material,
            layup_deg=layup + layup[::-1],
            ply_thickness_mm=0.125,
            panel=panel,
            loading="compression",
            tier=tier,
            impact=ImpactEvent(energy_J=energy_J, mass_kg=6.35, location_xy_mm=location),
        )
    ).run()


def _support_notes(results):
    return [n for n in results.notes if n.startswith("Flexible support:")]


@pytest.mark.parametrize("tier", ["empirical", "semi_analytical"])
def test_the_run_says_so(tier):
    large = PanelGeometry(250.0, 150.0, boundary="simply_supported")
    (note,) = _support_notes(_run(large, tier=tier))
    assert "damage starts at 9.5 J on this support, 2.3 times the 4.2 J" in note
    assert "probably too large" in note
    (note,) = _support_notes(_run(large, location=(215.0, 75.0), tier=tier))
    assert "1.7 times" in note


def test_the_run_says_nothing_where_it_does_not_apply():
    large = PanelGeometry(250.0, 150.0, boundary="simply_supported")
    # The fitted window, a coupon on its own edges, a stiffer support.
    for panel in (
        PanelGeometry(*AREA_FIT_WINDOW_MM, boundary="simply_supported"),
        PanelGeometry(150.0, 100.0, boundary="simply_supported"),
        PanelGeometry(250.0, 150.0, boundary="clamped"),
    ):
        assert not _support_notes(_run(panel))
    # Beside the edge of the large window the plate is stiff.
    assert not _support_notes(_run(large, energy_J=5.0, location=(125.0, 15.0)))
    # Below the onset there is no area to caveat.
    below = _run(large, energy_J=5.0)
    assert below.dpa_mm2 == 0 and not _support_notes(below)
    # A material whose area grows from zero at the onset takes the support's
    # onset energy out already.
    assert MATERIAL_LIBRARY["T800S/3900-2B"].olsson_onset_share == 0
    assert not _support_notes(_run(large, energy_J=20.0, material="T800S/3900-2B"))


def _measured_areas():
    """(material, layup, ply, energy, diameter, shape, mass, window,
    boundary, area) of every measured damage area in ``validation/``, each
    plate once (Portanova's CAI coupons are plates of the TAI set)."""
    seen, out = set(), []
    for path in sorted((VALIDATION / "datasets").glob("*.json")):
        for c in json.loads(path.read_text()).get("cases", []):
            if not (c.get("measured_dpa_mm2") and c.get("impact_energy_J")):
                continue
            key = (c["material"], len(c["layup_deg"]), c["impact_energy_J"], c["measured_dpa_mm2"])
            if key in seen:
                continue
            seen.add(key)
            window = (
                c.get("impact_panel_Lx_mm") or c["panel_Lx_mm"],
                c.get("impact_panel_Ly_mm") or c["panel_Ly_mm"],
            )
            out.append(
                (
                    c["material"],
                    c["layup_deg"],
                    c["ply_thickness_mm"],
                    c["impact_energy_J"],
                    c.get("impactor_diameter_mm", 16.0),
                    c.get("impactor_shape", "hemispherical"),
                    c.get("impactor_mass_kg", 5.5),
                    window,
                    c.get("impact_boundary") or c.get("boundary", "simply_supported"),
                    c["measured_dpa_mm2"],
                )
            )
    falco = json.loads((VALIDATION / "areas/falco_as4_8552_areas.json").read_text())
    tup = falco["impactor"]
    for laminate in falco["laminates"]:
        for E, A in laminate["area_mm2_by_energy_J"]:
            out.append(
                (
                    falco["material"],
                    laminate["layup_deg"],
                    falco["ply_thickness_mm"],
                    E,
                    tup["diameter_mm"],
                    tup["shape"],
                    tup["mass_kg"],
                    falco["window_mm"],
                    falco["boundary"],
                    A,
                )
            )
    return out


def test_the_area_where_the_dent_is_on_its_bound():
    """What ``_DENT_CAP_NOTE`` quotes: the measured areas whose predicted
    dent is cut to half the thickness."""
    ratios = []
    for material, layup, ply, E, diameter, shape, mass, window, boundary, area in _measured_areas():
        lam = Laminate(MATERIAL_LIBRARY[material], layup, ply)
        panel = PanelGeometry(*window, boundary=boundary)
        event = ImpactEvent(energy_J=E, impactor=ImpactorGeometry(diameter, shape), mass_kg=mass)
        if impact_dent_estimate(event, lam, panel).capped:
            with warnings.catch_warnings():
                # Some fill the window: the area is the clipped one of a run.
                warnings.simplefilter("ignore")
                predicted = impact_to_damage(event, lam, panel).projected_damage_area_mm2
            ratios.append(predicted / area)
    assert len(ratios) == 19
    assert (min(ratios), max(ratios)) == pytest.approx((0.69, 1.98), abs=0.01)
    assert np.median(ratios) == pytest.approx(1.03, abs=0.03)
    assert "at 19 measured impacts" in _DENT_CAP_NOTE
    assert "0.7 to 2.0 times the measured area" in _DENT_CAP_NOTE
