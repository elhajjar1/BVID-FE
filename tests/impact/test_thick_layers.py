"""Layers of same-angle plies: a thick one delaminates over a larger area
(issue #233), which the closed-form strength does not count."""

from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from bvidfe import (
    MATERIAL_LIBRARY,
    AnalysisConfig,
    BvidAnalysis,
    ImpactEvent,
    PanelGeometry,
)
from bvidfe.core.laminate import LAYER_THICKNESS_TESTED_MAX_MM, Laminate
from bvidfe.failure.soutis_openhole import soutis_damage_area_mm2
from bvidfe.impact.mapping import (
    impact_onset_estimate,
    impact_strength_area_mm2,
    impact_to_damage,
)

VALIDATION = Path(__file__).resolve().parents[2] / "validation"
CARD = MATERIAL_LIBRARY["AS4/8552"]
QI = [45, 0, -45, 90]
SINGLE = QI * 4 + (QI * 4)[::-1]
FOURS = [a for a in QI for _ in range(4)] + [a for a in QI[::-1] for _ in range(4)]
WINDOW = PanelGeometry(125.0, 75.0)


def _lam(layup, t=0.18125, card=CARD):
    return Laminate(card, layup, t)


# --- the layers of a laminate ------------------------------------------------------


@pytest.mark.parametrize(
    "layup, layers",
    [
        ([0, 45, -45, 90, 90, -45, 45, 0], 8),  # the pair at the mid-plane is two
        ([0, 45, -45, 90] * 4, 16),
        (SINGLE, 32),
        (FOURS, 8),
        ([0, 90, -90, 0], 4),  # 90 and -90 are one direction, but cross the mid-plane
        ([0, 90, -90, 90, 0], 3),  # odd: nothing is doubled by symmetry
        ([45, 45, 0, 0, 45, 45], 4),
        ([45, -45, 0, 90, 0, -45, 45], 7),
    ],
)
def test_layer_thickness(layup, layers):
    lam = _lam(layup, 0.2)
    assert lam.layer_thickness_mm == pytest.approx(0.2 * len(layup) / layers)


def test_layer_thickness_with_a_thickness_per_ply():
    lam = _lam([0, 0, 90, 90, 0, 0], [0.1, 0.2, 0.3, 0.3, 0.2, 0.1])
    assert lam.layer_thickness_mm == pytest.approx(1.2 / 4)


def test_factor():
    assert _lam(SINGLE).thick_layer_factor == 1.0
    assert _lam(FOURS).thick_layer_factor == pytest.approx(0.725 / 0.25)
    # Held at the thickest tested, off at 0, and none for one direction.
    assert _lam(FOURS, 0.3).thick_layer_factor == LAYER_THICKNESS_TESTED_MAX_MM / 0.25
    assert _lam(FOURS, card=replace(CARD, olsson_layer_thickness_mm=0.0)).thick_layer_factor == 1.0
    assert _lam([0] * 16).thick_layer_factor == _lam([90, -90] * 8).thick_layer_factor == 1.0
    # Every preset has it, and no preset's usual tape in single plies is touched.
    for card in MATERIAL_LIBRARY.values():
        assert card.olsson_layer_thickness_mm == 0.25
        assert _lam(SINGLE, 0.2, card).thick_layer_factor == 1.0


# --- the area and the strength ------------------------------------------------------


def _run(energy_J=None, damage=None, layup=FOURS, tier="empirical", card=CARD, **kw):
    return BvidAnalysis(
        AnalysisConfig(
            material=card,
            layup_deg=layup,
            ply_thickness_mm=0.18125,
            panel=PanelGeometry(150.0, 100.0),
            loading=kw.pop("loading", "compression"),
            tier=tier,
            impact=None if energy_J is None else ImpactEvent(energy_J),
            damage=damage,
            impact_panel=None if energy_J is None else WINDOW,
            **kw,
        )
    ).run()


def test_a_predicted_area_grows_with_the_layers():
    event = ImpactEvent(15.0)
    lam, off = _lam(FOURS), _lam(FOURS, card=replace(CARD, olsson_layer_thickness_mm=0.0))
    with_layers = impact_to_damage(event, lam, WINDOW)
    without = impact_to_damage(event, off, WINDOW)
    ratio = with_layers.projected_damage_area_mm2 / without.projected_damage_area_mm2
    assert ratio == pytest.approx(2.9, rel=1e-3)
    assert with_layers.dent_depth_mm == without.dent_depth_mm
    onset = [impact_onset_estimate(event, x, WINDOW) for x in (lam, off)]
    assert onset[0].energy_J == onset[1].energy_J
    assert onset[0].area_mm2 == pytest.approx(2.9 * onset[1].area_mm2)
    assert impact_strength_area_mm2(event, lam, WINDOW) == pytest.approx(
        without.projected_damage_area_mm2, rel=1e-3
    )
    assert impact_strength_area_mm2(ImpactEvent(0.5), lam, WINDOW) == 0.0


@pytest.mark.parametrize("tier", ["empirical", "semi_analytical"])
@pytest.mark.parametrize("beta", [0.0, 0.5])
def test_the_closed_form_strength_of_an_impact_does_not_count_it(tier, beta):
    off = replace(CARD, olsson_layer_thickness_mm=0.0)
    a = _run(20.0, tier=tier, transverse_stress_ratio=beta)
    b = _run(20.0, tier=tier, transverse_stress_ratio=beta, card=off)
    assert a.dpa_mm2 > 2.8 * b.dpa_mm2
    if tier == "semi_analytical" and beta != 0:
        # The larger delamination grows first, just below the Soutis bound.
        assert 0.97 * b.knockdown < a.knockdown < b.knockdown
    else:
        assert a.knockdown == pytest.approx(b.knockdown, rel=1e-3)


@pytest.mark.filterwarnings("ignore:Olsson-predicted DPA", "ignore:Target DPA")
def test_a_severe_impact_still_weakens_a_panel_whose_window_is_full():
    # The footprint stops at the support window; the strength must not.
    runs = [_run(E) for E in (40.0, 60.0, 90.0)]
    assert runs[0].dpa_mm2 == pytest.approx(runs[2].dpa_mm2, rel=0.01)
    assert runs[0].knockdown > 1.1 * runs[1].knockdown > 1.2 * runs[2].knockdown


def test_a_measured_area_counts_for_less():
    damage = _run(20.0).damage
    area = damage.projected_damage_area_mm2
    assert soutis_damage_area_mm2(_lam(SINGLE), damage) == area
    assert soutis_damage_area_mm2(_lam(FOURS), damage) == pytest.approx(area / 2.9)
    # A law area counts only when it is the smaller.
    assert soutis_damage_area_mm2(_lam(FOURS), damage, 2.0 * area) == area
    assert soutis_damage_area_mm2(_lam(FOURS), damage, 0.2 * area) == 0.2 * area
    # The scan of a predicted footprint gives the strength of the impact.
    assert _run(damage=damage).knockdown == pytest.approx(_run(20.0).knockdown, rel=1e-3)
    assert _run(damage=damage, tier="semi_analytical").knockdown <= _run(damage=damage).knockdown


@pytest.mark.filterwarnings("ignore:Target DPA")
def test_the_run_says_so():
    def note(r):
        return [n for n in r.notes if n.startswith("Thick layers")]

    (hit,) = note(_run(20.0))
    assert "0.73 mm thick" in hit and "2.90 times larger" in hit
    assert "the strength does not count" in hit and "one laboratory" in hit
    damage = _run(20.0).damage
    (scan,) = note(_run(damage=damage))
    assert "1/2.90 of the measured area" in scan
    # In tension only the predicted footprint changes.
    (tension,) = note(_run(20.0, loading="tension"))
    assert "strength" not in tension
    assert not note(_run(damage=damage, loading="tension"))
    assert not note(_run(20.0, layup=SINGLE)) and not note(_run(0.5))
    # Tape just over the limit changes the area by 2%: not worth a note.
    just_over = replace(CARD, olsson_layer_thickness_mm=0.725 / 1.02)
    assert not note(_run(20.0, card=just_over))
    (thicker,) = note(_run(20.0, layup=[45] * 8 + [90] * 16 + [45] * 8))
    assert "thicker, and count as the thickest tested" in thicker


# --- the fit --------------------------------------------------------------------


def _areas():
    """{source: [(reference layer, thick layer, area ratio)]}, one ratio per
    energy (and condition) struck on both laminates."""
    pairs: dict[str, list] = {}

    def add(source, reference, thick):
        """Each: (layer thickness, {energy or key: mean area})."""
        for key in reference[1].keys() & thick[1].keys():
            ratio = thick[1][key] / reference[1][key]
            pairs.setdefault(source, []).append((reference[0], thick[0], ratio))

    data = json.loads((VALIDATION / "areas/layer_thickness_areas.json").read_text())
    sources = {s["source"]: s for s in data["sources"]}

    def laminate(entry):
        n = len(entry["layup_deg"])
        layer = _lam(entry["layup_deg"], entry["thickness_mm"] / n).layer_thickness_mm
        areas = entry["area_mm2_by_energy_J"]
        return layer, {(c, E): np.mean(a) for c, rows in areas.items() for E, a in rows}

    for name in ("liv", "yamada", "sasikumar"):
        used = [x for x in sources[name]["laminates"] if x.get("used", True)]
        (reference,) = [laminate(x) for x in used if x.get("reference")]
        for x in used:
            if not x.get("reference"):
                add(name, reference, laminate(x))

    def dataset(name, labels):
        cases = json.loads((VALIDATION / f"datasets/{name}.json").read_text())["cases"]
        out = []
        for label in labels:
            by_energy: dict = {}
            for c in cases:
                if c["layup_label"] == label:
                    by_energy.setdefault(("dry", c["impact_energy_J"]), []).append(
                        c["measured_dpa_mm2"]
                    )
                    layer = _lam(c["layup_deg"], c["ply_thickness_mm"]).layer_thickness_mm
            out.append((layer, {k: np.mean(v) for k, v in by_energy.items()}))
        return out

    single, twos, fours = dataset(
        "gonzalez_as4_8552_cai", ["QI32", "QI32 clustered x2", "QI32 clustered x4"]
    )
    add("gonzalez", single, twos)
    add("gonzalez", single, fours)
    ss, ps = dataset("sun_hallett_im7_8552_cai", ["Ss QI", "Ps QI, plies blocked x2"])
    ps[1].update(laminate(sources["sun_hallett_20J"]["laminates"][0])[1])
    add("sun_hallett", ss, ps)
    return pairs


@pytest.fixture(scope="module")
def areas():
    return _areas()


def _typical_error(pairs, limit):
    """Typical factor between the rule and the measured ratios, every source
    the same (``limit`` ``None``: no rule)."""

    def rule(layer):
        return 1.0 if limit is None else max(1.0, layer / limit)

    logs = [
        np.mean([abs(np.log(rule(thick) / rule(ref) / ratio)) for ref, thick, ratio in rows])
        for rows in pairs.values()
    ]
    return float(np.exp(np.mean(logs)))


def _best(pairs):
    limits = np.linspace(0.12, 0.60, 97)
    return float(limits[np.argmin([_typical_error(pairs, t) for t in limits])])


def test_what_was_measured(areas):
    ratios: dict = {}
    for source, rows in areas.items():
        for _, thick, ratio in rows:
            # Off the 0.725 mm tie, which rounds up or down with the Python version.
            ratios.setdefault(f"{source} {thick + 1e-6:.2f} mm", []).append(np.log(ratio))
    assert {k: float(np.exp(np.mean(v))) for k, v in ratios.items()} == pytest.approx(
        {
            "yamada 0.27 mm": 0.55,
            "sun_hallett 0.25 mm": 1.10,
            "sasikumar 0.26 mm": 3.34,
            "gonzalez 0.36 mm": 1.61,
            "liv 0.55 mm": 2.35,
            "gonzalez 0.73 mm": 2.65,
        },
        abs=0.01,
    )


def test_the_limit_is_the_fit_of_the_measured_areas(areas):
    limit = MATERIAL_LIBRARY["AS4/8552"].olsson_layer_thickness_mm
    assert _typical_error(areas, None) == pytest.approx(2.06, abs=0.01)
    assert _typical_error(areas, limit) == pytest.approx(1.65, abs=0.01)
    assert _typical_error(areas, limit) < 1.02 * _typical_error(areas, _best(areas))
    # Whichever source is left out, the limit stays near, and the source left
    # out is predicted better on the whole than without the rule.
    ruled, plain = [], []
    for source in areas:
        rest = {s: rows for s, rows in areas.items() if s != source}
        best = _best(rest)
        assert 0.21 < best < 0.28
        ruled.append(np.log(_typical_error({source: areas[source]}, best)))
        plain.append(np.log(_typical_error({source: areas[source]}, None)))
    assert np.exp(np.mean(ruled)) == pytest.approx(1.74, abs=0.02)
    assert np.exp(np.mean(plain)) == pytest.approx(2.06, abs=0.01)
