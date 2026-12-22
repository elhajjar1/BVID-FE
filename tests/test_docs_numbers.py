"""The growth-governed knockdowns quoted in ``docs/physics_models.md`` are the
ones the code gives (issue #220: three of them predated the 2D blister).

Each quote is written from freshly computed knockdowns and must be in the
page as it stands. When a model change moves a number, the failure prints the
sentence to put there.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from bvidfe.analysis import AnalysisConfig, BvidAnalysis
from bvidfe.core.geometry import ImpactorGeometry, PanelGeometry
from bvidfe.impact.mapping import ImpactEvent

PAGE = Path(__file__).resolve().parent.parent / "docs" / "physics_models.md"

QI8 = [0, 45, -45, 90, 90, -45, 45, 0]
CROSS8 = [0, 90, 0, 90, 90, 0, 90, 0]  # [0/90]2s
QI16_4 = [0, 45, -45, 90] * 4
SMALL, LARGE = (150.0, 100.0), (200.0, 150.0)


def _knockdowns(layup, panel, energy_J):
    """(empirical, semi_analytical) of an IM7/8552 panel with 0.152 mm plies."""
    impact = ImpactEvent(energy_J, ImpactorGeometry(), mass_kg=5.5)
    return [
        BvidAnalysis(
            AnalysisConfig(
                material="IM7/8552",
                layup_deg=layup,
                ply_thickness_mm=0.152,
                panel=PanelGeometry(*panel),
                loading="compression",
                tier=tier,
                impact=impact,
            )
        )
        .run()
        .knockdown
        for tier in ("empirical", "semi_analytical")
    ]


@pytest.mark.parametrize(
    "layup, panel, energies, quote",
    [
        # "The delamination growth stress": semi-analytical tier.
        (QI8, SMALL, [4], "at 4 J ({s0:.3f} against {e0:.3f})"),
        (QI8 * 2, SMALL, [5], "at 5 J ({s0:.3f} against {e0:.3f})"),
        # "Cross-tier numbers and silent fallbacks".
        (QI8 * 2, LARGE, [6], "({s0:.3f} against empirical {e0:.3f} at 6 J"),
        (
            QI8 * 2,
            LARGE,
            [5, 10, 15, 20],
            "the Soutis bound governs at 5 J, {s0:.3f}, "
            "and at 10/15/20 J, {s1:.3f}/{s2:.3f}/{s3:.3f})",
        ),
        (
            QI8,
            SMALL,
            [3, 5],
            "({s0:.3f} against empirical {e0:.3f} at 3 J; Soutis at 5 J, {s1:.3f})",
        ),
        (
            CROSS8,
            SMALL,
            [1.5, 4],
            "({s0:.3f} against empirical {e0:.3f} at 1.5 J; Soutis at 4 J, {s1:.3f})",
        ),
        (QI16_4, SMALL, [5], "(16-ply at 5 J: {s0:.3f};"),
        ([0, 45, -45, 90] * 6, SMALL, [10], "24-ply at 10 J: {s0:.3f})"),
    ],
)
def test_quoted_knockdowns_are_current(layup, panel, energies, quote):
    values = {}
    for i, energy_J in enumerate(energies):
        values[f"e{i}"], values[f"s{i}"] = _knockdowns(layup, panel, float(energy_J))
    expected = quote.format(**values)
    page = " ".join(PAGE.read_text(encoding="utf-8").split())
    assert expected in page, f"docs/physics_models.md should say: {expected}"


@pytest.mark.parametrize(
    "layup, panel, quote, growth, soutis",
    [
        (QI8 * 2, LARGE, "at about 5.3–7.3 J", (5.5, 7.0), (5.0, 7.5)),
        (QI8, SMALL, "at about 1.2–4 J", (1.4, 3.8), (1.0, 4.2)),
        (CROSS8, SMALL, "at about 1.2–1.7 J", (1.4, 1.6), (1.0, 1.9)),
    ],
)
def test_quoted_growth_governed_ranges_are_current(layup, panel, quote, growth, soutis):
    assert quote in PAGE.read_text(encoding="utf-8")
    for energy_J in growth:
        empirical, semi = _knockdowns(layup, panel, energy_J)
        assert semi < empirical, energy_J
    for energy_J in soutis:
        empirical, semi = _knockdowns(layup, panel, energy_J)
        assert semi == empirical, energy_J
