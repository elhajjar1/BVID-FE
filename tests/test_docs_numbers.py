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


def _knockdowns(layup, panel, energy_J, material="IM7/8552"):
    """(empirical, semi_analytical) of a panel with 0.152 mm plies."""
    impact = ImpactEvent(energy_J, ImpactorGeometry(), mass_kg=5.5)
    return [
        BvidAnalysis(
            AnalysisConfig(
                material=material,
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


IM7, AS4 = "IM7/8552", "AS4/3501-6"


@pytest.mark.parametrize(
    "material, layup, panel, energies, quote",
    [
        # "The delamination growth stress": semi-analytical tier.
        (IM7, QI8, SMALL, [0.85], "0.92 J ({s0:.3f} against {e0:.3f} at 0.85 J)"),
        (IM7, CROSS8, SMALL, [0.9], "1.3 J ({s0:.3f} against {e0:.3f} at 0.9 J)"),
        (IM7, QI8, SMALL, [1.5], "At 1.5 J both keep {s0:.3f} in both tiers"),
        (IM7, CROSS8, SMALL, [1.5], "At 1.5 J both keep {s0:.3f} in both tiers"),
        (AS4, QI8, SMALL, [3], "to about 7 J ({s0:.3f} against {e0:.3f} at 3 J)"),
        (AS4, CROSS8, SMALL, [5], "to about 14 J ({s0:.3f} against {e0:.3f} at 5 J)"),
        # "Cross-tier numbers and silent fallbacks".
        (IM7, CROSS8, SMALL, [0.9], "({s0:.3f} against empirical {e0:.3f} at 0.9 J)"),
        (
            IM7,
            QI8 * 2,
            LARGE,
            [5, 6, 10, 15, 20],
            "({s0:.3f}/{s1:.3f}/{s2:.3f}/{s3:.3f}/{s4:.3f} at 5/6/10/15/20 J, the same on every",
        ),
        (
            AS4,
            QI8,
            SMALL,
            [3, 10],
            "({s0:.3f} against empirical {e0:.3f} at 3 J; Soutis at 10 J, {s1:.3f})",
        ),
        (
            AS4,
            CROSS8,
            SMALL,
            [5, 15],
            "({s0:.3f} against empirical {e0:.3f} at 5 J; Soutis at 15 J, {s1:.3f})",
        ),
        (AS4, QI8 * 2, LARGE, [5], "panel at 4 to 6 J ({s0:.3f} against {e0:.3f} at 5 J)"),
    ],
)
def test_quoted_knockdowns_are_current(material, layup, panel, energies, quote):
    values = {}
    for i, energy_J in enumerate(energies):
        values[f"e{i}"], values[f"s{i}"] = _knockdowns(layup, panel, float(energy_J), material)
    expected = quote.format(**values)
    page = " ".join(PAGE.read_text(encoding="utf-8").split())
    assert expected in page, f"docs/physics_models.md should say: {expected}"


@pytest.mark.parametrize(
    "material, layup, panel, quote, growth, soutis",
    [
        (IM7, QI8, SMALL, "QI from 0.84 to 0.92 J", (0.84, 0.91), (0.93, 1.5, 4.0)),
        (IM7, CROSS8, SMALL, "cross-ply [0/90]2s from 0.79 to 1.3 J", (0.8, 1.25), (1.35, 2.0)),
        (IM7, QI8 * 2, LARGE, "On a 16-ply [0/45/-45/90]s × 2", (), (4.25, 4.5, 6.0, 8.0)),
        (IM7, QI16_4, SMALL, "on 16-ply [0/45/-45/90]4", (), (3.3, 5.0)),
        (AS4, QI8, SMALL, "from the onset to about 7 J", (0.65, 3.0, 7.0), (7.5, 10.0)),
        (AS4, CROSS8, SMALL, "to about 14 J", (0.65, 5.0, 13.5), (14.5,)),
        (AS4, QI16_4, SMALL, "its 16-ply [0/45/−45/90]4 panel", (), (3.0, 5.0)),
        (AS4, QI8 * 2, LARGE, "200×150 mm panel at 4 to 6 J", (4.0, 6.0), (10.0,)),
    ],
)
def test_quoted_growth_governed_ranges_are_current(material, layup, panel, quote, growth, soutis):
    assert quote in " ".join(PAGE.read_text(encoding="utf-8").split())
    for energy_J in growth:
        empirical, semi = _knockdowns(layup, panel, energy_J, material)
        assert semi < empirical, energy_J
    for energy_J in soutis:
        empirical, semi = _knockdowns(layup, panel, energy_J, material)
        assert semi == empirical, energy_J
