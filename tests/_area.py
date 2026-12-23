"""Material cards for tests that need the damage area of an older rule (issue #232)."""

from __future__ import annotations

from dataclasses import replace

from bvidfe.core.material import MATERIAL_LIBRARY, OrthotropicMaterial


def area_from_zero(name: str = "IM7/8552", **changes) -> OrthotropicMaterial:
    """The preset ``name`` with the damage area of the default card before
    issue #232: growing from zero at the onset (``olsson_onset_share`` = 0,
    ``olsson_alpha`` = 0.0855).

    For tests pinned bit for bit to an earlier version of the code, whose
    damage states must not move with the area law, and for tests that need
    delamination growth to take over from the Soutis bound: with the area
    stepping at the onset the bound is lower there and seldom lets it on
    IM7/8552."""
    return replace(
        MATERIAL_LIBRARY[name], **{"olsson_alpha": 0.0855, "olsson_onset_share": 0.0, **changes}
    )
