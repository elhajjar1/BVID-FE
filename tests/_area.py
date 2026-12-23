"""Material cards for tests that need an older damage area (issue #232) or
fe3d damage zone (issue #235)."""

from __future__ import annotations

from dataclasses import replace

from bvidfe.core.material import MATERIAL_LIBRARY, OrthotropicMaterial

#: fe3d's damage zone before issue #235: one factor whatever the impact.
FORMER_ZONE = {"fe3d_zone_inplane_factor": 0.13, "fe3d_zone_severity_exponent": 0.0}


def former_zone(name: str = "IM7/8552", **changes) -> OrthotropicMaterial:
    """The preset ``name`` with fe3d's damage zone of before issue #235, for
    tests pinned bit for bit to an earlier version of the code."""
    return replace(MATERIAL_LIBRARY[name], **{**FORMER_ZONE, **changes})


def area_from_zero(name: str = "IM7/8552", **changes) -> OrthotropicMaterial:
    """The preset ``name`` with the damage area of the default card before
    issue #232: growing from zero at the onset (``olsson_onset_share`` = 0,
    ``olsson_alpha`` = 0.0855), and with fe3d's damage zone of before issue
    #235.

    For tests pinned bit for bit to an earlier version of the code, whose
    damage states must not move with the area law, and for tests that need
    delamination growth to take over from the Soutis bound: with the area
    stepping at the onset the bound is lower there and seldom lets it on
    IM7/8552."""
    return former_zone(name, **{"olsson_alpha": 0.0855, "olsson_onset_share": 0.0, **changes})
