"""Material cards for tension-after-impact tests (issue #229)."""

from __future__ import annotations

from dataclasses import replace

from bvidfe.core.material import MATERIAL_LIBRARY, OrthotropicMaterial


def small_hole(name: str = "IM7/8552") -> OrthotropicMaterial:
    """The preset ``name`` with its TAI hole kept at its smallest:
    ``tai_notch_fraction`` of the footprint width, with no growth with the
    impact energy or the dent, as before issue #229.

    For tests of what happens around a hole below the mesh or beside the
    growth channel (the fe3d notch, the biaxial factor at a small hole, a
    delamination that grows in tension), which the grown hole would hide."""
    return replace(MATERIAL_LIBRARY[name], tai_hole_slope_mm=0.0, tai_dent_hole_mm=0.0)
