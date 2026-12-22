"""Unit tests for ``bvidfe.viz.plotly_3d``."""

from __future__ import annotations

from collections import Counter

import numpy as np
import pytest

from bvidfe.analysis import AnalysisConfig, MeshParams
from bvidfe.analysis.fe_mesh import build_fe_mesh_skeleton
from bvidfe.core.geometry import PanelGeometry
from bvidfe.impact.mapping import ImpactEvent
from bvidfe.viz.plotly_3d import HEX_FACES, _boundary_faces


@pytest.mark.parametrize("n_plies, side_mm", [(1, 5.0), (3, 20.0)])
def test_boundary_faces_are_the_faces_of_one_element(n_plies, side_mm) -> None:
    """Checked, order included, against a count of every element face: the
    fe3d fields (``Fe3dPanelFields.boundary_faces``) use the array too."""
    cfg = AnalysisConfig(
        material="IM7/8552",
        layup_deg=[0.0] * n_plies,
        ply_thickness_mm=0.152,
        panel=PanelGeometry(side_mm, 2 * side_mm),
        impact=ImpactEvent(20.0),
        mesh=MeshParams(),
    )
    elements = build_fe_mesh_skeleton(cfg).element_connectivity
    faces = [(tuple(conn[f].tolist()), e) for e, conn in enumerate(elements) for f in HEX_FACES]
    owners = Counter(frozenset(nodes) for nodes, _ in faces)
    expected = [[*nodes, e] for nodes, e in faces if owners[frozenset(nodes)] == 1]
    got = _boundary_faces(elements)
    np.testing.assert_array_equal(got, np.array(expected))
    assert got.dtype == np.int64
