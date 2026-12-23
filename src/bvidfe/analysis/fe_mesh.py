"""Structured hex mesh builder for the 3D FE tier.

Generates a regular brick mesh of the full panel with per-element ply
assignment and damage-aware stiffness reduction. The stiffness-reduction
approach (per-element factors inside delamination footprints) is a
simplification of zero-thickness cohesive surfaces, used for the
first-ply-failure solve. True cohesive surfaces are not implemented.

Damage is represented by TWO per-element factors on the ply's moduli. They
divide the matching diagonal terms of the 6x6 ply-frame compliance and
leave its Poisson terms alone (fe_tier._damaged_stiffness), so the damaged
stiffness is positive definite for any factors in (0, 1]:

  - `damage_factors[e]`            — out-of-plane (OOP) factor in (0, 1].
                                     Scales E33, G23 and G13. Reduced to
                                     DAMAGE_OOP_FACTOR in the elements of
                                     the two plies bounding a delaminated
                                     interface (every element layer of
                                     both) with their centroid inside
                                     that delamination's footprint, and
                                     in the fiber-break core.

  - `in_plane_damage_factors[e]`   — in-plane factor in (0, 1]. Scales
                                     E11, E22 and G12 in compression,
                                     E22 and G12 in tension. Reduced to
                                     zone_inplane_factor (the material's
                                     factor, lower for a more severe
                                     impact) through
                                     the thickness inside the union of
                                     the delamination footprints (the
                                     damage zone), interpolated by the
                                     fraction of the element's area
                                     inside it, and multiplied by
                                     DAMAGE_FIBER_BREAK_INPLANE_FACTOR
                                     inside the fiber-break core (within
                                     `fiber_break_radius_mm` of any
                                     delamination centroid, or of the
                                     panel centre without delaminations).

  - `fiber_tension_factors[e]`     — factor in (0, 1] on the fibre-
                                     direction modulus E11 (ply frame)
                                     when fe3d loads the panel in
                                     tension: the fibre-damage variable
                                     of the tension path. 1 everywhere
                                     `apply_damage` builds: the damage
                                     zone's delaminations and matrix
                                     cracks cut no fibres, and the
                                     broken fibres of the fiber-break
                                     core are fe3d TAI's sub-mesh
                                     fibre-damage hole, not a softened
                                     core (fe_tier.tai_fibre_damage_hole;
                                     issue #164). Compression ignores
                                     it: there E11 takes the in-plane
                                     factor.

The two factors separate the interlaminar and in-plane effects of impact
damage. A delaminated interface loses its bond, so the through-thickness
stiffness (E33, G13, G23) drops sharply there (O'Brien 1982; Pavier & Clarke 1995). The damage zone as a
whole also carries matrix cracks and fibre damage in every ply, which
lowers its in-plane stiffness: it is modelled as a soft inclusion over
the projected damage area (Soutis & Curtis 1996), the same footprint the
empirical tier's Soutis model uses. Without it the in-plane stress field
under in-plane load was the same with and without damage, and fe3d
first-ply failure could not see the impact. Inside the fiber-break core
under the impact site, fibers are broken in addition to interlaminar
separation (Camanho & Davila 2007; Maimi et al. 2007): a second damage
mode on top of the zone's, so its factor multiplies the zone's,
(1 - d) = (1 - d_zone) (1 - d_core), and a core never stiffens an element
(it used to replace the zone's factor with a larger one, issue #206). A
damage state without delaminations gives its core no position; it is then
at the panel centre, the default impact location. The core takes
elements by their centre, and a core smaller than an element (the C-scan
cores of a few mm against 5 mm elements) can hold none: `apply_damage`
then warns (FiberBreakCoreUnmeshedWarning). In tension that costs
nothing, since the core's fibre damage is the hole; in compression the
core then softens nothing beyond the zone.

The zone's in-plane factor depends on the sign of the fibre load. In
compression it scales E11, E22 and G12: delaminated sublaminates
buckle and matrix-cracked plies lose the lateral support that keeps the
fibres from kinking, and the factor is fitted to measured CAI. In tension
the fibres of the zone are intact and carry load as before, so only its
matrix-dominated moduli E22 and G12 take the factor and E11 keeps its
pristine value, as in
continuum damage models that give fibre tension its own damage variable,
set only by fibre failure (Matzenmiller, Lubliner & Taylor 1995; Maimi et
al. 2007), and in ply-discount analysis (E11 kept, E22 and G12
discounted). See fe_tier._build_elements.

The previous unified `DAMAGE_STIFFNESS_FACTOR = 0.30` (applied uniformly
to every entry of `_C_global` in `fe_tier._build_elements`) over-penalised
in-plane stiffness in delaminated zones — its docstring already noted
that "the plies themselves are intact (so in-plane load-carrying is
mostly preserved)", but the code did not honour that. The two factors
were first applied as a mask on the stiffness terms, with the in-plane /
through-thickness coupling scaled by the out-of-plane factor. In a zone
ply that bounds no delamination that coupling stayed whole, and with the
through-thickness strain free the ply's transverse stiffness was negative
for four of the six presets (issue #205). Tension moved to the compliance
first, compression with #205.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import List, Optional, cast

import numpy as np

from bvidfe._diagnostics import warn
from bvidfe.analysis.config import AnalysisConfig, MeshParams
from bvidfe.core.laminate import _normalise_ply_thicknesses
from bvidfe.core.material import MATERIAL_LIBRARY
from bvidfe.damage.state import DamageState, DelaminationEllipse
from bvidfe.impact.dent_model import impact_severity

# Out-of-plane stiffness fraction at delaminated interfaces. Representative
# of the post-delamination through-thickness / transverse-shear modulus
# loss reported in Bolotin (2001) review and Sun & Tao (1998).
DAMAGE_OOP_FACTOR = 0.05

# In-plane stiffness fraction that the fiber-break core's broken fibers and
# crushed matrix leave, on top of the damage zone's factor (the two
# multiply). Representative of the fiber-direction damage-saturation
# values in Camanho & Davila 2007 / Maimi et al. 2007 for CFRP. Not
# calibrated: no calibration coupon gives a core.
DAMAGE_FIBER_BREAK_INPLANE_FACTOR = 0.30

# In-plane stiffness fraction of the damage zone (soft inclusion over the
# projected damage area, every ply), at the reference impact severity
# ZONE_REFERENCE_SEVERITY, and of a damage state without an impact energy. It
# is OrthotropicMaterial.fe3d_zone_inplane_factor; this is its default
# (apply_damage's too). The zone's strengths drop with it (strain
# equivalence, see fe_tier._failure_stress_material). Under tension it
# scales only the matrix-dominated terms: the fibre-direction stiffness,
# and so the fibre tension strength, stay intact (fiber_tension_factors).
#
# The factor falls with the severity S = E / h^1.5 of the impact
# (zone_inplane_factor; issue #235). Fitted to the factor at which fe3d (5 mm
# mesh, delaminations kept inside the impact window) gives the measured CAI
# strength of 33 coupons at their C-scan area: Gonzalez et al. 12 and NCAMP
# 1 (AS4/8552; NCAMP at Falco et al.'s area for its layup), Sun & Hallett 12
# and Lovejoy & Scotti 4 (IM7/8552), Portanova 4 (AS4/3501-6). Log least
# squares: 0.189 at 2.5 J/mm^1.5 and an exponent of 0.39; 90% intervals
# 0.18-0.20 and 0.29-0.51. It falls within each laboratory that varied the
# energy. The mean error at measured areas is 6.5% (7.5% on a laboratory left
# out of the fit), against 12.8% for the best single factor left out the same
# way and 14.3% with the values before, one per material: 0.21 for AS4/8552
# and 0.13, fitted to Lovejoy & Scotti, for the others. Lovejoy & Scotti come
# out 12% too strong: the severity explains part of their low factors, 0.12 to
# 0.16, not all of it. See validation/README.md (fe3d damage-zone factor),
# validation/fit_fe3d_zone.py and validation/fe3d_zone/.
DAMAGE_ZONE_INPLANE_FACTOR = 0.19

# Severity (J/mm^1.5) at which the material's factor holds, and the range of
# the fitted coupons: the factor is held at its value there outside it.
ZONE_REFERENCE_SEVERITY = 2.5
ZONE_TESTED_SEVERITY = (0.75, 4.8)

# Sub-sampling grid (per side) for the fraction of an element's area inside
# the damage zone. A binary centroid test moved whole elements in or out of
# the zone as the mesh changed, a staircase that alone shifted the cross-ply
# knockdown by ~25% between 5 and 2.5 mm meshes.
ZONE_FRACTION_SAMPLES = 6


class FiberBreakCoreUnmeshedWarning(UserWarning):
    """A damage state's fiber-break core (``fiber_break_radius_mm``) holds
    no element centre, so the mesh softens no element for it. In tension
    the broken fibres are still fe3d TAI's fibre-damage hole, whose radius
    is at least the core's; in compression the core softens nothing beyond
    the damage zone. Recorded in ``AnalysisResults.warnings``."""


def estimate_fe_mesh_size(config: AnalysisConfig) -> dict:
    """Return a dict with n_elements, n_nodes, n_dof for a would-be fe_mesh build.

    Also ``nx``, ``ny`` and ``nz`` (elements along x, y and through the
    thickness). Cheap (no mesh is built): use it to check a config against
    ``fe_tier.FE3D_MAX_DOF`` BEFORE running the analysis."""
    nz, ny, nx = element_grid_shape(config)
    n_elements = nx * ny * nz
    n_nodes = (nx + 1) * (ny + 1) * (nz + 1)
    n_dof = 3 * n_nodes
    return {
        "n_elements": n_elements,
        "n_nodes": n_nodes,
        "n_dof": n_dof,
        "nx": nx,
        "ny": ny,
        "nz": nz,
    }


@dataclass
class FeMesh:
    """Structured hex mesh with per-element ply/damage metadata."""

    node_coords: np.ndarray  # (n_nodes, 3)
    element_connectivity: np.ndarray  # (n_elements, 8) node indices
    element_dof_maps: List[np.ndarray]  # length n_elements, each (24,)
    ply_indices: np.ndarray  # (n_elements,) int
    ply_angles_deg: np.ndarray  # (n_elements,) float
    damage_factors: np.ndarray  # (n_elements,) out-of-plane factor in (0, 1]
    in_plane_damage_factors: np.ndarray  # (n_elements,) in-plane factor in (0, 1]
    # (n_elements,) factor on the ply-frame fibre-direction stiffness under
    # tension, in (0, 1]: 1 from apply_damage (the broken fibres are fe3d
    # TAI's sub-mesh hole, see the module docstring)
    fiber_tension_factors: np.ndarray
    n_nodes: int = field(init=False)
    n_elements: int = field(init=False)
    n_dof: int = field(init=False)

    def __post_init__(self) -> None:
        self.n_nodes = self.node_coords.shape[0]
        self.n_elements = self.element_connectivity.shape[0]
        self.n_dof = 3 * self.n_nodes


def _points_in_ellipse(x: np.ndarray, y: np.ndarray, ellipse: DelaminationEllipse) -> np.ndarray:
    """Boolean mask of the points (x, y) inside the ellipse footprint.

    cos/sin of the orientation are evaluated once (not once per point).
    """
    c = math.cos(math.radians(-ellipse.orientation_deg))
    s = math.sin(math.radians(-ellipse.orientation_deg))
    dx = x - ellipse.centroid_mm[0]
    dy = y - ellipse.centroid_mm[1]
    xr = c * dx - s * dy
    yr = s * dx + c * dy
    return (xr / ellipse.major_mm) ** 2 + (yr / ellipse.minor_mm) ** 2 <= 1.0


@dataclass
class FeMeshSkeleton:
    """Damage-independent part of a structured FE mesh.

    Built once per configuration by ``build_fe_mesh_skeleton`` and reused
    across every iteration of a parametric sweep, where only the damage
    state changes. ``apply_damage`` fills in the per-element damage factors
    cheaply and returns a full :class:`FeMesh`.
    """

    node_coords: np.ndarray
    element_connectivity: np.ndarray
    element_dof_maps: List[np.ndarray]
    ply_indices: np.ndarray
    ply_angles_deg: np.ndarray
    centroid_x: np.ndarray  # (n_elements,) element centroid x
    centroid_y: np.ndarray  # (n_elements,) element centroid y
    cz_bot: np.ndarray  # (n_elements,) element bottom z
    cz_top: np.ndarray  # (n_elements,) element top z
    # Cumulative z position of every ply boundary, length n_plies + 1.
    # ply_top_z[k] is the bottom face of ply k; ply_top_z[k+1] its top
    # face (== the z of interface k). Carries per-ply thickness so
    # non-uniform laminates lay out the through-thickness grid correctly.
    ply_top_z: np.ndarray


def element_grid_shape(config: AnalysisConfig) -> tuple[int, int, int]:
    """``(nz, ny, nx)`` of the structured mesh: element ``e`` sits at
    ``e = k*(ny*nx) + j*nx + i``, so a per-element array reshapes to it."""
    mesh = config.mesh if config.mesh is not None else MeshParams()
    nx = max(1, math.ceil(config.panel.Lx_mm / mesh.in_plane_size_mm))
    ny = max(1, math.ceil(config.panel.Ly_mm / mesh.in_plane_size_mm))
    return len(config.layup_deg) * mesh.elements_per_ply, ny, nx


def build_fe_mesh_skeleton(config: AnalysisConfig) -> FeMeshSkeleton:
    """Build the damage-independent skeleton of the structured brick mesh.

    Connectivity and DOF maps are produced with pure numpy index arithmetic
    (no per-element Python loop), matching the element ordering
    ``elem = k*(ny*nx) + j*nx + i`` and the Abaqus hex node convention used
    by the original triple-loop builder exactly.
    """
    panel = config.panel
    layup = config.layup_deg
    n_plies = len(layup)
    mesh = config.mesh if config.mesh is not None else MeshParams()

    # Resolve per-ply thicknesses: a scalar applies uniformly, a sequence
    # gives one thickness per ply (length must equal n_plies).
    raw_t = config.ply_thickness_mm
    if isinstance(raw_t, (list, tuple, np.ndarray)):
        ply_thicknesses = [float(t) for t in raw_t]
    else:
        # A scalar here; the isinstance check above cannot narrow the
        # ``float | Sequence[float]`` annotation for mypy.
        ply_thicknesses = [float(cast(float, raw_t))] * n_plies
    # Cumulative ply-boundary z positions (length n_plies + 1).
    ply_top_z = np.empty(n_plies + 1, dtype=float)
    ply_top_z[0] = 0.0
    for k, t in enumerate(ply_thicknesses):
        ply_top_z[k + 1] = ply_top_z[k] + t

    Lx, Ly = panel.Lx_mm, panel.Ly_mm
    nz, ny, nx = element_grid_shape(config)

    # Nodes on a regular x-y grid; the z-grid follows per-ply thicknesses so
    # ply boundaries (and therefore interfaces) align exactly with element
    # faces. Each ply is subdivided into ``elements_per_ply`` equal-height
    # elements, so element height varies between plies but is constant
    # within a ply. For a uniform laminate this reproduces the previous
    # ``np.linspace(0, n_plies*h, nz+1)`` grid exactly.
    x_nodes = np.linspace(0.0, Lx, nx + 1)
    y_nodes = np.linspace(0.0, Ly, ny + 1)
    z_segments = [np.array([0.0])]
    for ply_i in range(n_plies):
        z_segments.append(
            np.linspace(
                ply_top_z[ply_i],
                ply_top_z[ply_i + 1],
                mesh.elements_per_ply + 1,
            )[1:]
        )
    z_nodes = np.concatenate(z_segments)
    node_coords = np.array(
        [[x, y, z] for z in z_nodes for y in y_nodes for x in x_nodes],
        dtype=float,
    )

    nxp1 = nx + 1
    nyp1 = ny + 1
    layer = nxp1 * nyp1  # nodes per k-layer

    # Element (i, j, k) grid in the original loop order: k outer, j, i inner.
    kk_grid, jj_grid, ii_grid = np.meshgrid(
        np.arange(nz), np.arange(ny), np.arange(nx), indexing="ij"
    )
    ii = ii_grid.ravel()
    jj = jj_grid.ravel()
    kk = kk_grid.ravel()  # length n_elements, ordered elem = k*(ny*nx) + j*nx + i

    def _nid(i: np.ndarray, j: np.ndarray, k: np.ndarray) -> np.ndarray:
        return k * layer + j * nxp1 + i

    # Connectivity (Abaqus hex convention), same 8-node ordering as before.
    connectivity = np.empty((ii.shape[0], 8), dtype=int)
    connectivity[:, 0] = _nid(ii, jj, kk)
    connectivity[:, 1] = _nid(ii + 1, jj, kk)
    connectivity[:, 2] = _nid(ii + 1, jj + 1, kk)
    connectivity[:, 3] = _nid(ii, jj + 1, kk)
    connectivity[:, 4] = _nid(ii, jj, kk + 1)
    connectivity[:, 5] = _nid(ii + 1, jj, kk + 1)
    connectivity[:, 6] = _nid(ii + 1, jj + 1, kk + 1)
    connectivity[:, 7] = _nid(ii, jj + 1, kk + 1)

    ply_idx_all = kk // mesh.elements_per_ply
    ply_indices = ply_idx_all.astype(int)
    layup_arr = np.asarray(layup, dtype=float)
    ply_angles = layup_arr[ply_idx_all]

    # dof_map[e] = [3*n + d for n in connectivity[e] for d in (0,1,2)]
    dof_maps_arr = (3 * connectivity[:, :, None] + np.arange(3)[None, None, :]).reshape(
        connectivity.shape[0], 24
    )
    element_dof_maps: List[np.ndarray] = [np.array(row, dtype=int) for row in dof_maps_arr]

    # Element centroids / through-thickness extents (identical floats to
    # the original 0.5*(x_nodes[i]+x_nodes[i+1]) etc.).
    cx_grid = 0.5 * (x_nodes[:-1] + x_nodes[1:])  # (nx,)
    cy_grid = 0.5 * (y_nodes[:-1] + y_nodes[1:])  # (ny,)
    centroid_x = cx_grid[ii]
    centroid_y = cy_grid[jj]
    cz_bot = z_nodes[kk]
    cz_top = z_nodes[kk + 1]

    return FeMeshSkeleton(
        node_coords=node_coords,
        element_connectivity=connectivity,
        element_dof_maps=element_dof_maps,
        ply_indices=ply_indices,
        ply_angles_deg=ply_angles,
        centroid_x=centroid_x,
        centroid_y=centroid_y,
        cz_bot=cz_bot,
        cz_top=cz_top,
        ply_top_z=ply_top_z,
    )


def _zone_area_fraction(skeleton: FeMeshSkeleton, damage: DamageState) -> np.ndarray:
    """Fraction of each element's x-y area inside the union of the
    delamination footprints, sampled on a ``ZONE_FRACTION_SAMPLES``-square
    grid per element. The zone runs through the thickness, so it is
    evaluated on the bottom layer of elements and repeated up the stack."""
    n_elem = skeleton.element_connectivity.shape[0]
    n_layer = int(np.count_nonzero(skeleton.cz_bot == skeleton.cz_bot.min()))
    # Nodes 0 and 2 are the (x_min, y_min) and (x_max, y_max) corners.
    lo = skeleton.node_coords[skeleton.element_connectivity[:n_layer, 0], :2]
    hi = skeleton.node_coords[skeleton.element_connectivity[:n_layer, 2], :2]
    t = (np.arange(ZONE_FRACTION_SAMPLES) + 0.5) / ZONE_FRACTION_SAMPLES
    inside = np.zeros(n_layer)
    for a in t:
        for b in t:
            px = lo[:, 0] + a * (hi[:, 0] - lo[:, 0])
            py = lo[:, 1] + b * (hi[:, 1] - lo[:, 1])
            hit = np.zeros(n_layer, dtype=bool)
            for ell in damage.delaminations:
                hit |= _points_in_ellipse(px, py, ell)
            inside += hit
    return (inside / t.size**2)[np.arange(n_elem) % n_layer]


def _fibre_damage_centres(
    mesh: FeMeshSkeleton | FeMesh, damage: DamageState
) -> list[tuple[float, float]]:
    """Centres (x, y) of the broken fibres (the fiber-break core and fe3d
    TAI's fibre-damage hole): the delamination centroids, or the panel
    centre for a damage state without delaminations, which gives no
    position. That is where an impact with no location lands
    (``ImpactEvent.location_xy_mm=None``) and where the closed-form
    tiers' finite-width correction puts the hole."""
    if damage.delaminations:
        return [ell.centroid_mm for ell in damage.delaminations]
    x, y = 0.5 * (mesh.node_coords[:, :2].min(axis=0) + mesh.node_coords[:, :2].max(axis=0))
    return [(float(x), float(y))]


def fibre_damage_hole_elements(
    mesh: FeMeshSkeleton | FeMesh, damage: DamageState, radius_mm: float
) -> np.ndarray:
    """Boolean mask of the elements whose x-y footprint overlaps a disk of
    ``radius_mm`` about any delamination centroid (the panel centre without
    delaminations), in every ply: the elements under fe3d TAI's
    fibre-damage hole (see ``fe_tier._tai_fibre_damage_notch``). None for
    ``radius_mm <= 0``."""
    # Nodes 0 and 2 are the (x_min, y_min) and (x_max, y_max) corners.
    lo = mesh.node_coords[mesh.element_connectivity[:, 0], :2]
    hi = mesh.node_coords[mesh.element_connectivity[:, 2], :2]
    hit = np.zeros(lo.shape[0], dtype=bool)
    if radius_mm <= 0:
        return hit
    for centre in _fibre_damage_centres(mesh, damage):
        c = np.asarray(centre, dtype=float)
        # Distance from the centroid to the nearest point of each element.
        gap = np.clip(c, lo, hi) - c
        hit |= np.hypot(gap[:, 0], gap[:, 1]) < radius_mm
    return hit


def zone_severity(config: AnalysisConfig) -> Optional[float]:
    """Severity ``E / h ** 1.5`` (J/mm^1.5) of ``config``'s impact, ``None``
    for a damage state without an impact energy."""
    if config.impact is None:
        return None
    h = float(sum(_normalise_ply_thicknesses(config.ply_thickness_mm, len(config.layup_deg))))
    return impact_severity(config.impact.energy_J, h)


def zone_inplane_factor(config: AnalysisConfig) -> float:
    """The damage zone's in-plane factor for ``config``: its material's
    ``fe3d_zone_inplane_factor`` times ``(S / ZONE_REFERENCE_SEVERITY) **
    -fe3d_zone_severity_exponent``, at most 1, with ``S`` the severity of
    the impact held within ``ZONE_TESTED_SEVERITY`` (issue #235). Without an
    impact energy (a C-scan) it is ``fe3d_zone_inplane_factor`` itself. A
    preset name is looked up in ``MATERIAL_LIBRARY``."""
    material = config.material
    if isinstance(material, str):
        material = MATERIAL_LIBRARY[material]
    factor = float(material.fe3d_zone_inplane_factor)
    severity = zone_severity(config)
    if severity is None or material.fe3d_zone_severity_exponent == 0:
        return factor
    low, high = ZONE_TESTED_SEVERITY
    ratio = min(max(severity, low), high) / ZONE_REFERENCE_SEVERITY
    return min(1.0, factor * ratio**-material.fe3d_zone_severity_exponent)


def apply_damage(
    skeleton: FeMeshSkeleton,
    damage: DamageState,
    zone_inplane_factor: float = DAMAGE_ZONE_INPLANE_FACTOR,
) -> FeMesh:
    """Fill per-element damage factors onto a skeleton, returning a FeMesh.

    Out-of-plane reduction of the elements of the two plies bounding a
    delaminated interface whose centroid lies in its ellipse; in-plane
    reduction to ``zone_inplane_factor`` (``build_fe_mesh`` passes
    :func:`zone_inplane_factor` of the config; default
    ``DAMAGE_ZONE_INPLANE_FACTOR``) of every element overlapping any
    ellipse (the damage zone, all plies),
    interpolated by the fraction of its area inside the zone; then
    fiber-break-core reduction of the elements whose centre is within
    ``fiber_break_radius_mm`` of any delamination centroid (of the panel
    centre without delaminations): the in-plane factor is multiplied by
    ``DAMAGE_FIBER_BREAK_INPLANE_FACTOR``, on top of the zone's, and the
    out-of-plane one set to ``DAMAGE_OOP_FACTOR``. The core leaves
    ``fiber_tension_factors`` at 1: in tension its broken fibres are fe3d
    TAI's fibre-damage hole, whose radius is at least the core's
    (``fe_tier.tai_fibre_damage_hole``), so softening the fibres of the
    meshed core as well would count the same broken fibres twice (issue
    #164). Warns (``FiberBreakCoreUnmeshedWarning``) when the core
    holds no element centre. Raises ``ValueError`` for a
    ``zone_inplane_factor`` outside ``(0, 1]``.
    """
    if not 0.0 < zone_inplane_factor <= 1.0:
        raise ValueError(f"zone_inplane_factor must be in (0, 1] (got {zone_inplane_factor})")
    n_elem = skeleton.element_connectivity.shape[0]
    cx = skeleton.centroid_x
    cy = skeleton.centroid_y

    damage_factors = np.ones(n_elem, dtype=float)
    in_plane_damage_factors = np.ones(n_elem, dtype=float)
    # Delaminations and matrix cracks cut no fibres: under tension the
    # zone keeps its fibre-direction stiffness. Only broken fibres lower it.
    fiber_tension_factors = np.ones(n_elem, dtype=float)

    # OOP: every element of the two plies bounding a delaminated interface
    # (plies i and i + 1 for interface i) whose centroid lies in that
    # delamination's footprint. Selected by ply, not by element layer, so
    # the softened thickness is two plies at any elements_per_ply: the
    # interface coincides with an element face, and a test on the element's
    # z-extent took the one layer on each side, a thickness that halved
    # with each through-thickness refinement (issue #167). At the default
    # elements_per_ply = 1 the two are the same elements.
    oop_hit = np.zeros(n_elem, dtype=bool)
    ply = skeleton.ply_indices
    for ell in damage.delaminations:
        bounding = (ply == ell.interface_index) | (ply == ell.interface_index + 1)
        oop_hit |= bounding & _points_in_ellipse(cx, cy, ell)
    damage_factors[oop_hit] = DAMAGE_OOP_FACTOR
    # Damage zone: soft inclusion over the delamination footprints,
    # through the thickness. An element partly inside takes the
    # area-weighted factor.
    if damage.delaminations:
        frac = _zone_area_fraction(skeleton, damage)
        in_plane_damage_factors = 1.0 - frac * (1.0 - zone_inplane_factor)

    # Fiber-break core: within fiber_break_radius of any delamination
    # centroid → in-plane factor times the core's, on top of the zone's
    # (issue #206), and OOP forced to DAMAGE_OOP_FACTOR.
    # Not the fibre tension factor: the core's broken fibres are the TAI
    # hole (see the docstring).
    if damage.fiber_break_radius_mm > 0:
        fb_hit = np.zeros(n_elem, dtype=bool)
        r = damage.fiber_break_radius_mm
        for x0, y0 in _fibre_damage_centres(skeleton, damage):
            dx = cx - x0
            dy = cy - y0
            fb_hit |= np.sqrt(dx * dx + dy * dy) <= r
        if not fb_hit.any():
            # Element centres sit h / sqrt(2) from a node for square elements
            # of side h, and the impact point is usually a node.
            corners = skeleton.node_coords[skeleton.element_connectivity[0], :2]
            h = float((corners.max(axis=0) - corners.min(axis=0)).max())
            warn(
                f"fibre-break core of radius {r:.2f} mm holds no element centre on the "
                f"{h:g} mm mesh, so the mesh softens no element for it (in tension it is "
                f"still fe3d TAI's fibre-damage hole); an in-plane element size of about "
                f"{r * math.sqrt(2.0):.1f} mm or less would mesh it",
                FiberBreakCoreUnmeshedWarning,
                stacklevel=2,
            )
        damage_factors[fb_hit] = DAMAGE_OOP_FACTOR
        in_plane_damage_factors[fb_hit] *= DAMAGE_FIBER_BREAK_INPLANE_FACTOR

    return FeMesh(
        node_coords=skeleton.node_coords,
        element_connectivity=skeleton.element_connectivity,
        element_dof_maps=skeleton.element_dof_maps,
        ply_indices=skeleton.ply_indices,
        ply_angles_deg=skeleton.ply_angles_deg,
        damage_factors=damage_factors,
        in_plane_damage_factors=in_plane_damage_factors,
        fiber_tension_factors=fiber_tension_factors,
    )


def _skeleton_signature(config: AnalysisConfig) -> tuple:
    """Hashable signature of the mesh-defining (damage-independent) inputs.

    Two configs with equal signatures produce an identical skeleton, so the
    skeleton can be reused (e.g. across a ``sweep_energies`` run where only
    the damage state changes between iterations).
    """
    mesh = config.mesh if config.mesh is not None else MeshParams()
    raw_t = config.ply_thickness_mm
    if isinstance(raw_t, (list, tuple, np.ndarray)):
        t_sig: tuple = tuple(float(t) for t in raw_t)
    else:
        t_sig = (float(cast(float, raw_t)),)
    return (
        float(config.panel.Lx_mm),
        float(config.panel.Ly_mm),
        tuple(float(a) for a in config.layup_deg),
        t_sig,
        int(mesh.elements_per_ply),
        float(mesh.in_plane_size_mm),
    )


# Single-entry skeleton cache. A parametric sweep that varies only the
# damage state (sweep_energies) calls build_fe_mesh repeatedly with an
# identical mesh signature; caching the last skeleton makes those calls
# rebuild only the cheap per-element damage factors via apply_damage.
_SKELETON_CACHE: dict = {}


def build_fe_mesh(config: AnalysisConfig, damage: DamageState) -> FeMesh:
    """Build a structured brick mesh for the panel with per-element metadata.

    The mesh spans ``0 <= x <= Lx_mm``, ``0 <= y <= Ly_mm`` and the laminate
    thickness from ``z = 0`` (ply 0) upwards, at the resolution of
    ``config.mesh`` (``MeshParams()`` when ``None``); ``damage`` sets the
    per-element damage factors (see the module docstring), the damage
    zone's in-plane one from :func:`zone_inplane_factor`. The
    damage-independent skeleton of the last mesh is cached, so a sweep
    that changes only the damage rebuilds only the factors.

    Examples
    --------
    >>> from bvidfe import AnalysisConfig, DamageState, ImpactEvent, PanelGeometry
    >>> cfg = AnalysisConfig(material="IM7/8552", layup_deg=[0, 90, 90, 0],
    ...                      ply_thickness_mm=0.152, panel=PanelGeometry(150, 100),
    ...                      impact=ImpactEvent(energy_J=10.0))
    >>> mesh = build_fe_mesh(cfg, DamageState())
    >>> mesh.n_elements  # 30 x 20 elements in-plane, one per ply
    2400
    """
    sig = _skeleton_signature(config)
    skeleton = _SKELETON_CACHE.get(sig)
    if skeleton is None:
        skeleton = build_fe_mesh_skeleton(config)
        # Keep only the most recent skeleton (sweeps fix the mesh signature
        # for the whole run; this bounds memory to one mesh).
        _SKELETON_CACHE.clear()
        _SKELETON_CACHE[sig] = skeleton
    return apply_damage(skeleton, damage, zone_inplane_factor(config))
