"""3D finite-element tier for BVID-FE.

The CAI residual is the minimum of two channels:
- first-ply failure on the damaged 3D mesh (this module's distinctive
  value: 3D stress states with per-element damage factors), LaRC05;
- the far-field stress at which the weakest buckled sublaminate grows its
  delamination (delegated to :mod:`bvidfe.analysis.semi_analytical`).

The TAI residual is first-ply failure alone, Tsai-Wu, with the damage
zone's fibre-direction stiffness intact (see below) and the broken fibres
under the impactor as the closed-form tiers' equivalent hole, a notch on
the stress of the elements under it (``_tai_fibre_damage_notch``).

First-ply failure: one linear static solve of the structured hex mesh
(:mod:`bvidfe.analysis.fe_mesh`) at a reference end strain along x, scaled
analytically to the load at which the failure index reaches 1. The damage
zone (every ply under the union of the delamination footprints) is softened
in-plane by ``fe_mesh.zone_inplane_factor`` (the material's
``fe3d_zone_inplane_factor``, lower for a more severe impact; the same factor
in CAI, TAI and the biaxial solves), each element weighted by
the fraction of its area inside the zone, and its elements see the effective
stress of strain equivalence. The softening acts on the ply compliance
(``_damaged_stiffness``), so it is positive definite for any factors. In
compression the factor scales E11, E22 and G12; in tension only the
matrix-dominated E22 and G12, since delaminations and matrix cracks cut no
fibres, so the zone's fibres keep their stiffness and tension strength. The failure index, in each ply's material
frame, is averaged over each element's Gauss points and then over a disk
of ``FPF_AVERAGING_RADIUS_MM`` (2.5 mm) in the same through-thickness
layer, each element weighted by its area inside the disk, before it is
checked against 1; at the default 5 mm mesh that disk holds only the
element itself. The
failure stress is the reaction force on the loaded edge over the gross
section. ``BvidAnalysis`` divides the damaged result by the same quantity
on the undamaged mesh and applies the ratio to the pristine strength; in
compression it then takes the lower of that and the growth stress, which
is already on the pristine scale and is not rescaled (issue #166).

Buckling onset (whole panel and sublaminate, Rayleigh-Ritz closed form) is
reported by :func:`fe3d_cai_buckling` but does not enter the residual.

Residual stiffness (issue #114): the same solve's loaded-edge reaction
force at the reference end strain, over the gross section and that strain,
is the panel's secant axial modulus (:func:`axial_secant_modulus`;
:func:`fe3d_cai_channels_and_modulus` and :func:`fe3d_tai_and_modulus`
return it beside the strength). ``BvidAnalysis`` divides the damaged value
by the undamaged one for the E11 knockdown, at no extra solve.

Biaxial in-plane loading (``AnalysisConfig.transverse_stress_ratio`` =
beta != 0, issue #115; experimental, not validated): each mesh gets a second
linear solve, between y platens with the x faces held
(:func:`~bvidfe.solver.boundary.transverse_platen_bcs`), and the two are
superposed so that the face-averaged reaction stresses are in the ratio
``sigma_y = beta sigma_x`` (``_ratio_displacement``); first-ply failure is
scaled along that ray as in the uniaxial solve, the growth channel is
``semi_analytical``'s biaxial one, and the TAI notch takes the empirical
tier's Lekhnitskii factor ``F(beta)``. ``beta == 0`` runs the one uniaxial
solve unchanged. The basis solves do not depend on beta, so
:func:`fe3d_basis_cache` lets several ratios share them.

Problems above ``FE3D_MAX_DOF`` degrees of freedom (150,000, or the
``BVIDFE_FE3D_MAX_DOF`` environment variable) raise :class:`FE3DSizeError`.
Stage timings go to stderr on the ``bvidfe.fe3d`` logger, at the level set
by ``BVIDFE_LOG_LEVEL`` (default ``INFO``).
"""

from __future__ import annotations

import logging
import os
import sys
import time
from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import astuple, dataclass
from typing import Iterator, List, Optional

import numpy as np
from scipy.ndimage import convolve

from bvidfe._types import _CRITERION_NAMES, CriterionName
from bvidfe.analysis.config import AnalysisConfig
from bvidfe.analysis.fe_mesh import (
    FeMesh,
    build_fe_mesh,
    element_grid_shape,
    estimate_fe_mesh_size,
    fibre_damage_hole_elements,
    zone_inplane_factor,
)
from bvidfe.core.laminate import Laminate
from bvidfe.damage.state import DamageState
from bvidfe.elements.hex8 import GeometryTable, Hex8Element, _T_sigma_z, build_geometry_table
from bvidfe.failure.larc05 import larc05_index, larc05_index_batch
from bvidfe.failure.puck import puck_index, puck_index_batch
from bvidfe.failure.soutis_openhole import (
    fibre_damage_tai,
    lekhnitskii_kt_infinity,
    tai_hole_radius_mm,
)
from bvidfe.failure.tsai_wu import tsai_wu_index, tsai_wu_index_batch
from bvidfe.analysis.semi_analytical import (
    SublaminateGrowth,
    find_critical_interface,
    panel_buckling_load,
    sublaminate_buckling_load,
    weakest_sublaminate_growth,
)
from bvidfe.solver.boundary import transverse_platen_bcs, uniaxial_x_bcs
from bvidfe.solver.static import solve_linear_static

# Module-level logger, one line per FE stage. As a library, bvidfe only adds
# a NullHandler; the CLI and the Streamlit app call enable_stderr_logging()
# so long runs stay observable from a terminal. Python API users opt in with
# that call or their own logging configuration.
_log = logging.getLogger("bvidfe.fe3d")
_log.addHandler(logging.NullHandler())

# Radius (mm) of the in-plane disk over which the failure index is averaged
# before first-ply failure is checked (average-stress criterion, Whitney &
# Nuismer 1974). A pointwise check has no length scale: at the re-entrant
# corners of the damage-zone footprint the stress is singular, so the
# pointwise failure load kept moving as the mesh was refined (cross-ply
# knockdown 0.175 / 0.223 / 0.211 at 5 / 2.5 / 2 mm, old damage template).
# Averaged over 2.5 mm, with the zone weighted by element area fraction and
# the disk by element overlap (_disk_kernel), the 8-ply cross-ply 15 J CAI
# knockdown is 0.167 / 0.168 / 0.163 at 5 / 2.5 / 2 mm (damage area about
# 1,540 mm^2): the fine meshes converge. A zone only a few elements across
# is under-resolved at 5 mm (about 25% high at about 710 mm^2 with earlier
# code), so use 2.5 mm or finer below about 1,000 mm^2. 2.5 mm is about the characteristic
# distance of CFRP notched strength (1-4 mm); at a 5 mm mesh the disk holds
# only the element itself.
FPF_AVERAGING_RADIUS_MM = 2.5


def _resolve_log_level(default: str = "INFO") -> int:
    """Resolve BVIDFE_LOG_LEVEL → numeric level, falling back to ``default``
    with a stderr warning when the value is not a recognised level name.

    Without this guard a typo (``BVIDFE_LOG_LEVEL=DUBG``) raised ValueError
    at module import time and prevented the package from being imported.
    """
    raw = os.environ.get("BVIDFE_LOG_LEVEL", default).upper()
    level = logging.getLevelName(raw)
    if isinstance(level, int):
        return level
    sys.stderr.write(
        f"[bvidfe] BVIDFE_LOG_LEVEL={raw!r} is not a valid log level "
        f"(use DEBUG/INFO/WARNING/ERROR/CRITICAL); defaulting to {default}.\n"
    )
    return logging.getLevelName(default)


def _resolve_max_dof(default: int = 150000) -> int:
    """Resolve BVIDFE_FE3D_MAX_DOF → positive int, falling back to ``default``
    with a stderr warning when the value is not a positive integer."""
    raw = os.environ.get("BVIDFE_FE3D_MAX_DOF")
    if raw is None:
        return default
    try:
        v = int(raw)
        if v <= 0:
            raise ValueError(f"must be > 0 (got {v})")
        return v
    except ValueError as exc:
        sys.stderr.write(
            f"[bvidfe] BVIDFE_FE3D_MAX_DOF={raw!r} is not a positive int "
            f"({exc}); defaulting to {default}.\n"
        )
        return default


class _StderrHandler(logging.StreamHandler):
    """StreamHandler that writes to whatever ``sys.stderr`` is at emit time
    (so a replaced or captured stderr never leaves it holding a closed
    stream)."""

    def __init__(self) -> None:
        super().__init__(sys.stderr)

    @property  # type: ignore[override]
    def stream(self):
        return sys.stderr

    @stream.setter
    def stream(self, value) -> None:
        pass


def enable_stderr_logging() -> None:
    """Send ``bvidfe.fe3d`` stage logs to stderr at ``BVIDFE_LOG_LEVEL``
    (default INFO). Idempotent: repeated calls add one handler only."""
    if not any(isinstance(h, _StderrHandler) for h in _log.handlers):
        h = _StderrHandler()
        h.setFormatter(logging.Formatter("[bvidfe.fe3d %(asctime)s] %(message)s", "%H:%M:%S"))
        _log.addHandler(h)
    _log.setLevel(_resolve_log_level())


# An explicit BVIDFE_LOG_LEVEL still sets the logger's level for library use.
if "BVIDFE_LOG_LEVEL" in os.environ:
    _log.setLevel(_resolve_log_level())


def _t(msg: str, t0: float) -> None:
    """Log a timing line: message + seconds since t0."""
    _log.info("%s (%.2fs)", msg, time.time() - t0)


# Hard cap on fe3d problem size, so an oversized mesh raises FE3DSizeError
# instead of exhausting memory inside SuperLU (native code: an OOM there
# kills the process rather than raising). Peak RSS of a whole fe3d CAI run
# (two solves) on an 8-ply 150 x 100 mm panel, OMP_NUM_THREADS=1:
#   mesh    DOFs   ILU-GMRES (default)  direct LU fallback  old penalty + spsolve
#   5 mm    17.6k  0.18 GB              0.33 GB             0.55 GB
#   2.5 mm  67.5k  0.48 GB              1.3 GB              3.0 GB
#   1.25mm  265k   -                    -                   killed (OOM, 15 GB)
# ILU-GMRES memory grows about linearly (~1 GB at 150k DOFs); the direct
# LU, used only when ILU-GMRES fails, grows as ~n^1.4 in fill
# (113M factor entries at 63k free DOFs on a cross-ply panel), so ~4-8 GB
# at 150k. The cap keeps that worst case within a workstation's memory; it
# admits 8-ply 150 x 100 mm panels down to ~1.7 mm and 16-ply ones at
# 2.5 mm. Override via the BVIDFE_FE3D_MAX_DOF env var at your own risk; an
# invalid value falls back to the default with a stderr warning instead of
# raising at import time.
FE3D_MAX_DOF: int = _resolve_max_dof()


class FE3DSizeError(RuntimeError):
    """Raised when an fe3d problem exceeds the safe-size cap."""


def _guard_problem_size(cfg: AnalysisConfig) -> None:
    """Raise FE3DSizeError if the mesh would exceed the safe-size cap.

    Called at the top of fe3d_cai_buckling / fe3d_cai / fe3d_tai so callers
    get a clean Python exception instead of a native-code crash.
    """
    stats = estimate_fe_mesh_size(cfg)
    if stats["n_dof"] > FE3D_MAX_DOF:
        raise FE3DSizeError(
            f"fe3d problem too large: {stats['n_elements']:,} elements / "
            f"{stats['n_dof']:,} DOFs exceeds the safe-size cap of "
            f"{FE3D_MAX_DOF:,} DOFs. Increase MeshParams.in_plane_size_mm, "
            f"decrease elements_per_ply, or switch to tier='empirical' / "
            f"tier='semi_analytical'. Override the cap via the "
            f"BVIDFE_FE3D_MAX_DOF environment variable at your own risk."
        )


def _build_elements(mesh: FeMesh, lam: Laminate, tension: bool = False) -> List[Hex8Element]:
    """Build a Hex8Element for each mesh element with its damage factors.

    A damaged element is softened in its ply frame, on the compliance as in
    continuum damage models (Matzenmiller, Lubliner & Taylor 1995; Maimi
    et al. 2007; :func:`_damaged_stiffness`):

      - ``mesh.in_plane_damage_factors[e]`` divides the transverse and
        in-plane shear compliances S22 and S66;
      - the fibre compliance S11 is divided by the same factor in
        compression, where the zone's fibres have lost their lateral
        support, and with ``tension`` by ``mesh.fiber_tension_factors[e]``
        (1 in every mesh ``apply_damage`` builds: delaminations and matrix
        cracks cut no fibres, and the broken fibres are the TAI notch,
        ``_tai_fibre_damage_notch``);
      - ``mesh.damage_factors[e]`` divides the out-of-plane compliances
        S33, S44 and S55.

    The Poisson terms are kept, so the damaged compliance is the pristine
    one plus a non-negative diagonal: the stiffness is positive definite for
    any factors in (0, 1], and E11, E22 and G12 are the pristine ones times
    their factors whether or not the ply bounds a delamination. A mask on
    the stiffness terms (which compression used until issue #205) left the
    in-plane / through-thickness coupling whole in the zone plies that bound
    no delamination. With the through-thickness strain free, that made their
    transverse stiffness negative for four of the six presets. In tension it
    loaded the matrix of a [0] ply: a [0]_4 coupon inside the zone failed at
    0.70 of its intact load.

    Damaged elements also get ``effective_stress_divisors`` (see
    ``_failure_stress_material``).
    """
    elements: List[Hex8Element] = []
    # On the regular cuboid grid produced by build_fe_mesh, every element of a
    # given ply is a pure translate of every other, so its 2x2x2 Gauss-point
    # (B, detJ, gradN) table is identical. Compute it once per ply (keyed by
    # ply index AND element geometry — the latter keeps mixed-thickness plies,
    # issue #5/PR#13, correct) and share it across that ply's elements.
    geom_cache: dict[tuple, GeometryTable] = {}
    # Damaged stiffness by (ply angle, factors): most of the zone shares a few.
    stiffness_cache: dict[tuple[float, float, float, float], np.ndarray] = {}
    compliance = lam.material.get_compliance_matrix()
    for eidx in range(mesh.n_elements):
        node_ids = mesh.element_connectivity[eidx]
        node_coords = mesh.node_coords[node_ids]
        mat = lam.material
        ply_angle = float(mesh.ply_angles_deg[eidx])
        ply_i = int(mesh.ply_indices[eidx])
        dims = node_coords.max(axis=0) - node_coords.min(axis=0)
        cache_key = (
            ply_i,
            round(float(dims[0]), 9),
            round(float(dims[1]), 9),
            round(float(dims[2]), 9),
        )
        b_table = geom_cache.get(cache_key)
        if b_table is None:
            b_table = build_geometry_table(node_coords)
            geom_cache[cache_key] = b_table
        elem = Hex8Element(node_coords, mat, ply_angle_deg=ply_angle, b_table=b_table)
        f_oop = float(mesh.damage_factors[eidx])
        f_ip = float(mesh.in_plane_damage_factors[eidx])
        f_fibre = float(mesh.fiber_tension_factors[eidx]) if tension else f_ip
        if min(f_oop, f_ip, f_fibre) < 1.0:
            key = (ply_angle, f_fibre, f_ip, f_oop)
            C = stiffness_cache.get(key)
            if C is None:
                C = _damaged_stiffness(compliance, *key)
                stiffness_cache[key] = C
            elem._C_global = C
            # Read by _failure_stress_material: effective stress = ply-frame
            # stress / (1 - d) componentwise.
            elem.effective_stress_divisors = np.array([f_fibre, f_ip, 1.0, 1.0, 1.0, f_ip])
        elements.append(elem)
    return elements


def _damaged_stiffness(
    compliance: np.ndarray, ply_angle_deg: float, f_fibre: float, f_ip: float, f_oop: float
) -> np.ndarray:
    """Global-frame stiffness of a damaged element (see
    ``_build_elements``): ply-frame compliance ``compliance`` with S11
    divided by ``f_fibre``, S22 and S66 by ``f_ip`` and S33, S44, S55 by
    ``f_oop`` (the off-diagonal Poisson terms kept), inverted and rotated
    by ``ply_angle_deg`` as in ``Hex8Element._compute_global_stiffness``."""
    S = compliance.copy()
    S[np.diag_indices(6)] /= np.array([f_fibre, f_ip, f_oop, f_oop, f_oop, f_ip])
    C_ply = np.linalg.inv(S)
    T_inv = _T_sigma_z(-np.radians(ply_angle_deg))
    return T_inv @ C_ply @ T_inv.T


def _resolve_material(cfg: AnalysisConfig):
    if isinstance(cfg.material, str):
        from bvidfe.core.material import MATERIAL_LIBRARY

        return MATERIAL_LIBRARY[cfg.material]
    return cfg.material


def _fe3d_preflight(
    cfg: AnalysisConfig,
    damage: DamageState,
    lam: Laminate,
    *,
    label: str = "fe3d",
    tension: bool = False,
) -> tuple[FeMesh, List[Hex8Element], float]:
    """Run the size guard, build the damaged mesh, and build elements.

    Factors the duplicated pre-flight prologue used by every fe3d entry
    point (``fe3d_cai_buckling``, ``_fe3d_cai_first_ply_failure``,
    ``fe3d_tai``). The ``label`` differentiates the per-stage log line so
    a stderr trace still distinguishes "fe3d FPF" from "fe3d buckling".
    ``tension`` builds the damage zone's tension stiffness (see
    ``_build_elements``).

    Returns
    -------
    (mesh, elements, t0)
        ``t0`` is ``time.time()`` captured before the mesh build, suitable
        for relative timing logs in the caller.
    """
    _guard_problem_size(cfg)
    label = _run_label(label, damage)
    t0 = time.time()
    _log.info("%s: mesh build start", label)
    mesh = build_fe_mesh(cfg, damage)
    _t(f"{label}: mesh build done: {mesh.n_elements} elements, {mesh.n_dof} DOFs", t0)
    t1 = time.time()
    _log.info("%s: element build start: %d elements", label, mesh.n_elements)
    elements = _build_elements(mesh, lam, tension=tension)
    _t(f"{label}: element build done", t1)
    return mesh, elements, t0


def _run_label(label: str, damage: DamageState) -> str:
    """``label`` tagged damaged or undamaged, for the stage log: the fe3d
    tiers solve both meshes (see ``BvidAnalysis._fe3d``)."""
    n = len(damage.delaminations)
    if not n:
        return f"{label} (undamaged)"
    return f"{label} (damaged, {n} delamination{'s' if n > 1 else ''})"


def _require_known_criterion(criterion: str) -> None:
    """Raise ValueError for a criterion name the FPF solve cannot dispatch.

    Without this guard any unrecognised string (a typo, or a criterion added
    to ``CriterionName`` without an analytic-scaling branch here) fell through
    to the Tsai-Wu ``else`` branch and silently returned Tsai-Wu results.
    """
    if criterion not in _CRITERION_NAMES:
        raise ValueError(
            f"unknown failure criterion {criterion!r}; "
            f"valid options are {sorted(_CRITERION_NAMES)}"
        )


def _solve_failure_strain_analytic(
    cfg: AnalysisConfig,
    mesh: FeMesh,
    elements: List[Hex8Element],
    strain_sign: int,
    criterion: CriterionName,
    strain_cap: float = 0.05,
    averaging_radius_mm: float | None = FPF_AVERAGING_RADIUS_MM,
) -> float:
    """Find the applied strain magnitude at which max failure index hits 1,
    using a single FE solve + analytic scaling.

    Linear elasticity: stress field scales linearly with applied strain. So if
    we solve once at a reference strain `eps_ref`, the stress at any strain
    multiplier `c` is just `c * sigma_ref`. Tsai-Wu is quadratic in stress:
        idx(c) = c * (F . sigma_ref) + c^2 * (sigma_ref . F_ij . sigma_ref)
    At the critical strain, idx = 1; positive root of the quadratic.

    LaRC05 is piecewise-quadratic (tensile vs. compressive modes branch on
    the sign of s1 / s2) but each branch is still quadratic in c for a fixed
    stress direction, so we evaluate all four mode branches at a reference
    strain and pick the binding one analytically.

    Puck's exposure factor is positively homogeneous of degree 1 in stress
    (the fiber term ``|s1|/X`` and every action-plane term
    ``sqrt(quadratic) + linear * sigma_n`` scale linearly for c > 0, and
    scaling by c > 0 never flips a sign-selected branch), so
    idx(c) = c * idx(1) and c_crit = 1 / idx_ref exactly.

    Stresses are rotated into each ply's material frame
    (``Hex8Element.stress_at_gauss_points_material``) before the criterion
    sees them, as effective stresses in the damage zone
    (``_failure_stress_material``); both maps are linear, so the scaling
    arguments above hold.

    Raises ``ValueError`` for a criterion outside ``CriterionName``.

    This replaces the prior 10-12 iteration bisection (each iteration
    reassembled and re-solved the full FE system), giving a ~10x speedup
    for the FPF path with identical results on the quadratic branches.

    The per-element inner Gauss-point loop is vectorised via the batch
    criterion helpers (``larc05_index_batch`` / ``tsai_wu_index_batch``).
    Numerical equivalence with the prior scalar form is locked by
    ``tests/analysis/test_fpf_strain_solve_equivalence.py`` against the
    ``_solve_failure_strain_analytic_scalar_ref`` reference implementation
    kept in this module purely for the equivalence test, which passes
    ``averaging_radius_mm=None`` (pointwise, as the reference is); see
    ``_critical_strain_multiplier``.
    """
    _require_known_criterion(criterion)
    u_ref = _reference_displacement(cfg, mesh, elements, strain_sign, strain_cap)
    c_crit_min = _critical_strain_multiplier(
        cfg, mesh, elements, u_ref, criterion, averaging_radius_mm
    )
    if not np.isfinite(c_crit_min) or c_crit_min <= 0:
        return strain_cap  # nothing failed up to strain_cap
    return min(strain_cap, c_crit_min * strain_cap)


def _reference_displacement(
    cfg: AnalysisConfig,
    mesh: FeMesh,
    elements: List[Hex8Element],
    strain_sign: int,
    strain_cap: float,
) -> np.ndarray:
    """Displacement field at the reference strain ``strain_sign * strain_cap``."""
    bcs = uniaxial_x_bcs(mesh.node_coords, strain_sign * strain_cap, boundary=cfg.panel.boundary)
    return solve_linear_static(elements, mesh.element_dof_maps, mesh.n_dof, bcs)


def _failure_stress_material(elem: Hex8Element, u_elem: np.ndarray) -> np.ndarray:
    """Ply-frame stress (n_gp, 6) the failure criterion sees.

    For a damaged element this is the effective stress of strain equivalence
    (Lemaitre) that goes with its damaged compliance
    (``_damaged_stiffness``): each ply-frame component divided by its factor
    (``effective_stress_divisors``: the fibre factor on s1, the in-plane
    factor on s2 and t12, 1 on the out-of-plane tractions). Damaged material
    so fails at the in-plane strain intact material would, and its strength
    drops with its stiffness. In tension the zone's fibres are intact (fibre
    factor 1): they fail at the intact Xt, and only the matrix-dominated
    strengths drop. An undamaged element sees its actual stress.
    """
    stress = elem.stress_at_gauss_points_material(u_elem)
    divisors = elem.effective_stress_divisors
    return stress if divisors is None else stress / divisors


def _critical_strain_multiplier(
    cfg: AnalysisConfig,
    mesh: FeMesh,
    elements: List[Hex8Element],
    u_ref: np.ndarray,
    criterion: CriterionName,
    averaging_radius_mm: float | None = FPF_AVERAGING_RADIUS_MM,
    notch: np.ndarray | None = None,
) -> float:
    """Smallest multiplier ``c`` on ``u_ref`` at which the failure index
    reaches 1 (``inf`` when nothing is loaded towards failure). See
    ``_solve_failure_strain_analytic`` for the scaling.

    With ``averaging_radius_mm`` (default ``FPF_AVERAGING_RADIUS_MM``) the
    index is averaged over each element's Gauss points and then over a disk
    of that radius in the same through-thickness layer, each element
    weighted by the fraction of its area inside the disk
    (``_disk_kernel``); ``None`` checks every Gauss point on its own.

    ``notch`` (per element, >= 1) multiplies the averaged stress of each
    element before the check: the sub-mesh fibre-damage hole of fe3d TAI
    (``_tai_fibre_damage_notch``). The failure index at stress ``K sigma``
    is ``K a c + K^2 b c^2``. It needs the averaged check.

    The minimum over the elements of ``_averaged_critical_multipliers``
    (or, pointwise, of ``_pointwise_critical_multipliers``)."""
    if averaging_radius_mm is None:
        if notch is not None:
            raise ValueError("notch needs averaging_radius_mm")
        return _critical_strain_multiplier_pointwise(cfg, mesh, elements, u_ref, criterion)
    return float(
        _averaged_critical_multipliers(
            cfg, mesh, elements, u_ref, criterion, averaging_radius_mm, notch
        ).min()
    )


def _averaged_critical_multipliers(
    cfg: AnalysisConfig,
    mesh: FeMesh,
    elements: List[Hex8Element],
    u_ref: np.ndarray,
    criterion: CriterionName,
    averaging_radius_mm: float = FPF_AVERAGING_RADIUS_MM,
    notch: np.ndarray | None = None,
) -> np.ndarray:
    """Per element (``(n_elements,)``), the smallest multiplier ``c`` on
    ``u_ref`` at which its disk-averaged failure index reaches 1 (``inf``
    where it never does): the check of ``_critical_strain_multiplier``
    element by element, whose minimum it is. ``notch`` as there."""
    a, b = _index_coefficients(cfg, mesh, elements, u_ref, criterion)
    nz, ny, nx = element_grid_shape(cfg)
    if a.size != nz * ny * nx:
        raise ValueError(f"mesh has {a.size} elements, expected a {nz}x{ny}x{nx} grid")
    kernel = _disk_kernel(cfg.panel.Lx_mm / nx, cfg.panel.Ly_mm / ny, averaging_radius_mm)
    # Near the panel edge the disk is clipped: average over what is inside.
    weight = convolve(np.ones((ny, nx)), kernel, mode="constant")
    a_avg = np.stack(
        [convolve(layer, kernel, mode="constant") / weight for layer in a.reshape(nz, ny, nx)]
    )
    b_avg = np.stack(
        [convolve(layer, kernel, mode="constant") / weight for layer in b.reshape(nz, ny, nx)]
    )
    if notch is None:
        return _smallest_positive_root(a_avg.ravel(), b_avg.ravel())
    K = np.asarray(notch, dtype=float)
    return _smallest_positive_root(K * a_avg.ravel(), K * K * b_avg.ravel())


def _disk_kernel(hx: float, hy: float, radius_mm: float, samples: int = 16) -> np.ndarray:
    """Weights of the elements of an ``hx`` x ``hy`` grid around one at the
    origin: the fraction of each element's area inside a disk of
    ``radius_mm`` centred on it, from ``samples`` x ``samples`` points per
    element. Counting whole elements whose centres lie inside the disk
    averaged over only the element and its four neighbours at 2-2.5 mm
    meshes, an area that shrank with the mesh, and the cross-ply 15 J
    knockdown kept falling with it (0.186 / 0.165 at 2.5 / 2 mm, on the
    damage mapping of the time); weighted by overlap the disk keeps its area
    and the knockdown settles (0.168 / 0.163 at 2.5 / 2 mm on the current
    mapping). At 5 mm the disk fits inside the
    element, so the kernel is the element alone."""
    rx = int(np.ceil(radius_mm / hx + 0.5))
    ry = int(np.ceil(radius_mm / hy + 0.5))
    t = (np.arange(samples) + 0.5) / samples - 0.5
    x = (np.arange(-rx, rx + 1)[:, None] + t[None, :]) * hx  # (2rx+1, samples)
    y = (np.arange(-ry, ry + 1)[:, None] + t[None, :]) * hy  # (2ry+1, samples)
    inside = x[None, :, None, :] ** 2 + y[:, None, :, None] ** 2 <= radius_mm**2
    return inside.mean(axis=(2, 3))  # (2ry+1, 2rx+1)


def _index_coefficients(
    cfg: AnalysisConfig,
    mesh: FeMesh,
    elements: List[Hex8Element],
    u_ref: np.ndarray,
    criterion: CriterionName,
) -> tuple[np.ndarray, np.ndarray]:
    """Per-element ``(a, b)`` with the Gauss-point mean of the failure index
    at multiplier ``c`` on ``u_ref`` equal to ``a c + b c^2``."""
    material = _resolve_material(cfg)
    a = np.zeros(len(elements))
    b = np.zeros(len(elements))
    for eidx, elem in enumerate(elements):
        dof_map = mesh.element_dof_maps[eidx]
        sigma_ref = _failure_stress_material(elem, u_ref[dof_map])
        if criterion == "larc05":
            b[eidx] = larc05_index_batch(material, sigma_ref).mean()
        elif criterion == "puck":
            a[eidx] = puck_index_batch(material, sigma_ref).mean()
        else:
            idx_ref = tsai_wu_index_batch(material, sigma_ref)
            idx_2 = tsai_wu_index_batch(material, 2.0 * sigma_ref)
            b_gp = (idx_2 - 2.0 * idx_ref) / 2.0
            b[eidx] = b_gp.mean()
            a[eidx] = (idx_ref - b_gp).mean()
    return a, b


def _smallest_positive_root(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Smallest ``c > 0`` with ``a c + b c^2 = 1`` elementwise (``inf``
    where there is none)."""
    tiny = 1e-14
    c = np.full(a.shape, np.inf)
    lin = (np.abs(b) < tiny) & (a >= tiny)
    c = np.where(lin, 1.0 / np.where(lin, a, 1.0), c)
    disc = a * a + 4.0 * b
    quad = (np.abs(b) >= tiny) & (disc >= 0)
    root = (-a + np.sqrt(np.where(quad, disc, 0.0))) / np.where(quad, 2.0 * b, 1.0)
    c = np.where(quad, root, c)
    return np.where(c > 0, c, np.inf)


def _critical_strain_multiplier_pointwise(
    cfg: AnalysisConfig,
    mesh: FeMesh,
    elements: List[Hex8Element],
    u_ref: np.ndarray,
    criterion: CriterionName,
) -> float:
    """``_critical_strain_multiplier`` checked at every Gauss point on its
    own (``inf`` when no Gauss point is loaded towards failure): the
    minimum of ``_pointwise_critical_multipliers``."""
    return float(_pointwise_critical_multipliers(cfg, mesh, elements, u_ref, criterion).min())


def _pointwise_critical_multipliers(
    cfg: AnalysisConfig,
    mesh: FeMesh,
    elements: List[Hex8Element],
    u_ref: np.ndarray,
    criterion: CriterionName,
) -> np.ndarray:
    """Per element (``(n_elements,)``), the smallest multiplier ``c`` on
    ``u_ref`` at which the failure index at one of its Gauss points
    reaches 1 (``inf`` where none is loaded towards failure)."""
    material = _resolve_material(cfg)
    c_elem = np.full(len(elements), np.inf)
    for eidx, elem in enumerate(elements):
        dof_map = mesh.element_dof_maps[eidx]
        sigma_ref = _failure_stress_material(elem, u_ref[dof_map])  # (n_gp, 6)

        if criterion == "larc05":
            idx_ref = larc05_index_batch(material, sigma_ref)  # (n_gp,)
            valid = idx_ref > 0
            if not bool(valid.any()):
                continue
            # LaRC05 modes are sums of squared normalised stresses, so
            # idx(c) = c^2 * idx(1)  ->  c_crit = 1 / sqrt(idx_ref).
            c_crit = np.where(valid, 1.0 / np.sqrt(np.where(valid, idx_ref, 1.0)), np.inf)
            c_crit_elem_min = float(c_crit.min())
        elif criterion == "puck":
            idx_ref = puck_index_batch(material, sigma_ref)  # (n_gp,)
            valid = idx_ref > 0
            if not bool(valid.any()):
                continue
            # Puck is degree-1 homogeneous: idx(c) = c * idx(1)  ->  c_crit = 1 / idx_ref.
            c_crit = np.where(valid, 1.0 / np.where(valid, idx_ref, 1.0), np.inf)
            c_crit_elem_min = float(c_crit.min())
        else:
            # Tsai-Wu: idx(c) = a*c + b*c^2. Solve a, b from two samples
            # (c=1 and c=2). System: a + b = idx_ref;  2a + 4b = idx_2.
            idx_ref = tsai_wu_index_batch(material, sigma_ref)  # (n_gp,)
            sigma_2 = 2.0 * sigma_ref
            idx_2 = tsai_wu_index_batch(material, sigma_2)  # (n_gp,)
            b = (idx_2 - 2.0 * idx_ref) / 2.0
            a = idx_ref - b
            valid = idx_ref > 0
            tiny = 1e-14
            # Initialise c_crit = +inf so masked-out points never drive the min.
            c_crit = np.full_like(idx_ref, np.inf, dtype=float)
            # Branch 1: |b| < tiny and |a| > tiny -> c = 1/a.
            mask_lin = valid & (np.abs(b) < tiny) & (np.abs(a) >= tiny)
            # Use np.where to keep divisor non-zero for inactive lanes.
            c_lin = 1.0 / np.where(mask_lin, a, 1.0)
            c_crit = np.where(mask_lin, c_lin, c_crit)
            # Branch 2: |b| >= tiny and disc >= 0 -> c = (-a + sqrt(disc)) / (2b).
            mask_quad = valid & (np.abs(b) >= tiny)
            disc = a * a + 4.0 * b
            mask_quad_real = mask_quad & (disc >= 0)
            sqrt_disc = np.sqrt(np.where(mask_quad_real, disc, 0.0))
            c_quad = (-a + sqrt_disc) / np.where(mask_quad_real, 2.0 * b, 1.0)
            c_crit = np.where(mask_quad_real, c_quad, c_crit)
            # Filter c_crit > 0 (Tsai-Wu can produce a non-physical
            # negative root when the linear and quadratic terms have
            # opposite signs in a way that doesn't bracket failure).
            c_crit = np.where(c_crit > 0, c_crit, np.inf)
            c_crit_elem_min = float(c_crit.min())

        c_elem[eidx] = c_crit_elem_min
    return c_elem


def _edge_force(
    mesh: FeMesh, elements: List[Hex8Element], u: np.ndarray, axis: int, component: int
) -> float:
    """Signed force (N) along ``component`` (0/1/2 = x/y/z) on the face at
    the maximum coordinate along ``axis`` (0 = the ``x_max`` face, 1 =
    ``y_max``).

    The reaction at a constrained DOF is the internal force ``(K u)_i``,
    summed here from the element internal forces ``K_e u_e`` of the elements
    touching the face, so no global matrix is assembled. On a free face the
    sum is zero up to the solver tolerance.
    """
    c = mesh.node_coords[:, axis]
    on_face = np.abs(c - c.max()) < 1e-9
    force = 0.0
    for eidx in np.flatnonzero(on_face[mesh.element_connectivity].any(axis=1)):
        dof_map = mesh.element_dof_maps[eidx]
        f_elem = elements[eidx].stiffness_matrix() @ u[dof_map]
        local = np.flatnonzero(on_face[mesh.element_connectivity[eidx]])
        force += float(f_elem[3 * local + component].sum())
    return force


def _loaded_edge_force(mesh: FeMesh, elements: List[Hex8Element], u: np.ndarray) -> float:
    """Magnitude of the x reaction force (N) on the loaded x_max face
    (``_edge_force`` along x on the ``x_max`` face)."""
    return abs(_edge_force(mesh, elements, u, axis=0, component=0))


@dataclass
class _Fe3dBasis:
    """The linear solves of one fe3d mesh that every load ratio shares.

    A biaxial in-plane load (issue #115) is the superposition of two basis
    solves at the same reference strain ``strain_sign * strain_cap``: X,
    today's uniaxial solve (``uniaxial_x_bcs``: x platens, ``y`` faces
    free), and Y (``transverse_platen_bcs``: y platens, ``x`` faces held at
    ``u_x = 0``), solved only for a nonzero ratio
    (``_add_transverse_basis``). The forces are the signed face forces of
    ``_edge_force``: ``force_x`` and ``force_xy`` (x and y, zero up to the
    solver tolerance on the free face) of X, ``force_yx`` and
    ``force_yy`` of Y. See ``_ratio_displacement``.
    """

    mesh: FeMesh
    elements: List[Hex8Element]
    strain_sign: int
    strain_cap: float
    u_x: np.ndarray
    force_x: float
    u_y: Optional[np.ndarray] = None
    force_xy: float = 0.0
    force_yx: float = 0.0
    force_yy: float = 0.0


def _solve_basis_x(
    cfg: AnalysisConfig,
    mesh: FeMesh,
    elements: List[Hex8Element],
    strain_sign: int,
    strain_cap: float,
) -> _Fe3dBasis:
    """Basis X of ``_Fe3dBasis``: the uniaxial reference solve."""
    u = _reference_displacement(cfg, mesh, elements, strain_sign, strain_cap)
    return _Fe3dBasis(
        mesh, elements, strain_sign, strain_cap, u, _edge_force(mesh, elements, u, 0, 0)
    )


def _add_transverse_basis(basis: _Fe3dBasis) -> None:
    """Solve basis Y of ``basis`` (once; a no-op when it is there)."""
    if basis.u_y is not None:
        return
    mesh, elements = basis.mesh, basis.elements
    _log.info("transverse basis solve (biaxial load): y platens")
    bcs = transverse_platen_bcs(mesh.node_coords, basis.strain_sign * basis.strain_cap)
    u_y = solve_linear_static(elements, mesh.element_dof_maps, mesh.n_dof, bcs)
    basis.force_xy = _edge_force(mesh, elements, basis.u_x, 1, 1)
    basis.force_yx = _edge_force(mesh, elements, u_y, 0, 0)
    basis.force_yy = _edge_force(mesh, elements, u_y, 1, 1)
    basis.u_y = u_y


def _ratio_displacement(
    cfg: AnalysisConfig, basis: _Fe3dBasis, lam: Laminate, transverse_stress_ratio: float
) -> tuple[np.ndarray, float, float]:
    """``(u, F_x, sigma_y)`` of the reference state at the ratio ``beta``:
    the displacement, the signed x force on the ``x_max`` face (N) and
    the signed average sigma_y over the ``y`` face section ``Lx * h``
    (MPa).

    ``beta == 0``: basis X as it is (``sigma_y`` 0, the ``y`` faces being
    free). Otherwise ``u = u_X + b u_Y`` with ``b`` the multiplier that
    makes the reaction-averaged stresses, ``sigma_x = (F_Xx + b F_Yx) /
    A_x`` and ``sigma_y = (F_Xy + b F_Yy) / A_y`` with ``A_x = Ly h`` and
    ``A_y = Lx h``, satisfy ``sigma_y = beta sigma_x``:

        b = (beta F_Xx / A_x - F_Xy / A_y) / (F_Yy / A_y - beta F_Yx / A_x)

    (``F_Xy``, the free face's force, is zero up to the solver tolerance;
    keeping it makes the ratio exact to round-off). The denominator is
    about ``eps (Q22 - beta Q12)`` of the laminate, far from zero for
    ``|beta| <= 1``. The ratio holds on average over each face; near the
    softened damage zone the local ratio differs, by design.
    """
    if transverse_stress_ratio == 0:
        return basis.u_x, basis.force_x, 0.0
    _add_transverse_basis(basis)
    assert basis.u_y is not None
    beta = transverse_stress_ratio
    area_x = cfg.panel.Ly_mm * lam.thickness_mm
    area_y = cfg.panel.Lx_mm * lam.thickness_mm
    b = (beta * basis.force_x / area_x - basis.force_xy / area_y) / (
        basis.force_yy / area_y - beta * basis.force_yx / area_x
    )
    force_x = basis.force_x + b * basis.force_yx
    sigma_y = (basis.force_xy + b * basis.force_yy) / area_y
    return basis.u_x + b * basis.u_y, force_x, sigma_y


def _basis_failure_stress_and_modulus(
    cfg: AnalysisConfig,
    basis: _Fe3dBasis,
    lam: Laminate,
    criterion: CriterionName,
    notch: np.ndarray | None = None,
    transverse_stress_ratio: float = 0.0,
) -> tuple[float, float]:
    """``(|sigma_x| at first-ply failure, E_x)`` (MPa) along the load ray
    of ``transverse_stress_ratio`` from ``basis``; see
    ``_first_ply_failure_stress_and_modulus``. The solve is linear and the
    path proportional, so the analytic scaling of
    ``_critical_strain_multiplier`` holds for the superposed state as for
    the uniaxial one. ``E_x`` is basis X's (the uniaxial secant
    modulus) at any ratio."""
    u_ref, force_x, _ = _ratio_displacement(cfg, basis, lam, transverse_stress_ratio)
    mesh, elements = basis.mesh, basis.elements
    t0 = time.time()
    _log.info("FPF evaluation start: %s, %d elements", criterion, len(elements))
    c_crit = _critical_strain_multiplier(cfg, mesh, elements, u_ref, criterion, notch=notch)
    sigma, modulus = _fpf_stress_and_modulus(cfg, basis, lam, c_crit, force_x)
    _t(f"FPF evaluation done: failure stress {sigma:.1f} MPa", t0)
    return sigma, modulus


def _fpf_stress_and_modulus(
    cfg: AnalysisConfig, basis: _Fe3dBasis, lam: Laminate, c_crit: float, force_x: float
) -> tuple[float, float]:
    """``(|sigma_x| at first-ply failure, E_x)`` (MPa) of
    ``_basis_failure_stress_and_modulus`` from the critical multiplier
    ``c_crit`` on the reference state whose x force on the ``x_max`` face
    is ``force_x`` (N): ``c_crit`` capped at 1, the reference strain (1
    also when nothing fails, ``c_crit`` infinite), times ``|force_x|``
    over the gross section ``Ly * h``; ``E_x`` is basis X's."""
    if not np.isfinite(c_crit) or c_crit <= 0:
        c_crit = 1.0  # nothing failed up to strain_cap
    c_crit = min(c_crit, 1.0)
    area = cfg.panel.Ly_mm * lam.thickness_mm
    force = abs(force_x)
    sigma = c_crit * force / area
    return sigma, abs(basis.force_x) / area / basis.strain_cap


def _first_ply_failure_stress(
    cfg: AnalysisConfig,
    mesh: FeMesh,
    elements: List[Hex8Element],
    lam: Laminate,
    strain_sign: int,
    criterion: CriterionName,
    strain_cap: float = 0.05,
    notch: np.ndarray | None = None,
) -> float:
    """Far-field stress (MPa) at first-ply failure: the reaction force on
    the loaded edge at the failure strain over the gross section
    ``Ly * h``. ``notch``: see ``_critical_strain_multiplier``.

    Multiplying the failure strain by the pristine CLT modulus credited a
    softened (damaged) panel with load it cannot carry: a panel softened
    uniformly x0.3 fails at 3.3x the strain and so reported 3.3x its
    intact strength. The failure multiplier and the reaction force come
    from the same FE solve.
    """
    return _first_ply_failure_stress_and_modulus(
        cfg, mesh, elements, lam, strain_sign, criterion, strain_cap, notch
    )[0]


def _first_ply_failure_stress_and_modulus(
    cfg: AnalysisConfig,
    mesh: FeMesh,
    elements: List[Hex8Element],
    lam: Laminate,
    strain_sign: int,
    criterion: CriterionName,
    strain_cap: float = 0.05,
    notch: np.ndarray | None = None,
    *,
    transverse_stress_ratio: float = 0.0,
) -> tuple[float, float]:
    """``(_first_ply_failure_stress, E_x)``: the failure stress and, from
    the same solve, the panel's secant axial modulus ``E_x`` (MPa), the
    loaded-edge reaction force at the reference end strain over the gross
    section ``Ly * h`` and that strain (``axial_secant_modulus``).

    ``transverse_stress_ratio`` (experimental, issue #115): the failure
    stress is ``|sigma_x|`` at first-ply failure along the load ray
    ``sigma_y = beta sigma_x``, from the superposition of two basis solves
    (``_Fe3dBasis``, ``_ratio_displacement``); ``beta == 0`` is the one
    uniaxial solve. ``E_x`` stays the uniaxial one."""
    _require_known_criterion(criterion)
    basis = _solve_basis_x(cfg, mesh, elements, strain_sign, strain_cap)
    return _basis_failure_stress_and_modulus(
        cfg, basis, lam, criterion, notch, transverse_stress_ratio
    )


def axial_secant_modulus(
    cfg: AnalysisConfig,
    mesh: FeMesh,
    elements: List[Hex8Element],
    lam: Laminate,
    strain_sign: int,
    strain_cap: float = 0.05,
) -> float:
    """The panel's secant axial modulus ``E_x`` (MPa) in the fe3d membrane
    solve: the loaded-edge reaction force (``_loaded_edge_force``) at an end
    strain of ``strain_sign * strain_cap`` (between the frictionless platens
    of ``uniaxial_x_bcs``) over the gross section ``Ly * h`` and the strain.

    The solve is linear, so the value does not depend on ``strain_cap``.
    On an undamaged mesh it is the CLT membrane modulus ``Ex`` (the
    platens leave the lateral and through-thickness Poisson contraction
    free, and the mid-surface restraint holds the panel flat, as CLT's
    ``A`` matrix with no curvature does). On a damaged mesh it is the
    whole panel's stiffness with its softened damage zone, so its ratio to
    the undamaged value is the axial stiffness knockdown that fe3d reports
    (``BvidAnalysis`` takes it from the first-ply failure solves at no
    extra cost; this function runs its own solve)."""
    u_ref = _reference_displacement(cfg, mesh, elements, strain_sign, strain_cap)
    area = cfg.panel.Ly_mm * lam.thickness_mm
    return _loaded_edge_force(mesh, elements, u_ref) / area / strain_cap


def _solve_failure_strain_analytic_scalar_ref(
    cfg: AnalysisConfig,
    mesh: FeMesh,
    elements: List[Hex8Element],
    strain_sign: int,
    criterion: CriterionName,
    strain_cap: float = 0.05,
) -> float:
    """Reference (pre-vectorisation) scalar implementation of
    ``_solve_failure_strain_analytic``.

    Kept intact for the equivalence test in
    ``tests/analysis/test_fpf_strain_solve_equivalence.py`` so any future
    edit to the production routine immediately surfaces a numerical
    drift. NOT called from production code; do not use directly.
    """
    _require_known_criterion(criterion)
    material = _resolve_material(cfg)

    bcs = uniaxial_x_bcs(mesh.node_coords, strain_sign * strain_cap, boundary=cfg.panel.boundary)
    u_ref = solve_linear_static(elements, mesh.element_dof_maps, mesh.n_dof, bcs)

    c_crit_min = np.inf
    for eidx, elem in enumerate(elements):
        dof_map = mesh.element_dof_maps[eidx]
        sigma_field_ref = _failure_stress_material(elem, u_ref[dof_map])
        for gp in range(sigma_field_ref.shape[0]):
            sigma_ref = sigma_field_ref[gp]
            if criterion == "larc05":
                idx_ref = larc05_index(material, sigma_ref)
            elif criterion == "puck":
                idx_ref = puck_index(material, sigma_ref)
            else:
                idx_ref = tsai_wu_index(material, sigma_ref)
            if idx_ref <= 0:
                continue
            c_crit: float
            if criterion == "larc05":
                c_crit = 1.0 / np.sqrt(idx_ref)
            elif criterion == "puck":
                c_crit = 1.0 / idx_ref
            else:
                sigma_2 = 2.0 * sigma_ref
                idx_2 = tsai_wu_index(material, sigma_2)
                b = (idx_2 - 2.0 * idx_ref) / 2.0
                a = idx_ref - b
                if abs(b) < 1e-14:
                    if abs(a) < 1e-14:
                        continue
                    c_crit = 1.0 / a
                else:
                    disc = a * a + 4.0 * b
                    if disc < 0:
                        continue
                    c_crit = (-a + np.sqrt(disc)) / (2.0 * b)
                if c_crit <= 0:
                    continue
            if c_crit < c_crit_min:
                c_crit_min = c_crit

    if not np.isfinite(c_crit_min) or c_crit_min <= 0:
        return strain_cap
    return min(strain_cap, c_crit_min * strain_cap)


class Fe3dBasisCache:
    """Basis solves (``_Fe3dBasis``) kept for reuse across load ratios.

    The basis solves of a mesh do not depend on the ratio
    ``transverse_stress_ratio`` (issue #115), so every ratio of the same
    config, damage state and loading sense can share them: within
    :func:`fe3d_basis_cache` the fe3d entry points look a mesh's basis up
    here before they build the mesh and solve. Entries are keyed by what
    the mesh, its elements and the boundary conditions are built from (the
    panel, mesh parameters, laminate and damage state, the stiffness of the
    damage zone, the stiffness model of the loading sense and the reference
    strain), and hold the mesh, its
    elements and one or two displacement vectors; the oldest is dropped
    beyond ``max_entries``."""

    def __init__(self, max_entries: int = 2) -> None:
        if max_entries < 1:
            raise ValueError(f"max_entries must be >= 1 (got {max_entries})")
        self.max_entries = max_entries
        self._entries: dict[tuple, _Fe3dBasis] = {}

    def get(self, key: tuple) -> Optional[_Fe3dBasis]:
        return self._entries.get(key)

    def put(self, key: tuple, basis: _Fe3dBasis) -> None:
        self._entries[key] = basis
        while len(self._entries) > self.max_entries:
            del self._entries[next(iter(self._entries))]

    def __len__(self) -> int:
        return len(self._entries)


_ACTIVE_BASIS_CACHE: ContextVar[Optional[Fe3dBasisCache]] = ContextVar(
    "bvidfe_fe3d_basis_cache", default=None
)


@contextmanager
def fe3d_basis_cache(
    cache: Optional[Fe3dBasisCache] = None, *, max_entries: int = 2
) -> Iterator[Fe3dBasisCache]:
    """Reuse fe3d basis solves across load ratios inside the block.

    With no ``cache``, an active one (an enclosing block's) is reused, or a
    new one of ``max_entries`` entries is made. ``BvidAnalysis`` opens one
    on a biaxial run, so the uniaxial residual it reports beside the
    biaxial one costs no solve; ``sweep_transverse_ratios`` keeps one for
    the whole sweep, so N ratios of an fe3d config cost the basis solves of
    the damaged and the undamaged mesh once. Outside a block every call
    builds and solves its own mesh, as before."""
    active = _ACTIVE_BASIS_CACHE.get()
    if cache is None and active is not None:
        yield active
        return
    if cache is None:
        cache = Fe3dBasisCache(max_entries)
    token = _ACTIVE_BASIS_CACHE.set(cache)
    try:
        yield cache
    finally:
        _ACTIVE_BASIS_CACHE.reset(token)


def _fe3d_basis(
    cfg: AnalysisConfig,
    damage: DamageState,
    lam: Laminate,
    *,
    label: str,
    tension: bool,
    strain_sign: int,
    strain_cap: float = 0.05,
) -> tuple[_Fe3dBasis, float]:
    """``(basis, t0)``: the mesh, elements and basis solves for ``cfg``
    and ``damage`` (``_fe3d_preflight`` and ``_solve_basis_x``, plus
    basis Y for a nonzero ``cfg.transverse_stress_ratio``), from the
    active :func:`fe3d_basis_cache` when it holds them. ``t0`` is the
    start time for the caller's total-time log."""
    cache = _ACTIVE_BASIS_CACHE.get()
    basis = None
    key: tuple = ()
    if cache is not None:
        # Everything the mesh, the elements and the boundary conditions are
        # built from (not the ratio or the tier). Of how the damage was given
        # only the zone's stiffness matters, which follows the impact energy
        # (issue #235).
        key = (
            repr(cfg.panel),
            repr(cfg.mesh),
            repr(cfg.layup_deg),
            repr(cfg.ply_thickness_mm),
            repr(lam.material),
            repr(lam.layup_deg),
            repr(lam.ply_thicknesses_mm),
            # Not repr(damage), which gives the number of delaminations but
            # not the ellipses (issue #207).
            repr(astuple(damage)),
            zone_inplane_factor(cfg) if damage.delaminations else None,
            tension,
            strain_sign,
            strain_cap,
        )
        basis = cache.get(key)
    if basis is None:
        mesh, elements, t0 = _fe3d_preflight(cfg, damage, lam, label=label, tension=tension)
        basis = _solve_basis_x(cfg, mesh, elements, strain_sign, strain_cap)
        if cache is not None:
            cache.put(key, basis)
    else:
        t0 = time.time()
        _log.info(
            "%s: reusing the mesh and basis solves of an earlier ratio", _run_label(label, damage)
        )
    if cfg.transverse_stress_ratio != 0:
        _add_transverse_basis(basis)
    return basis, t0


def _fe3d_cai_first_ply_failure(
    cfg: AnalysisConfig,
    damage: DamageState,
    lam: Laminate,
    sigma_pristine_MPa: float,
    criterion: CriterionName = "larc05",
) -> float:
    """3D FE compression-after-impact residual strength via first-ply-failure
    (MPa): the first element of ``_fe3d_cai_first_ply_failure_and_modulus``."""
    sigma, _ = _fe3d_cai_first_ply_failure_and_modulus(
        cfg, damage, lam, sigma_pristine_MPa, criterion
    )
    return sigma


def _fe3d_cai_first_ply_failure_and_modulus(
    cfg: AnalysisConfig,
    damage: DamageState,
    lam: Laminate,
    sigma_pristine_MPa: float,
    criterion: CriterionName = "larc05",
) -> tuple[float, float]:
    """3D FE compression-after-impact residual strength via first-ply-failure
    (MPa), and the damaged panel's secant axial modulus in compression (MPa)
    from the same solve (``_first_ply_failure_stress_and_modulus``).

    Scales one elastic solve of the damaged mesh to the load at which the
    selected failure criterion's index first reaches 1, and returns the
    loaded-edge reaction force at that load over the gross area (see
    ``_first_ply_failure_stress``). Default ``criterion="larc05"``; pass
    ``"tsai_wu"`` or ``"puck"`` to use those criteria instead. Unknown names
    raise ``ValueError``.
    """
    _require_known_criterion(criterion)
    basis, t0 = _fe3d_basis(cfg, damage, lam, label="fe3d FPF", tension=False, strain_sign=-1)
    sigma, modulus = _basis_failure_stress_and_modulus(
        cfg, basis, lam, criterion, transverse_stress_ratio=cfg.transverse_stress_ratio
    )
    _log.info(
        "%s done: first-ply failure at %.1f MPa (total %.2fs)",
        _run_label("fe3d FPF", damage),
        min(sigma, sigma_pristine_MPa),
        time.time() - t0,
    )
    return min(sigma, sigma_pristine_MPa), modulus


def fe3d_cai_buckling(
    cfg: AnalysisConfig,
    damage: DamageState,
    lam: Laminate,
    sigma_pristine_MPa: float,
    sigma_ref_MPa: float = 1.0,
) -> tuple[float, float, List[str]]:
    """3D FE compression-after-impact buckling channel — closed-form delegation.

    Issue #129: the previous 3D K_g eigensolve under-predicted by ~100x on
    realistic panels because the constant-prestress + 3-2-1 rigid-body BC
    formulation didn't actually enforce a compressive state, and plain Hex8
    locks too aggressively for thin laminates at practical mesh sizes.
    Investigation also showed that even a proper static-prestress
    reformulation did not converge to closed-form within an order of
    magnitude. The buckling channel now delegates to the Rayleigh-Ritz
    solution for the simply supported rectangle with D16 and D26
    (:func:`bvidfe.analysis.semi_analytical.panel_buckling_load`; exact on
    the Navier closed form when D16 = D26 = 0, #132), times the panel
    boundary factor.

    For damaged panels the sublaminate-over-delamination check from
    :func:`bvidfe.analysis.semi_analytical.sublaminate_buckling_load` (the
    clamped ellipse with the coupled stiffness D*, #132) also runs; the
    minimum of the full-panel and worst-sublaminate buckling stress is
    returned.

    This is buckling *onset* and does not set the fe3d residual strength
    (see :func:`fe3d_cai`): a buckled sublaminate keeps carrying load until
    its delamination grows, and whole-panel buckling is suppressed by the
    anti-buckling guides of a CAI fixture. ``BvidAnalysis`` reports the
    value in ``AnalysisResults.buckling_eigenvalues`` and the returned notes
    in ``AnalysisResults.notes``: the whole-panel buckling stress, and either
    the buckling onset with where it occurs and that it is the closed form
    (``"fe3d buckling onset ... closed-form Rayleigh-Ritz ..."``, #133) or
    a degenerate closed form.

    Biaxial (``cfg.transverse_stress_ratio != 0``): both closed forms are
    along the load ray (``loading="compression"``,
    ``transverse_stress_ratio``), and the stresses are ``|sigma_x|`` along
    it for the panel and the film stress along its more compressed axis
    for the sublaminate.
    """
    boundary = cfg.panel.boundary
    beta = cfg.transverse_stress_ratio
    # Biaxial (issue #115): the load ray in both closed forms (at beta == 0
    # they run their unchanged uniaxial code).
    along = "" if beta == 0 else " (|sigma_x| along the load ray)"
    notes: List[str] = []

    t_total = float(sum(lam.ply_thicknesses_mm))
    N_cr_panel = panel_buckling_load(
        lam,
        cfg.panel.Lx_mm,
        cfg.panel.Ly_mm,
        boundary,
        loading="compression",
        transverse_stress_ratio=beta,
    )
    sigma_critical = N_cr_panel / t_total if t_total > 0 else float("inf")
    if np.isfinite(sigma_critical):
        notes.append(
            f"fe3d whole-panel buckling at {sigma_critical:.1f} MPa{along} is excluded from the "
            f"knockdown (CAI fixtures carry anti-buckling guides)"
        )

    source = "whole panel"
    if damage.delaminations:
        crit_idx = find_critical_interface(damage, lam)
        if crit_idx is not None:
            ellipses = [e for e in damage.delaminations if e.interface_index == crit_idx]
            critical_ellipse = max(ellipses, key=lambda e: e.area_mm2)
            N_cr_sub = sublaminate_buckling_load(
                lam,
                critical_ellipse,
                boundary=boundary,
                loading="compression",
                transverse_stress_ratio=beta,
            )
            thicknesses = lam.ply_thicknesses_mm
            upper_t = sum(thicknesses[: crit_idx + 1])
            lower_t = sum(thicknesses[crit_idx + 1 :])
            sub_t = min(upper_t, lower_t)
            if sub_t > 0:
                sigma_sublam = N_cr_sub / sub_t
                if sigma_sublam < sigma_critical:
                    sigma_critical = sigma_sublam
                    source = f"sublaminate over interface {crit_idx}"

    if not np.isfinite(sigma_critical) or sigma_critical <= 0:
        note = (
            "fe3d buckling: closed-form Rayleigh-Ritz returned a degenerate "
            "result, so no buckling onset is reported"
        )
        return sigma_pristine_MPa, 0.0, notes + [note]

    lambda_crit = sigma_critical / sigma_ref_MPa
    # Issue #133: say in-band that this channel is the closed form (#129),
    # the kernel semi_analytical's sublaminate buckling uses, not a 3D solve.
    notes.append(
        f"fe3d buckling onset {sigma_critical:.1f} MPa ({source}; buckling_eigenvalues) "
        f"is from the closed-form Rayleigh-Ritz kernel semi_analytical uses, not a "
        f"3D eigensolve (#129)"
    )
    _log.info(
        "fe3d buckling: sigma_crit=%.1f MPa (closed-form Rayleigh-Ritz)",
        sigma_critical,
    )
    return min(sigma_critical, sigma_pristine_MPa), lambda_crit, notes


def fe3d_cai_channels(
    cfg: AnalysisConfig,
    damage: DamageState,
    lam: Laminate,
    sigma_pristine_MPa: float,
) -> tuple[Optional[SublaminateGrowth], float]:
    """The two fe3d compression-after-impact channels, each in MPa.

    Returns ``(growth, sigma_fpf)``: the weakest delamination's growth by
    sublaminate buckling
    (:func:`bvidfe.analysis.semi_analytical.weakest_sublaminate_growth`,
    ``None`` without delaminations) and first-ply failure on the damaged
    mesh (``_fe3d_cai_first_ply_failure``, capped at ``sigma_pristine_MPa``).

    The two are on different scales: the growth stress is a closed-form
    far-field stress, the same one ``semi_analytical`` uses, while the
    first-ply-failure stress is fe3d's own and ``BvidAnalysis`` normalises
    it by an undamaged fe3d run before comparing the two (issue #166).
    """
    growth, sigma_fpf, _ = fe3d_cai_channels_and_modulus(cfg, damage, lam, sigma_pristine_MPa)
    return growth, sigma_fpf


def fe3d_cai_channels_and_modulus(
    cfg: AnalysisConfig,
    damage: DamageState,
    lam: Laminate,
    sigma_pristine_MPa: float,
) -> tuple[Optional[SublaminateGrowth], float, float]:
    """:func:`fe3d_cai_channels` and, from the first-ply failure solve, the
    panel's secant axial modulus in compression ``E_x`` (MPa, see
    :func:`axial_secant_modulus`): ``(growth, sigma_fpf, E_x)``.
    ``BvidAnalysis`` divides the damaged ``E_x`` by the undamaged one for
    the E11 knockdown (issue #114).

    Biaxial (``cfg.transverse_stress_ratio != 0``): the growth is that of
    the compression ray (:func:`weakest_sublaminate_growth` with the ratio,
    as ``semi_analytical`` computes it) and ``sigma_fpf`` is ``|sigma_x|``
    at first-ply failure along the ray (``_ratio_displacement``); ``E_x``
    stays the uniaxial modulus."""
    growth = _fe3d_cai_growth(cfg, damage, lam)
    sigma_fpf, modulus = _fe3d_cai_first_ply_failure_and_modulus(
        cfg, damage, lam, sigma_pristine_MPa
    )
    return growth, sigma_fpf, modulus


def _fe3d_cai_growth(
    cfg: AnalysisConfig, damage: DamageState, lam: Laminate
) -> Optional[SublaminateGrowth]:
    """The growth channel of :func:`fe3d_cai_channels_and_modulus`: the
    weakest delamination's growth along the compression ray of
    ``cfg.transverse_stress_ratio`` (``None`` without delaminations)."""
    if cfg.transverse_stress_ratio == 0:
        return weakest_sublaminate_growth(lam, damage, boundary=cfg.panel.boundary)
    return weakest_sublaminate_growth(
        lam,
        damage,
        boundary=cfg.panel.boundary,
        transverse_stress_ratio=cfg.transverse_stress_ratio,
    )


def _fe3d_tai_growth(
    cfg: AnalysisConfig, damage: DamageState, lam: Laminate
) -> Optional[SublaminateGrowth]:
    """The growth channel of fe3d TAI (``BvidAnalysis._fe3d_tai``): on a
    biaxial ray (``cfg.transverse_stress_ratio != 0``) the weakest
    delamination's growth under the tension ray, the same call as
    ``semi_analytical``'s (``_semi_analytical_tai_result``); ``None`` at
    ``transverse_stress_ratio == 0``, where no film is compressed."""
    if cfg.transverse_stress_ratio == 0:
        return None
    return weakest_sublaminate_growth(
        lam,
        damage,
        boundary=cfg.panel.boundary,
        loading="tension",
        transverse_stress_ratio=cfg.transverse_stress_ratio,
    )


def fe3d_cai(
    cfg: AnalysisConfig,
    damage: DamageState,
    lam: Laminate,
    sigma_pristine_MPa: float,
) -> float:
    """3D FE compression-after-impact strength (MPa), unnormalised.

    The smaller of the two :func:`fe3d_cai_channels`: the far-field stress
    at which the weakest delamination grows by sublaminate buckling and
    first-ply failure on the damaged mesh (capped at ``sigma_pristine_MPa``).
    ``BvidAnalysis`` does not use this minimum: it puts the first-ply-failure
    stress on the pristine scale first (see ``BvidAnalysis._fe3d``).

    Whole-panel buckling (:func:`fe3d_cai_buckling`) is left out: a CAI
    fixture's anti-buckling guides suppress it, so it is a property of the
    test setup rather than of the damage.
    """
    growth, sigma_fpf = fe3d_cai_channels(cfg, damage, lam, sigma_pristine_MPa)
    sigma_growth = growth.growth_stress_MPa if growth is not None else float("inf")
    return min(sigma_growth, sigma_fpf)


def fe3d_tai(
    cfg: AnalysisConfig,
    damage: DamageState,
    lam: Laminate,
    sigma_pristine_MPa: float,
) -> float:
    """3D FE tension-after-impact residual strength (MPa).

    First-ply failure (Tsai-Wu) on the damaged mesh in tension, as the
    loaded-edge reaction force over the gross section, capped at
    ``sigma_pristine_MPa``. The damage zone keeps its fibre-direction
    stiffness and fibre tension strength (delaminations and matrix cracks
    cut no fibres), and loses its matrix-dominated stiffness and
    strengths. The broken fibres under the impactor are the closed-form
    tiers' equivalent hole, a Whitney-Nuismer notch on the stress at the
    impact site (``_tai_fibre_damage_notch``); a damage state's own
    fibre-break core (``fiber_break_radius_mm``) sets the hole's minimum
    radius, as in the closed-form tiers. Raises :class:`FE3DSizeError`
    above the size cap.

    Biaxial (``cfg.transverse_stress_ratio != 0``): ``|sigma_x|`` at
    first-ply failure along the load ray, the hole's knockdown times the
    Lekhnitskii factor ``F(beta)`` (``tai_fibre_damage_hole``). The growth
    channel of a laterally compressed film is added by ``BvidAnalysis``.
    """
    return fe3d_tai_and_modulus(cfg, damage, lam, sigma_pristine_MPa)[0]


def fe3d_tai_and_modulus(
    cfg: AnalysisConfig,
    damage: DamageState,
    lam: Laminate,
    sigma_pristine_MPa: float,
) -> tuple[float, float]:
    """``(fe3d_tai, E_x)``: :func:`fe3d_tai` and, from the same solve, the
    damaged panel's secant axial modulus in tension (MPa, see
    :func:`axial_secant_modulus`). The fibre-damage hole is a notch on the
    stress only (``_tai_fibre_damage_notch``), so it does not lower
    ``E_x``."""
    basis, t0 = _fe3d_basis(cfg, damage, lam, label="fe3d TAI", tension=True, strain_sign=+1)
    notch = _tai_fibre_damage_notch(cfg, damage, lam, basis.mesh)
    sigma, modulus = _basis_failure_stress_and_modulus(
        cfg, basis, lam, "tsai_wu", notch, cfg.transverse_stress_ratio
    )
    hole = tai_fibre_damage_hole(cfg, damage, lam)
    if hole is not None and hole[1] <= 0.0:
        sigma = 0.0  # the hole is as wide as the panel: no net section left
    _log.info(
        "%s done: first-ply failure at %.1f MPa (total %.2fs)",
        _run_label("fe3d TAI", damage),
        min(sigma, sigma_pristine_MPa),
        time.time() - t0,
    )
    return min(sigma, sigma_pristine_MPa), modulus


def tai_hole_inputs(cfg: AnalysisConfig, lam: Laminate) -> dict:
    """Keyword arguments that size the TAI hole of ``cfg``'s damage
    (:func:`~bvidfe.failure.soutis_openhole.tai_hole`): the impact energy
    and the laminate thickness when the damage is predicted from an impact,
    none for a given damage state, whose dent sizes it."""
    if cfg.impact is None:
        return {}
    return {"impact_energy_J": cfg.impact.energy_J, "thickness_mm": lam.thickness_mm}


def tai_fibre_damage_hole(
    cfg: AnalysisConfig, damage: DamageState, lam: Laminate
) -> tuple[float, float] | None:
    """``(radius_mm, knockdown)`` of fe3d TAI's fibre-damage hole: the
    closed-form equivalent hole (:func:`~bvidfe.failure.soutis_openhole.tai_hole`,
    sized by ``cfg``'s impact energy, or by the dent of a given damage state)
    and its Whitney-Nuismer knockdown, finite-width corrected for the panel
    width ``Ly`` (:func:`~bvidfe.failure.soutis_openhole.fibre_damage_tai`).
    The radius is at least ``damage.fiber_break_radius_mm``, so a measured
    fibre-break core (a C-scan file) is covered by the hole whatever the
    mesh; the meshed core does not soften the fibres as well
    (``fe_mesh.apply_damage``, issue #164). A core without delaminations
    is a hole too (at the panel centre,
    ``fe_mesh.fibre_damage_hole_elements``; issue #206); ``None`` for an
    undamaged state. On a biaxial config (``cfg.transverse_stress_ratio !=
    0``) the knockdown is multiplied by the Lekhnitskii factor ``F(beta)``
    of the empirical tier (``fibre_damage_tai`` with the ratio), so the
    notch is ``1 / (k_h F)``: the same law, no new constant."""
    width = cfg.panel.Ly_mm
    sized_by = tai_hole_inputs(cfg, lam)
    R = tai_hole_radius_mm(lam.material, damage, width, **sized_by)
    if R <= 0:
        return None
    Kt_inf = lekhnitskii_kt_infinity(lam)
    beta = cfg.transverse_stress_ratio
    if beta == 0:
        kd = fibre_damage_tai(lam.material, damage, 1.0, Kt_inf, width, **sized_by)
    else:
        kd = fibre_damage_tai(
            lam.material,
            damage,
            1.0,
            Kt_inf,
            width,
            transverse_stress_ratio=beta,
            laminate=lam,
            **sized_by,
        )
    return R, kd


def _tai_fibre_damage_notch(
    cfg: AnalysisConfig, damage: DamageState, lam: Laminate, mesh: FeMesh
) -> np.ndarray | None:
    """Per-element stress multiplier for the broken fibres of fe3d TAI.

    Tension strength after impact is set by the fibres broken under the
    impactor. fe3d takes them to be the closed-form tiers' equivalent hole
    (``tai_fibre_damage_hole``), so both share one fibre-damage size and
    notch law and no constant is added. Below its fibre-damage threshold
    the hole (about 1-4 mm across) is far below the mesh: elements of 2-5
    mm, an index averaged over ``FPF_AVERAGING_RADIUS_MM`` (2.5 mm), against
    the Whitney-Nuismer distance ``wn_d0_mm`` (1 mm) that sets its strength.
    Above the threshold it spans several elements and is still not meshed:
    its strength is the closed form's, which the tests it is fitted to
    support, not a stress field that fe3d resolves.
    Meshed as a soft or empty core it was either missed (no element centre
    inside it at 5 mm) or smeared into the elements around it, and the
    knockdown did not converge (8-ply QI 30 J: 0.86 / 0.74 at 5 / 2.5 mm).
    It is instead a notch on the resolved field: the elements under it
    (``fe_mesh.fibre_damage_hole_elements``, every ply) see their averaged
    stress multiplied by ``1 / knockdown``, so the hole sits in the strain
    field of the delaminations and matrix cracks around it. A damage
    state's own fibre-break core is part of the hole (its radius is at
    least the core's) rather than a second, meshed fibre softening: the
    meshed core took elements by their centre and held none at 5 mm for
    cores under 3.5 mm, so a measured core switched the hole off and
    raised fe3d TAI above the same C-scan without one (issue #164).

    ``None`` when there is no hole (see ``tai_fibre_damage_hole``).
    """
    hole = tai_fibre_damage_hole(cfg, damage, lam)
    if hole is None:
        return None
    R, kd = hole
    if kd <= 0.0:
        return None  # no net section left: fe3d_tai_and_modulus returns 0
    return np.where(fibre_damage_hole_elements(mesh, damage, R), 1.0 / kd, 1.0)
