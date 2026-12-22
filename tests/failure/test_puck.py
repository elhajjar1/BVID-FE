"""Tests for the Puck (1998) action-plane failure criterion.

Reference points are computed by hand from the Puck-Schürmann master
fracture body. The pinned cases are:

  * Pure axial tension sigma_1 = X_t            -> fiber-mode index = 1.0
  * Pure axial compression sigma_1 = -X_c       -> fiber-mode index = 1.0
  * Pure transverse tension sigma_2 = Y_t       -> IFF Mode-A index = 1.0
  * Pure transverse shear tau_23 = Y_t          -> IFF Mode-A index = 1.0
  * Pure transverse compression sigma_2 = -Y_c  -> IFF Mode-B/C index = 1.0
  * Transverse pressure with all three shears   -> IFF Mode-B/C index = 0.5
"""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest

from bvidfe.core.material import MATERIAL_LIBRARY
from bvidfe.failure.evaluator import (
    _CRITERION_REGISTRY,
    _CRITERION_SCALAR_REGISTRY,
    FailureEvaluator,
)
from bvidfe.failure.puck import puck_index, puck_index_batch

# ---------------------------------------------------------------------------
# Registry wiring
# ---------------------------------------------------------------------------


def test_puck_in_batch_registry():
    assert "puck" in _CRITERION_REGISTRY
    assert _CRITERION_REGISTRY["puck"] is puck_index_batch


def test_puck_in_scalar_registry():
    assert "puck" in _CRITERION_SCALAR_REGISTRY
    assert _CRITERION_SCALAR_REGISTRY["puck"] is puck_index


def test_failure_evaluator_constructs_with_puck():
    m = MATERIAL_LIBRARY["IM7/8552"]
    ev = FailureEvaluator(m, criterion="puck")
    assert ev.criterion == "puck"
    assert ev._evaluate_fn is puck_index_batch
    assert ev._scalar_fn is puck_index


# ---------------------------------------------------------------------------
# Hand-computed reference points
# ---------------------------------------------------------------------------


def test_pure_axial_tension_at_Xt_is_one():
    """sigma_1 = X_t, all other components zero -> fiber-mode index = 1.0."""
    m = MATERIAL_LIBRARY["IM7/8552"]
    idx = puck_index(m, [m.Xt, 0.0, 0.0, 0.0, 0.0, 0.0])
    assert idx == pytest.approx(1.0, abs=1e-9)


def test_pure_axial_compression_at_minus_Xc_is_one():
    """sigma_1 = -X_c, all other components zero -> fiber-mode index = 1.0."""
    m = MATERIAL_LIBRARY["IM7/8552"]
    idx = puck_index(m, [-m.Xc, 0.0, 0.0, 0.0, 0.0, 0.0])
    assert idx == pytest.approx(1.0, abs=1e-9)


def test_pure_transverse_tension_at_Yt_is_one():
    """sigma_2 = Y_t, all other components zero -> IFF Mode-A index = 1.0 on
    the theta = 0 fracture plane (sigma_n = Y_t, tau_nt = tau_n1 = 0)."""
    m = MATERIAL_LIBRARY["IM7/8552"]
    idx = puck_index(m, [0.0, m.Yt, 0.0, 0.0, 0.0, 0.0])
    # theta = 0 lies exactly on the 37-point grid (centre sample), so the
    # IFF index there is analytic-exact; no angular-resolution slop.
    assert idx == pytest.approx(1.0, abs=1e-9)


# Round strengths for hand calculation: R_A = 200 / (2 x 1.25) = 80 MPa.
_ROUND = replace(
    MATERIAL_LIBRARY["IM7/8552"],
    Yt=50.0,
    Yc=200.0,
    S12=100.0,
    puck_p_nt_plus=0.30,
    puck_p_nt_minus=0.25,
)


def test_pure_transverse_shear_at_Yt_is_one():
    """tau_23 = Y_t is a principal tension Y_t on the 45 deg plane, where
    sigma_n = Y_t and tau_nt = 0, so the index is that of sigma_2 = Y_t.
    45 deg is on the grid, and no plane is worse for these strengths: with
    S = sin 2theta, C = cos 2theta the index is
    sqrt((50 C / 80)^2 + (0.8125 S)^2) + 0.1875 S."""
    idx = puck_index(_ROUND, [0.0, 0.0, 0.0, _ROUND.Yt, 0.0, 0.0])
    assert idx == pytest.approx(1.0, abs=1e-9)


def test_pure_transverse_compression_at_minus_Yc_is_one():
    """sigma_2 = -Y_c fails on the plane cos^2(theta) = 1 / (2 (1 + p-))
    with index exactly 1: that is what R_A = Y_c / (2 (1 + p-)) is derived
    from. For p- = 0.25 the plane is at 50.8 deg and the nearest grid plane,
    50 deg, gives 0.9996."""
    m = replace(MATERIAL_LIBRARY["IM7/8552"], puck_p_nt_minus=0.25)
    idx = puck_index(m, [0.0, -m.Yc, 0.0, 0.0, 0.0, 0.0])
    assert idx == pytest.approx(1.0, abs=1e-3)
    assert idx <= 1.0


def test_combined_shear_by_hand():
    """sigma_2 = sigma_3 = -64, tau_23 = 24, tau_13 = -12.5, tau_12 = 60 MPa.

    On the plane at theta (s = sin, c = cos) sigma_n = -64 + 24 sin 2theta,
    tau_nt = 24 cos 2theta and tau_n1 = 60 c - 12.5 s. At theta = 0

        tau_nt / R_A       =  24 / 80         =  0.3
        tau_n1 / S12       =  60 / 100        =  0.6
        p- sigma_n / R_A   =  0.25 (-64) / 80 = -0.2
        f = sqrt(0.09 + 0.36 + 0.04) - 0.2 = 0.7 - 0.2 = 0.5

    and there df/dtheta = (0.6 (-0.125) + (-0.2) 0.15) / 0.7 + 0.15 = 0:
    the critical plane is theta = 0."""
    stress = [0.0, -64.0, -64.0, 24.0, -12.5, 60.0]
    assert puck_index(_ROUND, stress) == pytest.approx(0.5, abs=1e-12)
    # tau_13 and tau_12 swapped with the plane's normal turned by 90 deg
    # (axes 2 -> 3, 3 -> -2): the same state, critical at theta = 90 deg.
    turned = [0.0, -64.0, -64.0, -24.0, 60.0, 12.5]
    assert puck_index(_ROUND, turned) == pytest.approx(0.5, abs=1e-12)


def test_index_is_the_worst_traction_over_the_planes():
    """Random states against the module's formulas applied to the traction
    of the full stress tensor on each plane, no 2-3 rotation formula used."""
    R_A, Yt, S12 = 80.0, 50.0, 100.0
    rng = np.random.default_rng(31)
    for s1, s2, s3, t23, t13, t12 in rng.standard_normal((20, 6)) * 60.0:
        sigma = np.array([[s1, t12, t13], [t12, s2, t23], [t13, t23, s3]])
        worst = 0.0
        for theta in np.radians(np.arange(-90, 91, 5)):
            normal = np.array([0.0, np.cos(theta), np.sin(theta)])
            tangent = np.array([0.0, -np.sin(theta), np.cos(theta)])
            traction = sigma @ normal
            s_n, t_nt, t_n1 = traction @ normal, traction @ tangent, traction[0]
            if s_n >= 0.0:
                f = 0.3 * s_n / R_A + np.sqrt(
                    (t_nt / R_A) ** 2 + (t_n1 / S12) ** 2 + ((1 - 0.3 * Yt / R_A) * s_n / Yt) ** 2
                )
            else:
                f = 0.25 * s_n / R_A + np.sqrt(
                    (t_nt / R_A) ** 2 + (t_n1 / S12) ** 2 + (0.25 * s_n / R_A) ** 2
                )
            worst = max(worst, f)
        fibre = s1 / _ROUND.Xt if s1 >= 0 else -s1 / _ROUND.Xc
        idx = puck_index(_ROUND, [s1, s2, s3, t23, t13, t12])
        assert idx == pytest.approx(max(worst, fibre), rel=1e-12)


# ---------------------------------------------------------------------------
# Benign-state sanity check
# ---------------------------------------------------------------------------


def test_benign_stress_state_well_below_failure():
    """A stress state at 10% of every strength loaded *one component at a
    time* should yield a Puck index well below 0.2 — far from failure
    for any criterion mode. (Loading every component simultaneously
    sums under the square-root, so the SRSS-style envelope climbs faster
    than a Tsai-Wu quadratic; pinning each component in isolation is
    the cleaner sanity bound.)"""
    m = MATERIAL_LIBRARY["IM7/8552"]
    for component_idx, scale in enumerate([m.Xt, m.Yt, m.Yt, m.S23, m.S12, m.S12]):
        stress = [0.0] * 6
        stress[component_idx] = 0.1 * scale
        idx = puck_index(m, stress)
        assert idx < 0.2, f"component {component_idx} gave index {idx}"


# ---------------------------------------------------------------------------
# Vectorised vs scalar equivalence
# ---------------------------------------------------------------------------


def test_puck_index_batch_matches_scalar():
    """Numerical equivalence between puck_index_batch and the scalar
    puck_index across a random batch — both walk the same 37-point
    action-plane sweep."""
    m = MATERIAL_LIBRARY["IM7/8552"]
    rng = np.random.default_rng(19)
    stresses = rng.standard_normal((25, 6)) * 300.0
    batch = puck_index_batch(m, stresses)
    scalar = np.array([puck_index(m, s) for s in stresses])
    np.testing.assert_allclose(batch, scalar, rtol=1e-12, atol=1e-9)


def test_puck_index_batch_preserves_leading_axes():
    """``puck_index_batch`` must accept ``(n, m, 6)`` and return ``(n, m)``
    so ``FailureEvaluator.evaluate`` can pass its ``(n_elem, n_gp, 6)``
    stress array unchanged."""
    m = MATERIAL_LIBRARY["IM7/8552"]
    rng = np.random.default_rng(23)
    stresses = rng.standard_normal((4, 8, 6)) * 100.0
    assert puck_index_batch(m, stresses).shape == (4, 8)


@pytest.mark.parametrize("c", [0.1, 0.5, 2.0, 7.3])
def test_puck_index_is_degree_one_homogeneous(c):
    """puck(c * sigma) == c * puck(sigma) for c > 0.

    The fe3d FPF solve relies on this to find the critical load multiplier
    analytically (c_crit = 1 / idx_ref) from a single linear-static solve.
    """
    m = MATERIAL_LIBRARY["IM7/8552"]
    rng = np.random.default_rng(29)
    stresses = rng.standard_normal((50, 6)) * 200.0
    np.testing.assert_allclose(
        puck_index_batch(m, c * stresses),
        c * puck_index_batch(m, stresses),
        rtol=1e-12,
        atol=1e-12,
    )


def test_puck_zero_stress_gives_zero():
    m = MATERIAL_LIBRARY["IM7/8552"]
    assert puck_index(m, [0.0, 0.0, 0.0, 0.0, 0.0, 0.0]) == 0.0


def test_puck_via_evaluator():
    """FailureEvaluator with criterion='puck' returns the same index as
    direct puck_index calls — pins the dispatcher wiring."""
    m = MATERIAL_LIBRARY["IM7/8552"]
    ev = FailureEvaluator(m, criterion="puck")
    stress_field = np.array([[[0.0, m.Yt, 0.0, 0.0, 0.0, 0.0]]])
    rpt = ev.evaluate(stress_field)
    assert rpt.max_index == pytest.approx(1.0, abs=1e-9)
    assert rpt.criterion == "puck"
