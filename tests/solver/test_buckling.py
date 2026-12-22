import numpy as np
import pytest
import scipy.sparse as sp
from scipy.sparse.linalg import ArpackError

from bvidfe.solver import buckling
from bvidfe.solver.buckling import linear_buckling


def test_linear_buckling_2x2_diagonal_eigenvalues():
    """Handcrafted 2x2 diagonal generalized eigenproblem with known eigenvalues."""
    K = sp.csc_matrix(np.diag([2.0, 4.0]))
    Kg = sp.csc_matrix(np.diag([1.0, 1.0]))
    eigs, modes = linear_buckling(K, Kg, n_modes=2)
    eigs = sorted(eigs)
    assert abs(eigs[0] - 2.0) < 1e-6
    assert abs(eigs[1] - 4.0) < 1e-6


def test_linear_buckling_returns_requested_number_of_modes():
    # Small 5x5 SPD system
    rng = np.random.default_rng(42)
    A = rng.random((5, 5))
    K_dense = A @ A.T + 5 * np.eye(5)
    Kg_dense = np.eye(5)
    K = sp.csc_matrix(K_dense)
    Kg = sp.csc_matrix(Kg_dense)
    eigs, modes = linear_buckling(K, Kg, n_modes=3)
    assert len(eigs) == 3
    assert modes.shape == (5, 3)


def test_linear_buckling_modes_are_normalized_or_finite():
    """Mode shapes are finite and non-trivial."""
    K = sp.csc_matrix(np.diag([2.0, 4.0, 6.0]))
    Kg = sp.csc_matrix(np.eye(3))
    eigs, modes = linear_buckling(K, Kg, n_modes=2)
    assert np.all(np.isfinite(modes))
    # Each column mode should have at least one nonzero entry
    col_norms = np.linalg.norm(modes, axis=0)
    assert np.all(col_norms > 1e-6)


# The dense solver below 50 DOF, ARPACK from there.
_BOTH_PATHS = pytest.mark.parametrize("n", [20, 60], ids=["dense", "sparse"])


@_BOTH_PATHS
def test_indefinite_geometric_stiffness_with_exact_eigenvalues(n):
    """K = I and Kg = diag(1, -1/2, 1/3, -1/4, ...): lambda = 1, 3, 5, ...
    (issue #222: ARPACK returned -0.0058 and 0.0055 at n = 60, and the dense
    path raised LinAlgError, since both need a positive definite Kg)."""
    i = np.arange(1, n + 1)
    Kg = sp.diags(np.where(i % 2 == 1, 1.0, -1.0) / i).tocsc()
    eigs, modes = linear_buckling(sp.identity(n, format="csc"), Kg, n_modes=3)
    np.testing.assert_allclose(eigs, [1.0, 3.0, 5.0], rtol=1e-12)
    # Mode j is the unit vector of its DOF, scaled to phi' Kg phi = 1.
    expected = np.zeros((n, 3))
    expected[[0, 2, 4], [0, 1, 2]] = np.sqrt([1.0, 3.0, 5.0])
    np.testing.assert_allclose(np.abs(modes), expected, atol=1e-10)


@_BOTH_PATHS
def test_full_matrices_with_exact_eigenvalues(n):
    """K = X' D X and Kg = X' D M X with D, M diagonal have mu = M exactly;
    half the load is tensile."""
    rng = np.random.default_rng(7)
    X = np.eye(n) + 0.02 * rng.standard_normal((n, n))
    D = np.linspace(1.0, 50.0, n)
    mu = np.linspace(-0.8, 0.5, n)
    K = X.T @ (D[:, None] * X)
    Kg = X.T @ ((D * mu)[:, None] * X)
    eigs, modes = linear_buckling(sp.csc_matrix(K), sp.csc_matrix(Kg), n_modes=2)
    np.testing.assert_allclose(eigs, 1.0 / mu[[-1, -2]], rtol=1e-9)
    np.testing.assert_allclose(K @ modes, Kg @ modes * eigs, atol=1e-7)
    np.testing.assert_allclose(modes.T @ Kg @ modes, np.eye(2), atol=1e-9)


@_BOTH_PATHS
def test_an_arpack_failure_is_solved_dense(monkeypatch, n):
    """SciPy 1.14's ARPACK stops on a load with few distinct eigenvalues."""

    def _fails(*_a, **_kw):
        raise ArpackError(-9999)

    monkeypatch.setattr(buckling, "eigsh", _fails)
    load = np.zeros(n)
    load[3], load[4], load[5] = 0.5, -100.0, 0.25
    K, Kg = sp.identity(n, format="csc"), sp.diags(load).tocsc()
    eigs, modes = linear_buckling(K, Kg, n_modes=3)
    np.testing.assert_allclose(eigs, [2.0, 4.0], rtol=1e-12)
    np.testing.assert_allclose(modes.T @ Kg @ modes, np.eye(2), atol=1e-12)
    if n >= 50:
        monkeypatch.setattr(buckling, "_MAX_DENSE_DOF", n - 1)
        with pytest.raises(ArpackError):
            linear_buckling(K, Kg, n_modes=3)


@_BOTH_PATHS
def test_only_the_buckling_modes_of_the_load_are_returned(n):
    """A mode in tension or without load does not buckle."""
    K = sp.identity(n, format="csc")
    load = np.zeros(n)
    load[3], load[4] = 0.5, -100.0
    eigs, modes = linear_buckling(K, sp.diags(load).tocsc(), n_modes=3)
    np.testing.assert_allclose(eigs, [2.0], rtol=1e-12)
    assert modes.shape == (n, 1)
    for tensile in (-1.0 / np.arange(1, n + 1), np.zeros(n)):
        eigs, modes = linear_buckling(K, sp.diags(tensile).tocsc(), n_modes=3)
        assert eigs.shape == (0,) and modes.shape == (n, 0)
