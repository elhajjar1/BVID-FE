"""Linear buckling eigenvalue solver.

Solves the symmetric generalized eigenproblem:
    K . phi = lambda * K_g . phi

Returns the `n_modes` smallest positive eigenvalues and their mode shapes.
K_g is indefinite when parts of the structure are in tension, and the
symmetric eigensolvers need a positive definite matrix on the right, so the
reciprocal problem K_g . phi = mu * K . phi is solved for its largest
mu = 1 / lambda (scipy's `eigh`, or `eigsh` on large sparse systems).
"""

from __future__ import annotations

import numpy as np
import scipy.sparse as sp
from scipy.linalg import eigh
from scipy.sparse.linalg import ArpackError, LinearOperator, eigsh, splu

# A mu below this fraction of the largest |mu| is round-off of a zero
# eigenvalue of Kg (a mode without load), not a buckling mode.
_MU_ZERO_TOL = 1e-12

# The largest system solved dense when ARPACK fails (0.4 GB of matrices).
_MAX_DENSE_DOF = 5000


def linear_buckling(
    K: sp.spmatrix,
    Kg: sp.spmatrix,
    n_modes: int = 3,
) -> tuple[np.ndarray, np.ndarray]:
    """Solve K phi = lambda Kg phi for the `n_modes` smallest positive eigenvalues.

    Parameters
    ----------
    K : (n, n) sparse symmetric positive-definite elastic stiffness.
    Kg : (n, n) sparse symmetric geometric stiffness (may be indefinite or
        singular), signed so that a compressive prestress is positive.
    n_modes : number of smallest eigenvalues to return (default 3).

    Returns
    -------
    eigenvalues : ndarray of shape (m,), sorted ascending, all > 0.
    mode_shapes : ndarray of shape (n, m), one mode per column, scaled to
        phi' Kg phi = 1.

    ``m`` is ``n_modes``, or fewer when the load has fewer buckling modes:
    0 for no prestress or one that is tensile everywhere.
    """
    n = K.shape[0]
    if K.shape != Kg.shape:
        raise ValueError(f"K shape {K.shape} != Kg shape {Kg.shape}")
    if n_modes <= 0 or n_modes > n:
        raise ValueError(f"n_modes must satisfy 0 < n_modes <= {n}, got {n_modes}")

    K_csc = K.tocsc()
    Kg_csc = Kg.tocsc()
    if Kg_csc.count_nonzero() == 0:
        return np.empty(0), np.empty((n, 0))  # ARPACK cannot start on Kg = 0

    # For small systems, ARPACK can be slow/unstable, so they are solved dense.
    # So is a load with few distinct eigenvalues (one prestressed corner of
    # the structure): it can leave ARPACK without a new search direction,
    # which older SciPy reports as an error.
    if n < 50:
        mu, modes = _dense_modes(K_csc, Kg_csc)
    else:
        try:
            return _largest_modes(*_sparse_modes(K_csc, Kg_csc, n_modes), n_modes)
        except ArpackError:
            if n > _MAX_DENSE_DOF:
                raise
            mu, modes = _dense_modes(K_csc, Kg_csc)
    return _largest_modes(mu, modes, float(np.abs(mu).max()), n_modes)


def _dense_modes(K: sp.csc_matrix, Kg: sp.csc_matrix) -> tuple[np.ndarray, np.ndarray]:
    """Every ``mu`` and mode of ``Kg phi = mu K phi``."""
    return eigh(Kg.toarray(), K.toarray())


def _sparse_modes(
    K: sp.csc_matrix, Kg: sp.csc_matrix, n_modes: int
) -> tuple[np.ndarray, np.ndarray, float]:
    """The ``n_modes`` largest ``mu`` of ``Kg phi = mu K phi``, their modes
    and the largest ``|mu|``."""
    # A deterministic v0 keeps ARPACK reproducible across runs. Without it,
    # scipy seeds from numpy's global random state, so test ordering (or any
    # upstream consumer of np.random) can flip ARPACK's convergence path on
    # problems with nearly-degenerate buckling modes.
    n = K.shape[0]
    v0 = np.random.default_rng(0).standard_normal(n)
    K_inv = LinearOperator((n, n), matvec=splu(K).solve, dtype=float)
    mu, modes = eigsh(Kg, k=n_modes, M=K, Minv=K_inv, which="LA", v0=v0)
    ends = eigsh(Kg, k=1, M=K, Minv=K_inv, which="LM", v0=v0, return_eigenvectors=False)
    return mu, modes, abs(float(ends[0]))


def _largest_modes(
    mu: np.ndarray, modes: np.ndarray, mu_max: float, n_modes: int
) -> tuple[np.ndarray, np.ndarray]:
    """``1 / mu`` and the modes of the up to ``n_modes`` largest positive
    ``mu``, scaled to ``phi' Kg phi = 1``."""
    order = np.argsort(-mu)[:n_modes]
    order = order[mu[order] > _MU_ZERO_TOL * mu_max]
    # eigh and eigsh scale the modes to phi' K phi = 1, so phi' Kg phi = mu.
    return 1.0 / mu[order], modes[:, order] / np.sqrt(mu[order])
