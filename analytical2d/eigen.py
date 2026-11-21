"""Radial eigenvalues of the Bessel problem on 0 <= xi <= 1.

Dirichlet (model A):   J0(mu) = 0
Robin (model B):       mu J1(mu) = Bi_r J0(mu)
Norm (both):           N_n = int_0^1 xi J0^2(mu_n xi) dxi = 1/2 [J0^2(mu_n) + J1^2(mu_n)]
"""
import numpy as np
from scipy.optimize import brentq
from scipy.special import j0, j1, jn_zeros


def dirichlet_eigenvalues(N: int) -> np.ndarray:
    """First N positive zeros of J0."""
    return jn_zeros(0, N)


def robin_eigenvalues(Bi: float, N: int, pts_per_root: int = 50) -> np.ndarray:
    """First N positive roots of f(mu) = mu J1(mu) - Bi J0(mu), Bi > 0.

    Sign changes of f are bracketed on a fine grid (``pts_per_root`` points per pi)
    and refined with brentq. Bi = inf returns the Dirichlet zeros.
    """
    if np.isinf(Bi):
        return dirichlet_eigenvalues(N)
    if Bi <= 0:
        raise ValueError("Bi must be > 0 (Bi = 0 has the root mu = 0, not handled here)")

    def f(m):
        return m * j1(m) - Bi * j0(m)

    # mu_n lies in (j_{1,n-1}, j_{0,n}) and j_{0,N} < (N + 1) pi
    grid = np.linspace(1e-12, (N + 1) * np.pi, pts_per_root * (N + 1) + 1)
    v = f(grid)
    idx = np.nonzero(np.sign(v[:-1]) * np.sign(v[1:]) < 0)[0]
    roots = np.array([brentq(f, grid[i], grid[i + 1], xtol=1e-14, rtol=1e-15) for i in idx[:N]])
    if roots.size < N:
        raise RuntimeError(f"found {roots.size} roots, expected {N}")
    return roots


def eigenvalues(Bi: float, N: int) -> np.ndarray:
    return dirichlet_eigenvalues(N) if np.isinf(Bi) else robin_eigenvalues(Bi, N)


def norms(mu: np.ndarray) -> np.ndarray:
    """N_n = 1/2 [J0^2(mu_n) + J1^2(mu_n)]."""
    return 0.5 * (j0(mu) ** 2 + j1(mu) ** 2)
