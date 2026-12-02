"""Phase 2: radial source with loading-dependent heat of adsorption (model B).

Only the isosteric heat varies with the local loading; the adsorption rate is uniform and
equal to its bed average at the peak time t* (``ndot.ndot_bar``):

    n_a(xi) = n_a(P*, Tbar(xi))                    modified Dubinin-Astakhov isotherm
    dH(xi)  = alpha [ln(n0/n_a(xi))]^(1/b)
    q(xi)   = rho_s (1-eps_b) dH(xi) ndot + eps_b dP/dt*
    Tbar(xi) = int_0^1 T(xi, eta) deta             axial average (model B series)

Fixed point (``solve_variable_dH``): start from s = 1 with
q_ref = rho_s (1-eps_b) dH(n_a bar) ndot + eps_b dP/dt*, then alternate
Tbar from the series <-> q(xi), s = q/q_ref, until max |Delta Tbar| < tol.
The projection of s uses s_n = s_n[1] + projection of (s - 1), so that a uniform source is
represented exactly (analytic coefficients) and only the small variation is integrated.
"""
from dataclasses import dataclass, field

import numpy as np

from . import isotherm, series
from .params import TEST13, Test13


def delta_H(n_a, p: Test13 = TEST13):
    """Isosteric heat alpha [ln(n0/n_a)]^(1/b), J/mol (beta cancels)."""
    return isotherm.delta_H(n_a, p)


def q_of_xi(xi, Tbar_xi, P_star, Pdot_star, ndot, p: Test13 = TEST13, dH_func=None):
    """Volumetric source q(xi), W/m3, for the local axial-mean temperature Tbar(xi).

    ``dH_func`` (n_a -> J/mol) replaces ``delta_H`` (used by the constant-dH limit test).
    Returns (q, n_a, dH) on the ``xi`` grid.
    """
    Tbar_xi = np.broadcast_to(np.asarray(Tbar_xi, float), np.shape(xi))
    na = isotherm.n_a(P_star, Tbar_xi, p)
    dH = (dH_func or (lambda n: delta_H(n, p)))(na)
    dH = np.broadcast_to(np.asarray(dH, float), np.shape(xi))
    q = p.rho_s * (1 - p.eps_b) * dH * ndot + p.eps_b * Pdot_star
    return q, na, dH


@dataclass
class VariableDHResult:
    xi: np.ndarray
    s: np.ndarray                 # q(xi)/q_ref
    q: np.ndarray                 # W/m3
    n_a: np.ndarray               # mol/kg
    dH: np.ndarray                # J/mol
    Tbar: np.ndarray              # K, axial mean temperature (converged)
    Tbar_uniform: np.ndarray      # K, axial mean with s = 1
    q_ref: float
    iterations: int               # number of source updates
    updates: list = field(default_factory=list)   # max |Delta Tbar| per update, K
    sol: series.Solution = None           # converged series
    sol_uniform: series.Solution = None   # s = 1 (Phase 1 model B)

    def T(self, xi, eta, p: Test13 = TEST13):
        """Temperature field of the converged solution, K."""
        return p.T_inf + self.q_ref * p.R ** 2 / p.keff * self.sol.theta(xi, eta)

    def T_uniform(self, xi, eta, p: Test13 = TEST13):
        return p.T_inf + self.q_ref * p.R ** 2 / p.keff * self.sol_uniform.theta(xi, eta)


def _solution(p, shat, N):
    return series.Solution(p.eps, p.Bi_r, p.Bi_L, N, shat=shat)


def solve_variable_dH(ndot, P_star, Pdot_star, na_bar, p: Test13 = TEST13, N=150,
                      n_xi=2001, tol=1e-2, max_iter=20, dH_func=None) -> VariableDHResult:
    """Fixed-point iteration for the loading-dependent source, model B (Bi_r, Bi_L of ``p``).

    ndot: bed-average rate at t*, mol/(kg s); P_star, Pdot_star: Pa, Pa/s; na_bar: bed-average
    loading at t* (sets q_ref through dH(na_bar)). Raises RuntimeError if not converged.
    """
    dHf = dH_func or (lambda n: delta_H(n, p))
    xi = np.linspace(0.0, 1.0, n_xi)
    q_ref = p.rho_s * (1 - p.eps_b) * float(np.asarray(dHf(na_bar))) * ndot + p.eps_b * Pdot_star
    scale = q_ref * p.R ** 2 / p.keff
    sol0 = _solution(p, None, N)                      # s = 1, analytic coefficients
    shat1 = sol0.shat.copy()
    Tbar0 = p.T_inf + scale * sol0.theta_axial_mean(xi)
    Tbar, sol, updates = Tbar0, sol0, []
    for k in range(1, max_iter + 1):
        q, na, dH = q_of_xi(xi, Tbar, P_star, Pdot_star, ndot, p, dHf)
        s = q / q_ref
        shat = shat1 + series.shat_projection(sol0.mu, xi, s - 1.0)
        sol = _solution(p, shat, N)
        Tnew = p.T_inf + scale * sol.theta_axial_mean(xi)
        updates.append(float(np.max(np.abs(Tnew - Tbar))))
        Tbar = Tnew
        if updates[-1] < tol:
            q, na, dH = q_of_xi(xi, Tbar, P_star, Pdot_star, ndot, p, dHf)
            return VariableDHResult(xi, q / q_ref, q, na, dH, Tbar, Tbar0, q_ref, k, updates,
                                    sol, sol0)
    raise RuntimeError(f"variable-dH iteration not converged in {max_iter} iterations: "
                       f"updates {updates}")
