"""Single-series solution of the steady 2D problem (models A and B).

    (1/xi) d_xi(xi d_xi Theta) + eps^2 d_eta,eta Theta = -s(xi)
    d_xi Theta(0)=0, d_xi Theta(1) = -Bi_r Theta(1),
    d_eta Theta(0) = Bi_L Theta(0), d_eta Theta(1) = -Bi_L Theta(1)

    Theta(xi,eta) = sum_n (s_n/mu_n^2) Phi_n(eta) J0(mu_n xi),   a_n = mu_n/eps

Model A is Bi_r = Bi_L = inf (pass ``np.inf``). Phi_n is written in the stable form
(x = eta - 1/2, E = exp(-a), D = a(1-E) + Bi_L(1+E)):

    Phi     = 1 - c [e^{a(|x|-1/2)} + e^{-a(|x|+1/2)}],   c = Bi_L/D  (1/(1+E) if Bi_L = inf)
    dPhi    = -c a sign(x) [e^{a(|x|-1/2)} - e^{-a(|x|+1/2)}]
    Phi_bar = 1 - 2 c (1-E)/a

which never evaluates cosh/sinh of large arguments.

Optional inlet-enthalpy term (H3, g = 1): the PDE gains -Pi Theta on the left and
-Pi Theta_H2 on the right, Pi = (mdot/V) cpg R^2/keff. The radial eigenvalues are unchanged;
each mode uses lambda_n = mu_n^2 + Pi, coefficient (s_n + Pi Theta_H2 c_n)/lambda_n with
c_n the projection of 1, and a_n = sqrt(lambda_n)/eps inside Phi_n. Pi = 0 gives the
original problem.
"""
from dataclasses import dataclass, field

import numpy as np
from scipy.special import i0, i1, j0, j1

from . import eigen


# ---------------------------------------------------------------- source projection
def shat_uniform(mu):
    """Coefficients of s = 1: s_n = 2 J1(mu)/(mu (J0^2 + J1^2))."""
    return 2 * j1(mu) / (mu * (j0(mu) ** 2 + j1(mu) ** 2))


def shat_projection(mu, xi, s):
    """s_n = (1/N_n) int_0^1 xi s(xi) J0(mu_n xi) dxi (trapezoid on the given xi grid).

    ``s`` is any array on ``xi`` (phase 2 passes the loading-dependent source here).
    """
    xi = np.asarray(xi, float)
    s = np.broadcast_to(np.asarray(s, float), xi.shape)
    integrand = xi * s * j0(np.outer(mu, xi))
    return np.trapezoid(integrand, xi, axis=1) / eigen.norms(mu)


# ---------------------------------------------------------------- axial functions
def _c(a, Bi_L):
    E = np.exp(-a)
    if np.isinf(Bi_L):
        return 1.0 / (1.0 + E)
    return Bi_L / (a * (1.0 - E) + Bi_L * (1.0 + E))


def phi(eta, a, Bi_L):
    """Phi_n(eta), shape (len(eta), len(a))."""
    x = np.abs(np.asarray(eta, float).reshape(-1, 1) - 0.5)
    g = np.exp(a * (x - 0.5)) + np.exp(-a * (x + 0.5))
    return 1.0 - _c(a, Bi_L) * g


def dphi_deta(eta, a, Bi_L):
    """dPhi_n/deta, shape (len(eta), len(a))."""
    x = np.asarray(eta, float).reshape(-1, 1) - 0.5
    ax = np.abs(x)
    h = np.exp(a * (ax - 0.5)) - np.exp(-a * (ax + 0.5))
    return -_c(a, Bi_L) * a * np.sign(x) * h


def phi_mean(a, Bi_L):
    """Axial mean int_0^1 Phi_n deta."""
    return 1.0 - 2.0 * _c(a, Bi_L) * (1.0 - np.exp(-a)) / a


def _squeeze(out):
    out = np.squeeze(out)
    return out[()] if out.ndim == 0 else out


# ---------------------------------------------------------------- solution object
@dataclass
class Solution:
    """Truncated series for given eps = R/L, Bi_r, Bi_L and source coefficients s_n."""
    eps: float
    Bi_r: float
    Bi_L: float
    N: int = 100
    shat: np.ndarray | None = None          # None -> uniform source
    Pi: float = 0.0                         # inlet-enthalpy number (H3); 0 -> off
    theta_H2: float = 0.0                   # keff (T_H2 - T_ref)/(q_ref R^2)
    mu: np.ndarray = field(init=False)
    a: np.ndarray = field(init=False)

    def __post_init__(self):
        self.mu = eigen.eigenvalues(self.Bi_r, self.N)
        self.lam = self.mu ** 2 + self.Pi
        self.a = np.sqrt(self.lam) / self.eps
        if self.shat is None:
            self.shat = shat_uniform(self.mu)
        self.shat = np.asarray(self.shat, float)[: self.N]
        self.coef = (self.shat + self.Pi * self.theta_H2 * shat_uniform(self.mu)) / self.lam

    @classmethod
    def from_source(cls, eps, Bi_r, Bi_L, xi, s, N=100, Pi=0.0, theta_H2=0.0):
        """Series for an arbitrary radial source s(xi) given on a fine grid ``xi``."""
        mu = eigen.eigenvalues(Bi_r, N)
        return cls(eps, Bi_r, Bi_L, N, shat=shat_projection(mu, xi, s), Pi=Pi,
                   theta_H2=theta_H2)

    # --- field and derived quantities (arrays: rows = eta, columns = xi)
    def _J0(self, xi):
        return j0(np.outer(self.mu, np.atleast_1d(np.asarray(xi, float))))

    def theta(self, xi, eta):
        """Theta on the tensor grid (eta, xi); squeezed (scalar for scalar input)."""
        return _squeeze((phi(eta, self.a, self.Bi_L) * self.coef) @ self._J0(xi))

    def theta_axial_mean(self, xi):
        """int_0^1 Theta deta as a function of xi."""
        return _squeeze((phi_mean(self.a, self.Bi_L) * self.coef) @ self._J0(xi))

    def theta_volume_mean(self):
        """int_0^1 int_0^1 2 xi Theta dxi deta."""
        return float(np.sum(self.coef * phi_mean(self.a, self.Bi_L) * 2 * j1(self.mu) / self.mu))

    def theta_max(self):
        """Theta(0, 1/2): maximum for a source that does not increase with xi."""
        return float(self.theta(0.0, 0.5))

    def dtheta_dxi(self, xi, eta):
        """dTheta/dxi on the grid (eta, xi), term-by-term derivative."""
        dJ = -self.mu[:, None] * j1(np.outer(self.mu, np.atleast_1d(np.asarray(xi, float))))
        return (phi(eta, self.a, self.Bi_L) * self.coef) @ dJ

    def dtheta_deta(self, xi, eta):
        """dTheta/deta on the grid (eta, xi), term-by-term derivative."""
        return (dphi_deta(eta, self.a, self.Bi_L) * self.coef) @ self._J0(xi)

    # --- conservation check
    def energy_balance(self, n_quad=4001, xi=None, s=None):
        """Heat leaving through the walls vs heat generated (dimensionless).

        lateral = -int_0^1 dTheta/dxi(1,eta) deta
        caps    = -eps^2 int_0^1 xi [dTheta/deta(xi,1) - dTheta/deta(xi,0)] dxi
        gen     = int_0^1 xi s dxi   (1/2 for s = 1; else pass the grid xi and s)
                  + Pi int_0^1 int_0^1 xi (Theta_H2 - Theta) dxi deta   (inlet term, H3)
        Derivatives are summed term by term and integrated by trapezoid on grids
        clustered at the walls, so the residual measures truncation + quadrature error.
        """
        t = np.linspace(0, 1, n_quad)
        eta = 0.5 * (1 - np.cos(np.pi * t))              # clustered at both caps
        xq = np.sin(0.5 * np.pi * t)                      # clustered at xi = 1
        lateral = -np.trapezoid(self.dtheta_dxi(1.0, eta)[:, 0], eta)
        d = self.dtheta_deta(xq, np.array([0.0, 1.0]))
        caps = -self.eps ** 2 * np.trapezoid(xq * (d[1] - d[0]), xq)
        gen = 0.5 if s is None else float(np.trapezoid(np.asarray(xi) * s, xi))
        gen += self.Pi * 0.5 * (self.theta_H2 - self.theta_volume_mean())
        return dict(lateral=lateral, caps=caps, gen=gen, rel_err=(lateral + caps - gen) / gen)


# ---------------------------------------------------------------- convenience
def model_A(eps, N=100, Pi=0.0, theta_H2=0.0):
    """Imposed wall temperature on all walls, uniform source (optional H3 term)."""
    return Solution(eps, np.inf, np.inf, N, Pi=Pi, theta_H2=theta_H2)


def model_B(eps, Bi_r, Bi_L, N=100, Pi=0.0, theta_H2=0.0):
    """Robin walls, uniform source (optional H3 term)."""
    return Solution(eps, Bi_r, Bi_L, N, Pi=Pi, theta_H2=theta_H2)


def theta_infinite_cylinder(xi, Bi_r=np.inf, Pi=0.0, theta_H2=0.0):
    """1D steady profile, uniform source.

    Pi = 0: (1 - xi^2)/4 + 1/(2 Bi_r).
    Pi > 0 (H3): (S/Pi) [1 - I0(m xi)/(I0(m) + m I1(m)/Bi_r)], m = sqrt(Pi), S = 1 + Pi Theta_H2.
    """
    xi = np.asarray(xi, float)
    if Pi == 0:
        return (1 - xi ** 2) / 4 + (0.0 if np.isinf(Bi_r) else 1 / (2 * Bi_r))
    m = np.sqrt(Pi)
    den = i0(m) + (0.0 if np.isinf(Bi_r) else m * i1(m) / Bi_r)
    return (1 + Pi * theta_H2) / Pi * (1 - i0(m * xi) / den)


def temperature(sol: Solution, r, z, R, L, q_ref, keff, T_ref):
    """Dimensional field T(r,z) = T_ref + q_ref R^2/keff Theta(r/R, z/L)."""
    return T_ref + q_ref * R ** 2 / keff * sol.theta(np.asarray(r) / R, np.asarray(z) / L)
