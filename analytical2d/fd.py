"""Finite-volume solver of the same steady problem (verification of the series).

Cell-centred grid with Nr x Nz cells on [0,1] x [0,1] and second-order central fluxes.
Wall conditions use ghost cells: the Robin condition dTheta/dn = -Bi Theta on a face
gives ghost = g * Theta_P with g = (1 - Bi h/2)/(1 + Bi h/2)
(g = -1 for Bi = inf, i.e. Theta = 0 on the face; g = 1 for Bi = 0, adiabatic).
Optional inlet-enthalpy term (H3): -Pi Theta on the left, -Pi Theta_H2 on the right.
"""
from dataclasses import dataclass

import numpy as np
from scipy.sparse import csr_matrix, diags, identity, kron
from scipy.sparse.linalg import spsolve


def _ghost(Bi, h):
    if np.isinf(Bi):
        return -1.0
    return (1 - Bi * h / 2) / (1 + Bi * h / 2)


@dataclass
class FDSolution:
    xi: np.ndarray
    eta: np.ndarray
    theta: np.ndarray        # shape (Nz, Nr)
    eps: float
    Bi_r: float
    Bi_L: float
    s: np.ndarray            # source on the xi cell centres
    Pi: float = 0.0
    theta_H2: float = 0.0

    def energy_balance(self):
        """Discrete lateral + end-cap outflow vs generation (same definitions as series)."""
        dr, dz = 1 / self.xi.size, 1 / self.eta.size
        gr, gz = _ghost(self.Bi_r, dr), _ghost(self.Bi_L, dz)
        grad_wall = (gr - 1) * self.theta[:, -1] / dr        # dTheta/dxi at xi = 1
        grad_top = (gz - 1) * self.theta[-1, :] / dz         # dTheta/deta at eta = 1
        grad_bot = -(gz - 1) * self.theta[0, :] / dz         # dTheta/deta at eta = 0
        lateral = -np.sum(grad_wall) * dz
        caps = -self.eps ** 2 * np.sum(self.xi * (grad_top - grad_bot)) * dr
        gen = np.sum(self.xi * self.s) * dr
        gen += self.Pi * np.sum(self.xi * (self.theta_H2 - self.theta)) * dr * dz
        return dict(lateral=lateral, caps=caps, gen=gen, rel_err=(lateral + caps - gen) / gen)

    def at(self, xi, eta):
        """Value in the cell nearest to (xi, eta)."""
        return self.theta[np.abs(self.eta - eta).argmin(), np.abs(self.xi - xi).argmin()]


def grid(Nr, Nz):
    """Cell centres (xi, eta) of the uniform Nr x Nz grid on [0,1] x [0,1]."""
    return (np.arange(Nr) + 0.5) / Nr, (np.arange(Nz) + 0.5) / Nz


def operator(eps, Bi_r, Bi_L, Nr, Nz):
    """Sparse matrix of (1/xi) d(xi d/dxi)/dxi + eps^2 d2/deta2 with the wall conditions.

    Unknowns ordered eta-major (index j*Nr + i). Homogeneous Robin/Dirichlet/Neumann walls.
    Summed with weights xi dxi deta, A theta = -(heat leaving through the walls).
    """
    dr, dz = 1 / Nr, 1 / Nz
    xi, _ = grid(Nr, Nz)
    rp, rm = xi + dr / 2, xi - dr / 2
    main = -(rp + rm) / (xi * dr ** 2)
    up = (rp / (xi * dr ** 2))[:-1]
    lo = (rm / (xi * dr ** 2))[1:]                 # rm = 0 at the axis: symmetry
    main[-1] += _ghost(Bi_r, dr) * rp[-1] / (xi[-1] * dr ** 2)
    Ar = diags([lo, main, up], [-1, 0, 1])

    gz = _ghost(Bi_L, dz)
    mz = -2 * np.ones(Nz)
    mz[0] += gz
    mz[-1] += gz
    Az = diags([np.ones(Nz - 1), mz, np.ones(Nz - 1)], [-1, 0, 1]) * (eps ** 2 / dz ** 2)
    return csr_matrix(kron(identity(Nz), Ar) + kron(Az, identity(Nr)))


def solve(eps, Bi_r, Bi_L, Nr=200, Nz=400, s=None, Pi=0.0, theta_H2=0.0) -> FDSolution:
    """Solve (1/xi) d(xi dTheta/dxi)/dxi + eps^2 d2Theta/deta2 - Pi Theta = -s - Pi Theta_H2.

    ``s``: None (uniform), a callable s(xi), or an array of length Nr on the cell centres.
    """
    xi, eta = grid(Nr, Nz)
    if s is None:
        s_arr = np.ones(Nr)
    elif callable(s):
        s_arr = np.asarray(s(xi), float)
    else:
        s_arr = np.asarray(s, float)
    A = operator(eps, Bi_r, Bi_L, Nr, Nz) - Pi * identity(Nr * Nz)
    rhs = -np.tile(s_arr + Pi * theta_H2, Nz)
    th = spsolve(csr_matrix(A), rhs).reshape(Nz, Nr)
    return FDSolution(xi, eta, th, eps, Bi_r, Bi_L, s_arr, Pi, theta_H2)
