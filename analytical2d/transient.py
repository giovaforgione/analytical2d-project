"""Transient 2D finite-volume solver (phase 1b task 2: validation of the pseudo-steady H1).

    [rho c]eff dT/dt = keff lap(T) + q_ads(t) + eps_b dP/dt(t) [+ (mdot cpg/V)(T_H2 - T)]

on the cell-centred grid of ``fd.py`` (same operator and wall conditions). Unknown
theta = T - T_ref(t): T_ref = T_inf for Robin walls (model B, constant) or T_ref = T_w(t)
for imposed wall temperature (model A, Bi = inf); then the walls are homogeneous and the
matrix is constant:

    [rho c] dtheta/dt = (keff/R^2) A theta - c_in theta + f(t),
    f = q_ads + q_comp + c_in (T_H2 - T_ref) - [rho c] dT_ref/dt,   c_in = mdot cpg/V (H3 only).

Time integration: theta-method (w = 1/2 Crank-Nicolson, w = 1 backward Euler), constant dt,
sparse LU factorised once; ``n_be`` initial backward-Euler steps damp CN start-up modes.
Energy: generated (q and inlet) = accumulated [rho c] int (T - T0) dV + leaving through the
walls; each term is integrated in time with the scheme's own weights.
"""
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy.sparse import identity
from scipy.sparse.linalg import splu

from . import fd
from .params import TEST13, Test13


@dataclass
class Sources:
    """Uniform volumetric sources and the wall temperature as functions of time."""
    t: np.ndarray
    q_ads: np.ndarray          # W/m3
    q_comp: np.ndarray         # W/m3
    T_wall: np.ndarray         # K, imposed wall temperature for model A

    def q(self, t):
        return np.interp(t, self.t, self.q_ads + self.q_comp)

    def Tw(self, t):
        return np.interp(t, self.t, self.T_wall)

    @classmethod
    def constant(cls, q, T_wall, t_end=1e9):
        return cls(np.array([0.0, t_end]), np.array([q, q]), np.zeros(2),
                   np.array([T_wall, T_wall]))

    @classmethod
    def from_history(cls, h: pd.DataFrame):
        """From ``reference.source_history`` (Julia 1-s dense output)."""
        return cls(h["t"].to_numpy(), h["q_ads"].to_numpy(), h["q_comp"].to_numpy(),
                   h["T_wall"].to_numpy())


@dataclass
class TransientResult:
    t: np.ndarray
    T_axis_mid: np.ndarray       # T(0, L/2), extrapolated to the axis / mid-plane
    T_wall_mid: np.ndarray       # T(R, L/2), wall face
    T_mean: np.ndarray           # volume mean
    T_max: np.ndarray            # max cell temperature
    E_gen: np.ndarray            # J, cumulative heat generated (q + inlet)
    E_acc: np.ndarray            # J, [rho c] int (T - T0) dV
    E_out: np.ndarray            # J, cumulative heat through the walls
    T_field: np.ndarray          # K, final field [Nz, Nr]
    xi: np.ndarray = field(repr=False, default=None)
    eta: np.ndarray = field(repr=False, default=None)

    @property
    def energy_rel_err(self):
        """max_t |E_gen - E_acc - E_out| / E_gen(t_end)."""
        return float(np.max(np.abs(self.E_gen - self.E_acc - self.E_out)) / self.E_gen[-1])

    def at(self, t):
        """Interpolated scalar outputs at time t."""
        return {k: float(np.interp(t, self.t, getattr(self, k)))
                for k in ("T_axis_mid", "T_wall_mid", "T_mean", "T_max")}

    def frame(self):
        return pd.DataFrame(dict(t=self.t, T_axis_mid=self.T_axis_mid,
                                 T_wall_mid=self.T_wall_mid, T_mean=self.T_mean,
                                 T_max=self.T_max, E_gen=self.E_gen, E_acc=self.E_acc,
                                 E_out=self.E_out))


def _axis_mid(theta, Nz):
    """theta(0, 1/2) from the cells next to the axis / mid-plane (even-function fit).

    For an even profile a + b x^2 sampled at h/2 and 3h/2: a = (9 v1 - v2)/8.
    """
    ax = (9 * theta[:, 0] - theta[:, 1]) / 8
    if Nz == 1:
        return ax[0]
    if Nz % 2 == 0:
        k = Nz // 2
        v1 = 0.5 * (ax[k - 1] + ax[k])
        v2 = 0.5 * (ax[k - 2] + ax[k + 1]) if Nz >= 4 else v1
        return (9 * v1 - v2) / 8
    return ax[Nz // 2]


def run(p: Test13, Bi_r, Bi_L, src: Sources, Nr=50, Nz=100, dt=1.0, t_end=None,
        T0=281.0, inlet=False, w=0.5, n_be=2, rhoc=None) -> TransientResult:
    """Integrate the transient problem from a uniform T0 over [0, t_end].

    Bi_r, Bi_L: wall Biot numbers (np.inf on both -> model A, wall at src.T_wall(t);
    finite -> Robin walls to T_inf of ``p``). Mixed inf/finite is not supported.
    """
    t_end = p.t_ch if t_end is None else t_end
    rhoc = p.rhoc_eff if rhoc is None else rhoc
    dirichlet = np.isinf(Bi_r) and np.isinf(Bi_L)
    if (np.isinf(Bi_r) or np.isinf(Bi_L)) and not dirichlet:
        raise ValueError("use Bi_r = Bi_L = inf (model A) or finite Biot numbers (model B)")
    Tref = src.Tw if dirichlet else (lambda t: p.T_inf + 0.0 * np.asarray(t))
    c_in = p.mdot * p.cpg / p.V if inlet else 0.0

    xi, eta = fd.grid(Nr, Nz)
    n = Nr * Nz
    vol = np.tile(xi, Nz) * (2 * np.pi * p.R ** 2 * p.L) / (Nr * Nz)     # cell volumes, m3
    V = vol.sum()
    A = fd.operator(p.eps, Bi_r, Bi_L, Nr, Nz) * (p.keff / p.R ** 2)
    K = A - c_in * identity(n)
    I = identity(n, format="csc")

    def lu(wt):
        return splu((rhoc * I - wt * dt * K).tocsc())
    solvers = {w: lu(w)}
    if n_be > 0 and w != 1.0:
        solvers[1.0] = lu(1.0)

    nsteps = int(round(t_end / dt))
    t = np.arange(nsteps + 1) * dt
    g_r = fd._ghost(Bi_r, 1 / Nr)

    def gen_rate(th, tk):        # W, q + inlet (dimensional, uses T = T_ref + theta)
        T = Tref(tk) + th
        return src.q(tk) * V + c_in * np.sum(vol * (p.T_H2 - T))

    def out_rate(th):            # W through the walls
        return -np.sum(vol * (A @ th))

    th = np.full(n, T0) - Tref(0.0)
    rec = {k: np.empty(nsteps + 1) for k in ("ax", "wall", "mean", "max", "gen", "acc", "out")}

    def record(k, th, tk):
        T2 = (Tref(tk) + th).reshape(Nz, Nr)
        th2 = th.reshape(Nz, Nr)
        rec["ax"][k] = Tref(tk) + _axis_mid(th2, Nz)
        wall = th2[:, -1] * (1 + g_r) / 2
        rec["wall"][k] = Tref(tk) + (0.5 * (wall[Nz // 2 - 1] + wall[Nz // 2]) if Nz % 2 == 0
                                     else wall[Nz // 2])
        rec["mean"][k] = np.sum(vol * T2.ravel()) / V
        rec["max"][k] = T2.max()
        rec["acc"][k] = rhoc * np.sum(vol * (T2.ravel() - T0))

    record(0, th, 0.0)
    rec["gen"][0] = rec["out"][0] = 0.0
    for k in range(nsteps):
        wt = 1.0 if k < n_be else w
        t0, t1 = t[k], t[k + 1]
        f0 = src.q(t0) + c_in * (p.T_H2 - Tref(t0))
        f1 = src.q(t1) + c_in * (p.T_H2 - Tref(t1))
        dTref = Tref(t1) - Tref(t0)
        rhs = rhoc * th + (1 - wt) * dt * (K @ th) + dt * (wt * f1 + (1 - wt) * f0) - rhoc * dTref
        th_new = solvers[wt].solve(rhs)
        rec["gen"][k + 1] = rec["gen"][k] + dt * (wt * gen_rate(th_new, t1)
                                                  + (1 - wt) * gen_rate(th, t0))
        rec["out"][k + 1] = rec["out"][k] + dt * (wt * out_rate(th_new) + (1 - wt) * out_rate(th))
        th = th_new
        record(k + 1, th, t1)

    return TransientResult(t, rec["ax"], rec["wall"], rec["mean"], rec["max"], rec["gen"],
                           rec["acc"], rec["out"], (Tref(t[-1]) + th).reshape(Nz, Nr), xi, eta)
