"""
dnadt.py - Analytical adsorption rate dn_a/dt for H2 charging of an
activated-carbon tank (0-D lumped model of Xiao et al. + Dubinin-Astakhov).

Derived in the IPre 2025 of M. I. Perez (supervisor F. Huerta, PUC Chile).
Clean English version prepared for G. Forgione (IIQ3843 2026 project P24).

Units: SI throughout (K, Pa, kg, mol, s, J).
"""
import numpy as np
from dataclasses import dataclass, replace


@dataclass
class Params:
    # Activated carbon
    c_s: float = 825.0        # J/(kg K)
    m_s: float = 0.671        # kg of adsorbent
    # Hydrogen
    c_v: float = 10134.0      # J/(kg K)
    M: float = 2.0159e-3      # kg/mol
    # Tank
    c_w: float = 468.0        # J/(kg K) steel wall
    m_w: float = 3.714        # kg wall
    V: float = 2.4946e-3      # m3 tank volume
    A_e: float = 0.1277       # m2 external area
    eps_b: float = 0.49       # bed porosity (gas volume = eps_b * V)
    Z: float = 1.0            # compressibility factor
    # Dubinin-Astakhov isotherm
    alpha: float = 3080.0     # J/mol (enthalpic factor)
    beta: float = 18.9        # J/(mol K) (entropic factor)
    b: float = 2.0
    p0: float = 1470e6        # Pa
    n0: float = 71.6          # mol/kg
    # Operation (Xiao et al. test used in the IPre)
    h_f: float = 72.0         # W/(m2 K)   (36 is the other value used)
    T_f: float = 282.5        # K ambient
    T_hi: float = 297.6       # K inlet gas
    m_in: float = 2.023e-5    # kg/s charging flow
    T_i: float = 281.0        # K initial
    p_i: float = 0.033e6      # Pa initial
    t_end: float = 1042.0     # s charging time


R = 8.314  # J/(mol K)


def n_DA(T, p, P):
    """Dubinin-Astakhov adsorbed amount, mol/kg."""
    return P.n0 * np.exp(-(R * T / (P.alpha + P.beta * T)) ** P.b
                         * np.log(P.p0 / p) ** P.b)


def dH_DA(n_a, P):
    """Isosteric heat of adsorption from D-A, J/mol (positive)."""
    return P.alpha * np.log(P.n0 / n_a) ** (1.0 / P.b)


def initial_state(P):
    n_a0 = n_DA(P.T_i, P.p_i, P)
    m_g0 = P.p_i * P.M * P.V * P.eps_b / (P.Z * R * P.T_i)
    m_0 = m_g0 + n_a0 * P.m_s * P.M
    return dict(n_a0=n_a0, m_g0=m_g0, m_0=m_0, dH=dH_DA(n_a0, P))


def coefficients(t, T, p, n_a, P, dH=None):
    """Coefficients of the three linear relations
         dT/dt   = B1 * dna/dt + B2            (energy balance)
         dp/dt   = B3 * dna/dt + B4            (gas state, mass balance)
         dna/dt  = n_a*(B6*dT/dt + B7*dp/dt)   (time derivative of D-A)
    """
    ic = initial_state(P)
    dH = ic["dH"] if dH is None else dH
    m_t = ic["m_0"] + P.m_in * t
    m_g = m_t - P.M * P.m_s * n_a
    Cth = P.m_s * P.c_s + P.m_w * P.c_w + P.c_v * m_t
    B1 = P.m_s * dH / Cth
    B2 = (P.m_in * (R * T / P.M + P.c_v * (P.T_hi - P.T_i))
          - P.h_f * P.A_e * (T - P.T_f)
          - P.c_v * P.m_in * (T - P.T_i)) / Cth
    G = P.Z * R / (P.M * P.V * P.eps_b)
    B3 = G * (m_g * B1 - P.M * P.m_s * T)
    B4 = G * (P.m_in * T + m_g * B2)
    L = np.log(P.p0 / p)
    x = R * T / (P.alpha + P.beta * T)
    B6 = -P.b * P.alpha * R ** P.b * T ** (P.b - 1) / (P.alpha + P.beta * T) ** (P.b + 1) * L ** P.b
    B7 = P.b * x ** P.b * L ** (P.b - 1) / p
    return B1, B2, B3, B4, B6, B7


def dnadt_exact(t, T, p, n_a, P, dH=None):
    """Closed-form dn_a/dt (mol/kg/s) at any state (t, T, p, n_a)."""
    B1, B2, B3, B4, B6, B7 = coefficients(t, T, p, n_a, P, dH)
    return n_a * (B6 * B2 + B7 * B4) / (1.0 - n_a * B6 * B1 - n_a * B7 * B3)


def dnadt_initial(P):
    """dn_a/dt at t = 0 (closed form, only inputs = parameters)."""
    ic = initial_state(P)
    return dnadt_exact(0.0, P.T_i, P.p_i, ic["n_a0"], P)


def dnadt_pressure_only(P):
    """Simplest estimate: neglect dT/dt and the adsorption sink in dp/dt,
    i.e. dna/dt ~ n_a0 * B7 * (Z R T_i m_in / (M V eps_b))."""
    ic = initial_state(P)
    _, _, _, _, _, B7 = coefficients(0.0, P.T_i, P.p_i, ic["n_a0"], P)
    return ic["n_a0"] * B7 * P.Z * R * P.T_i * P.m_in / (P.M * P.V * P.eps_b)


def T_analytical(t, dnadt, P):
    """T(t) for constant dn_a/dt (closed form of the energy balance).
       C(t) dT/dt = A2 + A3 T,  C(t) = A1 + m_in c_v t."""
    ic = initial_state(P)
    A1 = P.m_s * P.c_s + P.m_w * P.c_w + ic["m_0"] * P.c_v
    A2 = P.m_in * P.c_v * P.T_hi + P.m_s * ic["dH"] * dnadt + P.h_f * P.A_e * P.T_f
    A3 = P.m_in * R / P.M - P.h_f * P.A_e - P.c_v * P.m_in
    s = (1.0 + P.m_in * P.c_v * np.asarray(t) / A1) ** (A3 / (P.m_in * P.c_v))
    return ((A2 + A3 * P.T_i) * s - A2) / A3


def p_analytical(t, dnadt, P):
    """p(t) from the gas law with constant dn_a/dt and T_analytical."""
    ic = initial_state(P)
    t = np.asarray(t)
    m_g = ic["m_g0"] + P.m_in * t - P.M * P.m_s * dnadt * t
    return m_g * P.Z * R * T_analytical(t, dnadt, P) / (P.M * P.V * P.eps_b)


def solve_ode(P, t_eval=None):
    """Reference solution. Because dn_a/dt has a closed form, the DAE of the
    IPre reduces to an explicit ODE in (T, p, n_a); integrate with solve_ivp."""
    from scipy.integrate import solve_ivp
    ic = initial_state(P)

    def rhs(t, y):
        T, p, n_a = y
        B1, B2, B3, B4, _, _ = coefficients(t, T, p, n_a, P)
        r = dnadt_exact(t, T, p, n_a, P)
        return [B1 * r + B2, B3 * r + B4, r]

    if t_eval is None:
        t_eval = np.linspace(0.0, P.t_end, 1001)
    s = solve_ivp(rhs, (0.0, P.t_end), [P.T_i, P.p_i, ic["n_a0"]],
                  method="LSODA", t_eval=t_eval, rtol=1e-9, atol=1e-12)
    T, p, n_a = s.y
    r = dnadt_exact(s.t, T, p, n_a, P)
    return dict(t=s.t, T=T, p=p, n_a=n_a, dnadt=r)


def q_source(dnadt, n_a, P, use_local_dH=False):
    """Volumetric heat source of adsorption, W/m3 (per unit bed volume):
       q = (m_s/V) * dH * dn_a/dt   ( = (1-eps) rho_s dH dn_a/dt )."""
    dH = dH_DA(n_a, P) if use_local_dH else initial_state(P)["dH"]
    return P.m_s / P.V * dH * dnadt
