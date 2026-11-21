"""Modified Dubinin-Astakhov isotherm, isosteric heat and pressure sensitivity."""
import numpy as np
from .params import R_GAS, TEST13


def _A(T, p):
    return R_GAS * np.asarray(T, float) / (p.alpha + p.beta * np.asarray(T, float))


def n_a(P, T, p=TEST13):
    """Equilibrium loading n_a(P,T), mol/kg."""
    return p.n0 * np.exp(-(_A(T, p) * np.log(p.p0 / np.asarray(P, float))) ** p.b)


def delta_H(na, p=TEST13):
    """Isosteric heat Delta H(n_a) = alpha [ln(n0/n_a)]^(1/b), J/mol."""
    return p.alpha * np.log(p.n0 / np.asarray(na, float)) ** (1.0 / p.b)


def dna_dP(P, T, p=TEST13):
    """(dn_a/dP)_T = (b n_a/P) A^b ln^(b-1)(p0/P), mol/(kg Pa)."""
    P = np.asarray(P, float)
    lnr = np.log(p.p0 / P)
    return p.b * n_a(P, T, p) / P * _A(T, p) ** p.b * lnr ** (p.b - 1)
