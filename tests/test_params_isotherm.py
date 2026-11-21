import numpy as np
import pytest
from analytical2d.params import TEST13, R_GAS
from analytical2d import isotherm as iso


def test_derived_numbers():
    p = TEST13
    assert p.keff == pytest.approx(0.430, abs=5e-4)
    assert p.U == pytest.approx(35.8, abs=0.05)
    assert p.Bi_r == pytest.approx(3.90, abs=0.01)
    assert p.Bi_L == pytest.approx(30.0, abs=0.1)
    assert p.LD == pytest.approx(3.85, abs=0.01)
    assert np.pi * p.R**2 * p.L == pytest.approx(p.V, rel=1e-3)


def test_dH_consistent_with_isotherm():
    p = TEST13
    P, T = 9.27e6, 300.0
    na = iso.n_a(P, T)
    # Clausius-Clapeyron: dH = -R d lnP / d(1/T) at constant n_a (solve isotherm for P)
    def P_of(Tv):
        A = R_GAS * Tv / (p.alpha + p.beta * Tv)
        return p.p0 / np.exp(np.log(p.n0 / na) ** (1 / p.b) / A)
    h = 1e-3
    dlnP = (np.log(P_of(T + h)) - np.log(P_of(T - h))) / (1 / (T + h) - 1 / (T - h))
    assert iso.delta_H(na) == pytest.approx(-R_GAS * dlnP, rel=1e-6)


def test_dnadP_finite_difference():
    P, T = 5e6, 295.0
    h = 1.0
    fd = (iso.n_a(P + h, T) - iso.n_a(P - h, T)) / (2 * h)
    assert iso.dna_dP(P, T) == pytest.approx(fd, rel=1e-6)


def test_end_of_charge_values():
    # loading and heat at the end of charge in the expected range (~9 mol/kg, ~4.4 kJ/mol)
    na = iso.n_a(9.27e6, 298.0)
    assert 8.0 < na < 10.0
    assert 4300 < iso.delta_H(na) < 4600
