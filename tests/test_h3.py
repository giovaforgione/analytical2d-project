"""Phase 1b task 1: optional inlet-enthalpy term (H3) and accumulation correction."""
import numpy as np
import pytest

from analytical2d import fd, series, study
from analytical2d import reference as ref
from analytical2d.params import TEST13, eps_from_LD

PI, TH = TEST13.Pi, 0.2      # Test 13 Pi and a representative Theta_H2


def test_Pi_test13():
    assert TEST13.Pi == pytest.approx(0.61, abs=0.005)


def test_Pi_zero_is_original_problem():
    a = series.Solution(0.3, 3.9, 2.0, 80)
    b = series.Solution(0.3, 3.9, 2.0, 80, Pi=0.0, theta_H2=5.0)
    xi, eta = np.linspace(0, 1, 7), np.linspace(0, 1, 5)
    assert np.allclose(a.theta(xi, eta), b.theta(xi, eta), rtol=0, atol=1e-14)


@pytest.mark.parametrize("Bi_r", [np.inf, 3.9])
def test_infinite_cylinder_limit(Bi_r):
    # long cylinder (A) or adiabatic caps (B, Bi_L = 0): mid-plane = 1D Bessel-I closed form
    xi = np.array([0.0, 0.5, 0.9, 1.0])
    BiL, eps = (np.inf, 1e-3) if np.isinf(Bi_r) else (0.0, 0.5)
    sol = series.Solution(eps, Bi_r, BiL, 400, Pi=PI, theta_H2=TH)
    exact = series.theta_infinite_cylinder(xi, Bi_r, PI, TH)
    assert np.allclose(sol.theta(xi, 0.5), exact, atol=2e-5)


def test_closed_form_reduces_to_parabola():
    xi = np.linspace(0, 1, 5)
    assert np.allclose(series.theta_infinite_cylinder(xi, 3.9, 1e-8, 0.0),
                       series.theta_infinite_cylinder(xi, 3.9), atol=1e-7)


@pytest.mark.parametrize("model,LD,Bi_r,Bi_L", [("A", 1.0, np.inf, np.inf),
                                                ("A", 3.85, np.inf, np.inf),
                                                ("B", 0.5, 3.9, 8.0),
                                                ("B", 3.85, 3.9, 30.0)])
def test_series_vs_fd_with_inlet_term(model, LD, Bi_r, Bi_L):
    eps = eps_from_LD(LD)
    sol = series.Solution(eps, Bi_r, Bi_L, 400, Pi=PI, theta_H2=TH)
    f = fd.solve(eps, Bi_r, Bi_L, 200, 400, Pi=PI, theta_H2=TH)
    th = sol.theta(f.xi, f.eta)
    jm = f.eta.size // 2
    assert abs(th[jm, 0] / f.theta[jm, 0] - 1) < 2e-5
    assert np.max(np.abs(th - f.theta)) / f.theta.max() < 3.5e-4
    assert abs(f.energy_balance()["rel_err"]) < 1e-10
    tol = 2e-3 if model == "A" else 1e-6      # model A: series truncation, as without H3
    assert abs(sol.energy_balance()["rel_err"]) < tol


def test_inlet_term_lowers_peak_when_gas_cooler_than_bed():
    base = series.model_B(0.3, 3.9, 2.0, 100)
    cold = series.model_B(0.3, 3.9, 2.0, 100, Pi=PI, theta_H2=0.0)
    assert cold.theta_max() < base.theta_max()


julia = pytest.mark.skipif(not (ref.outputs_dir() / "charge_temperature_profiles.csv").exists(),
                           reason="Julia outputs not found")


@julia
def test_closed_form_values_test13():
    # CLAUDE.md: 17.15 K (q, H3) and 16.65 K (q - accumulation, H3) vs 16.60 K Julia;
    # 17.14 / 16.64 K with T_w = T(R, t*) (bed side), 17.15 / 16.65 K with the steel T.
    assert study.h3_closed_form() == pytest.approx(17.15, abs=0.015)
    assert study.h3_closed_form(accumulation=True) == pytest.approx(16.65, abs=0.015)


@julia
def test_h3_table_model_A_matches_closed_form():
    df = study.h3_accumulation_table(N=200)
    a = df[(df.model == "A") & df.H3]
    for acc, dT in zip(a.accumulation, a.dT_axis_wall):
        assert dT == pytest.approx(study.h3_closed_form(accumulation=acc), abs=0.01)
