"""Phase 2: loading-dependent heat of adsorption (ndot.py, source.py)."""
import numpy as np
import pytest

from analytical2d import fd, ndot, series, source
from analytical2d import reference as ref
from analytical2d.params import TEST13

# fixed inputs (Test 13 values at t*), so most tests do not need the Julia files
ND, PS, PD, NA = 7.8226e-3, 9.2686e6, 9938.0, 8.9748


@pytest.fixture(scope="module")
def res():
    return source.solve_variable_dH(ND, PS, PD, NA)


def test_prof_provider_available():
    """The professor's provider is implemented and is the default (tests in test_ndot_prof.py)."""
    r = ndot.ndot_bar(source="prof")
    assert np.isfinite(r) and r > 0
    assert ndot.ndot_bar() == r


def test_constant_dH_reproduces_phase1_model_B():
    dH0 = float(source.delta_H(NA))
    r = source.solve_variable_dH(ND, PS, PD, NA, dH_func=lambda n: dH0 + 0.0 * n)
    B = series.model_B(TEST13.eps, TEST13.Bi_r, TEST13.Bi_L, 150)
    xi, eta = np.linspace(0, 1, 11), np.linspace(0, 1, 7)
    assert np.allclose(r.sol.theta(xi, eta), B.theta(xi, eta), rtol=0, atol=1e-10)
    assert np.allclose(r.s, 1.0, atol=1e-14)


def test_convergence_fast_and_monotone(res):
    assert res.iterations <= 5
    assert res.updates[-1] < 1e-2
    assert all(b < a for a, b in zip(res.updates, res.updates[1:]))


def test_source_consistent_with_converged_field(res):
    q, na, dH = source.q_of_xi(res.xi, res.Tbar, PS, PD, ND)
    assert np.allclose(q, res.q) and np.allclose(dH, res.dH)
    # hotter axis -> lower loading -> higher heat of adsorption
    assert res.n_a[0] < res.n_a[-1] and res.dH[0] > res.dH[-1]


def test_series_vs_fd_with_converged_source(res):
    f = fd.solve(TEST13.eps, TEST13.Bi_r, TEST13.Bi_L, 200, 400, s=np.interp(
        (np.arange(200) + 0.5) / 200, res.xi, res.s))
    jm = f.eta.size // 2
    for i in (0, 100, 180):                           # axis, mid-radius, near the wall
        th = res.sol.theta(f.xi[i], f.eta[jm])
        assert abs(th / f.theta[jm, i] - 1) < 1e-3
    assert abs(res.sol.theta(f.xi[0], f.eta[jm]) / f.theta[jm, 0] - 1) < 1e-4


julia = pytest.mark.skipif(not (ref.outputs_dir() / "charge_mass_profiles.csv").exists(),
                           reason="Julia outputs not found")


@julia
def test_julia_provider_sanity():
    d = ndot.ndot_bar("julia", details=True)
    assert d["t_star"] == pytest.approx(TEST13.t_ch)
    assert 8.0 < d["na_bar"] < 9.0
    assert d["ndot"] == pytest.approx(ndot.ndot_bar("julia")) and d["ndot_spread_pct"] < 3.0
    q = TEST13.rho_s * (1 - TEST13.eps_b) * source.delta_H(d["na_bar"]) * d["ndot"] \
        + TEST13.eps_b * d["Pdot"]
    assert 13e3 < q < 15e3
    # agrees with the 1-s dense output used in Phase 1
    assert d["ndot"] == pytest.approx(ref.reference_state().dna_dt, rel=1e-3)
