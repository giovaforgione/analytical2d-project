"""Model A (imposed wall temperature on all walls, uniform source)."""
import numpy as np
import pytest
from analytical2d import series, fd
from analytical2d.params import eps_from_LD

INF = np.inf


@pytest.mark.parametrize("xi,expected", [(0.0, 0.25), (0.5, 0.1875), (0.9, 0.0475)])
def test_long_cylinder_limit(xi, expected):
    sol = series.model_A(1e-4, N=400)
    assert sol.theta(xi, 0.5) == pytest.approx(expected, abs=1e-6)


def test_LD1_centre_value():
    # 0.200662 is the value at the first FD cell centre (xi = 0.0025); the converged
    # series on the axis is 0.2006636 (the double series 0.2006596 is truncated)
    sol = series.model_A(eps_from_LD(1.0), N=1000)
    assert sol.theta(0.0025, 0.5) == pytest.approx(0.200662, abs=1e-6)
    assert sol.theta(0.0, 0.5) == pytest.approx(0.2006636, abs=1e-7)


def test_boundary_values_zero():
    sol = series.model_A(eps_from_LD(1.0), N=200)
    assert abs(sol.theta(1.0, 0.3)) < 1e-12
    np.testing.assert_allclose(sol.theta(np.linspace(0, 0.99, 5), [0.0, 1.0]), 0, atol=1e-12)


@pytest.fixture(scope="module", params=[1.0, 3.85])
def fd_pair(request):
    eps = eps_from_LD(request.param)
    return series.model_A(eps, N=300), fd.solve(eps, INF, INF, 200, 400)


def test_vs_fd_points(fd_pair):
    sol, f = fd_pair
    jm = f.eta.size // 2
    for i, j in [(0, jm), (f.xi.size // 2, jm), (f.xi.size - 3, jm), (0, f.eta.size // 8)]:
        s_val = sol.theta(f.xi[i], f.eta[j])
        # 0.032 % at xi = 0.9875 (L/D = 1), where Theta is small; <= 0.002 % elsewhere
        assert abs(s_val - f.theta[j, i]) / f.theta[j, i] <= 3.5e-4


def test_vs_fd_whole_field(fd_pair):
    sol, f = fd_pair
    err = np.max(np.abs(sol.theta(f.xi, f.eta) - f.theta)) / f.theta.max()
    assert err < 3e-4


@pytest.mark.parametrize("LD", [1.0, 3.85])
def test_energy_balance_series(LD):
    eb = series.model_A(eps_from_LD(LD), N=400).energy_balance()
    assert abs(eb["rel_err"]) < 0.01


def test_energy_balance_fd(fd_pair):
    _, f = fd_pair
    assert abs(f.energy_balance()["rel_err"]) < 1e-8


@pytest.mark.parametrize("LD,ratio,mean", [(0.25, 0.124, 0.118), (0.5, 0.406, 0.322),
                                           (1, 0.803, 0.601), (2, 0.982, 0.798),
                                           (3, 0.998, 0.865), (3.85, 1.000, 0.895),
                                           (5, 1.000, 0.919), (10, 1.000, 0.960)])
def test_LD_sensitivity(LD, ratio, mean):
    sol = series.model_A(eps_from_LD(LD), N=200)
    assert sol.theta_max() / 0.25 == pytest.approx(ratio, abs=6e-4)
    assert sol.theta_volume_mean() / 0.125 == pytest.approx(mean, abs=6e-4)
