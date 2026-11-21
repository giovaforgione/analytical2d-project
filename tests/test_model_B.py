"""Model B (Robin walls, uniform source s = 1) and energy balance."""
import numpy as np
import pytest
from analytical2d import series, fd
from analytical2d.params import eps_from_LD, TEST13

CASES = [  # L/D, Bi_r, Bi_L, reference Theta at (xi = 0.0025, eta = 0.50125)
    (0.5, 3.9, 8.0, 0.149393),
    (1.0, 3.9, 2.0, 0.335969),
    (3.85, 3.9, 1.0, 0.378169),
]


@pytest.fixture(scope="module", params=CASES, ids=lambda c: f"LD{c[0]}-BiL{c[2]}")
def case(request):
    LD, Bir, BiL, ref = request.param
    eps = eps_from_LD(LD)
    return series.model_B(eps, Bir, BiL, N=150), fd.solve(eps, Bir, BiL, 200, 400), ref


def test_reference_value(case):
    sol, f, ref = case
    jm = f.eta.size // 2
    assert sol.theta(f.xi[0], f.eta[jm]) == pytest.approx(ref, abs=1e-6)


def test_vs_fd(case):
    sol, f, _ = case
    jm = f.eta.size // 2
    pts = [(0, jm), (f.xi.size // 2, jm), (f.xi.size - 1, jm), (0, 0), (0, f.eta.size // 8)]
    for i, j in pts:
        rel = abs(sol.theta(f.xi[i], f.eta[j]) - f.theta[j, i]) / f.theta[j, i]
        assert rel <= 2e-5


def test_vs_fd_whole_field(case):
    sol, f, _ = case
    err = np.max(np.abs(sol.theta(f.xi, f.eta) - f.theta)) / f.theta.max()
    assert err < 2e-5


def test_energy_balance(case):
    sol, f, _ = case
    assert abs(sol.energy_balance()["rel_err"]) < 0.01
    assert abs(f.energy_balance()["rel_err"]) < 1e-8


@pytest.mark.parametrize("eta", [0.0, 0.3, 0.5])
def test_adiabatic_caps_gives_1D(eta):
    Bir = 3.9
    sol = series.model_B(0.5, Bir, 0.0, N=200)
    xi = np.array([0.0, 0.5, 1.0])
    np.testing.assert_allclose(sol.theta(xi, eta), series.theta_infinite_cylinder(xi, Bir), atol=1e-6)


def test_large_Bi_tends_to_model_A():
    eps = eps_from_LD(1.0)
    a = series.model_A(eps, N=200).theta(0.0, 0.5)
    b = series.model_B(eps, 1e8, 1e8, N=200).theta(0.0, 0.5)
    assert b == pytest.approx(a, rel=1e-6)


def test_projection_of_uniform_source():
    mu = series.eigen.robin_eigenvalues(3.9, 50)
    xi = np.linspace(0, 1, 20001)
    np.testing.assert_allclose(series.shat_projection(mu, xi, np.ones_like(xi)),
                               series.shat_uniform(mu), atol=1e-6)


def test_general_source_vs_fd():
    """Phase-2 readiness: arbitrary s(xi) through the projection, checked against FD."""
    eps, Bir, BiL = eps_from_LD(1.0), 3.9, 2.0
    s_fun = lambda x: 1.2 - 0.4 * x ** 2
    xi = np.linspace(0, 1, 4001)
    sol = series.Solution.from_source(eps, Bir, BiL, xi, s_fun(xi), N=150)
    f = fd.solve(eps, Bir, BiL, 200, 400, s=s_fun)
    err = np.max(np.abs(sol.theta(f.xi, f.eta) - f.theta)) / f.theta.max()
    assert err < 2e-5
    assert abs(sol.energy_balance(xi=xi, s=s_fun(xi))["rel_err"]) < 0.01


def test_series_convergence_at_wall():
    p = TEST13
    vals = [series.model_B(p.eps, p.Bi_r, p.Bi_L, N).theta(1.0, 0.5) for N in (50, 100, 200)]
    assert abs(vals[1] - vals[2]) < 1e-6 * vals[2] + 1e-9


def test_volume_mean_matches_quadrature():
    sol = series.model_B(eps_from_LD(1.0), 3.9, 2.0, N=150)
    xi = np.linspace(0, 1, 801)
    eta = np.linspace(0, 1, 801)
    th = sol.theta(xi, eta)
    num = np.trapezoid(np.trapezoid(2 * xi * th, xi, axis=1), eta)
    assert sol.theta_volume_mean() == pytest.approx(num, rel=1e-5)
    np.testing.assert_allclose(sol.theta_axial_mean(xi), np.trapezoid(th, eta, axis=0), rtol=1e-5)
