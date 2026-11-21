import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import j0, j1, jn_zeros
from analytical2d import eigen


def test_dirichlet_first_zero():
    assert eigen.dirichlet_eigenvalues(3)[0] == pytest.approx(2.404825557695773, abs=1e-12)


@pytest.mark.parametrize("Bi", [0.1, 1.0, 3.9, 30.0, 1e4])
def test_robin_roots(Bi):
    mu = eigen.robin_eigenvalues(Bi, 100)
    assert np.all(np.diff(mu) > 0)
    np.testing.assert_allclose(mu * j1(mu) - Bi * j0(mu), 0, atol=1e-10)
    # interlacing: j_{1,n-1} < mu_n < j_{0,n}
    jz0 = eigen.dirichlet_eigenvalues(100)
    jz1 = np.concatenate([[0.0], jn_zeros(1, 99)])
    assert np.all(mu < jz0) and np.all(mu > jz1)


def test_robin_tends_to_dirichlet():
    mu = eigen.robin_eigenvalues(1e8, 20)
    np.testing.assert_allclose(mu, eigen.dirichlet_eigenvalues(20), rtol=1e-7)


def test_known_value_Bi1():
    # Carslaw & Jaeger / Ozisik table: Bi = 1 -> mu_1 = 1.2558
    assert eigen.robin_eigenvalues(1.0, 1)[0] == pytest.approx(1.25578, abs=1e-5)


def test_norms_and_orthogonality():
    mu = eigen.robin_eigenvalues(3.9, 5)
    Nn = eigen.norms(mu)
    for i in range(3):
        for k in range(3):
            val = quad(lambda x: x * j0(mu[i] * x) * j0(mu[k] * x), 0, 1, epsabs=1e-13)[0]
            assert val == pytest.approx(Nn[i] if i == k else 0.0, abs=1e-10)
