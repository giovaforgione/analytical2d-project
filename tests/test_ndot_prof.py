"""Rate provider "prof": thin wrapper around the unmodified third_party/dnadt/dnadt.py.

No test assumes agreement with the Julia run.
"""
import hashlib

import numpy as np
import pytest

from analytical2d import ndot, source
from analytical2d.params import TEST13

DNADT_SHA256 = "e23317e33525eaa5d6c714f3906231b2863d48e8a6f4c82798e92e135a5d47f2"


def test_third_party_file_unmodified():
    assert hashlib.sha256(ndot.DNADT_FILE.read_bytes()).hexdigest() == DNADT_SHA256


@pytest.mark.parametrize("opts", [{}, dict(T="harmonic"), dict(dH="frozen"), dict(matched=False)])
def test_wrapper_finite_positive(opts):
    r = ndot.ndot_bar("prof", **opts)
    assert np.isfinite(r) and r > 0


def test_wrapper_equals_direct_call():
    D = ndot.load_dnadt()
    st = ndot.reference_state_prof()
    P = ndot.prof_params(TEST13)
    direct = D.dnadt_exact(st["t"], st["T_mean"], st["P"], st["na"], P, D.dH_DA(st["na"], P))
    assert ndot.ndot_bar("prof") == pytest.approx(float(direct), rel=1e-14)
    frozen = D.dnadt_exact(st["t"], st["T_mean"], st["P"], st["na"], P)
    assert ndot.ndot_bar("prof", dH="frozen") == pytest.approx(float(frozen), rel=1e-14)


def test_package_defaults_reproduce_its_readme():
    """dn_a/dt at t = 0 = 5.84e-3 mol/(kg s) with the package defaults (its README)."""
    D = ndot.load_dnadt()
    assert D.dnadt_initial(ndot.prof_params(matched=False)) == pytest.approx(5.84e-3, rel=1e-3)


def test_matched_params_use_test13_values():
    P = ndot.prof_params(TEST13)
    assert P.m_s / P.V == pytest.approx(TEST13.rho_s * (1 - TEST13.eps_b), rel=1e-12)
    assert P.h_f == TEST13.h and P.T_f == TEST13.T_inf and P.m_in == TEST13.mdot


def test_swapping_provider_changes_only_the_rate():
    dj = ndot.ndot_bar("julia", details=True)
    dp = ndot.ndot_bar("prof", details=True)
    for k in ("t_star", "na_bar", "P_star", "Pdot"):
        assert dp[k] == dj[k]
    rj = source.solve_variable_dH(dj["ndot"], dj["P_star"], dj["Pdot"], dj["na_bar"], TEST13)
    rp = source.solve_variable_dH(dp["ndot"], dj["P_star"], dj["Pdot"], dj["na_bar"], TEST13)
    # the adsorption part of the source scales with the rate, the compression part does not
    q_comp = TEST13.eps_b * dj["Pdot"]
    ratio = (rp.q[-1] - q_comp) / (rj.q[-1] - q_comp)
    assert ratio == pytest.approx(dp["ndot"] / dj["ndot"], rel=2e-3)


def test_trajectory_sources_positive_and_consistent():
    tr = ndot.prof_trajectory(TEST13, t_eval=np.arange(0.0, 1043.0, 10.0))
    assert np.all(tr.q_ads > 0) and np.all(tr.q_comp > 0)
    P = ndot.prof_params(TEST13)
    D = ndot.load_dnadt()
    q = TEST13.rho_s * (1 - TEST13.eps_b) * D.dH_DA(tr.na, P) * tr.ndot
    assert np.allclose(tr.q_ads, q, rtol=1e-12)
