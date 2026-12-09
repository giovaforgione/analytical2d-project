"""Performance metric (stored hydrogen) and the delivery checks: grid order, source time
scale, single-tube transient."""
import numpy as np
import pytest

from analytical2d import isotherm, performance, series, study
from analytical2d import reference as ref
from analytical2d.params import TEST13

P = 9.2686e6          # P* of Test 13 (Pa)
Q = 14034.0           # q at t* (W/m3)


def test_isothermal_field_gives_isothermal_capacity():
    na = performance.volume_mean_loading(lambda xi, eta: np.full((eta.size, xi.size), TEST13.T_inf), P)
    assert na == pytest.approx(float(isotherm.n_a(P, TEST13.T_inf)), rel=1e-12)


def test_1D_limit_matches_closed_form_profile():
    """Bi_L = 0: Theta = (1 - xi^2)/4 + 1/(2 Bi_r) for all eta; integrate it independently."""
    p = TEST13
    sol = series.model_B(p.eps, p.Bi_r, 0.0, 150)
    na_series = performance.volume_mean_loading(performance.series_field(sol, p, Q, p.T_inf), P)
    xi = np.linspace(0.0, 1.0, 4001)
    T = p.T_inf + Q * p.R ** 2 / p.keff * ((1 - xi ** 2) / 4 + 1 / (2 * p.Bi_r))
    na_exact = np.trapezoid(2 * xi * isotherm.n_a(P, T), xi)
    assert na_series == pytest.approx(na_exact, rel=1e-5)


def test_stored_hydrogen_units():
    p = TEST13
    assert performance.stored_hydrogen(1.0) == pytest.approx(p.rho_s * (1 - p.eps_b) * p.M_H2)


@pytest.fixture(scope="module")
def t13():
    return performance.test13_metric().set_index("case")


def test_metric_reproduces_julia_loading(t13):
    """Julia T(r, t*) through the isotherm gives the Julia mass-based loading (within 0.05 %)."""
    row = t13.loc["Julia T(r, t*) through the isotherm (check)"]
    assert abs(row.rel_diff_vs_ref_pct) < 0.05


def test_model_B_close_to_julia_and_above_1D(t13):
    b = t13.loc["Model B, q"]
    b1 = t13.loc["Model B, q, adiabatic caps (1D limit)"]
    assert abs(b.rel_diff_vs_ref_pct) < 1.0
    assert b.na_bar_mol_kg > b1.na_bar_mol_kg


def test_LD_metric_2D_gain_decreases_with_LD():
    d = performance.LD_metric(LDs=(0.5, 1.0, 3.85), q=Q, P=P)
    gain = d.rel_diff_2D_vs_1D_pct.to_numpy()
    assert np.all(gain > 0) and np.all(np.diff(gain) < 0)
    # the 1D limit does not depend on L at fixed R
    assert np.ptp(d.na_bar_1D) < 1e-9 * d.na_bar_1D.iloc[0]


def test_fv_grid_order_two():
    d = study.fv_grid_refinement(grids=((25, 50), (50, 100), (100, 200)))
    orders = d.order_max.dropna().to_numpy()
    assert np.all((orders > 1.8) & (orders < 2.2))
    assert d.fv_energy_rel_err.abs().max() < 1e-10


def test_source_time_scale_supports_H1():
    d = study.source_time_scale(windows=(60.0,))
    assert np.all(d.t_q_s > 10 * d.tau_1_s)
    assert np.all(d.H1_error_estimate < 0.2)


def test_tube_transient_bounded_by_adiabatic_and_steady():
    d = study.tube_transient_check(Rs=(0.036, 0.15), Nr=16, Nz=32, dt=2.0)
    assert np.all(d.tr_T0_minus_Tinf_K < d.dT_adiabatic_K)
    assert np.all(d.steady2D_T0_minus_Tinf_K < d.steady_formula_K)
    small, big = d.iloc[0], d.iloc[1]
    assert small.tr_T0_minus_Tinf_K == pytest.approx(small.steady2D_T0_minus_Tinf_K, rel=0.1)
    assert big.steady2D_T0_minus_Tinf_K > 2 * big.tr_T0_minus_Tinf_K   # steady model fails
    assert d.energy_rel_err.abs().max() < 1e-8


@pytest.mark.skipif(not (ref.outputs_dir() / "extra" / "t13_base" / "summary.csv").exists(),
                    reason="Julia outputs not found")
def test_peak_timing():
    """T(0,t) peaks at t*; the centre-to-wall difference peaks earlier and is within 2 % at t*."""
    pk = study.peak_timing().set_index("quantity")
    t0 = pk.loc["T(0,t) [K]"]
    assert t0.t_max_s == pytest.approx(TEST13.t_ch)
    dT = pk.loc["T(0,t) - T(R,t) [K]"]
    assert dT.t_max_s < TEST13.t_ch and -2.0 < dT.rel_diff_tstar_vs_max_pct <= 0.0
