"""Performance metric: hydrogen stored in the bed at the end of charge.

The metric is the volume-averaged adsorbed loading

    n_a_bar = (1/V) int_V n_a(P*, T(r, z)) dV        (mol per kg of carbon)

with the end-of-charge pressure P* (uniform) and a temperature field T(r, z). It is also
given as kg of H2 per m3 of bed, rho_s (1 - eps_b) M_H2 n_a_bar, and as a fraction of the
isothermal capacity n_a(P*, T_inf) (the loading the bed would hold if it stayed at the bath
temperature). The gas phase is not included: at fixed P* it changes with T far less than
the adsorbed phase does.

The volume integral uses Gauss-Legendre points in xi = r/R (weight 2 xi) and eta = z/L.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss
import pandas as pd

from . import isotherm, ndot, reference, series
from .params import TEST13, Test13

N_GAUSS = 96          # points per direction; enough for the Bi_L = 30 cap layer
N_TERMS = 150


def _gauss01(n):
    """Gauss-Legendre nodes and weights on [0, 1]."""
    x, w = leggauss(n)
    return 0.5 * (x + 1.0), 0.5 * w


def volume_mean_loading(T_of, P, p: Test13 = TEST13, n=N_GAUSS) -> float:
    """(1/V) int n_a(P, T) dV for a field ``T_of(xi, eta)`` -> array of shape (eta, xi), K."""
    xi, wx = _gauss01(n)
    eta, we = _gauss01(n)
    T = np.atleast_2d(T_of(xi, eta))
    na = isotherm.n_a(P, T, p)
    return float(we @ na @ (2.0 * xi * wx))


def series_field(sol: series.Solution, p: Test13, q: float, T_ref: float):
    """T(xi, eta) = T_ref + q R^2/keff Theta(xi, eta) of a series solution."""
    scale = q * p.R ** 2 / p.keff
    return lambda xi, eta: T_ref + scale * np.atleast_2d(sol.theta(xi, eta))


def stored_hydrogen(na_bar: float, p: Test13 = TEST13) -> float:
    """Adsorbed H2 per unit bed volume, kg/m3: rho_s (1 - eps_b) M_H2 n_a_bar."""
    return p.rho_s * (1 - p.eps_b) * p.M_H2 * na_bar


def metric_row(case: str, na_bar: float, P: float, p: Test13, na_ref: float | None = None):
    """One table row: loading, kg/m3, fraction of the isothermal capacity, difference to ref."""
    na_iso = float(isotherm.n_a(P, p.T_inf, p))
    row = dict(case=case, na_bar_mol_kg=na_bar, H2_kg_m3=stored_hydrogen(na_bar, p),
               fraction_of_isothermal=na_bar / na_iso)
    if na_ref is not None:
        row["rel_diff_vs_ref_pct"] = 100.0 * (na_bar - na_ref) / na_ref
        row["diff_kg_m3"] = stored_hydrogen(na_bar, p) - stored_hydrogen(na_ref, p)
    return row


def test13_metric(p: Test13 = TEST13) -> pd.DataFrame:
    """Stored hydrogen at t* for Test 13: base case (Julia) against the 2D model.

    Reference: n_a_bar from the Julia adsorbed mass at t* (ndot provider). Also listed: the
    loading recomputed from the Julia radial profile T(r, t*) with the same isotherm (a check
    that the metric and the isotherm match the reference). Model A: walls at T_w = T(R, t*);
    model B: Robin walls to T_inf (Bi_r, Bi_L of Test 13); both with q, and model A also with
    q minus the accumulation and the inlet-enthalpy term (H3), the closest variant.
    """
    st = reference.reference_state(p)
    d = ndot.ndot_bar("julia", p=p, details=True)
    P, na_ref = st.P, d["na_bar"]
    rows = [metric_row("HydrogenAdsorption.jl (adsorbed mass at t*)", na_ref, P, p, na_ref)]

    r, Tj = reference.profile_at(st.t_star)
    xi_j = r / p.R
    na_prof = float(np.trapezoid(2 * xi_j * isotherm.n_a(P, Tj, p), xi_j))
    rows.append(metric_row("Julia T(r, t*) through the isotherm (check)", na_prof, P, p, na_ref))

    q, qn = st.q_total, st.q_net
    A = series.model_A(p.eps, 400)
    rows.append(metric_row("Model A, q", volume_mean_loading(
        series_field(A, p, q, st.T_bed_wall), P, p), P, p, na_ref))
    AH = series.model_A(p.eps, 400, Pi=p.Pi, theta_H2=p.theta_H2(qn, st.T_bed_wall))
    rows.append(metric_row("Model A, q - accumulation, H3", volume_mean_loading(
        series_field(AH, p, qn, st.T_bed_wall), P, p), P, p, na_ref))
    B = series.model_B(p.eps, p.Bi_r, p.Bi_L, N_TERMS)
    rows.append(metric_row("Model B, q", volume_mean_loading(
        series_field(B, p, q, p.T_inf), P, p), P, p, na_ref))
    B1 = series.model_B(p.eps, p.Bi_r, 0.0, N_TERMS)
    rows.append(metric_row("Model B, q, adiabatic caps (1D limit)", volume_mean_loading(
        series_field(B1, p, q, p.T_inf), P, p), P, p, na_ref))
    df = pd.DataFrame(rows)
    df.insert(1, "P_star_Pa", P)
    return df


def LD_metric(p: Test13 = TEST13, LDs=(0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 3.85, 5.0, 6.0),
              q: float | None = None, P: float | None = None) -> pd.DataFrame:
    """Stored hydrogen vs L/D at fixed R: 2D (end caps cooled) against the 1D limit (Bi_L = 0).

    Model B with the same U on the lateral wall and the end caps (Bi_L = U L/keff), source q
    and pressure P* of Test 13 at t*. The 1D limit is the same series with adiabatic caps,
    i.e. what a radial model such as HydrogenAdsorption.jl assumes.
    """
    if q is None or P is None:
        st = reference.reference_state(p)
        q = st.q_total if q is None else q
        P = st.P if P is None else P
    na_iso = float(isotherm.n_a(P, p.T_inf, p))
    rows = []
    for LD in LDs:
        pp = p.with_LD(LD)
        na2 = volume_mean_loading(series_field(
            series.model_B(pp.eps, pp.Bi_r, pp.Bi_L, N_TERMS), pp, q, pp.T_inf), P, pp)
        na1 = volume_mean_loading(series_field(
            series.model_B(pp.eps, pp.Bi_r, 0.0, N_TERMS), pp, q, pp.T_inf), P, pp)
        rows.append(dict(LD=LD, Bi_L=pp.Bi_L, na_bar_2D=na2, na_bar_1D=na1,
                         H2_kg_m3_2D=stored_hydrogen(na2, pp), H2_kg_m3_1D=stored_hydrogen(na1, pp),
                         rel_diff_2D_vs_1D_pct=100.0 * (na2 - na1) / na1,
                         diff_kg_m3=stored_hydrogen(na2 - na1, pp),
                         fraction_of_isothermal_2D=na2 / na_iso,
                         fraction_of_isothermal_1D=na1 / na_iso))
    return pd.DataFrame(rows)
