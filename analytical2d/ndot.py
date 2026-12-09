"""Bed-average adsorption rate at the peak time, d(n_a bar)/dt(t*) (phase 2 input).

One public function, ``ndot_bar``. Everything downstream calls it, so that the provider of
the rate changes in one place. Two providers: "prof" (default; closed form of the professor's
package, ``third_party/dnadt/dnadt.py``, unmodified) and "julia" (from the reference run, kept
as a cross-check).

Provider "julia" (cross-check): bed-average loading from the adsorbed mass of
``charge_mass_profiles.csv`` (``charge_timeseries_data.csv`` has no loading or adsorbed-mass
column):

    n_a bar = m_ads / [(1 - eps_b) rho_s V M_H2],   V = pi R^2 L,   M_H2 = 2.016e-3 kg/mol.

t* = time of the maximum centre temperature (Phase 1, ``reference.peak_time``) is the last
sample of the charge stage in these files, so a central difference is not possible there.
The derivative is the slope at t* of the parabola through the samples i, i-k, i-2k
(second-order backward difference on the non-uniform grid), for stencil widths k = 1, 3, 5.
The rate of the narrowest stencil is returned (smallest truncation error); the spread over
the stencils is reported. P* and dP/dt* come from the pressure column the same way.

Provider "prof": the closed form dn_a/dt of ``dnadt.dnadt_exact`` (0-D lumped model of
Xiao et al. + Dubinin-Astakhov; equations from the IPre work of M. I. Perez and M. Torres, as
provided by F. Huerta) evaluated at the reference state at t*: t*, P*, n_a bar and one bed
temperature (volume mean, or the harmonic mean T_H) from the Julia dense output. The lumped
parameters are those of the reference run (``prof_params``). The closed form also needs the
heat of adsorption; by default it is the local D-A value at n_a bar (the package freezes it
at its t = 0 value, an option here). P* and dP/dt* are those of the "julia" provider, so that
swapping the provider changes only the rate.
"""
from dataclasses import replace
from functools import lru_cache
import importlib.util
from pathlib import Path

import numpy as np

from . import reference
from .params import TEST13, Test13

M_H2_BRIEF = 2.016e-3      # kg/mol, value prescribed for the n_a bar conversion
STENCILS = (1, 3, 5)
DNADT_FILE = Path(__file__).resolve().parents[1] / "third_party" / "dnadt" / "dnadt.py"


@lru_cache(maxsize=1)
def load_dnadt():
    """Import the unmodified third-party module ``third_party/dnadt/dnadt.py``."""
    spec = importlib.util.spec_from_file_location("dnadt", DNADT_FILE)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def prof_params(p: Test13 = TEST13, matched: bool = True):
    """``dnadt.Params`` for Test 13.

    matched=True: the values of the reference run (HydrogenAdsorption.jl, cycle_runner.jl):
    m_s = rho_s (1 - eps_b) V, h_f = 36 W/(m2 K) on the outer lateral area 2 pi (R + e) L
    (end caps not included in the reference), and the Test 13 table for the rest.
    matched=False: the package defaults (m_s = 0.671 kg, h_f = 72 W/(m2 K), A_e = 0.1277 m2).
    """
    D = load_dnadt()
    if not matched:
        return D.Params()
    return replace(D.Params(), c_s=p.cps, m_s=p.m_s, c_v=p.cvg, M=p.M_H2, V=p.V,
                   A_e=2 * np.pi * (p.R + p.e_w) * p.L, eps_b=p.eps_b, alpha=p.alpha,
                   beta=p.beta, b=p.b, p0=p.p0, n0=p.n0, h_f=p.h, T_f=p.T_inf, T_hi=p.T_H2,
                   m_in=p.mdot, t_end=p.t_ch)


def reference_state_prof(t: float | None = None, folder: Path | None = None) -> dict:
    """State (t, T_mean, T_H, P, n_a bar) of the Julia dense output at t (default t*)."""
    s = reference.read_summary(folder=folder)
    t = reference.peak_time(s) if t is None else t
    i = int(np.abs(s["t"].to_numpy() - t).argmin())
    return dict(t=float(s.loc[i, "t"]), T_mean=float(s.loc[i, "T_avg_cyl"]),
                T_H=float(s.loc[i, "T_harm_cyl"]), P=float(s.loc[i, "P"]),
                na=float(s.loc[i, "na_avg_cyl"]))


def prof_rate(state: dict, p: Test13 = TEST13, T: str = "mean", dH: str = "local",
              matched: bool = True) -> float:
    """dnadt.dnadt_exact at a state dict (keys t, T_mean, T_H, P, na), mol/(kg s)."""
    D = load_dnadt()
    P = prof_params(p, matched)
    TT = state["T_mean"] if T == "mean" else state["T_H"]
    dHv = float(D.dH_DA(state["na"], P)) if dH == "local" else None
    return float(D.dnadt_exact(state["t"], TT, state["P"], state["na"], P, dHv))


def _prof(p: Test13, folder: Path | None, T="mean", dH="local", matched=True) -> dict:
    d = _julia(p, folder)
    st = reference_state_prof(d["t_star"], folder)
    r = prof_rate(st, p, T, dH, matched)
    return dict(source="prof", t_star=d["t_star"], na_bar=d["na_bar"], P_star=d["P_star"],
                Pdot=d["Pdot"], ndot=r, T_used=st["T_mean"] if T == "mean" else st["T_H"],
                T_choice=T, dH_choice=dH, matched=matched, ndot_julia=d["ndot"],
                ndot_spread_pct=np.nan, Pdot_spread_pct=d["Pdot_spread_pct"])


def _backward_slope(t, y, i, k):
    """Slope at t[i] of the parabola through (t, y) at i-2k, i-k, i."""
    tt = np.array([t[i - 2 * k], t[i - k], t[i]]) - t[i]
    yy = np.array([y[i - 2 * k], y[i - k], y[i]])
    return float(np.polyfit(tt, yy, 2)[1])


def _julia(p: Test13, folder: Path | None, stencils=STENCILS) -> dict:
    t_star = reference.peak_time(reference.read_summary(folder=folder))
    m = reference.read_mass(folder)
    ts = reference.read_timeseries(folder)
    t = m["Time_s"].to_numpy()
    if not np.allclose(t, ts["Time_s"].to_numpy()):
        raise ValueError("mass and time-series files are not on the same time grid")
    i = int(np.abs(t - t_star).argmin())
    if abs(t[i] - t_star) > 0.5:
        raise ValueError(f"no sample at t* = {t_star} s in charge_mass_profiles.csv")
    V = np.pi * p.R ** 2 * p.L
    na = m["Adsorbed_Mass_kg"].to_numpy() / ((1 - p.eps_b) * p.rho_s * V * M_H2_BRIEF)
    P = ts["Pressure_Pa"].to_numpy()
    nd = np.array([_backward_slope(t, na, i, k) for k in stencils])
    Pd = np.array([_backward_slope(t, P, i, k) for k in stencils])
    spread = lambda v: float(100 * (v.max() - v.min()) / abs(v[0]))
    return dict(source="julia", t_star=float(t[i]), na_bar=float(na[i]), P_star=float(P[i]),
                stencils=tuple(stencils), ndot_stencils=nd, Pdot_stencils=Pd,
                ndot=float(nd[0]), ndot_spread_pct=spread(nd),
                Pdot=float(Pd[0]), Pdot_spread_pct=spread(Pd))


def ndot_bar(source: str = "prof", p: Test13 = TEST13, folder: Path | None = None,
             details: bool = False, **prof_options):
    """d(n_a bar)/dt at t*, mol/(kg_carbon s).

    source="prof" (default): closed form of the professor's package at the reference state at t*;
    ``prof_options``: T="mean" | "harmonic", dH="local" | "frozen", matched=True | False.
    source="julia": from the Julia reference run (see module docstring), cross-check.
    details=True returns a dict with t*, n_a bar(t*), P*, dP/dt* and the provider details
    (``ndot`` is the returned rate) instead of the bare float.
    """
    if source == "julia":
        d = _julia(p, folder)
    elif source == "prof":
        d = _prof(p, folder, **prof_options)
    else:
        raise ValueError(f"unknown source {source!r}")
    return d if details else d["ndot"]


def prof_trajectory(p: Test13 = TEST13, matched: bool = True, local_dH: bool = True,
                    t_eval=None) -> "pd.DataFrame":
    """Lumped (0-D) charge of the professor's package and its uniform sources.

    ``dnadt.solve_ode`` (the package's own trajectory; its energy balance keeps dH at the t = 0
    value) and ``dnadt.q_source`` (q_ads = (m_s/V) dH dn_a/dt; dH local if ``local_dH``, else
    frozen as in Section 5 of the package notebook); q_comp = eps_b dp/dt of the same run.
    """
    import pandas as pd
    D = load_dnadt()
    P = prof_params(p, matched)
    t_eval = np.arange(0.0, P.t_end + 0.5, 1.0) if t_eval is None else t_eval
    s = D.solve_ode(P, t_eval=t_eval)
    q_ads = D.q_source(s["dnadt"], s["n_a"], P, use_local_dH=local_dH)
    q_comp = P.eps_b * np.gradient(s["p"], s["t"], edge_order=2)
    return pd.DataFrame(dict(t=s["t"], T=s["T"], P=s["p"], na=s["n_a"], ndot=s["dnadt"],
                             q_ads=q_ads, q_comp=q_comp))
