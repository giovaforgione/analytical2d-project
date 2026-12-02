"""Bed-average adsorption rate at the peak time, d(n_a bar)/dt(t*) (phase 2 input).

One public function, ``ndot_bar``. Everything downstream calls it, so that the provider of
the rate (provisionally the Julia run; later the professor's code) changes in one place.

Provider "julia" (provisional): bed-average loading from the adsorbed mass of
``charge_mass_profiles.csv`` (``charge_timeseries_data.csv`` has no loading or adsorbed-mass
column):

    n_a bar = m_ads / [(1 - eps_b) rho_s V M_H2],   V = pi R^2 L,   M_H2 = 2.016e-3 kg/mol.

t* = time of the maximum centre temperature (Phase 1, ``reference.peak_time``) is the last
sample of the charge stage in these files, so a central difference is not possible there.
The derivative is the slope at t* of the parabola through the samples i, i-k, i-2k
(second-order backward difference on the non-uniform grid), for stencil widths k = 1, 3, 5.
The rate of the narrowest stencil is returned (smallest truncation error); the spread over
the stencils is reported. P* and dP/dt* come from the pressure column the same way.
"""
from pathlib import Path

import numpy as np

from . import reference
from .params import TEST13, Test13

M_H2_BRIEF = 2.016e-3      # kg/mol, value prescribed for the n_a bar conversion
STENCILS = (1, 3, 5)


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


def ndot_bar(source: str = "julia", p: Test13 = TEST13, folder: Path | None = None,
             details: bool = False):
    """d(n_a bar)/dt at t*, mol/(kg_carbon s).

    source="julia": provisional value from the Julia reference run (see module docstring).
    source="prof": not available yet.
    details=True returns a dict with t*, n_a bar(t*), P*, dP/dt*, all stencil values and
    spreads (``ndot`` is the returned rate) instead of the bare float.
    """
    if source == "prof":
        raise NotImplementedError("waiting for professor's code")
    if source != "julia":
        raise ValueError(f"unknown source {source!r}")
    d = _julia(p, folder)
    return d if details else d["ndot"]
