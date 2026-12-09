"""Read the outputs of HydrogenAdsorption.jl (Test 13 charge) and build the inputs of
the 2D model at the peak time t*.

Files used (read only, the Julia code is never modified):
  charge_temperature_profiles.csv, charge_adsorption_profiles.csv  (Radius_m, t_<time>s)
  charge_timeseries_data.csv   (Time_s, Pressure_Pa, Avg_Density_kg_m3, Wall_Temperature_K)
  charge_mass_profiles.csv     (Time_s, Gas_Mass_kg, Adsorbed_Mass_kg, Total_Mass_kg)
  extra/t13_base/summary.csv   (1-s dense output of the same model, same geometry:
                                T_center, T_edge, T_avg_cyl, na_avg_cyl, dH_avg_cyl, P ...)
The folder is ``$JULIA_OUTPUTS`` if set, otherwise the copy of these files bundled in the
repository (``data/julia_t13_bcb7a29/``, byte-identical to the outputs of
Kieraan-HydrogenAdsorption.jl-bcb7a29; ``JULIA_SOURCE`` is the original folder).
"""
from dataclasses import dataclass, asdict
from pathlib import Path
import os
import re

import numpy as np
import pandas as pd

from .params import TEST13, Test13

_HERE = Path(__file__).resolve().parent
DEFAULT_OUTPUTS = _HERE.parent / "data" / "julia_t13_bcb7a29"           # bundled copy
JULIA_SOURCE = _HERE.parent.parent / "Kieraan-HydrogenAdsorption.jl-bcb7a29" / "outputs"
BUNDLED_FILES = ("charge_temperature_profiles.csv", "charge_timeseries_data.csv",
                 "charge_mass_profiles.csv", "extra/t13_base/summary.csv",
                 "extra/t13_base/meta.txt")
JULIA_SCRIPTS = ("cycle_runner.jl", "extra_runs2.jl")   # copied verbatim to scripts/julia/


def outputs_dir() -> Path:
    """Folder of the Julia outputs: $JULIA_OUTPUTS if set, else the bundled data folder."""
    return Path(os.environ.get("JULIA_OUTPUTS", DEFAULT_OUTPUTS))


# ---------------------------------------------------------------- readers
def read_profiles(kind: str = "temperature", folder: Path | None = None):
    """Return (r [m], t [s], values [n_r, n_t]) of charge_<kind>_profiles.csv."""
    df = pd.read_csv((folder or outputs_dir()) / f"charge_{kind}_profiles.csv")
    cols = [c for c in df.columns if c.startswith("t_")]
    t = np.array([float(re.match(r"t_(.*)s", c).group(1)) for c in cols])
    return df["Radius_m"].to_numpy(), t, df[cols].to_numpy()


def read_summary(stage: str = "charge", folder: Path | None = None) -> pd.DataFrame:
    """1-s dense output of the reference run (extra/t13_base/summary.csv), one stage."""
    df = pd.read_csv((folder or outputs_dir()) / "extra" / "t13_base" / "summary.csv")
    return df[df["stage"] == stage].reset_index(drop=True)


def read_timeseries(folder: Path | None = None) -> pd.DataFrame:
    """Pressure, mean density and steel temperature against time (charge_timeseries_data.csv)."""
    return pd.read_csv((folder or outputs_dir()) / "charge_timeseries_data.csv")


def read_mass(folder: Path | None = None) -> pd.DataFrame:
    """Gas, adsorbed and total H2 mass against time (charge_mass_profiles.csv)."""
    return pd.read_csv((folder or outputs_dir()) / "charge_mass_profiles.csv")


# ---------------------------------------------------------------- derivatives
def ddt(t, y, t_star):
    """dy/dt at the sample closest to t_star (np.gradient, 2nd order, non-uniform t)."""
    t, y = np.asarray(t, float), np.asarray(y, float)
    i = int(np.abs(t - t_star).argmin())
    return float(np.gradient(y, t, edge_order=2)[i])


# ---------------------------------------------------------------- state at t*
@dataclass
class ReferenceState:
    t_star: float           # s, time of max T(0,t) during charge
    T_centre: float         # K, T(0, t*)
    T_bed_wall: float       # K, T(R, t*)  (= T_w of model A)
    T_steel: float          # K, lumped steel wall temperature at t*
    T_mean: float           # K, volume-mean bed temperature
    P: float                # Pa
    dPdt: float             # Pa/s
    na_mean: float          # mol/kg
    dna_dt: float           # mol/(kg s), d(n_a bar)/dt
    dH_mean: float          # J/mol, volume-mean isosteric heat
    dTmean_dt: float        # K/s
    q_ads: float            # W/m3, rho_s (1-eps_b) dH dna/dt
    q_ads_mass: float       # W/m3, dH/(M V) dm_ads/dt (check from the mass file)
    q_comp: float           # W/m3, eps_b dP/dt
    q_acc: float            # W/m3, [rho c]eff dT_mean/dt (uniform accumulation)
    q_inlet: float          # W/m3, mdot cp/V (T_H2 - T_mean) (neglected, H3)

    @property
    def q_total(self) -> float:
        """Frozen uniform source of the steady model (H1-H3)."""
        return self.q_ads + self.q_comp

    @property
    def q_net(self) -> float:
        """Source minus the uniform accumulation still present at t*."""
        return self.q_total - self.q_acc

    def as_dict(self) -> dict:
        d = asdict(self)
        d.update(q_total=self.q_total, q_net=self.q_net)
        return d


def peak_time(summary: pd.DataFrame) -> float:
    """t* = time of the maximum centre temperature T(0, t) in a summary table, s."""
    return float(summary.loc[summary["T_center"].idxmax(), "t"])


def reference_state(p: Test13 = TEST13, folder: Path | None = None) -> ReferenceState:
    """Inputs of the 2D model at the peak time t* of the Julia charge run."""
    s = read_summary(folder=folder)
    t_star = peak_time(s)
    t = s["t"].to_numpy()
    i = int(np.abs(t - t_star).argmin())
    r, tp, T = read_profiles("temperature", folder)
    j = int(np.abs(tp - t_star).argmin())
    if abs(tp[j] - t_star) > 0.5:
        raise ValueError(f"no temperature profile at t* = {t_star} s")
    ts = read_timeseries(folder)
    m = read_mass(folder)

    dna = ddt(t, s["na_avg_cyl"], t_star)
    dP = ddt(t, s["P"], t_star)
    dT = ddt(t, s["T_avg_cyl"], t_star)
    dH = float(s.loc[i, "dH_avg_cyl"])
    dm_ads = ddt(m["Time_s"], m["Adsorbed_Mass_kg"], t_star)
    T_mean = float(s.loc[i, "T_avg_cyl"])
    return ReferenceState(
        t_star=t_star,
        T_centre=float(T[0, j]),
        T_bed_wall=float(T[-1, j]),
        T_steel=float(np.interp(t_star, ts["Time_s"], ts["Wall_Temperature_K"])),
        T_mean=T_mean,
        P=float(s.loc[i, "P"]),
        dPdt=dP,
        na_mean=float(s.loc[i, "na_avg_cyl"]),
        dna_dt=dna,
        dH_mean=dH,
        dTmean_dt=dT,
        q_ads=p.rho_s * (1 - p.eps_b) * dH * dna,
        q_ads_mass=dH / (p.M_H2 * p.V) * dm_ads,
        q_comp=p.eps_b * dP,
        q_acc=p.rhoc_eff * dT,
        q_inlet=p.mdot * p.cpg / p.V * (p.T_H2 - T_mean),
    )


def profile_at(t_star: float, kind: str = "temperature", folder: Path | None = None):
    """(r, values) of the stored radial profile closest to t_star."""
    r, tp, v = read_profiles(kind, folder)
    j = int(np.abs(tp - t_star).argmin())
    return r, v[:, j]


def source_history(p: Test13 = TEST13, folder: Path | None = None) -> pd.DataFrame:
    """Uniform sources and reference temperatures vs time (1-s dense output, charge).

    q_ads = rho_s (1-eps_b) dH_mean dna_mean/dt (equal to dH/(M V) dm_ads/dt, checked at t*;
    the mass file has only ~55 samples), q_comp = eps_b dP/dt, T_wall = T(R,t) bed side,
    T_centre = T(0,t), T_mean = volume mean.
    """
    s = read_summary(folder=folder)
    t = s["t"].to_numpy()
    g = lambda y: np.gradient(np.asarray(y, float), t, edge_order=2)
    return pd.DataFrame(dict(
        t=t, q_ads=p.rho_s * (1 - p.eps_b) * s["dH_avg_cyl"].to_numpy() * g(s["na_avg_cyl"]),
        q_comp=p.eps_b * g(s["P"]), T_wall=s["T_edge"].to_numpy(),
        T_centre=s["T_center"].to_numpy(), T_mean=s["T_avg_cyl"].to_numpy(),
        T_steel=s["T_wall"].to_numpy(), P=s["P"].to_numpy()))


def julia_timing(folder: Path | None = None) -> dict:
    """Run times reported in extra/t13_base/meta.txt (``timing_s=...``, ``n_r=...``)."""
    txt = ((folder or outputs_dir()) / "extra" / "t13_base" / "meta.txt").read_text()
    out = {}
    m = re.search(r"timing_s=([\d.,]+)", txt)
    if m:
        out["timing_s"] = [float(v) for v in m.group(1).split(",")]
    m = re.search(r"n_r=(\d+)", txt)
    if m:
        out["n_r"] = int(m.group(1))
    return out
