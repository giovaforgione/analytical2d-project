"""Adsorption rate of the professor's package (third_party/dnadt/dnadt.py) against the Julia run.

Run from the project root:  python scripts/make_prof_results.py

  results/ndot_prof_vs_julia.csv         rate and uniform source at t = 110 ... 1042 s
  results/ndot_prof_options_tstar.csv    closed-form rate at t*: temperature (volume mean or
                                         harmonic mean T_H), dH (local or frozen), parameters
  results/independent_source_check.csv   2D transient (model B, L/D 3.85) driven by the
                                         lumped source instead of the Julia one
  figures/ndot_prof_vs_julia.(pdf|png)
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
from analytical2d import ndot, reference, study  # noqa: E402
from analytical2d.params import TEST13 as P  # noqa: E402
import make_phase1_results as mk  # noqa: E402  (shared style and save())
from make_phase1_results import CM, WIDTH, C_A, C_B, C_J, INK2, plt  # noqa: E402

RES = ROOT / "results"


def fig_rates():
    s = reference.read_summary()
    t = s["t"].to_numpy()
    rate_j = np.gradient(s["na_avg_cyl"].to_numpy(), t, edge_order=2)
    h = reference.source_history(P)
    q_j = (h.q_ads + h.q_comp).to_numpy()
    tt = np.arange(5.0, P.t_ch + 0.5, 5.0)
    rate_state = [ndot.prof_rate(ndot.reference_state_prof(x)) for x in tt]
    ld = ndot.prof_trajectory(P, matched=False, local_dH=False)
    lm = ndot.prof_trajectory(P, matched=True, local_dH=True)

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(WIDTH, 6.2 * CM), gridspec_kw=dict(wspace=0.3))
    a1.plot(t, rate_j * 1e3, color=C_J, lw=2, label="HydrogenAdsorption.jl")
    a1.plot(tt, np.array(rate_state) * 1e3, color=C_A, ls="--",
            label="closed form at the Julia state")
    a1.plot(ld.t, ld.ndot * 1e3, color=C_B, label="0-D trajectory, package defaults")
    a1.plot(lm.t, lm.ndot * 1e3, color=C_B, ls=":", label="0-D trajectory, reference parameters")
    a1.set_xlabel("$t$ (s)")
    a1.set_ylabel(r"$d\bar n_a/dt$ (mmol kg$^{-1}$ s$^{-1}$)")
    a1.set_xlim(0, P.t_ch)
    a1.legend(loc="lower right", fontsize=6.3)
    a2.plot(t, q_j / 1e3, color=C_J, lw=2, label=r"Julia, $q_{ads} + \varepsilon_b\,dP/dt$")
    a2.plot(ld.t, ld.q_ads / 1e3, color=C_B, label=r"package Section 5 (frozen $\Delta H$)")
    a2.plot(lm.t, (lm.q_ads + lm.q_comp) / 1e3, color=C_B, ls=":",
            label=r"0-D, reference parameters, local $\Delta H$, $+\,\varepsilon_b\,dP/dt$")
    a2.axvline(P.t_ch, color=INK2, lw=0.8, ls="--")
    a2.text(P.t_ch * 0.98, 4.0, "$t^*$", color=INK2, ha="right", fontsize=7)
    a2.set_xlabel("$t$ (s)")
    a2.set_ylabel(r"uniform source $q$ (kW/m$^3$)")
    a2.set_xlim(0, P.t_ch)
    a2.set_ylim(0, None)
    a2.legend(loc="lower left", fontsize=6.3)
    mk.save(fig, "ndot_prof_vs_julia")


def options_at_tstar():
    """Closed-form rate at the reference state at t* for each provider option."""
    rj = ndot.ndot_bar("julia")
    rows = []
    for T in ("mean", "harmonic"):
        for dH in ("local", "frozen"):
            for matched in (True, False):
                d = ndot.ndot_bar("prof", details=True, T=T, dH=dH, matched=matched)
                rows.append(dict(T_choice=T, T_used_K=d["T_used"], dH_choice=dH,
                                 parameters="reference run" if matched else "package defaults",
                                 ndot_prof=d["ndot"], ndot_julia=rj,
                                 rel_diff_vs_julia_pct=100 * (d["ndot"] / rj - 1)))
    return pd.DataFrame(rows)


def main():
    RES.mkdir(exist_ok=True)
    opt = options_at_tstar()
    opt.to_csv(RES / "ndot_prof_options_tstar.csv", index=False)
    print(opt.round(6).to_string(), "\n")
    cmp = study.prof_vs_julia()
    ind = study.independent_source_check()
    cmp.to_csv(RES / "ndot_prof_vs_julia.csv", index=False)
    ind.to_csv(RES / "independent_source_check.csv", index=False)
    fig_rates()
    with pd.option_context("display.width", 200, "display.max_columns", 30):
        print(cmp.T.round(5).to_string(), "\n")
        print(ind.T.to_string())


if __name__ == "__main__":
    main()
