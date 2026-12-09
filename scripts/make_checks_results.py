"""Performance metric and the delivery checks G1-G4: tables (results/) and two figures.

Run from the project root:  python scripts/make_checks_results.py

  results/performance_metric.csv       G1(a) stored H2 at t*, Test 13: base case vs 2D model
  results/performance_metric_LD.csv    G1(b) stored H2 vs L/D: 2D vs 1D limit (Bi_L = 0)
  results/fv_grid_refinement.csv       G2 steady FV solver vs series, 4 grids, observed order
  results/source_time_scale.csv        G3 t_q = q/|dq/dt| at t* and tau_1/t_q
  results/tube_transient_check.csv     G4 single tube: transient vs steady formula vs adiabatic
  results/peak_timing.csv              times of the maxima of T(0,t), T(0,t)-T(R,t), q(t) (Julia)
  figures/fig10_stored_hydrogen_vs_LD.(pdf|png)
  figures/fig11_tube_transient_check.(pdf|png)
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
from analytical2d import performance, study  # noqa: E402
from analytical2d.params import TEST13  # noqa: E402
import make_phase1_results as mk  # noqa: E402  (shared style and save())
from make_phase1_results import CM, WIDTH, C_A, C_B, C_J, INK2, plt  # noqa: E402

RES = ROOT / "results"
pd.set_option("display.width", 200)


def fig_stored_hydrogen(ld):
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(WIDTH, 6.0 * CM))
    a1.plot(ld.LD, ld.H2_kg_m3_2D, color=C_B, marker="o", ms=4, label="2D, end caps cooled")
    a1.plot(ld.LD, ld.H2_kg_m3_1D, color=C_J, ls="--", label=r"1D limit ($\mathrm{Bi}_L = 0$)")
    a1.set_xlabel("$L/D$")
    a1.set_ylabel(r"adsorbed H$_2$ at $t^*$ (kg/m$^3$ bed)")
    a1.legend(loc="upper right")
    a2.plot(ld.LD, ld.rel_diff_2D_vs_1D_pct, color=C_B, marker="o", ms=4)
    a2.axvline(TEST13.LD, color=INK2, lw=0.8, ls=":")
    a2.text(TEST13.LD * 0.97, ld.rel_diff_2D_vs_1D_pct.max() * 0.9, "Test 13", color=INK2,
            fontsize=7, ha="right")
    a2.set_xlabel("$L/D$")
    a2.set_ylabel("stored H$_2$, 2D vs 1D (%)")
    a2.set_ylim(0, None)
    mk.save(fig, "fig10_stored_hydrogen_vs_LD")


def fig_tubes(tb):
    fig, ax = plt.subplots(figsize=(WIDTH * 0.6, 6.0 * CM))
    R = tb.R_m * 100
    ax.plot(R, tb.steady_formula_K, color=C_A, marker="s", ms=4,
            label=r"steady, infinite cylinder $qR^2/4k_{eff}+qR/2U$")
    ax.plot(R, tb.steady2D_T0_minus_Tinf_K, color=C_A, ls="--", marker="^", ms=4,
            label="steady 2D series, $L/D = 1$")
    ax.plot(R, tb.tr_T0_minus_Tinf_K, color=C_B, marker="o", ms=4, label="transient 2D, $L/D = 1$")
    ax.axhline(tb.dT_adiabatic_K.iloc[0], color=INK2, lw=1, ls="-.")
    ax.text(R.iloc[0], tb.dT_adiabatic_K.iloc[0] * 1.08, "adiabatic limit", color=INK2,
            fontsize=7)
    ax.set_yscale("log")
    ax.set_xlabel("tube radius $R$ (cm)")
    ax.set_ylabel(r"$T(0, L/2) - T_\infty$ at $t^*$ (K)")
    ax.legend(loc="lower right", fontsize=6.5)
    mk.save(fig, "fig11_tube_transient_check")


def main():
    RES.mkdir(exist_ok=True)
    t13 = performance.test13_metric()
    ld = performance.LD_metric()
    grid = study.fv_grid_refinement()
    tq = study.source_time_scale()
    tb = study.tube_transient_check()
    pk = study.peak_timing()
    t13.to_csv(RES / "performance_metric.csv", index=False)
    ld.to_csv(RES / "performance_metric_LD.csv", index=False)
    grid.to_csv(RES / "fv_grid_refinement.csv", index=False)
    tq.to_csv(RES / "source_time_scale.csv", index=False)
    tb.to_csv(RES / "tube_transient_check.csv", index=False)
    pk.to_csv(RES / "peak_timing.csv", index=False)
    fig_stored_hydrogen(ld)
    fig_tubes(tb)
    for df in (t13, ld, grid, tq, tb, pk):
        print(df.round(5).to_string(), "\n")


if __name__ == "__main__":
    main()
