"""Generate the phase-1b numbers (results/*.csv) and figures (figures/*.pdf).

Run from the project root:
    python scripts/make_phase1b_results.py            # all tasks
    python scripts/make_phase1b_results.py 1 2        # selected tasks
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
from analytical2d import study  # noqa: E402
from analytical2d.params import TEST13  # noqa: E402
import make_phase1_results as mk  # noqa: E402  (shared figure style, palette, save())
from make_phase1_results import CM, WIDTH, C_A, C_B, C_J, INK2, BLUES, plt  # noqa: E402

RES, FIG = ROOT / "results", ROOT / "figures"
pd.set_option("display.width", 200)


def task1():
    """H3 (inlet enthalpy) x accumulation table, closed-form check, series vs FD with H3."""
    tab = study.h3_accumulation_table()
    j = tab.attrs["julia"]
    cf = pd.DataFrame([dict(case=f"closed form A, H3, accumulation={acc}, T_ref={nm}",
                            dT_axis_wall=study.h3_closed_form(accumulation=acc, T_ref=T))
                       for acc in (False, True)
                       for nm, T in [("T(R,t*)", None),
                                     ("T_steel", study.reference.reference_state().T_steel)]])
    cf.loc[len(cf)] = dict(case="HydrogenAdsorption.jl", dT_axis_wall=j["dT"])
    chk = study.h3_fd_check()
    tab.to_csv(RES / "h3_accumulation_table.csv", index=False)
    cf.to_csv(RES / "h3_closed_form_check.csv", index=False)
    chk.to_csv(RES / "h3_series_vs_fd.csv", index=False)
    print(tab[["model", "H3", "accumulation", "T_axis", "T_wall", "dT_axis_wall",
               "rel_err_vs_julia"]].round(3).to_string())
    print(cf.round(3).to_string())
    print(chk.to_string())


def fig_transient_vs_julia(ts):
    fig, ax = plt.subplots(figsize=(WIDTH * 0.55, 6.0 * CM))
    ax.plot(ts.t, ts.T0_julia, color=C_J, lw=2, label="HydrogenAdsorption.jl")
    ax.plot(ts.t, ts.TR_julia, color=C_J, lw=2)
    ax.plot(ts.t, ts.T0_tr, color=C_B, label="Transient 1D (Robin), H3 off")
    ax.plot(ts.t, ts.TR_tr, color=C_B)
    ax.plot(ts.t, ts.T0_tr_H3, color=C_B, ls="--", label="Transient 1D (Robin), H3 on")
    ax.plot(ts.t, ts.TR_tr_H3, color=C_B, ls="--")
    ax.text(520, 299.0, "$T(0,t)$", color=INK2, fontsize=7)
    ax.text(700, 285.6, "$T(R,t)$", color=INK2, fontsize=7)
    ax.set_xlabel("$t$ (s)")
    ax.set_ylabel("$T$ (K)")
    ax.set_xlim(0, TEST13.t_ch)
    ax.legend(loc="upper left")
    mk.save(fig, "fig6_transient_vs_julia")


def fig_pseudo_steady(tab, runs):
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(WIDTH, 6.0 * CM))
    LDs = sorted(tab.LD.unique())
    shades = dict(zip(LDs, [BLUES[2], BLUES[4], BLUES[6]]))
    for LD in LDs:
        r = runs[("A", LD)]
        a1.plot(r.t, r.T_axis_mid, color=shades[LD], label=f"$L/D$ = {LD:g}")
        row = tab[(tab.model == "A") & (tab.LD == LD)].iloc[0]
        a1.plot([TEST13.t_ch], [row.T0_ps], marker="o", ms=5, color=shades[LD],
                markeredgecolor="white", markeredgewidth=1, ls="none", clip_on=False)
    a1.plot([], [], marker="o", ms=5, color=INK2, ls="none", label="pseudo-steady, $q(t^*)$")
    a1.set_xlabel("$t$ (s)")
    a1.set_ylabel(r"$T(0, L/2)$ (K), model A")
    a1.set_xlim(0, TEST13.t_ch + 30)
    a1.legend(loc="lower right")
    for model, c in (("A", C_A), ("B", C_B)):
        d = tab[tab.model == model].sort_values("LD")
        a2.plot(d.LD, 100 * d.rel_err_dT_ps, color=c, marker="o", ms=4, label=f"Model {model}, $q$")
        a2.plot(d.LD, 100 * d.rel_err_dT_ps_net, color=c, ls="--", marker="s", ms=4,
                label=rf"Model {model}, $q-[\rho c]\,\dot{{\bar T}}$")
    a2.axhline(0, color=INK2, lw=0.8)
    a2.set_xscale("log")
    a2.set_xticks(LDs, [f"{v:g}" for v in LDs])
    a2.set_xticks([], minor=True)
    a2.set_xlabel("$L/D$")
    a2.set_ylabel(r"$(\Delta T_{ps}-\Delta T_{tr})/\Delta T_{tr}$ (%)")
    a2.legend(loc="center left", bbox_to_anchor=(1.0, 0.5))
    mk.save(fig, "fig7_pseudo_steady_error_vs_LD")


def task2():
    """Transient 2D solver: check vs Julia, pseudo-steady error vs L/D, convergence."""
    ts, sm = study.transient_vs_julia()
    tab, runs = study.h1_validation()
    conv = study.transient_convergence(dts=(4.0, 2.0, 1.0, 0.5))
    ts.to_csv(RES / "transient_vs_julia_timeseries.csv", index=False)
    sm.to_csv(RES / "transient_vs_julia_summary.csv", index=False)
    tab.to_csv(RES / "pseudo_steady_error_vs_LD.csv", index=False)
    conv.to_csv(RES / "transient_convergence.csv", index=False)
    series_LD = pd.concat([r.frame().iloc[::10].assign(model=m, LD=LD)
                           for (m, LD), r in runs.items()])
    series_LD.to_csv(RES / "transient_LD_timeseries.csv", index=False)
    fig_transient_vs_julia(ts)
    fig_pseudo_steady(tab, runs)
    print(sm.round(3).to_string())
    print(tab[["model", "LD", "Bi_L", "T0_tr", "dT_tr", "T0_ps", "dT_ps", "rel_err_dT_ps",
               "dT_ps_net", "rel_err_dT_ps_net", "energy_rel_err"]].round(4).to_string())
    print(conv.to_string())


def task3():
    """Computational cost table."""
    cost = study.cost_table()
    cost.to_csv(RES / "computational_cost.csv", index=False)
    print(cost.to_string())


def fig_truck(cur, lim):
    Us = sorted(cur.U.unique())
    cols = dict(zip(Us, [BLUES[2], BLUES[4], BLUES[6]]))
    Vs = sorted(cur.V_m3.unique())
    fig, axes = plt.subplots(1, len(Vs), figsize=(WIDTH, 6.5 * CM), sharey=True)
    for ax, V in zip(axes, Vs):
        for U in Us:
            for tch, ls in ((1042.0, "-"), (900.0, "--")):
                d = cur[(cur.V_m3 == V) & (cur.U == U) & (cur.t_ch == tch)].sort_values("LD")
                ax.plot(d.LD, d.dTmax_K, color=cols[U], ls=ls,
                        label=f"$U$ = {U:g}" if tch == 1042.0 else None)
        ad = cur.dT_adiabatic_K.iloc[0]
        ax.axhline(ad, color=INK2, lw=1, ls="-.")
        ax.text(6.0, ad * 1.08, f"adiabatic bound {ad:.0f} K", color=INK2, fontsize=6.5, ha="right")
        for dT in (20, 40):
            ax.axhline(dT, color=INK2, lw=0.8, ls=":")
            ax.text(0.55, dT * 1.06, f"{dT} K", color=INK2, fontsize=6.5)
        ax.set_yscale("log")
        ax.set_xlim(0.5, 6)
        ax.set_xlabel("$L/D$ (single vessel, fixed $V$)")
        ax.set_title(f"$V$ = {V:g} m$^3$ (indicative)", fontsize=8)
    axes[0].set_ylabel(r"pseudo-steady $\Delta T_{\max}=T(0,L/2)-T_\infty$ (K)")
    axes[0].plot([], [], color=INK2, ls="-", label="$t_{ch}$ = 1042 s")
    axes[0].plot([], [], color=INK2, ls="--", label="$t_{ch}$ = 900 s")
    h, lab = axes[0].get_legend_handles_labels()
    lab = [x + " W/(m$^2$K)" if x.startswith("$U$") else x for x in lab]
    fig.legend(h, lab, loc="lower center", ncol=5, bbox_to_anchor=(0.5, -0.13), fontsize=6.5)
    mk.save(fig, "fig9_truck_scale_design")


def task4():
    """Truck-scale design example (indicative)."""
    cur, lim = study.truck_design()
    cur.to_csv(RES / "truck_design_curves.csv", index=False)
    lim.to_csv(RES / "truck_design_limits.csv", index=False)
    fig_truck(cur, lim)
    print(lim.round(3).to_string())


TASKS = {"1": task1, "2": task2, "3": task3, "4": task4}


def main(argv):
    RES.mkdir(exist_ok=True)
    FIG.mkdir(exist_ok=True)
    for k in (argv or list(TASKS)):
        print(f"--- task {k}")
        TASKS[k]()


if __name__ == "__main__":
    main(sys.argv[1:])
