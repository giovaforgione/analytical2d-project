"""Generate all phase-1 numbers (results/*.csv) and figures (figures/*.pdf and .png).

Figures are written as vector PDF and as PNG (for the Markdown pages); ``save`` (shared by
all scripts) can also show them
inline when ``SHOW = True`` (notebook).

Run from the project root:  python scripts/make_phase1_results.py
"""
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from analytical2d import study  # noqa: E402
from analytical2d.params import TEST13  # noqa: E402

RES, FIG = ROOT / "results", ROOT / "figures"
CM = 1 / 2.54
WIDTH = 16 * CM                       # A4 text width with 2 cm margins is 17 cm
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
C_A, C_B, C_J = "#2a78d6", "#eb6834", INK     # categorical slots 1, 2; reference in ink
BLUES = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]
SEQ = LinearSegmentedColormap.from_list("blue_ramp", ["#f4f8fd"] + BLUES)

plt.rcParams.update({
    "font.size": 8, "axes.labelsize": 8, "legend.fontsize": 7, "xtick.labelsize": 7,
    "ytick.labelsize": 7, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
    "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.5,
    "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 1.5,
    "legend.frameon": False, "pdf.fonttype": 42, "savefig.bbox": "tight",
})


SAVE = True     # write figures/<name>.pdf
SHOW = False    # also display the figure inline (set True in the notebook)


def save(fig, name):
    """Write figures/<name>.pdf (vector) and .png (for the Markdown pages); optionally show."""
    if SAVE:
        fig.savefig(FIG / f"{name}.pdf", metadata={"CreationDate": None})  # reproducible PDFs
        fig.savefig(FIG / f"{name}.png", dpi=200)
    if SHOW:
        show(fig)
    plt.close(fig)


def show(fig):
    """Display a figure inline as PNG (works with the Agg backend used by the scripts)."""
    from io import BytesIO
    from IPython.display import Image, display
    buf = BytesIO()
    fig.savefig(buf, format="png", dpi=150)
    display(Image(data=buf.getvalue()))


def fig_profile(prof, summ, st):
    fig, ax = plt.subplots(figsize=(WIDTH * 0.55, 6.5 * CM))
    r = prof["r_m"] * 1e3
    ax.plot(r, prof["T_julia"], color=C_J, lw=2, label=r"HydrogenAdsorption.jl, $t^*$")
    ax.plot(r, prof["T_A"], color=C_A, label="Model A, $q$")
    ax.plot(r, prof["T_A_qnet"], color=C_A, ls="--", label=r"Model A, $q-[\rho\hat c]_{eff}\,\dot{\bar T}$")
    ax.plot(r, prof["T_B"], color=C_B, label="Model B, $q$")
    ax.plot(r, prof["T_B_qnet"], color=C_B, ls="--", label=r"Model B, $q-[\rho\hat c]_{eff}\,\dot{\bar T}$")
    ax.set_xlabel("$r$ (mm)")
    ax.set_ylabel(r"$T(r, L/2)$ (K)")
    ax.set_xlim(0, TEST13.R * 1e3)
    ax.legend(loc="lower left")
    save(fig, "fig1_midplane_profile_vs_julia")


def fig_LD(df):
    fig, ax = plt.subplots(figsize=(WIDTH * 0.55, 6.0 * CM))
    for pre, c, lab in [("A", C_A, "Model A"), ("B", C_B, "Model B")]:
        ax.plot(df["LD"], df[f"{pre}_ratio_max"], color=c, marker="o", ms=4, label=f"{lab}, peak")
        ax.plot(df["LD"], df[f"{pre}_ratio_mean"], color=c, ls="--", marker="s", ms=4,
                label=f"{lab}, volume mean")
    ax.axvline(TEST13.LD, color=INK2, lw=0.8, ls=":")
    ax.text(TEST13.LD * 0.95, 0.55, "Test 13", color=INK2, fontsize=7, ha="right")
    ax.set_xscale("log")
    ax.set_xticks([0.25, 0.5, 1, 2, 3.85, 10], ["0.25", "0.5", "1", "2", "3.85", "10"])
    ax.set_xlabel("$L/D$")
    ax.set_ylabel(r"$\Delta T_{2D}/\Delta T_{1D}$")
    ax.set_ylim(0, 1.05)
    ax.legend(loc="lower right")
    save(fig, "fig2_LD_sensitivity")


def fig_biot(df):
    BIG = 1e3                                            # position of Bi = inf on the axis
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 6.0 * CM), sharey=True)
    BiLs = sorted(df["Bi_L"].unique())
    cols = BLUES[1:] if len(BiLs) <= 6 else BLUES
    for ax, LD in zip(axes, sorted(df["LD"].unique())):
        d = df[df["LD"] == LD]
        for c, bl in zip(cols, BiLs):
            e = d[d["Bi_L"] == bl].sort_values("Bi_r")
            x = np.where(np.isinf(e["Bi_r"]), BIG, e["Bi_r"])
            lab = r"$\infty$" if np.isinf(bl) else f"{bl:g}"
            ax.plot(x, e["Tmax_K"], color=c, marker="o", ms=3.5, label=lab)
        ax.axvline(TEST13.Bi_r, color=INK2, lw=0.8, ls=":")
        ax.set_xscale("log")
        ax.set_xticks([0.5, 1, 3.9, 10, 100, BIG], ["0.5", "1", "3.9", "10", "100", r"$\infty$"])
        ax.set_xlabel(r"$\mathrm{Bi}_r$")
        ax.set_title(f"$L/D = {LD:g}$", fontsize=8, color=INK)
    axes[0].set_ylabel(r"$T_{\max}$ (K)")
    axes[1].legend(title=r"$\mathrm{Bi}_L$", loc="upper right", title_fontsize=7)
    save(fig, "fig3_biot_sensitivity")


def fig_maps(maps):
    Tmin = min(m[2].min() for m in maps.values())
    Tmax = max(m[2].max() for m in maps.values())
    levels = np.arange(np.floor(Tmin), np.ceil(Tmax) + 1, 1.0)
    Lmax = max(m[1][-1] for m in maps.values())
    fig, axes = plt.subplots(len(maps), 1, figsize=(WIDTH, 6.0 * CM),
                             gridspec_kw=dict(hspace=0.45))
    for ax, (LD, (r, z, T)) in zip(axes, maps.items()):
        cf = ax.contourf(z * 1e3, r * 1e3, T.T, levels=levels, cmap=SEQ)
        cs = ax.contour(z * 1e3, r * 1e3, T.T, levels=levels[levels % 4 == 2], colors="white", linewidths=0.4)
        ax.clabel(cs, fmt="%.0f", fontsize=6)
        ax.set_xlim(0, Lmax * 1e3)
        ax.set_aspect("equal")
        ax.grid(False)
        ax.set_ylabel("$r$ (mm)")
        ax.set_title(f"$L/D = {LD:.2f}$, $T_{{\\max}}$ = {T.max():.1f} K", fontsize=8, color=INK)
    axes[-1].set_xlabel("$z$ (mm)")
    cb = fig.colorbar(cf, ax=axes, shrink=0.9, pad=0.02)
    cb.set_label("$T$ (K)")
    cb.set_ticks(levels[levels % 4 == 2])
    save(fig, "fig5_maps_LD")


def main():
    RES.mkdir(exist_ok=True)
    FIG.mkdir(exist_ok=True)
    ver = study.verification_table()
    ver.to_csv(RES / "verification_series_vs_fd.csv", index=False)
    study.convergence_table().to_csv(RES / "series_convergence.csv", index=False)

    prof, summ, st = study.julia_comparison()
    prof.to_csv(RES / "midplane_profile_vs_julia.csv", index=False)
    summ.to_csv(RES / "midplane_summary_vs_julia.csv", index=False)
    import pandas as pd
    pd.DataFrame([st.as_dict()]).to_csv(RES / "julia_state_at_tstar.csv", index=False)

    LD = study.LD_sensitivity(q=st.q_total)
    LD.to_csv(RES / "LD_sensitivity.csv", index=False)
    bi = study.biot_sensitivity(q=st.q_total)
    bi.to_csv(RES / "biot_sensitivity.csv", index=False)
    maps = {LDv: study.field_map(TEST13, LDv, st.q_total) for LDv in (1.0, TEST13.LD)}

    fig_profile(prof, summ, st)
    fig_LD(LD)
    fig_biot(bi)
    fig_maps(maps)
    print(ver.to_string())
    print(summ.to_string())
    print("written:", sorted(p.name for p in RES.iterdir()), sorted(p.name for p in FIG.iterdir()))


if __name__ == "__main__":
    main()
