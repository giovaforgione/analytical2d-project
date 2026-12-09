"""Figures for the Markdown pages: main README figure and the physical scheme.

Run from the project root (after make_phase1_results.py, whose CSVs it reads):
    python scripts/make_readme_figures.py

  figures/main_profile_and_LD_effect.(pdf|png)   mid-plane profile vs Julia + 2D/1D peak vs L/D
  figures/physical_scheme.(png|svg|pdf)          tank, bed, wall, inlet, sources, heat fluxes
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Rectangle

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
from analytical2d.params import TEST13  # noqa: E402
import make_phase1_results as mk  # noqa: E402  (shared style and save())
from make_phase1_results import CM, WIDTH, C_A, C_B, C_J, INK, INK2, plt  # noqa: E402

RES, FIG = ROOT / "results", ROOT / "figures"


# --------------------------------------------------------------------------- main figure
def fig_main():
    prof = pd.read_csv(RES / "midplane_profile_vs_julia.csv")
    ld = pd.read_csv(RES / "LD_sensitivity.csv")
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(WIDTH, 6.6 * CM),
                                 gridspec_kw=dict(width_ratios=[1, 1.1], wspace=0.32))
    r = prof["r_m"] * 1e3
    a1.plot(r, prof["T_julia"], color=C_J, lw=2.2, label="HydrogenAdsorption.jl (1D)")
    a1.plot(r, prof["T_A"], color=C_A, label="2D series, model A, $q$")
    a1.plot(r, prof["T_A_qnet"], color=C_A, ls="--",
            label=r"2D series, model A, $q-[\rho\hat c]_{eff}\,d\bar T/dt$")
    a1.plot(r, prof["T_B"], color=C_B, label="2D series, model B, $q$")
    a1.set_xlim(0, TEST13.R * 1e3)
    a1.set_ylim(282, 311)
    a1.set_xlabel("radius $r$ (mm)")
    a1.set_ylabel(r"$T(r, L/2)$ at $t^* = 1042$ s (K)")
    a1.set_title("(a) Test 13, mid-plane at end of charge", fontsize=8, loc="left", color=INK)
    a1.legend(loc="lower left", fontsize=6.3)

    a2.axvspan(ld.LD.min() * 0.9, 2.0, color="#fde7da", lw=0, zorder=0)
    a2.plot(ld.LD, ld.A_ratio_max, color=C_A, marker="o", ms=4, label="model A (imposed wall $T_w$)")
    a2.plot(ld.LD, ld.B_ratio_max, color=C_B, marker="s", ms=4,
            label=r"model B ($\mathrm{Bi}_r = 3.9$, $\mathrm{Bi}_L = U L/k_{eff}$)")
    a2.axvline(TEST13.LD, color=INK2, lw=0.8, ls=":")
    a2.text(TEST13.LD * 1.04, 0.5, "Test 13\n$L/D = 3.85$", color=INK2, fontsize=6.5)
    a2.axvline(2.0, color=INK2, lw=0.8, ls="--")
    r2 = float(ld.loc[np.isclose(ld.LD, 2.0), "A_ratio_max"].iloc[0])
    a2.annotate(f"$L/D \\approx 2$: peak within {100 * (1 - r2):.0f} % of 1D\n(model A)",
                xy=(2.0, r2), xytext=(0.62, 0.62), fontsize=6.5, color=INK,
                arrowprops=dict(arrowstyle="->", color=INK2, lw=0.8))
    a2.text(0.27, 0.95, "end-cap cooling\nlowers the peak", fontsize=6.5, color=C_B, va="top")
    a2.set_xscale("log")
    a2.set_xticks([0.25, 0.5, 1, 2, 3.85, 10], ["0.25", "0.5", "1", "2", "3.85", "10"])
    a2.set_xlim(ld.LD.min() * 0.9, ld.LD.max() * 1.1)
    a2.set_ylim(0, 1.08)
    a2.set_xlabel("aspect ratio $L/D$ (fixed $R$, same $q$)")
    a2.set_ylabel(r"peak rise, 2D / 1D: $\Delta T_{\max,2D}/\Delta T_{\max,1D}$")
    a2.set_title("(b) when does the 2D effect matter?", fontsize=8, loc="left", color=INK)
    a2.legend(loc="lower right", fontsize=6.3)
    mk.save(fig, "main_profile_and_LD_effect")


# --------------------------------------------------------------------------- physical scheme
C_BED, C_PEL, C_WALL, C_BATH = "#f2e4cf", "#b89b72", "#7d7d7d", "#e3eefb"
C_GAS, C_HEAT, C_LOSS = "#2a78d6", "#eb6834", "#c0392b"


def _arrow(ax, p0, p1, color, lw=1.4, ms=9, style="-|>", **kw):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle=style, mutation_scale=ms, color=color,
                                 lw=lw, shrinkA=0, shrinkB=0, **kw))


def _box(ax, x, y, w, h, text, ec, fs=6.6):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.12,rounding_size=0.18",
                                fc="white", ec=ec, lw=0.9))
    ax.text(x + 0.15, y + h - 0.12, text, fontsize=fs, va="top", ha="left", color=INK,
            linespacing=1.45)


def fig_scheme():
    Lb, Rb, tw = 10.0, 2.4, 0.18            # bed length, radius, wall thickness (drawing units)
    lab = dict(fc="white", ec="none", alpha=0.8, boxstyle="round,pad=0.12")
    fig, ax = plt.subplots(figsize=(17 * CM, 12.8 * CM))
    ax.set_xlim(-3.4, 13.6)
    ax.set_ylim(-8.65, 4.1)
    ax.set_aspect("equal")
    ax.axis("off")

    # bath
    ax.add_patch(FancyBboxPatch((-2.0, -3.75), Lb + 4.0, 7.6, boxstyle="round,pad=0,rounding_size=0.5",
                                fc=C_BATH, ec="none", zorder=0))
    ax.text(Lb + 1.85, -3.6, r"bath at $T_\infty$", ha="right", va="bottom", fontsize=7.5,
            color=C_GAS)
    # steel wall and bed
    ax.add_patch(Rectangle((-tw, -Rb - tw), Lb + 2 * tw, 2 * (Rb + tw), fc=C_WALL, ec="none", zorder=1))
    ax.add_patch(Rectangle((0, -Rb), Lb, 2 * Rb, fc=C_BED, ec="none", zorder=2))
    rng = np.random.default_rng(3)
    n = 900
    px, py = rng.uniform(0.1, Lb - 0.1, n), rng.uniform(-Rb + 0.1, Rb - 0.1, n)
    ax.scatter(px, py, s=3.5, color=C_PEL, alpha=0.55, lw=0, zorder=3)
    ax.text(Lb, -Rb - tw - 0.06, "steel wall (thickness $e$, conductivity $k_w$)", ha="right",
            va="top", fontsize=6.3, color=INK2)

    # axis of symmetry and coordinates
    ax.plot([-1.6, Lb + 1.6], [0, 0], color=INK, lw=0.8, ls=(0, (8, 3, 1.5, 3)), zorder=4)
    ax.text(Lb + 1.65, 0.0, "axis of\nsymmetry\n$r = 0$", fontsize=6.3, va="center", color=INK)
    _arrow(ax, (0, 0), (1.4, 0), INK, lw=1.0, ms=7, zorder=6)
    _arrow(ax, (0, 0), (0, 1.15), INK, lw=1.0, ms=7, zorder=6)
    ax.text(1.45, 0.06, "$z$", fontsize=8, va="bottom", zorder=6)
    ax.text(0.1, 1.2, "$r$", fontsize=8, ha="left", zorder=6)

    # inlet (left end cap, on the axis)
    ax.add_patch(Rectangle((-2.9, -0.16), 2.9 - tw, 0.32, fc="#cfd8e3", ec=C_WALL, lw=0.8, zorder=5))
    _arrow(ax, (-3.2, 0.55), (-1.1, 0.55), C_GAS, lw=1.6, ms=10, zorder=6)
    ax.text(-3.25, 0.72, r"H$_2$ inlet: $\dot m$, $T_{H_2}$", fontsize=7, color=C_GAS, va="bottom")
    ax.text(-3.25, -0.36, "pressure $P(t)$,\nuniform in the bed", fontsize=6.3, color=C_GAS, va="top")

    # sources in the bed (upper half)
    ax.text(5.1, 1.6, r"$q = q_{ads} + \varepsilon_b\,dP/dt$", fontsize=8.5, ha="center",
            color=C_HEAT, zorder=7, bbox=dict(fc="white", ec=C_HEAT, lw=0.8, boxstyle="round,pad=0.25"))
    ax.text(5.1, 0.85, "heat of adsorption\n+ compression work", fontsize=6, ha="center",
            va="center", color=C_HEAT, zorder=7, bbox=lab)
    # radial conduction (upward, upper half)
    for z in (2.4, 7.8):
        _arrow(ax, (z, 0.25), (z, Rb - 0.12), C_HEAT, lw=1.1, ms=8, zorder=6)
    ax.text(7.95, 1.95, r"$-k_{eff}\,\partial T/\partial r$", fontsize=6.6, color=C_HEAT,
            va="center", zorder=7, bbox=lab)
    # axial conduction toward the end caps
    _arrow(ax, (1.7, 0.75), (0.15, 0.75), C_HEAT, lw=1.1, ms=8, zorder=6)
    _arrow(ax, (Lb - 1.7, 0.75), (Lb - 0.15, 0.75), C_HEAT, lw=1.1, ms=8, zorder=6)
    ax.text(Lb - 0.95, 0.6, r"$-k_{eff}\,\partial T/\partial z$", fontsize=6.6, color=C_HEAT,
            ha="center", va="top", zorder=7, bbox=lab)

    # heat loss to the bath: lateral wall (U_r) and end caps (U_z)
    for z in (3.2, 5.1, 7.0, 8.9):
        _arrow(ax, (z, Rb + tw), (z, Rb + tw + 0.85), C_LOSS, lw=1.6, ms=10, zorder=6)
    ax.text(-0.3, Rb + 0.5, r"$U_r\,[T(R,z) - T_\infty]$", fontsize=7, color=C_LOSS, va="bottom")
    for y in (1.6, -1.6):
        _arrow(ax, (Lb + tw, y), (Lb + tw + 0.95, y), C_LOSS, lw=1.6, ms=10, zorder=6)
        _arrow(ax, (-tw, y), (-tw - 0.95, y), C_LOSS, lw=1.6, ms=10, zorder=6)
    ax.text(Lb + 0.3, 1.8, r"$U_z\,[T(r,L) - T_\infty]$", fontsize=7, color=C_LOSS, va="bottom")
    ax.text(-1.2, 1.8, "$U_z$", fontsize=7, color=C_LOSS, ha="center", va="bottom")

    # dimensions (lower half)
    _arrow(ax, (0.55, 0.0), (0.55, -Rb), INK, lw=0.8, ms=7, style="<|-|>", zorder=6)
    ax.text(0.67, -1.7, "$R$", fontsize=8, va="center", zorder=6)
    yL = -Rb - tw - 0.65
    for x in (0.0, Lb):                      # extension lines: L is the bed inside the wall
        ax.plot([x, x], [-Rb, yL - 0.12], color=INK, lw=0.5, ls=":", zorder=6)
    _arrow(ax, (0, yL), (Lb, yL), INK, lw=0.8, ms=7, style="<|-|>", zorder=6)
    ax.text(Lb / 2, yL - 0.06, "$L$", fontsize=8, ha="center", va="top")
    ax.text(0.1, yL - 0.08, "$R$, $L$: bed inside the steel wall", fontsize=6, ha="left",
            va="top", color=INK2)
    ax.text(1.0, -2.05, "activated-carbon bed: $k_{eff}$, $[\\rho\\hat{c}]_{eff}$, porosity $\\varepsilon_b$",
            fontsize=6.4, ha="left", va="center", color=INK, zorder=7, bbox=lab)
    # inlet enthalpy: distributed along z in the reference model (not a point source)
    _arrow(ax, (0.25, -0.32), (5.9, -0.32), C_GAS, lw=0.9, ms=7, zorder=6, ls=(0, (4, 2)))
    ax.text(0.8, -0.42, "inlet enthalpy: spread uniformly\n"
            "over $z$ in the reference (not a\n"
            "point source); neglected here (H3)", fontsize=5.9, ha="left", va="top",
            color=C_GAS, zorder=7, bbox=lab)

    # zoom on the pore scale: pellets (adsorbed phase n_a) and gas in the voids (rho_g)
    zc, zr = (6.7, -1.45), 0.3
    ax.add_patch(Circle(zc, zr, fc="none", ec=INK, lw=0.8, zorder=7))
    cz, cr = (8.55, -1.15), 0.95
    ax.add_patch(Circle(cz, cr, fc="white", ec=INK, lw=0.9, zorder=7))
    for sgn in (1, -1):
        ax.plot([zc[0] + zr * 0.7, cz[0] - cr * 0.93], [zc[1] + sgn * zr * 0.7, cz[1] + sgn * cr * 0.35],
                color=INK, lw=0.6, zorder=7)
    for (x, y, s) in [(-0.35, 0.3, 0.38), (0.4, 0.38, 0.33), (0.1, -0.42, 0.4)]:
        ax.add_patch(Circle((cz[0] + x, cz[1] + y), s, fc=C_PEL, ec="#8a6f4b", lw=0.6, zorder=8))
    ax.text(cz[0] + 0.1, cz[1] - 0.42, "$n_a$", fontsize=6.8, ha="center", va="center",
            color="white", zorder=9)
    ax.text(cz[0] - 0.5, cz[1] - 0.42, r"$\rho_g$", fontsize=6.8, ha="center", va="center",
            color=C_GAS, zorder=9)

    # balances
    yb, hb, wb, fs = -4.05, 4.4, 5.35, 6.2
    _box(ax, -3.2, yb - hb, wb, hb,
         r"$\bf{Mass\ balance}$ (not solved here)" "\n"
         r"$P(t)$, $T$ and $n_a$ at $t^*$ come from the" "\n"
         r"reference run; $d\bar n_a/dt$ from the" "\n"
         r"closed form of the course package" "\n"
         r"(dnadt.py); Julia run as cross-check." "\n"
         r"Gas phase $\rho_g$: ideal gas." "\n"
         r"Adsorbed phase $n_a(P,T)$: modified" "\n"
         r"Dubinin–Astakhov, local equilibrium.", C_GAS, fs)
    _box(ax, 2.42, yb - hb, wb, hb,
         r"$\bf{Energy}$ (solved, steady at $t^*$)" "\n"
         r"$k_{eff}\,\nabla^2 T + q = 0$ in the bed" "\n"
         r"$r = 0$: $\partial T/\partial r = 0$ (symmetry)" "\n"
         r"$r = R$: $-k_{eff}\,\partial T/\partial r = U_r\,(T - T_\infty)$" "\n"
         r"$z = 0$: $+k_{eff}\,\partial T/\partial z = U_z\,(T - T_\infty)$" "\n"
         r"$z = L$: $-k_{eff}\,\partial T/\partial z = U_z\,(T - T_\infty)$" "\n"
         r"$U_r = U = [(e/2)/k_w + 1/h]^{-1}$, $U_z = U$" "\n"
         r"Inlet enthalpy: spread over $z$ in the" "\n"
         r"reference, neglected here (H3)." "\n"
         r"Model A: $T = T_w$ on all walls.", C_HEAT, fs)
    _box(ax, 8.04, yb - hb, wb, hb,
         r"$\bf{Momentum}$ (not solved)" "\n"
         r"$P(t)$ uniform in the bed: the pressure" "\n"
         r"drop and the gas velocity field are" "\n"
         r"neglected (no $\mathbf{v}\cdot\nabla T$ term)." "\n"
         r"Inherited from the reference model" "\n"
         r"(Conradie et al.).", INK2, fs)
    fig.savefig(FIG / "physical_scheme.svg", metadata={"Date": None})
    mk.save(fig, "physical_scheme")


def main():
    FIG.mkdir(exist_ok=True)
    fig_main()
    fig_scheme()


if __name__ == "__main__":
    main()
