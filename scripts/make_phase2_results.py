"""Phase 2: loading-dependent heat of adsorption (model B, Test 13).

Run from the project root:  python scripts/make_phase2_results.py

Writes results/phase2_variable_dH_prof.csv (one row, rate of the professor's closed form,
``ndot_bar(source="prof")``, the default provider), results/phase2_variable_dH.csv (same
calculation with the rate from the Julia run, cross-check) and the check plot
figures/phase2_dH_radial.png (Julia rate). shift_pct is the centre-temperature shift relative
to the centre rise above the bath with the uniform source, 100 (T_var - T_uni)/(T_uni - T_inf).
q_variation_pct = 100 (q_axis/q_wall - 1).
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
from analytical2d import ndot, source  # noqa: E402
from analytical2d.params import TEST13 as P  # noqa: E402
import make_phase1_results as mk  # noqa: E402  (shared style)
from make_phase1_results import CM, WIDTH, C_A, C_B, INK2, plt  # noqa: E402

RES, FIG = ROOT / "results", ROOT / "figures"


def compute(provider="julia"):
    d = ndot.ndot_bar(provider, details=True)
    r = source.solve_variable_dH(d["ndot"], d["P_star"], d["Pdot"], d["na_bar"], P)
    Tu, Tv = float(r.T_uniform(0.0, 0.5)), float(r.T(0.0, 0.5))
    row = dict(ndot_mol_per_kg_s=d["ndot"], ndot_spread_pct=d["ndot_spread_pct"],
               Pdot_Pa_per_s=d["Pdot"], iterations=r.iterations,
               T_centre_uniform_K=Tu, T_centre_variable_K=Tv, shift_K=Tv - Tu,
               shift_pct=100 * (Tv - Tu) / (Tu - P.T_inf),
               dH_axis_J_per_mol=r.dH[0], dH_wall_J_per_mol=r.dH[-1],
               q_axis_W_m3=r.q[0], q_wall_W_m3=r.q[-1],
               q_variation_pct=100 * (r.q[0] / r.q[-1] - 1))
    return d, r, row


def plot(r):
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(WIDTH, 6.0 * CM))
    a1.plot(r.xi, r.dH / r.dH[-1], color=C_A, label=r"$\Delta H(\xi)/\Delta H(1)$")
    a1.plot(r.xi, r.q / r.q[-1], color=C_B, label=r"$q(\xi)/q(1)$")
    a1.axhline(1.0, color=INK2, lw=0.8)
    a1.set_xlabel(r"$\xi = r/R$")
    a1.set_ylabel("ratio to wall value")
    a1.set_xlim(0, 1)
    a1.legend(loc="upper right")
    xi = np.linspace(0, 1, 201)
    a2.plot(xi * P.R * 1e3, r.T_uniform(xi, 0.5), color=INK2, label="uniform source")
    a2.plot(xi * P.R * 1e3, r.T(xi, 0.5), color=C_B, ls="--", label=r"variable $\Delta H(n_a)$")
    a2.set_xlabel("$r$ (mm)")
    a2.set_ylabel(r"$T(r, L/2)$ (K), model B")
    a2.set_xlim(0, P.R * 1e3)
    a2.legend(loc="upper right")
    if mk.SAVE:
        fig.savefig(FIG / "phase2_dH_radial.png", dpi=200)   # check plot, PNG by request
    if mk.SHOW:
        mk.show(fig)
    plt.close(fig)


def main():
    d, r, row = compute("julia")
    pd.DataFrame([row]).to_csv(RES / "phase2_variable_dH.csv", index=False)
    plot(r)
    dp, rp, rowp = compute("prof")
    rowp = dict(provider="prof (dnadt.py closed form at the reference state at t*)", **rowp)
    pd.DataFrame([rowp]).to_csv(RES / "phase2_variable_dH_prof.csv", index=False)
    print("prof provider:")
    print(pd.Series(rowp).to_string())
    print("t* =", d["t_star"], "s; n_a bar =", round(d["na_bar"], 4), "mol/kg; P* =", d["P_star"])
    print("ndot stencils (k = 1, 3, 5):", d["ndot_stencils"], "spread %.2f %%" % d["ndot_spread_pct"])
    print("Pdot stencils (k = 1, 3, 5):", d["Pdot_stencils"], "spread %.2f %%" % d["Pdot_spread_pct"])
    print("updates (K):", r.updates)
    print(pd.Series(row).to_string())


if __name__ == "__main__":
    main()
