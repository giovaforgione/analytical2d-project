"""Generate the phase-1b numbers (results/*.csv) and figures (figures/*.pdf).

Run from the project root:
    python scripts/make_phase1b_results.py            # all tasks
    python scripts/make_phase1b_results.py 1 2        # selected tasks
"""
from pathlib import Path
import sys

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
from analytical2d import study  # noqa: E402
from analytical2d.params import TEST13  # noqa: E402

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


TASKS = {"1": task1}


def main(argv):
    RES.mkdir(exist_ok=True)
    FIG.mkdir(exist_ok=True)
    for k in (argv or list(TASKS)):
        print(f"--- task {k}")
        TASKS[k]()


if __name__ == "__main__":
    main(sys.argv[1:])
