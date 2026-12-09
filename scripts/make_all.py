"""Regenerate every result table (results/*.csv) and figure (figures/) in one go.

Run from the project root:  python scripts/make_all.py
Order: phase 1 (series, FD, Julia comparison, sensitivity), phase 1b (H3/accumulation,
transient validation, cost, truck example), phase 2 (variable dH, both rate providers), the professor's rate against the
Julia run, delivery checks
(stored-hydrogen metric, grid refinement, source time scale, single tube) and the README
figures (main figure, physical scheme). Note: the timings in
results/computational_cost.csv change slightly at every run.
"""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import make_phase1_results  # noqa: E402
import make_phase1b_results  # noqa: E402
import make_phase2_results  # noqa: E402
import make_prof_results  # noqa: E402
import make_checks_results  # noqa: E402
import make_readme_figures  # noqa: E402

if __name__ == "__main__":
    make_phase1_results.main()
    make_phase1b_results.main([])
    make_phase2_results.main()
    make_prof_results.main()
    make_checks_results.main()
    make_readme_figures.main()
