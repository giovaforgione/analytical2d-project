"""Regenerate every result table (results/*.csv) and figure (figures/) in one go.

Run from the project root:  python scripts/make_all.py
Order: phase 1 (series, FD, Julia comparison, sensitivity), phase 1b (H3/accumulation,
transient validation, cost, truck example), phase 2 (variable dH). Note: the timings in
results/computational_cost.csv change slightly at every run.
"""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import make_phase1_results  # noqa: E402
import make_phase1b_results  # noqa: E402
import make_phase2_results  # noqa: E402

if __name__ == "__main__":
    make_phase1_results.main()
    make_phase1b_results.main([])
    make_phase2_results.main()
