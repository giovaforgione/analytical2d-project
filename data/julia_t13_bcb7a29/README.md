# Reference outputs of HydrogenAdsorption.jl (Test 13)

Read-only copy of the output files used by `analytical2d/reference.py`, so the repository
is self-contained. Source: `Kieraan-HydrogenAdsorption.jl-bcb7a29/outputs/` (the Julia code
was not modified). Files are byte-identical to the originals; `tests/test_reference.py`
checks this when the original folder is present next to this repository.

| File | Content |
| --- | --- |
| `charge_temperature_profiles.csv` | T(r, t) during charge (`Radius_m`, `t_<time>s`) |
| `charge_timeseries_data.csv` | P, mean density, steel wall temperature vs time |
| `charge_mass_profiles.csv` | gas / adsorbed / total H2 mass vs time |
| `extra/t13_base/summary.csv` | 1-s dense output of the cycle (charge, dormant, discharge) |
| `extra/t13_base/meta.txt` | grid (601 radial nodes) and solve times per stage |

`extra/t13_base/` was written by `extra_runs2.jl` (with `cycle_runner.jl`) of the Julia
repository; copies of both scripts and how to rerun them: `scripts/julia/README.md`.

To read another set of outputs, set `JULIA_OUTPUTS` to that folder.
