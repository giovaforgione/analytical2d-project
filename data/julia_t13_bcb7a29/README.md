# Reference outputs of HydrogenAdsorption.jl (Test 13)

Read-only copy of the output files used by `analytical2d/reference.py` and
`analytical2d/ndot.py`, so the repository is self-contained. Source folder:
`../Kieraan-HydrogenAdsorption.jl-bcb7a29/outputs/`. The copies are byte-identical to the
originals; `tests/test_reference.py` checks this when the original folder is present next to
this repository.

| File | Content |
| --- | --- |
| `charge_temperature_profiles.csv` | T(r, t) during charge (`Radius_m`, `t_<time>s`) |
| `charge_timeseries_data.csv` | P, mean density, steel wall temperature vs time |
| `charge_mass_profiles.csv` | gas / adsorbed / total H2 mass vs time |
| `extra/t13_base/summary.csv` | 1-s dense output of the cycle (charge, dormant, discharge) |
| `extra/t13_base/meta.txt` | grid (601 radial nodes) and solve times per stage |

To read another set of outputs, set `JULIA_OUTPUTS` to that folder.

## Provenance of `extra/t13_base` (reference run)

**Script.** `extra_runs2.jl` of the Julia package, which calls `run_cycle(13)` from
`cycle_runner.jl`. Both are copied unmodified to `scripts/julia/`; their original paths are
`../Kieraan-HydrogenAdsorption.jl-bcb7a29/extra_runs2.jl` and `.../cycle_runner.jl`.

**Evidence that this script produced the files:**
- `meta.txt` reads `tag=t13_base test=13 n_r=601 dr=7.816666666666666e-5 base` /
  `timing_s=...`, which is exactly the format written by `extra_runs2.jl` (the trailing word
  `base` appears only in that script).
- The package changelog (`CHANGES_R2.md`) names `outputs/extra/t13_base` as the
  "1-s output of `extra_runs2.jl`".
- No other file in the package or in this repository's git history writes `extra/t13_base`.

**Command (recorded).** Run on 2026-11-07 in `Kieraan-HydrogenAdsorption.jl-bcb7a29/`, with
the environment variable `GKSwstype=100` (headless plotting) set:

    julia --project=. -e "using Pkg; Pkg.instantiate()"     # 10 min 13 s, first run
    julia --project=. extra_runs2.jl                        # 2 min 06 s, finished 19:02

The console output was saved to `outputs_mine/run_extra_runs2.log` in the package folder
(outside this repository); it contains the line `t13_base done: [31.8, 13.0, 15.2] s`, the same solve
times as `meta.txt`. `outputs/` did not exist before this run, so no earlier file was
overwritten.

**Julia version.** 1.13.3. This is the `julia_version` in the package's `Manifest.toml`
(file timestamp 2026-11-07 18:49), and `julia --version` on this machine also gives 1.13.3.

**Package version.** Folder `Kieraan-HydrogenAdsorption.jl-bcb7a29`, i.e. commit
`bcb7a29e86ce485c74f89da377ba79905407bff9` (2026-09-15) of
https://github.com/Kieraan/HydrogenAdsorption.jl.

**Parameters.** `run_cycle(13)` is called with no keyword arguments, so all defaults of
`build_parameters` and `run_cycle` apply and nothing is overridden:
- geometry: r_i = 0.0469 m, L = V/(π r_i²) = 0.361 m, V = 2.4946e-3 m³;
- grid: dr_factor = 1, giving 601 radial nodes;
- wall and bath: U = 36 W/(m²K), T_bath = 282.5 K; steel wall c = 468 J/(kg K), m = 3.714 kg, k = 13 W/(m K);
- initial state: T₀ = 281.0 K, Pᵢ = 0.033 MPa;
- stages: charge 0–1042 s at ṁ = 2.023e-5 kg/s and T_H2 = 297.6 K, dormant 1042–3189 s, discharge 3189–4131 s at −2.184e-5 kg/s;
- solver: IDA (dense LAPACK), reltol = 1e-3, abstol = 1e-6; output sampled every 1 s.

**Dates.** File timestamps of `extra/t13_base/summary.csv` and `meta.txt`:
2026-11-07 19:01:50 (local time), consistent with the recorded run above.
The three `charge_*.csv` files have file timestamps of 2026-11-16 16:07. They are written by
`finite_model_xiao.jl` of the same package (`CSV.write("outputs/charge_...csv")`), which is
not copied here; that run was `julia --project=. finite_model_xiao.jl` (with `GKSwstype=100`),
63 s, log `outputs_mine/run_finite_model_xiao_2.log` in the package folder.

**SHA-256** (`Get-FileHash -Algorithm SHA256`):

```
2ccb15605a9b1a5e7fba903675841b7c497d7b399886d0f77c74502eabea9543  extra/t13_base/summary.csv
43368f4d7e18a91c6d6e6e4c980b0307dffdb6f1e3835398460c7b8ea298cfd8  extra/t13_base/meta.txt
bba7ee1b99afec7f76b3dd5fac0efcfee457e8a0929b0e287d9c22fa01099352  charge_temperature_profiles.csv
ea94d5ca91283c7c2f03dac5b3a059733efd98fe3def7871cb37b2e64087016d  charge_timeseries_data.csv
45770207cbb0757e42ef99e79bc92a3b593fed8e83724e3e99343fb5abace627  charge_mass_profiles.csv
cbfdf52fbcc663f3b19f4f0555c35ab914d2eb600b2e8e0aa66c0f007366a8c7  ../../scripts/julia/cycle_runner.jl
8c6c8f4ff1bc3c2c60834c45750106ee0e18eee55c7576d1f70b6bd951c75b43  ../../scripts/julia/extra_runs2.jl
```

**Is the Julia package code unchanged?** The folder is a plain download, not a git checkout
(`git status` there gives `fatal: not a git repository`), so it cannot be verified from
inside the repo. It was checked externally on 2026-12-02 by cloning the upstream repository
at commit `bcb7a29` and comparing all files except `outputs/` and `outputs_mine/`
(`diff -rq --strip-trailing-cr`). The only difference was
`Only in Kieraan-HydrogenAdsorption.jl-bcb7a29: Manifest.toml`, which is generated by
`Pkg.instantiate` and ignored upstream (`.gitignore`). Without `--strip-trailing-cr`, 62 files
differ only in line endings (CRLF vs LF). This shows the source code is the same as upstream
today. It does not prove the code was in this state when the run was made on 2026-11-07.
