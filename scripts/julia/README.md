# Julia scripts that produced `data/julia_t13_bcb7a29/extra/t13_base/`

Verbatim copies (byte-identical) of two scripts of
[HydrogenAdsorption.jl](https://github.com/Kieraan/HydrogenAdsorption.jl) at commit
`bcb7a29e86ce485c74f89da377ba79905407bff9` (AGPL-3.0, see the LICENSE of that repository).
They are part of the upstream repository, not written for this project; they are kept here
only to document how the reference data were generated. Do not edit them.

- `cycle_runner.jl`: `run_cycle(test)` builds the Test 13 parameters (601 radial nodes,
  R = 0.0469 m, L = V/(pi R^2) = 0.361 m, U = 36 W/(m2 K), T_bath = 282.5 K, T0 = 281 K),
  solves charge (0-1042 s), dormant and discharge with IDA (reltol 1e-3, abstol 1e-6) on the
  package residual `MDA_adsorption!`, and samples every 1 s: P, mean density, steel wall T,
  T at centre / mid / edge, cylindrical means of T, n_a and dH. The solve time of each stage
  (`@elapsed`) is returned in `timing`.
- `extra_runs2.jl`: runs `run_cycle(13)` and `run_cycle(20)` and writes
  `outputs/extra/<tag>/summary.csv` (the 1-s table) and `meta.txt`
  (`n_r`, `dr`, `timing_s` = charge, dormant, discharge solve times in s).

To regenerate (from the root of the Julia repository, with its environment instantiated):

```
julia --project=. extra_runs2.jl
```

then copy `outputs/extra/t13_base/{summary.csv,meta.txt}` to `data/julia_t13_bcb7a29/extra/t13_base/`.
The local files are dated 7 Nov 2026 19:01 (t13_base) and 19:02 (t20_base, not used here).
