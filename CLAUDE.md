# CLAUDE.md – Project 24: 2D analytical model for H₂ adsorption tanks

Course IIQ3843 (PUC Chile), Giovanni Forgione. Delivery: Wednesday 9 December 2026, 17:30, as
the link to this repository (Markdown documents, no PDF report).

## What this file is

This is the instruction sheet I give to Claude Code when it works on this repository. Claude
reads it at the start of every session, so it holds the rules, the current state and the
numbers it must not lose. I also keep it as the record of **which parts of the project Claude
did and which I did**, so that whoever reviews the repository can see it without digging
through commit messages.

How I worked: I decided what to do and in what order, gave Claude one task at a time, checked
what came back (numbers, plots, diffs) and asked for corrections. Claude wrote the code, ran
it, and wrote first drafts of the documents. Nothing was committed without me looking at it.

The sections marked *(working reference)* further down are very specific (equations, run
settings, reference values). Those were written with Claude in a separate chat while we set up
the code, and I keep them because Claude needs them to stay consistent from one session to the
next.

## Who did what

| | Me | Claude Code |
|---|---|---|
| Physical model, hypotheses H1–H4, 2D derivation (`docs/model_2D_derivation.tex`) | ✔ | tests of the limiting cases |
| Choice of the base case (Test 13 of Conradie et al.) and of the checks to run | ✔ | – |
| Python package `analytical2d/`, tests, `scripts/` | review | ✔ wrote and ran it |
| Running the Julia base code `HydrogenAdsorption.jl` (unmodified) and exporting its outputs | asked for it, checked against the paper | ✔ ran it (see the history below) |
| Tables in `results/`, figures in `figures/` | chose what goes in the report | ✔ generated |
| `notebooks/results.ipynb` | asked for it, use it to check the text | ✔ built and executed |
| `README.md`, `model.md`, `numerical_methods.md`, `results.md` | rewrite and correct them | ✔ first drafts |
| Decisions (e.g. which adsorption-rate provider is the default) | ✔ | laid out the options with numbers |
| AI-use statement | ✔ (I write it; Claude does not) | – |
| Commits and pushes | ✔ (only me) | – |

## My rules for Claude (always apply)

- **Do not touch `HydrogenAdsorption.jl`.** Not the sources, not the scripts, not
  `Project.toml`. If something in it does not run, stop and tell me the exact error instead of
  patching it. Only its output CSVs are used, and they are bundled read-only in
  `data/julia_t13_bcb7a29/`.
- **No commits, no pushes, no deletions** unless I say so in that moment. Back up before
  overwriting anything that is not yours.
- **Ask me before installing anything** outside the project (other Python or Julia versions,
  packages in my global Python).
- **Every number that goes into a document must come from a script or a test in this repo.**
  If a number in the text does not match the CSV, tell me; do not round it to make it fit.
- Long runs (Julia precompilation, full regenerations) go in the background with a log; do not
  let them time out silently.
- Talk to me in Italian; everything in the repository is in English.
- Keep `pytest` green (123 tests). Run it after any change to `analytical2d/` or `tests/`.
- The extra files you create outside this repo (in the Julia folder) go to `outputs_mine/`,
  never mixed with the authors' files.
- Do not write an AI-use statement anywhere: I write it.

## Status – 9 December 2026

- Code complete and verified: **123 tests pass** (`pytest`, about 11 s).
- Phases 1, 1b and 2 and the delivery checks are done (details in *Key results* below).
- Adsorption-rate provider: the default is **"prof"** (closed form `third_party/dnadt/dnadt.py`,
  unmodified); "julia" (rate differentiated from the reference run) is kept as a cross-check.
  I took this decision after seeing both rows of Table 3 in `results.md`.
- Documents drafted: `README.md`, `model.md`, `numerical_methods.md`, `results.md`. I am
  rewriting them myself, using the notebook as the source of the numbers.
- Known mismatch to fix in the text: τ₁ for Bi_r = 3.9 is **381 s** (`source_time_scale.csv`:
  381.48 s), not 382 s (`model.md` line 64, `results.md` Section 5).
- Acknowledgement, required wherever the equations of `dnadt.py` are reused: they were derived
  in the IPre projects of M. I. Pérez (2025) and M. Torres (2025), supervised by F. Huerta, PUC
  Chile (`third_party/dnadt/NOTICE.md`). The rest of the course package
  (`Forgione_dNadt_package/`) stays local, excluded in `.git/info/exclude`.

## History of the work done with Claude

Schematic, in order. "Asked" is what I asked for; "Done" is what Claude delivered and where it is.

**7 Nov – Reproduce the base case (Julia, `../Kieraan-HydrogenAdsorption.jl-bcb7a29/`).**
- Asked: reproduce Test 13, charge stage 0–1042 s, exactly as the authors document it, without
  modifying anything, and export T and P time series to compare with my model; sanity table
  against the paper.
- Done: `Pkg.instantiate()` (10 min; the Zenodo archive has no `Manifest.toml`, so package
  versions were resolved fresh: Julia 1.13.3, DifferentialEquations 7.17.0, Sundials 4.28.0);
  `julia --project=. finite_model_xiao.jl` (62 s) and `julia --project=. extra_runs2.jl`
  (2 min; Test 13 charge solve 31.8 s), which wrote `outputs/extra/t13_base/` (1-s dense output,
  the reference run used here). Extracted `outputs_mine/test13_reference.csv`. Sanity check
  against the paper: peak centre temperature 306.45 K (paper ≈ 306.4), ΔP 9.236 MPa (≈ 9.24),
  energy terms over charge 31.5 / 1.0 / 11.3 kJ (same as Table 4 of the paper). Logs of every
  command are in `outputs_mine/` of the Julia folder.
- Found: the code's "half-radius" temperature is node 300, 0.08 mm off r_i/2 (0.03 K); the
  summary column `T_wall` is the steel wall, not the bed at r_i. The only change to the Julia
  folder was creating the empty `outputs/` folders that the scripts write into.

**16 Nov – Radial profiles for the presentation.**
- Asked: rerun the Test 13 charge without changing any parameter, run the authors'
  `graphs.ipynb` to regenerate the radial-profile figure, then a separate script for a slide
  (one panel, 6 curves near 0, 100, 250, 500, 800, 1042 s, axis in cm).
- Done: rerun (63 s, same results); `graphs.ipynb` executed to a copy, which produced
  `outputs/charge_radial_profiles_subplots.svg`; pandas installed in my Python 3.13 after asking
  me. Slide figure: `outputs_mine/plot_slide_temperature_profiles.py`. The solver saves only 53
  times, so the curves are at the nearest saved times (0, 100, 239, 483, 832, 1042 s) and the
  legend shows the real times.

**21 Nov – Phase 1 and 1b (this repository).**
- Asked: implement the 2D model I derived (models A and B as single Fourier–Bessel series),
  verify it, compare it with the Julia run, then four tasks: inlet-enthalpy term and
  accumulation correction (Task 1), transient 2D solver to test the pseudo-steady hypothesis H1
  (Task 2), computational cost (Task 3), truck-scale example (Task 4).
- Done: package `analytical2d/`, finite-volume verification, `results/` tables, figures 1–9,
  Julia outputs bundled in `data/` with their provenance.

**2 Dec – Phase 2.**
- Asked: loading-dependent heat of adsorption in model B (semi-analytical source).
- Done: `source.py` (fixed-point iteration, converges in 2 iterations), `ndot.py` with the rate
  taken from the Julia run, tests (constant-ΔH limit, convergence, finite-volume cross-check).

**3–4 Dec – Delivery checks and documents.**
- Asked: use the professor's closed-form `dn_a/dt` as a second rate provider and compare it
  with the Julia run; stored-hydrogen metric, grid refinement, time scale of the source,
  single-tube check, main figure and physical scheme; repository reorganised around
  `make_all.py`; drafts of the four Markdown documents.
- Done: `third_party/dnadt/dnadt.py` copied unmodified with its notice, provider "prof" in
  `ndot.py`, `make_prof_results.py` (Fig. 6 of `results.md`); `performance.py`,
  `make_checks_results.py`, `make_readme_figures.py`, figures 10–11; the Markdown drafts.

**9 Dec – Final review.**
- Asked: is `notebooks/results.ipynb` up to date, and is the `dn_a/dt` part there? Then: rebuild
  it so that the professor can read it next to the text files, and so that I can use it to
  rewrite them. Then: check my conclusion bullets against the data. Then: this file.
- Done: the old notebook (3 Dec) ran without errors but showed three outdated figures and had no
  `dn_a/dt` part and no Sections 6–7. Rebuilt it: 36 cells, same sections and figure/table
  numbers as `results.md`, every table read from `results/`, figures are the committed PNGs,
  derived numbers printed under each table; it writes nothing (hashes of `figures/`,
  `results/`, `data/` identical before and after). Conclusions: two corrections (model B's
  3.15 K is 1.8 K of wall plus the same centre-to-wall error as model A, not all steel-wall
  inertia; the "independent source" uses the reference-run parameters, so "no data" was too
  strong).

## Reproduce

    pip install -r requirements.txt
    pytest                                   # 123 tests
    python scripts/make_all.py               # all results/*.csv and figures/*

`make_all.py` runs `make_phase1_results.py`, `make_phase1b_results.py`,
`make_phase2_results.py`, `make_prof_results.py`, `make_checks_results.py` and
`make_readme_figures.py`; each can also be run alone. Regenerating gives byte-identical files
except `results/computational_cost.csv` (timings vary; the committed values are the reference
ones: restore it with `git checkout` unless the timings are meant to change).

`notebooks/results.ipynb` is the numerical companion of `results.md`: same sections (2–7) and
figure/table numbers, plus appendices for verification and computational cost. It only reads
`results/` and `figures/`, needs only pandas and IPython, and writes nothing. Re-execute it after
`make_all.py`: `python -m nbconvert --to notebook --execute --inplace notebooks/results.ipynb`.

## Where each result is written up

| Document | Content | Main sources |
| --- | --- | --- |
| `README.md` | summary, main figure, conclusions, how to reproduce | `h3_accumulation_table.csv`, `LD_sensitivity.csv` |
| `model.md` | system, scheme, hypotheses H1–H4, equations, Test 13 parameters | `source_time_scale.csv`, `julia_state_at_tstar.csv` |
| `numerical_methods.md` | base code, series, stable evaluation, solvers, verification, cost | `verification_series_vs_fd.csv`, `fv_grid_refinement.csv`, `computational_cost.csv` |
| `results.md` | comparison with Julia, 2D effect, H1 check, variable ΔH and `dn_a/dt`, stored H₂, tubes and truck scale | all other `results/*.csv` |
| `notebooks/results.ipynb` | every table and figure of `results.md`, in the same order | `results/`, `figures/` |

## Repository layout

```
analytical2d/          python package
  params.py            Test 13 parameters (dataclass) and derived numbers (keff, U, Bi, Pi, ...)
  isotherm.py          modified Dubinin–Astakhov n_a(P,T), ΔH(n_a)
  eigen.py             radial eigenvalues μ_n (Dirichlet: J0=0; Robin: μJ1 = Bi_r J0), norms N_n
  series.py            Θ(ξ,η), field T(r,z), ΔT_max, means, stable Φ_n, optional H3 term (Π)
  fd.py                finite-volume solver of the same steady problem (verification)
  transient.py         transient 2D finite-volume solver, Crank–Nicolson (validation of H1)
  ndot.py              bed-average adsorption rate ṅ̄_a(t*): providers "prof" (default) and "julia"
  source.py            phase 2: radial source q(ξ) with ΔH(n_a) + fixed-point iteration
  reference.py         read Julia CSVs: t*, T_w = T(R,t*), sources, histories, run times
  performance.py       stored-hydrogen metric n̄_a = (1/V)∫ n_a(P*,T) dV (Gauss-Legendre)
  study.py             result tables (phase 1, 1b, delivery checks, professor's rate)
third_party/dnadt/     dnadt.py (professor's package, unmodified) + NOTICE.md
tests/                 pytest (123): limits, FD agreement, energy balance, known values, providers
scripts/               make_all.py and the six make_*.py scripts; julia/ = verbatim copies of the
                       Julia scripts that produced the reference run
notebooks/results.ipynb  numerical companion of results.md (read-only view)
results/               CSV tables cited by the documents
figures/               PDF + PNG of every figure, physical_scheme.svg, phase2_dH_radial.png
data/julia_t13_bcb7a29/  bundled Julia reference outputs (read-only) + provenance README
docs/                  model_2D_derivation.tex (main.tex and FIGURES.md are local only)
prototypes/            early verification scripts (reference only)
```

Do not commit `docs/main.tex`, `docs/FIGURES.md` or `docs/main.before-review.tex` (in `.gitignore`).

---

*The sections below are the working reference (written with Claude in a separate chat). They are
the values and equations Claude must keep consistent with the code.*

## Technical constraints *(working reference)*

- Python 3.11+ with numpy, scipy (`scipy.special`), pandas, matplotlib, pytest. No other
  dependencies.
- Julia outputs: `reference.py` reads `data/julia_t13_bcb7a29/` by default (override with the
  `JULIA_OUTPUTS` environment variable). Never edit the files in `data/`: they are byte-identical
  copies of `../Kieraan-HydrogenAdsorption.jl-bcb7a29/outputs/` and a test compares them when
  that folder is present. If the Julia run changes, re-copy them.
- Adiabatic limit, one definition everywhere: ΔT_ad = (1/[ρĉ]eff) ∫0^t* q dt + (T0 − T∞) with
  the Julia source history = 62.3 K (`study.adiabatic_rise`). The constant-source value
  q(t*) t*/[ρc]eff = 54.4 K is not used.

## Key results (Test 13, t* = 1042 s, mid-plane) *(working reference)*

Inputs measured from the Julia run: T(0) = 306.45 K, T(R) = 289.85 K, T(0) − T(R) = 16.60 K
(16.64 K vs the steel wall), dP/dt(t*) = 9.93 kPa/s → q_comp = 4.87 kW/m³,
q_ads = 9.17 kW/m³ (same from n̄_a and from m_ads), q = 14.03 kW/m³.
Full state (`results/julia_state_at_tstar.csv`): T_steel = 289.805 K, T̄ = 298.252 K,
P* = 9.2686 MPa (dP/dt above the linear-ramp 4.35 kW/m³), n̄_a = 8.975 mol/kg,
dn̄_a/dt = 7.82e-3 mol/(kg s), ΔH̄ = 4439 J/mol, [ρc]eff dT̄/dt = 0.44 kW/m³ →
q_net = q − [ρc]eff dT̄/dt = 13.60 kW/m³; inlet enthalpy at T̄: −0.08 kW/m³.
t* and the time derivatives come from the 1-s dense output `extra/t13_base/summary.csv`.

| Case (`h3_accumulation_table.csv`) | T(0) [K] | T(0) − T(R) [K] | vs Julia |
| --- | --- | --- | --- |
| HydrogenAdsorption.jl | 306.45 | 16.60 | – |
| Model A, q | 307.78 | 17.93 | +8.0 % |
| Model A, q − accumulation | 307.22 | 17.37 | +4.7 % |
| Model A, q, H3 | 306.99 | 17.14 | +3.3 % |
| Model A, q − accumulation, H3 | 306.49 | 16.64 | +0.3 % |
| Model B (Bi_r 3.9, Bi_L 30), q | 309.60 | 17.91 | +7.9 % |
| Model B, q − accumulation, H3 | 307.69 | 16.44 | −0.9 % |

H3 closed form (model A, infinite cylinder): 17.14 / 16.64 K with T_w = T(R,t*), 17.15 / 16.65 K
with T_steel. Π = 0.609. Model B wall at steady state 291.7 K vs 289.9 K in Julia (no steel inertia).

**Transient solver (H1).**
- Check 1, transient 1D vs Julia at t*: T(0) 309.93 K vs 306.45 K, T(R) 291.80 K vs 289.85 K. With H3: 309.00 / 291.68 K. The cause is steel inertia, which Julia has.
- Check 2, pseudo-steady error on ΔT at t* (`pseudo_steady_error_vs_LD.csv`):

| L/D | A, q | A, q − acc. | B, q | B, q − acc. |
| --- | --- | --- | --- | --- |
| 0.5 | +3.1 % | −0.4 % | −4.5 % | −1.3 % |
| 1 | +2.8 % | −0.5 % | −4.7 % | −1.2 % |
| 3.85 | +3.6 % | +0.1 % | −1.2 % | +0.7 % |

  Error on T(0,L/2) < 1 K. Model B in Check 2 uses the same U on the end caps (Bi_L = U L/keff, 30 at L/D 3.85).
- Conservation: round-off (~1e-14). Grid order 2.0 (Δ 4e-4 K from 50×100 to 100×200); dt = 1 s error ~3e-5 K.
- The source q_ads(t) comes from the 1-s dense output, because the mass file has only 55 samples.

**Computational cost (`computational_cost.csv`, committed values):**
- Series A/B: 1.4–3.6 ms. Steady FD (200×400): 0.24 s.
- Transient 2D (50×100, 1042 steps): 0.46 s.
- Julia: 31.85 s (charge stage, IDA, 601 nodes) and 60 s (full cycle). Literature: ≈ 48 s per cycle.

**Truck scale (indicative):**
- A single vessel (V = 0.1–0.5 m³, L/D 0.5–6) gives a pseudo-steady ΔT_max of 160–1500 K. That is above the adiabatic limit of 62.3 K, so H1 is not valid (Fo ≪ 1); these are not predicted temperatures.
- The radius that keeps ΔT_max ≤ 20 / 40 K is 3.6–4.9 / 5.4–6.9 cm, which means a bundle of tubes.

**Phase 2 (variable ΔH, model B; `phase2_variable_dH_prof.csv` default, `phase2_variable_dH.csv` cross-check):**
- Rate ṅ̄_a at t*: 7.910e-3 mol/(kg s) from `dnadt.py` (default) and 7.823e-3 from the Julia run
  (backward stencils 1/3/5, spread 0.27 %); the closed form is 1.1 % higher. dP/dt* = 9938 Pa/s.
- Converges in 2 iterations. ΔH axis/wall 4485/4400 J/mol (+1.9 %); q varies by about 1.3 %.
- T(0,½): 309.80 → 309.87 K (+0.076 K, 0.28 %) with the default; 309.60 → 309.67 K (+0.073 K) with the Julia rate.
- Closed form at the Julia state reproduces the Julia rate within 0.6–1.1 % (110–1042 s); the 0-D
  trajectory with reference parameters gives the source within 0.2 % (`ndot_prof_vs_julia.csv`).

## Model (dimensionless) *(working reference)*

ξ = r/R, η = z/L, ε = R/L, Θ = keff (T − T_ref)/(q_ref R²), s(ξ) = q/q_ref.

    (1/ξ) ∂ξ(ξ ∂ξΘ) + ε² ∂ηηΘ = −s(ξ)
    ∂ξΘ(0,η)=0,  ∂ξΘ(1,η) = −Bi_r Θ(1,η),  ∂ηΘ(ξ,0) = Bi_L Θ(ξ,0),  ∂ηΘ(ξ,1) = −Bi_L Θ(ξ,1)
    Bi_r = U R/keff,  Bi_L = U_z L/keff

**Model B (general, Robin + radial source):**

    Θ(ξ,η) = Σ_n (ŝ_n/μ_n²) Φ_n(η) J0(μ_n ξ)
    μ_n J1(μ_n) = Bi_r J0(μ_n)
    N_n = ½[J0²(μ_n) + J1²(μ_n)]
    ŝ_n = (1/N_n) ∫0^1 ξ s(ξ) J0(μ_n ξ) dξ        (uniform s: ŝ_n = 2J1/(μ_n (J0²+J1²)))
    a_n = μ_n/ε = μ_n L/R
    Φ_n(η) = 1 − Bi_L cosh(a_n(η−½)) / (a_n sinh(a_n/2) + Bi_L cosh(a_n/2))
    Φ̄_n (axial mean) = 1 − 2 Bi_L sinh(a_n/2) / (a_n (a_n sinh(a_n/2) + Bi_L cosh(a_n/2)))

**Model A (imposed wall temperature T_w, uniform source):** Bi_r, Bi_L → ∞:

    T(r,z) = T_w + (q R²/keff) Σ_n 2/(μ_n³ J1(μ_n)) [1 − cosh(μ_n(z−L/2)/R)/cosh(μ_n L/(2R))] J0(μ_n r/R),
    with J0(μ_n) = 0.

**Stable evaluation (mandatory, cosh/sinh overflow for large a_n):** with x = η − ½,
E = e^{−a}, D = a(1−E) + Bi_L(1+E):

    cosh(a x)/cosh(a/2) = [e^{a(|x|−½)} + e^{−a(|x|+½)}] / (1 + e^{−a})
    Φ(η)  = 1 − Bi_L [e^{a(|x|−½)} + e^{−a(|x|+½)}] / D
    Φ(½)  = 1 − 2 Bi_L e^{−a/2} / D
    Φ̄     = 1 − 2 Bi_L (1−E) / (a D)

Root finding for μ_n (Robin): bracket sign changes of μJ1 − Bi J0 on a fine grid, then brentq.

**Optional H3 term (inlet enthalpy, g ≡ 1):** −Π Θ on the left, −Π Θ_H2 on the right,
Π = (ṁ/V) ĉpg R²/keff, Θ_H2 = keff (T_H2 − T_ref)/(q_ref R²); per mode λ_n = μ_n² + Π,
coefficient (ŝ_n + Π Θ_H2 ĉ_n)/λ_n, a_n = sqrt(λ_n)/ε. Accumulation option: q → q − [ρc]eff dT̄/dt.

**Source (H2):** q = ρs(1−εb) ΔH ∂n_a/∂t + εb dP/dt, evaluated at the peak time t*.

**Isotherm:** n_a = n0 exp[−(RT/(α+βT))^b ln^b(p0/P)];
ΔH = α [ln(n0/n_a)]^{1/b}.

**Phase 2 source (model B):** only the heat of adsorption varies with the local loading; the
adsorption rate is uniform and equal to its bed average ṅ̄_a at t* (mol/(kg_carbon s)).

    n_a(ξ) = n_a(P*, T̄(ξ))                 modified Dubinin–Astakhov isotherm
    ΔH(ξ)  = α [ln(n0/n_a(ξ))]^{1/b}        (β cancels)
    q(ξ)   = ρs(1−εb) ΔH(ξ) ṅ̄_a + εb dP/dt*
    T̄(ξ)   = ∫0^1 T(ξ,η) dη                 axial average

Fixed point: 1. s ≡ 1, q_ref = ρs(1−εb) ΔH(n̄_a) ṅ̄_a + εb dP/dt* (ΔH at the bed-average loading);
2. ŝ_n (Robin eigenvalues) and T̄(ξ) = T∞ + (q_ref R²/keff) Σ ŝ_n/μ_n² Φ̄_n J0(μ_n ξ);
3. update n_a(ξ), ΔH(ξ), q(ξ), s = q/q_ref; 4. repeat until max|ΔT̄| < 1e-2 K (≤ 20 iterations).
P*, dP/dt*, t* as in Phase 1; Bi_r = 3.9, Bi_L = 30 from `params`.
Optional check, not implemented: distributing the adsorption rate through the isotherm
(pressure weighting) changes the centre temperature by about 0.1 K.

**Transient solver:** [ρc]eff ∂T/∂t = keff∇²T + q_ads(t) + εb dP/dt(t) [+ inlet term], same
FV grid as `fd.py`, θ = T − T_ref(t) (T_ref = T∞ for Robin, T_w(t) for model A), Crank–Nicolson
with 2 initial backward-Euler steps, LU factorised once, T0 = 281 K, 0–1042 s, [ρc]eff constant.

## Inputs from the Julia run (reference.py) *(working reference)*

- t* = time of max T(0,t) during charge (Test 13: end of charge, 1042 s).
- T_w = T(R, t*) for model A.
- q_ads = ρs(1−εb) ΔH̄ dn̄_a/dt (equal to ΔH̄/(M_H2 V) dm_ads/dt within 0.1 %).
- q_comp = εb dP/dt at t*.
- Optional: subtract uniform accumulation [ρc]eff dT̄/dt.

## Test 13 parameters (Conradie et al.) *(working reference)*

R = 0.0469 m, L = 0.361 m (L/D = 3.85), V = 2.4946e-3 m³, εb = 0.49, ρs = 517.6 kg/m³,
cps = 825 J/(kg K), ks = 0.646, kg = 0.206 W/(m K), keff = 0.430 W/(m K),
[ρc]eff ≈ 2.69e5 J/(m³K) (charge average), cpg = 14700, cvg = 10134 J/(kg K),
n0 = 71.6 mol/kg, p0 = 1470 MPa, α = 3080 J/mol, β = 18.9 J/(mol K), b = 2,
M_H2 = 2.0159e-3 kg/mol, ṁ = 2.023e-5 kg/s, t_ch = 1042 s, P(t_ch) = 9.27 MPa,
T∞ = 282.5 K, T_H2 = 297.6 K, h = 36 W/(m²K), wall e = 3.9 mm, kw = 13 W/(m K),
U = [(e/2)/kw + 1/h]^{-1} = 35.8 W/(m²K) → Bi_r = 3.90; Bi_L = 30 if the same U is assumed on the end caps.

## Verification (tests reproduce these) *(working reference)*

- Model A, ε→0: Θ(ξ,½) → (1−ξ²)/4 (0.25, 0.1875, 0.0475 at ξ = 0, 0.5, 0.9) to < 1e-6.
- Model A, L/D = 1: Θ(0,½) = 0.2006636 on the axis (0.200662 is the value at ξ = 0.0025, first FD cell).
- Model A vs FD (200×400 grid): ≤ 0.03 % at L/D = 1 and 3.85 (max |error|/Θ_max = 0.018 %).
- Model B vs FD: L/D ∈ {0.5, 1, 3.85}, Bi_r = 3.9, Bi_L ∈ {8, 2, 1}: ≤ 0.002 %.
  Reference values at the FD cell ξ = 0.0025, η = 0.50125: 0.149393, 0.335969, 0.378169.
- Energy balance: series −0.10 % (model A, N = 400, truncation), < 1e-6 (model B); FD round-off.
  Criterion (report): −∫0^1 ∂ξΘ(1,η) dη − ε² ∫0^1 ξ [∂ηΘ(ξ,1) − ∂ηΘ(ξ,0)] dξ = ∫0^1 ξ s dξ, error < 1 %.
- Model B, Bi_L = 0, s ≡ 1: Θ = (1−ξ²)/4 + 1/(2 Bi_r) for all η.
- ΔT_max (model A) vs L/D, ratio to infinite cylinder: 0.25 → 0.124, 0.5 → 0.406, 1 → 0.803,
  2 → 0.982, 3 → 0.998, ≥ 3.85 → 1.000. Volume-mean ratio: 0.118, 0.322, 0.601, 0.798, 0.865,
  0.895 (3.85), 0.919 (5), 0.960 (10).
- H3: series vs FD ≤ 0.02 %; 1D Bessel-I closed form reproduced.
- Transient: steady limit = steady FD, adiabatic linear rise, conservation to round-off,
  CN order 2 in time, grid order 2.
- Phase 2: constant ΔH reproduces Phase 1 model B to 1e-10; series vs FD with the converged
  q(ξ) < 0.1 %; ≤ 5 iterations, monotone updates.

## Workflow

- Run `pytest` after any change.
- Regenerate outputs with `scripts/make_all.py`, or with the single script you changed, then
  re-execute `notebooks/results.ipynb`.
- Check that unrelated CSVs did not change. `computational_cost.csv` always changes: restore it
  with `git checkout` unless the timings are meant to be updated.
- When a number in the documents changes, tell me which file and line: I edit the text myself.
- Commit and push only when I ask (`origin`, branch `main`).
- Keep functions small and documented.
