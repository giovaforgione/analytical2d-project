# Project 24 – 2D analytical model for H2 adsorption tanks (Python)

Course IIQ3843 (PUC Chile). Final delivery: **9 December 2026** (code + technical report, max 8 pages).
The physical–mathematical model is closed. This repo implements it in Python, verifies it,
compares it with the 1D reference code and produces the results for the report.

Full derivation: `docs/model_2D_derivation.tex`. Report draft (Section 2 already written):
`docs/main.tex`. Use the same notation as those files.

## Current phase (read first)

**Phase 1 – DONE (21 Nov 2026).** Package `analytical2d/` (params, isotherm, eigen, series,
fd, reference, study), 60 pytest tests passing, `scripts/make_phase1_results.py` regenerates
`results/` (9 CSV) and `figures/` (results 1, 2, 3, 5). Do not break these tests.

**Phase 1b – NOW**, in this order (details in "Phase 1b tasks" below):
0. Version control: git + private GitHub repo.
1. Optional inlet-enthalpy term (H3) and accumulation correction, quantified against Julia.
2. Transient 2D finite-difference solver: validation of the pseudo-steady assumption (H1) at
   small L/D — this is the cross-validation against a numerical solver required by the brief.
3. Computational cost comparison.
4. Truck-scale design example.

**Phase 2 – implemented (2 Dec 2026) with a provisional rate.** `ndot.py` (ṅ̄_a(t*) provider,
`ndot_bar(source="julia")`; `source="prof"` raises NotImplementedError until the professor's
code arrives: swapping the provider changes one line) and `source.py` (ΔH(n_a), q(ξ),
fixed-point iteration, model B). Model: see "Phase 2 source" below. Results:
`results/phase2_variable_dH.csv`, check plot `figures/phase2_dH_radial.png`
(`scripts/make_phase2_results.py`).

## Phase 1 results (Test 13, t* = 1042 s, mid-plane) – reference values

Inputs measured from the Julia run: T(0) = 306.45 K, T(R) = 289.85 K, T(0) − T(R) = 16.60 K
(16.64 K vs the steel wall), dP/dt(t*) = 9.93 kPa/s → q_comp = 4.87 kW/m³,
q_ads = 9.17 kW/m³ (same from n̄_a and from m_ads), q = 14.03 kW/m³.
Full state (`results/julia_state_at_tstar.csv`): T_steel = 289.805 K, T̄ = 298.252 K,
P* = 9.2686 MPa (dP/dt above the linear-ramp 4.35 kW/m³), n̄_a = 8.975 mol/kg,
dn̄_a/dt = 7.82e-3 mol/(kg s), ΔH̄ = 4439 J/mol, [ρc]eff dT̄/dt = 0.44 kW/m³ →
q_net = q − [ρc]eff dT̄/dt = 13.60 kW/m³; inlet enthalpy at T̄: −0.08 kW/m³.
t* and the time derivatives come from the 1-s dense output
`outputs/extra/t13_base/summary.csv` (same model and geometry, R = 0.0469 m).

| Case | T(0) [K] | T(0) − T(R) [K] |
| --- | --- | --- |
| HydrogenAdsorption.jl | 306.45 | 16.60 |
| Model A, q | 307.78 | 17.93 (+8 %) |
| Model A, q − [ρc]eff dT̄/dt | 307.22 | 17.37 (+4.7 %) |
| Model B (Bi_r 3.9, Bi_L 30) | 309.60 | 17.91 |

Model B wall at steady state 291.7 K vs 289.9 K in Julia (no steel inertia, no residual bed
accumulation in model B). L/D sensitivity and Bi effects: see `results/`.

## Phase 1b tasks

**0. Version control.** `git init`; `.gitignore` for Python (caches, `.ipynb_checkpoints`,
virtual envs; do NOT ignore `results/` and `figures/`: they are small and the report cites
them). README: purpose, install (`pip install -r requirements.txt`), `pytest`, how to reproduce
results, the Julia version used (`Kieraan-HydrogenAdsorption.jl-bcb7a29`) and the
`JULIA_OUTPUTS` variable. Save the notebook with outputs. Create a **private** GitHub repo
(GitHub CLI `gh` if available; otherwise explain the manual steps) and push. Commit after each
task below.

**1. Inlet enthalpy (H3) and accumulation, as options (default off).** With g ≡ 1 the reduced
problem becomes

    (1/ξ)∂ξ(ξ∂ξΘ) + ε²∂ηηΘ − Π Θ = −s(ξ) − Π Θ_H2,
    Π = (ṁ/V) ĉpg R²/keff  (= 0.61 for Test 13),   Θ_H2 = keff (T_H2 − T_ref)/(q_ref R²).

Projection: ε² f_n'' − (μ_n² + Π) f_n = −(ŝ_n + Π Θ_H2 ĉ_n), ĉ_n = projection of 1. Same
solution as before with λ_n = μ_n² + Π replacing μ_n²:
f_n = [(ŝ_n + Π Θ_H2 ĉ_n)/λ_n] Φ_n(η), with **a_n = sqrt(λ_n)/ε** inside Φ_n. Radial
eigenvalues μ_n are unchanged. Accumulation option: q → q − [ρc]eff dT̄/dt at t*.
Check (infinite cylinder, model A, closed form with m² = (ṁ/V)ĉpg/keff, θ = T − T_w):
θ(0) = [q_eff/(keff m²)] (1 − 1/I0(mR)), q_eff = q + (ṁ/V)ĉpg (T_H2 − T_w).
Expected T(0) − T(R): 17.15 K (q, with H3 term), 16.65 K (q − accumulation, with H3 term)
vs 16.60 K Julia. Output a table of the four combinations (H3 on/off × accumulation on/off)
for model A and model B → `results/`. Verify against FD with the extra term.

**2. Transient 2D solver `transient.py` (validation of H1).** Solve
[ρc]eff ∂T/∂t = keff∇²T + q_ads(t) + εb dP/dt(t) [+ optional inlet term] on the same
finite-volume grid as `fd.py`, implicit in time (Crank–Nicolson or backward Euler, sparse LU
factorised once if the matrix is constant). Uniform sources from the Julia time series
(q_ads from dm_ads/dt, dP/dt from P(t)); [ρc]eff constant (charge average) or from Julia.
T(r,z,0) = T0 = 281.0 K, run 0–1042 s.
- Check 1 (vs Julia): Robin lateral wall (Bi_r 3.9), adiabatic ends (Bi_L = 0) → 1D; compare
  T(0,t), T(R,t) with Julia (differences expected from steel inertia and uniform source; report them).
- Check 2 (H1): L/D ∈ {0.5, 1, 3.85} with end caps (model A walls at T_w(t) = Julia T(R,t), and
  model B with Bi_L = 30): compare the transient T(0,L/2) and ΔT at t* with the pseudo-steady
  series using the sources at t*. Report the pseudo-steady error vs L/D.
- Conservation: over time, generated heat = accumulated + leaving through walls, error < 1 %.
- Time-step and grid convergence (two refinements each).

**3. Computational cost.** Wall-clock time (time.perf_counter, median of repeats) of: model A
series, model B series, steady FD, transient FD; Julia run time as reported by the user or from
its logs if available (Conradie et al. report ≈ 48 s per cycle on 601 nodes). Table → `results/`.

**4. Truck-scale design example (indicative).** Same bed and isotherm; source per unit volume
scaled with charging time, q = q_Test13 · (1042 s / t_ch). Bed volumes V ∈ {0.1, 0.5} m³,
L/D from 0.5 to 6, U ∈ {35.8, 200, 500} W/(m²K) (bath vs forced cooling), t_ch ∈ {1042, 900} s.
Model B (Bi_L = Bi_r·L/R with the same U). Output ΔT_max(L/D) and the L/D (or R) that keeps
ΔT_max below 20 K and 40 K → `results/` and one figure. State clearly that it is indicative.

## Hard constraints

- **Do not modify `HydrogenAdsorption.jl`.** Only read its outputs (CSV files). The files used
  are bundled read-only in `data/julia_t13_bcb7a29/` (byte-identical copy of
  `../Kieraan-HydrogenAdsorption.jl-bcb7a29/outputs/`: charge_temperature_profiles,
  charge_timeseries_data, charge_mass_profiles, extra/t13_base/summary.csv and meta.txt), which
  is the default folder of `reference.py`; override with the `JULIA_OUTPUTS` environment
  variable. Never edit the files in `data/` (a test compares them with the originals when the
  Julia folder is present); if the Julia run changes, re-copy them.
- Python 3.11+, numpy, scipy (`scipy.special`), pandas, matplotlib, pytest. No other dependencies.
- Every numerical claim that goes into the report must come from a script or test in this repo.

## Target structure

```
analytical2d/          python package
  params.py            Test 13 parameters (dataclass) and derived numbers (keff, U, Bi, ...)
  isotherm.py          modified Dubinin–Astakhov n_a(P,T), ΔH(n_a)
  eigen.py             radial eigenvalues μ_n (Dirichlet: J0=0; Robin: μJ1 = Bi_r J0), norms N_n
  series.py            Θ(ξ,η), field T(r,z), ΔT_max, volume/axial means, stable Φ_n
  ndot.py              bed-average adsorption rate ṅ̄_a(t*) (provider: julia now, prof later)
  source.py            radial source q(ξ) with ΔH(n_a) + fixed-point iteration
  fd.py                finite-volume solver of the same steady problem (verification)
  transient.py         transient 2D finite-volume solver (phase 1b, validation of H1)
  study.py             result tables
  reference.py         read Julia CSVs: peak time t*, T_w = T(R,t*), q_ads, q_comp, profiles
tests/                 pytest: limits, FD agreement, energy balance, known values (below)
notebooks/results.ipynb  imports the package, makes all figures/tables for the report
scripts/               make_phase1_results.py (+ phase 1b scripts)
figures/  results/     generated outputs (committed)
data/julia_t13_bcb7a29/  bundled Julia reference outputs (read-only)
docs/                  model_2D_derivation.tex, main.tex
prototypes/            quick verification scripts already used (reference only)
requirements.txt
```

## Model to implement (dimensionless)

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
Use 50–100 terms; check convergence at ξ = 1 (slowest).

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

## Inputs from the Julia run (reference.py)

From `charge_temperature_profiles.csv` / `charge_adsorption_profiles.csv` (columns
`Radius_m`, `t_<time>s`) and the time-series file:
- t* = time of max T(0,t) during charge (Test 13: end of charge ≈ 1042 s).
- T_w = T(R, t*) for model A.
- q_ads = ΔH̄/(M_H2 V) · dm_ads/dt at t*, or ρs(1−εb) ΔH̄ dn̄_a/dt with n̄_a = ∫0^1 2ξ n_a dξ.
- q_comp = εb dP/dt at t* (linear ramp: ≈ 9.24 MPa/1042 s → 4.35 kW/m³).
- Optional: subtract uniform accumulation [ρc]eff dT̄/dt if the bed still heats at t*.

## Test 13 parameters (Conradie et al.)

R = 0.0469 m, L = 0.361 m (L/D = 3.85), V = 2.4946e-3 m³, εb = 0.49, ρs = 517.6 kg/m³,
cps = 825 J/(kg K), ks = 0.646, kg = 0.206 W/(m K), keff = 0.430 W/(m K),
[ρc]eff ≈ 2.69e5 J/(m³K) (charge average), cpg = 14700, cvg = 10134 J/(kg K),
n0 = 71.6 mol/kg, p0 = 1470 MPa, α = 3080 J/mol, β = 18.9 J/(mol K), b = 2,
M_H2 = 2.0159e-3 kg/mol, ṁ = 2.023e-5 kg/s, t_ch = 1042 s, P(t_ch) = 9.27 MPa,
T∞ = 282.5 K, T_H2 = 297.6 K, h = 36 W/(m²K), wall e = 3.9 mm, kw = 13 W/(m K),
U = [(e/2)/kw + 1/h]^{-1} = 35.8 W/(m²K) → Bi_r = 3.90; Bi_L = 30 if the same U is assumed on the end caps.

## Verification (tests must reproduce these)

- Model A, ε→0: Θ(ξ,½) → (1−ξ²)/4 (0.25, 0.1875, 0.0475 at ξ = 0, 0.5, 0.9) to < 1e-6.
- Model A, L/D = 1: Θ(0,½) = 0.2006636 on the axis (0.200662 is the value at ξ = 0.0025, first FD cell;
  the double-series value 0.2006596 is truncated).
- Model A vs FD (200×400 grid): ≤ 0.03 % at L/D = 1 and 3.85 (≤ 0.002 % in the interior,
  0.032 % at ξ = 0.9875 for L/D = 1 where Θ is small; max |error|/Θ_max = 0.018 %).
- Model B vs FD: L/D ∈ {0.5, 1, 3.85}, Bi_r = 3.9, Bi_L ∈ {8, 2, 1}: ≤ 0.002 %.
  Reference values at the FD cell ξ = 0.0025, η = 0.50125: 0.149393 (L/D 0.5, Bi_L 8),
  0.335969 (L/D 1, Bi_L 2), 0.378169 (L/D 3.85, Bi_L 1).
- Energy balance obtained: series −0.10 % (model A, N = 400, truncation), < 1e-6 (model B);
  FD exact to round-off (conservative scheme).
- Model B, Bi_L = 0, s ≡ 1: Θ = (1−ξ²)/4 + 1/(2 Bi_r) for all η.
- **Energy balance (report criterion, error < 1 %):** integrate the PDE with weight ξ:
  −∫0^1 ∂ξΘ(1,η) dη − ε² ∫0^1 ξ [∂ηΘ(ξ,1) − ∂ηΘ(ξ,0)] dξ = ∫0^1 ξ s(ξ) dξ
  (heat leaving through lateral wall + end caps = heat generated). Check for series and FD.
- Sensitivity of ΔT_max (model A) to L/D, ratio to infinite cylinder:
  0.25 → 0.124, 0.5 → 0.406, 1 → 0.803, 2 → 0.982, 3 → 0.998, ≥ 3.85 → 1.000.
  Volume-mean ratio: 0.118, 0.322, 0.601, 0.798, 0.865, 0.895 (3.85), 0.919 (5), 0.960 (10).
- Phase 2, Test 13, model B (Bi_r 3.9, Bi_L 30), provisional Julia rate ṅ̄_a = 7.82e-3 mol/(kg s)
  (backward stencils 1/3/5 at t*, spread 0.27 %), dP/dt* = 9938 Pa/s: converges in 2 iterations;
  ΔH axis/wall 4484/4400 J/mol (+1.9 %); q varies by 1.25 % across the radius;
  T(0,½) 309.60 K (uniform) → 309.67 K (variable), +0.07 K (0.27 % of the rise).
  Constant ΔH reproduces Phase 1 model B to 1e-10; series vs FD with the converged q(ξ) < 0.1 %.

## Results needed for the report

1. Mid-plane radial profile: model A and B vs Julia T(r,t*) (Test 13, large L/D).
2. ΔT_max/ΔT_1D and mean ratio vs L/D (3–5 values, e.g. 0.5, 1, 2, 3.85, 5).
3. Effect of Bi_r and Bi_L on T_max (model B).
4. Effect of the loading-dependent source (uniform vs ΔH(n_a)).
5. 2D maps T(r,z) for two L/D (e.g. 1 and 3.85).
6. H3/accumulation table (phase 1b task 1).
7. Transient vs pseudo-steady vs L/D, and transient vs Julia (task 2).
8. Computational cost table (task 3).
9. Truck-scale design figure (task 4).
Figures: vector PDF, sized for an A4 report column; numbers also saved as CSV in results/.

## Workflow

Phase 1 is done. Phase 1b: tasks 0 → 4 in order, run the full test suite after each, add tests
for every new function (H3 option vs FD with the extra term; transient solver conservation and
convergence; transient steady limit = steady FD), regenerate results with a script in
`scripts/`, commit and push after each task. Phase 2: source.py iteration → result 4 (done with
the provisional Julia rate; rerun `scripts/make_phase2_results.py` with the professor's ṅ̄_a).
Keep functions small and documented (report Section 3 describes algorithm, numerical method
and conservation check).
