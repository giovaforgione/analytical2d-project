# Project 24 – 2D analytical model for H2 adsorption tanks (Python)

Course IIQ3843 (PUC Chile). Final delivery: **9 December 2026** (code + technical report, max 8 pages).
The physical–mathematical model is closed. This repo implements it in Python, verifies it,
compares it with the 1D reference code and produces the results for the report.

Full derivation: `docs/model_2D_derivation.tex` (in git). Report draft: `docs/main.tex`
(local only, NOT in git: the report is delivered separately; Section 2 written, Sections 1,
3, 4, 5 to write). Use the same notation as those files. `docs/FIGURES.md` (local only) is a
guide to every figure and table.

## Status (read first) – 3 Dec 2026

- **Code: complete and verified.** 103 pytest tests pass. Do not break them.
- **Phase 1 – done.** Models A and B (single series), FD verification, Julia comparison, L/D and Biot sensitivity.
- **Phase 1b – done.** H3/accumulation options, transient 2D solver (validation of H1),
  computational cost, truck-scale example. Results summarised below.
- **Phase 2 – done with a provisional rate.** `ndot.py` gives ṅ̄_a(t*) through
  `ndot_bar(source="julia")`; `source="prof"` raises NotImplementedError until the professor's
  code arrives. When it does: implement that branch (one place), switch the call in
  `scripts/make_phase2_results.py`, rerun it. Expected change: small, because the effect itself is 0.07 K.
- **Next: the report** (see "Report plan"). No new figures or analyses unless asked.

## Reproduce

    pip install -r requirements.txt
    pytest                                   # 103 tests
    python scripts/make_all.py               # all results/*.csv and figures/*

`make_all.py` runs `make_phase1_results.py`, `make_phase1b_results.py` and
`make_phase2_results.py`; each can also be run alone. Regenerating gives byte-identical files
except `results/computational_cost.csv` (timings vary from run to run; the committed values are the
reference ones). `notebooks/results.ipynb` only reads `results/` and redraws the figures inline,
in report order; it writes nothing.

## Repository layout

```
analytical2d/          python package
  params.py            Test 13 parameters (dataclass) and derived numbers (keff, U, Bi, Pi, ...)
  isotherm.py          modified Dubinin–Astakhov n_a(P,T), ΔH(n_a)
  eigen.py             radial eigenvalues μ_n (Dirichlet: J0=0; Robin: μJ1 = Bi_r J0), norms N_n
  series.py            Θ(ξ,η), field T(r,z), ΔT_max, means, stable Φ_n, optional H3 term (Π)
  fd.py                finite-volume solver of the same steady problem (verification)
  transient.py         transient 2D finite-volume solver, Crank–Nicolson (validation of H1)
  ndot.py              bed-average adsorption rate ṅ̄_a(t*) (provider: julia now, prof later)
  source.py            phase 2: radial source q(ξ) with ΔH(n_a) + fixed-point iteration
  reference.py         read Julia CSVs: t*, T_w = T(R,t*), sources, histories, run times
  study.py             result tables (phase 1 and 1b)
tests/                 pytest (103): limits, FD agreement, energy balance, known values
scripts/               make_all.py, make_phase1_results.py, make_phase1b_results.py,
                       make_phase2_results.py; julia/ = verbatim copies of the Julia scripts
                       that produced the reference run (see data README)
notebooks/results.ipynb  read-only view of all tables and figures, in report order
results/               17 CSV (committed)
figures/               7 vector PDF + phase2_dH_radial.png (check plot) (committed)
data/julia_t13_bcb7a29/  bundled Julia reference outputs (read-only) + provenance README
docs/                  model_2D_derivation.tex (main.tex and FIGURES.md are local only)
prototypes/            early verification scripts (reference only; the variable-dH one is the
                       superseded pressure-weighted variant)
```

## Hard constraints

- **Do not modify `HydrogenAdsorption.jl`.** Only read its outputs (CSV files). The files used
  are bundled read-only in `data/julia_t13_bcb7a29/` (byte-identical copy of
  `../Kieraan-HydrogenAdsorption.jl-bcb7a29/outputs/`: charge_temperature_profiles,
  charge_timeseries_data, charge_mass_profiles, extra/t13_base/summary.csv and meta.txt), which
  is the default folder of `reference.py`; override with the `JULIA_OUTPUTS` environment
  variable. Never edit the files in `data/` (a test compares them with the originals when the
  Julia folder is present); if the Julia run changes, re-copy them. Provenance of the
  reference run: `data/julia_t13_bcb7a29/README.md` (status: partially verified).
- Python 3.11+, numpy, scipy (`scipy.special`), pandas, matplotlib, pytest. No other dependencies.
- Every numerical claim that goes into the report must come from a script or test in this repo.
- Do not commit `docs/main.tex` or `docs/FIGURES.md` (both in `.gitignore`).

## Report plan (8 pages) and where each number comes from

| Section | Content | Source in the repo |
| --- | --- | --- |
| 1 Introduction | motivation, objective | – |
| 2 Model | derivation, hypotheses H1–H3 | already written |
| 3 Implementation and verification | series, eigenvalues, stable Φ_n, FD, energy balance | **`results/verification_series_vs_fd.csv`** (REPORT table), `series_convergence.csv` |
| 4.1 Comparison with Julia | T(r) at t*, origin of the gap | **`figures/fig1_midplane_profile_vs_julia.pdf`**, `midplane_summary_vs_julia.csv`, `h3_accumulation_table.csv` |
| 4.2 2D effect | ΔT_max and T̄ vs L/D | **`figures/fig2_LD_sensitivity.pdf`**, `LD_sensitivity.csv` (backup: fig5 maps, fig3 Biot) |
| 4.3 Validation of H1 | transient vs pseudo-steady vs L/D (Check 2) | **`figures/fig7_pseudo_steady_error_vs_LD.pdf`**, `pseudo_steady_error_vs_LD.csv`, `transient_convergence.csv` (backup: fig6) |
| 4.4 Other results (short) | variable ΔH, cost, truck scale | `phase2_variable_dH.csv`, `computational_cost.csv`, `truck_design_limits.csv` (backup: fig9) |
| 5 Conclusions | findings, design recommendations | – |

Bold = the 4 items chosen for the report; everything else is backup (cite numbers in the text).

## Key results (Test 13, t* = 1042 s, mid-plane)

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
- A single vessel (V = 0.1–0.5 m³, L/D 0.5–6) gives a pseudo-steady ΔT_max of 160–1500 K. That is above the adiabatic bound of 54 K, so H1 is not valid (Fo ≪ 1).
- The radius that keeps ΔT_max ≤ 20 / 40 K is 3.6–4.9 / 5.4–6.9 cm, which means a bundle of tubes.

**Phase 2 (provisional Julia rate):**
- ṅ̄_a = 7.82e-3 mol/(kg s), from backward stencils 1/3/5 at t* (spread 0.27 %); dP/dt* = 9938 Pa/s.
- Converges in 2 iterations. ΔH axis/wall 4484/4400 J/mol (+1.9 %); q varies by 1.25 %.
- T(0,½) 309.60 → 309.67 K: +0.07 K (0.27 % of the rise).

## Model (dimensionless)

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

## Inputs from the Julia run (reference.py)

- t* = time of max T(0,t) during charge (Test 13: end of charge, 1042 s).
- T_w = T(R, t*) for model A.
- q_ads = ρs(1−εb) ΔH̄ dn̄_a/dt (equal to ΔH̄/(M_H2 V) dm_ads/dt within 0.1 %).
- q_comp = εb dP/dt at t*.
- Optional: subtract uniform accumulation [ρc]eff dT̄/dt.

## Test 13 parameters (Conradie et al.)

R = 0.0469 m, L = 0.361 m (L/D = 3.85), V = 2.4946e-3 m³, εb = 0.49, ρs = 517.6 kg/m³,
cps = 825 J/(kg K), ks = 0.646, kg = 0.206 W/(m K), keff = 0.430 W/(m K),
[ρc]eff ≈ 2.69e5 J/(m³K) (charge average), cpg = 14700, cvg = 10134 J/(kg K),
n0 = 71.6 mol/kg, p0 = 1470 MPa, α = 3080 J/mol, β = 18.9 J/(mol K), b = 2,
M_H2 = 2.0159e-3 kg/mol, ṁ = 2.023e-5 kg/s, t_ch = 1042 s, P(t_ch) = 9.27 MPa,
T∞ = 282.5 K, T_H2 = 297.6 K, h = 36 W/(m²K), wall e = 3.9 mm, kw = 13 W/(m K),
U = [(e/2)/kw + 1/h]^{-1} = 35.8 W/(m²K) → Bi_r = 3.90; Bi_L = 30 if the same U is assumed on the end caps.

## Verification (tests reproduce these)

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
- Regenerate outputs with `scripts/make_all.py`, or with the single phase script you changed.
- Check that unrelated CSVs did not change. `computational_cost.csv` always changes: restore it with `git checkout` unless the timings are meant to be updated.
- Commit and push to the private GitHub repo (`origin`, branch `main`).
- Keep functions small and documented. Report Section 3 describes the algorithm, the numerical method and the conservation check.
