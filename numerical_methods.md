# Numerical methods

Base code, 2D module, stability and verification. Equation numbers (M1), (M2), ... refer to
[model.md](model.md).

## 1. Base code: HydrogenAdsorption.jl (unmodified)

**Citation.** Conradie, K., Blanco, E., Huerta, F. HydrogenAdsorption.jl, Julia package
(version 1.1.0 in its `Project.toml`), commit `bcb7a29e86ce485c74f89da377ba79905407bff9`
(2026-09-15) of https://github.com/Kieraan/HydrogenAdsorption.jl, archived at
https://doi.org/10.5281/zenodo.22769250, licence AGPL-3.0. It accompanies Conradie et al. (2026)
and was used without any change. Its Test 13 outputs are bundled read-only in
`data/julia_t13_bcb7a29/`; their provenance (script `extra_runs2.jl` calling `run_cycle(13)`,
Julia 1.13.3, command line, run dates and file hashes) is in
[data/julia_t13_bcb7a29/README.md](data/julia_t13_bcb7a29/README.md). The run was made on
7 November 2026 with `julia --project=. extra_runs2.jl` in the package folder.

**How it solves each equation** (from `src/adsorption_systems.jl`, `src/coefficient_matrix.jl`,
`src/HydrogenAdsorption.jl` and `cycle_runner.jl`):

- *Method of lines in r.* Uniform radial grid, 601 nodes for Test 13 ($`\Delta r = 78.2\ \mu\mathrm{m}`$);
  second-order central differences for radial conduction.
- *Energy balance (1D form of M6).* One ODE per node in enthalpy form, with the heat of adsorption
  from the local $`\partial n_a/\partial t`$, the inlet enthalpy as a uniform source during charge,
  and $`\varepsilon_b\,dP/dt`$ from $`P = \bar\rho_g (R_g/M_{H_2}) T_H`$. The heat capacity is local
  (it changes with $`\rho_g`$ and $`n_a`$ at each node), not constant.
- *Axis.* Time derivative of the one-sided difference $`-3T_1 + 4T_2 - T_3 = 0`$.
- *Bed-wall interface.* Algebraic flux continuity with a lumped steel wall through the half-wall
  resistance $`(e/2)/k_w`$.
- *Steel wall.* One ODE with its heat capacity ($`c = 468`$ J/(kg K), $`m = 3.714`$ kg), heat from the
  bed and loss to the bath through $`[(e/2)/k_w + 1/U]^{-1}`$.
- *Isotherm (M9).* Algebraic at each node.
- *Gas mass balance (M2).* One ODE for $`\bar\rho_g`$, with the trapezoidal cylindrical average of
  $`\partial n_a/\partial t`$.
- *Gas law (M4).* Algebraic, with the harmonic mean temperature.
- *Time integration.* The differential-algebraic system (3 × 601 + 3 unknowns) is integrated with
  IDA from Sundials (dense LAPACK solver), `reltol = 1e-3`, `abstol = 1e-6`, output every 1 s.
  The charge stage took 31.85 s (`meta.txt`).

## 2. The modification: an independent 2D module

The modification is a separate Python package, `analytical2d/`, that reads the reference outputs
(CSV files) and solves the 2D steady problem (M15)-(M16) at $`t^\ast`$; the Julia code was neither
changed nor re-run with modified code. The inputs taken from the reference run are $`t^\ast`$, $`T_w = T(R, t^\ast)`$, $`P^\ast`$,
$`dP/dt|_{t^\ast}`$, $`\bar n_a`$, $`\Delta\bar H`$ and, as an option, the accumulation
$`[\rho \hat c]_{eff}\,d\bar T/dt`$ (`analytical2d/reference.py`). Time derivatives come from the
1-s dense output (`data/julia_t13_bcb7a29/extra/t13_base/summary.csv`).

### 2.1 Eigenvalues

Model A uses the zeros of $`J_0`$ (`scipy.special.jn_zeros`). For model B (Eq. M17), sign changes of
$`f(\mu) = \mu J_1(\mu) - \mathrm{Bi}_r J_0(\mu)`$ are bracketed on a fine grid (50 points per $`\pi`$)
and refined with Brent's method (`scipy.optimize.brentq`, `xtol = 1e-14`)
(`analytical2d/eigen.py`).

### 2.2 Truncated series

The series (M18) is truncated at $N = 400$ terms for model A and $N = 150$ for model B
(`analytical2d/series.py`). For a uniform source $\hat s_n$ has a closed form; for the radial
source of the fixed point (Section 2.4) it is computed by quadrature on 2001 radial points. Model B
converges fast: at the axis, 20 terms agree with 200 terms to $10^{-5}$ in $\Theta$
(`results/series_convergence.csv`). Model A converges more slowly near the wall, because with an
imposed wall temperature the coefficients decay only algebraically.

### 2.3 Stable evaluation of the axial factor

$a_n = \mu_n L/R$ reaches 9700 for $N = 400$ at $L/D = 3.85$. $\cosh$ and $\sinh$ overflow in
double precision above about 710, so Eq. M19 gives inf/inf from about the 60th term. The bounded
form (M21) is used instead.

### 2.4 Fixed point for the loading-dependent heat of adsorption

Eq. M22 is solved by direct iteration (`analytical2d/source.py`):

1. start with $`s \equiv 1`$ and $`q_{ref} = \rho_s(1-\varepsilon_b)\,\Delta H(\bar n_a)\,\dot{\bar n}_a + \varepsilon_b\,dP/dt|_{t^\ast}`$;
2. compute $`\hat s_n`$ and
   $`\bar T(\xi) = T_\infty + (q_{ref}R^2/k_{eff})\sum_n (\hat s_n/\mu_n^2)\,\bar\Phi_n\,J_0(\mu_n\xi)`$;
3. update $`n_a(\xi)`$, $`\Delta H(\xi)`$, $`q(\xi)`$ and $`s = q/q_{ref}`$;
4. repeat until $`\max|\Delta\bar T| \lt 10^{-2}`$ K (at most 20 iterations).

For Test 13 it converges in 2 iterations with either rate provider.

### 2.5 Adsorption-rate providers

`analytical2d/ndot.py` has one public function, `ndot_bar(source=...)`.

- `source="prof"` (default) loads `third_party/dnadt/dnadt.py` unmodified and calls `dnadt_exact`
  at the state of the reference run at $t^\ast$: volume-mean temperature, $P^\ast$, $\bar n_a$,
  the local $\Delta H(\bar n_a)$, and the lumped parameters of the reference run
  ($m_s = \rho_s(1-\varepsilon_b)V$, $h_f = 36$ W/(m² K) on the outer lateral area). The package
  defaults differ ($h_f = 72$ W/(m² K), external area, adsorbent mass); the wrapper uses the values
  of the reference run. Origin and acknowledgement:
  [third_party/dnadt/NOTICE.md](third_party/dnadt/NOTICE.md).
- `source="julia"` (cross-check) converts the adsorbed mass of the reference run to $\bar n_a$
  with Eq. M1 and takes the slope at $t^\ast$. Since $t^\ast$ is the last sample of the charge, the
  slope is a second-order backward difference (parabola through three samples) with steps of 1, 3
  and 5 samples; the spread is 0.27 %.

Swapping the provider changes only $`\dot{\bar n}_a`$. Tests check this and that the wrapper returns
exactly the value of a direct call to `dnadt.py`. No test assumes agreement with the reference run.

### 2.6 Steady finite-volume solver (verification)

`analytical2d/fd.py` solves (M15)-(M16) independently: uniform cell-centred grid of
$`N_r \times N_z`$ cells on $`[0,1]^2`$, second-order central fluxes with the cylindrical weight, ghost
cells at the walls. On a Robin face the ghost value is $`g\,\Theta_P`$ with
$`g = (1 - \mathrm{Bi}\,h/2)/(1 + \mathrm{Bi}\,h/2)`$ ($`\Theta = 0`$ on the face for
$`\mathrm{Bi} = \infty`$, zero flux for $`\mathrm{Bi} = 0`$). The sparse system is solved directly
(`scipy.sparse.linalg.spsolve`). The H3 option adds $`-\Pi\,\Theta`$ to the diagonal.

### 2.7 Transient 2D solver (validation of H1)

`analytical2d/transient.py` integrates the transient form of M6 on the same grid and operator:

```math
[\rho \hat c]_{eff}\frac{\partial T}{\partial t} = k_{eff}\nabla^2 T + q_{ads}(t) + \varepsilon_b\frac{dP}{dt}(t)
\;\big[+\,(\dot m\hat c_{pg}/V)(T_{H_2} - T)\big]
```

The unknown is $`\theta = T - T_{ref}(t)`$ ($`T_\infty`$ for Robin walls, $`T_w(t)`$ for model A), so
the matrix is constant. Crank-Nicolson with two initial backward-Euler steps (to damp start-up
oscillations), $`\Delta t = 1`$ s, sparse LU factorised once, from $`T_0 = 281`$ K to $`t^\ast`$,
constant $`[\rho \hat c]_{eff}`$. The source history is the 1-s dense output of the reference run or,
for the independent check, the uniform source of the 0-D trajectory of the course package
(`ndot.prof_trajectory`). Generated, stored and lost energy are integrated with the scheme's own
weights.

### 2.8 Performance metric

Eq. M14 is integrated with Gauss-Legendre quadrature, 96 points per direction
(`analytical2d/performance.py`), enough for the thermal layer at the end caps at
$`\mathrm{Bi}_L = 30`$.

### 2.9 Adiabatic limit

The adiabatic limit used in the tube check and the truck-scale example is

```math
\Delta T_{ad} = \frac{1}{[\rho \hat c]_{eff}}\int_0^{t^\ast} q(t)\,dt + (T_0 - T_\infty) = 62.3\ \text{K}
```

with $`q(t) = q_{ads} + \varepsilon_b\,dP/dt`$ the real source history of the reference run
(trapezoidal rule on the 1-s output) and $`[\rho \hat c]_{eff}`$ the constant charge average
(`study.adiabatic_rise`): the rise above the bath at $`t^\ast`$ if the walls removed no heat.

## 3. Stability and accuracy

| Problem | Treatment |
| --- | --- |
| Overflow of $`\cosh(a_n)`$ for large $`n`$ | Bounded form (M21), used for every series evaluation (the $`L/D`$ sweep goes up to 10 with $`N = 400`$). |
| Slow, algebraic convergence of model A near the wall | $`N = 400`$ terms; the energy balance closes to $`-0.10`$ % (truncation of the wall-flux series), inside the 1 % criterion. Model B converges geometrically. |
| Finite-volume grid error | Observed order 1.94 to 2.00 between 50 × 100 and 400 × 800 (`results/fv_grid_refinement.csv`). At 400 × 800 the largest difference from the series is $`1.7 \times 10^{-5}`$ (model B) and $`4.6 \times 10^{-5}`$ (model A) of $`\Theta_{max}`$. |
| Transient solver, space and time | Spatial order 2.0; the centre temperature changes by $`4 \times 10^{-4}`$ K from 50 × 100 to 100 × 200 cells and by $`3 \times 10^{-5}`$ K from $`\Delta t = 1`$ to 0.5 s (`results/transient_convergence.csv`). Energy conserved to round-off ($`10^{-14}`$). |
| Derivative at the last sample of the charge | Second-order backward differences on three stencils; spread 0.27 % for $`\dot{\bar n}_a`$. |
| Fixed point | Converges in 2 iterations; no relaxation needed. |

## 4. Verification

Verification asks whether the equations are solved correctly; validation
([results.md](results.md)) asks whether they describe the tank. The steady energy balance is
checked in dimensionless form: heat leaving through the walls equals heat generated,

```math
-\int_0^1 \partial_\xi\Theta(1,\eta)\,d\eta
- \varepsilon^2\int_0^1 \xi\left[\partial_\eta\Theta(\xi,1) - \partial_\eta\Theta(\xi,0)\right]d\xi
= \int_0^1 \xi\,s(\xi)\,d\xi
```

with the series fluxes integrated term by term and the finite-volume fluxes summed over the wall
faces.

*Table 1. Series against the finite-volume solver (200 × 400 cells). $`\Theta`$ at the first cell
next to the axis at mid-height; "max diff." is the largest difference over the field divided by
$`\Theta_{max}`$; the last two columns are relative errors of the energy balance. Source:
`results/verification_series_vs_fd.csv`.*

| Case | $`L/D`$ | $`\mathrm{Bi}_L`$ | $`\Theta`$ series | $`\Theta`$ FV | max diff. | balance, series | balance, FV |
| --- | --- | --- | --- | --- | --- | --- | --- |
| A | 1 | ∞ | 0.200662 | 0.200662 | 1.6e-5 | −1.0e-3 | −2.6e-13 |
| A | 3.85 | ∞ | 0.249946 | 0.249947 | 1.8e-4 | −1.0e-3 | 6.0e-14 |
| B | 0.5 | 8 | 0.149393 | 0.149393 | 6.9e-6 | −1.0e-7 | −1.2e-13 |
| B | 1 | 2 | 0.335969 | 0.335970 | 4.0e-6 | −8.6e-8 | −7.4e-13 |
| B | 3.85 | 1 | 0.378169 | 0.378170 | 4.2e-6 | −6.8e-8 | 1.4e-13 |
| B (Test 13) | 3.85 | 30 | 0.377777 | 0.377779 | 6.6e-5 | −1.2e-7 | 9.7e-13 |

All energy balances close well below 1 %. Other checks, all in `tests/` (123 tests):

- analytical limits: infinite cylinder $`\Theta(\xi, \frac12) \to (1-\xi^2)/4`$; adiabatic end caps
  $`\Theta = (1-\xi^2)/4 + 1/(2\mathrm{Bi}_r)`$; the 1D Bessel closed form with the H3 term
  (series against finite volumes within 0.02 %, `results/h3_series_vs_fd.csv`);
- grid refinement of the finite-volume solver, observed order 1.94 to 2.00;
- transient solver: steady limit equal to the steady solver, linear adiabatic rise, energy
  conservation to round-off, second order in space and time;
- Phase 2: a constant $`\Delta H`$ reproduces model B to $`10^{-10}`$; series against finite volumes
  with the converged $`q(\xi)`$ within 0.1 %;
- the bundled reference outputs are byte-identical to the originals when the Julia folder is
  present; the wrapper returns exactly the value of a direct call to `dnadt.py`.

## 5. Computational cost

Median of repeated runs (`results/computational_cost.csv`; timings vary slightly between runs):

| Method | Resolution | Time |
| --- | --- | --- |
| Series, one centre temperature (A or B) | $N$ = 400 / 150 | 1.4 ms |
| Series, full 81 × 241 field | $N$ = 400 / 150 | 2.1 to 3.6 ms |
| Steady finite volumes (model B) | 200 × 400 cells | 0.24 s |
| Transient 2D finite volumes, 0-1042 s | 50 × 100 cells, $\Delta t$ = 1 s | 0.46 s |
| HydrogenAdsorption.jl, charge stage | 601 radial nodes, IDA | 31.85 s |
| HydrogenAdsorption.jl, full cycle | 601 radial nodes | 60 s |

Conradie et al. report about 48 s per cycle on their machine (2026, p. 10).

## References

- Conradie, K., Blanco, E., Huerta, F. (2026). A realistic one-dimensional heat transfer model of
  hydrogen charge-discharge cycles in storage tanks with porous adsorbents. Manuscript,
  Pontificia Universidad Católica de Chile. Code: https://doi.org/10.5281/zenodo.22769250.
- `dnadt.py`, from the package "dn_a/dt package for project P24 (IIQ3843, 2026)" sent by
  F. Huerta, December 2026; equations from the IPre work of M. I. Pérez and M. Torres, as
  provided by F. Huerta. Unmodified copy in `third_party/dnadt/`.
