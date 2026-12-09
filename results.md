# Results

Base case: `HydrogenAdsorption.jl` (1D radial, Conradie et al., 2026), Test 13. New case: the 2D
$(r, z)$ model of [model.md](model.md). Every number comes from the file in `results/` named in
each section; `python scripts/make_all.py` regenerates all of them.

## 1. Verification and validation

**Verification** (are the equations solved correctly?) is in
[numerical_methods.md](numerical_methods.md), Section 4.

**Validation** (does the model describe the tank?) is model against model, not against
experiments: against `HydrogenAdsorption.jl` (Sections 2 and 6) and against the 2D transient
solver (Section 4). Conradie et al. compared `HydrogenAdsorption.jl` with the measured Test 13
histories: 2.01 % average absolute deviation on pressure, mean absolute errors of 1.07, 1.07 and
1.40 K at centre, half-radius and wall, peak centre temperature within 0.6 K (Conradie et al.,
2026, pp. 1 and 20). Test 13 is their calibration case: its only adjustable parameter,
$`h = 36`$ W/(m² K), was fitted by Xiao et al. to the same data (p. 11).

## 2. Comparison with the base case at the peak

The comparison is at $t^\ast = 1042$ s, the end of charge. In the reference run $T(0, t)$ is
largest at $t^\ast$; the centre-to-wall difference is largest earlier, at 713 s (16.76 K), and is
still 16.60 K at $t^\ast$, 1.0 % lower (`results/peak_timing.csv`). The source here is built from
the reference run, $q = 9.17 + 4.87 = 14.03$ kW/m³ (heat of adsorption plus compression work,
`results/julia_state_at_tstar.csv`), so the table isolates the thermal model.

![Mid-plane profile against the base case](figures/fig1_midplane_profile_vs_julia.png)

*Figure 1. Radial temperature at mid-height at $`t^\ast`$: base case and models A and B, with $`q`$
and with $`q`$ minus the accumulation term. Source: `scripts/make_phase1_results.py`.*

*Table 1. Mid-plane temperatures at $`t^\ast`$. "acc.": the uniform accumulation
$`[\rho \hat c]_{eff}\,d\bar T/dt = 0.44`$ kW/m³ of the reference run subtracted from $`q`$; H3: inlet
enthalpy kept. Relative difference on $`T(0) - T(R)`$. Source: `results/h3_accumulation_table.csv`.*

| Case | $T(0)$ [K] | $T(R)$ [K] | $T(0) - T(R)$ [K] | vs base case |
| --- | --- | --- | --- | --- |
| HydrogenAdsorption.jl (base case) | 306.45 | 289.85 | 16.60 | – |
| Model A, $q$ | 307.78 | 289.85 | 17.93 | +8.0 % |
| Model A, $q$ − acc. | 307.22 | 289.85 | 17.37 | +4.7 % |
| Model A, $q$, H3 | 306.99 | 289.85 | 17.14 | +3.3 % |
| Model A, $q$ − acc., H3 | 306.49 | 289.85 | 16.64 | +0.3 % |
| Model B, $q$ | 309.60 | 291.68 | 17.91 | +7.9 % |
| Model B, $q$ − acc., H3 | 307.69 | 291.25 | 16.44 | −0.9 % |

Model A with the frozen source overpredicts the centre by 1.33 K (+8.0 % on the difference). Two
terms that the base model has and the pseudo-steady model leaves out explain the gap: the heat
still being stored at $t^\ast$ (0.44 kW/m³; subtracting it gives +4.7 %, 0.56 K less) and the inlet
enthalpy, which cools the core (keeping it gives +3.3 %, 0.79 K less). With both the error is
+0.3 %, but that figure uses the reference's own $d\bar T/dt$: a consistency check, not an
independent prediction. The figure that uses no accumulation data from the reference is +3.3 %
(model A, $q$, H3).

Model B also predicts the wall temperature, 1.8 K too warm (291.68 against 289.85 K), so its
centre is 3.15 K high although its centre-to-wall error is the same +7.9 %. In the base model the
3.7 kg steel casing is still absorbing heat at $t^\ast$, which keeps the bed wall cooler than a
steady resistance predicts. Without wall inertia, the transient solver run in 1D ends at
309.93 / 291.80 K (centre / wall), like the steady model B (`results/transient_vs_julia_summary.csv`).

**Independent source.** The 2D transient solver (model B, $`L/D = 3.85`$) was also driven by the
source of the 0-D trajectory of the course package (closed-form $`dn_a/dt`$, local $`\Delta H`$, plus
$`\varepsilon_b\,dP/dt`$; reference-run parameters), which uses no temperature, loading or pressure
from the reference run (`results/independent_source_check.csv`):

| Source of the 2D transient run | $q(t^\ast)$ [kW/m³] | $T(0) - T(R)$ at $t^\ast$ [K] | vs base case | pseudo-steady error |
| --- | --- | --- | --- | --- |
| Reference run (dense output) | 14.03 | 18.13 | +9.3 % | −1.2 % |
| 0-D trajectory, reference-run parameters | 14.06 | 18.13 | +9.2 % | −1.0 % |

The error is about the same with either source; the steady model B with the independent source
is +8.1 % (17.94 against 16.60 K).
The gap is consistent with the physics the model omits (steel-wall inertia, inlet enthalpy);
accumulation is already in the transient run, which is +9.2 % against +8.1 % for the steady model.
The lumped trajectory has its own mean temperature (297.6 K at $t^\ast$ against 298.3 K). With the package defaults ($h_f = 72$ W/(m² K), frozen $\Delta H$)
the same check is off by +77 %, so the source and its parameters matter.

## 3. When does the 2D effect matter?

![Effect of L/D](figures/fig2_LD_sensitivity.png)

*Figure 2. 2D-to-1D ratio of the peak rise and of the volume-mean rise against $`L/D`$, at fixed
$`R`$ and the same $`q`$. Source: `results/LD_sensitivity.csv`, `scripts/make_phase1_results.py`.*

In model A the peak rise relative to the infinite cylinder is 0.998 at $L/D = 3$, 0.982 at 2,
0.803 at 1, 0.406 at 0.5 and 0.124 at 0.25. The volume-mean rise responds earlier, because the end
caps cool the ends of even a long tank: 0.895 at $L/D = 3.85$, 0.798 at 2 and 0.601 at 1. In model
B with $U_z = U$ the peak ratio is 0.968 at $L/D = 2$, 0.786 at 1 and 0.476 at 0.5, and the
predicted maximum falls from 309.6 K at $L/D = 3.85$ to 303.8 K at 1 and 295.4 K at 0.5, at
constant $R$. The practical threshold, $L/D \approx 2$, is stated in the
[README conclusions](README.md#conclusions-limitations-and-future-work). At Test 13 the 2D and 1D centre temperatures
of model B differ by 0.03 K, which supports the base model's neglect of axial conduction for this
tank.

![Effect of the Biot numbers](figures/fig3_biot_sensitivity.png)

*Figure 3. Peak temperature of model B against $`\mathrm{Bi}_r`$ for several $`\mathrm{Bi}_L`$, at
$`L/D = 1`$ and 3.85 (dotted line: Test 13, $`\mathrm{Bi}_r = 3.9`$). Source:
`results/biot_sensitivity.csv`, `scripts/make_phase1_results.py`.*

$`\mathrm{Bi}_L`$ is assumed (H4), so it was swept. At $`L/D = 3.85`$ and $`\mathrm{Bi}_r = 3.9`$, going
from $`\mathrm{Bi}_L = 0`$ to $`\infty`$ changes the peak by 0.04 K and the mean temperature by 2.5 K.
At $`L/D = 1`$ the same change lowers the peak from 309.6 to 301.1 K: in short tanks the end caps
become a design variable.

![Temperature maps](figures/fig5_maps_LD.png)

*Figure 4. Temperature field $`T(r, z)`$ of model B at $`L/D = 1`$ and 3.85 (same $`R`$ and $`q`$).
Source: `scripts/make_phase1_results.py`.*

## 4. Pseudo-steady check (H1)

![Pseudo-steady error](figures/fig7_pseudo_steady_error_vs_LD.png)

*Figure 5. Left: transient centre temperature of model A for three $`L/D`$ (dots: pseudo-steady
solution with the source frozen at $`t^\ast`$). Right: error of the pseudo-steady centre-to-wall
difference. Source: `results/pseudo_steady_error_vs_LD.csv`, `scripts/make_phase1b_results.py`.*

The full 2D transient problem, driven by the time-dependent source of the reference run, was
compared with the pseudo-steady solution at $t^\ast$.

*Table 2. Relative error of the pseudo-steady $`T(0) - T(R)`$ against the transient one at $`t^\ast`$.
"− acc.": accumulation of the transient run subtracted.*

| $L/D$ | A, $q$ | A, $q$ − acc. | B, $q$ | B, $q$ − acc. |
| --- | --- | --- | --- | --- |
| 0.5 | +3.1 % | −0.4 % | −4.5 % | −1.3 % |
| 1 | +2.8 % | −0.5 % | −4.7 % | −1.2 % |
| 3.85 | +3.6 % | +0.1 % | −1.2 % | +0.7 % |

With the frozen source the error is at most 4.7 %. The sign differs because in the transient model
B the mean bed temperature is already falling at $t^\ast$, while in model A it is still rising.
With the accumulation subtracted, all errors are within ±1.3 % with no trend in $L/D$. The error
on the centre temperature is below 1 K in all cases (largest 0.98 K, model B at $L/D = 1$).

The a priori estimate (0.06 for model A, 0.15 for model B, from
$dq/dt \approx -2.9$ to $-3.1$ W/(m³ s) at $t^\ast$; [model.md](model.md), H1) is above the
measured error, a conservative upper bound for model B.

## 5. Loading-dependent heat of adsorption and the adsorption rate

With the semi-analytical source (Eq. M22, model B) the hotter axis holds less hydrogen, so its
isosteric heat is 1.9 % above the wall value and the source varies by about 1.3 % across the
radius. The centre temperature rises by 0.07 to 0.08 K (0.3 % of the rise above the bath):

*Table 3. Variable $`\Delta H`$ with the two rate providers. Sources:
`results/phase2_variable_dH_prof.csv` (default) and `results/phase2_variable_dH.csv`.*

| Rate provider | $`\dot{\bar n}_a`$ [mol/(kg s)] | $`\Delta H`$ axis / wall [J/mol] | $`q`$ axis / wall [kW/m³] | $`T(0, L/2)`$ uniform → variable [K] | shift | iterations |
| --- | --- | --- | --- | --- | --- | --- |
| Closed form `dnadt.py` (default) | 7.910e-3 | 4485 / 4400 | 14.24 / 14.06 | 309.80 → 309.87 | +0.076 K (0.28 %) | 2 |
| Reference run (cross-check) | 7.823e-3 | 4484 / 4400 | 14.13 / 13.96 | 309.60 → 309.67 | +0.073 K (0.27 %) | 2 |

A constant $\Delta H$, as in H2, is adequate here. The closed-form rate is 1.1 % higher, which
raises the centre by 0.20 K with either source shape.

**Closed-form rate against the reference run.** At the state of the reference run, the closed form
reproduces the reference rate within 0.6 to 1.1 % at every time checked; the 0-D trajectory with
the reference parameters gives the uniform source within 0.2 % (`results/ndot_prof_vs_julia.csv`).
Volume-mean and harmonic-mean temperature give the same rate at $`t^\ast`$ within 0.04 %
(`results/ndot_prof_options_tstar.csv`).

| $t$ [s] | rate, reference [mmol/(kg s)] | closed form at reference state | difference | $q$ reference [kW/m³] | $q$, 0-D with reference parameters | $q$, package Section 5 |
| --- | --- | --- | --- | --- | --- | --- |
| 110 | 9.27 | 9.32 | +0.6 % | 19.43 | 19.43 | 22.82 |
| 300 | 9.03 | 9.09 | +0.7 % | 17.33 | 17.30 | 22.25 |
| 600 | 8.52 | 8.59 | +0.8 % | 15.58 | 15.57 | 21.02 |
| 800 | 8.20 | 8.27 | +0.9 % | 14.79 | 14.79 | 20.22 |
| 1042 | 7.82 | 7.91 | +1.1 % | 14.03 | 14.06 | 19.30 |

![Closed-form rate against the reference run](figures/ndot_prof_vs_julia.png)

*Figure 6. Left: bed-average adsorption rate. Right: uniform heat source. Source:
`scripts/make_prof_results.py`.*

Section 5 of the package notebook has a different purpose: it keeps $\Delta H$ at its initial value
(9179 J/mol) and has no compression term, so its source peaks near 110 s, with the rate (package
README). With the local $\Delta H$ the reference source is largest at the start of the charge
(21.6 kW/m³ at 10 s) and falls slowly to 14.0 kW/m³ at $t^\ast$ (`results/peak_timing.csv`). The
temperature follows it with a delay of order $\tau_1$ (238 to 381 s), so the centre is hottest at
$t^\ast$, and freezing the source there loses about 1 % on the largest centre-to-wall difference.

## 6. Performance metric: stored hydrogen

The performance metric is the hydrogen stored in the bed at the end of charge (Eq. M14).

*Table 4. Stored hydrogen at $`t^\ast`$, Test 13. Source: `results/performance_metric.csv`.*

| Case | $\bar n_a$ [mol/kg] | H2 [kg/m³ of bed] | fraction of isothermal capacity | vs base case |
| --- | --- | --- | --- | --- |
| HydrogenAdsorption.jl (adsorbed mass at $t^\ast$) | 8.9748 | 4.776 | 92.4 % | – |
| Model A, $q$ | 8.9925 | 4.785 | 92.6 % | +0.20 % |
| Model A, $q$ − acc., H3 | 9.0114 | 4.795 | 92.8 % | +0.41 % |
| Model B, $q$ | 8.9433 | 4.759 | 92.1 % | −0.35 % |
| Model B, $q$, adiabatic caps (1D limit) | 8.8707 | 4.721 | 91.3 % | −1.16 % |

![Stored hydrogen against L/D](figures/fig10_stored_hydrogen_vs_LD.png)

*Figure 7. Stored hydrogen at $`t^\ast`$ against $`L/D`$: 2D model B against its 1D limit
($`\mathrm{Bi}_L = 0`$), at frozen $`q`$. Source: `results/performance_metric_LD.csv`.*

All models agree with the base case within 0.4 % on stored hydrogen, although they differ by up to
8 % on the centre-to-wall difference and 3 K at the centre: at this pressure the loading depends
weakly on temperature (92.4 % of the isothermal capacity). The 2D effect on stored hydrogen (cooled
against adiabatic end caps) is +0.8 % at Test 13, +1.6 % at $L/D = 2$, +3.1 % at 1 and +5.2 % at
0.5 (0.25 kg/m³), at frozen $q$. At $L/D = 0.5$ the same cooling lowers the peak rise by 52 %
(Section 3): the effect on the peak temperature is much larger than on the stored hydrogen.

## 7. Single-tube check and truck scale

With the Test 13 source, a single vessel of 0.1 to 0.5 m³ ($L/D$ 0.5 to 6) gives a pseudo-steady
$\Delta T_{max}$ of 160 to 1500 K (`results/truck_design_curves.csv`, Figure 9). These are not
predicted temperatures: they exceed the adiabatic limit of 62.3 K
([numerical_methods.md](numerical_methods.md), Section 2.9), so the steady model does not apply
(Fourier number $\ll 1$). A steady rise below 20 or 40 K needs a radius of 3.6 to 4.9 cm or 5.4 to
6.9 cm (`results/truck_design_limits.csv`): a bundle of tubes. Single tubes were then run with the
transient solver ($L/D = 1$, $U = 35.8$ W/(m² K), no feedback on the source).

![Single-tube check](figures/fig11_tube_transient_check.png)

*Figure 8. $`T(0, L/2) - T_\infty`$ at $`t^\ast`$ against the tube radius. Source:
`results/tube_transient_check.csv`, `scripts/make_checks_results.py`.*

*Table 5. Single tube, $`L/D = 1`$. Source: `results/tube_transient_check.csv`.*

| $R$ [cm] | Fourier number | transient 2D [K] | steady 2D series [K] | steady 1D formula $qR^2/(4k_{eff}) + qR/(2U)$ [K] | adiabatic limit [K] |
| --- | --- | --- | --- | --- | --- |
| 3.6 | 1.29 | 14.3 | 13.7 | 17.6 | 62.3 |
| 5.0 | 0.67 | 24.7 | 23.8 | 30.2 | 62.3 |
| 6.9 | 0.35 | 39.2 | 41.5 | 52.3 | 62.3 |
| 15 | 0.07 | 61.6 | 170.2 | 212.8 | 62.3 |

The 1D formula is above the transient value in every case: a safe upper bound. At 3.6 cm the
transient value is about 4 % above the steady 2D value, because the real source was higher earlier;
at 15 cm it sits at the adiabatic limit. The penetration depth $\sqrt{\alpha_{eff} t^\ast}$ is
about 4 cm, the order of $R_{max}$. The bundle itself is not simulated, so these numbers are
indicative only.

![Truck-scale design curves](figures/fig9_truck_scale_design.png)

*Figure 9. Pseudo-steady $`\Delta T_{max}`$ of a single vessel of 0.1 and 0.5 m³ against $`L/D`$,
for three values of $`U`$ and two fill times; all above the adiabatic limit (dash-dot). Source:
`results/truck_design_curves.csv`, `scripts/make_phase1b_results.py`.*

## References

- Conradie, K., Blanco, E., Huerta, F. (2026). A realistic one-dimensional heat transfer model of
  hydrogen charge-discharge cycles in storage tanks with porous adsorbents. Manuscript,
  Pontificia Universidad Católica de Chile. Code: https://doi.org/10.5281/zenodo.22769250.
- Xiao, J., Wang, J., Cossement, D., Bénard, P., Chahine, R. (2012). Finite element model for
  charge and discharge cycle of activated carbon hydrogen storage. *International Journal of
  Hydrogen Energy* 37, 802-810.
