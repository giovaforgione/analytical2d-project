# Physical and mathematical model

System, physical scheme, assumptions and equations of the 2D model. Numerical methods:
[numerical_methods.md](numerical_methods.md). Results: [results.md](results.md). Full derivation
of the series solution: [docs/model_2D_derivation.tex](docs/model_2D_derivation.tex).

## 1. System and phenomena

A steel cylinder packed with activated carbon (AX-21) is charged with hydrogen at a constant mass
flow rate $\dot m$ while it sits in a water bath at $T_\infty$. The reference case is Test No. 13
of Richard et al. as modelled by Conradie et al. (Conradie et al., 2026; Xiao et al., 2012): a
2.5 L tank, bed radius $R = 46.9$ mm, bed length $L = 361$ mm ($L/D = 3.85$), charged for
$t_{ch} = 1042$ s from 0.033 MPa to 9.27 MPa. The base case is the 1D radial code
`HydrogenAdsorption.jl` run for this test; the new case is the 2D $(r, z)$ analytical and
semi-analytical model.

Adsorption releases heat and compressing the gas in the voids adds work. The bed conducts poorly
($k_{eff} = 0.43$ W/(m K)), so the axis heats up while the bath cools the wall, and the hottest
point holds the least hydrogen.

Included: mass balances of the gas and adsorbed phases (taken from the reference run, not solved);
adsorption equilibrium and the isosteric heat; compression work $`\varepsilon_b \, dP/dt`$; radial
**and axial** conduction (axial conduction is the new element); heat loss through the lateral wall
and both end caps; inlet enthalpy as an option (H3).

Not included: pressure drop and gas velocity field, thermal inertia of the steel wall, hot spots
near the inlet, real-gas effects, and transient terms at the end of charge (H1).

## 2. Physical scheme

![Physical scheme of the adsorption tank](figures/physical_scheme.png)

*Figure 1. Physical scheme of the bed during charge (axisymmetric section, not to scale). Source:
`scripts/make_readme_figures.py`.*

Blue is mass: hydrogen enters at the left end cap with $\dot m$ and $T_{H_2}$, $P(t)$ is uniform,
and the inset shows the gas in the voids and the adsorbed phase $n_a$; the dashed arrow is the
inlet enthalpy (H3). Orange and red are energy: the source $q$ is conducted radially and axially
and leaves through the lateral wall ($U_r$) and the end caps ($U_z$). The grey box (momentum) is
not solved. $R$ and $L$ refer to the bed inside the steel wall.

This image has been generated with AI (claude opus 5.5)

## 3. Assumptions

### 3.1 Inherited from the reference model

Kept from `HydrogenAdsorption.jl` (Conradie et al., 2026), so that both models differ only by
Section 3.2.

| Assumption | Justification |
| --- | --- |
| Local adsorption equilibrium | The linear-driving-force time constant of the 2 mm pellets is about 0.3 s, more than two orders of magnitude shorter than the process (Conradie et al., 2026, p. 7), against $`t_{ch} = 1042`$ s. |
| Modified Dubinin-Astakhov isotherm | Proposed for gas adsorption on activated carbon over a wide temperature range above the critical point (Richard et al., 2009); same parameters as the reference. |
| Uniform pressure, no momentum balance | The reference takes the pressure as uniform in the bed (Conradie et al., 2026, p. 8) and does not resolve convective transport, because the packed bed keeps the local gas velocities low (p. 9). |
| Ideal gas | Used by the reference as a trade-off for these moderate pressures and near-ambient temperatures (Conradie et al., 2026, p. 20). |
| Inlet enthalpy as a uniform volumetric source | The inlet gas reaches the bed temperature within a short entrance length (gas-particle equilibration about 3 s against a residence time of 4 to 900 s); the uniform source mislocates but does not misestimate a contribution of about 6 % of the heat of adsorption over the charge (Conradie et al., 2026, p. 8). |
| Constant effective properties $`k_{eff}`$, $`[\rho \hat c]_{eff}`$ | $`k_{eff}`$ from a parallel mixing rule; $`[\rho \hat c]_{eff}`$ taken as its average over the charge, $`2.69 \times 10^5`$ J/(m³ K). The steady solution contains only $`k_{eff}`$ (see H1). |
| Steel wall as a series resistance on the bath side | Conduction across the wall takes $`e^2/\alpha_w = 4`$ s (Conradie et al., 2026, p. 9), so the wall resistance is pseudo-steady. The reference also keeps the heat capacity of the wall; the 2D model does not (H4). |

### 3.2 Added in the 2D model (H1 to H4)

**H1. Pseudo-steady state at the peak.** At $`t^\ast`$,
$`[\rho \hat c]_{eff} \, \partial T/\partial t \simeq 0`$. Each transient mode decays with
$`\tau_j = R^2 [\rho \hat c]_{eff} / (k_{eff} \mu_j^2)`$. With $`R^2/\alpha_{eff} = 1375`$ s,
$`\tau_1 = 238`$ s for an imposed wall temperature (model A) and 381 s for $`\mathrm{Bi}_r = 3.9`$
(model B). The residual error is of order $`e^{-t^\ast/\tau_1} + \tau_1/t_q`$, with
$`t_q = q / |dq/dt| = 4580`$ to 4910 s at $`t^\ast`$, which gives 0.06 (model A) and 0.15 (model B)
(`results/source_time_scale.csv`); the transient check measured at most 4.7 %
([results.md](results.md), Section 4). Conradie et al. also observe a pseudo-stationary state from
about 800 s (2026, p. 15). $`[\rho \hat c]_{eff}`$ enters only through $`\tau_1`$ and the optional
accumulation term.

**H2. Frozen, axially uniform source.** The source is evaluated at $`t^\ast`$ and held constant;
since $`P`$ is uniform, it does not depend on $`z`$. The compression work is kept: over the charge it
is about one third of the heat of adsorption (11.3 against 31.5 kJ; Conradie et al., 2026, p. 14).
At $`t^\ast`$ the two terms are 9.17 and 4.87 kW/m³ (`results/julia_state_at_tstar.csv`). In the
semi-analytical version (Section 5.5) only the heat of adsorption varies with the local loading.

**H3. Inlet enthalpy neglected (base option).** Its weight is
$`\Pi = (\dot m / V) \hat c_{pg} R^2 / k_{eff} = 0.61`$, which does not vanish at steady state. With
$`\dot m \hat c_{pg}/V = 119`$ W/(m³ K), the term $`(\dot m \hat c_{pg}/V)(T_{H_2} - T)`$ is about
$`-1.05`$ kW/m³ on the axis ($`T = 306.45`$ K) and $`+0.92`$ kW/m³ at the wall ($`T = 289.85`$ K), against
$`q = 14.0`$ kW/m³. Since $`T(R) \lt T_{H_2} \lt T(0)`$, the inlet gas cools the core and warms the
periphery, so dropping the term overestimates the peak: H3 is conservative, but not negligible
(about 0.8 K at the centre, [results.md](results.md), Section 2). It is kept as an option
($`-\Pi \Theta`$ in Eq. M15).

**H4. Boundary conditions.** Model A: $`T = T_w`$ on all walls, with $`T_w = T(R, t^\ast)`$ from the
reference run (the limit $`U \to \infty`$). Model B: Robin conditions (Eq. M7) with
$`\mathrm{Bi}_r = U R/k_{eff} = 3.90`$ and $`\mathrm{Bi}_L = U_z L/k_{eff}`$. Taking $`U_z = U_r = U`$
gives $`\mathrm{Bi}_L = 30`$ for Test 13. This is an assumption: the 1D reference has no end caps.
At $`L/D = 3.85`$ the choice hardly matters ([results.md](results.md), Section 3). The steel wall is
a pure resistance; its heat capacity is neglected.

## 4. Mathematical model

### 4.1 Nomenclature

| Symbol | Meaning | Unit |
| --- | --- | --- |
| $`r`$, $`z`$ | radial and axial coordinates | m |
| $`R`$, $`L`$ | bed radius and length (inside the steel wall) | m |
| $`V = \pi R^2 L`$ | bed volume | m³ |
| $`t`$, $`t^\ast`$ | time; peak time (maximum of $`T(0, t)`$, end of charge) | s |
| $`T`$, $`\bar T`$, $`T_H`$ | temperature; volume mean; harmonic volume mean | K |
| $`T_\infty`$, $`T_{H_2}`$, $`T_w`$ | bath, inlet gas, imposed wall temperature (model A) | K |
| $`P`$ | pressure (uniform) | Pa |
| $`\rho_g`$, $`\bar\rho_g`$ | gas density, volume mean | kg/m³ |
| $`n_a`$, $`\bar n_a`$ | adsorbed amount, volume mean | mol/kg of carbon |
| $`\dot{\bar n}_a`$ | bed-average adsorption rate $`d\bar n_a/dt`$ at $`t^\ast`$ | mol/(kg s) |
| $`m_{ads}`$ | adsorbed hydrogen mass | kg |
| $`\dot m`$ | inlet mass flow rate | kg/s |
| $`\varepsilon_b`$ | bed porosity | – |
| $`\rho_s`$ | solid density | kg/m³ |
| $`\hat c_{ps}`$, $`\hat c_{pg}`$, $`\hat c_{vg}`$ | specific heats of solid and gas | J/(kg K) |
| $`k_s`$, $`k_g`$, $`k_{eff}`$ | conductivity of solid, gas, bed | W/(m K) |
| $`[\rho \hat c]_{eff}`$ | effective volumetric heat capacity | J/(m³ K) |
| $`\alpha_{eff} = k_{eff}/[\rho \hat c]_{eff}`$ | effective thermal diffusivity | m²/s |
| $`\Delta H`$ | isosteric heat of adsorption (positive) | J/mol |
| $`q`$, $`q_{ads}`$ | total volumetric heat source; heat of adsorption part | W/m³ |
| $`n_0`$, $`p_0`$, $`\alpha`$, $`\beta`$, $`b`$ | isotherm parameters | mol/kg, Pa, J/mol, J/(mol K), – |
| $`M_{H_2}`$, $`R_g`$ | molar mass of H2; gas constant | kg/mol, J/(mol K) |
| $`e`$, $`k_w`$ | steel wall thickness and conductivity | m, W/(m K) |
| $`h`$ | effective external heat-transfer coefficient | W/(m² K) |
| $`U`$, $`U_r`$, $`U_z`$ | overall coefficient; lateral; end caps | W/(m² K) |
| $`\mathrm{Bi}_r`$, $`\mathrm{Bi}_L`$ | radial and axial Biot numbers | – |
| $`\Pi`$ | inlet-enthalpy number | – |
| $`\xi`$, $`\eta`$, $`\varepsilon`$ | $`r/R`$, $`z/L`$, $`R/L`$ | – |
| $`\Theta`$, $`s`$ | dimensionless temperature and source | – |
| $`\mu_n`$, $`N_n`$, $`\Phi_n`$ | radial eigenvalues, norms, axial factors | – |

The gas constant is written $R_g$ to avoid confusion with the radius $R$.

### 4.2 Mass balances and gas law

With uniform pressure the mass balances are written for the whole bed:

```math
\frac{d m_{ads}}{dt} = (1-\varepsilon_b)\,\rho_s V M_{H_2}\,\frac{d\bar n_a}{dt}
\qquad \text{(M1)}
```

```math
\varepsilon_b V \frac{d\bar\rho_g}{dt} = \dot m - (1-\varepsilon_b)\,\rho_s V M_{H_2}\,\frac{d\bar n_a}{dt}
\qquad \text{(M2)}
```

The mean loading is the volume average of the local equilibrium loading:

```math
\bar n_a = \frac{1}{V}\int_V n_a\big(P, T(r,z)\big)\, dV
\qquad \text{(M3)}
```

The local ideal gas law $\rho_g = P M_{H_2}/(R_g T)$, averaged at uniform $P$, gives

$$
P = \bar\rho_g \frac{R_g}{M_{H_2}} T_H, \qquad
T_H = \left[\frac{1}{V}\int_V \frac{dV}{T}\right]^{-1}
\qquad \text{(M4)}
$$

The harmonic mean appears because the density, not the temperature, is averaged; Eq. M4 is
exact for uniform pressure.

Eqs. M1 to M4 are not solved here: $`P(t)`$, $`T`$ and $`\bar n_a`$ at $`t^\ast`$ come from the reference
run, and $`\dot{\bar n}_a`$ from the closed form of the course package (Section 4.6) or, as a
cross-check, from the reference run.

### 4.3 Momentum

No momentum equation is solved. The pressure is uniform in the bed,

$$
\nabla P = 0 \quad\Rightarrow\quad P = P(t)
\qquad \text{(M5)}
$$

so there is no pressure drop and no $\mathbf v \cdot \nabla T$ term (Section 3.1).

### 4.4 Energy balance and boundary conditions

The energy balance of the bed, in enthalpy form and with axial symmetry, is

```math
[\rho \hat c]_{eff}\frac{\partial T}{\partial t}
= k_{eff}\left[\frac{1}{r}\frac{\partial}{\partial r}\left(r\frac{\partial T}{\partial r}\right)
+ \frac{\partial^2 T}{\partial z^2}\right]
+ \rho_s(1-\varepsilon_b)\,\Delta H\,\frac{\partial n_a}{\partial t}
+ \frac{\dot m \hat c_{pg}}{V}\,(T_{H_2} - T)\,g(z)
+ \varepsilon_b\frac{dP}{dt}
\qquad \text{(M6)}
```

The terms on the right are conduction, heat of adsorption, inlet enthalpy (with
$`\frac{1}{L}\int_0^L g\,dz = 1`$) and compression work; without the axial term and with
$`g \equiv 1`$ it is the 1D model of the reference. Boundary conditions:

```math
\left.\frac{\partial T}{\partial r}\right|_{r=0} = 0, \qquad
-k_{eff}\left.\frac{\partial T}{\partial r}\right|_{r=R} = U_r\,(T - T_\infty)
\qquad \text{(M7a)}
```

```math
z = 0:\; +k_{eff}\frac{\partial T}{\partial z} = U_z\,(T - T_\infty), \qquad
z = L:\; -k_{eff}\frac{\partial T}{\partial z} = U_z\,(T - T_\infty)
\qquad \text{(M7b)}
```

The overall coefficient is the half-wall resistance in series with the external coefficient,

$$
U = \left[\frac{e/2}{k_w} + \frac{1}{h}\right]^{-1} = 35.8\ \text{W/(m}^2\text{K)}
\qquad \text{(M8)}
$$

with $U_r = U$ and, by H4, $U_z = U$. Model A replaces Eqs. M7 by $T = T_w$ on all walls.

### 4.5 Isotherm and isosteric heat

The adsorbed amount follows the modified Dubinin-Astakhov isotherm (Richard et al., 2009):

$$
n_a(P,T) = n_0 \exp\left[-\left(\frac{R_g T}{\alpha + \beta T}\right)^{b} \ln^{b}\frac{p_0}{P}\right]
\qquad \text{(M9)}
$$

Solving for $\ln P$ at constant loading gives

$$
\ln P = \ln p_0 - \frac{\alpha + \beta T}{R_g T}\left[\ln\frac{n_0}{n_a}\right]^{1/b}
\qquad \text{(M10)}
$$

The Clausius-Clapeyron relation $`\Delta H = -R_g\,[\partial \ln P / \partial (1/T)]_{n_a}`$ removes
the $`\beta`$ term (it does not depend on $`1/T`$) and leaves an isosteric heat that depends only on
the local loading:

$$
\Delta H(n_a) = \alpha\left[\ln\frac{n_0}{n_a}\right]^{1/b}
\qquad \text{(M11)}
$$

Since $`d\Delta H/\Delta H = -[b \ln(n_0/n_a)]^{-1}\, dn_a/n_a`$, $`\Delta H`$ changes little with the
loading near the end of charge. At $`t^\ast`$ the bed-average value is 4439 J/mol.

### 4.6 Effective properties and source

```math
k_{eff} = (1-\varepsilon_b)\,k_s + \varepsilon_b\,k_g, \qquad
[\rho \hat c]_{eff} = \rho_s(1-\varepsilon_b)\,\hat c_{ps} + \bar\rho_g\,\varepsilon_b\,\hat c_{pg}
+ \bar n_a\,\rho_s(1-\varepsilon_b)\,M_{H_2}\,\hat c_{vg}
\qquad \text{(M12)}
```

With H2, the source of the steady problem is

```math
q = \rho_s(1-\varepsilon_b)\,\Delta H\,\dot{\bar n}_a + \varepsilon_b \left.\frac{dP}{dt}\right|_{t^\ast}
\qquad \text{(M13)}
```

The first term is $`q_{ads}`$, the second the compression work. $`\dot{\bar n}_a`$ has two providers
([numerical_methods.md](numerical_methods.md), Section 2.5): by default the closed form
`third_party/dnadt/dnadt.py` of the course package (0-D lumped model of the tank, Xiao et al.),
evaluated unmodified at the reference state at $`t^\ast`$, whose equations come from the IPre work
of M. I. Pérez and M. Torres, as provided by F. Huerta; as a cross-check, the slope of
$`\bar n_a(t)`$ in the reference run (Eq. M1). At $`t^\ast`$ they give $`7.910 \times 10^{-3}`$ and $`7.823 \times 10^{-3}`$ mol/(kg s), 1.1 % apart
(`results/ndot_prof_vs_julia.csv`). The comparison table in [results.md](results.md), Section 2,
uses the source built from the reference run, to isolate the thermal model:
$`q = 9.17 + 4.87 = 14.03`$ kW/m³.

### 4.7 Performance metric

The metric is the hydrogen stored at the end of charge, from the 2D temperature field:

```math
\bar n_a = \frac{1}{V}\int_V n_a\big(P^\ast, T(r,z)\big)\,dV,
\qquad \text{stored H}_2 = (1-\varepsilon_b)\,\rho_s M_{H_2}\,\bar n_a\ \ \text{(kg/m}^3\text{ of bed)}
\qquad \text{(M14)}
```

and its ratio to the isothermal capacity $n_a(P^\ast, T_\infty)$.

### 4.8 Parameters of Test 13

Values in `analytical2d/params.py` (Conradie et al., 2026; Xiao et al., 2012; Richard et al.,
2009). $`[\rho \hat c]_{eff}`$ is the average over the charge.

| Geometry and bed | Value | Isotherm, gas, operation | Value |
| --- | --- | --- | --- |
| $`R`$, $`L`$ | 0.0469 m, 0.361 m | $`n_0`$, $`p_0`$ | 71.6 mol/kg, 1470 MPa |
| $`L/D`$, $`V`$ | 3.85, 2.4946 L | $`\alpha`$, $`\beta`$, $`b`$ | 3080 J/mol, 18.9 J/(mol K), 2 |
| $`\varepsilon_b`$, $`\rho_s`$ | 0.49, 517.6 kg/m³ | $`\hat c_{pg}`$, $`\hat c_{vg}`$ | 14 700, 10 134 J/(kg K) |
| $`\hat c_{ps}`$ | 825 J/(kg K) | $`M_{H_2}`$ | 2.0159 × 10⁻³ kg/mol |
| $`k_s`$, $`k_g`$, $`k_{eff}`$ | 0.646, 0.206, 0.430 W/(m K) | $`\dot m`$, $`t_{ch}`$ | 2.023 × 10⁻⁵ kg/s, 1042 s |
| $`[\rho \hat c]_{eff}`$ | 2.69 × 10⁵ J/(m³ K) | $`T_\infty`$, $`T_{H_2}`$, $`T_0`$ | 282.5 K, 297.6 K, 281.0 K |
| $`e`$, $`k_w`$ | 3.9 mm, 13 W/(m K) | $`P(t_{ch})`$ | 9.27 MPa |
| $`h`$, $`U`$ | 36, 35.8 W/(m² K) | $`\mathrm{Bi}_r`$, $`\mathrm{Bi}_L`$, $`\Pi`$ | 3.90, 30, 0.61 |

## 5. Reduced problem and analytical solution

### 5.1 Pseudo-steady Poisson problem

With H1 to H3, Eq. M6 becomes $k_{eff}\nabla^2 T + q = 0$. With $\xi = r/R$, $\eta = z/L$,
$\varepsilon = R/L$, $\Theta = k_{eff}(T - T_{ref})/(q_{ref} R^2)$ and $s = q/q_{ref}$
($T_{ref} = T_w$ in model A, $T_\infty$ in model B):

```math
\frac{1}{\xi}\frac{\partial}{\partial \xi}\left(\xi\frac{\partial \Theta}{\partial \xi}\right)
+ \varepsilon^2 \frac{\partial^2 \Theta}{\partial \eta^2} = -s(\xi)
\qquad \text{(M15)}
```

```math
\partial_\xi\Theta(0,\eta) = 0, \quad
\partial_\xi\Theta(1,\eta) = -\mathrm{Bi}_r\,\Theta(1,\eta), \quad
\partial_\eta\Theta(\xi,0) = \mathrm{Bi}_L\,\Theta(\xi,0), \quad
\partial_\eta\Theta(\xi,1) = -\mathrm{Bi}_L\,\Theta(\xi,1)
\qquad \text{(M16)}
```

with $`\mathrm{Bi}_r = U_r R/k_{eff}`$ and $`\mathrm{Bi}_L = U_z L/k_{eff}`$. With the H3 option, $`-\Pi\,\Theta`$
is added on the left of Eq. M15 and $`-\Pi\,\Theta_{H_2}`$ on the right, with
$`\Theta_{H_2} = k_{eff}(T_{H_2} - T_{ref})/(q_{ref}R^2)`$. With the accumulation option, $`q`$ is
replaced by $`q - [\rho \hat c]_{eff}\, d\bar T/dt`$.

### 5.2 Eigenfunctions and single series (model B)

$\Theta$ is expanded in the radial eigenfunctions $J_0(\mu_n \xi)$, orthogonal with weight $\xi$,
which satisfy the lateral condition when

```math
\mu_n J_1(\mu_n) = \mathrm{Bi}_r\,J_0(\mu_n), \qquad
N_n = \int_0^1 \xi J_0^2(\mu_n\xi)\,d\xi = \tfrac{1}{2}\left[J_0^2(\mu_n) + J_1^2(\mu_n)\right]
\qquad \text{(M17)}
```

Projecting Eq. M15 on each eigenfunction gives an ODE in $\eta$ with an exact solution
symmetric about $\eta = \frac12$ (the source does not depend on $\eta$), hence a single series:

```math
\Theta(\xi,\eta) = \sum_{n=1}^{\infty}\frac{\hat s_n}{\mu_n^2}\,\Phi_n(\eta)\,J_0(\mu_n\xi),
\qquad
\hat s_n = \frac{1}{N_n}\int_0^1 \xi\,s(\xi)\,J_0(\mu_n\xi)\,d\xi
\qquad \text{(M18)}
```

```math
\Phi_n(\eta) = 1 - \frac{\mathrm{Bi}_L\cosh\big(a_n(\eta - \frac12)\big)}{a_n\sinh(a_n/2) + \mathrm{Bi}_L\cosh(a_n/2)},
\qquad a_n = \frac{\mu_n}{\varepsilon} = \frac{\mu_n L}{R}
\qquad \text{(M19)}
```

For a uniform source, $\hat s_n = 2J_1(\mu_n)/\big(\mu_n[J_0^2(\mu_n) + J_1^2(\mu_n)]\big)$.

### 5.3 Model A closed form and limits

For model A ($`\mathrm{Bi}_r, \mathrm{Bi}_L \to \infty`$, so $`J_0(\mu_n) = 0`$, and $`s \equiv 1`$),
Eqs. M18 and M19 reduce to

```math
T(r,z) = T_w + \frac{q R^2}{k_{eff}}\sum_{n=1}^{\infty}\frac{2}{\mu_n^3 J_1(\mu_n)}
\left[1 - \frac{\cosh\big(\mu_n(z - L/2)/R\big)}{\cosh\big(\mu_n L/(2R)\big)}\right]
J_0\!\left(\mu_n\frac{r}{R}\right)
\qquad \text{(M20)}
```

with its maximum on the axis at mid-height. Two limits check the solution:

- infinite cylinder ($`L/D \to \infty`$): $`\Delta T_{max} = q R^2/(4 k_{eff})`$;
- adiabatic end caps ($`\mathrm{Bi}_L = 0`$, $`\Phi_n \equiv 1`$), uniform source:
  $`\Theta = (1 - \xi^2)/4 + 1/(2\mathrm{Bi}_r)`$, the steady 1D profile with a convective wall.

The axial sum is done in closed form, which is why the series converges fast.

### 5.4 Stable evaluation

For large $`n`$, $`a_n`$ reaches $`10^3`$ to $`10^4`$ and $`\cosh a_n`$ overflows in double precision. With
$`x = \eta - \frac12`$, $`E = e^{-a_n}`$ and $`D = a_n(1-E) + \mathrm{Bi}_L(1+E)`$, Eq. M19 and its
axial mean are evaluated as

```math
\Phi_n(\eta) = 1 - \mathrm{Bi}_L\,\frac{e^{a_n(|x| - 1/2)} + e^{-a_n(|x| + 1/2)}}{D},
\qquad
\bar\Phi_n = \int_0^1 \Phi_n\,d\eta = 1 - \frac{2\,\mathrm{Bi}_L(1-E)}{a_n D}
\qquad \text{(M21)}
```

in which every exponent is $\le 0$. The H3 option changes only the eigenvalue of each mode,
$\lambda_n = \mu_n^2 + \Pi$, and $a_n = \sqrt{\lambda_n}/\varepsilon$.

### 5.5 Loading-dependent heat of adsorption (semi-analytical)

In model B the source may vary with $`\xi`$. Given $`P^\ast`$, $`dP/dt|_{t^\ast}`$ and
$`\dot{\bar n}_a`$, the loading and the isosteric heat are evaluated with the axially averaged
temperature $`\bar T(\xi) = \int_0^1 T\,d\eta`$, while the adsorption rate stays uniform:

```math
n_a(\xi) = n_a\big(P^\ast, \bar T(\xi)\big), \qquad
q(\xi) = \rho_s(1-\varepsilon_b)\,\Delta H\big(n_a(\xi)\big)\,\dot{\bar n}_a
+ \varepsilon_b\left.\frac{dP}{dt}\right|_{t^\ast}
\qquad \text{(M22)}
```

with $\Delta H$ from Eq. M11. Since $\bar T$ depends on $q$ through Eq. M18, this is a fixed point,
solved by direct iteration ([numerical_methods.md](numerical_methods.md), Section 2.4).

## 6. References

- Conradie, K., Blanco, E., Huerta, F. (2026). A realistic one-dimensional heat transfer model of
  hydrogen charge-discharge cycles in storage tanks with porous adsorbents. Manuscript,
  Pontificia Universidad Católica de Chile. Code: HydrogenAdsorption.jl,
  https://doi.org/10.5281/zenodo.22769250.
- Richard, M.-A., Bénard, P., Chahine, R. (2009). Gas adsorption process in activated carbon over
  a wide temperature range above the critical point. Part 1: modified Dubinin-Astakhov model.
  *Adsorption* 15, 43-51.
- Xiao, J., Wang, J., Cossement, D., Bénard, P., Chahine, R. (2012). Finite element model for
  charge and discharge cycle of activated carbon hydrogen storage. *International Journal of
  Hydrogen Energy* 37, 802-810.
