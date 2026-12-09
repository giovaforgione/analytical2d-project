# 2D analytical model of the thermal peak in H₂ adsorption tanks

Course project IIQ3843 (PUC Chile), Project 24. This project derives and verifies a steady 2D
$(r, z)$ Fourier-Bessel solution for the temperature field of an activated-carbon hydrogen tank at
the end of charge, and compares it with the 1D reference code `HydrogenAdsorption.jl` (Conradie et
al., 2026). The 2D model gives the peak in about a millisecond and shows when axial conduction
through the end caps matters.

![Main result](figures/main_profile_and_LD_effect.png)

*Main figure. (a) Radial temperature at mid-height at the end of charge ($`t^\ast = 1042`$ s) for
Test 13: the 1D reference (black) and the 2D series. Model A (imposed wall temperature) is 1.33 K
above the reference at the centre, +8.0 % on the centre-to-wall difference (17.93 against
16.60 K). Model B (convective walls) has +7.9 % on the difference, but its wall is 1.8 K too warm
(no steel-wall heat capacity). (b) Peak temperature rise of the 2D model divided by the 1D
value, against the aspect ratio at fixed radius and source. Above $`L/D \approx 2`$ the 1D peak is
within 2 % (model A); at $`L/D = 1`$ the end caps lower the peak by 20 %, at $`L/D = 0.5`$ by about
60 % (model A) or 52 % (model B). Test 13 ($`L/D = 3.85`$) is effectively 1D. Sources:
`results/h3_accumulation_table.csv`, `results/LD_sensitivity.csv`.*

## Technology and its impact on the energy transition

In 2024 Chilean copper mining emitted 12 861 kt CO₂-eq; 55 % were direct emissions, from fuel
burnt at the mine sites (Cochilco, 2025, p. 2). Diesel caused 93.3 % of these direct emissions
(p. 8), mostly in the haul trucks and loading equipment of open-pit mines, which account for 82 %
of the direct emissions (p. 2). Fuel use per unit of copper rose from 13.8 to 17.7 PJ per million
tonnes of fine copper between 2014 and 2024 (p. 7). Electricity is different: Cochilco projects that 98.6 % of the sector's
electricity will be renewable by 2030 (Cochilco, 2026, p. 3). Diesel haulage is the part of the
sector's emissions that the grid will not remove, and hydrogen made with renewable electricity is
one way to address it. An energy-system model of Chile assigns hydrogen to long-haul trucks
(Ferrada et al., 2023, p. 1). Hydrogen haul trucks have reached field demonstration: a mining truck
with a 290 t payload and a 2 MW hybrid fuel-cell and battery powertrain (Lokar et al., 2026, p. 7),
unveiled in May 2022 at the Mogalakwena mine in South Africa (Anglo American, 2022), and, in Chile,
a haul train with 100 to 200 kW fuel cells tested at high altitude (Lokar et al., 2026, p. 7).

Storing the hydrogen on the vehicle is one of the bottlenecks. Activated carbon stores hydrogen at
moderate pressure (about 9 MPa in the test used here), but the charge releases the heat of
adsorption plus the compression work of the gas, and the packed bed conducts heat poorly
($k_{eff} \approx 0.43$ W/(m K)). The centre of the bed heats up and holds less hydrogen than the
cooled periphery (Conradie et al., 2026). Sizing a tank, or choosing how thin its tubes must be,
comes down to predicting this hot spot quickly.

## Gap, modification and main result

**Gap.** CFD and finite-element models resolve the $`(r, z)`$ field, with 2100 cells
(Hermosilla-Lara et al., 2007, p. 5), 1452 triangular elements (Xiao et al., 2012b, p. 7), or
about $`3 \times 10^4`$ elements for each geometry of a recent aspect-ratio study with $`L/D`$ from
0.35 to 7.8 (Gautam et al., 2026, pp. 1 and 11); every geometry is a separate transient run.
Lumped models are reported up to 126 times faster than CFD (cited by Conradie et al., 2026, p. 4)
but give no temperature field. The 1D radial model of Conradie et al. simulates a cycle in about
48 s (p. 10) but neglects axial conduction, which is justified for their slender test tank
($`L/D = 3.85`$) and not for short, wide vessels. Eigenfunction solutions for conduction in
cylinders with internal heat sources are classical (Srivastava et al., 2021; Dalir and Nourazar,
2014). None was found applied to the thermal peak of an adsorption tank.

**Modification.** The Julia solver is not changed. A separate Python module, `analytical2d/`,
reads the reference outputs at the peak time and solves the steady 2D conduction problem with the
frozen source: a single Fourier-Bessel series with imposed wall temperature (model A) or convective
lateral wall and end caps (model B), options for the inlet enthalpy and the stored heat, and a
loading-dependent heat of adsorption solved by fixed-point iteration. The bed-average adsorption
rate comes from the closed form of the course package (`third_party/dnadt/dnadt.py`, unmodified),
with the reference run as a cross-check. A 2D transient finite-volume solver checks the
pseudo-steady assumption.

**Main result.** At Test 13 the 2D model reproduces the reference centre-to-wall difference within
+8.0 % (model A); freezing the source at $`t^\ast`$ costs at most 4.7 %. The stored hydrogen, the
performance metric, agrees with the reference within 0.4 %. The conclusions below summarise the
rest; details in [results.md](results.md).

## Repository map

Original code, used unmodified:

- `HydrogenAdsorption.jl` (base case), Conradie, Blanco and Huerta, commit `bcb7a29`,
  https://doi.org/10.5281/zenodo.22769250. It is **not** in this repository; only its output
  files are bundled, read-only, in `data/julia_t13_bcb7a29/` (provenance in its
  [README](data/julia_t13_bcb7a29/README.md)). `scripts/julia/` holds verbatim copies of the two
  Julia scripts of the reference run.
- `third_party/dnadt/dnadt.py`: closed-form adsorption rate of the course package, byte-identical
  copy ([NOTICE](third_party/dnadt/NOTICE.md)).

Written for this project (everything else):

| Path | Content |
| --- | --- |
| `README.md` | this file |
| [model.md](model.md) | physical model, scheme, assumptions, equations, analytical solution |
| [numerical_methods.md](numerical_methods.md) | numerical methods of the base code and of the 2D module, stability, verification |
| [results.md](results.md) | base case against new case, sensitivity, checks, performance metric |
| `analytical2d/` | Python package: `params`, `isotherm`, `eigen`, `series`, `fd`, `transient`, `ndot`, `source`, `reference`, `performance`, `study` |
| `scripts/` | `make_all.py` and one script per group of results |
| `tests/` | pytest suite (123 tests) |
| `results/` | generated tables (CSV) |
| `figures/` | generated figures (PDF and PNG; scheme also SVG) |
| `data/julia_t13_bcb7a29/` | bundled reference outputs (read-only) |
| `docs/model_2D_derivation.tex` | full derivation of the series solution |
| `notebooks/results.ipynb` | read-only view of the tables and figures |
| `prototypes/` | early verification scripts, kept for reference |

## How to reproduce

**Environment.** Python 3.11 or newer (tested with 3.13). Dependencies are in `requirements.txt`
(numpy, scipy, pandas, matplotlib, pytest).

```powershell
python -m venv .venv
.venv\Scripts\Activate.ps1
pip install -r requirements.txt
```

**Base case.** The reference run is bundled in `data/julia_t13_bcb7a29/`, so nothing has to be
run in Julia. It was produced with `HydrogenAdsorption.jl` commit `bcb7a29` and Julia 1.13.3 by
the script `extra_runs2.jl` (`run_cycle(13)`, all defaults), run on 7 November 2026 in the
package folder with

```powershell
julia --project=. -e "using Pkg; Pkg.instantiate()"
$env:GKSwstype = "100"; julia --project=. extra_runs2.jl
```

The three `charge_*.csv` files come from `julia --project=. finite_model_xiao.jl` of the same
package (16 November 2026). Details and file hashes: [data/julia_t13_bcb7a29/README.md](data/julia_t13_bcb7a29/README.md).
To use another set of outputs, set `JULIA_OUTPUTS` to that folder.

**New case and all tables and figures.**

```powershell
pytest
```

```powershell
python scripts/make_all.py
```

`make_all.py` runs the six scripts below in order and writes `results/*.csv` and `figures/*`.
Regenerating gives the same files, except the timings in `results/computational_cost.csv`. On a
laptop `make_all.py` takes about 35 s and `pytest` about 25 s. In a fresh clone, 7 of the 123
tests are skipped: they compare the bundled outputs with the original Julia folder, which is
not part of this repository.

| Figure | Script | Command |
| --- | --- | --- |
| Main figure, physical scheme | `scripts/make_readme_figures.py` | `python scripts/make_readme_figures.py` |
| Fig. 1, 2, 3, 4 of results.md (`fig1`, `fig2`, `fig3`, `fig5`) | `scripts/make_phase1_results.py` | `python scripts/make_phase1_results.py` |
| Fig. 5, 9 of results.md (`fig7`, `fig9`), `fig6` | `scripts/make_phase1b_results.py` | `python scripts/make_phase1b_results.py` |
| `phase2_dH_radial.png` (check plot) | `scripts/make_phase2_results.py` | `python scripts/make_phase2_results.py` |
| Fig. 6 of results.md (`ndot_prof_vs_julia`) | `scripts/make_prof_results.py` | `python scripts/make_prof_results.py` |
| Fig. 7, 8 of results.md (`fig10`, `fig11`) | `scripts/make_checks_results.py` | `python scripts/make_checks_results.py` |

Each script also writes the tables listed in its docstring. Run them from the repository root.

## Verification

- Series against an independent finite-volume solver: largest difference $1.8 \times 10^{-4}$ of
  $\Theta_{max}$ (model A) and below $7 \times 10^{-5}$ (model B) on a 200 × 400 grid; grid
  refinement order 1.94 to 2.00.
- Steady energy balance: error $-0.10$ % for the model A series, below $10^{-6}$ for model B,
  round-off for the finite-volume solver, all below the 1 % criterion. The transient solver
  conserves energy to round-off.
- Analytical limits (infinite cylinder, adiabatic end caps, 1D closed form with inlet enthalpy).
- 123 pytest tests, all passing.

Details: [numerical_methods.md](numerical_methods.md), Section 4.

## Conclusions, limitations and future work

**Conclusions.**

* The 2D field at the end of charge is computed with a single Fourier–Bessel series in a few milliseconds, and it agrees with a finite-volume solver and with the energy balance.
* Compared with the 1D model at Test 13, model A gives a centre-to-wall difference 8.0 % too large (1.33 K at the centre). About 0.8 K of this comes from neglecting the inlet enthalpy (H3), which makes the model conservative.
* Model B is 3.15 K too warm at the centre: 1.8 K because its wall is too warm (no heat capacity of the steel), the rest is the same error as model A.
* For L/D above about 2 a 1D radial model is enough to predict the peak. In shorter tanks the cooling of the end caps lowers the peak a lot.
* The stored hydrogen is much less sensitive: +0.8 % with cooled instead of adiabatic end caps at Test 13, +5.2 % at L/D = 0.5.
* At truck scale a single vessel of 0.1–0.5 m³ is far from the pseudo-steady regime; keeping the rise below 20 K needs tubes of 3.6–4.9 cm radius.

**Limitations.**

- Pseudo-steady state and source frozen at $`t^\ast`$: the model gives the peak, not the history.
- No inlet hot spot: the source is uniform along $`z`$ and the inlet enthalpy, when kept, is spread
  over the volume.
- Uniform adsorption rate; only the heat of adsorption varies with the loading.
- No thermal inertia of the steel wall; it explains the 1.8 K at the wall of model B.
- $`\mathrm{Bi}_L`$ is assumed ($`U_z = U`$); there are no end-cap data for this tank.
- One test case only, and the reference itself carries the uncertainty of its fitted external
  heat-transfer coefficient.
- Truck-scale numbers are indicative: the tube bundle itself is not simulated.

**Future work.**

- Steel-wall inertia as a lumped capacity in the boundary condition.
- A CFD cross-check of the 2D field for a short vessel.
- Experiments with end-cap temperature data to fix $`\mathrm{Bi}_L`$.
- An inlet distribution $`g(z)`$ to describe the hot spot near the inlet.
.

**Acknowledgement.** The closed-form adsorption rate (`third_party/dnadt/dnadt.py`, used
unmodified) and its equations come from the IPre work of M. I. Pérez and M. Torres, as provided by
F. Huerta.

## References

- Anglo American (2022). Anglo American unveils a prototype of the world's largest
  hydrogen-powered mine haul truck - a vital step towards reducing carbon emissions over time.
  Press release, Anglo American plc, 6 May 2022.
  https://www.angloamerican.com/media/press-releases/2022/06-05-2022
- Cochilco (2025). Emisiones de gases de efecto invernadero asociadas a la minería del cobre al año
  2024. Dirección de Estudios y Políticas Públicas, DEPP 24/2025.
- Cochilco (2026). Proyección de consumo de la energía eléctrica de la minería del cobre chilena en
  el contexto de la transición energética, período 2025-2034. DEPP 03/2026.
- Conradie, K., Blanco, E., Huerta, F. (2026). A realistic one-dimensional heat transfer model of
  hydrogen charge-discharge cycles in storage tanks with porous adsorbents. Manuscript,
  Pontificia Universidad Católica de Chile. Code: https://doi.org/10.5281/zenodo.22769250.
- Dalir, N., Nourazar, S. S. (2014). Analytical solution of the problem on the three-dimensional
  transient heat conduction in a multilayer cylinder. *Journal of Engineering Physics and
  Thermophysics* 87, 89-97.
- Ferrada, F., Babonneau, F., Homem-de-Mello, T., Jalil-Vega, F. (2023). The role of hydrogen for
  deep decarbonization of energy systems: A Chilean case study. *Energy Policy* 177, 113536.
- Gautam, Belfkira, Z., Belmabkhout, Y., Zaabout, A. (2026). Impact of reactor aspect ratio on
  hydrogen charging-discharging performance in adsorbent-packed beds for mobile applications under
  cryogenic conditions. *Energy Conversion and Management* 354, 121269.
- Hermosilla-Lara, G., Momen, G., Marty, P. H., Le Neindre, B., Hassouni, K. (2007). Hydrogen
  storage by adsorption on activated carbon: Investigation of the thermal effects during the
  charging process. *International Journal of Hydrogen Energy* 32, 1542-1553.
- Lokar, N., Muñoz Ortiz, M., Rachah, A., Ahmed, T., Vinge Fanavoll, E., Ma, X., Likozar, B.
  (2026). The role of hydrogen in mining decarbonisation. *Renewable and Sustainable Energy
  Reviews* 226, 116447.
- Srivastava, H. M., Kung, K.-Y., Lee, S.-F., Lin, S.-D. (2021). Analytic solutions of the
  cylindrical heat equation with a heat source. *Russian Journal of Mathematical Physics* 28,
  545-552.
- Xiao, J., Wang, J., Cossement, D., Bénard, P., Chahine, R. (2012a). Finite element model for
  charge and discharge cycle of activated carbon hydrogen storage. *International Journal of
  Hydrogen Energy* 37, 802-810.
- Xiao, J., Hu, M., Cossement, D., Bénard, P., Chahine, R. (2012b). Finite element simulation for
  charge-discharge cycle of cryo-adsorptive hydrogen storage on activated carbon. *International
  Journal of Hydrogen Energy* 37, 12947-12959.

## AI-use declaration

Signed declaration: [docs/ai/AI_declaration.pdf](docs/ai/AI_declaration.pdf)

Prompts used to produce the draft documents: [docs/ai/AI_prompts.pdf](docs/ai/AI_prompts.pdf)

Instructions given to Claude Code for the model and code validation: [CLAUDE.md](CLAUDE.md)

Tools: Claude Code (code, documentation, figures, scheme, first drafts of the documents) and
Claude on claude.ai (planning, review of the derivation, prompts for Claude Code).
I reviewed, edited and verified all content; verification methods are listed in the declaration.