# analytical2d – 2D analytical model of H₂ adsorption tanks

Course project IIQ3843 (PUC Chile), Project 24. Steady 2D (r, z) analytical and
semi-analytical thermal model of an activated-carbon H₂ tank at the end of charge, verified
against a finite-volume solver and compared with the 1D reference code
`HydrogenAdsorption.jl` (Conradie et al.), Test 13.

- Model A: imposed wall temperature, uniform source (closed-form single series).
- Model B: Robin walls (Bi_r, Bi_L), general radial source s(ξ).
- Options: inlet-enthalpy term (H3, number Π) and accumulation correction q − [ρc]eff dT̄/dt.
- Transient 2D finite-volume solver (Crank–Nicolson) driven by the Julia source history,
  used to quantify the pseudo-steady assumption vs L/D; computational cost; indicative
  truck-scale design example.
- Derivation: `docs/model_2D_derivation.tex` (the report is delivered separately).

## Install

Python ≥ 3.11.

```
pip install -r requirements.txt
```

## Tests

```
pytest
```

The tests in `tests/test_reference.py` need the Julia outputs (see below) and are skipped
if they are not found.

## Reproduce the results

```
python scripts/make_phase1_results.py
python scripts/make_phase1b_results.py        # or e.g. ... 1 2  for selected tasks
python scripts/make_phase2_results.py         # loading-dependent dH (provisional Julia rate)
```

writes the tables to `results/*.csv` and the figures to `figures/*.pdf` (+ `.png`).
`notebooks/results.ipynb` shows the same tables and figures (saved with outputs).

## Reference data (HydrogenAdsorption.jl)

The Julia code is only read, never modified. Version used:
`Kieraan-HydrogenAdsorption.jl-bcb7a29` (Test 13, geometry R = 0.0469 m, L = 0.361 m).
The output files the package needs are bundled in `data/julia_t13_bcb7a29/` (read-only,
byte-identical copy of `Kieraan-HydrogenAdsorption.jl-bcb7a29/outputs/`), so a fresh clone
runs all tests and scripts without the Julia folder.

Files: `charge_temperature_profiles.csv`, `charge_timeseries_data.csv`,
`charge_mass_profiles.csv`, `extra/t13_base/summary.csv` (1-s dense output, also the source
history of the transient solver) and `extra/t13_base/meta.txt` (Julia run times).

To use another set of Julia outputs, set the environment variable `JULIA_OUTPUTS` to that
folder (same structure), e.g. in PowerShell

```
$env:JULIA_OUTPUTS = "..\Kieraan-HydrogenAdsorption.jl-bcb7a29\outputs"
```

If the original folder sits next to this repository, `pytest` also checks that the bundled
copy is identical to it.

## Layout

```
analytical2d/   params, isotherm, eigen, series, fd, transient, ndot, source, reference, study
tests/          pytest suite
scripts/        result generation
notebooks/      results.ipynb
results/        generated CSV (committed)
figures/        generated figures (committed)
data/           bundled Julia reference outputs (read-only)
docs/           LaTeX derivation of the model
prototypes/     early verification scripts (reference only)
```
