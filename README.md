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
- Derivation: `docs/model_2D_derivation.tex`; report draft: `docs/main.tex`.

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
```

writes the tables to `results/*.csv` and the figures to `figures/*.pdf` (+ `.png`).
`notebooks/results.ipynb` shows the same tables and figures (saved with outputs).

## Reference data (HydrogenAdsorption.jl)

The Julia code is only read, never modified. Version used:
`Kieraan-HydrogenAdsorption.jl-bcb7a29` (Test 13 charge outputs, geometry R = 0.0469 m,
L = 0.361 m). By default the outputs are read from

```
../Kieraan-HydrogenAdsorption.jl-bcb7a29/outputs/
```

relative to this folder. Set the environment variable `JULIA_OUTPUTS` to use another folder,
e.g. in PowerShell `$env:JULIA_OUTPUTS = "D:\path\to\outputs"`.

Files used: `charge_temperature_profiles.csv`, `charge_timeseries_data.csv`,
`charge_mass_profiles.csv`, `extra/t13_base/summary.csv` (1-s dense output, also the
source history of the transient solver) and `extra/t13_base/meta.txt` (Julia run times).

## Layout

```
analytical2d/   params, isotherm, eigen, series, fd, transient, reference, study
tests/          pytest suite
scripts/        result generation
notebooks/      results.ipynb
results/        generated CSV (committed)
figures/        generated figures (committed)
docs/           LaTeX derivation and report
prototypes/     early verification scripts (reference only)
```
