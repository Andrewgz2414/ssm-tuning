# Usage

Run every command from the repository root. Installation and a quick start are in the [README](../README.md). On a
laptop, one loss evaluation takes about 0.15 s on all three datasets and about 0.02 s on RCE alone.

## Tuning: `scripts/run_tuning.py`

| option | default | meaning |
|---|---|---|
| `--set` | W26 | triangle set to start from: W26 (Williams 2026, 3 triangles) or CP26 (Czarnecki & Pincus 2026, 4 triangles) |
| `--runs` | multistart | comma-separated optimizers: `multistart` (L-BFGS-B from the start point, then from Sobol points until the budget is used), `local` (L-BFGS-B), `cmaes`, `powell`, `direct`, `de_seed<N>` (differential evolution) |
| `--budget` | 5000 | loss evaluations per optimizer (L-BFGS-B may overshoot by one gradient, about 10) |
| `--ratio` | 6.667 | f1/f0 |
| `--co2-share` | 0.465 | f2; 0 leaves the CO2 term out |
| `--constraint` | free | `free`, `soft` or `hard` constraint on the ν0 in `--nu0-constrained` (soft if only `--nu0-lambda` is given) |
| `--nu0-lambda` | 0.1 with soft | strength λ of the soft penalty; above 100 the optimizers can stall, use `hard` |
| `--nu0-sigma` | 36.875 | ν0 shift [cm⁻¹] that costs λ (half the SSM grid spacing) |
| `--nu0-constrained` | nu0_co2,nu0_h2o-vr | which ν0 the constraint applies to (old name: `--nu0-penalized`) |
| `--fixed` | | parameters held at their start value, e.g. `nu0_co2` |
| `--start` | | a `_runs.json` whose final parameters are the start point (warm start) |
| `--datasets` | ckdmip,rfmip,rce | datasets to tune on; `rce` alone is about 7x faster |
| `--seed` | 0 | seed of multistart and CMA-ES |
| `--slices` | off | also write 1-D slices of C through the final parameters (for the `slices` step of the analysis) |
| `--out` | runs | output folder |

Parameters are ν0, l and log10 κ0 of every triangle (9 for W26, 12 for CP26), searched within the bounds in
[src/ssm_tuning/tune.py](../src/ssm_tuning/tune.py). Each run writes three files, named by a tag that encodes the
settings (e.g. `W26_multistart_s0_r6.67_lam0_b5000`):

- `<tag>_runs.json`: settings, split, the default and final parameters, and the training and test scores of every optimizer. Test scores include C, C_paper, the three RMSE terms and C per dataset.
- `<tag>_evaluations.csv`: one row per loss evaluation, with the run, C + P, C, P, C per dataset and the parameters.
- `<tag>_slices.csv`: only with `--slices`.

To run several settings at once, start several processes (on a laptop, at most as many as it has performance
cores) and set `HDF5_USE_FILE_LOCKING=FALSE` so they can read the same files:

```bash
export HDF5_USE_FILE_LOCKING=FALSE
for r in 1 6.66667 26.6667; do python scripts/run_tuning.py --ratio $r --budget 2000 & done; wait
```

### Weights

The tuning normalizes the weights to f0 + f1 + f2 = 1 and sets them with two numbers:

- `--ratio` = f1/f0, the heating weight over the flux weight (paper: 6.67)
- `--co2-share` = f2 (paper: 1/2.15 = 0.465)

Only the ratios move the minimum. To compare runs with different weights, use C_paper, the cost at the paper's
weights, which every run stores.

### Constraint on the band centres

`--constraint` sets what happens to the CO2 and H2O vib-rot band centres: `free` tunes them, `hard` holds them at
their published values, and `soft` adds a penalty P = λ Σ ((ν0 − ν0_default)/σ)² that keeps them close. With `soft` the
optimizer minimizes C + P; C is stored separately. Hard is the limit of soft for λ → ∞
([examples/soft_equals_hard/](../examples/soft_equals_hard/)).

### Training and test profiles

Each dataset is split 50/50 by *profile*, not by column (seed 0). The variants of a profile
share temperature, H2O and O3, so a column-level split would leak. The profile groups are each CKDMIP evaluation set,
all RFMIP experiments together, and both RCE variants together. The split is the same for every run and every
`--datasets` choice.

### On a Slurm cluster

The jobs in `slurm/` run the final round, for any constraint. How to submit them is in the
[worked example](../examples/final_parameters/README.md).

## Analysis: `analysis/`

`analyze_runs.py` turns a folder of runs into tables and figures. It takes the shipped folders in `results/` or your own
`runs/`:

```bash
python analysis/analyze_runs.py results/ratio_sweep                                   # every step the folder has data for
python analysis/analyze_runs.py runs --steps summary                                  # only the table of runs
python analysis/analyze_runs.py results/ratio_sweep --steps tradeoff --lam 0 --y forcing_co2
```

[analyze_runs.ipynb](../analysis/analyze_runs.ipynb) has the same code as a notebook, with an explanation of every step and how
to read every figure. Start there if you are new to the results.

| step | what it does | writes |
|---|---|---|
| `summary` | table of all runs: settings, train/test C_paper, RMSE terms, final ν0 | `summary.csv`, `summary.md` |
| `metrics` | recomputes the test errors with other measures: MAE, bias, median and 95th percentile of the absolute error, error std, skill against the default triangles | `error_metrics.csv` |
| `tradeoff` | one error against another over the runs; colour = f1/f0, shape = λ. Options `--x`, `--y`, `--metric`, `--lam` | `figures/tradeoff_*` |
| `ratio` | test errors, C_paper and the final CO2 ν0 against f1/f0, a line per λ | `figures/vs_ratio` |
| `history` | best loss so far against the number of evaluations (needs the evaluation logs) | `figures/history` |
| `slices` | sensitivity of C to each parameter (needs a run made with `--slices`) | `figures/<tag>_slices`, `<tag>_sensitivity.csv` |

`bash analysis/make_results.sh` rebuilds every table and figure in `results/`. Figures are written as PDF and PNG in the style of
`paper.mplstyle`.

## Using the package from Python

```python
import numpy as np
from pyrte_rrtmgp.rrtmgp import GasOptics
from pyrte_rrtmgp.rrtmgp.data_files import GasOpticsFiles
from ssm_tuning.loss import load_states, radiative_quantities, ssm_loss
from ssm_tuning.tune import BASES, to_triangles

atm = load_states()                                   # CKDMIP, 400 columns (or load_states(path) for another file)
ref = radiative_quantities(GasOptics(gas_optics_file=GasOpticsFiles.LW_G256), atm)
C, terms = ssm_loss(BASES["W26"], atm, ref)           # 12.13 and its RMSE terms

# parameter vector: [nu0, l, log10 kappa0] per triangle (W26: co2, h2o-rot, h2o-vr)
x = [661.0, 12.0, np.log10(110.0), 0.0, 64.0, np.log10(282.0), 1600.0, 52.0, np.log10(24.0)]
C_new, _ = ssm_loss(to_triangles(np.array(x), BASES["W26"]), atm, ref)
```
