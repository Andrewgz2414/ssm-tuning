# ssm-tuning

Tune the triangle parameters of the RTE **simple spectral model (SSM)** for longwave gas optics against
RTE-RRTMGP, using the cost function of Czarnecki & Brath (2026, Eq. 3), and explore how the choice of loss
weights changes the result.

The SSM describes absorption by H2O and CO2 with a few "triangles" in log-absorption space. Each triangle has a
band centre ν0, a width l and a peak strength κ0. This package fits those parameters, with any of six optimizers,
to RRTMGP fluxes, heating rates and CO2 forcing on three sets of atmospheric profiles (CKDMIP, RFMIP, RCE). It
also ships the results of about 130 tuning runs, the scripts to analyse them, and a write-up of what they show
([docs/RESULTS.md](docs/RESULTS.md)).

Everything runs on a laptop: one loss evaluation takes about 0.15 s on all three datasets (about 0.02 s on RCE
alone), so a quick tune takes seconds and a full one 10-15 minutes.

## Install

The SSM is not in a pyRTE-RRTMGP release yet. Install pyRTE-RRTMGP from the commit these results were made with,
then this package. You need [conda](https://github.com/conda-forge/miniforge) (miniforge recommended).

```bash
git clone https://github.com/Andrewgz2414/ssm-tuning.git
cd ssm-tuning
conda env create -f environment.yml
conda activate ssm-tuning
python -m pip install --no-build-isolation --no-cache-dir "pyrte_rrtmgp @ git+https://github.com/Andrewgz2414/pyRTE-RRTMGP@91dddf02554e189b11b46cc163e25b29eb2debd5"
python -m pip install -e .
pytest
```

`pip install pyrte_rrtmgp` compiles a small C++ extension against the `rte_rrtmgp` conda package, which
`environment.yml` provides together with the compilers. The first run downloads the RRTMGP data files
(about 100 MB) into pyRTE-RRTMGP's cache. `pytest` takes a few seconds and checks the install against a stored run.

## Quick start

```bash
python -m ssm_tuning.loss                                    # loss of the published triangles on CKDMIP (2 s)
python scripts/run_tuning.py --datasets rce --budget 200     # a first tune on the small RCE set (about 6 s)
python scripts/run_tuning.py                                 # W26, paper weights, all data, 5000 evaluations (~12 min)
python analysis/summarize_runs.py runs                       # table of your runs
python analysis/plot_tradeoff.py results/ratio_sweep --lam 0 # a figure from the shipped results
```

Or open [notebooks/quickstart.ipynb](notebooks/quickstart.ipynb), which walks through the loss, a short tune and
the shipped results, and shows how to score your own triangle parameters.

## The loss

For a set of triangle parameters, the SSM and RRTMGP LW_G256 compute, on each profile:

- net longwave flux F (down − up) at every level [W m⁻²]
- heating rate H from the flux divergence [K day⁻¹]
- top-of-atmosphere forcing of 8×CO2 [W m⁻²]

The cost is

    C = f0 RMSE(F) + f1 RMSE(H) + f2 RMSE(forcing_CO2)

computed on each dataset and averaged over the datasets with equal weight. The paper's weights are
f0 = 0.15, f1 = f2 = 1. The tuning normalizes them to f0 + f1 + f2 = 1 and sets them with two numbers:

- `--ratio` = f1/f0, the heating weight over the flux weight (paper: 6.67)
- `--co2-share` = f2 (paper: 1/2.15 = 0.465)

Only the ratios move the minimum. To compare runs with different weights, use **C_paper**, the cost at the
paper's weights, which every run stores. Select on training C_paper and report test C_paper.

Optionally, `--nu0-lambda` adds a soft penalty P = λ Σ ((ν0 − ν0_default)/σ)² that keeps the band centres near
their published values. The optimizer minimizes C + P; C is stored separately.

**Train/test split.** Each dataset is split 50/50 by *profile*, not by column (seed 0). The variants of a profile
share temperature, H2O and O3, so a column-level split would leak. The profile groups are each CKDMIP evaluation set,
all RFMIP experiments together, and both RCE variants together. The split is the same for every run and every
`--datasets` choice.

## Tuning: `scripts/run_tuning.py`

| option | default | meaning |
|---|---|---|
| `--set` | W26 | triangle set to start from: W26 (Williams 2026, 3 triangles) or CP26 (Czarnecki & Pincus 2026, 4 triangles) |
| `--runs` | multistart | comma-separated optimizers: `multistart` (L-BFGS-B from the start point, then from Sobol points until the budget is used), `local` (L-BFGS-B), `cmaes`, `powell`, `direct`, `de_seed<N>` (differential evolution) |
| `--budget` | 5000 | loss evaluations per optimizer (L-BFGS-B may overshoot by one gradient, about 10) |
| `--ratio` | 6.667 | f1/f0 |
| `--co2-share` | 0.465 | f2; 0 leaves the CO2 term out |
| `--nu0-lambda` | 0 | strength of the ν0 penalty (0 = ν0 free) |
| `--nu0-sigma` | 36.875 | ν0 shift [cm⁻¹] that costs λ (half the SSM grid spacing) |
| `--nu0-penalized` | nu0_co2,nu0_h2o-vr | which ν0 the penalty applies to |
| `--fixed` | | parameters held at their start value, e.g. `nu0_co2` |
| `--start` | | a `_runs.json` whose final parameters are the start point (warm start) |
| `--datasets` | ckdmip,rfmip,rce | datasets to tune on; `rce` alone is about 7x faster |
| `--seed` | 0 | seed of multistart and CMA-ES |
| `--slices` | off | also write 1-D slices of C through the final parameters (for `plot_slices.py`) |
| `--out` | runs | output folder |

Parameters are ν0, l and log10 κ0 of every triangle (9 for W26, 12 for CP26), searched within the bounds in
[src/ssm_tuning/tune.py](src/ssm_tuning/tune.py). Each run writes three files, named by a tag that encodes the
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

## Analysis: `analysis/`

Every script takes a results folder: the shipped ones in `results/`, or your own `runs/`.

| script | what it does |
|---|---|
| `summarize_runs.py DIR` | table of all runs (settings, train/test C_paper, RMSE terms, final ν0) → `DIR/summary.csv`, `summary.md` |
| `error_metrics.py DIR` | recomputes test errors with other metrics (MAE, bias, median and 95th percentile of the absolute error, error std, skill vs default) → `DIR/error_metrics.csv` |
| `plot_tradeoff.py DIR --x heating --y flux --metric rmse` | one error term against another over the runs; colour = f1/f0, shape = λ |
| `plot_vs_ratio.py DIR` | test errors, C_paper and the final CO2 ν0 against f1/f0, a line per λ |
| `plot_history.py DIR` | best loss so far against the number of evaluations |
| `plot_slices.py PREFIX` | sensitivity of C to each parameter (needs a run made with `--slices`) |
| `make_results.sh` | rebuilds every table and figure in `results/` |

Figures are written as PDF and PNG to `DIR/figures/`. They use `paper.mplstyle` and `fig_config.py` (fixed
colours per entity).

## Shipped results: `results/`

| folder | runs | what varies | evaluations | where |
|---|---|---|---|---|
| `ratio_sweep/` | 64 | 2 sets × f1/f0 ∈ {0.5 … 53.3} × λ ∈ {0, 0.1, 0.3, 1}; CO2 share 0.465 | 15 000 | Columbia Ginsburg cluster, Nov 2026 |
| `weight_grid/` | 30 | 2 sets × raw f0 ∈ {0.05, 0.15, 0.5} × f1 ∈ {0.25 … 4}, f2 = 1 | 5 000 | Ginsburg, Nov 2026 |
| `optimizers/` | 12 | 2 sets × optimizer (multistart, local, Powell, CMA-ES × 3 seeds) at the paper weights | 5 000 | laptop, Oct 2026 |
| `f1_sweep/` | 11 | 2 sets × f1 ∈ {0.125 … 4} with f0 = 0.15, f2 = 1 (CP26 f1 = 1, 2 warm-started) | 2 500-5 000 | laptop, Oct 2026 |
| `fixed_nu0_co2/` | 12 | as `f1_sweep`, with CO2 ν0 fixed at its default | 2 500-5 000 | laptop, Oct 2026 |

All runs are multistart L-BFGS-B from the published triangles unless the folder says otherwise. They all use the
same 50/50 split and the same pyRTE-RRTMGP commit. The per-evaluation logs are left out to keep the repository
small (about 400 MB), except for the two paper-weight runs of `ratio_sweep/` (`*_evaluations.csv.gz`). The older
runs (`optimizers/`, `f1_sweep/`, `fixed_nu0_co2/`, `weight_grid/`) predate the ratio form of the weights, so
their `runs.json` stores the raw weights; the analysis scripts read both. What the results show is in
[docs/RESULTS.md](docs/RESULTS.md).

## Repository layout

```
src/ssm_tuning/      the package: loss.py (states, radiative quantities, cost), tune.py (bounds, mapping, multi-dataset loss)
  data/              CKDMIP, RFMIP and RCE state files from rte-examples (2.7 MB)
scripts/             run_tuning.py, the tuning driver
analysis/            summary, error-metric and plot scripts, figure style (paper.mplstyle, helpers.py, fig_config.py)
notebooks/           quickstart.ipynb
results/             shipped runs of five campaigns, with summaries and figures
docs/RESULTS.md      what the results show
tests/               regression tests against a stored run (pytest)
```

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

## Things to know

- **The loss is multimodal in CO2 ν0.** It peaks wherever ν0 sits on a point of the SSM's 41-point spectral grid (spacing 73.75 cm⁻¹), with a minimum on either side, and CO2 ν0 settles in one of about four basins (near 625, 661, 728 and 734 cm⁻¹). Which basin a run finds can matter more than the weights. Small changes, such as another machine, another budget or a warm start, can move a run to a different basin.
- **The reference depends on the RTE-RRTMGP library version.** `environment.yml` pins `rte_rrtmgp` 1.9.3. Version 1.10 changes the RRTMGP fluxes by up to 0.75 W m⁻² on RCE, enough to shift C by about 0.5 % and break comparison with the shipped results (`pytest` would fail). If you change the pin, rebuild pyRTE-RRTMGP with `--no-cache-dir`, because it links against that library.
- **Runs are not bit-for-bit reproducible across machines.** L-BFGS-B uses finite-difference gradients, so last-digit differences grow along the path. Scoring stored parameters does reproduce: `pytest` checks this to 1e-9.
- **A 5000-evaluation budget does not always converge.** In the ratio sweep, 10 of 64 runs still improved by more than 0.1 % after 10 000 evaluations.
- **The CP26 continuum triangle (h2o-cont) is effectively switched off by the tuning.** Its κ0 sits at the lower bound and its ν0 and l are flat.

## References

- Czarnecki, P. and Brath, M. (2026): Data-Driven Quadrature for Longwave and Shortwave Absorption by Major Greenhouse Gases, EGUsphere, egusphere-2026-2096 (source of the cost function, Eq. 3; the DDQ parts are not used here).
- Williams (2026): Bridging Clarity and Accuracy: A Simple Spectral Longwave Radiation Scheme, J. Adv. Model. Earth Syst. (the W26 triangles).
- Czarnecki and Pincus (2026): the CP26 triangles, as packaged in pyRTE-RRTMGP's `pyrte_rrtmgp.ssm`.
- Atmospheric profiles: [rte-examples](https://github.com/earth-system-radiation/rte-examples) homogenized CKDMIP, RFMIP and RCE states (`src/ssm_tuning/data/`).
- [pyRTE-RRTMGP](https://github.com/earth-system-radiation/pyRTE-RRTMGP) and RTE-RRTMGP.
