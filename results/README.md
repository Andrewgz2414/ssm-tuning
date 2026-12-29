# Results

This folder holds 139 tuning runs in six groups. The [final triangles](final/final_parameters.md) are in `final/`. The
other groups led to the choices behind them.

## Main results

- **Final triangles (`final/`).** Tuning halves the test loss C_paper: from 12.70 to 6.52 for W26 and from 13.53 to 6.64
  for CP26.
- **Optimizer (`optimizers/`).** Multistart L-BFGS-B gives the lowest training loss for both sets, so all other groups use
  it.
- **Weights (`ratio_sweep/`, `weight_grid/`, `f1_sweep/`).** More weight on the heating rate lowers the heating-rate
  error and raises the flux error.
- **Band centres (`fixed_nu0_co2/`, `ratio_sweep/`, `final/`).** At the paper weights, fixing the CO2 band centre raises
  the training loss by 10–11 %, almost all of it from the CO2 forcing.

[docs/RESULTS.md](../docs/RESULTS.md) gives the numbers, figures and reasons.

## Folders

| folder | content | runs | evaluations per run | table |
|---|---|---|---|---|
| [`final/`](final/) | 5 seeds, CO2 and H2O vib-rot ν0 fixed | 10 | 15 000 | [final_parameters.md](final/final_parameters.md) |
| [`ratio_sweep/`](ratio_sweep/) | 8 ratios f1/f0 from 0.5 to 53.3, each with ν0 penalty λ = 0, 0.1, 0.3 and 1 | 64 | 15 000 | [summary.md](ratio_sweep/summary.md) |
| [`weight_grid/`](weight_grid/) | f0 = 0.05, 0.15 and 0.5, each with 5 values of f1 from 0.25 to 4 | 30 | 5 000 | [summary.md](weight_grid/summary.md) |
| [`optimizers/`](optimizers/) | multistart L-BFGS-B, L-BFGS-B, Powell and CMA-ES (3 seeds) | 12 | 5 000 | [summary.md](optimizers/summary.md) |
| [`f1_sweep/`](f1_sweep/) | f1 from 0.125 to 4 | 11 | 2 500–5 000 | [summary.md](f1_sweep/summary.md) |
| [`fixed_nu0_co2/`](fixed_nu0_co2/) | same as `f1_sweep/`, with CO2 ν0 fixed | 12 | 2 500–5 000 | [summary.md](fixed_nu0_co2/summary.md) |

Every group covers both sets, W26 and CP26. Unless the table says otherwise:

- The optimizer is multistart L-BFGS-B, started from the published triangles. The CP26 runs of `f1_sweep/` with f1 = 1 and 2
  start from an earlier run.
- The weights are those of the [paper](../README.md#the-loss): f0 = 0.15, f1 = f2 = 1. `ratio_sweep/` keeps the CO2 share f2
  at 0.465 of the total weight.
- The split into training and test profiles and the pyRTE-RRTMGP version are the same for all runs.

## Files

- `*_runs.json`: the settings, tuned parameters and scores of one run. [docs/USAGE.md](../docs/USAGE.md#8-reading-the-result)
  shows how to read it.
- `summary.md`, `summary.csv`: one row per run.
- `figures/`: the figures of the group, as PDF and PNG.

The per-evaluation logs are left out to keep the repository small. This command rebuilds every table and figure:

```bash
bash analysis/make_results.sh
```
