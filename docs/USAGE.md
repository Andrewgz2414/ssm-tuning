# Usage

This page gives the steps to score, change and tune the triangles of the simple spectral model (SSM), and to use the
tuned triangles in pyRTE-RRTMGP. The [tutorial notebook](../examples/tutorial.ipynb) runs the same steps and shows the
output and figures.

[INSTALL.md](INSTALL.md) covers the installation. Run every command and code block from the repository root.

## The SSM and RRTMGP

The package compares two longwave gas-optics schemes of pyRTE-RRTMGP:

- **RRTMGP** is the reference. It is accurate and uses 256 spectral points.
- **The SSM** is the scheme to tune. It uses 41 wavenumbers and absorption by H2O and CO2 only.

The SSM describes each absorption band by a triangle: κ(ν) = κ0 exp(−|ν − ν0| / l). A triangle has three parameters:
the band centre ν0 [cm⁻¹], the width l [cm⁻¹] and the peak strength κ0 [m² kg⁻¹].

Tuning changes these parameters to make the SSM fluxes, heating rates and CO2 forcing as close as possible to RRTMGP.
The loss C measures the remaining difference.

## Scoring and tuning the triangles

A typical workflow has nine steps. The Python blocks build on each other.

### 1. Loading the atmospheric profiles using `load_states()`

`load_states()` reads a netCDF file of profiles and puts them side by side along the dimension `col`:

```python
import os
from ssm_tuning.loss import DATA_DIR, load_states

atm = load_states(os.path.join(DATA_DIR, "rce-states.nc"))    # 64 columns, 128 levels
```

The package includes three files:

- `ckdmip-states.nc`: 50 profiles × 8 variants, 400 columns. This is the default of `load_states()`.
- `rfmip-states.nc`: 100 profiles × 18 variants, 1800 columns.
- `rce-states.nc`: 32 profiles × 2 variants, 64 columns. This is the fastest one, used on this page.

A file of your own needs the dimensions `variant`, `layer`, `level` and `col`, and these variables:

- `pres_layer`, `pres_level`: pressure in the layers and at their boundaries (Pa)
- `temp_layer`, `temp_level`: temperature in the layers and at their boundaries (K)
- `surface_temperature` (K) and `surface_emissivity` (0 to 1)
- `h2o`, `co2`, `o3`, `n2o`, `co`, `o2`: gas concentrations (mole fraction), all required by RRTMGP
- `ch4`, `n2`, `cfc11`, `cfc12`: optional gases, zero if missing

### 2. Computing the reference using `radiative_quantities()`

`radiative_quantities()` runs a gas-optics scheme and the RTE solver on the profiles:

```python
from pyrte_rrtmgp.rrtmgp import GasOptics as GasOptics_rrtmgp
from pyrte_rrtmgp.rrtmgp.data_files import GasOpticsFiles
from ssm_tuning.loss import radiative_quantities

rrtmgp = GasOptics_rrtmgp(gas_optics_file=GasOpticsFiles.LW_G256)
ref = radiative_quantities(rrtmgp, atm)
```

The result is a dictionary with three arrays:

- `flux`: net longwave flux, down minus up, at every level (W m⁻²)
- `heating`: heating rate at every level (K day⁻¹)
- `forcing_co2`: net flux at the top of the atmosphere with the present CO2 minus the one with 8×CO2 (W m⁻²)

A dictionary of the same form from another model, such as a line-by-line model, can replace the RRTMGP reference.

### 3. Loading a triangle set from `BASES`

`BASES` holds the two published sets:

- `W26` (Williams 2026): three triangles, `co2`, `h2o-rot` (rotational band) and `h2o-vr` (vibration-rotation band)
- `CP26` (Czarnecki & Pincus 2026): the same three and `h2o-cont` (continuum)

```python
from ssm_tuning.tune import BASES

published = BASES["W26"]
print(published.triangles.to_pandas())    # nu0, l and kappa0 of every triangle
```

### 4. Computing the SSM fluxes

The same function as in step 2 runs the SSM with these triangles:

```python
from pyrte_rrtmgp.ssm import GasOptics as GasOptics_ssm

est = radiative_quantities(GasOptics_ssm(spectral_data=published), atm)
flux_error = est["flux"] - ref["flux"]
```

### 5. Computing the loss using `ssm_loss()`

`ssm_loss()` does step 4 and compares the result with the reference. It returns the loss
C = 0.15 RMSE(flux) + 1 RMSE(heating) + 1 RMSE(forcing_co2) and the three RMSE values:

```python
from ssm_tuning.loss import ssm_loss

C, terms = ssm_loss(published, atm, ref)
print(f"C = {C:.2f}")    # C = 13.61
```

### 6. Changing the parameters using `to_triangles()`

`to_triangles()` turns a list of numbers into a triangle set. The list holds ν0, l and log10 κ0 of each triangle, in the
order of step 3. This example widens the `h2o-vr` triangle from 52 to 90 cm⁻¹:

```python
import numpy as np
from ssm_tuning.tune import to_triangles

x = np.array([667.0, 12.0, np.log10(110.0),      # co2
              0.0, 64.0, np.log10(282.0),        # h2o-rot
              1600.0, 90.0, np.log10(24.0)])     # h2o-vr, published width 52
C, terms = ssm_loss(to_triangles(x, published), atm, ref)
print(f"C = {C:.2f}")    # C = 9.69
```

### 7. Tuning the triangles using `run_tuning.py`

`scripts/run_tuning.py` searches for the parameters with the lowest loss. It tunes on half of the profiles and tests on
the other half. The first command is a short test on RCE, the second a full run on all three datasets:

```bash
python scripts/run_tuning.py --constraint hard --datasets rce --budget 300    # about 10 s
python scripts/run_tuning.py --constraint hard                                # about 12 min
```

These options change most often:

- `--set`: the triangle set to start from, `W26` or `CP26`
- `--constraint`: `hard` keeps the band centres of CO2 and `h2o-vr` at their published values, `free` tunes them
- `--budget`: the number of loss evaluations
- `--seed`: the start points of the search. The loss has several minima, so run a few seeds and keep the one with the
  lowest training loss.

The section [Tuning options](#tuning-options) lists all of them.

### 8. Reading the result

Each run writes two files to `runs/`. The file name `<tag>` holds the settings, for example
`W26_multistart_s0_r6.67_lam0_b5000`.

- `<tag>_runs.json`: the settings, the split, the tuned parameters and the scores
- `<tag>_evaluations.csv`: one row per loss evaluation, with the loss and the parameters

This example reads the final W26 run, which is included in the repository:

```python
import json

d = json.load(open("results/final/W26_multistart_s0_r6.67_lam0_fixed-nu0_co2-nu0_h2o-vr_b15000_runs.json"))
print(dict(zip(d["parameters"], d["x_final"])))                           # the tuned parameters
print(d["test_default"]["C_paper"], d["test_final"]["C_paper"])           # test loss: published 12.70, tuned 6.52
```

`C_paper` is the loss with the weights of step 5. `test_final` also holds the three RMSE values and the loss of each
dataset.

### 9. Using the tuned triangles in pyRTE-RRTMGP

The tuned triangles go into the SSM gas optics as `spectral_data`. The rest is the usual pyRTE-RRTMGP workflow:

```python
import pyrte_rrtmgp.rte    # adds .rte to xarray datasets
import xarray as xr

tuned = to_triangles(np.array(d["x_final"]), published)
optics = GasOptics_ssm(spectral_data=tuned).compute(atm, add_to_input=False)
fluxes = xr.merge([optics, atm.surface_emissivity]).rte.solve(add_to_input=False)
print(fluxes.lw_flux_up, fluxes.lw_flux_down)    # W m-2, at every level
```

`atm` can be any dataset with the variables of step 1. The SSM needs only `h2o` and `co2` of the gases.

## Tuning options

| option | default | meaning |
|---|---|---|
| `--set` | W26 | triangle set to start from: W26 or CP26 |
| `--runs` | multistart | comma-separated optimizers: `multistart` (L-BFGS-B from the start point, then from Sobol points until the budget is used), `local` (L-BFGS-B), `cmaes`, `powell` |
| `--budget` | 5000 | loss evaluations per optimizer (L-BFGS-B may overshoot by one gradient, about 10) |
| `--ratio` | 6.667 | f1/f0, see [Weights](#weights) |
| `--co2-share` | 0.465 | f2; 0 leaves the CO2 term out |
| `--constraint` | free | `free`, `soft` or `hard` constraint on the ν0 in `--nu0-constrained` (soft if only `--nu0-lambda` is given) |
| `--nu0-lambda` | 0.1 with soft | strength λ of the soft penalty; above 100 the optimizers can stall, so use `hard` |
| `--nu0-sigma` | 36.875 | ν0 shift [cm⁻¹] that costs λ (half the SSM grid spacing) |
| `--nu0-constrained` | nu0_co2,nu0_h2o-vr | the ν0 the constraint applies to |
| `--fixed` | | parameters held at their start value, e.g. `l_co2` |
| `--start` | | a `_runs.json` whose final parameters are the start point (warm start) |
| `--datasets` | ckdmip,rfmip,rce | datasets to tune on; `rce` alone is about 7x faster |
| `--seed` | 0 | seed of multistart and CMA-ES |
| `--data-dir` | package data | folder with the state files |
| `--out` | runs | output folder |

The search bounds are in [src/ssm_tuning/tune.py](../src/ssm_tuning/tune.py). On a laptop, one loss evaluation takes
about 0.15 s on all three datasets and about 0.02 s on RCE alone.

### Weights

The tuning normalizes the weights to f0 + f1 + f2 = 1 and sets them with two numbers:

- `--ratio` = f1/f0, the heating weight over the flux weight (paper: 6.67)
- `--co2-share` = f2 (paper: 1/2.15 = 0.465)

Only the ratios move the minimum. To compare runs with different weights, use C_paper, which every run stores.

### Constraint on the band centres

`--constraint` sets the treatment of the CO2 and H2O vib-rot band centres: `free` tunes them, `hard` holds them at
their published values, and `soft` adds a penalty P = λ Σ ((ν0 − ν0_default)/σ)² that keeps them close. With `soft` the
optimizer minimizes C + P; C is stored separately. Hard is the limit of soft for λ → ∞
([examples/soft_equals_hard/](../examples/soft_equals_hard/)).

### Training and test profiles

Each dataset is split 50/50 by *profile*, not by column (seed 0). The variants of a profile
share temperature, H2O and O3, so a column-level split would leak. The profile groups are each CKDMIP evaluation set,
all RFMIP experiments together, and both RCE variants together. The split is the same for every run and every
`--datasets` choice.

### Several runs at once

Start several processes, on a laptop at most as many as it has performance cores. `HDF5_USE_FILE_LOCKING=FALSE` lets
them read the same files:

```bash
export HDF5_USE_FILE_LOCKING=FALSE
for s in 0 1 2; do python scripts/run_tuning.py --constraint hard --seed $s & done; wait
```

The jobs in `slurm/` run the final round on a Slurm cluster, for any constraint. The
[reproduction guide](../examples/reproduce_final_triangles/README.md#2-submit-the-slurm-jobs) gives the commands.

## Tables and figures

`analyze_runs.py` turns a folder of runs into tables and figures. It reads the shipped folders in `results/` or your
own `runs/`:

```bash
python analysis/analyze_runs.py results/ratio_sweep                                   # every step the folder has data for
python analysis/analyze_runs.py runs --steps summary                                  # only the table of runs
python analysis/analyze_runs.py results/ratio_sweep --steps tradeoff --lam 0 --y forcing_co2
python analysis/analyze_runs.py --help                                                # the steps, options and words used
```

[analyze_runs.ipynb](../analysis/analyze_runs.ipynb) has the same code as a notebook and explains every step and every
figure. `python examples/reproduce_final_triangles/make_final.py` makes the tables and figures of the final triangles, and
`bash analysis/make_results.sh` rebuilds everything in `results/`. All figures use the style in
`analysis/paper.mplstyle` and are written as PDF and PNG.

## See also

- [Tutorial notebook](../examples/tutorial.ipynb): the nine steps with output and figures.
- [Reproduce the final triangles](../examples/reproduce_final_triangles/): the steps behind the results of this repository.
- [Your own optimization](../examples/reproduce_final_triangles/make_final.ipynb): part 2 of this notebook lists the settings and
  the places to change in the code.
- [RESULTS.md](RESULTS.md): the findings of all runs.
