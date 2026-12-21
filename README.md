# ssm-tuning

Tuned triangle parameters for the RTE **simple spectral model (SSM)** of longwave gas optics, with the code and the runs
behind them.

The SSM describes absorption by H2O and CO2 with a few "triangles" in log-absorption space. Each triangle has a band
centre ν0, a width l and a peak strength κ0: κ(ν) = κ0 exp(−|ν − ν0| / l). This package fits these parameters to
RTE-RRTMGP fluxes, heating rates and CO2 forcing on three sets of atmospheric profiles (CKDMIP, RFMIP, RCE), with the
cost function of Czarnecki & Brath (2026, Eq. 3).

## Final triangles

Both published sets are tuned: W26 (Williams 2026) and CP26 (Czarnecki & Pincus 2026). The band centres of CO2 and of
the H2O vib-rot band stay at their published values (bold). ν0 and l are in cm⁻¹, κ0 in m² kg⁻¹. Full precision is in
[`results/final/final_triangles.csv`](results/final/final_triangles.csv).

| set | triangle | ν0 | l | κ0 |
|---|---|---|---|---|
| W26 | CO2 | **667** | 12.63 | 85.99 |
| W26 | H2O rotational | 123.75 | 30.63 | 8889 |
| W26 | H2O vib-rot | **1600** | 97.80 | 13.74 |
| CP26 | CO2 | **667.5** | 12.80 | 158.2 |
| CP26 | H2O rotational | 123.75 | 32.04 | 10000 (upper bound) |
| CP26 | H2O vib-rot | **1500** | 78.04 | 37.22 |
| CP26 | H2O continuum | 669.82 | 127.22 | 0.01 (lower bound) |

The final triangles halve the cost on the test profiles, which are not used for tuning:

| test cost C_paper | published | final | both ν0 tuned too |
|---|---|---|---|
| W26 | 12.70 | **6.52** | 5.78 |
| CP26 | 13.53 | **6.64** | 5.73 |

![Published and final triangles](results/final/figures/final_triangles.png)

Solid lines are the final triangles, dashed lines the published ones. The H2O rotational triangle changes most: it
becomes 30 to 60 times stronger and about half as wide, with ν0 on the spectral grid point at 123.75 cm⁻¹. The CP26
continuum becomes 10 times weaker.

### Where the errors are

![Error at each pressure level](results/final/figures/final_errors.png)

The panels show the RMSE of the net flux (A, B) and of the heating rate (C, D) on the test profiles at each pressure,
for the published (orange) and the final (blue) triangles. The surface is at the bottom.

- **Tuning lowers the flux error at every level:** from 26–37 to 3–7 W m⁻² for W26, and from 7–16 to 3–6 W m⁻² for CP26.
- **Above 10 hPa the heating-rate error stays large,** at 6–9 K day⁻¹ with both the published and the final triangles,
  so the two lines overlap there. The SSM cools too little at these levels: the mean error above 1 hPa is +8 K day⁻¹.
  These levels are 23–39 % of all levels, but they give 97–99 % of the squared heating-rate error. They set the heating
  term of the loss.
- **Below 100 hPa the heating-rate error is small:** 0.43 (W26) and 0.38 (CP26) K day⁻¹ after tuning, down from 0.54
  and 0.58.
- The spike at 1 hPa comes from the top levels of the RCE profiles. RRTMGP cools strongly there and the SSM hardly at all.

The numbers for each pressure band are in [`results/final/final_parameters.md`](results/final/final_parameters.md).

### Why the band centres are fixed

With every band centre free, the test cost is 11–14 % lower (table above). The final triangles still hold two band
centres fixed:

- **A free CO2 ν0 follows the spectral grid, not CO2.** The SSM computes absorption only every 73.75 cm⁻¹, at 640 and
  713.75 cm⁻¹ near the CO2 band. The CO2 triangle is much narrower (l ≈ 12 cm⁻¹), so the loss depends mostly on where
  ν0 sits between two grid points. Free runs put CO2 ν0 near 625, 661, 699 or 730 cm⁻¹. The CO2 band itself is centred
  at 667 cm⁻¹.
- **The free result is unstable.** Which of these values a run finds changes with the seed, the weights and the number of
  evaluations.
- **The fixed result is stable.** Three of five W26 seeds and all five CP26 seeds reach the same minimum, within 0.05 %.

Fixing the band centres costs mostly CO2 forcing accuracy: its test RMSE is 1.8–1.9 W m⁻² instead of 1.1.
Fixing the H2O vib-rot ν0 on top of the CO2 ν0 adds only 0.2–0.3 % to the cost.

The [worked example](examples/final_parameters/) shows how the final triangles are made and how to load them.
[docs/RESULTS.md](docs/RESULTS.md) summarizes all runs.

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
python scripts/run_tuning.py --constraint hard               # the same with both ν0 held at their published values
python analysis/analyze_runs.py runs                         # tables and figures of your runs
```

These commands run on a laptop. The larger campaigns, including the final round, ran on a Slurm cluster (job scripts in
[slurm/](slurm/)). [docs/USAGE.md](docs/USAGE.md) lists all options, the output files and the Python interface.

Examples:

- [`quickstart.ipynb`](examples/quickstart.ipynb): the loss, a short tune and the shipped results, in about a minute.
- [`analyze_runs.ipynb`](analysis/analyze_runs.ipynb): every table and figure of the ratio sweep, explained step by step.
- [`final_parameters/`](examples/final_parameters/): how the final triangles are made, from the choice of constraint to the figures above.
- [`soft_equals_hard/`](examples/soft_equals_hard/): proof and demonstration that an infinitely strong soft constraint on ν0 is the hard constraint.

## The loss

    C = f0 RMSE(F) + f1 RMSE(H) + f2 RMSE(forcing_CO2)

F is the net longwave flux at every level [W m⁻²], H the heating rate [K day⁻¹] and forcing_CO2 the top-of-atmosphere
forcing of 8×CO2 [W m⁻²]. The errors are against RRTMGP LW_G256. C is computed on each dataset and averaged over the
datasets with equal weight.

The paper's weights are f0 = 0.15, f1 = f2 = 1, and the cost at these weights is **C_paper**. Half of the profiles
of each dataset are used for tuning and half for testing. Runs are chosen by training C_paper and reported by test
C_paper. [docs/USAGE.md](docs/USAGE.md#weights) explains how to change the weights.

## Results: `results/`

| folder | runs | what varies | evaluations | where |
|---|---|---|---|---|
| `final/` | 10 | **final triangles**: 2 sets × 5 seeds, CO2 and H2O vib-rot ν0 fixed, paper weights | 15 000 | Ginsburg, Dec 2026 |
| `ratio_sweep/` | 64 | 2 sets × f1/f0 ∈ {0.5 … 53.3} × λ ∈ {0, 0.1, 0.3, 1}; CO2 share 0.465 | 15 000 | Ginsburg, Nov 2026 |
| `weight_grid/` | 30 | 2 sets × raw f0 ∈ {0.05, 0.15, 0.5} × f1 ∈ {0.25 … 4}, f2 = 1 | 5 000 | Ginsburg, Nov 2026 |
| `optimizers/` | 12 | 2 sets × optimizer (multistart, local, Powell, CMA-ES × 3 seeds) at the paper weights | 5 000 | laptop, Oct 2026 |
| `f1_sweep/` | 11 | 2 sets × f1 ∈ {0.125 … 4} with f0 = 0.15, f2 = 1 (CP26 f1 = 1, 2 warm-started) | 2 500-5 000 | laptop, Oct 2026 |
| `fixed_nu0_co2/` | 12 | as `f1_sweep`, with CO2 ν0 fixed at its default | 2 500-5 000 | laptop, Oct 2026 |

Ginsburg is Columbia's Slurm cluster. All runs use multistart L-BFGS-B from the published triangles unless the folder
says otherwise, the same 50/50 split and the same pyRTE-RRTMGP commit. Each folder has a `summary.md` table of its
runs. The per-evaluation logs are left out to keep the repository small, except for the two paper-weight runs of
`ratio_sweep/`. `bash analysis/make_results.sh` rebuilds every table and figure from the shipped
files.

## Repository layout

```
src/ssm_tuning/      the package: loss.py (states, radiative quantities, cost), tune.py (bounds, mapping, multi-dataset loss)
  data/              CKDMIP, RFMIP and RCE state files from rte-examples (2.7 MB)
scripts/             run_tuning.py, the tuning driver
slurm/               Slurm jobs of the final round (Columbia Ginsburg)
examples/            quickstart notebook, worked example of the final triangles, soft = hard proof
analysis/            analyze_runs.py (tables and figures of any folder of runs), the same as a notebook, figure style
results/             the shipped runs of six campaigns; the final triangles are in final/
docs/                RESULTS.md (what the runs show), USAGE.md (options, outputs, Python interface)
tests/               regression tests against a stored run (pytest)
```

## Caveats

- **The reference depends on the RTE-RRTMGP library version.** `environment.yml` pins `rte_rrtmgp` 1.9.3. Version 1.10
  changes the RRTMGP fluxes by up to 0.75 W m⁻² on RCE. That shifts C by about 0.5 %, enough to break the comparison
  with the shipped results (`pytest` fails). After changing the pin, rebuild pyRTE-RRTMGP with `--no-cache-dir`,
  because it links against that library.
- **Runs are not bit-for-bit reproducible across machines.** L-BFGS-B uses finite-difference gradients, so differences
  in the last digit grow along the path. Scoring stored parameters does reproduce: `pytest` checks this to 1e-9.
- **5000 evaluations are not always enough.** In the ratio sweep, 10 of 64 runs still improved by more than 0.1 % after
  10 000 evaluations.
- **Two CP26 κ0 values end at a search bound.** The H2O rotational κ0 is at the upper bound of 10⁴ m² kg⁻¹. Past
  the bound the test cost falls by 0.3 % at most, so the bound changes little. The H2O continuum κ0 is at the lower
  bound of 0.01 m² kg⁻¹, 10 times below the published value. Past this bound the cost rises, so the continuum is
  weaker but still active: over a typical water column of 25 kg m⁻² it gives an optical depth of about 0.25.

## References

- Czarnecki, P. and Brath, M. (2026): Data-Driven Quadrature for Longwave and Shortwave Absorption by Major Greenhouse Gases, EGUsphere, egusphere-2026-2096 (source of the cost function, Eq. 3; the DDQ parts are not used here).
- Williams (2026): Bridging Clarity and Accuracy: A Simple Spectral Longwave Radiation Scheme, J. Adv. Model. Earth Syst. (the W26 triangles).
- Czarnecki and Pincus (2026): the CP26 triangles, as packaged in pyRTE-RRTMGP's `pyrte_rrtmgp.ssm`.
- Atmospheric profiles: [rte-examples](https://github.com/earth-system-radiation/rte-examples) homogenized CKDMIP, RFMIP and RCE states (`src/ssm_tuning/data/`).
- [pyRTE-RRTMGP](https://github.com/earth-system-radiation/pyRTE-RRTMGP) and RTE-RRTMGP.

## Licence

The code and the tuning results are under the [BSD 3-Clause licence](LICENSE), the same as pyRTE-RRTMGP. It does not
cover the atmospheric state files in `src/ssm_tuning/data/`, which come from rte-examples. To cite this work, use
[CITATION.cff](CITATION.cff).
