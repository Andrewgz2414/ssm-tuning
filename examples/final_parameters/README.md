# Worked example: the final triangle parameters

This example goes from a choice of ν0 constraint to a final set of triangle parameters. The tuning runs on
Columbia's Ginsburg cluster as Slurm jobs.

## 1. Choose the constraint

The constraint acts on two band centres: ν0 of CO2 and ν0 of the H2O vib-rot triangle.

| `--constraint` | the two ν0 | runs at the paper weights |
|---|---|---|
| `free` | tuned like every other parameter | already in `results/` |
| `soft` | can move, at a cost of λ Σ ((ν0 − published)/σ)² | already in `results/ratio_sweep/` for λ = 0.1, 0.3, 1 |
| `hard` | held at the published values (W26 667 and 1600, CP26 667.5 and 1500) | **this example** |

The final parameters use **hard**. The free and soft results are reused, so only the hard runs are submitted. A soft
constraint with λ → ∞ is the hard one; [`../soft_equals_hard/`](../soft_equals_hard/) proves it.

The H2O rotational ν0 is tuned in all three.

## 2. Run it on Ginsburg

Copy the repository to your home directory on Ginsburg, log in, and go to the folder:

```bash
cd ~/ssm-tuning
```

The job scripts use the conda environment `~/conda-envs/ssm` (set `SSM_ENV` for another one) and the Slurm account
`crew` (change `--account` in `slurm/final_round.sh` and `slurm/collect.sh` for another group).

Test first with one short task (a few minutes):

```bash
mkdir -p logs && BUDGET=50 OUT=runs/smoke sbatch --array=0 slurm/final_round.sh
```

When its log in `logs/` ends with "Finished", submit the final round:

```bash
bash slurm/submit_final.sh
```

This queues 10 tasks (W26 and CP26, 5 seeds each, 15 000 evaluations, about 2-3.5 h) and a job that collects the
results once all 10 have succeeded. Several seeds are needed because the loss has many local minima. Seeds 0-2 start
from the published triangles. Seeds 3 and 4 start from the earlier soft run and the earlier run with only the CO2 ν0
fixed.

To run a soft constraint with another λ instead:

```bash
CONSTRAINT=soft LAMBDA=10 OUT=results/final_soft bash slurm/submit_final.sh
```

## 3. Read the result

The collect job writes two files to `results/final/`:

- `final_parameters.md`: the final ν0, l and κ0 next to the published ones, the test errors of published, free, soft and hard, and the spread between seeds
- `final_triangles.csv`: the same parameters for use in code

The seed with the lowest **training** loss is the final one. The test profiles are only used to report the errors.

After copying `results/final/` back, draw the triangles:

```bash
python examples/final_parameters/plot_triangles.py
```

### The result

These are the parameters from the final round (December 2026). Bold values are held fixed. ν0 and l are in cm⁻¹, κ0 in
m² kg⁻¹; full precision is in [`final_triangles.csv`](../../results/final/final_triangles.csv).

| set | triangle | ν0 | l | κ0 |
|---|---|---|---|---|
| W26 | CO2 | **667** | 12.63 | 85.99 |
| W26 | H2O rotational | 123.75 | 30.63 | 8889 |
| W26 | H2O vib-rot | **1600** | 97.80 | 13.74 |
| CP26 | CO2 | **667.5** | 12.80 | 158.2 |
| CP26 | H2O rotational | 123.75 | 32.04 | 10000 (upper bound) |
| CP26 | H2O vib-rot | **1500** | 78.04 | 37.22 |
| CP26 | H2O continuum | 669.82 | 127.22 | 0.01 (lower bound) |

| test C_paper | published | free | soft (λ = 0.1) | hard (final) |
|---|---|---|---|---|
| W26 | 12.70 | 5.78 | 5.91 | **6.52** |
| CP26 | 13.53 | 5.73 | 5.93 | **6.64** |

The final triangles halve the loss of the published ones. The seeds agree: for W26, three of five reach the same
minimum (training C_paper within 0.0002) and the other two stop 1.2 % higher; for CP26 all five are within 0.05 %.

![Published and final triangles](../../results/final/figures/final_triangles.png)

## 4. Use the final triangles

```python
import csv
from pyrte_rrtmgp.ssm import GasOptics
from ssm_tuning.tune import BASES

triangles = BASES["W26"].copy(deep=True)
for r in csv.DictReader(open("results/final/final_triangles.csv")):
    if r["set"] == "W26":
        for p in ("nu0", "l", "kappa0"):
            triangles["triangles"].loc[r["triangle"], p] = float(r[p])
gas_optics = GasOptics(spectral_data=triangles)
```

## Caveats

- **Hard fits worse than free.** Training C_paper is 10 % (W26) and 12 % (CP26) higher than with ν0 free, mostly through the CO2 forcing error (test RMSE 1.8-1.9 against 1.1 W m⁻²). Nearly all of this comes from the CO2 ν0: fixing the H2O vib-rot ν0 as well adds only 0.2-0.3 %.
- **The H2O rotational ν0 and κ0 are effective values, not spectroscopy.** The final ν0 of both sets lands exactly on a point of the 41-point spectral grid (123.75 cm⁻¹), with κ0 at or near its upper bound of 10⁴.
- **The CP26 continuum triangle is effectively off.** Its κ0 ends at the lower bound, so its ν0 and l mean little.
