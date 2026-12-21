# Worked example: the final triangle parameters

This example goes from a choice of ν0 constraint to a final set of triangle parameters. The tuning runs on
Columbia's Ginsburg cluster as Slurm jobs.

## 1. Choose the constraint

The constraint acts on two band centres: ν0 of CO2 and ν0 of the H2O vib-rot triangle. The H2O rotational ν0 is tuned
in every case.

| `--constraint` | the two ν0 | runs at the paper weights |
|---|---|---|
| `free` | tuned like every other parameter | already in `results/` |
| `soft` | can move, at a cost of λ Σ ((ν0 − published)/σ)² | already in `results/ratio_sweep/` for λ = 0.1, 0.3, 1 |
| `hard` | held at the published values (W26 667 and 1600, CP26 667.5 and 1500) | **this example** |

The final parameters use **hard**, for the reasons in the [README](../../README.md#fixed-band-centres).
The free and soft results are reused, so only the hard runs are submitted. A soft constraint with λ → ∞ is the hard
one ([proof](../soft_equals_hard/)).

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
results once all 10 have succeeded. The loss has many local minima, so each set gets several seeds. Seeds 0-2 start
from the published triangles. Seeds 3 and 4 start from the earlier soft run and the earlier run with only the CO2 ν0
fixed.

For a soft constraint with another λ:

```bash
CONSTRAINT=soft LAMBDA=10 OUT=results/final_soft bash slurm/submit_final.sh
```

## 3. Read the result

The collect job runs [`make_final.py`](make_final.py). The seed with the lowest **training** loss becomes the final
one; the test profiles only report its errors. The script writes to `results/final/`:

- `final_triangles.csv`: ν0, l and κ0 of every triangle, published and final
- `final_parameters.md`: the same parameters; the test errors of published, free, soft and hard; the errors in four
  pressure bands; the parameters at a search bound; and the spread between seeds
- `figures/final_triangles.png` and `figures/final_errors.png`, the two figures in the [README](../../README.md#final-triangles)

After copying `results/final/` back to a laptop, the same command rebuilds all of it in about 10 s:

```bash
python examples/final_parameters/make_final.py
```

The result of the December 2026 round is in the [README](../../README.md#final-triangles). The seeds agree: three of
five W26 seeds reach the same minimum (training C_paper within 0.0002) and the other two stop 1.2 % higher; all five
CP26 seeds are within 0.05 %.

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
