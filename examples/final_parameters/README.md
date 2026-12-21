# Worked example: the final triangle parameters

This example goes from a choice of ν0 constraint to a final set of triangle parameters. The tuning runs as Slurm
jobs.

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

## 2. Submit the Slurm jobs

The final round is 10 runs (W26 and CP26, 5 seeds each) of 15 000 evaluations. One run takes 2 to 3.5 h, so they run as
Slurm jobs on a cluster. The scripts are in [`slurm/`](../../slurm/):

- `submit_final.sh` submits everything. It is the only script to call.
- `final_round.sh` is the job array, one task per run.
- `collect.sh` starts after all 10 tasks succeed and writes the final tables and figure.

**Setup.** Install the repository on the cluster ([README](../../README.md#install)) and run `pytest` once. This also
downloads the RRTMGP data, which the jobs then share.

**Environment.** The jobs inherit the environment that is active at submission. The second line is only needed on clusters
that bill jobs to an account:

```bash
conda activate ssm-tuning
export SBATCH_ACCOUNT=my_account
```

**Test.** One short task (a few minutes) checks the setup. Its log in `logs/` ends with "Finished":

```bash
mkdir -p logs && BUDGET=50 OUT=runs/smoke sbatch --array=0 slurm/final_round.sh
```

**Submit.** From the repository root:

```bash
bash slurm/submit_final.sh
```

**Settings.** These are environment variables: `CONSTRAINT`, `LAMBDA`, `BUDGET` and `OUT`, described at the top of
`final_round.sh`. A soft constraint with λ = 10, for example:

```bash
CONSTRAINT=soft LAMBDA=10 OUT=results/final_soft bash slurm/submit_final.sh
```

Memory (32 GB) and time limit (6 h) are in the `#SBATCH` lines of `final_round.sh`.

**Seeds.** The loss has many local minima, so each set gets several seeds. Seeds 0-2 start from the published triangles.
Seeds 3 and 4 start from the earlier soft run and the earlier run with only the CO2 ν0 fixed.

## 3. Read the result

The collect job runs [`make_final.py`](make_final.py). The seed with the lowest **training** loss becomes the final
one; the test profiles only report its errors. The script writes to `results/final/`:

- `final_triangles.csv`: ν0, l and κ0 of every triangle, published and final
- `final_parameters.md`: the same parameters; the test errors of published, free, soft and hard; the parameters at a
  search bound; and the spread between seeds
- `figures/final_triangles.png`: the figure in the [README](../../README.md#final-triangles)

This command rebuilds all of it from the shipped runs in about 10 s, without a cluster:

```bash
python examples/final_parameters/make_final.py
```

The result is in the [README](../../README.md#final-triangles). The seeds agree: three of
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

## Caveats

- **Hard fits worse than free.** Training C_paper is 10 % (W26) and 12 % (CP26) higher than with ν0 free, mostly
  through the CO2 forcing error (test RMSE 1.8-1.9 against 1.1 W m⁻²). Nearly all of this comes from the CO2 ν0:
  fixing the H2O vib-rot ν0 as well adds only 0.2-0.3 %.
- **The H2O rotational ν0 and κ0 are effective values, not spectroscopy.** The final ν0 of both sets lands exactly on a
  point of the 41-point spectral grid (123.75 cm⁻¹), with κ0 at or near its upper bound of 10⁴ m² kg⁻¹. For CP26 the
  bound is active, but moving κ0 past it lowers the test cost by 0.3 % at most.
- **The CP26 continuum is weaker, not off.** Its κ0 ends at the lower bound of 0.01 m² kg⁻¹, 10 times below the
  published value, and the cost rises past the bound. Over a typical water column of 25 kg m⁻² this κ0 still gives an
  optical depth of about 0.25.
