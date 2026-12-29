# Reproduce the final triangles

**Start with the notebook [`make_final.ipynb`](make_final.ipynb).** Part 1 reproduces the final triangles step by step. Part 2 runs
your own optimization, with all settings in one cell and a list of the places to change in the code.

| file | use |
|---|---|
| [`make_final.ipynb`](make_final.ipynb) | the notebook, with explanations |
| [`make_final.py`](make_final.py) | part 1 as a script. It saves the tables and the figure and runs after the Slurm jobs. |

The rest of this page describes the full way to the final triangles, with the tuning itself. It has four steps:

1. Choose the constraint on the band centres.
2. Run the tuning with several seeds, as Slurm jobs.
3. Pick the best run and make the tables and the figure.
4. Use the final triangles.

The tuning runs are already in [`results/final/`](../../results/final/), so step 3 works on a laptop without step 2.

The [tutorial](../tutorial.ipynb) is the better start for a first look at the package.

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

**Setup.** Install the repository on the cluster ([INSTALL.md](../../docs/INSTALL.md)) and run `pytest` once. This also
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

## 3. Make the final tables and figure

`make_final.py` turns the finished runs into the final result, with the same six steps as part 1 of the notebook. It does no
tuning. From the repository root, it takes about 10 s:

```bash
python examples/reproduce_final_triangles/make_final.py
```

After the Slurm jobs, `collect.sh` runs it automatically.

### Steps of the script

The numbers are those of the comments in the script.

| part | task |
|---|---|
| 1. Sort the runs | Reads all runs in `results/` with the paper weights and all three datasets, and sorts them into free, soft and hard. |
| 2. Pick the final run | Takes the hard run with the lowest **training** loss for W26 and for CP26. Writes its parameters and compares free, soft and hard. |
| 3. Compute the test score again | Rebuilds the test profiles and the RRTMGP reference, and scores the final triangles. |
| 4. Test the search bounds | Moves each parameter that ended at a search bound past it, and records the change of the test loss. |
| 5. Compare the seeds | Lists the result of every seed. |
| 6. Draw the figure | Plots the published and the final triangles. |

The test profiles only report the errors. They are never used to pick a run.

The script stops with a message in two cases: the published triangles score differently in different runs (part 2), or the
new test score differs from the stored one (part 3). Both mean that the RRTMGP reference or the code has changed.

### Output

The files are written to `results/final/`:

- [`final_triangles.csv`](../../results/final/final_triangles.csv): ν0, l and κ0 of every triangle, published and final
- [`final_parameters.md`](../../results/final/final_parameters.md): all tables of parts 2, 4 and 5
- [`figures/final_triangles.png`](../../results/final/figures/final_triangles.png) and `.pdf`: the figure of part 6

### Other runs

Three optional arguments select other runs: the folder, the constraint and λ. The defaults are `results/final hard 0.1`.
For the soft runs of step 2:

```bash
python examples/reproduce_final_triangles/make_final.py results/final_soft soft 10
```

### Result

- **Loss.** The final triangles halve the test loss: from 12.70 to 6.52 for W26 and from 13.53 to 6.64 for CP26.
- **Seeds.** Three of five W26 seeds reach the same minimum, and the other two stop 1.2 % higher. All five CP26 seeds agree
  within 0.05 %.
- **Search bounds.** Two CP26 parameters end at a bound. Moving them past it lowers the test loss by 0.3 % at most.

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
