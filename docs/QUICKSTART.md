# Quick start

This example scores the published W26 triangles and runs a short tuning on a laptop. It needs the
[installation](INSTALL.md) and starts from the repository root:

```bash
conda activate ssm-tuning
```

**1. Score the published triangles.** This takes a few seconds.

```bash
python -m ssm_tuning.loss
```

The line `C` gives the loss on the CKDMIP profiles: 12.13 for W26 and 12.70 for CP26. A lower loss means a better match
with RRTMGP.

**2. Run a short tuning.** This takes about 5 s. It uses the small RCE dataset and 200 loss evaluations, and keeps the band
centres of CO2 and of the H2O vib-rot band at their published values.

```bash
python scripts/run_tuning.py --constraint hard --datasets rce --budget 200
```

The output lists the published and the tuned parameters. The column `C_paper` gives the loss on the test profiles: about
13.6 before the tuning (`test_default`) and 6.7 after it (`test_final`).

**3. Make a table of the runs.** The table is saved as `runs/summary.md`.

```bash
python analysis/analyze_runs.py runs --steps summary
```

## Next steps

- **Tutorial:** `jupyter notebook examples/tutorial.ipynb` explains each step with figures
  ([view on GitHub](../examples/tutorial.ipynb)).
- **Full tuning:** `python scripts/run_tuning.py --constraint hard` uses all three datasets and 5000 evaluations, about
  12 min.
- **All steps and options:** [USAGE.md](USAGE.md).
