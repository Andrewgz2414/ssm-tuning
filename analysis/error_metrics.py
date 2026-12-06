"""Test-set errors of the default and tuned triangles with metrics other than the training RMSE.

For the default triangles of each set and the final parameters of every run in DIR, recompute the SSM net flux,
heating rate and 8xCO2 TOA forcing on the run's TEST profiles and compare with RTE-RRTMGP LW_G256. Per quantity:
  rmse       sqrt(mean(err^2)), what the loss used; recomputed as a check against the stored test RMSE
  mae        mean(|err|)
  bias       mean(err), err = SSM - RRTMGP (flux is net = down - up; heating bias > 0 is too little LW cooling)
  p50, p95   median and 95th percentile of |err|
  std        standard deviation of err (the spread left after the bias)
  skill_mse  1 - mean(err^2) / mean(err_default^2): 0 = no better than the default triangles, 1 = perfect
  skill_mae  1 - mean(|err|) / mean(|err_default|)
Each is taken over all levels and test columns of one dataset (only columns for the forcing), then averaged over the
datasets with equal weight, the same aggregation as the stored test RMSEs.

The script stops if a recomputed RMSE differs from the stored one by more than 1e-6 (relative).

  usage:  python analysis/error_metrics.py DIR          (about 0.2 s per run)
  output: DIR/error_metrics.csv: tag, set, ratio, lambda, then <quantity>_<metric>
"""

import csv
import glob
import json
import os
import sys

import numpy as np
from pyrte_rrtmgp.rrtmgp import GasOptics as GasOptics_rrtmgp
from pyrte_rrtmgp.rrtmgp.data_files import GasOpticsFiles
from pyrte_rrtmgp.ssm import GasOptics as GasOptics_ssm

from ssm_tuning.loss import DATA_DIR, load_states, radiative_quantities
from ssm_tuning.tune import BASES, DATASETS, RRTMGP_FILE, to_triangles

if len(sys.argv) != 2:
    raise SystemExit(__doc__)
folder = sys.argv[1]
QUANTITIES = ["flux", "heating", "forcing_co2"]

runs = [json.load(open(p)) | {"tag": os.path.basename(p).removesuffix("_runs.json")}
        for p in sorted(glob.glob(os.path.join(folder, "*_runs.json")))]
if not runs:
    raise SystemExit(f"{folder}: no *_runs.json files")
split = runs[0]["split"]["test_profiles"]
if any(d["split"]["test_profiles"] != split for d in runs):
    raise SystemExit("the runs in this folder use different train/test splits; put them in separate folders")
datasets = runs[0].get("datasets", list(DATASETS))
if any(d.get("datasets", list(DATASETS)) != datasets for d in runs):
    raise SystemExit("the runs in this folder use different datasets; put them in separate folders")

# test profiles from the stored split, and their RRTMGP reference
rrtmgp = (GasOptics_rrtmgp(file_path=RRTMGP_FILE) if os.path.isfile(RRTMGP_FILE)
          else GasOptics_rrtmgp(gas_optics_file=GasOpticsFiles.LW_G256))
test = {}
for s in datasets:
    atm = load_states(os.path.join(DATA_DIR, DATASETS[s]))
    variants = atm.attrs["variants"]
    n_prof = atm.sizes["col"] // len(variants)
    groups = [v.split("_")[0] if s == "ckdmip" else s for v in variants]
    test[s] = atm.isel(col=sorted(i * n_prof + p for i, g in enumerate(groups) for p in split[s][g]))
ref = {s: radiative_quantities(rrtmgp, test[s]) for s in datasets}
print(f"{len(runs)} runs; test columns: " + ", ".join(f"{s} {test[s].sizes['col']}" for s in datasets), flush=True)

rows, max_rel = [], 0.0
for name in dict.fromkeys(d["set"] for d in runs):
    # the default triangles first (their errors are the skill baseline), then the runs of this set
    todo = [("default", None, BASES[name])] + [(d["tag"], d, to_triangles(np.array(d["x_final"]), BASES[name]))
                                                for d in runs if d["set"] == name]
    stored_default = next(d for d in runs if d["set"] == name)["test_default"]
    mse0, mae0 = {}, {}  # per (quantity, dataset), from the default triangles
    for tag, d, tri in todo:
        est = {s: radiative_quantities(GasOptics_ssm(spectral_data=tri), test[s]) for s in datasets}
        row = {"tag": tag, "set": name,
               "ratio": d["weights"]["heating"] / d["weights"]["flux"] if d else "",
               "lambda": d.get("nu0_penalty", {}).get("lambda", 0.0) if d else ""}
        for k in QUANTITIES:
            err = {s: est[s][k] - ref[s][k] for s in datasets}
            if d is None:
                mse0.update({(k, s): np.mean(err[s] ** 2) for s in datasets})
                mae0.update({(k, s): np.mean(np.abs(err[s])) for s in datasets})
            row[f"{k}_rmse"] = float(np.mean([np.sqrt(np.mean(err[s] ** 2)) for s in datasets]))
            row[f"{k}_mae"] = float(np.mean([np.mean(np.abs(err[s])) for s in datasets]))
            row[f"{k}_bias"] = float(np.mean([np.mean(err[s]) for s in datasets]))
            row[f"{k}_p50"] = float(np.mean([np.percentile(np.abs(err[s]), 50) for s in datasets]))
            row[f"{k}_p95"] = float(np.mean([np.percentile(np.abs(err[s]), 95) for s in datasets]))
            row[f"{k}_std"] = float(np.mean([np.std(err[s]) for s in datasets]))
            row[f"{k}_skill_mse"] = float(np.mean([1 - np.mean(err[s] ** 2) / mse0[(k, s)] for s in datasets]))
            row[f"{k}_skill_mae"] = float(np.mean([1 - np.mean(np.abs(err[s])) / mae0[(k, s)] for s in datasets]))
            stored = (d["test_final"] if d else stored_default)[k]
            rel = abs(row[f"{k}_rmse"] - stored) / stored
            max_rel = max(max_rel, rel)
            if rel > 1e-6:
                raise SystemExit(f"RMSE mismatch {tag} {k}: {row[f'{k}_rmse']} vs stored {stored}")
        rows.append(row)
        print(f"{tag:<45}" + "  ".join(f"{k} RMSE {row[f'{k}_rmse']:.3f} MAE {row[f'{k}_mae']:.3f}"
                                       for k in QUANTITIES), flush=True)
print(f"recomputed test RMSEs match the stored ones (max relative difference {max_rel:.1e})")

out = os.path.join(folder, "error_metrics.csv")
with open(out, "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
print("wrote", out)
