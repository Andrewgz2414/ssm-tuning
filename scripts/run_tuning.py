"""Tune the SSM triangle parameters (nu0, l, log10 kappa0 per triangle) against RTE-RRTMGP LW_G256.

The optimizer minimizes C + P on the training profiles:
  C = f0 RMSE(flux) + f1 RMSE(heating) + f2 RMSE(8xCO2 TOA forcing), averaged over the datasets,
      with f0 + f1 + f2 = 1 set by --ratio (f1/f0) and --co2-share (f2)
  P = lambda * sum(((nu0 - default nu0) / sigma)^2) over --nu0-constrained, a soft pull of the band
      centres towards the published values (lambda 0 = nu0 free)
--constraint chooses what happens to those band centres: free (P = 0), soft (P as above) or hard (held exactly at
the published values, not tuned). Hard is the limit of soft for lambda -> infinity, see examples/soft_equals_hard/.
and then scores the best parameters on the held-out test profiles.

Examples (from the repository root):
  python scripts/run_tuning.py                                   # W26, paper weights, multistart, 5000 evaluations
  python scripts/run_tuning.py --datasets rce --budget 200       # a quick look, about a minute
  python scripts/run_tuning.py --constraint hard                 # CO2 and H2O vib-rot nu0 fixed
  python scripts/run_tuning.py --constraint soft --nu0-lambda 0.1
  python scripts/run_tuning.py --runs multistart,cmaes,powell    # compare optimizers in one call

Output in --out (default runs/), file names <tag>_*, where the tag encodes the settings:
  <tag>_runs.json         settings, split, default and final parameters, train and test scores of every run
  <tag>_evaluations.csv   one row per loss evaluation: run, C_plus_P, C, P, C_<dataset>..., parameters
  <tag>_slices.csv        1-D slices of C through the final parameters (--slices only)
"""

import argparse
import csv
import json
import os
import time

import cma
import numpy as np
from scipy.optimize import differential_evolution, direct, minimize
from scipy.stats import qmc

from pyrte_rrtmgp.rrtmgp import GasOptics as GasOptics_rrtmgp
from pyrte_rrtmgp.rrtmgp.data_files import GasOpticsFiles
import ssm_tuning
from ssm_tuning.loss import DATA_DIR, WEIGHTS, load_states, radiative_quantities
from ssm_tuning.tune import (BASES, CMA_SIGMA0, DATASETS, DE_MAXITER, DE_POPSIZE, DIRECT_MAXFUN, L_BOUNDS,
                             LOG_KAPPA0_BOUNDS, NU0_BOUNDS, NU0_GRID_SPACING, RRTMGP_FILE, SLICE_LOCAL_POINTS,
                             SLICE_POINTS, SPLIT_SEED, TEST_FRACTION, evaluate, to_triangles)

PAPER_RATIO = WEIGHTS["heating"] / WEIGHTS["flux"]  # 6.667
PAPER_CO2_SHARE = WEIGHTS["forcing_co2"] / sum(WEIGHTS.values())  # 0.465

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--set", default="W26", choices=list(BASES), help="triangle set to start from (default W26)")
parser.add_argument("--runs", default="multistart",
                    help="comma-separated optimizers: multistart (L-BFGS-B from the start, then from Sobol points), "
                         "local (L-BFGS-B), cmaes, powell, direct, de_seed<N> (default multistart)")
parser.add_argument("--seed", type=int, default=0, help="seed of multistart and cmaes (default 0)")
parser.add_argument("--budget", type=int, default=5000,
                    help="loss evaluations per run, about 0.15 s each with all datasets (default 5000)")
parser.add_argument("--ratio", type=float, default=PAPER_RATIO,
                    help=f"f1/f0, heating weight over flux weight (default the paper's {PAPER_RATIO:.4g})")
parser.add_argument("--co2-share", type=float, default=PAPER_CO2_SHARE,
                    help=f"f2, the CO2 forcing weight; f0 + f1 + f2 = 1 (default the paper's {PAPER_CO2_SHARE:.4g}; "
                         "0 leaves the CO2 term out)")
parser.add_argument("--constraint", choices=["free", "soft", "hard"], default=None,
                    help="how --nu0-constrained is treated: free, soft (penalty --nu0-lambda) or hard (held at the "
                         "published values); default: soft if --nu0-lambda > 0, else free")
parser.add_argument("--nu0-lambda", type=float, default=None,
                    help="strength of the soft nu0 penalty (default 0.1 with --constraint soft, else 0)")
parser.add_argument("--nu0-sigma", type=float, default=NU0_GRID_SPACING / 2,
                    help=f"nu0 shift [cm-1] that costs lambda (default {NU0_GRID_SPACING / 2:g}, half the grid spacing)")
parser.add_argument("--nu0-constrained", "--nu0-penalized", default="nu0_co2,nu0_h2o-vr",
                    help="nu0 parameters the soft or hard constraint applies to (default nu0_co2,nu0_h2o-vr)")
parser.add_argument("--fixed", default="", help="comma-separated parameters held at their start value, e.g. nu0_co2")
parser.add_argument("--start", default=None, help="a _runs.json whose final parameters are the start point")
parser.add_argument("--datasets", default=",".join(DATASETS),
                    help="comma-separated datasets to tune on (default ckdmip,rfmip,rce); the split is the same "
                         "for any choice")
parser.add_argument("--slices", action="store_true", help="also write 1-D slices of C through the final parameters")
parser.add_argument("--data-dir", default=DATA_DIR, help="folder with the state files (default: shipped with the package)")
parser.add_argument("--out", default="runs", help="output folder (default runs/)")
args = parser.parse_args()

name, seed, budget, start = args.set, args.seed, args.budget, args.start
runs = [r.strip() for r in args.runs.split(",") if r.strip()]
fixed = [p.strip() for p in args.fixed.split(",") if p.strip()]
nu0_constrained = [p.strip() for p in args.nu0_constrained.split(",") if p.strip()]
datasets = [s.strip() for s in args.datasets.split(",") if s.strip()]
if any(s not in DATASETS for s in datasets):
    raise ValueError(f"--datasets must name datasets of {list(DATASETS)}")
ratio, co2_share, nu0_sigma = args.ratio, args.co2_share, args.nu0_sigma
constraint = args.constraint or ("soft" if args.nu0_lambda else "free")
nu0_lambda = args.nu0_lambda if args.nu0_lambda is not None else (0.1 if constraint == "soft" else 0.0)
if (constraint == "soft") != (nu0_lambda > 0):
    raise ValueError(f"--constraint {constraint} does not go with --nu0-lambda {nu0_lambda:g} (only soft uses lambda > 0)")
if constraint == "hard":
    fixed += [p for p in nu0_constrained if p not in fixed]
# weights normalized to f0 + f1 + f2 = 1, so C is a weighted average of the RMSE terms and only the ratios move the minimum
f0 = (1 - co2_share) / (1 + ratio)
f1 = (1 - co2_share) * ratio / (1 + ratio)
f2 = co2_share
weights = {"flux": f0, "heating": f1, "forcing_co2": f2}
tag = (name if len(runs) > 1 else f"{name}_{runs[0]}_s{seed}") + f"_r{ratio:.3g}" \
    + (f"_co2share{co2_share:.3g}" if abs(co2_share - PAPER_CO2_SHARE) > 1e-9 else "") \
    + f"_lam{nu0_lambda:g}" + ("_fixed-" + "-".join(fixed) if fixed else "") \
    + ("_" + "-".join(datasets) if datasets != list(DATASETS) else "") + f"_b{budget}"
print(f"{tag}: methods {runs}, budget {budget}, datasets {datasets}, output {args.out}", flush=True)
print(f"Weights: ratio f1/f0 = {ratio:g}, f0 = {f0:.4f}, f1 = {f1:.4f}, f2 (CO2) = {f2:.4f}", flush=True)
print(f"nu0 constraint: {constraint}" + (f" on {', '.join(nu0_constrained)}" if constraint != "free" else "")
      + (f", lambda = {nu0_lambda:g}, sigma = {nu0_sigma:g} cm-1" if constraint == "soft" else ""), flush=True)
if nu0_lambda > 100:
    print("WARNING: with lambda > 100 the penalty is so stiff that the optimizers can stall far from the minimum; "
          "use --constraint hard, its limit", flush=True)

# --- reference: RRTMGP LW_G256, by path once its data archive is unpacked (downloaded on first use)
if os.path.isfile(RRTMGP_FILE):
    rrtmgp = GasOptics_rrtmgp(file_path=RRTMGP_FILE)
else:
    rrtmgp = GasOptics_rrtmgp(gas_optics_file=GasOpticsFiles.LW_G256)

# --- split each dataset by profile: test_profiles[s][g] are the held-out profiles (column indices) of profile group g
# of dataset s. All datasets are drawn in a fixed order, so the split does not depend on --datasets.
rng = np.random.default_rng(SPLIT_SEED)
train, test, test_profiles = {}, {}, {}
for s, fname in DATASETS.items():
    atm = load_states(os.path.join(args.data_dir, fname))
    variants = atm.attrs["variants"]
    n_prof = atm.sizes["col"] // len(variants)  # profiles per variant
    groups = [v.split("_")[0] if s == "ckdmip" else s for v in variants]
    test_profiles[s] = {g: sorted(rng.choice(n_prof, size=round(TEST_FRACTION * n_prof), replace=False).tolist())
                        for g in dict.fromkeys(groups)}
    is_test = np.zeros(atm.sizes["col"], dtype=bool)
    for i, g in enumerate(groups):
        is_test[[i * n_prof + p for p in test_profiles[s][g]]] = True
    train[s], test[s] = atm.isel(col=np.flatnonzero(~is_test)), atm.isel(col=np.flatnonzero(is_test))
train, test = {s: train[s] for s in datasets}, {s: test[s] for s in datasets}
ref_train = {s: radiative_quantities(rrtmgp, train[s]) for s in datasets}
print("training: " + ", ".join(f"{s} {train[s].sizes['col']}" for s in datasets)
      + f" columns ({1 - TEST_FRACTION:.0%} of the profiles); held out: "
      + ", ".join(f"{s} {test[s].sizes['col']}" for s in datasets), flush=True)

# --- parameter vector x = [nu0, l, log10 kappa0] per triangle; the optimizers see the free parameters in [0, 1] units
base = BASES[name]
tags = [str(t) for t in base["tags"].values]
x0 = np.ravel([[float(base.triangles.loc[t, "nu0"]), float(base.triangles.loc[t, "l"]),
                np.log10(float(base.triangles.loc[t, "kappa0"]))] for t in tags])
bounds = [b for t in tags for b in (NU0_BOUNDS[t], L_BOUNDS[t], LOG_KAPPA0_BOUNDS)]
names = [f"{p}_{t}" for t in tags for p in ("nu0", "l", "log10_kappa0")]
if any(p not in names for p in fixed):
    raise ValueError(f"--fixed must name parameters of {names}")
if any(p not in names or not p.startswith("nu0_") for p in nu0_constrained):
    raise ValueError(f"--nu0-constrained must name nu0 parameters of {names}")
pen_idx = [names.index(p) for p in nu0_constrained]  # positions in x of the constrained nu0
hard_idx = pen_idx if constraint == "hard" else []
free = np.array([p not in fixed for p in names])
lo, hi = np.array(bounds).T
n, n_opt = len(x0), int(free.sum())
unit = [(0.0, 1.0)] * n_opt
# start point in [0, 1] units: the defaults, or the final parameters of --start
u0 = ((np.array(json.load(open(start))["x_final"]) if start else x0) - lo) / (hi - lo)
v0 = u0[free]
print(f"{name}: tuning {n_opt} of {n} parameters" + (f" ({', '.join(fixed)} fixed)" if fixed else ""), flush=True)

# --- optimize
log = []  # one row per loss evaluation: run, C + P (minimized), C, P, C of every dataset, x


def objective(v, run):
    u = u0.copy()
    u[free] = v
    x = lo + np.clip(u, 0.0, 1.0) * (hi - lo)
    x[hard_idx] = x0[hard_idx]  # exactly the published nu0, whatever --start holds
    e = evaluate(to_triangles(x, base), train, ref_train, weights)
    pen = nu0_lambda * sum(((x[j] - x0[j]) / nu0_sigma) ** 2 for j in pen_idx)
    log.append([run, e["C"] + pen, e["C"], pen, *[e[f"C_{s}"] for s in datasets], *x])
    if len(log) % 100 == 0:
        print(f"  {run}: {len(log)} evaluations, C = {e['C']:.6g}, P = {pen:.4g}", flush=True)
    return e["C"] + pen if np.isfinite(e["C"]) else 1e6


records = [{"run": "default", "x": x0.tolist(), "penalty": 0.0,
            "train": evaluate(base, train, ref_train, weights)}]
for run in runs:
    t0, first, res = time.perf_counter(), len(log), None
    if run == "local":
        res = minimize(objective, v0, args=(run,), method="L-BFGS-B", bounds=unit, options={"maxfun": budget})
    elif run == "direct":
        res = direct(objective, unit, args=(run,), maxfun=DIRECT_MAXFUN, maxiter=DIRECT_MAXFUN, locally_biased=False)
    elif run.startswith("de_seed"):
        res = differential_evolution(objective, unit, args=(run,), seed=int(run.removeprefix("de_seed")),
                                     popsize=DE_POPSIZE, maxiter=DE_MAXITER, polish=True)
    elif run == "powell":
        res = minimize(objective, v0, args=(run,), method="Powell", bounds=unit, options={"maxfev": budget})
    elif run == "multistart":
        # L-BFGS-B from the start point, then from scrambled Sobol points, until the budget is used
        for u in np.vstack([v0, qmc.Sobol(n_opt, seed=seed).random(64)]):
            if len(log) - first >= budget:
                break
            res = minimize(objective, u, args=(run,), method="L-BFGS-B", bounds=unit,
                           options={"maxfun": budget - (len(log) - first)})
    elif run == "cmaes":
        # CMA-ES; each time it stops, restart from a random point with twice the population
        u, popsize, rng_cma = v0, None, np.random.default_rng(seed)
        while len(log) - first < budget:
            es = cma.CMAEvolutionStrategy(u, CMA_SIGMA0, {
                "bounds": [0, 1], "seed": seed + 1, "verbose": -9,
                "maxfevals": budget - (len(log) - first), **({"popsize": popsize} if popsize else {})})
            while not es.stop():
                X = es.ask()
                es.tell(X, [objective(x, run) for x in X])
            u, popsize = rng_cma.random(n_opt), 2 * es.popsize
    else:
        raise ValueError(f"unknown method {run}")
    rows = log[first:]
    # the run's result is its evaluation with the lowest C + P
    x = np.array(min(rows, key=lambda r: r[1] if np.isfinite(r[1]) else np.inf)[4 + len(datasets):])
    records.append({
        "run": run, "x": x.tolist(), "nfev": len(rows),
        "seconds": round(time.perf_counter() - t0, 1),
        "message": str(res.message) if res is not None else str(es.stop()),
        "penalty": float(nu0_lambda * sum(((x[j] - x0[j]) / nu0_sigma) ** 2 for j in pen_idx)),
        "train": evaluate(to_triangles(x, base), train, ref_train, weights),
    })
    print(f"  {run:<10} C_train = {records[-1]['train']['C']:.4f}, P = {records[-1]['penalty']:.4f}  "
          f"({len(rows)} evaluations, {records[-1]['seconds']} s)", flush=True)

# --- score on the test profiles and write the results
final = min(records[1:], key=lambda r: r["train"]["C"] + r["penalty"])
ref_test = {s: radiative_quantities(rrtmgp, test[s]) for s in datasets}
result = {
    "set": name, "ratio": ratio, "co2_share": co2_share, "f1": f1, "weights": weights,
    "constraint": constraint,
    "nu0_penalty": {"lambda": nu0_lambda, "sigma": nu0_sigma, "parameters": nu0_constrained,
                    "reference": [float(x0[j]) for j in pen_idx], "final": final["penalty"]},
    "budget": budget, "start": start, "fixed": fixed, "datasets": datasets,
    "parameters": names, "bounds": bounds, "final_run": final["run"], "x_final": final["x"],
    "split": {"test_fraction": TEST_FRACTION, "seed": SPLIT_SEED, "test_profiles": test_profiles},
    "test_default": evaluate(base, test, ref_test, weights),
    "test_final": evaluate(to_triangles(np.array(final["x"]), base), test, ref_test, weights),
    "runs": records,
    "ssm_tuning_version": ssm_tuning.__version__,
}
os.makedirs(args.out, exist_ok=True)
with open(os.path.join(args.out, f"{tag}_runs.json"), "w") as f:
    json.dump(result, f, indent=1)
with open(os.path.join(args.out, f"{tag}_evaluations.csv"), "w", newline="") as f:
    csv.writer(f).writerows([["run", "C_plus_P", "C", "P", *[f"C_{s}" for s in datasets], *names], *log])

if args.slices:
    slice_rows = []  # one row per evaluation: parameter, value, C, C of every dataset
    for j, (a, b) in enumerate(bounds):
        near = final["x"][j] + 0.05 * (b - a) * np.linspace(-1, 1, SLICE_LOCAL_POINTS)
        for v in np.unique(np.concatenate([np.linspace(a, b, SLICE_POINTS), np.clip(near, a, b)])):
            x = np.array(final["x"])
            x[j] = v
            e = evaluate(to_triangles(x, base), train, ref_train, weights)
            slice_rows.append([names[j], v, e["C"], *[e[f"C_{s}"] for s in datasets]])
    with open(os.path.join(args.out, f"{tag}_slices.csv"), "w", newline="") as f:
        csv.writer(f).writerows([["parameter", "value", "C", *[f"C_{s}" for s in datasets]], *slice_rows])

# --- summary
keys = ["C", "C_paper", *WEIGHTS, *[f"C_{s}" for s in datasets]]
print(f"\n{tag}  training set ({sum(a.sizes['col'] for a in train.values())} columns)")
print(f"{'run':<12}" + "".join(f"{k:>14}" for k in keys) + f"{'nfev':>8}{'sec':>8}")
for r in records:
    print(f"{r['run']:<12}" + "".join(f"{r['train'][k]:>14.4f}" for k in keys)
          + f"{r.get('nfev', ''):>8}{r.get('seconds', ''):>8}")
print(f"\n{tag}  test set ({sum(a.sizes['col'] for a in test.values())} columns), final = {final['run']}")
for label in ("test_default", "test_final"):
    print(f"{label:<12}" + "".join(f"{result[label][k]:>14.4f}" for k in keys))
print(f"\nnu0 penalty of the final parameters: P = {final['penalty']:.4f} (lambda = {nu0_lambda:g})")
print(f"\n{'parameter':<22}{'default':>10}{'tuned':>10}{'bounds':>16}")
for p, a, b, (blo, bhi) in zip(names, x0, final["x"], bounds):
    print(f"{p:<22}{a:>10.3f}{b:>10.3f}{f'[{blo:g}, {bhi:g}]':>16}")
print(f"\nwrote {os.path.join(args.out, tag)}_*")
