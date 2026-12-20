"""Analyse finished SSM tuning runs: tables and figures, all in this one script.

scripts/run_tuning.py tunes the triangle parameters and writes one <tag>_runs.json per run. This script does no tuning.
It reads every run in a folder DIR and works through six steps. The notebook analyze_runs.ipynb has the same code, one
step per section, with the figures shown in place.

  step      question it answers                                          files written to DIR
  --------  -----------------------------------------------------------  ---------------------------------------------
  summary   Which run is best, and what were its settings?               summary.csv, summary.md
  metrics   How large are the errors by measures other than the RMSE?    error_metrics.csv
  tradeoff  Does lowering one error raise another?                       figures/tradeoff_<metric>_<y>_vs_<x>[_lam<lam>]
  ratio     How do the errors change with the weight ratio f1/f0?        figures/vs_ratio
  history   How many evaluations did the runs need?                      figures/history
  slices    Which parameters does the loss really constrain?             figures/<tag>_slices, <tag>_sensitivity.csv

Every figure is written as .pdf and .png.

USAGE (from the repository root)
  python analysis/analyze_runs.py results/ratio_sweep                                   every step DIR has data for
  python analysis/analyze_runs.py runs --steps summary                                  only the table of runs
  python analysis/analyze_runs.py results/ratio_sweep --steps summary,tradeoff --lam 0  two steps, only runs with λ = 0
  python analysis/analyze_runs.py results/ratio_sweep --steps tradeoff --metric mae     another error measure

WHAT A STEP NEEDS IN DIR
  all steps  <tag>_runs.json, written by every tuning run
  metrics    also the ssm_tuning package and pyRTE-RRTMGP, because it recomputes the radiation (about 0.2 s per run)
  history    also <tag>_evaluations.csv or .csv.gz, the log of every loss evaluation
  slices     also <tag>_evaluations.csv and <tag>_slices.csv, which needs a run made with  run_tuning.py --slices

WORDS USED BELOW
  triangle set        W26 (3 triangles) or CP26 (4 triangles), the published sets the tuning starts from
  default triangles   the published parameters, before any tuning
  parameters          per triangle: band centre ν0 [cm-1], width l [cm-1], log10 of the peak strength κ0 [m2 kg-1]
  C                   the loss, f0 RMSE(flux) + f1 RMSE(heating) + f2 RMSE(8xCO2 forcing), averaged over the datasets
  f1/f0, CO2 share    weight of heating relative to flux, and f2 / (f0 + f1 + f2)
  C_paper             C at the paper's weights (0.15, 1, 1). Runs with different weights can only be compared by this one
  λ, P                strength of the soft constraint on ν0, and the penalty it adds. The optimizer minimizes C + P
  training, test      half of the profiles are used for tuning, the other half only to report errors. Pick the best run
                      by its TRAINING C_paper and quote its TEST errors
"""

# %% Imports
import argparse
import csv
import glob
import gzip
import json
import os
from collections import Counter
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.cm import ScalarMappable
from matplotlib.colors import ListedColormap, LogNorm
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

# %% Settings, from the command line
QUANTITIES = ["flux", "heating", "forcing_co2"]  # the three terms of the loss
METRICS = ["rmse", "mae", "bias", "p50", "p95", "std", "skill_mse", "skill_mae"]  # explained in step 2
ALL_STEPS = ["summary", "metrics", "tradeoff", "ratio", "history", "slices"]

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("folder", help="folder with *_runs.json files, e.g. results/ratio_sweep or runs")
parser.add_argument("--steps", help=f"comma-separated, from {','.join(ALL_STEPS)} (default: all that have data)")
parser.add_argument("--x", default="heating", choices=QUANTITIES, help="tradeoff: error on the x axis")
parser.add_argument("--y", default="flux", choices=QUANTITIES, help="tradeoff: error on the y axis")
parser.add_argument("--metric", default="rmse", choices=METRICS, help="tradeoff: error measure")
parser.add_argument("--lam", type=float, help="tradeoff: only runs with this λ (default: all)")
args = parser.parse_args()

FOLDER = Path(args.folder)
X, Y, METRIC, LAM = args.x, args.y, args.metric, args.lam
HERE = Path(__file__).resolve().parent  # the analysis/ folder, for paper.mplstyle
steps = args.steps.split(",") if args.steps else list(ALL_STEPS)
if set(steps) - set(ALL_STEPS):
    parser.error(f"unknown step {', '.join(sorted(set(steps) - set(ALL_STEPS)))}; choose from {', '.join(ALL_STEPS)}")

# %% Colours, markers and labels: the same thing looks the same in every figure
plt.style.use(HERE / "paper.mplstyle")  # line widths, 300 dpi, tight margins
plt.rcParams.update({"font.size": 10, "axes.labelsize": 10, "axes.titlesize": 11, "xtick.labelsize": 9, "ytick.labelsize": 9,
                     "legend.fontsize": 10, "legend.frameon": True, "legend.borderpad": 0.6, "legend.handlelength": 2.2,
                     "figure.titlesize": 12, "figure.titleweight": "bold"})
WIDTH = 7.2  # figure width [inch], a two-column journal page
PANEL_LETTER = {"xycoords": "axes fraction", "xytext": (-6, 5), "textcoords": "offset points", "fontsize": 11,
                "fontweight": "bold", "ha": "right", "va": "bottom"}  # A, B, C ... at the top left of each panel

SETS = ["W26", "CP26"]  # panel order
# each λ has its own colour and marker (the colours can be told apart by colour-blind readers)
LAMBDA_STYLE = {0.0: ("#0072B2", "o"), 0.1: ("#E69F00", "^"), 0.3: ("#009E73", "s"), 1.0: ("#CC79A7", "D")}
OTHER_STYLE = ("0.4", "X")  # any other λ
# f1/f0 is a colour scale: light = weighted to the flux, dark = weighted to heating. The palest yellow is cut off.
RATIO_CMAP = ListedColormap(plt.get_cmap("viridis_r")(np.linspace(0.12, 1.0, 256)))
RATIO_NORM = LogNorm(0.4, 70)
PAPER_RATIO = 1 / 0.15  # f1/f0 at the paper's weights

QUANTITY_LABELS = {"flux": "flux", "heating": "heating", "forcing_co2": "CO$_2$ forcing"}
QUANTITY_UNITS = {"flux": "W m$^{-2}$", "heating": "K day$^{-1}$", "forcing_co2": "W m$^{-2}$"}
METRIC_LABELS = {"rmse": "RMSE", "mae": "MAE", "bias": "bias", "p50": "median |error|", "p95": "95th pct |error|",
                 "std": "error std", "skill_mse": "1 - MSE skill", "skill_mae": "1 - MAE skill"}

# %% Load the runs: one dictionary per *_runs.json, used by every step
runs = []
for path in sorted(glob.glob(str(FOLDER / "*_runs.json"))):
    d = json.load(open(path))
    w = d["weights"]  # f0, f1, f2 under the names flux, heating, forcing_co2
    # a file can hold several optimizers; final_run names the one with the lowest training loss
    final = next(r for r in d["runs"] if r["run"] == d["final_run"])
    runs.append({
        "tag": os.path.basename(path).removesuffix("_runs.json"),  # file name, encodes the settings
        "set": d["set"],
        "ratio": w["heating"] / w["flux"],  # f1/f0
        "share": w["forcing_co2"] / sum(w.values()),  # CO2 share
        "lam": d.get("nu0_penalty", {}).get("lambda", 0.0),  # λ; older files without the entry had no penalty
        "fixed": d.get("fixed") or [],  # parameters that were held fixed
        "warm_start": bool(d.get("start")),  # True = started from the result of another run
        "datasets": d.get("datasets", ["ckdmip", "rfmip", "rce"]),
        "test_profiles": d["split"]["test_profiles"],
        "optimizer": d["final_run"],
        "nfev": final.get("nfev", ""),  # number of loss evaluations
        "params": d["parameters"],  # names, e.g. nu0_co2, l_co2, log10_kappa0_co2, ...
        "x_default": d["runs"][0]["x"],  # default parameter values (the first entry is always the default)
        "x": d["x_final"],  # tuned parameter values
        "train": final["train"],  # training scores: C, C_paper, flux, heating, forcing_co2
        "test": d["test_final"],  # test scores of the tuned triangles
        "test_default": d["test_default"],  # test scores of the default triangles
    })
if not runs:
    raise SystemExit(f"{FOLDER}: no *_runs.json files")

# optional inputs of the last two steps
logs = sorted(glob.glob(str(FOLDER / "*_evaluations.csv")) + glob.glob(str(FOLDER / "*_evaluations.csv.gz")))
slice_files = sorted(glob.glob(str(FOLDER / "*_slices.csv")))
print(f"{FOLDER}: {len(runs)} runs, {len(logs)} evaluation logs, {len(slice_files)} slice files")

# %% Leave out the steps this folder has no data for (an error if the step was asked for with --steps)
missing = {}
if any(r["test_profiles"] != runs[0]["test_profiles"] or r["datasets"] != runs[0]["datasets"] for r in runs):
    missing["metrics"] = "the runs use different datasets or test profiles; put them in separate folders"
if len({round(r["ratio"], 3) for r in runs}) < 2:
    missing["ratio"] = "all runs have the same f1/f0"
if not logs:
    missing["history"] = "no *_evaluations.csv"
if not slice_files:
    missing["slices"] = "no *_slices.csv; rerun the tuning with --slices"
for step in [s for s in steps if s in missing]:
    if args.steps:
        raise SystemExit(f"cannot do step {step}: {missing[step]}")
    print(f"skipping step {step}: {missing[step]}")
    steps.remove(step)

# %% STEP 1 - summary: one row per run
# Settings, training and test scores and final band centres of every run, ranked by training C_paper within each set.
# summary.csv has every column at full precision; summary.md is a shorter, rounded version to read.
if "summary" in steps:
    # --- the full table
    table = []
    for r in runs:
        table.append({
            "tag": r["tag"], "set": r["set"], "final_run": r["optimizer"], "ratio": r["ratio"], "co2_share": r["share"],
            "lambda": r["lam"], "fixed": "-".join(r["fixed"]), "warm_start": "yes" if r["warm_start"] else "",
            "nfev": r["nfev"],
            "train_C_paper": r["train"]["C_paper"],
            "test_C_paper": r["test"]["C_paper"],
            "test_default_C_paper": r["test_default"]["C_paper"],
            "test_flux": r["test"]["flux"], "test_heating": r["test"]["heating"], "test_forcing_co2": r["test"]["forcing_co2"],
            **{p: x for p, x in zip(r["params"], r["x"]) if p.startswith("nu0_")},
        })
    table.sort(key=lambda t: (t["set"] != "W26", t["train_C_paper"]))  # W26 first, best training score on top
    columns = list(dict.fromkeys(k for t in table for k in t))  # CP26 has one triangle more, so collect all columns
    with open(FOLDER / "summary.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=columns)
        writer.writeheader()
        writer.writerows(table)

    # --- the short table, without columns that are empty for every run
    show = ["set", "final_run", "ratio", "co2_share", "lambda", "fixed", "nfev", "train_C_paper", "test_C_paper",
            "test_flux", "test_heating", "test_forcing_co2", "nu0_co2"]
    show = [k for k in show if any(t.get(k) not in ("", None) for t in table)]
    md = [f"# {FOLDER.resolve().name}: {len(table)} runs, ranked by train C_paper within each set", "",
          "Test scores on the held-out profiles; RMSE units: flux and forcing W m-2, heating K day-1.", "",
          "| " + " | ".join(show) + " |", "|" + "---|" * len(show)]
    for t in table:
        md.append("| " + " | ".join(f"{t[k]:.4g}" if isinstance(t.get(k), float) else str(t.get(k, "")) for k in show) + " |")
    for s in dict.fromkeys(t["set"] for t in table):
        best = next(t for t in table if t["set"] == s)  # the table is sorted, so the first one is the best
        md += ["", f"{s}: best train C_paper {best['train_C_paper']:.4f} ({best['tag']}), test C_paper "
                   f"{best['test_C_paper']:.4f} vs {best['test_default_C_paper']:.4f} for the default triangles."]
    (FOLDER / "summary.md").write_text("\n".join(md) + "\n")
    print("\n".join(md))
    print(f"\nwrote {FOLDER}/summary.csv and summary.md")

# %% STEP 2 - metrics: test errors by other measures than the RMSE
# The tuning minimizes RMSEs, which large errors dominate. This step recomputes the radiation with the default and the
# tuned triangles on the test profiles, takes the error err = SSM - RRTMGP and measures it in eight ways:
#   rmse       sqrt(mean(err^2)), what the loss uses. It must match the value stored in the run, or the script stops
#   mae        mean(|err|), less sensitive to a few large errors
#   bias       mean(err). All three quantities are negative on average, so: net flux (down - up) bias below 0 = net
#              upward flux too large; heating bias above 0 = too little cooling; forcing bias above 0 = too weak
#   p50, p95   median and 95th percentile of |err|
#   std        standard deviation of err, the spread that is left without the bias
#   skill_mse  1 - mean(err^2) / mean(err_default^2): 0 = no better than the default triangles, 1 = perfect,
#              below 0 = worse than the default
#   skill_mae  the same with mean(|err|)
# Each is computed per dataset over all levels and columns, then averaged over the datasets with equal weight.
if "metrics" in steps:
    # only this step needs the radiation code, so the others work without it
    from pyrte_rrtmgp.rrtmgp import GasOptics as GasOptics_rrtmgp
    from pyrte_rrtmgp.rrtmgp.data_files import GasOpticsFiles
    from pyrte_rrtmgp.ssm import GasOptics as GasOptics_ssm

    from ssm_tuning.loss import DATA_DIR, load_states, radiative_quantities
    from ssm_tuning.tune import BASES, DATASETS, RRTMGP_FILE, to_triangles

    # --- the test profiles and the RRTMGP reference on them
    datasets = runs[0]["datasets"]
    rrtmgp = (GasOptics_rrtmgp(file_path=RRTMGP_FILE) if os.path.isfile(RRTMGP_FILE)  # already downloaded
              else GasOptics_rrtmgp(gas_optics_file=GasOpticsFiles.LW_G256))
    atm, ref = {}, {}
    for s in datasets:
        states = load_states(os.path.join(DATA_DIR, DATASETS[s]))
        # A file holds the same n_prof profiles several times, once per variant (e.g. present-day and preindustrial
        # gases), one variant after the other: column = variant number * n_prof + profile number.
        variants = states.attrs["variants"]
        n_prof = states.sizes["col"] // len(variants)
        # The split is stored per group of variants that share their profiles. CKDMIP has two groups (evaluation1,
        # evaluation2); RFMIP and RCE have one each.
        groups = [v.split("_")[0] if s == "ckdmip" else s for v in variants]
        columns = sorted(i * n_prof + p for i, g in enumerate(groups) for p in runs[0]["test_profiles"][s][g])
        atm[s] = states.isel(col=columns)
        ref[s] = radiative_quantities(rrtmgp, atm[s])  # flux, heating, forcing_co2
    print("test columns: " + ", ".join(f"{s} {atm[s].sizes['col']}" for s in datasets), flush=True)

    # --- the errors of the default triangles and of every run
    metric_rows, largest_mismatch = [], 0.0
    for name in dict.fromkeys(r["set"] for r in runs):
        of_set = [r for r in runs if r["set"] == name]
        # The default triangles come first, because the skills compare every run with them.
        todo = [{"tag": "default", "ratio": "", "lam": "", "triangles": BASES[name], "stored": of_set[0]["test_default"]}]
        todo += [{"tag": r["tag"], "ratio": r["ratio"], "lam": r["lam"], "stored": r["test"],
                  "triangles": to_triangles(np.array(r["x"]), BASES[name])} for r in of_set]
        mse_default, mae_default = {}, {}
        for t in todo:
            est = {s: radiative_quantities(GasOptics_ssm(spectral_data=t["triangles"]), atm[s]) for s in datasets}
            row = {"tag": t["tag"], "set": name, "ratio": t["ratio"], "lambda": t["lam"]}
            for q in QUANTITIES:
                err = {s: est[s][q] - ref[s][q] for s in datasets}
                mse = {s: np.mean(err[s] ** 2) for s in datasets}
                mae = {s: np.mean(np.abs(err[s])) for s in datasets}
                if t["tag"] == "default":
                    mse_default[q], mae_default[q] = mse, mae
                row[f"{q}_rmse"] = float(np.mean([np.sqrt(mse[s]) for s in datasets]))
                row[f"{q}_mae"] = float(np.mean([mae[s] for s in datasets]))
                row[f"{q}_bias"] = float(np.mean([np.mean(err[s]) for s in datasets]))
                row[f"{q}_p50"] = float(np.mean([np.percentile(np.abs(err[s]), 50) for s in datasets]))
                row[f"{q}_p95"] = float(np.mean([np.percentile(np.abs(err[s]), 95) for s in datasets]))
                row[f"{q}_std"] = float(np.mean([np.std(err[s]) for s in datasets]))
                row[f"{q}_skill_mse"] = float(np.mean([1 - mse[s] / mse_default[q][s] for s in datasets]))
                row[f"{q}_skill_mae"] = float(np.mean([1 - mae[s] / mae_default[q][s] for s in datasets]))
                # check: the RMSE must be the one stored by the tuning run
                mismatch = abs(row[f"{q}_rmse"] - t["stored"][q]) / t["stored"][q]
                largest_mismatch = max(largest_mismatch, mismatch)
                if mismatch > 1e-6:
                    raise SystemExit(f"{t['tag']}: {q} RMSE is {row[f'{q}_rmse']}, but the run stored {t['stored'][q]}. "
                                     "Is rte_rrtmgp the version in environment.yml?")
            metric_rows.append(row)
    with open(FOLDER / "error_metrics.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(metric_rows[0]))
        writer.writeheader()
        writer.writerows(metric_rows)
    print(f"recomputed RMSEs match the stored ones (largest relative difference {largest_mismatch:.1e})")
    print(f"wrote {FOLDER}/error_metrics.csv ({len(metric_rows)} rows)")

# %% STEP 3 - tradeoff: one test error against another
# One panel per triangle set, one marker per run. How to read it:
#   colour      f1/f0: light = weighted to the flux, dark = weighted to heating
#   black ring  the paper's weights (0.15, 1, 1)
#   shape       λ, the strength of the soft ν0 constraint (only if the runs have several)
# Points from the upper left to the lower right = a trade-off. The correlation r is printed: close to -1 = lowering one
# error raises the other. X, Y, METRIC and LAM choose the two errors, the error measure and the runs.
if "tradeoff" in steps:
    # --- x and y of every run
    chosen = [r for r in runs if LAM is None or abs(r["lam"] - LAM) < 1e-12]
    if not chosen:
        raise SystemExit(f"no runs with λ = {LAM:g}")
    if METRIC != "rmse" and not (FOLDER / "error_metrics.csv").is_file():
        raise SystemExit(f"{METRIC} needs {FOLDER}/error_metrics.csv: do step metrics first")
    stored = ({} if METRIC == "rmse" else
              {(m["set"], m["tag"]): m for m in csv.DictReader(open(FOLDER / "error_metrics.csv"))})
    points = []
    for r in chosen:
        if METRIC == "rmse":  # stored in the run itself
            x, y = r["test"][X], r["test"][Y]
        else:  # from step 2
            x, y = (float(stored[r["set"], r["tag"]][f"{q}_{METRIC}"]) for q in (X, Y))
        points.append({"set": r["set"], "lam": r["lam"], "ratio": r["ratio"], "share": round(r["share"], 3), "x": x, "y": y,
                       "paper": abs(r["ratio"] - PAPER_RATIO) < 0.01 and abs(r["share"] - 1 / 2.15) < 0.005})
    if METRIC.startswith("skill"):  # plot 1 - skill, so that lower is better (1 = as good as the default triangles)
        points = [p | {"x": 1 - p["x"], "y": 1 - p["y"]} for p in points]

    # --- figure
    sets = [s for s in SETS if any(p["set"] == s for p in points)]
    lams = sorted({p["lam"] for p in points})
    fig, axes = plt.subplots(1, len(sets), figsize=(WIDTH, 3.9), squeeze=False, layout="constrained")
    for i, (ax, s) in enumerate(zip(axes[0], sets)):
        pts = [p for p in points if p["set"] == s]
        for lam in lams:
            sel = [p for p in pts if p["lam"] == lam]
            ax.scatter([p["x"] for p in sel], [p["y"] for p in sel], c=[p["ratio"] for p in sel], cmap=RATIO_CMAP,
                       norm=RATIO_NORM, marker=LAMBDA_STYLE.get(lam, OTHER_STYLE)[1], s=65, edgecolors="black",
                       linewidths=0.6, zorder=3)
        paper = [p for p in pts if p["paper"]]
        ax.scatter([p["x"] for p in paper], [p["y"] for p in paper], s=190, facecolors="none", edgecolors="black",
                   linewidths=1.4, zorder=4)
        ax.margins(0.12)
        if METRIC == "bias":  # lines at zero bias
            ax.axhline(0, color="black", lw=0.8, ls="--", zorder=1)
            ax.axvline(0, color="black", lw=0.8, ls="--", zorder=1)
        x_label, y_label = (f"{QUANTITY_LABELS[q]} {METRIC_LABELS[METRIC]}" if METRIC.startswith("skill") else
                            f"{QUANTITY_LABELS[q]} {METRIC_LABELS[METRIC]} ({QUANTITY_UNITS[q]})" for q in (X, Y))
        ax.set_xlabel(x_label[0].upper() + x_label[1:])
        if i == 0:
            ax.set_ylabel(y_label[0].upper() + y_label[1:])
        ax.set_title(s)
        ax.annotate("ABCDEFGHIJKL"[i], (0, 1), **PANEL_LETTER)
        if len(pts) > 2:
            r_xy = np.corrcoef([p["x"] for p in pts], [p["y"] for p in pts])[0, 1]
            print(f"{s}: correlation of {Y} and {X} r = {r_xy:+.2f} over {len(pts)} runs")

    ticks = sorted({round(p["ratio"], 3) for p in points})
    if len(ticks) > 1:  # no colour bar if all runs have the same f1/f0
        cbar = fig.colorbar(ScalarMappable(norm=RATIO_NORM, cmap=RATIO_CMAP), ax=axes, aspect=25)
        cbar.set_label("Weight ratio f$_1$/f$_0$ (heating / flux)")
        if len(ticks) > 10:  # too many different ratios to label each one
            ticks = [0.5, 1, 2, 5, 10, 20, 50]
        ticks = [t for t in ticks if RATIO_NORM.vmin <= t <= RATIO_NORM.vmax]
        cbar.set_ticks(ticks, labels=[f"{t:.3g}" for t in ticks])
        cbar.minorticks_off()

    # the λ markers get a white fill in the legend, because the colour means f1/f0
    handles = [Line2D([], [], ls="", marker="o", markersize=12, markerfacecolor="none", markeredgecolor="black",
                      markeredgewidth=1.4, label="paper's weights")]
    if len(lams) > 1:
        handles += [Line2D([], [], ls="", marker=LAMBDA_STYLE.get(lam, OTHER_STYLE)[1], markersize=7,
                           markerfacecolor="white", markeredgecolor="black", label=f"λ = {lam:g}") for lam in lams]
    fig.legend(handles=handles, loc="outside lower center", ncol=len(handles))
    word = "error" if METRIC == "rmse" else METRIC_LABELS[METRIC]
    title = f"{QUANTITY_LABELS[Y]} {word} vs. {QUANTITY_LABELS[X]} {word}"
    fig.suptitle(title[0].upper() + title[1:])

    stem = f"tradeoff_{METRIC}_{Y}_vs_{X}" + (f"_lam{LAM:g}" if LAM is not None else "")
    (FOLDER / "figures").mkdir(exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(FOLDER / "figures" / f"{stem}.{ext}")
    print(f"wrote {FOLDER}/figures/{stem}.pdf and .png")

# %% STEP 4 - ratio: test errors and CO2 ν0 against the weight ratio f1/f0
# One column per triangle set, one line per λ. The rows are the three test RMSEs, the overall test score C_paper and the
# tuned CO2 band centre ν0. The black vertical line is the paper's f1/f0 of 6.67.
# ν0 cannot move smoothly: the SSM computes absorption on a fixed grid of wavenumbers (every 73.75 cm-1, here 640 and
# 713.75), and the loss peaks when ν0 sits on a grid point. So ν0 settles in one of several separate minima ("basins"),
# and when it jumps from one to another, the errors usually jump with it.
if "ratio" in steps:
    # --- only runs with the most common CO2 share, so that the lines differ in f1/f0 and λ alone
    common_share = Counter(round(r["share"], 3) for r in runs).most_common(1)[0][0]
    chosen = [r for r in runs if round(r["share"], 3) == common_share]
    sets = [s for s in SETS if any(r["set"] == s for r in chosen)]
    lams = sorted({r["lam"] for r in chosen})
    ratios = sorted({round(r["ratio"], 3) for r in chosen})
    panels = [("flux", "Flux RMSE\n(W m$^{-2}$)"), ("heating", "Heating RMSE\n(K day$^{-1}$)"),
              ("forcing_co2", "CO$_2$ forcing RMSE\n(W m$^{-2}$)"), ("C_paper", "Overall score\nC$_{paper}$"),
              ("nu0_co2", "CO$_2$ ν$_0$\n(cm$^{-1}$)")]

    # --- figure
    fig, axes = plt.subplots(len(panels), len(sets), figsize=(WIDTH, 9.2), sharex=True, sharey="row", squeeze=False,
                             layout="constrained")
    for j, s in enumerate(sets):
        of_set = [r for r in chosen if r["set"] == s]
        k = of_set[0]["params"].index("nu0_co2")
        for i, (key, label) in enumerate(panels):
            ax = axes[i, j]
            for lam in lams:
                color, marker = LAMBDA_STYLE.get(lam, OTHER_STYLE)
                line = sorted((r for r in of_set if r["lam"] == lam), key=lambda r: r["ratio"])
                ax.plot([r["ratio"] for r in line], [r["x"][k] if key == "nu0_co2" else r["test"][key] for r in line],
                        color=color, marker=marker, markersize=6, lw=1.4, zorder=4 if lam == 0 else 3,
                        label=f"λ = {lam:g}" + (" (no penalty)" if lam == 0 else ""))
            ax.axvline(PAPER_RATIO, color="black", lw=1.2, zorder=1, label="paper's weights")
            if j == 0:
                ax.set_ylabel(label)
            ax.annotate("ABCDEFGHIJKL"[i * len(sets) + j], (0, 1), **PANEL_LETTER)
        axes[0, j].set_title(s)
        axes[-1, j].set_xlabel("Weight ratio f$_1$/f$_0$ (heating / flux)")
        best = min(of_set, key=lambda r: r["train"]["C_paper"])  # chosen on training, reported on test
        print(f"{s}: lowest training C_paper at f1/f0 = {best['ratio']:.3g}, λ = {best['lam']:g}; "
              f"its test C_paper is {best['test']['C_paper']:.3f}")
    axes[0, 0].set_xscale("log")  # shared by all panels
    axes[0, 0].set_xticks(ratios, labels=[f"{t:.3g}" for t in ratios])
    axes[0, 0].minorticks_off()
    for ax in axes[:, 0]:  # at least four round numbers on every y axis
        ax.yaxis.set_major_locator(MaxNLocator(nbins=7, steps=[1, 2, 2.5, 5, 10], min_n_ticks=4))
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncol=len(labels), columnspacing=1.2, handlelength=1.8)
    fig.suptitle("Effect of the heating / flux weight ratio")
    (FOLDER / "figures").mkdir(exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(FOLDER / "figures" / f"vs_ratio.{ext}")
    print(f"wrote {FOLDER}/figures/vs_ratio.pdf and .png ({len(chosen)} runs with CO2 share {common_share})")

# %% STEP 5 - history: best loss so far against the number of evaluations
# One line per run. A flat end means that more evaluations would hardly have helped. The dot marks the first evaluation
# within 1 % of the final loss; the count is printed. The loss is the one the optimizer minimized (C + P at the run's own
# weights), so compare the shapes of the lines, not their heights. The figure starts at evaluation 10: the first
# 10 (W26) or 13 (CP26) evaluations only measure the slope of the loss, with one small step in each parameter.
if "history" in steps:
    # --- best loss so far, for every log
    TOL = 0.01
    info = {r["tag"]: r for r in runs}
    lines = []
    for path in logs:
        tag = os.path.basename(path).split("_evaluations.csv")[0]
        rows = list(csv.reader(gzip.open(path, "rt") if path.endswith(".gz") else open(path)))
        header, rows = rows[0], rows[1:]
        column = header.index("C_plus_P" if "C_plus_P" in header else "C")  # runs without a penalty option have only C
        for optimizer in dict.fromkeys(r[0] for r in rows):  # the first column names the optimizer
            loss = np.array([float(r[column]) for r in rows if r[0] == optimizer])
            best = np.minimum.accumulate(np.where(np.isfinite(loss), loss, np.inf))
            lines.append({"set": info[tag]["set"] if tag in info else tag.split("_")[0],
                          "ratio": info[tag]["ratio"] if tag in info else None,
                          "best": best, "n_tol": int(np.argmax(best <= (1 + TOL) * best[-1])) + 1})

    # --- figure
    sets = [s for s in SETS if any(h["set"] == s for h in lines)]
    ratios = sorted({round(h["ratio"], 3) for h in lines if h["ratio"]})
    fig, axes = plt.subplots(1, len(sets), figsize=(WIDTH, 3.5), sharey=True, squeeze=False, layout="constrained")
    for i, (ax, s) in enumerate(zip(axes[0], sets)):
        of_set = [h for h in lines if h["set"] == s]
        for h in of_set:
            color = RATIO_CMAP(RATIO_NORM(h["ratio"])) if len(ratios) > 1 and h["ratio"] else "#0072B2"
            ax.plot(np.arange(1, len(h["best"]) + 1), h["best"], color=color, lw=2)
            ax.plot(h["n_tol"], h["best"][h["n_tol"] - 1], "o", color="#D55E00", markersize=9, markeredgecolor="black",
                    markeredgewidth=0.8, zorder=3)
        ax.set_xscale("log")
        ax.set_xlim(left=10)
        ax.set_xlabel("Number of evaluations")
        if i == 0:
            ax.set_ylabel("Best loss so far")
        ax.set_title(s)
        ax.annotate("ABCDEFGHIJKL"[i], (0, 1), **PANEL_LETTER)
        print(f"{s}: within {TOL:.0%} of the final loss after {np.median([h['n_tol'] for h in of_set]):.0f} evaluations"
              + (f" (median of {len(of_set)} runs)" if len(of_set) > 1 else ""))
    lowest = min(h["best"][-1] for h in lines)
    after_10 = max(h["best"][min(9, len(h["best"]) - 1)] for h in lines)
    axes[0, 0].set_ylim(0.95 * lowest, after_10 + 0.05 * lowest)
    if len(ratios) > 1:  # several weight ratios: show them as colours
        cbar = fig.colorbar(ScalarMappable(norm=RATIO_NORM, cmap=RATIO_CMAP), ax=axes, aspect=25)
        cbar.set_label("Weight ratio f$_1$/f$_0$ (heating / flux)")
        ticks = [0.5, 1, 2, 5, 10, 20, 50]
        cbar.set_ticks(ticks, labels=[f"{t:g}" for t in ticks])
        cbar.minorticks_off()
    fig.legend(handles=[Line2D([], [], color="0.3" if len(ratios) > 1 else "#0072B2", lw=2, label="best loss so far"),
                        Line2D([], [], ls="", marker="o", color="#D55E00", markersize=9, markeredgecolor="black",
                               label=f"within {TOL:.0%} of the final loss")], loc="outside lower center", ncol=2)
    fig.suptitle("Loss during the optimization")
    (FOLDER / "figures").mkdir(exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(FOLDER / "figures" / f"history.{ext}")
    print(f"wrote {FOLDER}/figures/history.pdf and .png ({len(lines)} runs)")

# %% STEP 6 - slices: how tightly the loss constrains each parameter
# One figure per run made with --slices, one row per triangle and one panel per parameter. The black vertical line is the
# tuned value, and there are two curves of the training loss C:
#   blue line    "only this parameter changes", the slice: all other parameters stay at their tuned values
#   orange dots  "all parameters can change", the envelope: the lowest C the optimizer ever found with this parameter near
#                that value, whatever the others were
# Narrow curves = the loss pins the parameter down. A narrow slice with a wide envelope = the other parameters can make
# up for a change in this one, so its tuned value means little on its own. The envelope only knows the points the
# optimizer visited, so the true one can be lower.
# After a short run that can make the envelope look narrower than the slice.
# The table (printed and <tag>_sensitivity.csv) gives the range of each parameter where C stays within 1 % of the final C.
if "slices" in steps:
    TOL = 0.01
    N_BINS = 60  # bins of the envelope across the search range
    SYMBOLS = {"nu0": "Band centre ν$_0$ (cm$^{-1}$)", "l": "Width $\\ell$ (cm$^{-1}$)",
               "log10": "Strength log$_{10}$ κ$_0$"}
    TRIANGLES = {"co2": "CO$_2$", "h2o-rot": "H$_2$O rotational", "h2o-vr": "H$_2$O vib-rot", "h2o-cont": "H$_2$O continuum"}
    for path in slice_files:
        # --- the run, its slices and its evaluation log
        folder, tag = Path(path).parent, os.path.basename(path).removesuffix("_slices.csv")
        d = json.load(open(folder / f"{tag}_runs.json"))
        final = next(r for r in d["runs"] if r["run"] == d["final_run"])
        slices = list(csv.DictReader(open(path)))  # columns: parameter, value, C, C_<dataset>
        log_path = next(str(p) for p in (folder / f"{tag}_evaluations.csv", folder / f"{tag}_evaluations.csv.gz")
                        if p.is_file())
        log = list(csv.reader(gzip.open(log_path, "rt") if log_path.endswith(".gz") else open(log_path)))
        log_c = np.array([float(r[log[0].index("C")]) for r in log[1:]])
        datasets = [k.removeprefix("C_") for k in slices[0] if k.startswith("C_")]
        c_final = final["train"]["C"]
        c_max = (1 + TOL) * c_final  # "within 1 %" means C <= c_max

        # --- figure: one row per triangle, columns ν0, l, log10 κ0
        n_triangles = len(d["parameters"]) // 3
        fig, axes = plt.subplots(n_triangles, 3, figsize=(WIDTH, 2.1 * n_triangles + 0.9), sharey=True, squeeze=False,
                                 layout="constrained")
        sensitivity = []
        for j, (ax, p, (lo, hi)) in enumerate(zip(axes.flat, d["parameters"], d["bounds"])):
            x_final, x_default = final["x"][j], d["runs"][0]["x"][j]  # tuned and default value

            # slice: walk left (a) and right (b) from the tuned value for as long as C stays below c_max
            points = sorted((r for r in slices if r["parameter"] == p), key=lambda r: float(r["value"]))
            v, c = np.array([float(r["value"]) for r in points]), np.array([float(r["C"]) for r in points])
            a = b = int(np.argmin(abs(v - x_final)))
            while a > 0 and c[a - 1] <= c_max:
                a -= 1
            while b < len(v) - 1 and c[b + 1] <= c_max:
                b += 1

            # envelope: sort all logged evaluations into bins of this parameter and keep the lowest C of each bin
            edges = np.linspace(lo, hi, N_BINS + 1)
            values = np.array([float(r[log[0].index(p)]) for r in log[1:]])
            in_bin = np.clip(np.digitize(values, edges) - 1, 0, N_BINS - 1)
            envelope = np.array([log_c[in_bin == n].min() if np.any(in_bin == n) else np.nan for n in range(N_BINS)])
            good = np.flatnonzero(envelope <= c_max)
            e_lo, e_hi = (edges[good.min()], edges[good.max() + 1]) if good.size else (np.nan, np.nan)

            sensitivity.append({
                "parameter": p, "final": x_final, "default": x_default, "lower_bound": lo, "upper_bound": hi,
                "slice_lo": v[a], "slice_hi": v[b], "slice_width_%": 100 * (v[b] - v[a]) / (hi - lo),
                "envelope_lo": e_lo, "envelope_hi": e_hi, "envelope_width_%": 100 * (e_hi - e_lo) / (hi - lo),
                # where each dataset alone would put the parameter; large differences = the datasets disagree
                **{f"argmin_{s}": v[np.argmin([float(r[f"C_{s}"]) for r in points])] for s in datasets}})

            ax.axvline(x_final, color="black", lw=1.2, zorder=1, label="tuned value")
            ax.plot(v, c, color="#0072B2", lw=2, zorder=3, label="only this parameter changes")
            ax.plot(0.5 * (edges[:-1] + edges[1:]), envelope, color="#E69F00", ls="", marker="o", markersize=4.5,
                    markeredgecolor="black", markeredgewidth=0.4, zorder=4, label="all parameters can change")
            ax.set_xlim(lo - 0.03 * (hi - lo), hi + 0.03 * (hi - lo))  # the search range and a small margin
            ax.set_xlabel(SYMBOLS[p.split("_")[0]])
            if j % 3 == 0:
                ax.set_ylabel(f"{TRIANGLES[p.removeprefix('nu0_')]}\nLoss C")
            ax.annotate("ABCDEFGHIJKL"[j], (0, 1), **PANEL_LETTER)
        axes[0, 0].set_ylim(0.93 * c_final, 1.8 * c_final)  # shared by all panels; higher values are cut off
        handles, labels = axes[0, 0].get_legend_handles_labels()
        fig.legend(handles, labels, loc="outside lower center", ncol=3)
        fig.suptitle("Loss around the tuned parameters")
        (folder / "figures").mkdir(exist_ok=True)
        for ext in ("pdf", "png"):
            fig.savefig(folder / "figures" / f"{tag}_slices.{ext}")

        # --- the same ranges as a table
        with open(folder / f"{tag}_sensitivity.csv", "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(sensitivity[0]))
            writer.writeheader()
            writer.writerows(sensitivity)
        print(f"\n{tag}: range where C stays within {TOL:.0%} of the final C = {c_final:.4f}")
        print(f"{'parameter':<22}{'final':>9}{'slice range':>22}{'%':>6}{'envelope range':>22}{'%':>6}")
        for r in sensitivity:
            slice_range = f"[{r['slice_lo']:.2f}, {r['slice_hi']:.2f}]"
            envelope_range = f"[{r['envelope_lo']:.2f}, {r['envelope_hi']:.2f}]"
            print(f"{r['parameter']:<22}{r['final']:>9.2f}{slice_range:>22}{r['slice_width_%']:>6.1f}"
                  f"{envelope_range:>22}{r['envelope_width_%']:>6.1f}")
        print(f"wrote {folder}/figures/{tag}_slices.pdf and .png, {tag}_sensitivity.csv")
