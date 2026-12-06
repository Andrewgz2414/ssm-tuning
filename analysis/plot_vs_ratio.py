"""Test errors and the tuned CO2 band centre against the weight ratio f1/f0, one line per nu0 penalty lambda.

Rows: test RMSE of net flux, heating rate and 8xCO2 forcing, test C_paper (the loss at the paper's weights, comparable
between runs), and the final nu0 of the CO2 triangle with the SSM spectral grid points as faint lines (the loss peaks
when nu0 sits on a grid point, so nu0 settles in basins between them). Columns: triangle sets. Dashed grey =
the default triangles; dotted vertical = the paper's ratio 6.67. Only runs whose CO2 share equals the most common one
in DIR are drawn, so the lines differ only in f1/f0 and lambda.

  usage:  python analysis/plot_vs_ratio.py DIR      e.g. results/ratio_sweep
  output: DIR/figures/vs_ratio.pdf and .png
"""

import glob
import json
import os
import sys
from collections import Counter
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

plt.style.use(Path(__file__).with_name("paper.mplstyle"))
from fig_config import DEFAULT_COLOR, LAMBDA_MARKERS, PAPER_RATIO, QUANTITY_LABELS, QUANTITY_UNITS, SETS  # noqa: E402
from helpers import DOUBLE_COL, layout_check, panel_label, ref_line, save_figure, shared_legend  # noqa: E402

if len(sys.argv) != 2:
    raise SystemExit(__doc__)
folder = sys.argv[1]
GRID = np.linspace(50.0, 3000.0, 41)  # SSM spectral grid [cm-1]

runs = []
for p in sorted(glob.glob(os.path.join(folder, "*_runs.json"))):
    d = json.load(open(p))
    w = d["weights"]
    final = next(r for r in d["runs"] if r["run"] == d["final_run"])
    runs.append({"set": d["set"], "ratio": w["heating"] / w["flux"], "share": round(w["forcing_co2"] / sum(w.values()), 3),
                 "lam": d.get("nu0_penalty", {}).get("lambda", 0.0), "test": d["test_final"], "default": d["test_default"],
                 "train_C_paper": final["train"]["C_paper"],
                 "nu0_co2": d["x_final"][d["parameters"].index("nu0_co2")],
                 "nu0_co2_default": d["runs"][0]["x"][d["parameters"].index("nu0_co2")]})
if not runs:
    raise SystemExit(f"{folder}: no *_runs.json files")
share = Counter(r["share"] for r in runs).most_common(1)[0][0]
runs = [r for r in runs if r["share"] == share]
sets = [s for s in SETS if any(r["set"] == s for r in runs)]
lams = sorted({r["lam"] for r in runs})
blues = plt.get_cmap("Blues")
LAM_COLORS = {lam: blues(0.45 + 0.5 * i / max(len(lams) - 1, 1)) for i, lam in enumerate(lams)}  # darker = larger lambda

rows = [("flux", f"{QUANTITY_LABELS['flux']}\nRMSE ({QUANTITY_UNITS['flux']})"),
        ("heating", f"{QUANTITY_LABELS['heating']}\nRMSE ({QUANTITY_UNITS['heating']})"),
        ("forcing_co2", f"{QUANTITY_LABELS['forcing_co2']}\nRMSE ({QUANTITY_UNITS['forcing_co2']})"),
        ("C_paper", "test C$_{paper}$"),
        ("nu0_co2", "CO$_2$ \u03bd$_0$ (cm$^{-1}$)")]
fig = plt.figure(figsize=(DOUBLE_COL, 7.6))
gs = fig.add_gridspec(len(rows), len(sets), hspace=0.32, wspace=0.18)
axes = np.array([[fig.add_subplot(gs[i, j]) for j in range(len(sets))] for i in range(len(rows))])
for j, s in enumerate(sets):
    pts = [r for r in runs if r["set"] == s]
    best = min(pts, key=lambda r: r["train_C_paper"])  # select on training, report test
    for i, (key, label) in enumerate(rows):
        ax = axes[i, j]
        for lam in lams:
            line = sorted((r for r in pts if r["lam"] == lam), key=lambda r: r["ratio"])
            yv = [r[key] if key == "nu0_co2" else r["test"][key] for r in line]
            ax.plot([r["ratio"] for r in line], yv, color=LAM_COLORS[lam], marker=LAMBDA_MARKERS.get(lam, "X"),
                    markersize=3.5, lw=1.2, label=f"λ = {lam:g}")
        if key == "nu0_co2":
            lo, hi = ax.get_ylim()
            for g in GRID[(GRID > lo - 20) & (GRID < hi + 20)]:
                ax.axhline(g, color="0.7", lw=0.5, alpha=0.6, zorder=0)
            ref_line(ax, pts[0]["nu0_co2_default"], color=DEFAULT_COLOR, label="default triangles")
            ax.set_ylim(lo, hi)
        else:
            dflt = pts[0]["default"][key]
            lo, hi = ax.get_ylim()
            if dflt <= hi + 0.5 * (hi - lo):  # draw the default only when it does not squash the tuned runs
                ref_line(ax, dflt, color=DEFAULT_COLOR, label="default triangles")
            else:
                ax.text(1.0, 1.02, f"default {dflt:.3g} (off scale)", transform=ax.transAxes, ha="right",
                        va="bottom", fontsize=7, color=DEFAULT_COLOR)
        ref_line(ax, PAPER_RATIO, axis="x", color="0.5", ls=":", label="paper ratio")
        ax.set_xscale("log")
        ratios = sorted({round(r["ratio"], 3) for r in pts})
        ax.set_xticks(ratios)
        ax.set_xticklabels([f"{r:.3g}" for r in ratios] if i == len(rows) - 1 else [])
        ax.minorticks_off()
        if j == 0:
            ax.set_ylabel(label)
        panel_label(ax, f"({chr(97 + i * len(sets) + j)})")
    axes[0, j].set_title(f"{s}: best by train C$_{{paper}}$ is f$_1$/f$_0$ = {best['ratio']:.3g}, λ = {best['lam']:g}\n"
                         f"test C$_{{paper}}$ {best['test']['C_paper']:.3f} (default {pts[0]['default']['C_paper']:.2f})", pad=12)
    axes[-1, j].set_xlabel("weight ratio f$_1$/f$_0$ (heating / flux)")
# share the y axis within each row, so the two sets compare directly
for i in range(len(rows)):
    lo = min(ax.get_ylim()[0] for ax in axes[i])
    hi = max(ax.get_ylim()[1] for ax in axes[i])
    for ax in axes[i]:
        ax.set_ylim(lo, hi)
    for ax in axes[i, 1:]:
        ax.set_yticklabels([])
shared_legend(fig, ncol=len(lams) + 2)
print(layout_check(fig))
png = save_figure(fig, Path(folder) / "figures" / "vs_ratio")
print(f"CO2 share {share} ({len(runs)} runs); wrote {png}")
