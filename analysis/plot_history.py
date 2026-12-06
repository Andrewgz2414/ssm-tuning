"""Convergence of the tuning runs: best training loss found so far against the number of loss evaluations.

Reads every *_evaluations.csv (or .csv.gz) in DIR. One panel per triangle set, one line per run (each optimizer in a
file is its own line), coloured by the weight ratio f1/f0 when the matching _runs.json is present. The loss is the
quantity the optimizer minimized (C + P; C for older runs), so lines with different weights are not on a common
scale; the dot marks where each run first came within 1 % of its final value, and the panel title gives the median of
that evaluation count.

  usage:  python analysis/plot_history.py DIR       e.g. results/ratio_sweep or runs/
  output: DIR/figures/history.pdf and .png
"""

import csv
import glob
import gzip
import json
import os
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.cm import ScalarMappable

plt.style.use(Path(__file__).with_name("paper.mplstyle"))
from fig_config import RATIO_CMAP, RATIO_NORM, SET_COLORS, SETS  # noqa: E402
from helpers import DOUBLE_COL, layout_check, panel_label, save_figure  # noqa: E402

if len(sys.argv) != 2:
    raise SystemExit(__doc__)
folder = sys.argv[1]
TOL = 0.01

lines = []  # one per (file, optimizer)
for path in sorted(glob.glob(os.path.join(folder, "*_evaluations.csv")) + glob.glob(os.path.join(folder, "*_evaluations.csv.gz"))):
    tag = os.path.basename(path).split("_evaluations.csv")[0]
    rows = list(csv.reader(gzip.open(path, "rt") if path.endswith(".gz") else open(path)))
    col = rows[0].index("C_plus_P") if "C_plus_P" in rows[0] else rows[0].index("C")
    runs_json = os.path.join(folder, f"{tag}_runs.json")
    d = json.load(open(runs_json)) if os.path.isfile(runs_json) else None
    for run in dict.fromkeys(r[0] for r in rows[1:]):
        loss = np.array([float(r[col]) for r in rows[1:] if r[0] == run])
        best = np.minimum.accumulate(np.where(np.isfinite(loss), loss, np.inf))
        lines.append({"set": d["set"] if d else tag.split("_")[0], "best": best,
                      "ratio": d["weights"]["heating"] / d["weights"]["flux"] if d else None,
                      "n_tol": int(np.argmax(best <= (1 + TOL) * best[-1])) + 1})
if not lines:
    raise SystemExit(f"{folder}: no *_evaluations.csv files")

sets = [s for s in SETS if any(r["set"] == s for r in lines)] + sorted({r["set"] for r in lines} - set(SETS))
fig, axes = plt.subplots(1, len(sets), figsize=(DOUBLE_COL, 2.8), squeeze=False, gridspec_kw={"wspace": 0.25})
axes = axes[0]
for i, (ax, s) in enumerate(zip(axes, sets)):
    sel = [r for r in lines if r["set"] == s]
    for r in sel:
        color = RATIO_CMAP(RATIO_NORM(r["ratio"])) if r["ratio"] else SET_COLORS.get(s, "black")
        n = np.arange(1, len(r["best"]) + 1)
        ax.plot(n, r["best"], color=color, lw=1.2)
        ax.plot(r["n_tol"], r["best"][r["n_tol"] - 1], "o", color=color, markersize=3.5, markeredgecolor="black",
                markeredgewidth=0.4)
    ax.set_xscale("log")
    finals = [r["best"][-1] for r in sel]
    early = [r["best"][min(9, len(r["best"]) - 1)] for r in sel]  # best after 10 evaluations
    ax.set_ylim(0.97 * min(finals), max(early) + 0.03 * min(finals))
    ax.set_xlabel("loss evaluations")
    if i == 0:
        ax.set_ylabel("best training loss so far")
    ax.set_title(f"{s}\nwithin {TOL:.0%} of final after {np.median([r['n_tol'] for r in sel]):.0f} evaluations"
                 + (" (median)" if len(sel) > 1 else ""))
    panel_label(ax, f"({chr(97 + i)})")
ratios = sorted({round(r["ratio"], 3) for r in lines if r["ratio"]})
if len(ratios) > 1:  # a colour bar only when the runs differ in f1/f0
    cbar = fig.colorbar(ScalarMappable(norm=RATIO_NORM, cmap=RATIO_CMAP), ax=list(axes), fraction=0.03, pad=0.02,
                        aspect=30)
    cbar.set_label("weight ratio f$_1$/f$_0$")
    if len(ratios) <= 10:
        cbar.set_ticks([r for r in ratios if RATIO_NORM.vmin <= r <= RATIO_NORM.vmax])
        cbar.set_ticklabels([f"{r:.3g}" for r in ratios if RATIO_NORM.vmin <= r <= RATIO_NORM.vmax])
        cbar.minorticks_off()
elif ratios:
    fig.text(0.5, -0.04, f"all runs at f$_1$/f$_0$ = {ratios[0]:.3g}", ha="center", va="top", fontsize=7)
print(layout_check(fig))
png = save_figure(fig, Path(folder) / "figures" / "history")
print(f"{len(lines)} runs; wrote {png}")
