"""Trade-off between two loss terms over the tuning runs in a folder: test error of quantity Y against quantity X.

One panel per triangle set, one marker per run: colour = weight ratio f1/f0, shape = nu0 penalty lambda, black ring =
the paper's weights (0.15, 1, 1). Runs that differ only in f1/f0 (same lambda and CO2 share) are joined in order of
f1/f0. The default (published) triangles are a grey diamond, or an arrow at the panel edge when they are off scale.
The panel title gives the Pearson correlation of X and Y over the plotted runs (negative = a trade-off).

  usage:  python analysis/plot_tradeoff.py DIR [--x heating] [--y flux] [--metric rmse] [--lam 0]
          quantities: flux, heating, forcing_co2
          metrics:    rmse (stored in the runs) or, after analysis/error_metrics.py DIR, also
                      mae, bias, p50, p95, std, skill_mse, skill_mae (skills are plotted as 1 - skill)
  output: DIR/figures/tradeoff_<metric>_<y>_vs_<x>[_lam<lam>].pdf and .png
"""

import argparse
import csv
import glob
import json
import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.cm import ScalarMappable
from matplotlib.lines import Line2D

plt.style.use(Path(__file__).with_name("paper.mplstyle"))
from fig_config import (DEFAULT_COLOR, LAMBDA_MARKERS, METRIC_LABELS, QUANTITY_LABELS, QUANTITY_UNITS,  # noqa: E402
                        RATIO_CMAP, RATIO_NORM, SETS)
from helpers import DOUBLE_COL, layout_check, panel_label, ref_line, save_figure, shared_legend  # noqa: E402

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("folder")
parser.add_argument("--x", default="heating", choices=list(QUANTITY_LABELS))
parser.add_argument("--y", default="flux", choices=list(QUANTITY_LABELS))
parser.add_argument("--metric", default="rmse", choices=list(METRIC_LABELS))
parser.add_argument("--lam", type=float, default=None, help="only runs with this nu0 penalty lambda (default all)")
args = parser.parse_args()
xq, yq, metric = args.x, args.y, args.metric

# --- one record per run, plus the default triangles of each set
metrics = {}
if metric != "rmse":
    path = os.path.join(args.folder, "error_metrics.csv")
    if not os.path.isfile(path):
        raise SystemExit(f"{path} not found; run  python analysis/error_metrics.py {args.folder}  first")
    metrics = {(r["set"], r["tag"]): r for r in csv.DictReader(open(path))}
points, defaults = [], {}
for p in sorted(glob.glob(os.path.join(args.folder, "*_runs.json"))):
    d = json.load(open(p))
    tag, w = os.path.basename(p).removesuffix("_runs.json"), d["weights"]
    lam = d.get("nu0_penalty", {}).get("lambda", 0.0)
    if args.lam is not None and abs(lam - args.lam) > 1e-12:
        continue
    if metric == "rmse":
        value = {q: d["test_final"][q] for q in (xq, yq)}
        defaults[d["set"]] = {q: d["test_default"][q] for q in (xq, yq)}
    else:
        value = {q: float(metrics[(d["set"], tag)][f"{q}_{metric}"]) for q in (xq, yq)}
        defaults[d["set"]] = {q: float(metrics[(d["set"], "default")][f"{q}_{metric}"]) for q in (xq, yq)}
    points.append({"set": d["set"], "lam": lam, **value,
                   "ratio": w["heating"] / w["flux"], "share": round(w["forcing_co2"] / sum(w.values()), 3),
                   "paper": abs(w["heating"] / w["flux"] - 1 / 0.15) < 0.01
                   and abs(w["forcing_co2"] / sum(w.values()) - 1 / 2.15) < 0.005})
if not points:
    raise SystemExit("no runs to plot")
if metric.startswith("skill"):  # plot 1 - skill, so the default triangles sit at 1 and lower is better
    for r in [*points, *defaults.values()]:
        r[xq], r[yq] = 1 - r[xq], 1 - r[yq]

sets = [s for s in SETS if s in defaults] + [s for s in defaults if s not in SETS]
fig = plt.figure(figsize=(DOUBLE_COL, 3.0))
gs = fig.add_gridspec(1, len(sets), wspace=0.22)
axes = [fig.add_subplot(gs[0, i]) for i in range(len(sets))]
lams = sorted({r["lam"] for r in points})
join = len(lams) == 1  # joining by f1/f0 is only readable for one lambda at a time
joined = False
for i, (ax, s) in enumerate(zip(axes, sets)):
    pts = [r for r in points if r["set"] == s]
    x, y = np.array([r[xq] for r in pts]), np.array([r[yq] for r in pts])
    # runs that differ only in f1/f0, joined in order of f1/f0
    for key in dict.fromkeys((r["lam"], r["share"]) for r in pts):
        group = sorted((r for r in pts if (r["lam"], r["share"]) == key), key=lambda r: r["ratio"])
        if join and len(group) > 2:
            ax.plot([r[xq] for r in group], [r[yq] for r in group], color="0.75", lw=0.8, zorder=1)
            joined = True
    for lam in lams:
        sel = [r for r in pts if r["lam"] == lam]
        ax.scatter([r[xq] for r in sel], [r[yq] for r in sel], c=[r["ratio"] for r in sel], cmap=RATIO_CMAP,
                   norm=RATIO_NORM, marker=LAMBDA_MARKERS.get(lam, "X"), s=22, edgecolors="black", linewidths=0.4,
                   zorder=3)
    paper = [r for r in pts if r["paper"]]
    ax.scatter([r[xq] for r in paper], [r[yq] for r in paper], s=80, facecolors="none", edgecolors="black",
               linewidths=0.8, zorder=4, label="paper weights")

    # axis range from the tuned runs; the default triangles inside it, or an arrow to the edge
    pad_x, pad_y = 0.08 * (np.ptp(x) or abs(x[0]) or 1), 0.08 * (np.ptp(y) or abs(y[0]) or 1)
    xlim, ylim = [x.min() - pad_x, x.max() + pad_x], [y.min() - pad_y, y.max() + pad_y]
    dx, dy = defaults[s][xq], defaults[s][yq]
    near = (xlim[0] - 3 * pad_x <= dx <= xlim[1] + 3 * pad_x) and (ylim[0] - 3 * pad_y <= dy <= ylim[1] + 3 * pad_y)
    if near:
        xlim = [min(xlim[0], dx - pad_x), max(xlim[1], dx + pad_x)]
        ylim = [min(ylim[0], dy - pad_y), max(ylim[1], dy + pad_y)]
        ax.scatter([dx], [dy], marker="D", s=22, color=DEFAULT_COLOR, zorder=3, label="default triangles")
    else:
        cx, cy = np.clip(dx, *xlim), np.clip(dy, *ylim)
        uy = np.sign(dy - cy)  # direction of the off-scale default; the label goes towards the panel centre
        ox = -35 if cx > np.mean(xlim) else 35
        oy = -24 * uy if uy else (-24 if cy > np.mean(ylim) else 24)
        ax.annotate(f"default\n{dx:.3g}, {dy:.3g}".replace("-", "\u2212"), xy=(cx, cy), xytext=(ox, oy),
                    textcoords="offset points", ha="center", va="center", fontsize=7, color=DEFAULT_COLOR,
                    bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.8, "pad": 1},
                    arrowprops={"arrowstyle": "->", "color": DEFAULT_COLOR, "lw": 0.8}, zorder=2)
    ax.set_xlim(xlim)
    ax.set_ylim(ylim)
    if metric == "bias":
        ref_line(ax, 0.0)
        ref_line(ax, 0.0, axis="x")

    r_xy = np.corrcoef(x, y)[0, 1] if len(pts) > 2 else np.nan
    ax.set_title(f"{s}: r = {r_xy:+.2f} over {len(pts)} runs".replace("-", "\u2212"))
    label = (f"1 - {METRIC_LABELS[metric].removeprefix('1 - ')}" if metric.startswith("skill")
             else f"test {METRIC_LABELS[metric]}")
    ax.set_xlabel(f"{label}, {QUANTITY_LABELS[xq]}" + ("" if metric.startswith("skill") else f" ({QUANTITY_UNITS[xq]})"))
    if i == 0:
        ax.set_ylabel(f"{label}, {QUANTITY_LABELS[yq]}"
                      + ("" if metric.startswith("skill") else f" ({QUANTITY_UNITS[yq]})"))
    panel_label(ax, f"({chr(97 + i)})")

cbar = fig.colorbar(ScalarMappable(norm=RATIO_NORM, cmap=RATIO_CMAP), ax=axes, fraction=0.03, pad=0.02, aspect=30)
cbar.set_label("weight ratio f$_1$/f$_0$ (heating / flux)")
ratios = sorted({round(r["ratio"], 3) for r in points})
if len(ratios) <= 10:
    cbar.set_ticks([r for r in ratios if RATIO_NORM.vmin <= r <= RATIO_NORM.vmax])
    cbar.set_ticklabels([f"{r:.3g}" for r in ratios if RATIO_NORM.vmin <= r <= RATIO_NORM.vmax])
    cbar.minorticks_off()
else:
    ticks = [t for t in (0.5, 1, 2, 5, 10, 20, 50) if RATIO_NORM.vmin <= t <= RATIO_NORM.vmax]
    cbar.set_ticks(ticks)
    cbar.set_ticklabels([f"{t:g}" for t in ticks])
    cbar.minorticks_off()
# legend proxies with a neutral fill, since the fill colour of the markers is the weight ratio
extra = [Line2D([], [], ls="", marker=LAMBDA_MARKERS.get(lam, "X"), markersize=5, markerfacecolor="white",
                markeredgecolor="black", markeredgewidth=0.6, label=f"λ = {lam:g}") for lam in lams] if len(lams) > 1 else []
if joined:
    extra.append(Line2D([], [], color="0.75", lw=0.8, label="joined in order of f$_1$/f$_0$"))
shared_legend(fig, axes=axes, extra=extra, ncol=min(len(extra) + 2, 6))
print(layout_check(fig))
png = save_figure(fig, Path(args.folder) / "figures" / (f"tradeoff_{metric}_{yq}_vs_{xq}" + (f"_lam{args.lam:g}" if args.lam is not None else "")))
print("wrote", png)
