"""Sensitivity of the training loss C to each triangle parameter, from a run made with --slices (no new evaluations).

Two views per parameter p:
  slice     C along p with the other parameters fixed at their final values (<prefix>_slices.csv): how tightly C
            pins p down on its own.
  envelope  the lowest C among all logged evaluations whose value of p falls in each of N_BINS bins over the
            bounds (<prefix>_evaluations.csv): how low C gets at that p when the other parameters may adjust, as far
            as the optimizer sampled them (an upper bound of the true profile).
An envelope much wider than the slice means the other parameters compensate for p: p is not identifiable on its own.

Table, per parameter: the range of p where C stays within TOL of the final C along the slice (contiguous range
around the final value) and along the envelope (all such bins), each also as % of the bound width; and the value of p
at the minimum of each dataset's own slice.

  usage:  python analysis/plot_slices.py PREFIX      e.g. runs/W26_multistart_s0_r6.67_lam0_b5000
          (the run must have been made with  scripts/run_tuning.py --slices)
  output: PREFIX_slices.pdf and .png, PREFIX_sensitivity.csv
"""

import csv
import gzip
import json
import os
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

plt.style.use(Path(__file__).with_name("paper.mplstyle"))
from fig_config import DEFAULT_COLOR  # noqa: E402
from helpers import DOUBLE_COL, layout_check, panel_label, save_figure, shared_legend  # noqa: E402

if len(sys.argv) != 2:
    raise SystemExit(__doc__)
prefix = sys.argv[1].removesuffix("_runs.json")
TOL = 0.01  # C within 1 % of the final C
N_BINS = 60
GRID = np.linspace(50.0, 3000.0, 41)  # SSM spectral grid [cm-1]; C peaks when nu0 sits on a grid point
SYMBOLS = {"nu0": "\u03bd$_0$ (cm$^{-1}$)", "l": "l (cm$^{-1}$)",
           "log10_kappa0": "log$_{10}$ \u03ba$_0$ (\u03ba$_0$ in m$^2$ kg$^{-1}$)"}
SLICE_COLOR, ENVELOPE_COLOR = "#0072B2", "#D55E00"

if not os.path.isfile(f"{prefix}_slices.csv"):
    raise SystemExit(f"{prefix}_slices.csv not found; rerun the tuning with --slices")
run = json.load(open(f"{prefix}_runs.json"))
evals_path = next(p for p in (f"{prefix}_evaluations.csv", f"{prefix}_evaluations.csv.gz") if os.path.isfile(p))
ev = list(csv.reader(gzip.open(evals_path, "rt") if evals_path.endswith(".gz") else open(evals_path)))
ev_c = np.array([float(r[ev[0].index("C")]) for r in ev[1:]])
sl = list(csv.DictReader(open(f"{prefix}_slices.csv")))
params, bounds = run["parameters"], run["bounds"]
final = next(r for r in run["runs"] if r["run"] == run["final_run"])
x_final, c_final, x_default = final["x"], final["train"]["C"], run["runs"][0]["x"]
datasets = [k.removeprefix("C_") for k in sl[0] if k.startswith("C_")]
c_max = (1 + TOL) * c_final

ncol = 3  # nu0, l, log10_kappa0 of one triangle per row
nrow = len(params) // ncol
fig, axes = plt.subplots(nrow, ncol, figsize=(DOUBLE_COL, 1.75 * nrow), squeeze=False,
                         gridspec_kw={"hspace": 0.75, "wspace": 0.25})
c_all = np.array([float(r["C"]) for r in sl])
rows = []
for j, (ax, p, (lo, hi)) in enumerate(zip(axes.flat, params, bounds)):
    pts = sorted((r for r in sl if r["parameter"] == p), key=lambda r: float(r["value"]))
    v, c = np.array([float(r["value"]) for r in pts]), np.array([float(r["C"]) for r in pts])

    # slice: contiguous range around the final value with C <= c_max
    ok = c <= c_max
    a = b = int(np.argmin(abs(v - x_final[j])))
    while a > 0 and ok[a - 1]:
        a -= 1
    while b < len(v) - 1 and ok[b + 1]:
        b += 1

    # envelope: lowest C per bin of p over all logged evaluations
    xs = np.array([float(r[ev[0].index(p)]) for r in ev[1:]])
    edges = np.linspace(lo, hi, N_BINS + 1)
    centres = 0.5 * (edges[:-1] + edges[1:])
    k = np.clip(np.digitize(xs, edges) - 1, 0, N_BINS - 1)
    env = np.array([ev_c[k == i].min() if np.any(k == i) else np.nan for i in range(N_BINS)])
    near = np.flatnonzero(env <= c_max)

    rows.append({
        "parameter": p, "final": x_final[j], "default": x_default[j], "lower_bound": lo, "upper_bound": hi,
        "slice_lo": v[a], "slice_hi": v[b], "slice_width_%": 100 * (v[b] - v[a]) / (hi - lo),
        "envelope_lo": edges[near.min()] if near.size else np.nan,
        "envelope_hi": edges[near.max() + 1] if near.size else np.nan,
        "envelope_width_%": 100 * (edges[near.max() + 1] - edges[near.min()]) / (hi - lo) if near.size else np.nan,
        **{f"argmin_{d}": v[np.argmin([float(r[f"C_{d}"]) for r in pts])] for d in datasets},
    })

    if p.startswith("nu0"):
        for g in GRID[(GRID >= lo) & (GRID <= hi)]:
            ax.axvline(g, color="0.85", lw=0.6, zorder=0)
    ax.axhline(c_max, color="0.5", lw=0.8, ls=":", zorder=1, label=f"final C + {TOL:.0%}")
    ax.axvline(x_default[j], color=DEFAULT_COLOR, lw=0.8, ls="--", zorder=1, label="default")
    ax.axvline(x_final[j], color="black", lw=0.8, zorder=1, label="final")
    ax.plot(centres, env, color=ENVELOPE_COLOR, lw=1.2, drawstyle="steps-mid", zorder=2,
            label="envelope: lowest C of all evaluations")
    ax.plot(v, c, color=SLICE_COLOR, lw=1.6, zorder=3, label="slice: others fixed at final")
    ax.set_xlim(lo, hi)
    ax.set_ylim(0.97 * min(c_final, c_all.min()), 1.5 * c_final)
    ax.set_xlabel(SYMBOLS["log10_kappa0" if p.startswith("log10") else p.split("_")[0]])
    if j % ncol == 0:
        ax.set_ylabel(f"{p.removeprefix('nu0_')} triangle\ntraining C")
    ax.set_title(f"slice {rows[-1]['slice_width_%']:.0f} %, envelope {rows[-1]['envelope_width_%']:.0f} %", fontsize=7)
    panel_label(ax, f"({chr(97 + j)})")
legend = shared_legend(fig, ncol=5)
fig.canvas.draw()
fig.suptitle(f"{os.path.basename(prefix)}: final C = {c_final:.3f} (run {run['final_run']})\n"
             f"panel titles: share of the bound range where C stays within {TOL:.0%} of the final C",
             y=legend.get_window_extent().y1 / fig.bbox.height + 0.005, va="bottom")
print(layout_check(fig))
png = save_figure(fig, f"{prefix}_slices")

with open(f"{prefix}_sensitivity.csv", "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
print(f"C within {TOL:.0%} of the final C = {c_final:.4f}  ({len(ev_c)} logged evaluations)\n")
print(f"{'parameter':<22}{'final':>9}{'slice range':>22}{'%':>6}{'envelope range':>22}{'%':>6}"
      + "".join(f"{'min ' + d:>12}" for d in datasets))
for r in rows:
    print(f"{r['parameter']:<22}{r['final']:>9.2f}"
          + f"{f'[{r['slice_lo']:.2f}, {r['slice_hi']:.2f}]':>22}{r['slice_width_%']:>6.1f}"
          + f"{f'[{r['envelope_lo']:.2f}, {r['envelope_hi']:.2f}]':>22}{r['envelope_width_%']:>6.1f}"
          + "".join(f"{r['argmin_' + d]:>12.2f}" for d in datasets))
print(f"\nwrote {png} and {prefix}_sensitivity.csv")
