"""Published and final triangles: absorption coefficient against wavenumber, one panel per triangle set.

  usage:  python examples/final_parameters/plot_triangles.py [DIR]     (default results/final, after collect_results.py)
  output: DIR/figures/final_triangles.pdf and .png
"""

import csv
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

REPO = Path(__file__).resolve().parent.parent.parent
plt.style.use(REPO / "analysis" / "paper.mplstyle")

folder = Path(sys.argv[1] if len(sys.argv) > 1 else "results/final")
with open(folder / "final_triangles.csv") as f:
    rows = list(csv.DictReader(f))
sets = list(dict.fromkeys(r["set"] for r in rows))
LABELS = {"co2": "CO$_2$", "h2o-rot": "H$_2$O rotational", "h2o-vr": "H$_2$O vib-rot", "h2o-cont": "H$_2$O continuum"}
COLORS = {"co2": "#D55E00", "h2o-rot": "#0072B2", "h2o-vr": "#56B4E9", "h2o-cont": "#009E73"}
nu = np.linspace(0, 2500, 2501)

fig, axes = plt.subplots(1, len(sets), figsize=(7.2, 2.9), sharey=True, squeeze=False, gridspec_kw={"wspace": 0.08})
for i, (ax, s) in enumerate(zip(axes[0], sets)):
    for r in (r for r in rows if r["set"] == s):
        t = r["triangle"]
        for suffix, ls, lw in (("_published", "--", 0.8), ("", "-", 1.6)):
            kappa = float(r["kappa0" + suffix]) * np.exp(-np.abs(nu - float(r["nu0" + suffix])) / float(r["l" + suffix]))
            ax.plot(nu, kappa, color=COLORS[t], ls=ls, lw=lw, label=LABELS[t] if ls == "-" else None)
    ax.set_yscale("log")
    ax.set_ylim(1e-6, 3e4)
    ax.set_xlim(0, 2500)
    ax.set_xlabel("wavenumber (cm$^{-1}$)")
    ax.set_title(s)
    ax.annotate(f"({chr(97 + i)})", (0, 1), xycoords="axes fraction", xytext=(-4, 4), textcoords="offset points",
                fontsize=9, fontweight="bold", ha="right", va="bottom")
axes[0, 0].set_ylabel("absorption coefficient κ (m$^2$ kg$^{-1}$)")

# one legend for all panels, right above them
handles = {label: h for ax in fig.axes for h, label in zip(*ax.get_legend_handles_labels())}
handles |= {"final": plt.Line2D([], [], color="0.3", lw=1.6), "published": plt.Line2D([], [], color="0.3", lw=0.8, ls="--")}
fig.canvas.draw()
top = max(ax.get_tightbbox().y1 for ax in fig.axes) / fig.bbox.height
fig.legend(handles.values(), handles.keys(), loc="lower center", bbox_to_anchor=(0.5, top), ncol=6)
(folder / "figures").mkdir(exist_ok=True)
for ext in ("pdf", "png"):
    fig.savefig(folder / "figures" / f"final_triangles.{ext}")
print(f"wrote {folder}/figures/final_triangles.pdf and .png")
