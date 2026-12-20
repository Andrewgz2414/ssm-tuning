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
sys.path.insert(0, str(REPO / "analysis"))
plt.style.use(REPO / "analysis" / "paper.mplstyle")
from helpers import DOUBLE_COL, entity_colors, layout_check, panel_label, save_figure, shared_legend  # noqa: E402

folder = Path(sys.argv[1] if len(sys.argv) > 1 else "results/final")
with open(folder / "final_triangles.csv") as f:
    rows = list(csv.DictReader(f))
sets = list(dict.fromkeys(r["set"] for r in rows))
LABELS = {"co2": "CO$_2$", "h2o-rot": "H$_2$O rotational", "h2o-vr": "H$_2$O vib-rot", "h2o-cont": "H$_2$O continuum"}
COLORS = entity_colors(list(LABELS), palette=["#D55E00", "#0072B2", "#56B4E9", "#009E73"])
nu = np.linspace(0, 2500, 2501)

fig, axes = plt.subplots(1, len(sets), figsize=(DOUBLE_COL, 2.9), sharey=True, squeeze=False, gridspec_kw={"wspace": 0.08})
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
    panel_label(ax, f"({chr(97 + i)})")
axes[0, 0].set_ylabel("absorption coefficient κ (m$^2$ kg$^{-1}$)")
shared_legend(fig, ncol=6, extra=[plt.Line2D([], [], color="0.3", lw=1.6, label="final"),
                                  plt.Line2D([], [], color="0.3", lw=0.8, ls="--", label="published")])
print(layout_check(fig))
print("wrote", save_figure(fig, folder / "figures" / "final_triangles"))
