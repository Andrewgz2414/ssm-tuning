"""Show that an infinitely strong soft nu0 constraint is the hard constraint (the proof is in README.md).

Problem: W26 triangles on the small RCE set, paper weights. The constrained nu0 are CO2 (667) and H2O vib-rot (1600).
  hard:  minimize C with both nu0 held at the published values
  soft:  minimize C + lambda * sum(((nu0 - published) / sigma)^2), for lambda = 1 ... 1e6, each run starting with
         both nu0 moved 5 cm-1 away from the published values
The H2O rotational nu0 stays at its published value in both, to keep the example small. C has several local minima
and the proof is about the lowest one, so every problem is solved from the same N_STARTS points and the best is kept.

The soft runs tune z = sqrt(lambda) * (nu0 - published) / sigma instead of nu0. The penalty is then sum(z^2) for every
lambda. Tuning nu0 directly makes the penalty so stiff at large lambda that L-BFGS-B stalls.

  usage:  python examples/soft_equals_hard/soft_equals_hard.py      (about 15 minutes on a laptop)
  output: soft_equals_hard.csv, .pdf and .png in this folder
"""

import csv
import os
import sys
from pathlib import Path

os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.optimize import minimize  # noqa: E402
from scipy.stats import qmc  # noqa: E402

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
sys.path.insert(0, str(REPO / "src"))
from pyrte_rrtmgp.rrtmgp import GasOptics  # noqa: E402
from pyrte_rrtmgp.rrtmgp.data_files import GasOpticsFiles  # noqa: E402
from ssm_tuning.loss import DATA_DIR, WEIGHTS, load_states, radiative_quantities  # noqa: E402
from ssm_tuning.tune import (BASES, L_BOUNDS, LOG_KAPPA0_BOUNDS, NU0_BOUNDS, NU0_GRID_SPACING,  # noqa: E402
                             RRTMGP_FILE, evaluate, to_triangles)

LAMBDAS = [1.0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6]
SIGMA = NU0_GRID_SPACING / 2  # 36.875 cm-1, as in run_tuning.py
N_STARTS = 6  # the published l and kappa0, then Sobol points
START_SHIFT = np.array([-5.0, 5.0])  # start of the soft runs, nu0 - published [cm-1]: CO2, H2O vib-rot

atm = {"rce": load_states(os.path.join(DATA_DIR, "rce-states.nc"))}
rrtmgp = GasOptics(file_path=RRTMGP_FILE) if os.path.isfile(RRTMGP_FILE) else GasOptics(gas_optics_file=GasOpticsFiles.LW_G256)
ref = {"rce": radiative_quantities(rrtmgp, atm["rce"])}
weights = {k: w / sum(WEIGHTS.values()) for k, w in WEIGHTS.items()}

# x = [nu0, l, log10 kappa0] per triangle; nu0 of co2 and h2o-vr are constrained, every l and log10 kappa0 is free
base = BASES["W26"]
tags = [str(t) for t in base["tags"].values]
x0 = np.ravel([[float(base.triangles.loc[t, "nu0"]), float(base.triangles.loc[t, "l"]),
                np.log10(float(base.triangles.loc[t, "kappa0"]))] for t in tags])
lo, hi = np.array([b for t in tags for b in (NU0_BOUNDS[t], L_BOUNDS[t], LOG_KAPPA0_BOUNDS)]).T
nu0 = [3 * tags.index("co2"), 3 * tags.index("h2o-vr")]
free = [j for j in range(len(x0)) if j % 3 != 0]
starts = np.vstack([((x0 - lo) / (hi - lo))[free], qmc.Sobol(len(free), seed=0).random(16)])[:N_STARTS]
options = {"maxfun": 5000, "ftol": 1e-13, "gtol": 1e-7}


def objective(v, lam):
    """C + P. v = the free parameters in [0, 1] units, then z of the two nu0 (soft only; lam None = hard)."""
    x = x0.copy()
    x[free] = lo[free] + v[:len(free)] * (hi - lo)[free]
    if lam is None:
        return evaluate(to_triangles(x, base), atm, ref, weights)["C"]
    z = v[len(free):]
    x[nu0] = x0[nu0] + SIGMA * z / np.sqrt(lam)
    return evaluate(to_triangles(x, base), atm, ref, weights)["C"] + np.sum(z**2)


results = [minimize(objective, y, args=(None,), method="L-BFGS-B", bounds=[(0, 1)] * len(free), options=options)
           for y in starts]
hard = min(results, key=lambda r: r.fun)
print(f"hard: C = {hard.fun:.8f}, best of " + ", ".join(f"{r.fun:.4f}" for r in results) + "\n", flush=True)
print(f"{'lambda':>8}{'C soft':>13}{'P':>11}{'C hard-soft':>13}{'CO2 shift':>12}{'H2O shift':>12}{'bound':>10}{'max |dy|':>10}")
rows = []
for lam in LAMBDAS:
    scale = np.sqrt(lam) / SIGMA  # nu0 shift -> z
    bounds = [(0, 1)] * len(free) + [((lo[j] - x0[j]) * scale, (hi[j] - x0[j]) * scale) for j in nu0]
    results = [minimize(objective, np.r_[y, START_SHIFT * scale], args=(lam,), method="L-BFGS-B", bounds=bounds,
                        options=options) for y in starts]
    res = min(results, key=lambda r: r.fun)
    z = res.x[len(free):]
    P = float(np.sum(z**2))
    shift = z / scale
    bound = SIGMA * np.sqrt(hard.fun / lam)  # the proof's limit on |shift|
    dy = float(np.abs(res.x[:len(free)] - hard.x).max())  # largest change of a free parameter, as a share of its range
    rows.append([lam, res.fun - P, P, hard.fun - (res.fun - P), shift[0], shift[1], bound, dy])
    print(f"{lam:>8.0e}{res.fun - P:>13.8f}{P:>11.2e}{rows[-1][3]:>13.2e}{shift[0]:>12.2e}{shift[1]:>12.2e}"
          f"{bound:>10.3g}{dy:>10.1e}", flush=True)
    if res.fun > hard.fun + 1e-9:  # step 1 of the proof: the soft minimum cannot cost more than the hard one
        print("         C + P is above C hard: no start found the soft minimum, raise N_STARTS")

with open(HERE / "soft_equals_hard.csv", "w", newline="") as f:
    csv.writer(f).writerows([["lambda", "C_soft", "P", "C_hard_minus_C_soft", "shift_nu0_co2", "shift_nu0_h2o-vr",
                              "shift_bound", "max_change_free_parameters"], *rows])

# --- figure: the nu0 shifts and the loss gap against lambda
lam, gap, co2, h2o, bound = (np.abs([r[i] for r in rows]) for i in (0, 3, 4, 5, 6))
plt.style.use(REPO / "analysis" / "paper.mplstyle")
fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(7.2, 2.6), gridspec_kw={"wspace": 0.3})
ax_a.plot(lam, bound, color="0.45", ls="--", label="upper limit from the proof")
ax_a.plot(lam, co2, color="#D55E00", marker="o", markersize=4, label="CO$_2$ ν$_0$")
ax_a.plot(lam, h2o, color="#56B4E9", marker="s", markersize=4, label="H$_2$O vib-rot ν$_0$")
ax_b.plot(lam, gap, color="0.1", marker="o", markersize=4, label="loss gap")
ax_b.plot(lam, gap[0] * lam[0] / lam, color="0.6", ls=":", label="proportional to 1/λ", zorder=0.5)
ax_a.set_ylabel("|ν$_0$ − published ν$_0$| (cm$^{-1}$)")
ax_b.set_ylabel("C$_{hard}$ − C$_{soft}$")
ax_a.set_title(f"ν$_0$ shift: {max(co2[0], h2o[0]):.2g} → {max(co2[-1], h2o[-1]):.0e} cm$^{{-1}}$")
ax_b.set_title(f"C$_{{hard}}$ = {hard.fun:.4f}, gap {gap[0]:.0e} → {gap[-1]:.0e}")
for ax, label in ((ax_a, "(a)"), (ax_b, "(b)")):
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("penalty strength λ")
    ax.annotate(label, (0, 1), xycoords="axes fraction", xytext=(-4, 4), textcoords="offset points",
                fontsize=9, fontweight="bold", ha="right", va="bottom")
# one legend for both panels, right above them
handles = {label: h for ax in fig.axes for h, label in zip(*ax.get_legend_handles_labels())}
fig.canvas.draw()
top = max(ax.get_tightbbox().y1 for ax in fig.axes) / fig.bbox.height
fig.legend(handles.values(), handles.keys(), loc="lower center", bbox_to_anchor=(0.5, top), ncol=5)
for ext in ("pdf", "png"):
    fig.savefig(HERE / f"soft_equals_hard.{ext}")
print("wrote soft_equals_hard.csv, .pdf and .png")
