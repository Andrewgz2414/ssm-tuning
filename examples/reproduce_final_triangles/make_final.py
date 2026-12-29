"""The final triangles: pick the best run of the final round, write the tables and draw the figure.

Every run in results/ and in DIR at the paper weights falls into one group: free, soft (penalty LAMBDA) or hard (CO2 and
H2O vib-rot nu0 both fixed). In each group the run with the lowest training loss wins. The winner of the group
CONSTRAINT, taken from DIR only, gives the final triangles. Test scores are reported, never used to choose.

  usage:  python examples/reproduce_final_triangles/make_final.py [DIR] [CONSTRAINT] [LAMBDA]   (defaults: results/final hard 0.1)
  output: DIR/final_triangles.csv                 nu0, l and kappa0 of every triangle, published and final
          DIR/final_parameters.md                 the same table, free / soft / hard compared, the parameters at a
                                                  search bound and the spread between seeds
          DIR/figures/final_triangles.pdf, .png   absorption against wavenumber
"""

import csv
import glob
import json
import os
import sys
from pathlib import Path

os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "src"))
from pyrte_rrtmgp.rrtmgp import GasOptics as GasOptics_rrtmgp  # noqa: E402
from pyrte_rrtmgp.rrtmgp.data_files import GasOpticsFiles  # noqa: E402
from ssm_tuning.loss import DATA_DIR, load_states, radiative_quantities  # noqa: E402
from ssm_tuning.tune import BASES, DATASETS, RRTMGP_FILE, evaluate, to_triangles  # noqa: E402

# --- settings
folder = Path(sys.argv[1]) if len(sys.argv) > 1 else REPO / "results" / "final"
constraint = sys.argv[2] if len(sys.argv) > 2 else "hard"
lam = float(sys.argv[3]) if len(sys.argv) > 3 else 0.1
CONSTRAINED = {"nu0_co2", "nu0_h2o-vr"}  # the two band centres of the constraint
PAPER = {"flux": 0.15, "heating": 1.0, "forcing_co2": 1.0}  # the paper's weights f0, f1, f2
LABELS = {"co2": "CO$_2$", "h2o-rot": "H$_2$O rotational", "h2o-vr": "H$_2$O vib-rot", "h2o-cont": "H$_2$O continuum"}
COLORS = {"co2": "#D55E00", "h2o-rot": "#0072B2", "h2o-vr": "#56B4E9", "h2o-cont": "#009E73"}
PANEL_LETTER = {"xycoords": "axes fraction", "xytext": (-6, 5), "textcoords": "offset points", "fontsize": 11,
                "fontweight": "bold", "ha": "right", "va": "bottom"}
plt.style.use(REPO / "analysis" / "paper.mplstyle")

# --- 1. sort every run at the paper weights into free, soft or hard
runs = []
paths = {os.path.realpath(p) for d in (REPO / "results" / "*", folder) for p in glob.glob(str(Path(d) / "*_runs.json"))}
for path in sorted(paths):
    d = json.load(open(path))
    w, total = d["weights"], sum(d["weights"].values())
    fixed, run_lam = set(d.get("fixed") or []), d.get("nu0_penalty", {}).get("lambda", 0.0)
    if d.get("datasets", list(DATASETS)) != list(DATASETS) or any(abs(w[k] / total - PAPER[k] / 2.15) > 1e-4 for k in PAPER):
        continue  # other datasets or other weights
    if fixed == CONSTRAINED and run_lam == 0:
        group = "hard"
    elif not fixed and run_lam == 0:
        group = "free"
    elif not fixed and run_lam == lam:
        group = "soft"
    else:
        continue
    best = next(r for r in d["runs"] if r["run"] == d["final_run"])
    runs.append({"set": d["set"], "group": group, "tag": os.path.basename(path).removesuffix("_runs.json"),
                 "new": os.path.dirname(path) == os.path.realpath(folder), "nfev": best["nfev"],
                 "loss": best["train"]["C_paper"] + 2.15 * best.get("penalty", 0.0), "train": best["train"]["C_paper"],
                 "test": d["test_final"], "default": d["test_default"], "x0": d["runs"][0]["x"], "x": d["x_final"],
                 "names": d["parameters"], "bounds": d["bounds"], "split": d["split"]["test_profiles"]})

# --- 2. the final run of each set, its parameters and the comparison of free, soft and hard
md = [f"# Final triangles: {constraint} constraint" + (f", λ = {lam:g}" if constraint == "soft" else ""), "",
      "Written by `examples/reproduce_final_triangles/make_final.py`. Paper weights. The run with the lowest training loss wins; "
      "test scores are on the held-out profiles. RMSE units: flux and forcing W m⁻², heating rate K day⁻¹."]
rows, finals = [], {}
for s in ("W26", "CP26"):
    new = sorted((r for r in runs if r["set"] == s and r["group"] == constraint and r["new"]), key=lambda r: r["loss"])
    if not new:
        print(f"{s}: no {constraint} runs at the paper weights in {folder}")
        continue
    final = finals[s] = new[0]
    # the published triangles must score the same in every run, else the RRTMGP reference has changed
    for r in runs:
        if r["set"] == s and abs(r["default"]["C_paper"] / final["default"]["C_paper"] - 1) > 1e-6:
            raise SystemExit(f"{r['tag']} and {final['tag']} score the published triangles differently "
                             f"({r['default']['C_paper']:.6f}, {final['default']['C_paper']:.6f}): use rte_rrtmgp 1.9.3")

    md += ["", f"## {s}", "", f"Final run: `{final['tag']}`", "",
           "| triangle | ν0 published | ν0 final | l published | l final | κ0 published | κ0 final |", "|---|" + "---|" * 6]
    for i in range(0, len(final["x"]), 3):
        (n0, l0, k0), (n1, l1, k1) = final["x0"][i:i + 3], final["x"][i:i + 3]
        tag = final["names"][i].removeprefix("nu0_")
        rows.append([s, tag, n0, n1, l0, l1, 10 ** k0, 10 ** k1])
        md.append(f"| {tag} | {n0:.2f} | {n1:.2f} | {l0:.2f} | {l1:.2f} | {10 ** k0:.4g} | {10 ** k1:.4g} |")
    md += ["", "ν0 and l in cm⁻¹, κ0 in m² kg⁻¹."]

    md += ["", "| ν0 | train C_paper | test C_paper | flux RMSE | heating RMSE | CO2 forcing RMSE | run |", "|---|" + "---|" * 6]
    t = final["default"]
    md.append(f"| published triangles | | {t['C_paper']:.3f} | {t['flux']:.2f} | {t['heating']:.3f} | {t['forcing_co2']:.3f} | |")
    for group in ("free", "soft", "hard"):
        cand = new if group == constraint else [r for r in runs if r["set"] == s and r["group"] == group]
        if cand:
            r = min(cand, key=lambda r: r["loss"])
            t = r["test"]
            md.append(f"| {group}{f' (λ = {lam:g})' if group == 'soft' else ''}{', **final**' if r is final else ''} "
                      f"| {r['train']:.3f} | {t['C_paper']:.3f} | {t['flux']:.2f} | {t['heating']:.3f} "
                      f"| {t['forcing_co2']:.3f} | `{r['tag']}` |")
if not finals:
    raise SystemExit(1)

# --- 3. the test profiles and the RRTMGP reference on them
test_profiles = next(iter(finals.values()))["split"]  # the same split for every run
rrtmgp = (GasOptics_rrtmgp(file_path=RRTMGP_FILE) if os.path.isfile(RRTMGP_FILE)  # already downloaded
          else GasOptics_rrtmgp(gas_optics_file=GasOpticsFiles.LW_G256))
atm, ref = {}, {}
for ds, fname in DATASETS.items():
    states = load_states(os.path.join(DATA_DIR, fname))
    variants = states.attrs["variants"]
    n_prof = states.sizes["col"] // len(variants)  # every variant holds the same n_prof profiles
    groups = [v.split("_")[0] if ds == "ckdmip" else ds for v in variants]  # the split is stored per group of variants
    atm[ds] = states.isel(col=sorted(i * n_prof + p for i, g in enumerate(groups) for p in test_profiles[ds][g]))
    ref[ds] = radiative_quantities(rrtmgp, atm[ds])

# check: the test profiles rebuilt here give the scores stored in the runs
for s, final in finals.items():
    score = evaluate(to_triangles(np.array(final["x"]), BASES[s]), atm, ref)["C_paper"]
    if abs(score / final["test"]["C_paper"] - 1) > 1e-6:
        raise SystemExit(f"{s}: test C_paper {score:.6f} here, {final['test']['C_paper']:.6f} in the run")

# --- 4. parameters at a search bound: test C_paper when the parameter is moved past the bound, the others unchanged
md += ["", "## Parameters at a search bound", "",
       "Each parameter that ended at a bound is moved past it in steps of 0.5 % of the search range (up to 10 %), with "
       "the other parameters unchanged. The table gives the lowest test C_paper found.", "",
       "| set | parameter | bound | test C_paper at the bound | lowest past the bound | at |", "|---|---|---|---|---|---|"]
for s, final in finals.items():
    x = np.array(final["x"])
    for j, (p, (lo, hi)) in enumerate(zip(final["names"], final["bounds"])):
        if p in CONSTRAINED or min(x[j] - lo, hi - x[j]) > 1e-3 * (hi - lo):
            continue
        side = 1 if hi - x[j] < x[j] - lo else -1  # +1 = upper bound
        c_bound = final["test"]["C_paper"]
        best_v, best_c = x[j], c_bound
        for k in range(1, 21):
            moved = x.copy()
            moved[j] = x[j] + side * 0.005 * k * (hi - lo)
            c = evaluate(to_triangles(moved, BASES[s]), atm, ref)["C_paper"]
            if c < best_c:
                best_v, best_c = moved[j], c
        at = f"{best_v:.3g}" + (f" (κ0 = {10 ** best_v:.3g})" if p.startswith("log10_") else "")
        md.append(f"| {s} | {p} | {'upper' if side > 0 else 'lower'}, {x[j]:.3g} | {c_bound:.4f} | "
                  + (f"{best_c:.4f} ({100 * (best_c / c_bound - 1):+.2f} %) | {at} |" if best_c < c_bound
                     else "none lower: C_paper rises past the bound | |"))

# --- 5. the spread between the seeds
for s, final in finals.items():
    j = final["names"].index("nu0_h2o-rot")
    new = sorted((r for r in runs if r["set"] == s and r["group"] == constraint and r["new"]), key=lambda r: r["loss"])
    md += ["", f"## Spread between seeds, {s}", "", "| run | evaluations | train loss | test C_paper | ν0 h2o-rot | κ0 h2o-rot |",
           "|---|" + "---|" * 5]
    md += [f"| `{r['tag']}` | {r['nfev']} | {r['loss']:.4f} | {r['test']['C_paper']:.4f} | {r['x'][j]:.2f} "
           f"| {10 ** r['x'][j + 2]:.4g} |" for r in new]

with open(folder / "final_triangles.csv", "w", newline="") as f:
    csv.writer(f).writerows([["set", "triangle", "nu0_published", "nu0", "l_published", "l", "kappa0_published", "kappa0"], *rows])
(folder / "final_parameters.md").write_text("\n".join(md) + "\n")
print("\n".join(md))

# --- 6. figure: published and final triangles, absorption against wavenumber
(folder / "figures").mkdir(exist_ok=True)
sets = list(finals)
nu = np.linspace(0, 2500, 2501)
fig, axes = plt.subplots(1, len(sets), figsize=(7.2, 3.6), sharey=True, squeeze=False)
for i, (ax, s) in enumerate(zip(axes[0], sets)):
    for _, t, n0, n1, l0, l1, k0, k1 in (r for r in rows if r[0] == s):
        ax.plot(nu, k0 * np.exp(-np.abs(nu - n0) / l0), color=COLORS[t], ls="--", lw=1.0)
        ax.plot(nu, k1 * np.exp(-np.abs(nu - n1) / l1), color=COLORS[t], lw=2.0)
    ax.set_yscale("log")
    ax.set_ylim(1e-6, 3e4)
    ax.set_xlim(0, 2500)
    ax.set_xlabel("Wavenumber (cm$^{-1}$)")
    ax.set_title(s)
    ax.annotate("AB"[i], (0, 1), **PANEL_LETTER)
axes[0, 0].set_ylabel("Absorption coefficient κ (m$^2$ kg$^{-1}$)")
handles = [Line2D([], [], color=COLORS[t], lw=2, label=LABELS[t]) for t in dict.fromkeys(r[1] for r in rows)]
handles += [Line2D([], [], color="0.3", lw=2, label="final"), Line2D([], [], color="0.3", lw=1, ls="--", label="published")]
fig.legend(handles=handles, loc="outside lower center", ncol=3)
fig.suptitle("Published and final triangles")
for ext in ("pdf", "png"):
    fig.savefig(folder / "figures" / f"final_triangles.{ext}")

print(f"\nwrote {folder}/final_triangles.csv, final_parameters.md and figures/final_triangles (.pdf, .png)")
