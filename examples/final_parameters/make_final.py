"""The final triangles: pick the best run of the final round, write the tables and draw the figures.

Every run in results/ and in DIR at the paper weights falls into one group: free, soft (penalty LAMBDA) or hard (CO2 and
H2O vib-rot nu0 both fixed). In each group the run with the lowest training loss wins. The winner of the group
CONSTRAINT, taken from DIR only, gives the final triangles. Test scores are reported, never used to choose.

  usage:  python examples/final_parameters/make_final.py [DIR] [CONSTRAINT] [LAMBDA]   (defaults: results/final hard 0.1)
  output: DIR/final_triangles.csv                 nu0, l and kappa0 of every triangle, published and final
          DIR/final_parameters.md                 the same table, free / soft / hard compared, the errors by pressure,
                                                  the parameters at a search bound and the spread between seeds
          DIR/figures/final_triangles.pdf, .png   absorption against wavenumber
          DIR/figures/final_errors.pdf, .png      flux and heating-rate error against pressure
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
from matplotlib.ticker import FuncFormatter  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "src"))
from pyrte_rrtmgp.rrtmgp import GasOptics as GasOptics_rrtmgp  # noqa: E402
from pyrte_rrtmgp.rrtmgp.data_files import GasOpticsFiles  # noqa: E402
from pyrte_rrtmgp.ssm import GasOptics as GasOptics_ssm  # noqa: E402
from ssm_tuning.loss import DATA_DIR, load_states, radiative_quantities  # noqa: E402
from ssm_tuning.tune import BASES, DATASETS, RRTMGP_FILE, evaluate, to_triangles  # noqa: E402

# --- settings
folder = Path(sys.argv[1]) if len(sys.argv) > 1 else REPO / "results" / "final"
constraint = sys.argv[2] if len(sys.argv) > 2 else "hard"
lam = float(sys.argv[3]) if len(sys.argv) > 3 else 0.1
CONSTRAINED = {"nu0_co2", "nu0_h2o-vr"}  # the two band centres of the constraint
PAPER = {"flux": 0.15, "heating": 1.0, "forcing_co2": 1.0}  # the paper's weights f0, f1, f2
BANDS = [(1e-4, 1), (1, 10), (10, 100), (100, 1100)]  # pressure bands of the error table [hPa]
GRID = np.logspace(-4, np.log10(1040), 150)  # pressure grid of the error profiles [hPa]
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
      "Written by `examples/final_parameters/make_final.py`. Paper weights. The run with the lowest training loss wins; "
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
atm, ref, pres = {}, {}, {}
for ds, fname in DATASETS.items():
    states = load_states(os.path.join(DATA_DIR, fname))
    variants = states.attrs["variants"]
    n_prof = states.sizes["col"] // len(variants)  # every variant holds the same n_prof profiles
    groups = [v.split("_")[0] if ds == "ckdmip" else ds for v in variants]  # the split is stored per group of variants
    atm[ds] = states.isel(col=sorted(i * n_prof + p for i, g in enumerate(groups) for p in test_profiles[ds][g]))
    ref[ds] = radiative_quantities(rrtmgp, atm[ds])
    pres[ds] = atm[ds].pres_level.transpose("level", "col").values / 100  # [hPa]

# --- 4. errors by pressure: a table on the model levels, and RMSE profiles on one pressure grid for the figure
md += ["", "## Errors by pressure", "",
       "RMSE and, in brackets, the mean error of the test profiles in each pressure band, averaged over the datasets with "
       "equal weight (RCE reaches only 1 hPa). A positive heating-rate error means too little longwave cooling.", "",
       "| set | triangles | quantity | " + " | ".join(f"{lo:g} to {hi:g} hPa" for lo, hi in BANDS) + " |",
       "|---|---|---|" + "---|" * len(BANDS)]
profiles = {}  # (set, "published" or "final", quantity) -> RMSE on GRID
shares = []  # share of the squared heating-rate error that comes from above 10 hPa
for s, final in finals.items():
    final["triangles"] = to_triangles(np.array(final["x"]), BASES[s])
    score = evaluate(final["triangles"], atm, ref)["C_paper"]  # check: this split is the split of the runs
    if abs(score / final["test"]["C_paper"] - 1) > 1e-6:
        raise SystemExit(f"{s}: test C_paper {score:.6f} here, {final['test']['C_paper']:.6f} in the run")
    for which, tri in (("published", BASES[s]), ("final", final["triangles"])):
        est = {ds: radiative_quantities(GasOptics_ssm(spectral_data=tri), atm[ds]) for ds in DATASETS}
        for q in ("flux", "heating"):
            err = {ds: est[ds][q] - ref[ds][q] for ds in DATASETS}  # (level, column)
            cells = []
            for lo, hi in BANDS:
                inside = {ds: (pres[ds] >= lo) & (pres[ds] < hi) for ds in DATASETS if np.any((pres[ds] >= lo) & (pres[ds] < hi))}
                rmse = np.sqrt(np.mean([np.mean(err[ds][m] ** 2) for ds, m in inside.items()]))
                bias = np.mean([np.mean(err[ds][m]) for ds, m in inside.items()])
                cells.append(f"{rmse:.2f} ({bias:+.2f})")
            md.append(f"| {s} | {which} | {'flux' if q == 'flux' else 'heating rate'} | " + " | ".join(cells) + " |")
            if q == "heating":
                shares.append(f"{s} {which}: " + ", ".join(
                    f"{ds} {100 * np.sum(err[ds][pres[ds] < 10] ** 2) / np.sum(err[ds] ** 2):.0f} %" for ds in DATASETS))
            # the profile: each column's error interpolated to GRID in log pressure (NaN outside the column), the mean
            # square error per dataset, then the mean over the datasets that reach that pressure
            mse = []
            for ds in DATASETS:
                order = np.argsort(pres[ds], axis=0)  # pressure must increase for np.interp
                sq = np.array([np.interp(np.log(GRID), np.log(pres[ds][order[:, c], c]), err[ds][order[:, c], c],
                                         left=np.nan, right=np.nan) for c in range(err[ds].shape[1])]) ** 2
                n = np.isfinite(sq).sum(axis=0)
                mse.append(np.where(n > 0, np.nansum(sq, axis=0) / np.maximum(n, 1), np.nan))
            n = np.isfinite(mse).sum(axis=0)
            profiles[s, which, q] = np.sqrt(np.where(n > 0, np.nansum(mse, axis=0) / np.maximum(n, 1), np.nan))

levels = ", ".join(f"{ds} {100 * np.mean(pres[ds] < 10):.0f} %" for ds in DATASETS)
md += ["", f"Share of the squared heating-rate error (the heating term of the loss) that comes from above 10 hPa, where "
       f"the datasets have this share of their levels ({levels}):", "", *[f"- {line}" for line in shares]]

# --- 5. parameters at a search bound: test C_paper when the parameter is moved past the bound, the others unchanged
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

# --- 6. the spread between the seeds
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

# --- 7. figure: published and final triangles, absorption against wavenumber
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

# --- 8. figure: RMSE against pressure, published and final triangles
fig, axes = plt.subplots(2, len(sets), figsize=(7.2, 6.4), sharey=True, sharex="row", squeeze=False)
for j, s in enumerate(sets):
    for i, (q, label) in enumerate((("flux", "Flux RMSE (W m$^{-2}$)"), ("heating", "Heating-rate RMSE (K day$^{-1}$)"))):
        ax = axes[i, j]
        for which, color, marker in (("published", "#E69F00", "^"), ("final", "#0072B2", "o")):
            ax.plot(profiles[s, which, q], GRID, color=color, marker=marker, markevery=(5, 12), lw=2,
                    label=f"{which} triangles")
        ax.set_xscale("log")
        ax.set_xlabel(label)
        ax.annotate("ABCD"[i * len(sets) + j], (0, 1), **PANEL_LETTER)
    axes[0, j].set_title(s)
axes[0, 0].set_yscale("log")
axes[0, 0].set_ylim(1040, 1e-4)  # surface at the bottom
axes[0, 0].set_yticks([1000, 100, 10, 1, 0.1, 0.01, 0.001, 0.0001])
axes[0, 0].set_xticks([2, 5, 10, 20, 50])
axes[1, 0].set_xticks([0.1, 0.3, 1, 3, 10])
for ax in axes.flat:
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.minorticks_off()
for ax in axes[:, 0]:
    ax.set_ylabel("Pressure (hPa)")
handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc="outside lower center", ncol=2)
fig.suptitle("Error at each pressure level")
for ext in ("pdf", "png"):
    fig.savefig(folder / "figures" / f"final_errors.{ext}")
print(f"\nwrote {folder}/final_triangles.csv, final_parameters.md and figures/final_triangles, final_errors (.pdf, .png)")
