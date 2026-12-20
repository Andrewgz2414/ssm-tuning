"""Pick the final triangles from the final round and compare them with the best stored runs.

Every multi-dataset run in results/ and DIR at the paper weights is sorted into free, soft (this LAMBDA) or hard (CO2 and H2O
vib-rot nu0 both fixed). Within each group the run with the lowest training loss (C_paper + penalty) wins; test
scores are only reported. The winner of the group CONSTRAINT, taken from DIR only, gives the final triangles.

  usage:  python examples/final_parameters/collect_results.py [DIR] [CONSTRAINT] [LAMBDA]
          defaults: results/final hard 0.1. Needs only the Python standard library.
  output: DIR/final_triangles.csv   nu0, l, kappa0 of every triangle, published and final
          DIR/final_parameters.md   the same table, the comparison and the spread between seeds
"""

import csv
import glob
import json
import os
import sys

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
folder = sys.argv[1] if len(sys.argv) > 1 else "results/final"
constraint = sys.argv[2] if len(sys.argv) > 2 else "hard"
lam = float(sys.argv[3]) if len(sys.argv) > 3 else 0.1
BOTH = {"nu0_co2", "nu0_h2o-vr"}
DATASETS = ["ckdmip", "rfmip", "rce"]
PAPER = {"flux": 0.15, "heating": 1.0, "forcing_co2": 1.0}

runs = []
paths = {os.path.realpath(p) for d in (os.path.join(REPO, "results", "*"), folder)
         for p in glob.glob(os.path.join(d, "*_runs.json"))}
for path in sorted(paths):
    d = json.load(open(path))
    w, total = d["weights"], sum(d["weights"].values())
    fixed, run_lam = set(d.get("fixed") or []), d.get("nu0_penalty", {}).get("lambda", 0.0)
    if d.get("datasets", DATASETS) != DATASETS or any(abs(w[k] / total - PAPER[k] / 2.15) > 1e-4 for k in PAPER):
        continue  # other datasets or other weights
    if fixed == BOTH and run_lam == 0:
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
                 "names": d["parameters"], "bounds": d["bounds"]})

md = [f"# Final triangles: {constraint} constraint" + (f", λ = {lam:g}" if constraint == "soft" else ""), "",
      "Written by `examples/final_parameters/collect_results.py`. Paper weights; the lowest training loss wins, test "
      "scores are on the held-out profiles. RMSE units: flux and forcing W m⁻², heating K day⁻¹."]
rows = []
for s in ("W26", "CP26"):
    new = sorted((r for r in runs if r["set"] == s and r["group"] == constraint and r["new"]), key=lambda r: r["loss"])
    if not new:
        print(f"{s}: no {constraint} runs at the paper weights in {folder}")
        continue
    final = new[0]
    # the published triangles must score the same in old and new runs, else the RRTMGP reference has changed
    for r in runs:
        if r["set"] == s and abs(r["default"]["C_paper"] / final["default"]["C_paper"] - 1) > 1e-6:
            raise SystemExit(f"{r['tag']} and {final['tag']} score the published triangles differently "
                             f"({r['default']['C_paper']:.6f}, {final['default']['C_paper']:.6f}): check rte_rrtmgp = 1.9.3")

    md += ["", f"## {s}", "", f"Final run: `{final['tag']}`", "",
           "| triangle | ν0 published | ν0 final | l published | l final | κ0 published | κ0 final |", "|---|" + "---|" * 6]
    for i in range(0, len(final["x"]), 3):
        (n0, l0, k0), (n1, l1, k1) = final["x0"][i:i + 3], final["x"][i:i + 3]
        tag = final["names"][i].removeprefix("nu0_")
        rows.append([s, tag, n0, n1, l0, l1, 10 ** k0, 10 ** k1])
        md.append(f"| {tag} | {n0:.2f} | {n1:.2f} | {l0:.2f} | {l1:.2f} | {10 ** k0:.4g} | {10 ** k1:.4g} |")
    md += ["", "ν0 and l in cm⁻¹, κ0 in m² kg⁻¹."]
    at_bound = [p for p, x, (a, b) in zip(final["names"], final["x"], final["bounds"])
                if min(x - a, b - x) < 1e-3 * (b - a) and p not in BOTH]
    if at_bound:
        md += ["", f"At a search bound: {', '.join(at_bound)}."]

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

    j = final["names"].index("nu0_h2o-rot")
    md += ["", "Spread between seeds:", "", "| run | evaluations | train loss | test C_paper | ν0 h2o-rot | κ0 h2o-rot |",
           "|---|" + "---|" * 5]
    md += [f"| `{r['tag']}` | {r['nfev']} | {r['loss']:.4f} | {r['test']['C_paper']:.4f} | {r['x'][j]:.2f} "
           f"| {10 ** r['x'][j + 2]:.4g} |" for r in new]

if not rows:
    raise SystemExit(1)
with open(os.path.join(folder, "final_triangles.csv"), "w", newline="") as f:
    csv.writer(f).writerows([["set", "triangle", "nu0_published", "nu0", "l_published", "l", "kappa0_published", "kappa0"], *rows])
with open(os.path.join(folder, "final_parameters.md"), "w") as f:
    f.write("\n".join(md) + "\n")
print("\n".join(md) + f"\n\nwrote {folder}/final_triangles.csv and final_parameters.md")
