"""One row per tuning run: settings, training and test scores, final band centres.

Runs are ranked by C_paper, the loss at the paper's weights (0.15, 1, 1) with no nu0 penalty: the only loss that is
comparable between runs with different weights (a run's own C scales with its weights). Select on train C_paper,
report test C_paper.

  usage:  python analysis/summarize_runs.py DIR [DIR ...]     e.g. results/ratio_sweep or runs/
  output: DIR/summary.csv and DIR/summary.md for each DIR, and the markdown table on screen
"""

import csv
import glob
import json
import os
import sys

if len(sys.argv) < 2:
    raise SystemExit(__doc__)

for folder in sys.argv[1:]:
    rows = []
    for path in sorted(glob.glob(os.path.join(folder, "*_runs.json"))):
        d = json.load(open(path))
        w = d["weights"]
        final = next(r for r in d["runs"] if r["run"] == d["final_run"])
        nu0 = {p.removeprefix("nu0_"): x for p, x in zip(d["parameters"], d["x_final"]) if p.startswith("nu0_")}
        rows.append({
            "tag": os.path.basename(path).removesuffix("_runs.json"),
            "set": d["set"],
            "final_run": d["final_run"],
            "ratio": w["heating"] / w["flux"],  # f1/f0
            "co2_share": w["forcing_co2"] / sum(w.values()),  # f2 / (f0 + f1 + f2)
            "lambda": d.get("nu0_penalty", {}).get("lambda", 0.0),
            "fixed": "-".join(d.get("fixed") or []),
            "warm_start": "yes" if d.get("start") else "",
            "nfev": final.get("nfev", ""),
            "train_C_paper": final["train"]["C_paper"],
            "test_C_paper": d["test_final"]["C_paper"],
            "test_default_C_paper": d["test_default"]["C_paper"],
            "test_flux": d["test_final"]["flux"],
            "test_heating": d["test_final"]["heating"],
            "test_forcing_co2": d["test_final"]["forcing_co2"],
            **{f"nu0_{t}": v for t, v in nu0.items()},
        })
    if not rows:
        print(f"{folder}: no *_runs.json files")
        continue
    rows.sort(key=lambda r: (r["set"] != "W26", r["train_C_paper"]))
    keys = list(dict.fromkeys(k for r in rows for k in r))

    with open(os.path.join(folder, "summary.csv"), "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=keys)
        writer.writeheader()
        writer.writerows(rows)

    show = ["set", "final_run", "ratio", "co2_share", "lambda", "fixed", "nfev", "train_C_paper", "test_C_paper", "test_flux",
            "test_heating", "test_forcing_co2", "nu0_co2"]
    show = [k for k in show if any(r.get(k) not in ("", None) for r in rows)]
    md = [f"# {os.path.basename(os.path.normpath(folder))}: {len(rows)} runs, ranked by train C_paper within each set",
          "", "Test scores on the held-out profiles; RMSE units: flux and forcing W m-2, heating K day-1.", "",
          "| " + " | ".join(show) + " |", "|" + "---|" * len(show)]
    for r in rows:
        md.append("| " + " | ".join(f"{r.get(k, ''):.4g}" if isinstance(r.get(k), float) else str(r.get(k, ""))
                                    for k in show) + " |")
    for s in dict.fromkeys(r["set"] for r in rows):
        best = min((r for r in rows if r["set"] == s), key=lambda r: r["train_C_paper"])
        md += ["", f"{s}: best train C_paper {best['train_C_paper']:.4f} ({best['tag']}), test C_paper "
                   f"{best['test_C_paper']:.4f} vs {best['test_default_C_paper']:.4f} for the default triangles."]
    open(os.path.join(folder, "summary.md"), "w").write("\n".join(md) + "\n")
    print("\n".join(md) + f"\n\nwrote {os.path.join(folder, 'summary.csv')} and summary.md\n")
