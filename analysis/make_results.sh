#!/bin/bash
# Rebuild every table and figure of the shipped results (results/*/summary.*, error_metrics.csv, figures/, and the
# final triangles in results/final/).
# Run from the repository root:   bash analysis/make_results.sh      (about 1 minute)
set -eo pipefail
export HDF5_USE_FILE_LOCKING=FALSE
# the ratio sweep has every kind of table and figure; the other campaigns only the summary and the trade-off
python analysis/analyze_runs.py results/ratio_sweep --steps summary,metrics,tradeoff,ratio,history > /dev/null
for d in results/weight_grid results/optimizers results/f1_sweep results/fixed_nu0_co2; do
    python analysis/analyze_runs.py "$d" --steps summary,tradeoff > /dev/null
done
# more trade-off figures of the ratio sweep, without the soft constraint (λ = 0)
python analysis/analyze_runs.py results/ratio_sweep --steps tradeoff --lam 0
python analysis/analyze_runs.py results/ratio_sweep --steps tradeoff --lam 0 --y forcing_co2
python analysis/analyze_runs.py results/ratio_sweep --steps tradeoff --lam 0 --metric mae
python analysis/analyze_runs.py results/ratio_sweep --steps tradeoff --lam 0 --metric bias
python examples/final_parameters/collect_results.py > /dev/null
python examples/final_parameters/plot_triangles.py
