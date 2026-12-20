#!/bin/bash
# Rebuild every table and figure of the shipped results (results/*/summary.*, error_metrics.csv, figures/, and the
# final triangles in results/final/).
# Run from the repository root:   bash analysis/make_results.sh      (about 1 minute)
set -eo pipefail
export HDF5_USE_FILE_LOCKING=FALSE
python analysis/summarize_runs.py results/ratio_sweep results/weight_grid results/optimizers results/f1_sweep \
    results/fixed_nu0_co2 > /dev/null
python analysis/error_metrics.py results/ratio_sweep > /dev/null
for d in results/ratio_sweep results/weight_grid results/optimizers results/f1_sweep results/fixed_nu0_co2; do
    python analysis/plot_tradeoff.py "$d"
done
python analysis/plot_tradeoff.py results/ratio_sweep --lam 0
python analysis/plot_tradeoff.py results/ratio_sweep --lam 0 --y forcing_co2
python analysis/plot_tradeoff.py results/ratio_sweep --lam 0 --metric mae
python analysis/plot_tradeoff.py results/ratio_sweep --lam 0 --metric bias
python analysis/plot_vs_ratio.py results/ratio_sweep
python analysis/plot_history.py results/ratio_sweep
python examples/final_parameters/collect_results.py > /dev/null
python examples/final_parameters/plot_triangles.py
