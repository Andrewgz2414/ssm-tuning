#!/bin/bash
# Rebuild every table and figure in results/ from the shipped runs (about 1 minute).
# Run from the repository root:   bash analysis/make_results.sh
set -eo pipefail
export HDF5_USE_FILE_LOCKING=FALSE
# summary tables of every campaign
for d in results/ratio_sweep results/weight_grid results/optimizers results/f1_sweep results/fixed_nu0_co2; do
    python analysis/analyze_runs.py "$d" --steps summary > /dev/null
done
# the ratio sweep: other error measures, errors against f1/f0, loss history, and two trade-offs without the ν0 penalty
python analysis/analyze_runs.py results/ratio_sweep --steps metrics,ratio,history > /dev/null
python analysis/analyze_runs.py results/ratio_sweep --steps tradeoff --lam 0
python analysis/analyze_runs.py results/ratio_sweep --steps tradeoff --lam 0 --metric bias
# the final triangles: tables and figures
python examples/final_parameters/make_final.py > /dev/null
