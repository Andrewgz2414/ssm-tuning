#!/bin/bash
# Queue the final round (10 tuning tasks) and the job that collects its results.
# Run on the login node from the repository root; it only submits, the work runs on compute nodes.
#   bash slurm/submit_final.sh                                                       # hard constraint
#   CONSTRAINT=soft LAMBDA=1 OUT=results/final_soft bash slurm/submit_final.sh       # soft constraint
set -eo pipefail
[ -f scripts/run_tuning.py ] || { echo "Run this from the repository root (the ssm-tuning folder)"; exit 1; }
mkdir -p logs
job=$(sbatch --parsable slurm/final_round.sh)
job=${job%%;*}
collect=$(sbatch --parsable --dependency=afterok:"$job" slurm/collect.sh)
echo "Tuning array $job, then collect job ${collect%%;*}. Constraint ${CONSTRAINT:-hard}, output ${OUT:-results/final}/"
