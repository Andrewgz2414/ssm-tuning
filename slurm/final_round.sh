#!/bin/bash
#SBATCH --job-name=ssm_final
#SBATCH --account=crew
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --array=0-9
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err

# Final round: 2 triangle sets x 5 seeds at the paper weights, one array task each (tasks 0-4 W26, 5-9 CP26).
# Submit from the repository root with  bash slurm/submit_final.sh  (never run this file with bash).
# Settings, all overridable from the environment:
#   CONSTRAINT  hard (default), soft or free: the treatment of the CO2 and H2O vib-rot nu0
#   LAMBDA      penalty strength, only with CONSTRAINT=soft (default 0.1)
#   BUDGET      loss evaluations per task (default 15000, about 2-3.5 h)
#   OUT         output folder (default results/final)
#   SSM_ENV     conda environment with pyrte_rrtmgp and its SSM module (default ~/conda-envs/ssm)

set -eo pipefail
[ -n "${SLURM_ARRAY_TASK_ID:-}" ] || { echo "Submit with: bash slurm/submit_final.sh"; exit 1; }
cd "$SLURM_SUBMIT_DIR"
module load anaconda/3-2023.09
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${SSM_ENV:-$HOME/conda-envs/ssm}"
export PYTHONPATH="$PWD/src"  # this repository's ssm_tuning, no install needed
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export HDF5_USE_FILE_LOCKING=FALSE  # the tasks read the same netCDF files at once

sets=(W26 CP26)
set_name=${sets[$((SLURM_ARRAY_TASK_ID / 5))]}
seed=$((SLURM_ARRAY_TASK_ID % 5))
CONSTRAINT="${CONSTRAINT:-hard}"
options=(--set "$set_name" --seed "$seed" --budget "${BUDGET:-15000}" --constraint "$CONSTRAINT" --out "${OUT:-results/final}")
if [ "$CONSTRAINT" = soft ]; then options+=(--nu0-lambda "${LAMBDA:-0.1}"); fi
# Seeds 0-2 start from the published triangles. Seeds 3 and 4 start from the best earlier solutions near the
# constraint: the soft run (lambda 0.1) and the run with only the CO2 nu0 fixed. All continue from Sobol points.
if [ "$seed" = 3 ]; then options+=(--start "results/ratio_sweep/${set_name}_multistart_s0_r6.67_lam0.1_b15000_runs.json"); fi
if [ "$seed" = 4 ]; then options+=(--start "results/fixed_nu0_co2/${set_name}_multistart_s0_f1_1_b5000_runs.json"); fi

echo "Job ${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID} on $(hostname), started $(date)"
python -u scripts/run_tuning.py "${options[@]}"
echo "Finished $(date)"
