#!/bin/bash
#SBATCH --job-name=ssm_collect
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# Picks the best seed, writes the final triangles and draws their figure. submit_final.sh queues it after all tuning tasks succeed.
set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
export HDF5_USE_FILE_LOCKING=FALSE MPLBACKEND=Agg
python examples/reproduce_final_triangles/make_final.py "${OUT:-results/final}" "${CONSTRAINT:-hard}" "${LAMBDA:-0.1}"
