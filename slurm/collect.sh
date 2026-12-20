#!/bin/bash
#SBATCH --job-name=ssm_collect
#SBATCH --account=crew
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# Picks the best seed and writes the final triangles. submit_final.sh queues it to start after all tuning tasks succeed.
set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
module load anaconda/3-2023.09
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${SSM_ENV:-$HOME/conda-envs/ssm}"
python examples/final_parameters/collect_results.py "${OUT:-results/final}" "${CONSTRAINT:-hard}" "${LAMBDA:-0.1}"
