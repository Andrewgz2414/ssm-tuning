#!/bin/bash
#SBATCH --job-name=ssm_collect
#SBATCH --account=crew
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# Picks the best seed, writes the final triangles and draws their figures. submit_final.sh queues it after all tuning tasks succeed.
set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
module load anaconda/3-2023.09
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${SSM_ENV:-$HOME/conda-envs/ssm}"
export HDF5_USE_FILE_LOCKING=FALSE MPLBACKEND=Agg
python examples/final_parameters/make_final.py "${OUT:-results/final}" "${CONSTRAINT:-hard}" "${LAMBDA:-0.1}"
