#!/bin/bash
#SBATCH --job-name=rice_fixed_x
#SBATCH --array=1-40%10
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=02:00:00
#SBATCH --output=logs/rice_fixed_x_%A_%a.out
#SBATCH --error=logs/rice_fixed_x_%A_%a.err

# Submit from rice_application/; override --array for batches 41-80 and 81-100.
# This stage reads saved classification trajectories; it does not rerun the policy.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
Rscript fixed_context/run_fixed_context_inference.R "$SLURM_ARRAY_TASK_ID"
