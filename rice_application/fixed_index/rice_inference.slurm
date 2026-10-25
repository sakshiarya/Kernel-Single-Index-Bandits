#!/bin/bash
#SBATCH --job-name=rice_fixed_u
#SBATCH --array=1-40%10
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=02:00:00
#SBATCH --output=logs/rice_fixed_u_%A_%a.out
#SBATCH --error=logs/rice_fixed_u_%A_%a.err

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
Rscript fixed_index/run_fixed_index_inference.R "$SLURM_ARRAY_TASK_ID"
