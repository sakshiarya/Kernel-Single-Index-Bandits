#!/bin/bash
#SBATCH --job-name=rice_ksiege
#SBATCH --array=1-40%10
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=logs/rice_%A_%a.out
#SBATCH --error=logs/rice_%A_%a.err

# Submit from the project root (rice_application/). Create logs/ first.
# This default array runs replications 1--40, with at most 10 active tasks.
# Submit the remaining batches using the --array command-line override:
#   sbatch --array=41-80%10 classification/rice_data.slurm
#   sbatch --array=81-100%10 classification/rice_data.slurm
# The cluster's 40-job array limit is respected in each submission.

set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"

module load R

# One CPU per job; avoid threaded BLAS oversubscription.
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

# Each task writes results/classification/rice_rep_NNN.rds.
Rscript classification/run_rice_rep.R "${SLURM_ARRAY_TASK_ID}"
