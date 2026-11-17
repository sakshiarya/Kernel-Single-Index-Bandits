#!/bin/bash
#SBATCH -J KSIEGE_corr
#SBATCH -o logs/correlated_%A_%a.out
#SBATCH -e logs/correlated_%A_%a.err
#SBATCH --array=1-40%10
#SBATCH --time=01:00:00
#SBATCH -N 1
#SBATCH -c 1
#SBATCH --mem=4G

# ============================================================
# K-SIEGE correlated-covariate robustness simulations
#
# Each array task runs 10 Monte Carlo replications.
# Contexts: elliptical ball design with covariance
#
#   Sigma_X = [1.0  0.5
#              0.5  1.0].
#
# Representative tuning:
#   rho   = 0.30
#   gamma = 0.70   (lambda_t = 0.1 t^{-gamma(1-rho)})
# ============================================================

module load R

cd "$SLURM_SUBMIT_DIR" || exit 1

mkdir -p logs
mkdir -p robustness_code/simulation_output/correlated_gaussian_reps

echo "Job ID: ${SLURM_JOB_ID}"
echo "Array task: ${SLURM_ARRAY_TASK_ID}"
echo "Host: $(hostname)"
echo "Start: $(date)"

Rscript robustness_code/run_correlated_gaussian_slurm.R \
  "${SLURM_ARRAY_TASK_ID}"

status=$?

echo "End: $(date)"
echo "Exit status: ${status}"

exit ${status}
