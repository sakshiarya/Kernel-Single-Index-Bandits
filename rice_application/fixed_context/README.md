# Step 3 — fixed-context inference

This stage evaluates the **same fixed original seven-dimensional context** `x0` in both arms and across all permutations, estimating `f_i(beta_i^T x0)` rather than `f_i(0)`.

## Inputs and evaluation context

- Inputs: `results/classification/rice_rep_###.rds` from Step 1.
- The original script selects `x0` as the standardized observation nearest the full-sample mean, using replication 001. This selection is deterministic given the data; permutation does not affect which covariate vector is selected.
- The selected `x0` is saved once to `results/fixed_context/evaluation_context.rds` and reused. **Do not delete or overwrite it between batch runs.**
- Horizons: `100, 200, 300, 500, 750, 1000, 1500, 2500, 3809`. The last is retrospective and includes the final observed reward. The last online index used to classify the final observation is instead at `t=3808`.
- Gaussian working score, `rho=0.3`, `lambda(t)=0.1*t^(-0.5)`, Gaussian RBF kernel (`sigma=1`), 95\% pointwise intervals: unchanged from the source script.

## Run

From the `rice_application/` root, after classification files are present:

```sh
Rscript fixed_context/run_fixed_context_inference.R 1
Rscript fixed_context/summarize_and_plot_fixed_context.R
```

For SLURM, first create `logs/`, then submit arrays of no more than 40 jobs:

```sh
mkdir -p logs
sbatch --array=1-40\%10 fixed_context/rice_fixed_context.slurm
sbatch --array=41-80\%10 fixed_context/rice_fixed_context.slurm
sbatch --array=81-100\%10 fixed_context/rice_fixed_context.slurm
```

**Important:** Run replication 001 first to establish `evaluation_context.rds` before submitting parallel batches; this avoids simultaneous writes to the shared context file.

## Outputs

- `results/fixed_context/rice_fixed_context_###.rds`: inference at each horizon, arm, and replication.
- `figures/fixed_context/`: CSV summaries and PDF figures, generated without recomputing inference.
- Variance decomposition is checked as `Omega_joint = Omega_krr + Omega_beta + 2*Omega_cross`. The cross share is `2*Omega_cross/Omega_joint`, computed per replication before taking the median and IQR.
- Across-replication IQRs are *not* confidence intervals; a selected-run figure displays actual pointwise intervals.

## Reproducibility status

This is a path-and-organization cleanup of the original scripts, not a rerun or an independently verified replication. Numerical equivalence should be tested after the complete pipeline is assembled. The index-loading and coordinate-wise Wald plots previously appended to `plot_rice_inference(2).R` are intentionally deferred to `diagnostics/`.
