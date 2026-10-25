# Fixed-index inference: u = 0

Run commands from the `rice_application/` project root. The classification
replications in `results/classification/rice_rep_XXX.rds` must exist first.

## Inference

```bash
Rscript fixed_index/run_fixed_index_inference.R 1
```

Repeat for each replication ID 1–100 (or submit as a SLURM array). Each job
writes `results/fixed_index/rice_inference_XXX.rds`. The driver reads the
original completed bandit path and **does not rerun classification**.

Inference target: `f_i(u)` at fixed `u=0`, separately for arms 1 and 2.
Time points: 100, 200, 300, 500, 750, 1000, 1500, 2500, 3809.
The final inference horizon is 3809 because this is retrospective inference;
the last online decision uses an index estimate based on 3808 observations.

## Summary and plots

After inference outputs are available:

```bash
Rscript fixed_index/summarize_and_plot_fixed_index.R
```

Outputs go to `figures/fixed_index/` (including CSV summaries). Requires
`ggplot2`, `dplyr`, and `tidyr`. It reports the actual number of available
replications and warns if this is not 100.

The covariance decomposition is
`Omega_joint = Omega_krr + Omega_beta + 2*Omega_cross`.
Component ratios and the joint/KRR-only SE ratio are calculated separately
for each replication, then summarized using medians and IQRs. Thus medians
of the individual component ratios need not sum to one.

The plotted confidence interval widths are calculated intervals, not
empirically validated coverage. The Gaussian working score is an
approximation; the data are permuted without replacement from a fixed dataset.
