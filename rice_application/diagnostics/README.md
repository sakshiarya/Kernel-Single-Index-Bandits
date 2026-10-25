# Rice classification diagnostics

Run from the `rice_application/` project root, after generating the classification replication files. These scripts **do not rerun K-SIEGE**.

```bash
Rscript diagnostics/summarize_classification.R
Rscript diagnostics/plot_classification.R
Rscript diagnostics/plot_index_loadings.R
Rscript diagnostics/plot_index_wald.R
Rscript diagnostics/plot_linearity.R
```

Input: `results/classification/rice_rep_###.rds` (replication IDs 001–100).

Outputs: PDFs under `figures/diagnostics/` and CSVs under `results/diagnostics/`, except classification plot summaries which the legacy plot script writes alongside figures.

- `summarize_classification.R`: full-run and post-warm-start accuracy; searches all 100 IDs.
`plot_classification.R`: online cumulative accuracy, errors, and majority-class baseline; reconstructs the true class from the chosen arm and binary reward **for evaluation only**. Monte Carlo bands describe permutation-to-permutation variation, not population sampling uncertainty.
- `plot_index_loadings.R`: absolute index-loading distributions using the final stored online index estimate, at t=3808.
- `plot_index_wald.R`: coordinate-wise Wald intervals for the **originally selected replication 63** at t=3808. The old plotting file computed a closest-to-mean candidate but then overrode it with 63; this script preserves the actual selected replication.
- `plot_linearity.R`: Gaussian working-score linearity diagnostic for replication 1, using the final stored index directions. This is a diagnostic, not validation of Gaussianity or the working-score assumption.

R dependencies for figures include `ggplot2`, `dplyr`, `tidyr`, and `patchwork`. Install packages separately; scripts do not install packages at runtime.


