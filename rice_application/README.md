# Rice Classification Application

This directory contains the R code and data for reproducing the Rice Classification application in *Kernel Single-Index Bandits: Estimation, Inference, and Learning*. It includes sequential classification, inference at a fixed index value, inference at a fixed covariate vector, and diagnostic plots.

**Run all commands below from the `rice_application/` directory.** The scripts use relative paths.

## Requirements

R with the packages required by the scripts (including `ggplot2`, `dplyr`, `tidyr`, and `patchwork` for plotting). The dataset is included at `data/RiceClassificationdata.csv`. Run `bash run_pipeline.sh check` to check the environment. SLURM is needed only to regenerate multiple replications on a cluster.

## Data Source and Citation

The Rice (Cammeo and Osmancik) dataset was obtained from the
UCI Machine Learning Repository and is included in `data/RiceClassificationdata.csv`.

**Citation:**

Cinar, I., & Koklu, M. (2019). *Rice (Cammeo and Osmancik)*.
UCI Machine Learning Repository.
https://doi.org/10.24432/C5MW4Z

## Reproduce the figures from saved results

Place the existing replication files in these directories:

- `results/classification/`: `rice_rep_001.rds` through `rice_rep_100.rds`
- `results/fixed_index/`: `rice_inference_001.rds` through `rice_inference_100.rds`
- `results/fixed_context/`: `rice_fixed_context_001.rds` through `rice_fixed_context_100.rds`

Then run:

```bash
# Classification learning curves and accuracy summaries
Rscript diagnostics/summarize_classification.R
Rscript diagnostics/plot_classification.R

# Inference figures
Rscript fixed_index/summarize_and_plot_fixed_index.R
Rscript fixed_context/summarize_and_plot_fixed_context.R

# Additional diagnostics
Rscript diagnostics/plot_index_loadings.R
Rscript diagnostics/plot_index_wald.R
Rscript diagnostics/plot_linearity.R
```

Figures are written to `figures/`. These commands use saved `.rds` results and do not rerun the bandit algorithm or inference replications.

## Regenerate results (optional)

To regenerate a single replication:

```bash
Rscript classification/run_rice_rep.R 1
Rscript fixed_index/run_fixed_index_inference.R 1
Rscript fixed_context/prepare_context.R
Rscript fixed_context/run_fixed_context_inference.R 1
```

The inference scripts require the corresponding classification result. Fixed-context inference also requires `results/fixed_context/evaluation_context.rds`, created or verified by `prepare_context.R`. 

To submit all 100 replications through SLURM, use the supplied scripts in `classification/`, `fixed_index/`, and `fixed_context/`, or run:

```bash
bash run_pipeline.sh classification
bash run_pipeline.sh fixed-index
bash run_pipeline.sh prepare
bash run_pipeline.sh fixed-context
```

Wait for classification jobs to finish before inference, and for inference jobs to finish before generating figures. The SLURM settings may need adjustment for the local cluster.

## Directory structure

- `data/`: Rice dataset.
- `R/`: Shared algorithm, helper, and inference functions.
- `classification/`: Sequential classification experiment.
- `fixed_index/`: Inference at index value \(u=0\).
- `fixed_context/`: Inference at a common covariate vector \(x_0\).
- `diagnostics/`: Learning curves, index diagnostics, and plotting scripts.
- `results/`: Saved replication outputs and summaries.
- `figures/`: Generated figures.


