# K-SIEGE simulation experiments

This folder contains the R code for the simulation experiments in **“Kernel Single-Index Bandits: Estimation, Inference, and Learning.”** Run all commands from this directory (the project root). The scripts implement the main isotropic-Gaussian experiments and the correlated-Gaussian robustness experiment.

## Requirements

R, with **ggplot2** and **dplyr** for the publication-style figures. **knitr** is optional for a LaTeX diagnostic table. The estimation and inference scripts use the R functions in this directory; check the R installation and package availability on your server before running. SLURM is needed only for cluster execution.

## Reproducing figures from saved results

If the combined result files are already available, run:

```bash
Rscript main_simulation_figures.R
Rscript robustness_code/correlated_simulation_figures_ggplot.R
```

These scripts read `simulation_output/main_simulation_all.rds` and `robustness_code/simulation_output/correlated_gaussian_all.rds`, respectively. Figures are written to `simulation_output/main_figures_ggplot/` and `robustness_code/simulation_output/correlated_gaussian_figures/`. The correlated-Gaussian plots also use the isotropic results for comparison when the main combined file is present.

If you have the individual replication files but not the combined files, first run:

```bash
Rscript combine_main_simulations.R
Rscript robustness_code/combine_correlated_simulations.R
```

## Regenerating simulation results

**Main experiments.** Three configurations are studied: `(rho, nu) = (0.20, 0.50), (0.30, 0.50), (0.30, 0.30)`. Each block runs 10 replications for all three settings. Blocks 1–50 give 500 replications per setting (IDs 10001–10500). For one block:

```bash
Rscript run_main_simulations.R 1
```

Outputs: `simulation_output/main_reps/main_rep_10001.rds`, etc. Run blocks 1–50 before combining results. To submit an array on SLURM, use your cluster's configuration and split into arrays of at most 40 jobs (e.g., `1-40\%10` and `41-50\%10`).

**Correlated-Gaussian robustness.** This uses `X_t ~ N(0, Sigma_X)` with diagonal entries 1 and off-diagonal entries 0.5, and `(rho, nu) = (0.30, 0.50)`. Each block runs 10 replications; blocks 1–50 produce 500 replications (IDs 20001–20500). For one block:

```bash
Rscript robustness_code/run_correlated_gaussian_slurm.R 1
```

Outputs: `robustness_code/simulation_output/correlated_gaussian_reps/`. The SLURM template is `robustness_code/submit_correlated_gaussian.slurm`. From the project root, after adjusting the `module load R` line for your cluster:

```bash
mkdir -p logs
sbatch robustness_code/submit_correlated_gaussian.slurm
sbatch --array=41-50\%10 robustness_code/submit_correlated_gaussian.slurm
```

Wait for all blocks to finish before running the corresponding `combine_*.R` script and figure scripts.

## Files

- `run_main_simulations.R`, `robustness_code/run_correlated_gaussian_slurm.R`: simulation drivers.
- `ksiege.R`, `run_one_rep.R`, `helper_functions.R`, `inference_functions.R`, `simulation_functions.R`: algorithm and inference functions.
- `combine_main_simulations.R`, `robustness_code/combine_correlated_simulations.R`: aggregate replication outputs.
- `main_simulation_figures.R`, `robustness_code/correlated_simulation_figures_ggplot.R`: manuscript-style figures.
- `plot_simulation_results.R`, `robustness_code/correlated_simulation_figures.R`: additional plotting utilities.
- `simulation_output/`, `robustness_code/simulation_output/`: saved results and figures.

The simulation drivers use `T = 1000`, `T0 = 50`, two arms, dimension two, and eight inference times. Simulation results are computationally intensive to regenerate. 