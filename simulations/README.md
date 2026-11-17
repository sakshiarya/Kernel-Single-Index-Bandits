# K-SIEGE simulation experiments

This folder contains the R code for the simulation experiments in **“Kernel Single-Index Bandits: Estimation, Inference, and Learning.”** Run all commands from this directory (the project root). The scripts implement the main experiment and the correlated-covariate robustness experiment.

## Design (revised, November 2026)

The design was changed so that every assumption used by the revised paper holds; the algorithm, the estimators, the variance estimators and the figures are unchanged.

- **Contexts.** Ball design of Lemma S.6: `Z` has density proportional to `(1 - ||z||^2)^phi` on the unit ball, with `phi = 4`, and `X = r Z` with `r = sqrt(d + 2 phi + 2)`, so that `X` has mean zero and identity covariance as in the earlier `N(0, I_2)` design. The density vanishes on the boundary (Proposition 1), and the known score is `S(x) = 2 phi x / (r^2 - ||x||^2)`. Rescaling by `r` is equivalent to the Gaussian kernel with bandwidth `1/r` on the unit ball, so Lemma S.6 gives every exponent `a` in `(0, 1]` in Assumption 4.
- **Links.** `f_i = Sigma_i f~_i` with `f~_i = sum_j c_ij K(., z_j)`, `z = (-2, 0, 2)`, `c_1 = (1.7, -1.0, 5.6)`, `c_2 = (4.4, -0.6, 0.5)` and `K` the Gaussian kernel of the estimator; that is, `f_i(u) = E{K(u, U_i) f~_i(U_i)}`. These links satisfy (M4) and (D1) with `tau = 1`; the earlier `0.6 +/- 0.4 tanh(u)` links are not in the Gaussian RKHS. The coefficients were fitted once to the tanh links and rounded, so the new links are close to the old ones for `|u| <= 1.5` (see `link_functions.pdf`).
- **Ridge schedule.** `lambda_t = c_lambda t^{-gamma (1 - rho)}` with `c_lambda = 0.1` (Proposition 5). `gamma = 0.70` lies in the range `1/2 < gamma < 1/(3a)`; `gamma = 0.40` lies below it and serves as the contrast. At `rho = 0.30` these give `nu = gamma (1 - rho) = 0.49` and `0.28`, close to the earlier `nu = 0.50` and `0.30`.
- **Configurations.** `(rho, gamma) = (0, 0.70), (0.20, 0.70), (0.30, 0.70), (0.30, 0.40)`. The first three form the exploration comparison; the last two form the regularization comparison. The case `rho = 0` was added because the lower bound on the link variance in Proposition 5 is proved for constant exploration.
- **Other fixes.** Regret now includes the warm-start rounds inside `ksiege.R` (the combine scripts already corrected this afterwards). The remainder diagnostic `remainder_scale` now reports the plug-in value of the revised condition of Corollary 2, `N(lambda) lambda^{-a} {1 + ||A(lambda)^{-1/2} K_{u_x}||^2} / (t^{1-rho} Omega^x)` with `a = 0.1`, instead of the old `lambda^{-2}` scale. The combine script also reports link coverage separately by whether arm `i` is optimal at `X_{t+1}`. The call to `xtable()` now works without loading the package first.

Unchanged: `T = 1000`, `t_0 = 50`, `d = 2`, `L = 2`, `beta_1, beta_2`, noise `N(0, 0.1^2)`, `epsilon_t = 0.4 t^{-rho}`, Gaussian kernel with bandwidth one, the eight inference times, `B = 500`, the seeds, and every estimator, variance estimator and figure. The earlier Gaussian design is still available: `make_gaussian_score()` and `make_default_reward_model()` are kept, and `run_one_rep()` draws `N(0, I_d)` contexts when no `context_sampler` is supplied.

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

**Main experiments.** Four configurations are studied (see above). Each block runs 10 replications for all four settings; with several cores (`SLURM_CPUS_PER_TASK`) the settings run in parallel. Blocks 1–50 give 500 replications per setting (IDs 10001–10500). For one block:

```bash
Rscript run_main_simulations.R 1
```

Outputs: `simulation_output/main_reps/main_rep_10001.rds`, etc. Run blocks 1–50 before combining results. Optional environment variables: `KSIEGE_T` (horizon), `KSIEGE_REPS_PER_BLOCK`, `KSIEGE_OUTPUT_DIR`, and `KSIEGE_SETTINGS` (a comma-separated subset of setting names). A ready-to-submit HiPerGator package (SLURM scripts, smoke test, combine and figure jobs) is provided separately.

**Correlated-covariate robustness.** This uses the elliptical version of the ball design, `X_t = r Z_t R` with `R^T R = Sigma_X`, where `Sigma_X` has diagonal entries 1 and off-diagonal entries 0.5, so `X_t` has covariance `Sigma_X` as in the earlier correlated Gaussian design. The links are `f_i = Sigma_i f~_i` with the same `f~_i`, computed under this design, and `(rho, gamma) = (0.30, 0.70)`. File and folder names keep `gaussian` for continuity. Each block runs 10 replications; blocks 1–50 produce 500 replications (IDs 20001–20500). For one block:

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
- `main_simulation_figures.R`, `robustness_code/correlated_simulation_figures_ggplot.R`: manuscript-style figures. `main_simulation_figures.R` writes `index_angle_exploration.pdf`, `index_coverage_exploration.pdf`, `effective_sample_size_exploration.pdf`, `index_wald_qq_rho000.pdf`, `index_wald_qq_rho020.pdf`, `index_wald_qq_rho030.pdf`, `link_rmse_regularization.pdf`, `link_coverage_regularization.pdf`, `link_z_qq_gam040.pdf` (was `link_z_qq_nu030.pdf`), `link_z_qq_gam070.pdf` (was `link_z_qq_nu050.pdf`), `average_regret_tuning.pdf` and `link_functions.pdf`. `combine_main_simulations.R` writes the tables (`main_linearization_remainder_final.csv`, `main_link_diagnostics.csv`/`.tex`, `main_link_coverage_by_optimality.csv`).
- `plot_simulation_results.R`, `robustness_code/correlated_simulation_figures.R`: additional plotting utilities.
- `simulation_output/`, `robustness_code/simulation_output/`: saved results and figures.

The simulation drivers use `T = 1000`, `T0 = 50`, two arms, dimension two, and eight inference times. One replication of one setting takes about 10–20 seconds on one core. 