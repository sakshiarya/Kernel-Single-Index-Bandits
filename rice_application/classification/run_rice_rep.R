# ============================================================
# Rice Classification: Single K-SIEGE Replication
# ============================================================

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1L)
  stop("Supply replication number.")

rep_id <- as.integer(args[1])

if (is.na(rep_id) || rep_id < 1L)
  stop("Invalid replication number.")

# Run from the rice_application/ project root. The SLURM submission file
# changes to that directory before calling this script. Running locally:
#   cd rice_application
#   Rscript classification/run_rice_rep.R 1
# All paths below are relative to this project root.
if (!file.exists("R/helper_functions.R") ||
    !file.exists("data/RiceClassificationdata.csv")) {
  stop("Run this script from the rice_application/ project root.")
}
source("R/helper_functions.R")
source("R/ksiege_classification.R")

# ------------------------------------------------------------
# Experiment settings
# ------------------------------------------------------------

T0 <- 100

# Keep the three-digit filenames expected by the original inference scripts.
# Only the directory changes; downstream scripts will later be updated.
outdir <- "results/classification"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

outfile <- file.path(
  outdir,
  sprintf("rice_rep_%03d.rds", rep_id)
)

# Skip completed replications
if (file.exists(outfile)) {
  cat("Replication", rep_id, "already completed.\n")
  quit(save = "no")
}

# ------------------------------------------------------------
# Load data
# ------------------------------------------------------------

dat <- read.csv(
  "data/RiceClassificationdata.csv",
  check.names = FALSE
)

features <- c(
  "Area", "Perimeter", "MajorAxisLength",
  "MinorAxisLength", "Eccentricity",
  "ConvexArea", "Extent"
)

# Validate the source data before any stochastic operation. These checks do
# not consume random numbers and do not modify the observed data.
required <- c(features, "Class")
if (!all(required %in% names(dat))) {
  stop("Missing required columns: ",
       paste(setdiff(required, names(dat)), collapse = ", "))
}
if (anyNA(dat[, required, drop = FALSE])) {
  stop("Missing values in required covariates or class labels.")
}
if (!all(vapply(dat[, features, drop = FALSE], is.numeric, logical(1)))) {
  stop("All seven morphological features must be numeric.")
}

X_raw <- as.matrix(dat[, features, drop = FALSE])
# factor() orders the observed numeric levels 1,2; as.integer() therefore
# maps Class 1 -> arm 1 and Class 2 -> arm 2, as in the original experiment.
labels <- factor(dat$Class)
if (!identical(levels(labels), c("1", "2"))) {
  stop("Expected exactly the two numeric class labels 1 and 2.")
}
y_all <- as.integer(labels)

# ------------------------------------------------------------
# Standardize covariates
# ------------------------------------------------------------

center <- colMeans(X_raw)
scale_sd <- apply(X_raw, 2, sd)
if (any(!is.finite(scale_sd)) || any(scale_sd <= 0)) {
  stop("All seven features must have positive finite sample SD.")
}

X_all <- sweep(
  sweep(X_raw, 2, center, "-"),
  2, scale_sd, "/"
)

# The Gaussian working score is S(x) = Sigma^{-1} x. The covariance and
# standardization are estimated once from the full (unpermuted) dataset,
# matching the original experiment; this is a working-score approximation.
Sigma <- cov(X_all)

score_fun <- make_gaussian_score(
  rep(0, ncol(X_all)),
  Sigma
)

T <- nrow(X_all)

# ------------------------------------------------------------
# Randomize observation order
# ------------------------------------------------------------

# Independent, reproducible replication-specific seed. Do not insert random
# draws between set.seed() and the algorithm call: doing so changes results.
set.seed(10000L + rep_id)

idx <- sample.int(T)

X <- X_all[idx, , drop = FALSE]
y_true <- y_all[idx]

# ------------------------------------------------------------
# Run K-SIEGE
# ------------------------------------------------------------

start_time <- Sys.time()

# The policy receives only the chosen-arm correctness reward at each time;
# the class label is supplied to construct that reward and evaluate accuracy.
# The first T0=100 actions use randomized warm-start allocation. Subsequent
# decisions at t+1 use estimators fitted with the first t observations,
# so the final online estimator is at t=T-1 (3808 for this dataset).
fit <- kernel_egreedy_single_index_classif(
  X = X,
  T = T,
  arms = 2L,
  prob = function(t) 0.4 * t^(-0.3),
  lam_krr = function(t) 0.1 * t^(-0.5),
  T0 = T0,
  score_fun = score_fun,
  y_true = y_true,
  kernel = "RBF_Gauss",
  sigma_kernel = 1,
  adaptive_bandwidth = FALSE,
  deterministic_warm_start = FALSE
)

runtime <- as.numeric(
  difftime(Sys.time(), start_time, units = "mins")
)

# Overall accuracy includes the warm start; post_accuracy excludes it.
overall_accuracy <- mean(fit$y)
post_accuracy <- tail(fit$post_accuracy, 1)

# ------------------------------------------------------------
# Save results
# ------------------------------------------------------------

# Preserve the exact field names and nesting used in the original RDS.
# In particular, inference scripts read the full `fit` object.
saveRDS(
  list(
    rep_id = rep_id,
    idx = idx,
    overall_accuracy = overall_accuracy,
    post_accuracy = post_accuracy,
    runtime_minutes = runtime,
    T0 = T0,
    fit = fit
  ),
  outfile
)

cat(sprintf(
  "Replication %d completed: Overall = %.4f; Post-init = %.4f; Runtime = %.2f mins\n",
  rep_id, overall_accuracy, post_accuracy, runtime
))