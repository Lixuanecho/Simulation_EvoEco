# =============================================================================
# demographic_cluster.R  --  stochastic simulations for figure panel b (HPC)
#
# One array sub-job = 40 stochastic runs for EACH of 4 initial sizes
# (3, 10, 30, 100 adults), 120 time steps per run.
# Submitted as 20 sub-jobs (#PBS -J 1-20)  ->  20 x 40 x 4 = 3200 runs.
#
# Run from the project root (the Simulation_EvoEco folder). On the cluster,
# run_demographic_cluster.sh does this. Local test (no cluster):
#   Rscript "code/part 1/demographic_cluster.R"                    # iter = 1
#   PBS_ARRAY_INDEX=2 Rscript "code/part 1/demographic_cluster.R"  # pretend to be sub-job 2
# Output: results/part 1/demographic_cluster_<iter>.rda
#   A local test without PBS_ARRAY_INDEX is saved in results/part 1/local_test/
#   instead, so it can never overwrite the files that came from the cluster.
# =============================================================================

# 1. Clear the workspace and turn off graphics
rm(list = ls())
graphics.off()

# ---- Project paths (everything is relative to the project root) -------------
# The project root is the folder that contains code/ and results/. It is found
# by walking up from the working directory, so the script also works when it
# is started from a sub-folder of the project (e.g. code/part 1).
find_project_root <- function(marker) {
  dir <- normalizePath(getwd(), winslash = "/")
  while (!file.exists(file.path(dir, marker))) {
    parent <- dirname(dir)
    if (parent == dir) {
      stop("Project root not found. Run this script from the Simulation_EvoEco ",
           "folder (could not find '", marker, "' from ", getwd(), ")", call. = FALSE)
    }
    dir <- parent
  }
  dir
}
root     <- find_project_root(file.path("code", "part 1", "demographic_cluster.R"))
code_dir <- file.path(root, "code", "part 1")
data_dir <- file.path(root, "results", "part 1")   # one .rda file per sub-job

# 2. Load the model functions (Demographic.R also defines sum_vect())
source(file.path(code_dir, "Demographic.R"))

# 3. Read in the job number from the cluster
iter <- as.numeric(Sys.getenv("PBS_ARRAY_INDEX"))
local_test <- is.na(iter)
if (local_test) {            # not running on the cluster -> local test
  iter <- 1
  cat("PBS_ARRAY_INDEX not set: local test with iter = 1\n")
}

# 4. A different random seed for every parallel simulation
set.seed(iter)

# 5. Output file name ends with iter, so sub-jobs never overwrite each other.
#    A local test goes to its own folder, so it never replaces cluster results.
out_dir  <- if (local_test) file.path(data_dir, "local_test") else data_dir
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
filename <- file.path(out_dir, paste0("demographic_cluster_", iter, ".rda"))

# ---- Model specification (from the brief) -----------------------------------
growth_matrix <- matrix(c(0.1, 0.0, 0.0,  0.0,
                          0.5, 0.4, 0.0,  0.0,
                          0.0, 0.4, 0.7,  0.0,
                          0.0, 0.0, 0.25, 0.4),
                        nrow = 4, ncol = 4, byrow = TRUE)
reproduction_matrix <- matrix(c(0.0, 0.0, 0.0, 2.6,
                                0.0, 0.0, 0.0, 0.0,
                                0.0, 0.0, 0.0, 0.0,
                                0.0, 0.0, 0.0, 0.0),
                              nrow = 4, ncol = 4, byrow = TRUE)
clutch_distribution <- c(0.06, 0.08, 0.13, 0.15, 0.16, 0.18, 0.15, 0.06, 0.03)

# ---- Simulation settings ----------------------------------------------------
initial_sizes     <- c(3, 10, 30, 100)   # initial number of adults
n_simulations     <- 40                  # runs per initial size in this sub-job
simulation_length <- 120

# 6. Run the simulations, appending each time series to the results list:
#    results$adults_3[[j]] is the time series (length 121) of run j, etc.
results <- vector("list", length(initial_sizes))
names(results) <- paste0("adults_", initial_sizes)

start_time <- Sys.time()
for (i in seq_along(initial_sizes)) {
  initial_state <- c(0, 0, 0, initial_sizes[i])     # all individuals are adults
  runs <- vector("list", n_simulations)
  for (j in seq_len(n_simulations)) {
    runs[[j]] <- stochastic_simulation(initial_state       = initial_state,
                                       growth_matrix       = growth_matrix,
                                       reproduction_matrix = reproduction_matrix,
                                       clutch_distribution = clutch_distribution,
                                       simulation_length   = simulation_length)
  }
  results[[i]] <- runs
  n_extinct <- sum(sapply(runs, function(x) x[simulation_length + 1] == 0))
  cat(sprintf("iter %d | %3d adults | %d runs | %2d extinct at t = %d\n",
              iter, initial_sizes[i], n_simulations, n_extinct, simulation_length))
}
run_time <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))

# 7. Save the results list (plus the settings) to an RDA file
save(results, initial_sizes, n_simulations, simulation_length, iter, run_time,
     file = filename)
cat(sprintf("Saved %s after %.1f seconds\n", filename, run_time))
