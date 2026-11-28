# =============================================================================
# panel_b_extinction.R  --  the four data points for figure panel b
#
# Reads every demographic_cluster_<iter>.rda file in results/part 1/ and
# computes, for each initial size, the proportion of runs that are extinct
# (total population size 0) at the end of the simulation (t = 120).
# Run it locally, from the project root, after copying the .rda files back
# from the cluster into results/part 1/:
#   Rscript "code/part 1/panel_b_extinction.R"
# Output: results/part 1/panel_b_extinction.csv and panel_b_extinction.rda
# (panel_b.R also runs this script automatically if the .csv file is missing)
# =============================================================================

rm(list = ls())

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
root     <- find_project_root(file.path("code", "part 1", "panel_b_extinction.R"))
data_dir <- file.path(root, "results", "part 1")   # cluster results in, summary out

# Only the cluster files directly in results/part 1/ are read (not local_test/).
files <- list.files(data_dir, pattern = "^demographic_cluster_[0-9]+\\.rda$",
                    full.names = TRUE)
if (length(files) == 0) stop("No demographic_cluster_*.rda files in ", data_dir)
if (length(files) != 20) warning("Expected 20 result files, found ", length(files))

n_runs    <- NULL
n_extinct <- NULL
for (f in files) {
  job <- new.env()
  load(f, envir = job)                    # results, initial_sizes, ...
  if (is.null(n_runs)) {
    sizes     <- job$initial_sizes
    n_runs    <- numeric(length(sizes))
    n_extinct <- numeric(length(sizes))
  }
  for (i in seq_along(sizes)) {
    runs <- job$results[[paste0("adults_", sizes[i])]]
    final_size   <- sapply(runs, function(x) x[length(x)])
    n_runs[i]    <- n_runs[i] + length(final_size)
    n_extinct[i] <- n_extinct[i] + sum(final_size == 0)
  }
}

extinction <- data.frame(initial_adults = sizes,
                         n_runs         = n_runs,
                         n_extinct      = n_extinct,
                         p_extinct      = n_extinct / n_runs)

# exact binomial 95% confidence interval for each proportion (for error bars)
ci <- t(mapply(function(k, n) binom.test(k, n)$conf.int, n_extinct, n_runs))
extinction$ci_low  <- ci[, 1]
extinction$ci_high <- ci[, 2]

cat(length(files), "files read\n")
print(extinction, digits = 3)

write.csv(extinction, file.path(data_dir, "panel_b_extinction.csv"), row.names = FALSE)
save(extinction, file = file.path(data_dir, "panel_b_extinction.rda"))
cat("Saved panel_b_extinction.csv and panel_b_extinction.rda in", data_dir, "\n")
