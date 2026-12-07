# ==============================================================================
#  Part 3: the whole pipeline at small scale on a laptop (a few minutes)
# ------------------------------------------------------------------------------
#  Run from the project root:   Rscript "code/part 3/part3_local_test.R"
#  Runs exactly what the cluster runs (same job function and seed rule), but
#  2 jobs x 1 replicate per experiment, then summarises and draws a test figure:
#    results/part 3/raw_local_test/exp*_job*.rda
#    results/part 3 figures/part3_results_figure_LOCALTEST.pdf
#  Run it before every HPC submission and note the job times in your diary:
#  one cluster job (4 replicates) takes about 4 x the time printed per job.
# ==============================================================================

source(file.path("code", "part 3", "part3_model.R"))
options(part3_figure.run = FALSE)
source(file.path("code", "part 3", "part3_figure.R"))

test_dir <- file.path(part3_root, "results", "part 3", "raw_local_test")
unlink(list.files(test_dir, full.names = TRUE))
start <- Sys.time()
for (experiment in 1:3) {
  for (job in 1:2) {
    t0 <- Sys.time()
    run_hpc_job(experiment, job, replicates = 1, out_dir = test_dir)
    cat(sprintf("experiment %d, job %d: %.1f s per replicate\n", experiment, job,
                as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
}

set.seed(1)
test_summary <- part3_summary(test_dir, n_boot = 50, n_theory = 100)
test_figure <- file.path(part3_root, "results", "part 3 figures",
                         "part3_results_figure_LOCALTEST.pdf")
plot_part3(test_summary, test_figure)
cat(sprintf("Local test finished in %.1f min; figure: %s\n",
            as.numeric(difftime(Sys.time(), start, units = "mins")), test_figure))
