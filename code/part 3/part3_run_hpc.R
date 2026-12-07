# ==============================================================================
#  Part 3: one high-throughput-computing (HPC) job
# ------------------------------------------------------------------------------
#  Run from the project root:
#    Rscript "code/part 3/part3_run_hpc.R" <experiment> <job> [replicates]
#  On the cluster <job> is $PBS_ARRAY_INDEX (see part3_run_hpc.sh).
#  Each job runs every scenario of one experiment `replicates` times (default
#  4) with its own seed (100000 * experiment + job), so 50 jobs give 200
#  replicates per scenario.
#  Output: results/part 3/raw/exp<experiment>_job<job>.rda
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)
experiment <- suppressWarnings(as.integer(args[1]))
job <- suppressWarnings(as.integer(if (length(args) >= 2) args[2]
                                   else Sys.getenv("PBS_ARRAY_INDEX", "1")))
replicates <- suppressWarnings(as.integer(if (length(args) >= 3) args[3] else 4))
if (is.na(experiment) || !experiment %in% 1:3) stop("experiment must be 1, 2 or 3")
if (is.na(job) || job < 1) stop("job must be a positive whole number")
if (is.na(replicates) || replicates < 1) stop("replicates must be a positive whole number")

source(file.path("code", "part 3", "part3_model.R"))

start <- Sys.time()
cat(sprintf("Part 3 | experiment %d | job %d | seed %d | %d scenarios x %d replicates\n",
            experiment, job, 100000 * experiment + job,
            nrow(part3_experiments()[[experiment]]), replicates))
out_file <- run_hpc_job(experiment, job, replicates,
                        file.path(part3_root, "results", "part 3", "raw"))
cat(sprintf("Saved %s after %.1f s\n", out_file,
            as.numeric(difftime(Sys.time(), start, units = "secs"))))
