# ==============================================================================
#  Part 3: raw HPC output -> one small summary file
# ------------------------------------------------------------------------------
#  Run from the project root after all three experiments have finished:
#    Rscript "code/part 3/part3_summarise.R"
#  Input:  results/part 3/raw/exp*_job*.rda   (git-ignore if > 10 MB in total)
#  Output: results/part 3/part3_summary.rda   (small: commit it, the figure
#          script needs nothing else)
# ==============================================================================

source(file.path("code", "part 3", "part3_model.R"))
set.seed(2026, kind = "Mersenne-Twister", normal.kind = "Inversion",
         sample.kind = "Rejection")   # bootstrap and coalescent draws are reproducible

start <- Sys.time()
part3_results <- part3_summary(file.path(part3_root, "results", "part 3", "raw"),
                               n_boot = 500, n_theory = 2000)
out_file <- file.path(part3_root, "results", "part 3", "part3_summary.rda")
save(part3_results, file = out_file)

cat(sprintf("Replicates per scenario: Exp 1 = %d, Exp 2 = %d, Exp 3 = %d\n",
            part3_results$exp1$n_reps, part3_results$exp2$n_reps,
            part3_results$exp3$n_reps))
cat("Richness half-lives (generations), Exp 1:\n")
print(cbind(part3_results$exp1$scenarios[, c("J", "theta0")],
            round(part3_results$exp1$half_life[, c("gamma", "gamma_lo", "gamma_hi")], 1),
            theory_2sqrt_J_over_theta = round(2 * sqrt(part3_results$exp1$scenarios$J /
                                                        part3_results$exp1$scenarios$theta0), 1)))
cat(sprintf("Saved %s after %.0f s\n", out_file,
            as.numeric(difftime(Sys.time(), start, units = "secs"))))
