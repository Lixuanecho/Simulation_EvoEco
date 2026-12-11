# ==============================================================================
#  Part 3: every result number quoted in the write-up, from the summary file
# ------------------------------------------------------------------------------
#  Run from the project root:   Rscript "code/part 3/part3_numbers.R"
#  Input:   results/part 3/part3_summary.rda   (or another summary file given
#           as the first argument)
#  Prints the numbers in the order they appear in the Figure 4 caption and the
#  Discussion, so the text can be checked against the cluster results.
# ==============================================================================

source(file.path("code", "part 3", "part3_model.R"))   # for part3_root

args <- commandArgs(trailingOnly = TRUE)
summary_file <- if (length(args) >= 1) args[1] else
  file.path(part3_root, "results", "part 3", "part3_summary.rda")
load(summary_file)                                    # loads part3_results
e1 <- part3_results$exp1; e2 <- part3_results$exp2; e3 <- part3_results$exp3

at  <- function(e, g) which(e$gens == g)              # column of generation g
say <- function(where, what, value)
  cat(sprintf("%-10s %-58s %s\n", where, what, paste(value, collapse = " to ")))

cat("Summary file:", summary_file, "\n")
cat("Replicates per scenario (Exp 1, 2, 3):", e1$n_reps, e2$n_reps, e3$n_reps, "\n\n")

## ---- Experiment 1: one remnant (Fig. 4 a, b) -----------------------------------
ratio <- e1$scenarios$J / e1$scenarios$theta0
fit <- lm(log(e1$half_life[, "gamma"]) ~ log(ratio))
i500 <- which(e1$scenarios$J == 500 & e1$scenarios$theta0 == 10)
say("Fig 4 b", "log-log slope of half-life on J / theta0", round(coef(fit)[[2]], 2))
say("Fig 4 b", "half-life, J = 500 and theta0 = 10 (generations)",
    round(e1$half_life[i500, "gamma"], 1))
say("Fig 4 b", "approximation 2 sqrt(1 + J / theta0)",
    round(half_life_approx(e1$scenarios$J[i500], e1$scenarios$theta0[i500]), 1))

## ---- Experiment 2: fragmentation per se (Fig. 4 c, d) ---------------------------
k  <- e2$scenarios$k
hl <- e2$half_life
say("Fig 4 c", "landscape richness at generation 32, k = 1 to 10",
    round(range(e2$mean[k <= 10, at(e2, 32), "gamma"]), 1))
say("Fig 4 d", "landscape half-life of the single block (k = 1)",
    round(hl[k == 1, "gamma"], 1))
say("Fig 4 d", "shortest fragment half-life (any k)", round(min(hl[, "alpha"]), 1))
say("Fig 4 d", "... found at k =", k[which.min(hl[, "alpha"])])
say("Fig 4 d", "how many times faster fragments halved",
    round(hl[k == 1, "gamma"] / min(hl[, "alpha"]), 1))
say("Fig 4 d", "landscape half-life for k = 25, 50, 100 (Inf = not reached)",
    round(hl[k %in% c(25, 50, 100), "gamma"], 1))
say("Fig 4 d", "theoretical isolation boundary k*",
    isolation_half_life_boundary(e2$scenarios$J[1], e2$scenarios$theta0[1]))
# Separate the observed endpoint from the theoretical asymptote.
initial <- ewens_richness(e2$scenarios$J[1], e2$scenarios$theta0[1])
asymptote <- ewens_richness(k, e2$scenarios$theta0[1])
say("Theory", "expected richness at habitat loss", round(initial, 2))
say("Theory", "expected asymptotic richness at k = 1, 100",
    round(asymptote[k %in% c(1, 100)], 2))
say("Fig 4 c", "species kept by 100 isolated fragments (last generation)",
    round(e2$mean[k == 100, length(e2$gens), "gamma"], 1))

## ---- Experiment 3: connectivity (Fig. 4 e, f) -----------------------------------
sc3 <- e3$scenarios
imm <- (sc3$J / sc3$k) * sc3$m / 2                     # immigrants per fragment per gen
single_100 <- e2$mean[k == 1, at(e2, 100), "gamma"]
say("Fig 4 f", "single block, landscape richness at generation 100", round(single_100, 1))
cat("\nGeneration 100, by dispersal (Fig. 4 f):\n")
tab <- data.frame(k = sc3$k, immigrants = signif(imm, 2),
                  landscape = round(e3$mean[, at(e3, 100), "gamma"], 1),
                  per_fragment = round(e3$mean[, at(e3, 100), "alpha"], 1))
print(tab[order(tab$k, tab$immigrants), ], row.names = FALSE)

# Share of the no-dispersal advantage over a single block still left after
# 1,000 generations, for 0.05 immigrants per fragment per generation
g1000 <- function(kk, mm) e3$mean[sc3$k == kk & sc3$m == mm, at(e3, 1000), "gamma"]
single_1000 <- e2$mean[k == 1, at(e2, 1000), "gamma"]
k_max <- max(sc3$k); m_005 <- 0.05 * 2 / (e3$scenarios$J[1] / k_max)
kept <- (g1000(k_max, m_005) - single_1000) / (g1000(k_max, 0) - single_1000)
cat("\n")
say("Discussion", "advantage left after 1,000 gens with 0.05 immigrants (%)",
    round(100 * kept))
