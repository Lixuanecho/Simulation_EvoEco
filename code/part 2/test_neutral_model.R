# ==============================================================================
#  Tests for code/part 2/neutral_model.R (Part 2)
# ------------------------------------------------------------------------------
#  Run from the project root:   source("code/part 2/test_neutral_model.R")
#                     or:       Rscript "code/part 2/test_neutral_model.R"
#  Takes about a minute. Prints PASS/FAIL for each test and a summary, and saves
#  the same report to results/part 2/test_neutral_model_log.txt.
#
#  Three kinds of test:
#   1. Deterministic unit tests of the small functions (known input -> known
#      output).
#   2. Tests of stochastic functions. These either check properties that must
#      hold in every random outcome (e.g. with J = 2 and nu = 0, both
#      individuals always end up the same species), or compare averages over
#      many runs with exact theory, allowing several standard errors. Seeds are
#      fixed, so every run gives the same verdict.
#   3. End-to-end tests: reproducibility, parameter checking, and a sweep over
#      very different parameter values that must run without error inside the
#      one-minute limit.
# ==============================================================================

# ---- Project paths (everything is relative to the project root) ---------------
# The project root is the folder that contains code/ and results/. It is found
# by walking up from the working directory, so the tests also work when they are
# started from a sub-folder of the project (e.g. code/part 2).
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
project_root <- find_project_root(file.path("code", "part 2", "test_neutral_model.R"))

options(neutral_model.run = FALSE)   # load the functions without running them
source(file.path(project_root, "code", "part 2", "neutral_model.R"))
options(neutral_model.run = TRUE)

# Everything the tests print is also written to this log file.
log_file <- file.path(project_root, "results", "part 2", "test_neutral_model_log.txt")
dir.create(dirname(log_file), showWarnings = FALSE, recursive = TRUE)
cat(sprintf("Tests for code/part 2/neutral_model.R  (%s, %s)\n",
            format(Sys.time(), "%Y-%m-%d %H:%M:%S"), R.version.string), file = log_file)
say <- function(...) {               # print to the console and append to the log
  cat(..., sep = "")
  cat(..., sep = "", file = log_file, append = TRUE)
}

n_pass <- 0
n_fail <- 0
check <- function(description, condition) {
  ok <- isTRUE(condition)
  say(if (ok) "PASS  " else "FAIL  ", description, "\n")
  if (ok) n_pass <<- n_pass + 1 else n_fail <<- n_fail + 1
  invisible(ok)
}
errors <- function(expr) inherits(try(expr, silent = TRUE), "try-error")


say("\n--- 1. Unit tests of the building blocks ---\n")

check("init_community_max gives J different species",
      identical(init_community_max(5), 1:5))
check("init_community_min gives one species",
      identical(init_community_min(5), rep(1L, 5)))
check("species_richness counts distinct species",
      species_richness(c(1, 4, 4, 5, 1, 6, 1)) == 4)
check("species_abundance is sorted from largest to smallest",
      identical(species_abundance(c(1, 4, 4, 5, 1, 6, 1)), c(3L, 2L, 1L, 1L)))
check("octaves: one species of abundance 1",
      identical(octaves(1), 1L))
check("octaves: classes 1 | 2-3 | 4-7 | 8-15",
      identical(octaves(c(1, 2, 3, 4, 7, 8)), c(1L, 2L, 2L, 1L)))
check("octaves: exact powers of two start a new class (64 -> class 7)",
      identical(octaves(c(63, 64)), c(0L, 0L, 0L, 0L, 0L, 1L, 1L)))
set.seed(1)
x <- sample(1:30, 500, TRUE)
check("octaves: total over classes equals species richness",
      sum(octaves(species_abundance(x))) == species_richness(x))
check("sum_vect pads the shorter vector with zeros",
      identical(sum_vect(c(1, 3), c(1, 0, 5, 2)), c(2, 3, 5, 2)))
check("sum_vect works with an empty vector",
      identical(sum_vect(numeric(0), c(2, 1)), c(2, 1)))
check("octave_labels",
      identical(octave_labels(4), c("1", "2-3", "4-7", "8-15")))


say("\n--- 2. Tests of the stochastic forward model ---\n")

set.seed(2)
# With J = 2 and nu = 0, one individual always copies the other.
ok <- TRUE
for (i in 1:200) {
  s <- neutral_step(c(1L, 2L), 0, 3L)$community
  ok <- ok && (identical(s, c(1L, 1L)) || identical(s, c(2L, 2L)))
}
check("neutral_step: the dead individual is never replaced by its own offspring", ok)

ok <- TRUE
for (i in 1:200) {
  before <- sample(1:5, 10, TRUE)
  after  <- neutral_step(before, 0, 6L)$community
  ok <- ok && sum(before != after) <= 1 && all(after %in% before)
}
check("neutral_step with nu = 0: at most one change and no new species", ok)

out <- neutral_step(1:10, 1, 11L)
check("neutral_step with nu = 1: a new species with the next label appears",
      11L %in% out$community && out$next_id == 12L && length(out$community) == 10)

out <- neutral_generation(1:10, 1, 11L)
check("neutral_generation: J = 10 means exactly 5 steps (5 new labels with nu = 1)",
      out$next_id == 16L && length(out$community) == 10)

steps <- replicate(2000, neutral_generation(1:11, 1, 12L)$next_id - 12L)
check("neutral_generation: odd J = 11 rounds 5.5 steps randomly to 5 or 6",
      all(steps %in% 5:6) && abs(mean(steps) - 5.5) < 0.05)

# neutral_generation should behave exactly like J/2 calls of neutral_step.
set.seed(3)
J <- 20
r_gen <- replicate(4000, species_richness(neutral_generation(1:J, 0.1, 21L)$community))
r_step <- replicate(4000, {
  s <- list(community = 1:J, next_id = 21L)
  for (k in 1:(J / 2)) s <- neutral_step(s$community, 0.1, s$next_id)
  species_richness(s$community)
})
se <- sqrt(var(r_gen) / 4000 + var(r_step) / 4000)
check(sprintf("neutral_generation matches repeated neutral_step (means %.3f vs %.3f)",
              mean(r_gen), mean(r_step)),
      abs(mean(r_gen) - mean(r_step)) < 4 * se)


say("\n--- 3. Coalescence (stretch goal) against exact theory and the forward model ---\n")

# Exact expected number of species with abundance k at equilibrium (Ewens
# sampling formula), grouped into octaves.
ewens_octaves <- function(J, nu) {
  theta <- nu * (J - 1) / (1 - nu)
  k <- 1:J
  expected <- exp(log(theta) - log(k) + lgamma(J + 1) - lgamma(J - k + 1) +
                    lgamma(theta + J - k) - lgamma(theta + J))
  as.numeric(tapply(expected, findInterval(k, 2^(0:30)), sum))
}

set.seed(4)
for (pr in list(c(100, 0.1), c(500, 0.01), c(31, 0.5))) {
  J <- pr[1]; nu <- pr[2]
  samples <- replicate(3000, coalescence_abundances(J, nu), simplify = FALSE)
  check(sprintf("coalescence_abundances: individuals add up to J (J = %d)", J),
        all(vapply(samples, sum, 0) == J))
  rich <- vapply(samples, length, 0)
  check(sprintf("coalescence: mean richness %.2f vs exact %.2f (J = %d, nu = %g)",
                mean(rich), expected_richness(J, nu), J, nu),
        abs(mean(rich) - expected_richness(J, nu)) < 4 * sd(rich) / sqrt(3000))
  oct <- Reduce(sum_vect, lapply(samples, function(a) octaves(a))) / 3000
  theory <- ewens_octaves(J, nu)
  check(sprintf("coalescence: octaves match the Ewens formula (largest gap %.3f species)",
                max(abs(sum_vect(oct, -theory)))),
        max(abs(sum_vect(oct, -theory))) < 0.05 * max(theory) + 0.05)
}

check("coalescence with nu = 0: a single species of abundance J",
      identical(coalescence_abundances(50, 0), 50L))
check("coalescence with nu = 1: every individual is its own species",
      identical(coalescence_abundances(50, 1), rep(1L, 50)))

# Richness after t generations from both starting points: forward simulation
# (many independent runs) against the time-limited coalescence.
set.seed(5)
J <- 31; nu <- 0.05; t_end <- 10
forward <- t(replicate(3000, {
  a <- list(community = init_community_max(J), next_id = J + 1L)
  b <- list(community = init_community_min(J), next_id = 2L)
  for (g in 1:t_end) {
    a <- neutral_generation(a$community, nu, a$next_id)
    b <- neutral_generation(b$community, nu, b$next_id)
  }
  c(species_richness(a$community), species_richness(b$community))
}))
coal <- t(replicate(30000, coalescence_richness(J, nu, generation_steps(J, t_end))[t_end + 1, ]))
for (i in 1:2) {
  se <- sqrt(var(forward[, i]) / 3000 + var(coal[, i]) / 30000)
  check(sprintf("time-limited coalescence matches forward runs, %s start (%.2f vs %.2f)",
                c("max", "min")[i], mean(forward[, i]), mean(coal[, i])),
        abs(mean(forward[, i]) - mean(coal[, i])) < 4 * se)
}

# Burn-in: how often does the history still reach back to time 0 with two or
# more lineages (i.e. how often could the start still matter)?
set.seed(6)
for (pr in list(c(100, 0.1), c(100, 0), c(1000, 0.01))) {
  J <- pr[1]; nu <- pr[2]
  p  <- coalescence_probs(J, nu)$p_event
  t_couple <- replicate(5000, sum(rwait(p))) / (J / 2)
  frac <- mean(t_couple > burn_in_info(J, nu)$burn_in)
  check(sprintf("burn-in long enough: start still matters in %.2f%% of cases (J = %d, nu = %g)",
                100 * frac, J, nu), frac < 0.01)
}


say("\n--- 4. End-to-end tests ---\n")

r1 <- run_part2(100, 200, 0.1, seed = 2026)
r2 <- run_part2(100, 200, 0.1, seed = 2026)
r3 <- run_part2(100, 200, 0.1, seed = 1)
check("same seed gives identical results (reproducible figure)", identical(r1, r2))
check("a different seed gives different results", !identical(r1$sims, r3$sims))
check(sprintf("default run: equilibrium richness %.2f / %.2f vs exact %.2f (within 3%%)",
              sum(r1$sims$max$mean_octaves), sum(r1$sims$min$mean_octaves),
              r1$expected_richness),
      abs(sum(r1$sims$max$mean_octaves) / r1$expected_richness - 1) < 0.03 &&
        abs(sum(r1$sims$min$mean_octaves) / r1$expected_richness - 1) < 0.03)
check("richness time series starts at J and at 1",
      r1$sims$max$richness[1] == 100 && r1$sims$min$richness[1] == 1)

check("bad input: J = 1 is rejected",           errors(run_part2(1, 10, 0.1, 1)))
check("bad input: J = 10.5 is rejected",         errors(run_part2(10.5, 10, 0.1, 1)))
check("bad input: T = 0 is rejected",            errors(run_part2(10, 0, 0.1, 1)))
check("bad input: nu = 1.5 is rejected",         errors(run_part2(10, 10, 1.5, 1)))
check("bad input: nu = -0.1 is rejected",        errors(run_part2(10, 10, -0.1, 1)))

# Very different parameter values: every combination must finish without error,
# produce a PDF and take well under a minute.
sweep <- list(c(2, 5, 0.5), c(7, 50, 0), c(33, 1, 0.9), c(100, 200, 1),
              c(100, 3000, 0.001), c(1000, 200, 0.01), c(5000, 500, 0.3),
              c(1e5, 200, 0.1))
for (pr in sweep) {
  f  <- tempfile(fileext = ".pdf")
  t0 <- Sys.time()
  ok <- !errors({
    res <- run_part2(pr[1], pr[2], pr[3], seed = 1)
    plot_part2(res, f)
  })
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  check(sprintf("runs for J = %g, T = %g, nu = %g in %.1f s%s", pr[1], pr[2], pr[3], secs,
                if (ok && !(res$plan$forward_a && res$plan$forward_b)) " (uses coalescence)" else ""),
        ok && file.exists(f) && secs < 60)
}

say(sprintf("\n%d passed, %d failed\n", n_pass, n_fail))
cat("Test report saved to", log_file, "\n")
