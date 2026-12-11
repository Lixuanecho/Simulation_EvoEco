# ==============================================================================
#  Part 3: unit tests            Run from the project root (under a minute):
#    Rscript "code/part 3/test_part3_model.R"
#  Deterministic functions are checked against hand-worked answers. Stochastic
#  ones are checked against exact expectations with a tolerance of 4 standard
#  errors, so a correct function fails a single check about 1 time in 16,000.
# ==============================================================================

source(file.path("code", "part 3", "part3_model.R"))
set.seed(42, kind = "Mersenne-Twister", normal.kind = "Inversion",
         sample.kind = "Rejection")

n_pass <- 0
n_fail <- 0
check <- function(description, ok) {
  if (isTRUE(ok)) {
    n_pass <<- n_pass + 1
    cat("PASS ", description, "\n")
  } else {
    n_fail <<- n_fail + 1
    cat("FAIL ", description, "\n")
  }
}
# Is the mean of `x` within 4 standard errors of `expected`? (A small floor
# stops a sample with no variation from failing on rounding alone.)
close_to <- function(x, expected) {
  abs(mean(x) - expected) < max(4 * sd(x) / sqrt(length(x)), 0.02 * abs(expected))
}


## ---- 1. Helpers (deterministic) -------------------------------------------------
check("ewens_richness(J) equals Part 2's expected_richness(J, nu)",
      all(sapply(list(c(100, 0.1), c(500, 0.01), c(2000, 0.002)), function(p)
        isTRUE(all.equal(ewens_richness(p[1], theta_from_nu(p[1], p[2])),
                         part2$expected_richness(p[1], p[2]))))))
check("nu_from_theta() inverts theta_from_nu()",
      isTRUE(all.equal(theta_from_nu(5000, nu_from_theta(5000, 10)), 10)))
check("ewens_richness() of 0 and 1 individuals is 0 and 1",
      identical(ewens_richness(c(0, 1), 7), c(0, 1)))
check("half_life() interpolates between recorded generations",
      isTRUE(all.equal(half_life(0:4, c(10, 8, 6, 4, 2)), 2.5)))
check("half_life() is Inf when not reached within observations",
      identical(half_life(0:3, c(10, 9, 8, 7)), Inf))
# Unresolved bootstrap bounds and the theoretical isolation boundary are different.
check("unresolved bootstrap upper bound stays Inf",
      is.infinite(interval95(c(rep(1, 97), rep(Inf, 3)))[2]))
check("finite bootstrap interval agrees with standard quantiles",
      identical(interval95(1:100), quantile(1:100, c(0.025, 0.975), names = FALSE)))
check("exact isolation boundary for J = 500 and theta0 = 10 is 61",
      isolation_half_life_boundary(500, 10) == 61)
check("k = 100 retains more than half the expected initial richness",
      ewens_richness(100, 10) > ewens_richness(500, 10) / 2)
check("landscape_richness() on a hand-made landscape (gamma 4, alpha 2)",
      identical(unname(landscape_richness(c(1L, 1L, 2L, 2L, 3L, 3L, 3L, 4L), 2)), c(4, 2)))
check("check_scenario() refuses fragments that do not divide J",
      inherits(try(check_scenario(5000, 500, 3, 0, 10), silent = TRUE), "try-error"))


## ---- 2. Landscape before and at habitat loss ---------------------------------------
pre <- pre_loss_community(1000, nu_from_theta(1000, 10))
check("pre_loss_community() has J0 individuals", length(pre) == 1000)
richness <- replicate(300, length(unique(pre_loss_community(500, nu_from_theta(500, 10)))))
check("pre-loss richness matches the exact expectation", close_to(richness, ewens_richness(500, 10)))
kept <- habitat_loss(pre, 200, 4)
check("habitat_loss() keeps J individuals, all from the landscape",
      length(kept) == 200 && all(kept %in% pre))


## ---- 3. Choice of parent ------------------------------------------------------------
dead <- sample.int(100, 5000, replace = TRUE)          # 5 fragments of 20
fragment_of <- function(i) (i - 1) %/% 20
p0 <- draw_parents(dead, k = 5, Nf = 20, m = 0)
check("a parent is never the individual that died", all(p0 != dead))
check("without dispersal the parent is in the same fragment",
      all(fragment_of(p0) == fragment_of(dead)))
check("parents inside a fragment are equally likely",
      chisq.test(tabulate(p0[dead <= 20], nbins = 20))$p.value > 1e-4)
p1 <- draw_parents(dead, k = 5, Nf = 20, m = 1)
check("with m = 1 the parent is always in another fragment",
      all(fragment_of(p1) != fragment_of(dead)) && all(p1 >= 1 & p1 <= 100))
p3 <- draw_parents(dead, k = 5, Nf = 20, m = 0.3)
check("with m = 0.3 about 30% of parents come from other fragments",
      abs(mean(fragment_of(p3) != fragment_of(dead)) - 0.3) <
        4 * sqrt(0.3 * 0.7 / length(dead)))


## ---- 4. One generation ----------------------------------------------------------------
community <- rep(1:20, each = 5)                     # 4 fragments of 25, 5 species each
step <- fragment_generation(community, k = 4, m = 0, nu = 0, next_id = 21L)
check("a generation keeps the number of individuals", length(step$community) == 100)
check("without speciation no new labels appear",
      all(step$community %in% community) && step$next_id == 21L)
check("without dispersal species never move between fragments",
      all(mapply(function(before, after) all(after %in% before),
                 split(community, rep(1:4, each = 25)),
                 split(step$community, rep(1:4, each = 25)))))
step1 <- fragment_generation(community, k = 4, m = 0, nu = 1, next_id = 21L)
check("with nu = 1 every one of the J/2 births is a new species",
      step1$next_id == 71L && all(setdiff(step1$community, community) >= 21L))


## ---- 5. Reproducibility ----------------------------------------------------------------
set.seed(7)
a <- simulate_after_loss(1000, nu_from_theta(1000, 10), 200, 4, 0.1, 0, c(0, 5, 20))
set.seed(7)
b <- simulate_after_loss(1000, nu_from_theta(1000, 10), 200, 4, 0.1, 0, c(0, 5, 20))
check("the same seed gives exactly the same simulation", identical(a, b))


## ---- 6. Forward simulation against exact coalescent expectations ----------------------
gens <- c(0, 5, 20)
one <- replicate(200, simulate_after_loss(1000, nu_from_theta(1000, 10), 100, 1, 0, 0,
                                          gens)[, "gamma"])
th_one <- coalescence_after_loss(100, 1, 0, 10, gens, n_reps = 4000)[, "gamma"]
check("one remnant: simulated richness matches the coalescent at every time",
      all(sapply(seq_along(gens), function(t) close_to(one[t, ], th_one[t]))))
ten <- replicate(200, simulate_after_loss(1000, nu_from_theta(1000, 10), 100, 10, 0, 0, gens))
th_ten <- coalescence_after_loss(100, 10, 0, 10, gens, n_reps = 2000)
check("ten fragments: landscape and fragment richness match the coalescent",
      all(sapply(seq_along(gens), function(t)
        close_to(ten[t, "gamma", ], th_ten[t, "gamma"]) &&
        close_to(ten[t, "alpha", ], th_ten[t, "alpha"]))))
th1  <- coalescence_after_loss(500, 1, 0, 10, c(0, 5), 4000)[, "gamma"]
th10 <- coalescence_after_loss(500, 10, 0, 10, c(0, 5), 4000)[, "gamma"]
check("theory: early on, 10 fragments lose landscape richness as fast as one block",
      abs(th10[2] / th1[2] - 1) < 0.03)


# Jointly allocated fragment deaths must sum to the fixed landscape total.
steps <- c(0, 250, 500, 1000)
counts <- fragment_death_counts(steps, 10)
check("joint allocation conserves landscape death events",
      all(colSums(counts) == steps))
check("single remnant receives every death event",
      all(fragment_death_counts(steps, 1) == steps))

cat(sprintf("\n%d passed, %d failed\n", n_pass, n_fail))
if (n_fail > 0) stop("some Part 3 tests failed")
