#!/usr/bin/env Rscript
#  Part 3 functions and parameters: fragmentation and the speed of extinction-debt
#  repayment in a neutral individual-based model
#
#  Research questions
#    Use a neutral, zero-sum individual-based model to study post-loss richness:
#      Experiment 1  Habitat amount: how does the amount of habitat retained (number of
#                    individuals J) affect richness half-life?
#      Experiment 2  Fragmentation per se: the total amount of habitat stays the same;
#                    it is just cut into more, smaller fragments. How do local and
#                    landscape richness change?
#      Experiment 3  Connectivity: how does dispersal change local and landscape richness?
#
#  Research methods
#    The scripts below source() this file (from the project root directory)
#      part3_run_hpc.R      a high-throughput computing job that runs on the cluster
#      part3_summarise.R    raw HPC output -> a very small summary file
#      part3_figure.R       summary file -> result figures
#      part3_local_test.R   runs the whole pipeline end to end at small scale on a laptop
#      test_part3_model.R   unit tests
#
#  Symbols
#    J0      number of individuals in the landscape before habitat loss
#    J       number of individuals retained after habitat loss (represents the amount of
#            habitat retained)
#    k       number of fragments, all fragments equal in size; Nf = J / k is the number of
#            individuals in each fragment
#    m       dispersal probability between fragments: at each birth, the probability that
#            the parent comes from another fragment
#    theta0  diversity parameter θ of the landscape before habitat loss; nu is the
#            probability that each birth becomes a new species
#    gamma   number of species in the whole landscape; alpha is the mean number of species
#            within each fragment
#    one generation  J / 2 neutral steps
# ==============================================================================


## ---- 0. Project root directory ----------------------------------------------
part3_root <- local({
  dir <- normalizePath(getwd(), winslash = "/")
  # Whichever folder this relative path exists under is the project root directory
  marker <- file.path("code", "part 3", "part3_model.R")
  while (!file.exists(file.path(dir, marker))) {
    parent <- dirname(dir)
    if (parent == dir) {
      stop("Project root not found. Run from inside the project folder ",
           "(could not find '", marker, "' from ", getwd(), ")", call. = FALSE)
    }
    dir <- parent
  }
  dir
})

# Load the Part 2 code into a separate environment and call its functions with part2$function_name().
part2 <- new.env()
old_options <- options(neutral_model.run = FALSE)
sys.source(file.path(part3_root, "code", "part 2", "neutral_model.R"), envir = part2)
options(old_options)
rm(old_options)  # delete the temporary variable


## ---- 1. Settings shared by the experiments ----------------------------------
part3_settings <- list(
  # Number of individuals in the whole landscape before habitat loss. Set randomly; 
  # the only restriction is that it just needs to be no smaller than the largest J in the experiments (2000).
  # The distribution of the community after loss depends only on J and theta0.
  J0      = 5000,
  # Probability that each birth after habitat loss becomes a new species. Neither are
  # new species produced, nor is there immigration from outside the landscape.
  # Landscape richness cannot increase; local richness can recover through dispersal.
  nu_post = 0,
  # Number of generations simulated after habitat loss.
  T_max   = 10000
)

# Species loss is fast early on and slow later; the process spans several orders of
# magnitude of time. Using log spacing gives both early and late stages enough resolution.
part3_settings$record_gens <- unique(c(0, round(10^seq(0, log10(part3_settings$T_max),
                                                       by = 0.05))))

## ---- 2. Three iterative experiments -----------------------------------------
# expand.grid() generates a data frame: each row is one parameter combination.
part3_experiments <- function() {
  list(
    # Experiment 1  Habitat amount: a single remnant patch (k = 1, no fragmentation),
    # retaining J individuals.
    exp1 = expand.grid(J = c(100, 200, 500, 1000, 2000), theta0 = c(10, 40),
                       k = 1, m = 0),
    # Experiment 2  The amount retained is fixed at the same 500 individuals (10% of J0);
    # only the number of pieces it is cut into changes: 500, 250, 100, 50, 20, 10, 5
    # individuals per piece (k is a divisor of 500).
    # m = 0: fragments are completely isolated.
    exp2 = expand.grid(J = 500, theta0 = 10, k = c(1, 2, 5, 10, 25, 50, 100), m = 0),
    # Experiment 3  Connectivity: take two fragment sizes from Experiment 2 (k = 10, 50
    # individuals per fragment; k = 50, 10 individuals per fragment), and let the dispersal
    # probability m increase from 0 to 1 in log-spaced steps. The effect of dispersal
    # usually changes on an order-of-magnitude scale, so log spacing is used.
    # For two lineages in the same fragment, the probability of coalescing per generation
    # is about 1/(Nf - 1), and the probability that any one of them migrates to another
    # fragment is about m per generation.
    exp3 = expand.grid(J = 500, theta0 = 10, k = c(10, 50),
                       m = c(0, 1e-4, 3e-4, 1e-3, 3e-3, 0.01, 0.03, 0.1, 0.3, 1))
  )
}

# Check whether the parameters are feasible; if not, a clear error message is given.
check_scenario <- function(J0, J, k, m, theta0) {
  # Check whether it is a whole number
  whole <- function(x) is.numeric(x) && length(x) == 1 && is.finite(x) && x == round(x)
  # The numbers of individuals and of fragments are counts and must be whole numbers
  if (!whole(J0) || !whole(J) || !whole(k)) stop("J0, J and k must be whole numbers")
  # It is impossible to retain more individuals than there were originally
  if (J > J0) stop("J (individuals left) cannot exceed J0 (individuals before loss)")
  # Fragments must be equal in size
  if (k < 1 || J %% k != 0) stop("J must be divisible by the number of fragments k")
  # At least 2 individuals in each fragment
  if (J / k < 2) stop("each fragment needs at least 2 individuals")
  # m is a probability and must be between 0 and 1
  if (!(is.numeric(m) && m >= 0 && m <= 1)) stop("dispersal m must be between 0 and 1")
  # theta0 = 0 means speciation has never occurred; the whole landscape has only one
  # species, and there is no extinction debt to speak of
  if (!(is.numeric(theta0) && theta0 > 0)) stop("theta0 must be positive")
  # Return an invisible TRUE
  invisible(TRUE)
}


## ---- 3. Function design -----------------------------------------------------
# From the per-birth speciation probability nu, compute the theta of a community
# of J individuals.
# Consistent with the coalescence method in Part 2: theta = nu (J - 1) / (1 - nu).
#   - the probability that the dying individual happens to be one of these n lineages
#     is n / J;
#   - given this, speciation occurs with probability nu,
#     and with probability (1 - nu)(n - 1)/(J - 1) the parent happens to be another lineage
#     (the two lineages coalesce);
#   - so the conditional probability of "an event occurred, and it is speciation" is
#       nu / (nu + (1 - nu)(n - 1)/(J - 1)) = theta / (theta + n - 1).
theta_from_nu <- function(J, nu) nu * (J - 1) / (1 - nu)

# Inverse function: given the desired theta, find the nu needed for a landscape
# of J0 individuals.
# From theta = nu (J0 - 1) / (1 - nu), solve for nu = theta / (J0 - 1 + theta).
nu_from_theta <- function(J0, theta) theta / (J0 - 1 + theta)

# Ewens sampling formula
# Draw n individuals at random from an equilibrium neutral community with parameter theta;
# the expected number of species among them is:
#   E[S | n] = theta/(theta + 0) + theta/(theta + 1) + ... + theta/(theta + n - 1)
ewens_richness <- function(n, theta) {
  lookup <- c(0, cumsum(theta / (theta + seq_len(max(n)) - 1)))
  # R indices start at 1, so "the sum of the first n terms" is at position n + 1
  lookup[n + 1]
}


## ---- 4. Before habitat loss and at the moment of loss -----------------------

# Before habitat loss: J0 individuals in neutral dynamic equilibrium, drawn with the
# Part 2 coalescence.
pre_loss_community <- function(J0, nu_pre) {
  # Abundance (number of individuals) of each species; the total is J0
  abundances <- part2$coalescence_abundances(J0, nu_pre)
  community <- rep(seq_along(abundances), abundances)
  # "Random placement": after the community has been drawn, first shuffle the order of
  # the individuals.
  # An individual's position in the vector represents its position in the landscape. After
  # shuffling, any set of positions is a random sample of the landscape.
  community[sample.int(J0)]
}

# Which individuals are retained has nothing to do with k, so whatever value k takes,
# the distribution of γ at generation 0 is the same. Differences in γ in Exp 2 can
# therefore only come from the dynamics after loss.
# Habitat loss: only J individuals keep their habitat; the remaining individuals disappear
# along with the habitat.
# These J individuals are then divided equally into k fragments of Nf = J / k individuals
# each: fragment f occupies positions (f - 1) * Nf + 1 to f * Nf.
habitat_loss <- function(community, J, k) {
  check_scenario(length(community), J, k, 0, 1)
  # Draw J positions at random without replacement; the order of the draws is also random.
  community[sample.int(length(community), J)]
}


## ---- 5. Forward individual-based simulation after habitat loss --------------

# draw_parents() picks the parents of all individuals dying in a generation, all at once.
# Who dies and who becomes a parent depend only on position and are unrelated to which
# species an individual is, so they do not depend on the current state of the community.
#  - with probability 1 - m, the parent comes from the same fragment
#  - with probability m (only when k > 1), the parent is any individual from another
#    fragment. All other fragments are equally easy to reach, independent of distance,
#    which is equivalent to Wright's island model
draw_parents <- function(dead, k, Nf, m) {
  n_steps <- length(dead)
  first   <- ((dead - 1) %/% Nf) * Nf            # number of positions before this fragment
  local   <- dead - first                        # position within this fragment (1 to Nf)
  # Pick one uniformly from the Nf - 1 individuals in the fragment "other than the dead one"
  offset  <- sample.int(Nf - 1, n_steps, replace = TRUE)
  parent  <- first + offset + (offset >= local)  # skip the dead individual itself
  # Immigration only needs to be considered when other fragments exist and m > 0.
  if (k > 1 && m > 0) {
    # At each step, independently decide with probability m whether the parent comes from
    # another fragment
    migrant <- runif(n_steps) < m
    # Pick one uniformly from the (k - 1) * Nf individuals in the other fragments
    outside <- sample.int(k * Nf - Nf, n_steps, replace = TRUE)
    outside <- outside + Nf * (outside > first)  # skip its own fragment
    parent  <- ifelse(migrant, outside, parent)
  }
  parent
}

# Simulate one generation (J / 2 neutral steps).
# When k = 1, this is the same as neutral_generation() in Part 2.
fragment_generation <- function(community, k, m, nu, next_id) {
  J  <- length(community)
  Nf <- J %/% k
  n_steps <- J %/% 2L
  # When J is odd, round down or up, each with probability 1/2.
  if (J %% 2L == 1L) n_steps <- n_steps + rbinom(1, 1, 0.5)
  # At each step, the dying individual is chosen uniformly at random from the whole landscape
  dead     <- sample.int(J, n_steps, replace = TRUE)
  parent   <- draw_parents(dead, k, Nf, m)
  # Each birth independently becomes a new species with probability nu
  speciate <- runif(n_steps) < nu
  if (any(speciate)) {
    new_id <- next_id + cumsum(speciate) - 1L
    for (s in seq_len(n_steps)) {
      community[dead[s]] <- if (speciate[s]) new_id[s] else community[parent[s]]
    }
  } else {
    for (s in seq_len(n_steps)) community[dead[s]] <- community[parent[s]]
  }
  list(community = community, next_id = next_id + sum(speciate))
}

# Landscape (gamma) richness and the mean of fragment (alpha) richness.
#   gamma: number of species in the whole landscape
#   alpha: mean number of species within each fragment (local scale)
# When k = 1 the two are equal.
landscape_richness <- function(community, k) {
  per_fragment <- apply(matrix(community, ncol = k), 2, function(x) length(unique(x)))
  c(gamma = length(unique(community)), alpha = mean(per_fragment))
}

# Build the pre-loss landscape, remove habitat, then simulate forward, recording gamma and
# alpha richness at each generation in record_gens.
simulate_after_loss <- function(J0, nu_pre, J, k, m, nu_post, record_gens) {
  pre       <- pre_loss_community(J0, nu_pre)
  community <- habitat_loss(pre, J, k)
  next_id   <- max(pre) + 1L
  out <- matrix(NA_real_, length(record_gens), 2,
                dimnames = list(NULL, c("gamma", "alpha")))
  g <- 0  # number of generations simulated so far
  for (r in seq_along(record_gens)) {
    # Simulate all the way to generation record_gens[r], then record. record_gens is
    # increasing, so altogether the simulation runs exactly to its last value (T_max).
    # This is the basis for computing the half-life.
    while (g < record_gens[r]) {
      step      <- fragment_generation(community, k, m, nu_post, next_id)
      community <- step$community
      next_id   <- step$next_id
      g <- g + 1
    }
    out[r, ] <- landscape_richness(community, k)
  }
  out
}

# HPC job: using a random seed, run every scenario of a given experiment replicates times,
# and save the results to out_dir.
# Both part3_run_hpc.R and part3_local_test.R call this setup.
run_hpc_job <- function(experiment, job, replicates, out_dir, settings = part3_settings) {
  seed <- 100000 * experiment + job
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  scenarios <- part3_experiments()[[experiment]]
  results <- run_experiment(scenarios, replicates, settings)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  out_file <- file.path(out_dir, sprintf("exp%d_job%03d.rda", experiment, job))
  # Besides the results, also save the scenario table, settings, seed, experiment number and
  # job number together: each file comes with its own description.
  save(results, scenarios, settings, seed, experiment, job, file = out_file)
  out_file
}

# Run each scenario of an experiment (each row of scenarios) n_reps times.
# Return a 4-dimensional array: scenario × replicate × recorded generation × (gamma, alpha).
run_experiment <- function(scenarios, n_reps, settings = part3_settings) {
  gens <- settings$record_gens
  results <- array(NA_real_, dim = c(nrow(scenarios), n_reps, length(gens), 2),
                   dimnames = list(NULL, NULL, NULL, c("gamma", "alpha")))
  for (i in seq_len(nrow(scenarios))) {
    sc <- scenarios[i, ]
    # Check the parameters
    check_scenario(settings$J0, sc$J, sc$k, sc$m, sc$theta0)
    # Convert the desired pre-loss diversity theta0 into the nu that the coalescence needs
    nu_pre <- nu_from_theta(settings$J0, sc$theta0)
    for (r in seq_len(n_reps)) {
      results[i, r, , ] <- simulate_after_loss(settings$J0, nu_pre, sc$J, sc$k, sc$m,
                                               settings$nu_post, gens)
    }
  }
  results
}


## ---- 6. Coalescence prediction ----------------------------------------------
# Usage: the unit tests use this to check the forward simulation; when plotting, it serves
# as a comparison
# To know how many species there are t generations after habitat loss, trace back t
# generations from "now" (generation t), all the way to the moment of habitat loss.
#  - When m = 0, fragment f is affected only by deaths inside itself; it is just a Part 2
#    community of size Nf.
#  - Each step of the landscape makes some individual in fragment f die with probability
#    Nf / J, so the number of deaths fragment f experiences in t generations (t * J / 2
#    steps) follows a binomial distribution.
#  - Every speciation event after habitat loss contributes one unique new species (none when
#    nu_post = 0).
# Allocate deaths jointly so all fragments share the same fixed landscape event count.
fragment_death_counts <- function(steps_between, k) {
  matrix(vapply(steps_between, function(n) {
    as.numeric(rmultinom(1, size = n, prob = rep(1 / k, k)))
  }, numeric(k)), nrow = k)
}

# For m = 0, this estimates the matching backward-time expectation (Monte Carlo error).
# With dispersal, lineages move between fragments.
# Return a "generations × 2 (gamma, alpha)" matrix.
coalescence_after_loss <- function(J, k, nu_post, theta0, gens, n_reps = 2000) {
  # This theory is for the even-J, no-speciation scenarios used in Part 3.
  stopifnot(J %% 2 == 0, nu_post == 0, J %% k == 0, J / k >= 2)
  Nf <- J %/% k
  pr <- part2$coalescence_probs(Nf, nu_post)
  # How many steps the landscape takes in total between two adjacent recording time points
  # (J / 2 steps per generation).
  steps_between <- round(diff(c(0, gens)) * J / 2)   # number of landscape steps between two recordings
  gamma <- alpha <- numeric(length(gens))
  for (r in seq_len(n_reps)) {
    lineages <- spec_total <- alpha_sum <- numeric(length(gens))
    # Joint counts sum to the landscape total in every interval.
    death_counts <- fragment_death_counts(steps_between, k)
    for (f in seq_len(k)) {
      local_steps <- cumsum(death_counts[f, ])
      event_time <- cumsum(part2$rwait(pr$p_event))
      speciation <- runif(Nf - 1) < pr$p_speciation
      done   <- findInterval(local_steps, event_time)  # number of events that occur within t generations
      n_spec <- c(0, cumsum(speciation))[done + 1]
      # Each event (coalescence or speciation) reduces the number of lineages by 1
      remain <- Nf - done                               # number of lineages traced back to the moment of loss
      lineages   <- lineages + remain
      spec_total <- spec_total + n_spec
      # Number of species in fragment f = number of new species formed after loss + number
      # of pre-loss species carried by the remaining lineages.
      alpha_sum  <- alpha_sum + n_spec + ewens_richness(remain, theta0)
    }
    # Number of species in the whole landscape: when m = 0, lineages in different fragments
    # never coalesce; the lineages remaining in all fragments, put together, are a random
    # sample of size lineages from the pre-loss landscape, so the Ewens formula is applied
    # once to the total number of lineages.
    gamma <- gamma + spec_total + ewens_richness(lineages, theta0)
    alpha <- alpha + alpha_sum / k
  }
  cbind(gamma = gamma / n_reps, alpha = alpha / n_reps)
}


## ---- 7. Summarising results -------------------------------------------------
half_life <- function(gens, richness) {
  # richness[1] corresponds to generation 0
  target <- richness[1] / 2
  i <- which(richness <= target)[1]
  # Inf means not reached within the recorded window, not theoretical infinity.
  if (is.na(i)) return(Inf)
  if (i == 1) return(0)
  gens[i - 1] + (richness[i - 1] - target) / (richness[i - 1] - richness[i]) *
    (gens[i] - gens[i - 1])
}

# Keep unresolved bootstrap bounds as Inf; do not replace them with large numbers.
interval95 <- function(x) {
  quantile(x, c(0.025, 0.975), names = FALSE, type = 7)
}

# Continuous approximation to the single-remnant richness half-life.
half_life_approx <- function(J, theta0) 2 * sqrt(1 + J / theta0)

# First k whose expected isolated-fragment richness is at least half the initial mean.
# This is a theoretical boundary; k need not divide J.
isolation_half_life_boundary <- function(J, theta0) {
  which(ewens_richness(seq_len(J), theta0) >= ewens_richness(J, theta0) / 2)[1]
}

# Piece together the raw result files of an experiment
combine_raw <- function(files) {
  if (length(files) == 0) stop("no raw result files found")
  loaded <- lapply(files, function(f) { e <- new.env(); load(f, envir = e); e })
  first  <- loaded[[1]]
  d      <- dim(first$results)
  # Reject mixed scenarios, settings or duplicate jobs before pooling.
  stopifnot(all(vapply(loaded, function(e) {
    identical(e$scenarios, first$scenarios) && identical(e$settings, first$settings) &&
      identical(dim(e$results)[-2], d[-2]) && identical(e$experiment, first$experiment)
  }, logical(1))),
  !anyDuplicated(vapply(loaded, function(e) as.numeric(e$job), numeric(1))),
  !anyDuplicated(vapply(loaded, function(e) as.numeric(e$seed), numeric(1))))
  n_reps <- sum(vapply(loaded, function(e) dim(e$results)[2], numeric(1)))
  all <- array(NA_real_, dim = c(d[1], n_reps, d[3], d[4]),
               dimnames = dimnames(first$results))
  used <- 0
  for (e in loaded) {
    r <- dim(e$results)[2]
    all[, used + seq_len(r), , ] <- e$results
    used <- used + r
  }
  list(scenarios = first$scenarios, settings = first$settings,
       gens = first$settings$record_gens, results = all)
}

# For each scenario, compute the mean and standard error at each recorded generation,
# as well as the half-life.
summarise_runs <- function(raw, n_boot = 500) {
  res <- raw$results
  n   <- dim(res)[2]  # number of replicates
  # One row per scenario: point estimates of the gamma and alpha half-lives, and the lower
  # and upper limits of the 95% interval
  hl  <- matrix(NA_real_, nrow(raw$scenarios), 6, dimnames = list(NULL,
         c("gamma", "gamma_lo", "gamma_hi", "alpha", "alpha_lo", "alpha_hi")))
  for (i in seq_len(nrow(raw$scenarios))) {
    for (metric in c("gamma", "alpha")) {
      x <- matrix(res[i, , , metric], nrow = n)       # replicate × generation
      boot <- replicate(n_boot, half_life(raw$gens,
                colMeans(x[sample.int(n, n, replace = TRUE), , drop = FALSE])))
      hl[i, metric] <- half_life(raw$gens, colMeans(x))
      # Bootstrap percentile interval (2.5% and 97.5% quantiles)
      hl[i, paste0(metric, c("_lo", "_hi"))] <- interval95(boot)
    }
  }
  # mean and se are "scenario × generation × (gamma, alpha)" arrays.
  # se = standard deviation / sqrt(n), the standard error of the mean
  list(scenarios = raw$scenarios, gens = raw$gens, n_reps = n,
       mean = apply(res, c(1, 3, 4), mean),
       se   = apply(res, c(1, 3, 4), sd) / sqrt(n),
       half_life = hl)
}

part3_summary <- function(raw_dir, n_boot = 500, n_theory = 2000) {
  exps <- lapply(1:3, function(e) {
    files <- list.files(raw_dir, pattern = sprintf("^exp%d_job[0-9]+\\.rda$", e),
                        full.names = TRUE)
    summarise_runs(combine_raw(files), n_boot)
  })
  names(exps) <- c("exp1", "exp2", "exp3")
  first_file <- list.files(raw_dir, pattern = "^exp1_job[0-9]+\\.rda$", full.names = TRUE)[1]
  settings <- local({ e <- new.env(); load(first_file, envir = e); e$settings })
  theory <- function(sc, gens) {
    coalescence_after_loss(sc$J, sc$k, settings$nu_post, sc$theta0, gens, n_theory)
  }
  th1 <- lapply(seq_len(nrow(exps$exp1$scenarios)),
                function(i) theory(exps$exp1$scenarios[i, ], exps$exp1$gens))
  th2 <- lapply(seq_len(nrow(exps$exp2$scenarios)),
                function(i) theory(exps$exp2$scenarios[i, ], exps$exp2$gens))
  list(exp1 = exps$exp1, exp2 = exps$exp2, exp3 = exps$exp3, settings = settings,
       theory = list(
         exp1_gamma = t(sapply(th1, function(x) x[, "gamma"])),
         exp2_gamma = t(sapply(th2, function(x) x[, "gamma"])),
         exp2_alpha = t(sapply(th2, function(x) x[, "alpha"])),
         exp2_half  = t(sapply(th2, function(x) c(
                        gamma = half_life(exps$exp2$gens, x[, "gamma"]),
                        alpha = half_life(exps$exp2$gens, x[, "alpha"]))))),
       created = Sys.time())  # record the creation time
}