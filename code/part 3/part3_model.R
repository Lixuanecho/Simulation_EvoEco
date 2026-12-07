# ==============================================================================
#  Part 3: Fragmentation per se and the pace of extinction debt
#          in a neutral individual-based model  --  FUNCTIONS ONLY
# ------------------------------------------------------------------------------
#  Sourced (from the project root) by:
#    part3_run_hpc.R      one high-throughput-computing job
#    part3_summarise.R    raw HPC output -> small summary file
#    part3_figure.R       summary file -> results figure
#    part3_local_test.R   the whole pipeline at small scale on a laptop
#    test_part3_model.R   unit tests
#
#  How this builds on Part 2 (code/part 2/neutral_model.R):
#    - the same zero-sum neutral step (one death, one birth from another
#      individual, speciation with probability nu), now inside k fragments
#      with dispersal probability m between fragments
#    - Part 2's coalescence_abundances() gives an exact equilibrium landscape
#      before habitat loss, so no burn-in is needed
#    - Part 2's coalescence_probs() and rwait() give exact backward-time
#      predictions that the forward simulation is checked against
# ==============================================================================


## ---- 0. Project root and Part 2 functions ------------------------------------
part3_root <- local({
  dir <- normalizePath(getwd(), winslash = "/")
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

# Part 2 is loaded into its own environment so its parameter names (seed,
# duration, ...) cannot clash with Part 3. Its run block is switched off.
part2 <- new.env()
old_options <- options(neutral_model.run = FALSE)
sys.source(file.path(part3_root, "code", "part 2", "neutral_model.R"), envir = part2)
options(old_options)
rm(old_options)


## ---- 1. Settings shared by every experiment ----------------------------------
part3_settings <- list(
  J0      = 5000,   # individuals in the landscape before habitat loss
  nu_post = 0,      # new species per birth after loss: 0 = closed remnant
  T_max   = 10000   # generations simulated after habitat loss
)
# Richness is recorded at generation 0 (just after loss) and then at roughly
# log-spaced generations, so fast early losses and slow late losses are both seen.
part3_settings$record_gens <- unique(c(0, round(10^seq(0, log10(part3_settings$T_max),
                                                       by = 0.05))))


## ---- 2. The three experiments (each one planned from the previous one) --------
# J = individuals left after habitat loss, theta0 = diversity of the landscape
# before loss, k = number of equal fragments, m = dispersal between fragments.
part3_experiments <- function() {
  list(
    # Exp 1  habitat amount: one remnant of J individuals; two pre-loss diversities
    exp1 = expand.grid(J = c(100, 200, 500, 1000, 2000), theta0 = c(10, 40),
                       k = 1, m = 0),
    # Exp 2  fragmentation per se: the same 500 individuals split into k fragments
    exp2 = expand.grid(J = 500, theta0 = 10, k = c(1, 2, 5, 10, 25, 50, 100), m = 0),
    # Exp 3  connectivity: dispersal between fragments, for two fragment sizes
    exp3 = expand.grid(J = 500, theta0 = 10, k = c(10, 50),
                       m = c(0, 1e-4, 3e-4, 1e-3, 3e-3, 0.01, 0.03, 0.1, 0.3, 1))
  )
}

# Stop early, with a clear message, if a scenario is impossible.
check_scenario <- function(J0, J, k, m, theta0) {
  whole <- function(x) is.numeric(x) && length(x) == 1 && is.finite(x) && x == round(x)
  if (!whole(J0) || !whole(J) || !whole(k)) stop("J0, J and k must be whole numbers")
  if (J > J0) stop("J (individuals left) cannot exceed J0 (individuals before loss)")
  if (k < 1 || J %% k != 0) stop("J must be divisible by the number of fragments k")
  if (J / k < 2) stop("each fragment needs at least 2 individuals")
  if (!(is.numeric(m) && m >= 0 && m <= 1)) stop("dispersal m must be between 0 and 1")
  if (!(is.numeric(theta0) && theta0 > 0)) stop("theta0 must be positive")
  invisible(TRUE)
}


## ---- 3. Small helpers ---------------------------------------------------------

# theta of a community of J individuals with speciation probability nu per
# birth, exactly as in Part 2's coalescence: theta = nu (J - 1) / (1 - nu)
theta_from_nu <- function(J, nu) nu * (J - 1) / (1 - nu)

# The inverse: the nu that gives a landscape of J0 individuals a chosen theta.
nu_from_theta <- function(J0, theta) theta / (J0 - 1 + theta)

# Expected number of species among n individuals sampled at random from an
# equilibrium neutral community with parameter theta (Ewens sampling formula):
#   E[S | n] = sum over i = 0..n-1 of theta / (theta + i).   Vectorised over n.
# With n = J this equals Part 2's expected_richness() (checked in the tests).
ewens_richness <- function(n, theta) {
  lookup <- c(0, cumsum(theta / (theta + seq_len(max(n)) - 1)))
  lookup[n + 1]
}


## ---- 4. Before and at habitat loss -------------------------------------------

# The pre-loss landscape: J0 individuals at neutral dynamic equilibrium, drawn
# exactly with Part 2's coalescence. Labels are shuffled ("random placement"),
# so any subset of individuals is a random sample of the landscape.
pre_loss_community <- function(J0, nu_pre) {
  abundances <- part2$coalescence_abundances(J0, nu_pre)
  community <- rep(seq_along(abundances), abundances)
  community[sample.int(J0)]
}

# Habitat loss: only J individuals keep their habitat. They are split into k
# equal fragments; fragment f holds positions (f - 1) * Nf + 1 to f * Nf.
habitat_loss <- function(community, J, k) {
  check_scenario(length(community), J, k, 0, 1)
  community[sample.int(length(community), J)]
}


## ---- 5. Forward individual-based simulation after habitat loss ----------------

# Parent of each newborn, for a vector of dying individuals `dead`, in a
# landscape of k fragments of Nf individuals. As in Part 2, all random numbers
# can be drawn in advance because they do not depend on the community state.
#  - with probability 1 - m the parent is in the same fragment (never the dead
#    individual itself)
#  - with probability m (only if k > 1) the parent comes from another fragment
draw_parents <- function(dead, k, Nf, m) {
  n_steps <- length(dead)
  first   <- ((dead - 1) %/% Nf) * Nf            # positions before this fragment
  local   <- dead - first                        # position inside the fragment
  offset  <- sample.int(Nf - 1, n_steps, replace = TRUE)
  parent  <- first + offset + (offset >= local)  # skip the dead individual
  if (k > 1 && m > 0) {
    migrant <- runif(n_steps) < m
    outside <- sample.int(k * Nf - Nf, n_steps, replace = TRUE)
    outside <- outside + Nf * (outside > first)  # skip the own fragment
    parent  <- ifelse(migrant, outside, parent)
  }
  parent
}

# One generation (J / 2 neutral steps, as in Part 2) in a fragmented landscape.
# With k = 1 this is exactly Part 2's neutral_generation().
fragment_generation <- function(community, k, m, nu, next_id) {
  J  <- length(community)
  Nf <- J %/% k
  n_steps <- J %/% 2L
  if (J %% 2L == 1L) n_steps <- n_steps + rbinom(1, 1, 0.5)
  dead     <- sample.int(J, n_steps, replace = TRUE)
  parent   <- draw_parents(dead, k, Nf, m)
  speciate <- runif(n_steps) < nu
  # Steps must run in order: a parent may have been replaced earlier in this
  # generation. The loop without speciation is the common, faster case.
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

# Landscape (gamma) richness and mean fragment (alpha) richness.
# Fragment f is column f of an Nf x k matrix.
landscape_richness <- function(community, k) {
  per_fragment <- apply(matrix(community, ncol = k), 2, function(x) length(unique(x)))
  c(gamma = length(unique(community)), alpha = mean(per_fragment))
}

# One replicate: build the pre-loss landscape, remove habitat, then simulate
# and record gamma and alpha richness at the generations in record_gens.
simulate_after_loss <- function(J0, nu_pre, J, k, m, nu_post, record_gens) {
  pre       <- pre_loss_community(J0, nu_pre)
  community <- habitat_loss(pre, J, k)
  next_id   <- max(pre) + 1L
  out <- matrix(NA_real_, length(record_gens), 2,
                dimnames = list(NULL, c("gamma", "alpha")))
  g <- 0
  for (r in seq_along(record_gens)) {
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

# Everything one HPC job does: all scenarios of one experiment, with a seed of
# its own, saved to out_dir. Used by part3_run_hpc.R and part3_local_test.R.
run_hpc_job <- function(experiment, job, replicates, out_dir, settings = part3_settings) {
  seed <- 100000 * experiment + job
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  scenarios <- part3_experiments()[[experiment]]
  results <- run_experiment(scenarios, replicates, settings)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  out_file <- file.path(out_dir, sprintf("exp%d_job%03d.rda", experiment, job))
  save(results, scenarios, settings, seed, experiment, job, file = out_file)
  out_file
}

# Every scenario (row of `scenarios`) n_reps times.
# Returns an array: scenario x replicate x recorded generation x (gamma, alpha).
run_experiment <- function(scenarios, n_reps, settings = part3_settings) {
  gens <- settings$record_gens
  results <- array(NA_real_, dim = c(nrow(scenarios), n_reps, length(gens), 2),
                   dimnames = list(NULL, NULL, NULL, c("gamma", "alpha")))
  for (i in seq_len(nrow(scenarios))) {
    sc <- scenarios[i, ]
    check_scenario(settings$J0, sc$J, sc$k, sc$m, sc$theta0)
    nu_pre <- nu_from_theta(settings$J0, sc$theta0)
    for (r in seq_len(n_reps)) {
      results[i, r, , ] <- simulate_after_loss(settings$J0, nu_pre, sc$J, sc$k, sc$m,
                                               settings$nu_post, gens)
    }
  }
  results
}


## ---- 6. Coalescent predictions (extends Part 2's coalescence_richness) --------
# Looking back t generations from the present, the lineages in each fragment
# merge (or speciate) exactly as in Part 2, counted in deaths inside that
# fragment. Each landscape step kills someone in a given fragment with
# probability Nf / J, so the deaths a fragment has had are binomial. The
# lineages that reach the moment of habitat loss are a random sample of the
# pre-loss landscape, so the number of species they carry follows the Ewens
# sampling formula with theta0. Without dispersal (m = 0) this is exact.
coalescence_after_loss <- function(J, k, nu_post, theta0, gens, n_reps = 2000) {
  Nf <- J %/% k
  pr <- part2$coalescence_probs(Nf, nu_post)
  steps_between <- round(diff(c(0, gens)) * J / 2)   # landscape steps between records
  gamma <- alpha <- numeric(length(gens))
  for (r in seq_len(n_reps)) {
    lineages <- spec_total <- alpha_sum <- numeric(length(gens))
    for (f in seq_len(k)) {
      local_steps <- cumsum(rbinom(length(gens), steps_between, Nf / J))
      event_time <- cumsum(part2$rwait(pr$p_event))
      speciation <- runif(Nf - 1) < pr$p_speciation
      done   <- findInterval(local_steps, event_time)  # events within t generations
      n_spec <- c(0, cumsum(speciation))[done + 1]
      remain <- Nf - done                               # lineages reaching the loss
      lineages   <- lineages + remain
      spec_total <- spec_total + n_spec
      alpha_sum  <- alpha_sum + n_spec + ewens_richness(remain, theta0)
    }
    gamma <- gamma + spec_total + ewens_richness(lineages, theta0)
    alpha <- alpha + alpha_sum / k
  }
  cbind(gamma = gamma / n_reps, alpha = alpha / n_reps)
}


## ---- 7. Summaries --------------------------------------------------------------

# Generations until richness falls to half its value just after habitat loss
# (linear interpolation between recorded generations). Inf if never reached.
half_life <- function(gens, richness) {
  target <- richness[1] / 2
  i <- which(richness <= target)[1]
  if (is.na(i)) return(Inf)
  if (i == 1) return(0)
  gens[i - 1] + (richness[i - 1] - target) / (richness[i - 1] - richness[i]) *
    (gens[i] - gens[i - 1])
}

# 95% interval of bootstrap values that may contain Inf (never halved).
interval95 <- function(x) {
  q <- quantile(pmin(x, 1e12), c(0.025, 0.975), names = FALSE)
  q[q >= 1e12] <- Inf
  q
}

# Join the raw files of one experiment, stacking replicates.
combine_raw <- function(files) {
  if (length(files) == 0) stop("no raw result files found")
  loaded <- lapply(files, function(f) { e <- new.env(); load(f, envir = e); e })
  first  <- loaded[[1]]
  d      <- dim(first$results)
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

# Means, standard errors and half-lives (with bootstrap intervals) per scenario.
summarise_runs <- function(raw, n_boot = 500) {
  res <- raw$results
  n   <- dim(res)[2]
  hl  <- matrix(NA_real_, nrow(raw$scenarios), 6, dimnames = list(NULL,
         c("gamma", "gamma_lo", "gamma_hi", "alpha", "alpha_lo", "alpha_hi")))
  for (i in seq_len(nrow(raw$scenarios))) {
    for (metric in c("gamma", "alpha")) {
      x <- matrix(res[i, , , metric], nrow = n)       # replicate x generation
      boot <- replicate(n_boot, half_life(raw$gens,
                colMeans(x[sample.int(n, n, replace = TRUE), , drop = FALSE])))
      hl[i, metric] <- half_life(raw$gens, colMeans(x))
      hl[i, paste0(metric, c("_lo", "_hi"))] <- interval95(boot)
    }
  }
  list(scenarios = raw$scenarios, gens = raw$gens, n_reps = n,
       mean = apply(res, c(1, 3, 4), mean),
       se   = apply(res, c(1, 3, 4), sd) / sqrt(n),
       half_life = hl)
}

# The whole summary: every experiment plus the coalescent predictions.
# Small enough to commit to Git; the figure needs nothing else.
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
       created = Sys.time())
}
