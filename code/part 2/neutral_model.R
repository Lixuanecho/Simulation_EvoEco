# ==============================================================================
#  Part 2: Neutral model of an ecological community
# ------------------------------------------------------------------------------
#  Run from the project root:   source("code/part 2/neutral_model.R")
#                     or:       Rscript "code/part 2/neutral_model.R"
#  Output:                      results/part 2 figures/neutral_model_part2.pdf
#                               results/part 2/neutral_model_part2.rda
#  Tests:                       source("code/part 2/test_neutral_model.R")
#
#  What this script does
#   1. Simulates a neutral community of J individuals forward in time from two
#      extreme starting points: every individual a different species (maximum
#      richness) and every individual the same species (minimum richness).
#   2. Panel a: species richness over the first T generations of both runs.
#   3. Both runs carry on past a burn-in until they reach dynamic equilibrium.
#      The species abundance distribution (SAD, in octaves) is then recorded at
#      regular intervals and averaged -> panel b.
#   4. Stretch goal: a coalescence algorithm traces lineages backwards in time
#      and gives the same quantities exactly and much faster. It is drawn on
#      both panels as an independent check. It is used on its own if forward
#      simulation would not finish inside the one-minute limit (e.g. large J).
# ==============================================================================


## ---- 0. Project paths (everything is relative to the project root) -----------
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
project_root <- find_project_root(file.path("code", "part 2", "neutral_model.R"))


## ---- 1. PARAMETERS: change these ----------------------------------------------

community_size  <- 100    # J:  number of individuals in the community (>= 2)
duration        <- 200    # T:  length of the time series in generations (>= 1)
speciation_rate <- 0.1    # nu: probability that an offspring is a new species (0-1)
seed            <- 2026   # same seed + same parameters = exactly the same figure
output_file     <- file.path(project_root, "results", "part 2 figures",
                             "neutral_model_part2.pdf")   # the figure
results_file    <- file.path(project_root, "results", "part 2",
                             "neutral_model_part2.rda")   # the numbers behind it

# Advanced settings (normally leave these alone)
step_budget    <- 2.5e7   # most work allowed for forward simulation, in neutral
                          # steps. Keeps the run well under one minute. Anything
                          # beyond this is done by the coalescence instead.
target_samples <- 2000    # SAD snapshots averaged per forward run (panel b)


## ---- 2. Building blocks: communities, richness, abundances, octaves -----------
# A community is an integer vector: one entry per individual, and the value is
# that individual's species identity.

# Check parameters before doing any work, so mistakes give a clear message.
check_parameters <- function(J, duration, nu) {
  whole <- function(x, lowest) {
    is.numeric(x) && length(x) == 1 && is.finite(x) && x >= lowest && x == round(x)
  }
  if (!whole(J, 2))        stop("community size J must be a whole number >= 2")
  if (!whole(duration, 1)) stop("duration T must be a whole number >= 1")
  if (!(is.numeric(nu) && length(nu) == 1 && is.finite(nu) && nu >= 0 && nu <= 1)) {
    stop("speciation rate nu must be a number between 0 and 1")
  }
  invisible(TRUE)
}

# Maximum possible richness: every individual is its own species.
init_community_max <- function(J) seq_len(J)

# Minimum possible richness: all individuals belong to one species.
init_community_min <- function(J) rep(1L, J)

# Number of distinct species in a community.
species_richness <- function(community) length(unique(community))

# Abundance of each species present, largest first.
species_abundance <- function(community) {
  sort(tabulate(match(community, unique(community))), decreasing = TRUE)
}

# Bin abundances into octaves: entry n counts species whose abundance is at
# least 2^(n-1) and below 2^n (so 1 | 2-3 | 4-7 | 8-15 | ...).
# findInterval() against exact powers of two avoids rounding errors in log2().
octaves <- function(abundances) {
  if (length(abundances) == 0) return(integer(0))
  breaks <- 2^(0:(floor(log2(max(abundances))) + 1))
  tabulate(findInterval(abundances, breaks))
}

# Add two vectors of different lengths by padding the shorter with zeros.
# Used to average octave vectors, which grow longer as the top species grows.
sum_vect <- function(x, y) {
  n <- max(length(x), length(y))
  c(x, rep(0, n - length(x))) + c(y, rep(0, n - length(y)))
}

# Axis labels without scientific notation (e.g. 20000 -> "20k").
nice_labels <- function(at) {
  vapply(at, function(a) {
    if (a >= 1e4) paste0(a / 1e3, "k") else format(a, scientific = FALSE)
  }, "")
}

# Labels for the octave classes, e.g. "1", "2-3", "4-7".
octave_labels <- function(n_octaves) {
  lower <- 2^(seq_len(n_octaves) - 1)
  upper <- 2^seq_len(n_octaves) - 1
  ifelse(lower == upper, format(lower), paste0(lower, "-", upper))
}


## ---- 3. Forward neutral simulation --------------------------------------------

# One neutral step: one individual dies and is replaced by the offspring of a
# different individual. With probability nu the offspring is a new species;
# otherwise it inherits its parent's species. next_id is the label the next new
# species will get, so labels are never reused.
neutral_step <- function(community, nu, next_id) {
  J <- length(community)
  dead   <- sample.int(J, 1)
  parent <- sample.int(J - 1L, 1)
  if (parent >= dead) parent <- parent + 1L   # any individual except the dead one
  if (runif(1) < nu) {
    community[dead] <- next_id
    next_id <- next_id + 1L
  } else {
    community[dead] <- community[parent]
  }
  list(community = community, next_id = next_id)
}

# One generation = J/2 neutral steps (for odd J, J/2 is rounded up or down at
# random so the expected number of steps is exactly J/2).
# This does the same thing as calling neutral_step() repeatedly, but draws all
# random numbers for the generation at once, which is much faster in R. Drawing
# them in advance is valid because which individual dies, which one is the
# parent, and whether a speciation happens do not depend on the current state.
neutral_generation <- function(community, nu, next_id) {
  J <- length(community)
  n_steps <- J %/% 2L
  if (J %% 2L == 1L) n_steps <- n_steps + rbinom(1, 1, 0.5)
  dead     <- sample.int(J, n_steps, replace = TRUE)
  parent   <- sample.int(J - 1L, n_steps, replace = TRUE)
  parent   <- parent + (parent >= dead)          # skip the individual that died
  speciate <- runif(n_steps) < nu
  new_id   <- next_id + cumsum(speciate) - 1L    # label for each new species
  # Steps must run in order: a parent may itself have been replaced earlier in
  # this same generation.
  for (k in seq_len(n_steps)) {
    community[dead[k]] <- if (speciate[k]) new_id[k] else community[parent[k]]
  }
  list(community = community, next_id = next_id + sum(speciate))
}

# Run one forward simulation from a given starting community.
#  - richness is recorded every generation for generations 0..record_gens
#  - after burn_in generations, octaves are recorded every `interval`
#    generations, n_samples times, and averaged
simulate_run <- function(community, nu, record_gens, burn_in, interval, n_samples) {
  next_id  <- max(community) + 1L
  richness <- integer(record_gens + 1)
  richness[1] <- species_richness(community)
  last_gen <- if (n_samples > 0) burn_in + interval * n_samples else 0
  octave_sum <- numeric(0)
  for (g in seq_len(max(record_gens, last_gen))) {
    step <- neutral_generation(community, nu, next_id)
    community <- step$community
    next_id   <- step$next_id
    if (g <= record_gens) richness[g + 1] <- species_richness(community)
    if (n_samples > 0 && g > burn_in && (g - burn_in) %% interval == 0) {
      octave_sum <- sum_vect(octave_sum, octaves(species_abundance(community)))
    }
  }
  list(richness     = if (record_gens > 0) richness else NULL,
       mean_octaves = if (n_samples > 0) octave_sum / n_samples else NULL)
}


## ---- 4. Coalescence (stretch goal) --------------------------------------------
# Look backwards from the present community. Each of its J individuals starts
# its own lineage. Going back one neutral step at a time, with n lineages left:
#   P(the step involves one of the lineages) = (n/J) * (nu + (1-nu)(n-1)/(J-1))
#   given that it does:
#     speciation  (the lineage becomes a species)   P = theta / (theta + n - 1)
#     coalescence (it merges with another lineage)  P = (n - 1) / (theta + n - 1)
#   where theta = nu (J - 1) / (1 - nu).
# Every event removes one lineage, so the whole community history takes at most
# J - 1 events. Forward simulation, by contrast, needs J/2 steps per generation
# for many generations.

# Event probabilities when n = J, J-1, ..., 2 lineages remain.
# Written without theta so that nu = 0 and nu = 1 also work.
coalescence_probs <- function(J, nu) {
  n <- J:2
  coalesce <- (1 - nu) * (n - 1) / (J - 1)
  list(n            = n,
       p_event      = pmin(1, (n / J) * (nu + coalesce)),  # pmin guards rounding
       p_speciation = nu / (nu + coalesce))
}

# Expected species richness at equilibrium. The final lineage always ends in a
# speciation, hence the 1 + ...
expected_richness <- function(J, nu) 1 + sum(coalescence_probs(J, nu)$p_speciation)

# Geometric waiting times: number of steps until an event with per-step
# probability p (always at least 1).
rwait <- function(p) pmax(1, ceiling(log(runif(length(p))) / log1p(-p)))

# One exact sample of the equilibrium community (abundance of each species),
# using the lineage-merging algorithm from the lectures. Removing a lineage by
# moving the last lineage into its slot keeps every event O(1).
coalescence_abundances <- function(J, nu) {
  pr <- coalescence_probs(J, nu)
  m  <- J - 1L                                       # events while >1 lineage
  pick    <- floor(runif(m) * pr$n) + 1              # lineage j: uniform of n
  partner <- floor(runif(m) * (pr$n - 1)) + 1        # lineage i: uniform of the
  partner <- partner + (partner >= pick)             #   other n - 1
  speciation <- runif(m) < pr$p_speciation
  lineages   <- rep(1L, J)       # present-day individuals carried by each lineage
  abundances <- integer(J)
  n_species  <- 0L
  N <- J
  for (k in seq_len(m)) {
    j <- pick[k]
    if (speciation[k]) {
      n_species <- n_species + 1L
      abundances[n_species] <- lineages[j]
    } else {
      lineages[partner[k]] <- lineages[partner[k]] + lineages[j]
    }
    lineages[j] <- lineages[N]   # remove lineage j
    N <- N - 1L
  }
  n_species <- n_species + 1L                        # the last lineage
  abundances[n_species] <- lineages[1]
  sort(abundances[seq_len(n_species)], decreasing = TRUE)
}

# Species richness at generations 0..T from both starting conditions, using the
# coalescence with a time limit. gen_steps[t + 1] is the number of neutral steps
# taken in the first t generations. Lineages that reach time 0 without
# speciating are J distinct founders. Under the maximum-richness start each one
# is a different species; under the minimum-richness start they are all one
# species. Each generation's value is drawn from the correct distribution, and
# averaging many replicates gives the expected richness through time.
coalescence_richness <- function(J, nu, gen_steps) {
  pr <- coalescence_probs(J, nu)
  event_time <- cumsum(rwait(pr$p_event))            # steps back to each event
  speciation <- runif(J - 1) < pr$p_speciation
  done       <- findInterval(gen_steps, event_time)  # events after time 0
  n_spec     <- c(0, cumsum(speciation))[done + 1]
  remaining  <- J - done                             # lineages reaching time 0
  cbind(max = n_spec + remaining, min = n_spec + (remaining > 0))
}

# Cumulative neutral steps after 0..T generations (same rule as forward model).
generation_steps <- function(J, duration) {
  per_gen <- rep(J %/% 2L, duration)
  if (J %% 2L == 1L) per_gen <- per_gen + rbinom(duration, 1, 0.5)
  c(0, cumsum(per_gen))
}

# Burn-in from coalescence theory. Once the history of the present community
# has merged back to a single lineage since time 0, the community's species
# structure no longer depends on how it started. The time this takes is a sum
# of independent geometric waiting times with a known mean and variance. Burn-in
# = mean + 5 SD (residual memory < 0.3% in tests). tau, the mean, is also how
# long snapshots take to become roughly independent of each other.
burn_in_info <- function(J, nu) {
  p <- coalescence_probs(J, nu)$p_event
  steps_per_gen <- J / 2
  mean_steps <- sum(1 / p)
  sd_steps   <- sqrt(sum((1 - p) / p^2))
  list(tau     = mean_steps / steps_per_gen,
       burn_in = ceiling((mean_steps + 5 * sd_steps) / steps_per_gen))
}


## ---- 5. Planning, running and plotting ----------------------------------------

# Decide how much forward simulation fits in the budget. The plan depends only
# on the parameters, never on how fast the computer is, so the same parameters
# always give the same figure.
plan_run <- function(J, duration, nu, step_budget, target_samples) {
  bi       <- burn_in_info(J, nu)
  gen_cost <- J / 2 + 50        # cost of one generation, in steps (+ R overhead)
  interval <- max(1, round(bi$tau / 4))   # generations between SAD snapshots
  cost_a    <- 2 * duration * gen_cost     # two runs for panel a
  forward_a <- cost_a <= step_budget
  record    <- if (forward_a) duration else 0L
  spent     <- if (forward_a) cost_a else 0
  extra_burn <- 2 * max(0, bi$burn_in - record) * gen_cost
  affordable <- floor((step_budget - spent - extra_burn) / (2 * interval * gen_cost))
  n_samples  <- max(0, min(target_samples, affordable))
  forward_b  <- n_samples >= 100   # at least ~25 independent snapshots per run
  list(forward_a = forward_a, forward_b = forward_b,
       record    = record,
       burn_in   = bi$burn_in, tau = bi$tau, interval = interval,
       n_samples = if (forward_b) n_samples else 0,
       reps_a    = max(20, min(2000, floor(2e7 / (J + duration)))),
       reps_b    = max(10, min(2000, floor(5e6 / J))))
}

# Run everything needed for the figure and return the results.
run_part2 <- function(J, duration, nu, seed,
                      step_budget = 2.5e7, target_samples = 2000) {
  check_parameters(J, duration, nu)
  J <- as.integer(J)
  duration <- as.integer(duration)
  # Fix the RNG algorithms as well as the seed, so the result is identical in
  # any recent version of R.
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  plan <- plan_run(J, duration, nu, step_budget, target_samples)

  # Forward simulations: one run from each starting condition.
  sims <- NULL
  if (plan$forward_a || plan$forward_b) {
    sims <- list(
      max = simulate_run(init_community_max(J), nu, plan$record,
                         plan$burn_in, plan$interval, plan$n_samples),
      min = simulate_run(init_community_min(J), nu, plan$record,
                         plan$burn_in, plan$interval, plan$n_samples))
  }

  # Coalescence: expected richness through time (panel a)...
  coal_richness <- matrix(0, duration + 1, 2, dimnames = list(NULL, c("max", "min")))
  for (r in seq_len(plan$reps_a)) {
    coal_richness <- coal_richness +
      coalescence_richness(J, nu, generation_steps(J, duration))
  }
  coal_richness <- coal_richness / plan$reps_a

  # ...and the expected equilibrium SAD (panel b).
  coal_octaves <- numeric(0)
  for (r in seq_len(plan$reps_b)) {
    coal_octaves <- sum_vect(coal_octaves, octaves(coalescence_abundances(J, nu)))
  }
  coal_octaves <- coal_octaves / plan$reps_b

  list(J = J, duration = duration, nu = nu, seed = seed, plan = plan,
       sims = sims, coal_richness = coal_richness, coal_octaves = coal_octaves,
       expected_richness = expected_richness(J, nu))
}

# Draw the two-panel figure and save it as a PDF.
plot_part2 <- function(res, file) {
  dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
  col_max <- "#0072B2"   # blue: maximum initial richness (colour-blind safe)
  col_min <- "#D55E00"   # vermillion: minimum initial richness
  J <- res$J; plan <- res$plan; gens <- 0:res$duration

  pdf(file, width = 7.5, height = 3.7, pointsize = 9)
  on.exit(dev.off())
  fallback <- !(plan$forward_a && plan$forward_b)
  # Top row: panels a and b. Bottom row: a strip under each panel for its legend.
  layout(matrix(1:4, nrow = 2), heights = c(1, lcm(1.1)))
  par(mar = c(4, 4.3, 0.8, 0.8),
      oma = c(if (fallback) 1.6 else 0.2, 0, 0.2, 0),
      mgp = c(2.6, 0.55, 0), tcl = -0.3, las = 1, bty = "l",
      cex = 1)   # layout() shrinks text in a 2 x 2 grid; keep the original size

  # Legend centred in the strip under the panel just drawn. The strip has the
  # panels' side margins, so the legend is centred on the axes above it.
  # Two columns: 4 entries give a 2 x 2 legend.
  legend_below <- function(labels, ...) {
    par(mar = c(0, 4.3, 0, 0.8))
    plot.new()
    legend("top", legend = labels, ncol = min(2, length(labels)),
           text.width = NA,   # each column only as wide as its own text (R >= 4.2)
           bty = "n", cex = 0.85, xpd = NA, ...)
  }

  # ---- Panel a: species richness through time ----
  # Use a log scale only when the starting richness J dwarfs the equilibrium.
  log_y <- J >= 10 * res$expected_richness
  ylim  <- if (log_y) c(1, J) else c(0, J * 1.04)
  plot(NA, xlim = range(gens), ylim = ylim, log = if (log_y) "y" else "",
       xlab = "Time (generations)", ylab = "Species richness",
       xaxs = "i", yaxs = if (log_y) "r" else "i", yaxt = "n")
  axis(2, at = axTicks(2), labels = nice_labels(axTicks(2)))
  mtext("a)", side = 2, line = 3.4, at = grconvertY(1, "npc", "user"), las = 1, adj = 0, padj = -0.2, font = 2, cex = 1.1) 
  if (plan$forward_b && plan$burn_in <= res$duration) {
    abline(v = plan$burn_in, col = "grey55", lty = 3)
  }
  if (plan$forward_a) {
    lines(gens, res$sims$max$richness, col = col_max, lwd = 1.3)
    lines(gens, res$sims$min$richness, col = col_min, lwd = 1.3)
  }
  lines(gens, res$coal_richness[, "max"], lty = 2, lwd = 1)
  lines(gens, res$coal_richness[, "min"], lty = 2, lwd = 1)
  leg <- c(paste0("Max. initial richness (", J, " species)"),
           "Min. initial richness (1 species)",
           "Expected (coalescence)", "End of burn-in")
  show <- c(plan$forward_a, plan$forward_a, TRUE,
            plan$forward_b && plan$burn_in <= res$duration)
  legend_below(leg[show], col = c(col_max, col_min, "black", "grey55")[show],
               lty = c(1, 1, 2, 3)[show], lwd = c(1.3, 1.3, 1, 1)[show])

  # ---- Panel b: equilibrium species abundance distribution (octaves) ----
  n_oct <- max(length(res$coal_octaves),
               if (plan$forward_b) length(res$sims$max$mean_octaves) else 0,
               if (plan$forward_b) length(res$sims$min$mean_octaves) else 0)
  pad <- function(x) sum_vect(x, rep(0, n_oct))
  coal <- pad(res$coal_octaves)
  bars <- if (plan$forward_b) {
    rbind(pad(res$sims$max$mean_octaves), pad(res$sims$min$mean_octaves))
  } else {
    matrix(coal, nrow = 1)
  }
  bar_cols <- if (plan$forward_b) c(col_max, col_min) else "grey70"
  ymax <- max(bars, coal) * 1.25
  many <- n_oct > 8                        # rotate labels if there are many
  par(mar = c(if (many) 5 else 4, 4.3, 0.8, 0.8))
  mids <- barplot(bars, beside = TRUE, col = bar_cols, border = NA,
                  ylim = c(0, ymax), names.arg = octave_labels(n_oct),
                  las = if (many) 2 else 1, cex.names = if (many) 0.8 else 0.9,
                  space = c(0, 0.5), xlab = "", ylab = "Mean number of species",
                  axes = FALSE)
  axis(2, at = axTicks(2), labels = nice_labels(axTicks(2)))
  mtext("b)", side = 2, line = 3.4, at = grconvertY(1, "npc", "user"), las = 1, adj = 0, padj = -0.2, font = 2, cex = 1.1) 
  mtext("Abundance (individuals per species)", side = 1,
        line = if (many) 3.6 else 2.6)
  centres <- if (is.matrix(mids)) colMeans(mids) else mids
  if (plan$forward_b) {
    points(centres, coal, pch = 21, bg = "white", col = "black", cex = 1)
  }
  box(bty = "l")
  if (plan$forward_b) {
    legend_below(c("Max. initial richness", "Min. initial richness",
                   "Expected (coalescence)"),
                 pch = c(15, 15, 21), pt.bg = c(NA, NA, "white"),
                 col = c(col_max, col_min, "black"), pt.cex = c(1.6, 1.6, 1))
  } else {
    legend_below("Coalescence (equilibrium does not\ndepend on initial condition)",
                 pch = 15, col = "grey70", pt.cex = 1.6)
  }

  if (fallback) {
    slow <- c("panel a", "panel b")[c(!plan$forward_a, !plan$forward_b)]
    mtext(paste0("Note: forward simulation of ", paste(slow, collapse = " and "),
                 " would exceed the time limit, so coalescence results are shown instead."),
          side = 1, outer = TRUE, line = 0.4, cex = 0.8, col = "grey30")
  }
  invisible(file)
}

# Print a short summary to the console, including a check of the simulated
# equilibrium richness against the exact expectation.
print_summary <- function(res, file, start_time) {
  p <- res$plan
  cat(sprintf("Neutral model: J = %d, nu = %g, T = %d, seed = %g\n",
              res$J, res$nu, res$duration, res$seed))
  cat(sprintf("  Burn-in: %d generations (coalescence time: mean %.1f)\n",
              p$burn_in, p$tau))
  if (p$forward_b) {
    cat(sprintf("  Panel b: %d snapshots per run, every %d generations\n",
                p$n_samples, p$interval))
    cat(sprintf("  Equilibrium richness: simulation %.2f (max start), %.2f (min start); exact expectation %.2f\n",
                sum(res$sims$max$mean_octaves), sum(res$sims$min$mean_octaves),
                res$expected_richness))
  } else {
    cat("  Panel b: coalescence only (forward simulation would be too slow)\n")
  }
  if (!p$forward_a) cat("  Panel a: coalescence only (forward simulation would be too slow)\n")
  cat(sprintf("  Coalescence: %d replicates (panel a), %d samples (panel b)\n",
              p$reps_a, p$reps_b))
  cat(sprintf("  Figure saved to %s  [%.1f s]\n", file,
              as.numeric(difftime(Sys.time(), start_time, units = "secs"))))
}


## ---- 6. Run -------------------------------------------------------------------
# (The test script sets options(neutral_model.run = FALSE) so it can load the
#  functions above without re-running everything.)
if (getOption("neutral_model.run", TRUE)) {
  start_time <- Sys.time()
  part2_results <- run_part2(community_size, duration, speciation_rate, seed,
                             step_budget, target_samples)
  plot_part2(part2_results, output_file)
  dir.create(dirname(results_file), showWarnings = FALSE, recursive = TRUE)
  save(part2_results, file = results_file)
  print_summary(part2_results, output_file, start_time)
  cat(sprintf("  Results saved to %s\n", results_file))
}