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

# ==============================================================================


## ---- 0. Project paths  --------------------------------------------------------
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