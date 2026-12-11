# Part 1 stretch goal: demographic stochasticity in a shared random environment.
# Independent extension; the original Demographic.R is not modified.

part1_environment <- function(strength = 0.5) {
  stopifnot(length(strength) == 1L, is.finite(strength), strength >= 0, strength <= 1)
  G <- matrix(c(0.1, 0, 0, 0,
                0.5, 0.4, 0, 0,
                0, 0.4, 0.7, 0,
                0, 0, 0.25, 0.4), 4, 4, byrow = TRUE)
  clutch <- c(0.06, 0.08, 0.13, 0.15, 0.16, 0.18, 0.15, 0.06, 0.03)
  r <- 2.6 / sum(seq_along(clutch) * clutch)
  s <- colSums(G)
  # Perturb total survival, not each competing transition independently.
  # Conditional stage transitions given survival remain unchanged.
  ds <- strength * pmin(s, 1 - s)
  dr <- strength * min(r, 1 - r)
  good <- list(G = sweep(G, 2, (s + ds) / s, '*'), r = r + dr)
  bad  <- list(G = sweep(G, 2, (s - ds) / s, '*'), r = r - dr)
  base <- list(G = G, r = r)
  stopifnot(all(good$G >= 0), all(bad$G >= 0),
            all(colSums(good$G) <= 1 + 1e-12), all(colSums(bad$G) <= 1 + 1e-12),
            all(c(good$r, bad$r) >= 0), all(c(good$r, bad$r) <= 1),
            isTRUE(all.equal((good$G + bad$G) / 2, G)),
            isTRUE(all.equal((good$r + bad$r) / 2, r)),
            abs(sum(clutch) - 1) < 1e-12)
  list(base = base, good = good, bad = bad, clutch = clutch,
       strength = strength)
}

# A multinomial draw for each replicate, implemented as sequential binomials.
# This is distributionally equivalent to individual-based multinomial sampling.
row_multinomial <- function(pool, probs) {
  probs <- as.matrix(probs)
  stopifnot(nrow(probs) == length(pool))
  if (any(!is.finite(probs)) || any(probs < -1e-12) ||
      any(rowSums(probs) > 1 + 1e-12)) stop('Invalid multinomial probabilities')
  remain <- pool
  mass <- rep(1, length(pool))
  out <- matrix(0, nrow = length(pool), ncol = ncol(probs))
  for (j in seq_len(ncol(probs))) {
    conditional <- ifelse(mass > 1e-14, probs[, j] / pmax(mass, 1e-14), 0)
    out[, j] <- rbinom(length(pool), remain, pmin(1, pmax(0, conditional)))
    remain <- remain - out[, j]
    mass <- pmax(0, mass - probs[, j])
  }
  out
}

# Each row is an independent population. Within a row all individuals share
# the same good/bad year. The next year's environment is sampled independently.
forward_environmental <- function(N0, n_reps, steps, model) {
  stopifnot(N0 >= 1, n_reps >= 1, steps >= 1)
  state <- matrix(0, n_reps, 4)
  state[, 4] <- N0
  for (t in seq_len(steps)) {
    live <- which(rowSums(state) > 0)
    if (!length(live)) break
    n <- length(live)
    current <- state[live, , drop = FALSE]
    good <- runif(n) < 0.5
    next_state <- matrix(0, n, 4)
    for (j in seq_len(4)) {
      # Select a single shared matrix for each replicate and year.
      probs <- matrix(rep(model$bad$G[, j], each = n), n, 4)
      if (any(good)) probs[good, ] <- matrix(rep(model$good$G[, j], each = sum(good)), sum(good), 4)
      next_state <- next_state + row_multinomial(current[, j], probs)
    }
    r <- ifelse(good, model$good$r, model$bad$r)
    breeders <- rbinom(n, current[, 4], r)
    # Counts of clutches of sizes 1..9; avoids iterating over every adult.
    clutch_counts <- row_multinomial(breeders,
      matrix(rep(model$clutch, each = n), n, length(model$clutch)))
    next_state[, 1] <- next_state[, 1] + as.vector(clutch_counts %*% seq_along(model$clutch))
    state[live, ] <- next_state
  }
  rowSums(state) == 0
}

# Conditional probability-generating function (PGF) for one time step.
# Adult survival and clutch production are independent, as in Demographic.R.
pgf_step <- function(q, env, clutch) {
  q <- as.matrix(q)
  survival <- 1 - (1 - q) %*% env$G
  clutch_pgf <- numeric(nrow(q))
  for (j in seq_along(clutch)) clutch_pgf <- clutch_pgf + clutch[j] * q[, 1]^j
  survival[, 4] <- survival[, 4] * (1 - env$r + env$r * clutch_pgf)
  matrix(pmin(1, pmax(0, survival)), nrow = nrow(q), ncol = 4)
}

# Finite-horizon extinction from one adult, with fixed demographic rates.
branching_demographic <- function(steps, model) {
  q <- matrix(0, 1, 4)
  for (t in seq_len(steps)) q <- pgf_step(q, model$base, model$clutch)
  q[1, 4]
}

# Conditional extinction from one adult for many independent environmental
# histories. Backward composition is essential; iid years can be sampled in
# reverse order without changing the distribution of histories.
branching_environmental <- function(steps, n_histories, model) {
  q <- matrix(0, n_histories, 4)
  for (t in seq_len(steps)) {
    good <- runif(n_histories) < 0.5
    if (any(good)) q[good, ] <- pgf_step(q[good, , drop = FALSE], model$good, model$clutch)
    if (any(!good)) q[!good, ] <- pgf_step(q[!good, , drop = FALSE], model$bad, model$clutch)
  }
  q[, 4]
}
