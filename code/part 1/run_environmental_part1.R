# Run locally from Simulation_EvoEco root. Base R only; no HPC jobs required.
# Rscript --vanilla "code/part 1/run_environmental_part1.R"
code_dir <- file.path('code', 'part 1')
stopifnot(file.exists(file.path(code_dir, 'environmental_model.R')))
source(file.path(code_dir, 'environmental_model.R'))
source(file.path(code_dir, 'Demographic.R'))
output <- file.path('results', 'part 1', 'environmental')
dir.create(output, recursive = TRUE, showWarnings = FALSE)

initial_sizes <- c(3L, 10L, 30L, 100L)
n_simulations <- 800L
simulation_length <- 120L
n_histories <- 100000L
strength <- 0.5
model <- part1_environment(strength)
# Validate that the breeding probability agrees with the original function.
R <- matrix(0, 4, 4); R[1, 4] <- 2.6
stopifnot(isTRUE(all.equal(model$base$r, stochastic_recruitment(R, model$clutch))))
q <- branching_demographic(simulation_length, model)
stopifnot(abs(q - 0.74227994) < 1e-7)
# With strength = 0, conditional PGF must recover the fixed-environment PGF.
set.seed(90101)
q_zero <- branching_environmental(simulation_length, 8L, part1_environment(0))
stopifnot(max(abs(q_zero - q)) < 1e-12)
# Extinction is absorbing and a one-step adult extinction PGF has a known form.
stopifnot(abs(branching_demographic(1L, model) -
  (1 - sum(model$base$G[, 4])) * (1 - model$base$r)) < 1e-12)

# Separate seeds for the forward experiment and theoretical integration.
set.seed(20261211)
counts <- vapply(initial_sizes, function(N0) {
  n <- sum(forward_environmental(N0, n_simulations, simulation_length, model))
  cat(sprintf('Environmental: N0=%d, extinct=%d/%d\n', N0, n, n_simulations))
  n
}, numeric(1))
ci <- t(vapply(counts, function(k) binom.test(k, n_simulations)$conf.int[1:2], numeric(2)))
extinction_environmental <- data.frame(initial_adults = initial_sizes,
  n_runs = n_simulations, n_extinct = counts, p_extinct = counts / n_simulations,
  ci_low = ci[, 1], ci_high = ci[, 2])

set.seed(20261212)
q_env <- branching_environmental(simulation_length, n_histories, model)
# Use integer initial adult abundances; lines merely join theoretical values.
N <- seq_len(2L * max(initial_sizes))
theory <- data.frame(initial_adults = N, demographic = q^N,
  environmental = vapply(N, function(n) mean(q_env^n), numeric(1)),
  environmental_mc_se = vapply(N, function(n) sd(q_env^n) / sqrt(n_histories), numeric(1)))
stopifnot(all(is.finite(theory$environmental)),
  all(diff(theory$environmental) <= 1e-12),
  all(theory$environmental + 1e-12 >= mean(q_env)^N))
validation <- data.frame(initial_adults = initial_sizes,
  forward = extinction_environmental$p_extinct,
  prediction = theory$environmental[match(initial_sizes, N)],
  theory_mc_se = theory$environmental_mc_se[match(initial_sizes, N)],
  ci_low = extinction_environmental$ci_low, ci_high = extinction_environmental$ci_high)
validation$prediction_inside_forward_CI <- with(validation, prediction >= ci_low & prediction <= ci_high)
print(validation, row.names = FALSE)
cat(sprintf('Fixed-environment q = %.8f; E[q_env] = %.8f\n', q, mean(q_env)))
write.csv(extinction_environmental, file.path(output, 'panel_b_environmental.csv'), row.names = FALSE)
write.csv(theory, file.path(output, 'branching_predictions.csv'), row.names = FALSE)
write.csv(validation, file.path(output, 'forward_theory_validation.csv'), row.names = FALSE)
save(extinction_environmental, theory, validation, model, initial_sizes,
  simulation_length, n_simulations, n_histories, q, q_env,
  file = file.path(output, 'environmental_results.rda'))
