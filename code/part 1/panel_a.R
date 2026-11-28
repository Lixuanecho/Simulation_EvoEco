# =============================================================================
# panel_a.R  --  Figure panel a (local run, no HPC needed)
#
# Time series of total population size (log scale) over 24 time steps:
#   red  = start with 100 adults, blue = start with 10 adults
#   solid = deterministic model, dashed = example stochastic runs
#   each colour is labelled (N0 = 100, N0 = 10) at the right-hand end of its lines
#
# Usage: run from the project root (the Simulation_EvoEco folder)
#   Rscript "code/part 1/panel_a.R"        (terminal), or
#   source("code/part 1/panel_a.R")        (R/RStudio, working dir = project root)
# Output (saved automatically; missing folders are created):
#   results/part 1 figures/panel_a.pdf and panel_a.png (5 x 5 in, PNG at 300 dpi)
#   results/part 1/panel_a_data.rda
# Base R only -- no packages needed.
# =============================================================================

rm(list = ls())
graphics.off()

# ---- Project paths (everything is relative to the project root) -------------
# The project root is the folder that contains code/ and results/. It is found
# by walking up from the working directory, so the script also works when it
# is started from a sub-folder of the project (e.g. code/part 1).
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
root       <- find_project_root(file.path("code", "part 1", "panel_a.R"))
code_dir   <- file.path(root, "code", "part 1")
data_dir   <- file.path(root, "results", "part 1")           # numerical results
figure_dir <- file.path(root, "results", "part 1 figures")   # figures
dir.create(data_dir,   recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

source(file.path(code_dir, "Demographic.R"))   # also defines sum_vect()

# ---- Model specification (from the brief) -----------------------------------
growth_matrix <- matrix(c(0.1, 0.0, 0.0,  0.0,
                          0.5, 0.4, 0.0,  0.0,
                          0.0, 0.4, 0.7,  0.0,
                          0.0, 0.0, 0.25, 0.4),
                        nrow = 4, ncol = 4, byrow = TRUE)
reproduction_matrix <- matrix(c(0.0, 0.0, 0.0, 2.6,
                                0.0, 0.0, 0.0, 0.0,
                                0.0, 0.0, 0.0, 0.0,
                                0.0, 0.0, 0.0, 0.0),
                              nrow = 4, ncol = 4, byrow = TRUE)
projection_matrix   <- reproduction_matrix + growth_matrix
clutch_distribution <- c(0.06, 0.08, 0.13, 0.15, 0.16, 0.18, 0.15, 0.06, 0.03)

# ---- Settings ---------------------------------------------------------------
simulation_length <- 24
initial_adults    <- c(100, 10)                # red, blue
det_cols          <- c("#B71C1C", "#0D47A1")   # deterministic lines (dark red, dark blue)
sto_cols          <- c("#E53935", "#1E88E5")   # stochastic lines (lighter red, lighter blue)
n_stochastic      <- 5                         # example runs per condition
set.seed(2026)                                 # reproducible example runs

# Initial state with every individual in the adult (4th) life stage
adult_state <- function(n_adults) c(0, 0, 0, n_adults)

# ---- Simulations -------------------------------------------------------------
det <- list()   # deterministic time series (length 25), one per condition
sto <- list()   # matrix (25 time points x n_stochastic runs), one per condition
for (k in seq_along(initial_adults)) {
  start <- adult_state(initial_adults[k])
  det[[k]] <- deterministic_simulation(initial_state     = start,
                                       projection_matrix = projection_matrix,
                                       simulation_length = simulation_length)
  sto[[k]] <- sapply(seq_len(n_stochastic), function(run)
    stochastic_simulation(initial_state       = start,
                          growth_matrix       = growth_matrix,
                          reproduction_matrix = reproduction_matrix,
                          clutch_distribution = clutch_distribution,
                          simulation_length   = simulation_length))
}
names(det) <- names(sto) <- paste0("adults_", initial_adults)

save(det, sto, initial_adults, simulation_length, n_stochastic,
     file = file.path(data_dir, "panel_a_data.rda"))

cat("Population size at t =", simulation_length, "\n")
cat("  deterministic:\n"); print(round(sapply(det, function(x) x[simulation_length + 1]), 1))
cat("  stochastic runs:\n"); print(sapply(sto, function(m) m[simulation_length + 1, ]))

# ---- Plotting ---------------------------------------------------------------
# Same layout as panel b, so the two panels match side by side: 5 x 5 in,
# bold axis titles, horizontal tick labels, L-shaped frame, panel label "a)"
# just above the top-left corner of the plot (its left edge on the y axis), and
# the legend in the bottom margin. The right margin is wider than in panel b to
# make room for the N0 labels.
panel_size <- 5                                          # width = height (in)
panel_par  <- list(mar = c(8, 4.5, 2.5, 4), las = 1, font.lab = 2)
legend_top <- 4.55   # top of the legend box, in margin lines below the x axis

# User y coordinate 'lines' margin lines below the x axis (works on a log axis)
y_below_axis <- function(lines) {
  usr <- par("usr")
  y   <- usr[3] - lines * par("csi") * diff(usr[3:4]) / par("pin")[2]
  if (par("ylog")) 10^y else y
}

# Draws one stochastic run. On a log axis 0 cannot be shown, so a run that goes
# extinct is drawn down to y_floor and marked with a cross there.
draw_stochastic_run <- function(time, y, col, mark_col, y_floor) {
  first_zero <- match(0, y)
  if (is.na(first_zero)) {
    lines(time, y, col = col, lty = 2)
  } else {
    alive <- seq_len(first_zero - 1)
    lines(time[c(alive, first_zero)], c(y[alive], y_floor), col = col, lty = 2)
    points(time[first_zero], y_floor, pch = 4, col = mark_col, lwd = 1.5)
  }
}

plot_panel_a <- function(det, sto, initial_adults, simulation_length,
                         det_cols, sto_cols, panel_label = "a)") {
  time     <- 0:simulation_length
  values   <- c(unlist(det), unlist(sto))
  extinct  <- any(unlist(sto) == 0)
  # The y axis spans the data. It only goes below the smallest population size
  # if a run goes extinct, to make room for the extinction crosses.
  y_lim    <- range(values[values > 0])
  if (extinct) y_lim[1] <- y_lim[1] / 2

  old_par <- par(panel_par)
  on.exit(par(old_par))

  plot(NA, xlim = range(time), ylim = y_lim, log = "y", bty = "l", xaxt = "n",
       xlab = "Time step", ylab = "Total population size (log scale)")
  axis(1, at = seq(0, simulation_length, by = 4))   # 0, 4, ..., 24

  # stochastic runs first, deterministic lines on top
  for (k in seq_along(initial_adults)) {
    for (run in seq_len(ncol(sto[[k]]))) {
      draw_stochastic_run(time, sto[[k]][, run], sto_cols[k], det_cols[k], y_lim[1])
    }
  }
  for (k in seq_along(initial_adults)) {
    lines(time, det[[k]], col = det_cols[k], lwd = 3)
  }

  # direct labels for the two starting populations, just right of the plot at
  # the height where each deterministic line ends. The " = " is plain text, so
  # the PDF needs no Symbol font (only Helvetica), which renders the same in
  # every PDF viewer.
  usr <- par("usr")
  for (k in seq_along(initial_adults)) {
    text(usr[2] + 0.015 * diff(usr[1:2]), det[[k]][simulation_length + 1],
         labels = bquote(italic(N)[0] * " = " * .(initial_adults[k])),
         col = det_cols[k], adj = c(0, 0.5), cex = 0.9, xpd = TRUE)
  }

  mtext(panel_label, side = 3, line = 0.5, adj = 0, font = 2, cex = 1.4)   # left edge on the y axis

  # Legend for the line types (the colours are labelled on the lines)
  leg_text <- c("Deterministic", paste0("Stochastic (", ncol(sto[[1]]), " runs each)"))
  leg_lty  <- c(1, 2)
  leg_lwd  <- c(3, 1)
  if (extinct) {   # third row for the extinction cross
    leg_text <- c(leg_text, "Extinction (size 0)")
    leg_lty  <- c(leg_lty, 0)
    leg_lwd  <- c(leg_lwd, 1)
  }
  leg <- legend(mean(usr[1:2]), y_below_axis(legend_top), xjust = 0.5, yjust = 1,
                legend = leg_text, col = "black", lty = leg_lty, lwd = leg_lwd,
                bty = "n", xpd = TRUE)
  # The cross is added by hand: giving legend() a pch would shift the line
  # samples. It sits in the middle of the line-sample space, 2 character widths
  # left of the text (x.intersp = 1 plus half of seg.len = 2).
  if (extinct) {
    n    <- length(leg_text)
    x_in <- grconvertX(leg$text$x[n], "user", "inches") - 2 * par("cin")[1] * par("cex")
    y_n  <- 10^leg$text$y[n]   # on a log axis legend() returns log10 coordinates
    points(grconvertX(x_in, "inches", "user"), y_n, pch = 4, lwd = 1.5, xpd = TRUE)
  }
}

draw_panel_a <- function() {
  plot_panel_a(det, sto, initial_adults, simulation_length, det_cols, sto_cols)
}

pdf(file.path(figure_dir, "panel_a.pdf"), width = panel_size, height = panel_size)
draw_panel_a()
invisible(dev.off())

png(file.path(figure_dir, "panel_a.png"), width = panel_size, height = panel_size,
    units = "in", res = 300)
draw_panel_a()
invisible(dev.off())

cat("Saved panel_a.pdf and panel_a.png in", figure_dir, "\n")
cat("Saved panel_a_data.rda in", data_dir, "\n")
