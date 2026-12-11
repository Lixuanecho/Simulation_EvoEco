

rm(list = ls())
graphics.off()

# ---- Paths -------------------------------------------------------------------
code_dir   <- file.path("code", "part 1")
data_dir   <- file.path("results", "part 1")
figure_dir <- file.path("results", "part 1 figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Helper: load only selected definitions from existing scripts -------------
load_plot_definitions <- function(path, wanted) {
  env <- new.env(parent = globalenv())
  found <- character()

  for (expr in parse(path)) {
    if (is.call(expr) &&
        length(expr) == 3L &&
        as.character(expr[[1]])[1] %in% c("<-", "=") &&
        is.symbol(expr[[2]])) {
      nm <- as.character(expr[[2]])
      if (nm %in% wanted) {
        eval(expr, env)
        found <- c(found, nm)
      }
    }
  }

  missing <- setdiff(wanted, found)
  if (length(missing) > 0) {
    stop("Missing original plotting definitions: ",
         paste(missing, collapse = ", "))
  }

  env
}

# Load only the plotting objects/functions we need from the original scripts
pa <- load_plot_definitions(
  file.path(code_dir, "panel_a.R"),
  c("panel_size", "panel_par", "legend_top", "y_below_axis",
    "draw_stochastic_run", "plot_panel_a", "det_cols", "sto_cols")
)

pb <- load_plot_definitions(
  file.path(code_dir, "panel_b.R"),
  c("panel_size", "panel_par", "legend_top", "y_below_axis")
)

# ---- Input files --------------------------------------------------------------
a_path <- file.path(data_dir, "panel_a_data.rda")
b_path <- file.path(data_dir, "panel_b_extinction.csv")
e_path <- file.path(data_dir, "environmental", "environmental_results.rda")

if (!file.exists(a_path)) {
  stop("Missing panel_a_data.rda. Run the original panel_a.R first.")
}
if (!file.exists(b_path)) {
  stop("Missing panel_b_extinction.csv. Run the original panel_b_extinction.R first.")
}
if (!file.exists(e_path)) {
  stop("Missing environmental_results.rda. Run run_environmental_part1.R first.")
}

# Load original panel a data into pa environment
load(a_path, envir = pa)

# Original demographic extinction summary
ext <- read.csv(b_path)
ext <- ext[order(ext$initial_adults), ]

# Environmental results
e <- new.env()
load(e_path, envir = e)

env_ext <- e$extinction_environmental
th      <- e$theory

# Basic checks
stopifnot(all(ext$initial_adults == env_ext$initial_adults))
stopifnot(all(ext$n_runs == env_ext$n_runs))
stopifnot(e$simulation_length == 120)

# =============================================================================
# PANEL B WITH ENVIRONMENTAL STOCHASTICITY
# =============================================================================
plot_panel_b_environmental <- function(ext, env_ext, th, simulation_length = 120) {

  # Use the original panel b graphical layout
  old_par <- par(pb$panel_par)
  on.exit(par(old_par))

  x      <- ext$initial_adults
  p_dem  <- ext$p_extinct
  lo_dem <- ext$ci_low
  hi_dem <- ext$ci_high

  p_env  <- env_ext$p_extinct
  lo_env <- env_ext$ci_low
  hi_env <- env_ext$ci_high

  gold      <- "#D99A00"
  gold_dark <- "#9B6A00"

  # Slightly expanded y-range to make room for the top labels
  ylim_top <- min(0.82, 1.12 * max(c(hi_dem, hi_env)))

  plot(x, p_dem,
       log  = "x",
       type = "n",
       xlim = c(min(x) / 1.2, max(x) * 2),
       ylim = c(-0.05, ylim_top),
       xaxt = "n",
       bty  = "l",
       xlab = "Initial adult population size (log scale)",
       ylab = paste("Probability of extinction by time step", simulation_length))

  axis(1, at = x)

  # ---- Theory lines (dashed) -------------------------------------------------
  lines(th$initial_adults, th$demographic,
        lty = 2, lwd = 1.3, col = "black")

  lines(th$initial_adults, th$environmental,
        lty = 2, lwd = 1.8, col = gold)

  # ---- Empirical demographic series (original black) -------------------------
  lines(x, p_dem, type = "b", pch = 19, lwd = 1.2, col = "black")
  arrows(x, lo_dem, x, hi_dem, angle = 90, code = 3, length = 0.05, col = "black")

  # ---- Empirical environmental series (orange diamonds) ----------------------
  points(x, p_env, pch = 23, bg = gold, col = gold_dark, cex = 1.2)
  arrows(x, lo_env, x, hi_env, angle = 90, code = 3, length = 0.05, col = gold_dark)

  # ---- Two-line labels, same format as original ------------------------------
  lab_dem <- sprintf("%.1f%%\n(%d/%d)", 100 * p_dem, ext$n_extinct, ext$n_runs)
  lab_env <- sprintf("%.1f%%\n(%d/%d)", 100 * p_env, env_ext$n_extinct, env_ext$n_runs)

  # Manual label positions to keep them close to their own points.
  # You can fine-tune these slightly if you want.
  #
  # BLACK labels (demographic only)
  x_lab_dem <- c(4.2, 7.2, 24.0, 82.0)
  y_lab_dem <- c(0.405, 0.030, 0.055, 0.030)

  # ORANGE labels (+ environmental stochasticity)
  x_lab_env <- c(5.3, 12.2, 31.0, 105.0)
  y_lab_env <- c(0.685, 0.372, 0.165, 0.072)

  # Slightly smaller font than before to prevent crowding
  label_cex <- 0.78

  # Draw black labels
  for (i in seq_along(x)) {
    text(x_lab_dem[i], y_lab_dem[i], lab_dem[i],
         cex = label_cex, adj = c(0.5, 0.5), col = "black")
  }

  # Draw orange labels
  for (i in seq_along(x)) {
    text(x_lab_env[i], y_lab_env[i], lab_env[i],
         cex = label_cex, adj = c(0.5, 0.5), col = "black")
  }

  # Panel label
  mtext("b)", side = 3, line = 0.5, adj = 0, font = 2, cex = 1.4)

  # ---- Legend: 2 x 2 ---------------------------------------------------------
  leg <- legend(
    x      = 10^mean(par("usr")[1:2]),
    y      = pb$y_below_axis(4.0),
    xjust  = 0.5,
    yjust  = 1,
    bty    = "n",
    xpd    = TRUE,
    cex    = 0.82,
    ncol   = 2,
    x.intersp = 0.9,
    y.intersp = 1.1,
    seg.len   = 2.2,
    pt.cex    = c(1.0, 1.1, NA, NA),
    merge     = TRUE,
    legend = c("Demographic stochasticity",
               "+ environmental stochasticity",
               "Branching-process predictions",
               "Error bars: exact binomial 95% CI"),
    pch    = c(19, 23, NA, NA),
    pt.bg  = c(NA, gold, NA, NA),
    lty    = c(1, 0, 2, 0),
    lwd    = c(1.2, 1.0, 1.5, 1.0),
    col    = c("black", gold_dark, "black", "black")
  )

  # Add a hand-drawn error-bar symbol for the 4th legend entry
  text_x <- 10^leg$text$x[4]  # legend() returns log10 x on log axis
  x_in   <- grconvertX(text_x, "user", "inches") - 1.45 * par("cin")[1] * par("cex")
  bar_x  <- grconvertX(x_in, "inches", "user")
  half   <- 0.038 * diff(par("usr")[3:4]) / par("pin")[2]

  arrows(bar_x, leg$text$y[4] - half,
         bar_x, leg$text$y[4] + half,
         angle = 90, code = 3, length = 0.035, xpd = TRUE)
}

# =============================================================================
# DRAW THE FULL FIGURE
# =============================================================================
draw_figure <- function() {
  old <- par(mfrow = c(1, 2))
  on.exit(par(old))

  with(pa, plot_panel_a(det, sto, initial_adults, simulation_length,
                        det_cols, sto_cols))

  plot_panel_b_environmental(ext, env_ext, th, simulation_length = e$simulation_length)
}

figure_width  <- 2 * pa$panel_size
figure_height <- pa$panel_size

# Full two-panel PDF
pdf(file.path(figure_dir, "figure_part1_environmental.pdf"),
    width = figure_width, height = figure_height)
draw_figure()
invisible(dev.off())

# Full two-panel PNG
png(file.path(figure_dir, "figure_part1_environmental.png"),
    width = figure_width, height = figure_height,
    units = "in", res = 300)
draw_figure()
invisible(dev.off())

# Standalone panel b
pdf(file.path(figure_dir, "panel_b_environmental.pdf"),
    width = pb$panel_size, height = pb$panel_size)
plot_panel_b_environmental(ext, env_ext, th, simulation_length = e$simulation_length)
invisible(dev.off())

cat("Saved figure_part1_environmental.pdf, figure_part1_environmental.png, and panel_b_environmental.pdf\n")