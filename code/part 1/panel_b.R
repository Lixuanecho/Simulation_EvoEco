# =============================================================================
# panel_b.R  --  Figure panel b (run locally, after the HPC runs)
#
# Probability that a stochastic run is extinct by time step 120 (proportion of
# runs with total population size 0 at t = 120) against the initial number of
# adults (3, 10, 30, 100). 800 runs per point (20 sub-jobs x 40 runs).
# Error bars = exact binomial 95% confidence intervals (from binom.test in
# panel_b_extinction.R). Each point is labelled with its percentage and count,
# e.g. 40.6% (325/800), at a spot where the label covers no line.
# Same layout as panel a, so the two panels match side by side.
#
# Usage: run from the project root (the Simulation_EvoEco folder)
#   Rscript "code/part 1/panel_b.R"        (terminal), or
#   source("code/part 1/panel_b.R")        (R/RStudio, working dir = project root)
# Input:  results/part 1/panel_b_extinction.csv, made by panel_b_extinction.R
#         from the 20 demographic_cluster_*.rda files (rebuilt here if it is
#         missing or older than any of those files, e.g. after a new HPC run)
# Output: results/part 1 figures/panel_b.pdf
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
root       <- find_project_root(file.path("code", "part 1", "panel_b.R"))
code_dir   <- file.path(root, "code", "part 1")
data_dir   <- file.path(root, "results", "part 1")           # numerical results
raw_dir    <- file.path(data_dir, "raw")                     # HPC .rda files
figure_dir <- file.path(root, "results", "part 1 figures")   # figures
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Settings ---------------------------------------------------------------
simulation_length <- 120   # time steps per run (set in demographic_cluster.R)

# ---- Data -------------------------------------------------------------------
# Build the summary table from the .rda files first if it is missing, or if any
# .rda file is newer than it (e.g. new results copied back from the cluster), so
# the figure never shows an out-of-date table. It runs in its own environment
# because panel_b_extinction.R starts with rm(list = ls()), which would
# otherwise delete the paths defined above.
extinction_csv <- file.path(data_dir, "panel_b_extinction.csv")
cluster_files  <- list.files(raw_dir, pattern = "^demographic_cluster_[0-9]+\\.rda$",
                             full.names = TRUE)
if (length(cluster_files) == 0)
  warning("No demographic_cluster_*.rda files in ", raw_dir,
          ": panel_b_extinction.csv cannot be checked or rebuilt")
if (!file.exists(extinction_csv) ||
    any(file.mtime(cluster_files) > file.mtime(extinction_csv))) {
  source(file.path(code_dir, "panel_b_extinction.R"), local = new.env())
}
ext <- read.csv(extinction_csv)
ext <- ext[order(ext$initial_adults), ]

cat("Extinction by t =", simulation_length, "(exact binomial 95% CI):\n")
print(ext, digits = 3, row.names = FALSE)

# ---- Plotting ---------------------------------------------------------------
# Same layout as panel a, so the two panels match side by side: 5 x 5 in,
# bold axis titles, horizontal tick labels, L-shaped frame, panel label "b)"
# just above the top-left corner of the plot (its left edge on the y axis), and
# the legend in the bottom margin.
panel_size <- 5                                          # width = height (in)
panel_par  <- list(mar = c(8, 4.5, 2.5, 1.5), las = 1, font.lab = 2)
legend_top <- 4.55   # top of the legend box, in margin lines below the x axis

# User y coordinate 'lines' margin lines below the x axis (works on a log axis)
y_below_axis <- function(lines) {
  usr <- par("usr")
  y   <- usr[3] - lines * par("csi") * diff(usr[3:4]) / par("pin")[2]
  if (par("ylog")) 10^y else y
}

# Finds a free spot for each value label: one where it covers no line, error
# bar, point, axis or other label. The lowest points are placed first, because
# they have the least room. For each point three spots are tried - above its
# error bar, right of it and left of it - and each round moves them a little
# further out (up for the first two, down for the left one, as the curve falls
# from left to right) until one of them is free. Distances are in inches, so the
# log x axis needs no special treatment. Returns the label centres (user units).
place_labels <- function(x, y, ci_low, ci_high, labels) {
  X  <- grconvertX(x, "user", "inches")
  Y  <- grconvertY(y, "user", "inches")
  LO <- grconvertY(ci_low, "user", "inches")
  HI <- grconvertY(ci_high, "user", "inches")
  n   <- length(x)
  dot <- 0.07   # radius of a point (pch = 19), with a small margin
  cap <- 0.05   # half-width of an error-bar cap (arrows(length = 0.05))
  gap <- 0.06   # distance between a label and its point or error bar
  pad <- 0.06   # free space kept around the text (also covers the brackets)
  hw  <- strwidth(labels, "inches") / 2 + pad     # half-width of each label box
  hh  <- strheight(labels, "inches") / 2 + pad    # half-height

  # Everything to keep clear of, as segments (x0, y0, x1, y1): the lines joining
  # the points, the error bars and their caps, and a cross over each point. Each
  # segment is turned into points 0.01 in apart; a box is free if none of these
  # points lies inside it.
  seg <- rbind(cbind(X[-n], Y[-n], X[-1], Y[-1]),
               cbind(X, LO, X, HI),
               cbind(X - cap, LO, X + cap, LO), cbind(X - cap, HI, X + cap, HI),
               cbind(X - dot, Y, X + dot, Y), cbind(X, Y - dot, X, Y + dot))
  obstacles <- do.call(rbind, lapply(seq_len(nrow(seg)), function(k) {
    len <- sqrt((seg[k, 3] - seg[k, 1])^2 + (seg[k, 4] - seg[k, 2])^2)
    t   <- seq(0, 1, length.out = ceiling(len / 0.01) + 2)
    cbind(seg[k, 1] + t * (seg[k, 3] - seg[k, 1]), seg[k, 2] + t * (seg[k, 4] - seg[k, 2]))
  }))
  plot_x <- grconvertX(0:1, "npc", "inches")    # the plot region, inside the axes
  plot_y <- grconvertY(0:1, "npc", "inches")

  is_free <- function(cx, cy, i, used) {
    b <- c(cx - hw[i], cy - hh[i], cx + hw[i], cy + hh[i])    # x0, y0, x1, y1
    b[1] > plot_x[1] && b[3] < plot_x[2] && b[2] > plot_y[1] && b[4] < plot_y[2] &&
      !any(obstacles[, 1] > b[1] & obstacles[, 1] < b[3] &
           obstacles[, 2] > b[2] & obstacles[, 2] < b[4]) &&
      !any(used[, 1] < b[3] & used[, 3] > b[1] & used[, 2] < b[4] & used[, 4] > b[2])
  }

  centre <- matrix(NA_real_, n, 2)                # label centres (inches)
  side   <- character(n)                          # which spot each label got
  box_of <- function(i) c(centre[i, ] - c(hw[i], hh[i]), centre[i, ] + c(hw[i], hh[i]))
  boxes  <- function(skip) {                      # boxes of the other placed labels
    placed <- setdiff(which(!is.na(centre[, 1])), skip)
    matrix(as.numeric(unlist(lapply(placed, box_of))), ncol = 4, byrow = TRUE)
  }
  for (i in order(y)) {
    for (step in seq(0, 1, by = 0.02)) {          # inches
      tries <- rbind(above = c(X[i], HI[i] + gap + hh[i] + step),
                     right = c(X[i] + dot + gap + hw[i], Y[i] + step),
                     left  = c(X[i] - dot - gap - hw[i], Y[i] - step))
      ok <- which(mapply(is_free, tries[, 1], tries[, 2], MoreArgs = list(i = i, used = boxes(i))))
      if (length(ok) > 0) {
        centre[i, ] <- tries[ok[1], ]
        side[i]     <- rownames(tries)[ok[1]]
        break
      }
    }
    if (is.na(centre[i, 1])) {
      warning("No free spot for the label of point ", i, "; it may cover a line")
      centre[i, ] <- tries["above", ]
      side[i]     <- "above"
    }
  }
  # Labels above points at about the same height look tidier on one level, so
  # a lower one is raised to the level of the highest, if that spot is free.
  for (i in which(side == "above")) {
    same <- which(side == "above" & abs(Y - Y[i]) < 2 * hh[i])
    top  <- max(centre[same, 2])
    if (top > centre[i, 2] && is_free(centre[i, 1], top, i, boxes(i))) centre[i, 2] <- top
  }
  list(x = grconvertX(centre[, 1], "inches", "user"),
       y = grconvertY(centre[, 2], "inches", "user"))
}

plot_panel_b <- function(ext, simulation_length, panel_label = "b)") {
  x  <- ext$initial_adults
  p  <- ext$p_extinct
  lo <- ext$ci_low
  hi <- ext$ci_high

  old_par <- par(panel_par)
  on.exit(par(old_par))

  # type = "b": points joined by lines that stop just short of each point
  plot(x, p, log = "x", type = "b", pch = 19,
       xlim = c(min(x) / 1.2, max(x) * 2),     # room on the right for the labels
       ylim = c(-0.02, 1.1 * max(hi)),
       xaxt = "n", bty = "l",
       xlab = "Initial adult population size (log scale)",
       ylab = paste("Probability of extinction by time step", simulation_length))
  axis(1, at = x)

  # error bars: exact binomial 95% confidence intervals
  arrows(x, lo, x, hi, angle = 90, code = 3, length = 0.05)

  # value labels: percentage over count, e.g. "40.6%" over "(325/800)"
  lab <- sprintf("%.1f%%\n(%d/%d)", 100 * p, ext$n_extinct, ext$n_runs)
  pos <- place_labels(x, p, lo, hi, lab)
  text(pos$x, pos$y, lab, adj = c(0.5, 0.5))

  mtext(panel_label, side = 3, line = 0.5, adj = 0, font = 2, cex = 1.4)   # left edge on the y axis

  # Legend. legend() has no error-bar symbol, so it is drawn by hand where the
  # pch symbol would go: 1 character width left of the text (x.intersp = 1).
  leg <- legend(10^mean(par("usr")[1:2]), y_below_axis(legend_top),
                xjust = 0.5, yjust = 1, bty = "n", xpd = TRUE, pch = c(19, NA),
                legend = c("Extinction probability", "Error bars: exact binomial 95% CI"))
  text_x <- 10^leg$text$x[2]   # on a log axis legend() returns log10 coordinates
  x_in   <- grconvertX(text_x, "user", "inches") - par("cin")[1] * par("cex")
  bar_x  <- grconvertX(x_in, "inches", "user")
  half   <- 0.045 * diff(par("usr")[3:4]) / par("pin")[2]  # 0.045 in, as y units
  arrows(bar_x, leg$text$y[2] - half, bar_x, leg$text$y[2] + half,
         angle = 90, code = 3, length = 0.04, xpd = TRUE)
}

pdf(file.path(figure_dir, "panel_b.pdf"), width = panel_size, height = panel_size)
plot_panel_b(ext, simulation_length)
invisible(dev.off())

cat("Saved panel_b.pdf in", figure_dir, "\n")
