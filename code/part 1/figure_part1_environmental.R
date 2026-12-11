# Extended Part 1 figure -- revision 4: larger, row-aligned 2 x 2 legend.
# Keeps the original Panel a data and plotting function, and Panel b data and curves.
# Run from project root after run_environmental_part1.R.
# Does NOT source whole plotting scripts (they would regenerate original outputs).
code_dir <- file.path("code", "part 1")
data_dir <- file.path("results", "part 1")
figure_dir <- file.path("results", "part 1 figures")
stopifnot(file.exists(file.path(code_dir, "panel_a.R")),
          file.exists(file.path(code_dir, "panel_b.R")))
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

# Load only named plotting definitions/settings from the unchanged originals.
load_plot_definitions <- function(path, wanted) {
  env <- new.env(parent = globalenv())
  found <- character()
  for (expr in parse(path)) {
    if (is.call(expr) && length(expr) == 3L &&
        as.character(expr[[1]])[1] %in% c("<-", "=") && is.symbol(expr[[2]])) {
      nm <- as.character(expr[[2]])
      if (nm %in% wanted) { eval(expr, env); found <- c(found, nm) }
    }
  }
  if (!all(wanted %in% found)) stop("Missing original plotting definitions: ",
                                  paste(setdiff(wanted, found), collapse = ", "))
  env
}
pa <- load_plot_definitions(file.path(code_dir, "panel_a.R"),
  c("panel_size", "panel_par", "legend_top", "y_below_axis", "draw_stochastic_run",
    "plot_panel_a", "det_cols", "sto_cols"))
pb <- load_plot_definitions(file.path(code_dir, "panel_b.R"),
  c("panel_size", "panel_par", "legend_top", "y_below_axis"))
a_path <- file.path(data_dir, "panel_a_data.rda")
b_path <- file.path(data_dir, "panel_b_extinction.csv")
e_path <- file.path(data_dir, "environmental", "environmental_results.rda")
if (!file.exists(a_path)) stop('Run the original panel_a.R first to create panel_a_data.rda')
if (!file.exists(b_path)) stop('Run the original panel_b_extinction.R first to create panel_b_extinction.csv')
if (!file.exists(e_path)) stop('Run run_environmental_part1.R first')
load(a_path, envir = pa)
raw <- list.files(file.path(data_dir, "raw"), pattern = "^demographic_cluster_[0-9]+\\.rda$", full.names = TRUE)
if (any(file.mtime(raw) > file.mtime(b_path))) warning("Original demographic CSV is older than raw results; refresh it separately if intended.")
ext <- read.csv(b_path)
ext <- ext[order(ext$initial_adults), ]
e <- new.env(); load(e_path, envir = e)
env_ext <- e$extinction_environmental
env_ext <- env_ext[order(env_ext$initial_adults), ]
th <- e$theory
stopifnot(identical(as.numeric(ext$initial_adults), c(3, 10, 30, 100)),
          identical(as.numeric(env_ext$initial_adults), c(3, 10, 30, 100)),
          all(ext$n_runs == 800), all(env_ext$n_runs == 800), e$simulation_length == 120)

# ---- Fixed, point-relative label positions ----------------------------------
# All placement distances are physical inches, not log-x units. Each label
# consists of two centred lines. No search, realignment or distant fallback.
draw_point_labels <- function(ext, env_ext, gold_dark, label_cex = 0.68) {
  dat <- rbind(ext[, c("initial_adults", "p_extinct", "ci_low", "ci_high",
                       "n_extinct", "n_runs")],
               env_ext[, c("initial_adults", "p_extinct", "ci_low", "ci_high",
                           "n_extinct", "n_runs")])
  # Row order: demographic 3,10,30,100; environmental 3,10,30,100.
  side <- c("right", "left", "below", "below",
            "right", "right", "right", "above")
  ink <- c(rep("black", 4), rep(gold_dark, 4))
  line1 <- sprintf("%.1f%%", 100 * dat$p_extinct)
  line2 <- sprintf("(%d/%d)", dat$n_extinct, dat$n_runs)
  X <- grconvertX(dat$initial_adults, "user", "inches")
  Ylo <- grconvertY(dat$ci_low, "user", "inches")
  Yhi <- grconvertY(dat$ci_high, "user", "inches")
  half_w <- pmax(strwidth(line1, "inches", cex = label_cex),
                 strwidth(line2, "inches", cex = label_cex)) / 2
  # Space between line centres and the half-height of the full label.
  line_sep <- 0.112
  half_h <- line_sep / 2 + max(strheight(c(line1, line2), "inches",
                                       cex = label_cex)) / 2
  gap_x <- 0.105
  gap_y <- 0.045
  cx <- X; cy <- Yhi
  for (i in seq_len(nrow(dat))) {
    if (side[i] == "right") {
      cx[i] <- X[i] + gap_x + half_w[i]
      cy[i] <- Yhi[i] + 0.025
    } else if (side[i] == "left") {
      cx[i] <- X[i] - gap_x - half_w[i]
      cy[i] <- Ylo[i] - 0.015
    } else if (side[i] == "below") {
      cy[i] <- Ylo[i] - gap_y - half_h
    } else if (side[i] == "above") {
      cy[i] <- Yhi[i] + gap_y + half_h
    }
  }
  # Verify label boxes stay inside the plotting rectangle and do not overlap.
  bx <- cbind(cx - half_w, cy - half_h, cx + half_w, cy + half_h)
  px <- grconvertX(c(0, 1), "npc", "inches")
  py <- grconvertY(c(0, 1), "npc", "inches")
  outside <- which(bx[, 1] < px[1] | bx[, 3] > px[2] |
                   bx[, 2] < py[1] | bx[, 4] > py[2])
  if (length(outside)) warning("Label outside plot: ", paste(outside, collapse = ", "))
  for (i in seq_len(nrow(dat) - 1L)) {
    for (j in seq.int(i + 1L, nrow(dat))) {
      if (bx[i, 1] < bx[j, 3] && bx[i, 3] > bx[j, 1] &&
          bx[i, 2] < bx[j, 4] && bx[i, 4] > bx[j, 2]) {
        warning("Label boxes overlap: ", i, " and ", j)
      }
    }
  }
  # Two text calls with vector inputs draw exactly 8 percentage/count pairs.
  text(grconvertX(cx, "inches", "user"),
       grconvertY(cy + line_sep / 2, "inches", "user"),
       labels = line1, cex = label_cex, col = ink, adj = c(0.5, 0.5))
  text(grconvertX(cx, "inches", "user"),
       grconvertY(cy - line_sep / 2, "inches", "user"),
       labels = line2, cex = label_cex, col = ink, adj = c(0.5, 0.5))
  invisible(bx)
}

# ---- Fixed 2 x 2 legend -----------------------------------------------------
# Row 1: demographic series | environmental series
# Row 2: theory lines       | exact binomial confidence intervals
# Draw manually in physical inches; legend(plot = FALSE) measures Panel a row geometry only.
draw_legend_2x2 <- function(gold, gold_dark, legend_cex = 0.85) {
  txt <- c("Demographic stochasticity", "+ environmental stochasticity",
           "Branching-process predictions", "Error bars: exact binomial 95% CI")
  fig_x <- grconvertX(c(0, 1), "nfc", "inches")
  symbol_w <- 0.27; text_gap <- 0.055; col_gap <- 0.17
  # Fit the two columns inside their own 5-inch figure, including margins.
  repeat {
    tw <- strwidth(txt, "inches", cex = legend_cex)
    col_w <- c(max(tw[c(1, 3)]), max(tw[c(2, 4)])) + symbol_w + text_gap
    total_w <- sum(col_w) + col_gap
    if (total_w <= diff(fig_x) - 0.20 || legend_cex <= 0.55) break
    legend_cex <- legend_cex - 0.025
  }
  x0 <- mean(fig_x) - total_w / 2
  sx <- c(x0, x0 + col_w[1] + col_gap)
  # Match the actual row centres of Panel a's original base-R legend.
  # Both panels have the same bottom margin and height. Ask legend() for
  # the original row geometry on the current device without drawing it.
  ref <- legend(10^mean(par("usr")[1:2]),
                pb$y_below_axis(pa$legend_top),
                xjust = 0.5, yjust = 1, bty = "n", xpd = TRUE,
                legend = c("Deterministic", paste0("Stochastic (",
                           ncol(pa$sto[[1]]), " runs each)")),
                col = "black", lty = c(1, 2), lwd = c(3, 1),
                cex = 1, plot = FALSE)
  sy <- grconvertY(ref$text$y[1:2], "user", "inches")
  ux <- function(z) grconvertX(z, "inches", "user")
  uy <- function(z) grconvertY(z, "inches", "user")
  seg <- function(x1, y1, x2, y2, ...) {
    segments(ux(x1), uy(y1), ux(x2), uy(y2), xpd = NA, ...)
  }
  # Row 1, col 1: black solid line + circular point.
  seg(sx[1], sy[1], sx[1] + symbol_w, sy[1], col = "black", lwd = 1)
  points(ux(sx[1] + symbol_w / 2), uy(sy[1]), pch = 19,
         cex = 0.75, col = "black", xpd = NA)
  # Row 1, col 2: gold diamond.
  points(ux(sx[2] + symbol_w / 2), uy(sy[1]), pch = 23,
         cex = 0.88, bg = gold, col = gold_dark, xpd = NA)
  # Row 2, col 1: both dashed theoretical curves.
  seg(sx[1], sy[2] + 0.027, sx[1] + symbol_w, sy[2] + 0.027,
      col = "black", lty = 2, lwd = 1.2)
  seg(sx[1], sy[2] - 0.027, sx[1] + symbol_w, sy[2] - 0.027,
      col = gold, lty = 2, lwd = 1.5)
  # Row 2, col 2: actual error-bar glyph, not a text character.
  mid <- sx[2] + symbol_w / 2
  seg(mid, sy[2] - 0.043, mid, sy[2] + 0.043, col = "black")
  seg(mid - 0.040, sy[2] - 0.043, mid + 0.040, sy[2] - 0.043, col = "black")
  seg(mid - 0.040, sy[2] + 0.043, mid + 0.040, sy[2] + 0.043, col = "black")
  text(ux(rep(sx, 2) + symbol_w + text_gap),
       uy(rep(sy, each = 2)), labels = txt, adj = c(0, 0.5),
       cex = legend_cex, col = "black", xpd = NA)
}

# ---- Panel b ----------------------------------------------------------------
plot_panel_b_environmental <- function(ext, env_ext, th, simulation_length = 120) {
  old_par <- par(pb$panel_par); on.exit(par(old_par))
  x <- ext$initial_adults; p <- ext$p_extinct
  lo <- ext$ci_low; hi <- ext$ci_high
  gold <- "#D99A00"; gold_dark <- "#956600"
  # Extra negative-axis space is solely for the two near-zero black labels.
  # Negative values are not probabilities and are not labelled as ticks.
  top <- min(1, 1.1 * max(hi, env_ext$ci_high))
  plot(x, p, log = "x", type = "n", xlim = c(min(x)/1.2, max(x)*2),
       ylim = c(-0.085, top), xaxt = "n", yaxt = "n", bty = "l",
       xlab = "Initial adult population size (log scale)",
       ylab = paste("Probability of extinction by time step", simulation_length))
  axis(1, at = x)
  axis(2, at = seq(0, 1, by = 0.2)[seq(0, 1, by = 0.2) <= top], las = 1)
  # Same theory, original black observations/line and environmental data.
  lines(th$initial_adults, th$demographic, lty = 2, col = "black", lwd = 1.2)
  lines(th$initial_adults, th$environmental, lty = 2, col = gold, lwd = 1.8)
  lines(x, p, type = "b", pch = 19)
  arrows(x, lo, x, hi, angle = 90, code = 3, length = 0.05)
  arrows(x, env_ext$ci_low, x, env_ext$ci_high, angle = 90, code = 3,
         length = 0.05, col = gold_dark)
  points(x, env_ext$p_extinct, pch = 23, bg = gold, col = gold_dark, cex = 1.15)
  draw_point_labels(ext, env_ext, gold_dark, label_cex = 0.68)
  mtext("b)", side = 3, line = 0.5, adj = 0, font = 2, cex = 1.4)
  draw_legend_2x2(gold, gold_dark)
}

# ---- Output: original Panel a untouched -------------------------------------
draw_figure <- function() {
  old <- par(mfrow = c(1, 2)); on.exit(par(old))
  with(pa, plot_panel_a(det, sto, initial_adults, simulation_length, det_cols, sto_cols))
  plot_panel_b_environmental(ext, env_ext, th, e$simulation_length)
}
width <- 2 * pa$panel_size; height <- pa$panel_size
pdf(file.path(figure_dir, "figure_part1_environmental.pdf"), width = width, height = height)
tryCatch(draw_figure(), finally = dev.off())
png(file.path(figure_dir, "figure_part1_environmental.png"), width = width, height = height,
    units = "in", res = 300)
tryCatch(draw_figure(), finally = dev.off())
pdf(file.path(figure_dir, "panel_b_environmental.pdf"), width = pb$panel_size, height = pb$panel_size)
tryCatch(plot_panel_b_environmental(ext, env_ext, th, e$simulation_length), finally = dev.off())
cat("[FIGURE REVISION 4] 8 point labels; larger 2 x 2 legend aligned with Panel a.\n")
cat("Saved figure_part1_environmental.pdf, figure_part1_environmental.png, and panel_b_environmental.pdf\n")
