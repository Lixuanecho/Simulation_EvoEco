# ==============================================================================
#  Part 3: the results figure (six panels) from the summary file
# ------------------------------------------------------------------------------
#  Run from the project root:   Rscript "code/part 3/part3_figure.R"
#  Input:   results/part 3/part3_summary.rda        (from part3_summarise.R)
#  Output:  results/part 3 figures/part3_results_figure.pdf  (and .png, 600 dpi)
#
#  The PDF is drawn at its printed size (16 cm wide, the text width of an A4
#  page with 2.5 cm margins), so the font sizes in the file are the font sizes
#  on paper: axis text 9 pt, legends 8 pt, the smallest notes 7.5 pt.
#  Insert it at 100% width; do not scale it.
#
#  Layout: one row per experiment, in the order they were run, so the figure
#  reads top to bottom as the path of discovery.
#    left  = richness through time       (a) Exp 1   (c) Exp 2   (e) Exp 3
#    right = the summary that answered   (b) Exp 1   (d) Exp 2   (f) Exp 3
#            the question and set up the next experiment
# ==============================================================================

source(file.path("code", "part 3", "part3_model.R"))


## ---- Drawing helpers -----------------------------------------------------------

# Generation 0 (just after habitat loss) is drawn at 0.5 on the log time axis.
time_x <- function(g) ifelse(g == 0, 0.5, g)

# Log time axis with a "0" slot, minor ticks and a break mark between 0 and 1.
time_axis <- function() {
  axis(1, at = c(0.5, 1, 10, 100, 1000, 10000),
       labels = expression(0, 1, 10, 10^2, 10^3, 10^4))
  axis(1, at = c(2:9, 2:9 * 10, 2:9 * 100, 2:9 * 1000), labels = FALSE, tcl = -0.15)
  text(0.71, par("usr")[3], "//", xpd = NA, cex = 0.9)
}

# 95% confidence band of the mean (mean +/- 1.96 standard errors).
band <- function(x, mean, se, col) {
  polygon(c(x, rev(x)), c(mean - 1.96 * se, rev(mean + 1.96 * se)),
          col = adjustcolor(col, alpha.f = 0.25), border = NA)
}

# Bold panel letter in the margin, short title over the panel.
panel_title <- function(letter, title) {
  mtext(letter, side = 3, line = 0.4, adj = -0.25, font = 2, cex = 1.25)
  mtext(title, side = 3, line = 0.4, adj = 0, cex = 0.95)
}

# Heading strip above each row: experiment colour tag, name, and (grey, right)
# the setting it passed on to the next experiment.
row_heading <- function(title, col, note = NULL) {
  par(mar = c(0, 0, 0, 0))
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
  rect(0.004, 0.28, 0.014, 0.78, col = col, border = NA)
  text(0.024, 0.53, title, adj = c(0, 0.5), font = 2, cex = 1.05)
  if (!is.null(note)) text(0.996, 0.53, note, adj = c(1, 0.5), cex = 0.9, col = "grey30")
  segments(0.004, 0.06, 0.996, 0.06, col = "grey80", lwd = 0.8)
}

# "theta0 = v" with even spacing round the equals sign.
theta_eq <- function(v) bquote(theta[0] ~ "=" ~ .(v))

# Single-hue ordinal ramps (light -> dark), checked for colour-blind safety and
# contrast against white: blues = individuals left (Exp 1), oranges = number of
# fragments (Exp 2, also used in f), greens = dispersal (Exp 3).
blues   <- c("#6BAED6", "#4292C6", "#2171B5", "#08519C", "#08306B")
oranges <- c("#FD8D3C", "#F16913", "#D94801", "#A63603", "#7F2704")
greens  <- c("#5DB86A", "#2E9A4F", "#0F7337", "#00441B")
exp_col <- c(blues[4], oranges[3], greens[3])   # one tag colour per experiment

# Colour for k fragments: black for the single block, oranges from k = 5 to 100.
col_k <- function(k) {
  ramp <- colorRampPalette(oranges)(101)
  pos  <- pmin(pmax(round(100 * log(k / 5) / log(20)), 0), 100) + 1
  ifelse(k == 1, "#000000", ramp[pos])
}


## ---- The figure -----------------------------------------------------------------
plot_part3 <- function(res, file, width = 6.3, height = 7.9) {
  dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
  # PDF for LaTeX or print; a .png file name gives a 600 dpi image for Word
  if (grepl("\\.png$", file)) {
    png(file, width = width, height = height, units = "in", res = 600, pointsize = 9)
  } else {
    pdf(file, width = width, height = height, pointsize = 9)
  }
  on.exit(dev.off())
  # Rows: heading strip, then two panels; three times (one per experiment)
  layout(matrix(c(1, 1, 2, 3, 4, 4, 5, 6, 7, 7, 8, 9), ncol = 2, byrow = TRUE),
         heights = rep(c(0.12, 1), 3))
  par(las = 1, bty = "l", tcl = -0.3, mgp = c(2.15, 0.5, 0), cex = 1)  # cex = 1 undoes
  panel_mar <- c(3.3, 3.9, 1.7, 0.9)                                 # layout's shrinking

  e1 <- res$exp1; e2 <- res$exp2; e3 <- res$exp3
  J_levels <- sort(unique(e1$scenarios$J))
  col_J <- colorRampPalette(blues)(length(J_levels))
  xlab_t <- "Generations since habitat loss"
  J_next <- e2$scenarios$J[1]                    # remnant size carried into Exp 2
  k_next <- sort(unique(e3$scenarios$k))         # fragment numbers carried into Exp 3

  # ================= Row 1: Experiment 1, habitat amount ========================
  row_heading("Experiment 1: habitat amount", exp_col[1],
              bquote(J ~ "=" ~ .(J_next) %->% "Experiment 2"))

  # ---- (a) richness through time in one remnant of J individuals ----------------
  par(mar = panel_mar)
  rows <- which(e1$scenarios$theta0 == min(e1$scenarios$theta0))
  x <- time_x(e1$gens)
  plot(NA, xlim = c(0.5, 1e4), ylim = c(0, 1.32 * max(e1$mean[rows, , "gamma"])),
       log = "x", xaxt = "n", xlab = xlab_t, ylab = "Species richness", yaxs = "i")
  time_axis()
  for (i in rows) {
    col <- col_J[match(e1$scenarios$J[i], J_levels)]
    band(x, e1$mean[i, , "gamma"], e1$se[i, , "gamma"], col)
    lines(x, e1$mean[i, , "gamma"], col = col, lwd = 1.6)
    lines(x, res$theory$exp1_gamma[i, ], col = "black", lty = 2, lwd = 0.7)
  }
  legend("topright", legend = c(paste("J =", formatC(J_levels, big.mark = ",", format = "d")),
                                "Coalescent"),
         col = c(col_J, "black"), lwd = c(rep(1.6, length(J_levels)), 0.7),
         lty = c(rep(1, length(J_levels)), 2), bty = "n", cex = 0.9, ncol = 2,
         title = "Individuals left", title.adj = 0, x.intersp = 0.6, inset = c(0, -0.02))
  panel_title("a", bquote("One remnant (" * theta[0] ~ "=" ~ .(min(e1$scenarios$theta0)) * ")"))

  # ---- (b) half-life against J / theta0 ------------------------------------------
  par(mar = panel_mar)
  sc <- e1$scenarios; hl <- e1$half_life
  ratio <- sc$J / sc$theta0
  xr <- range(ratio) * c(0.6, 1.6)
  plot(NA, xlim = xr, ylim = range(hl[, c("gamma_lo", "gamma_hi")]) * c(0.6, 1.8),
       log = "xy", xlab = expression("Remnant size / pre-loss diversity, " * J / theta[0]),
       ylab = "Richness half-life (generations)")
  xx <- 10^seq(log10(xr[1]), log10(xr[2]), length.out = 100)
  lines(xx, 2 * sqrt(xx), col = "grey45", lwd = 1.2)
  segments(ratio, hl[, "gamma_lo"], ratio, hl[, "gamma_hi"], col = "grey30")
  points(ratio, hl[, "gamma"], pch = ifelse(sc$theta0 == min(sc$theta0), 21, 24),
         bg = col_J[match(sc$J, J_levels)], col = "black", cex = 1.3)
  legend("topleft", legend = c(as.expression(lapply(sort(unique(sc$theta0)), theta_eq)),
                               expression("Theory, " * 2 * sqrt(J / theta[0]))),
         pch = c(21, 24, NA), pt.bg = "grey85", pt.cex = 1.2, lty = c(NA, NA, 1),
         col = c("black", "black", "grey45"), lwd = 1.2, bty = "n", cex = 0.9)
  panel_title("b", expression("Half-life" %prop% sqrt(J / theta[0])))

  # ================= Row 2: Experiment 2, fragmentation per se ==================
  row_heading("Experiment 2: fragmentation per se", exp_col[2],
              bquote(k ~ "=" ~ .(paste(k_next, collapse = " and ")) %->% "Experiment 3"))

  # ---- (c) the same J individuals split into k fragments --------------------------
  par(mar = panel_mar)
  show_k <- intersect(c(1, 10, 100), e2$scenarios$k)
  x <- time_x(e2$gens)
  plot(NA, xlim = c(0.5, 1e4), ylim = c(0, 1.18 * max(e2$mean[, , "gamma"])),
       log = "x", xaxt = "n", xlab = xlab_t, ylab = "Species richness", yaxs = "i")
  time_axis()
  for (k in show_k) {
    i <- which(e2$scenarios$k == k)
    band(x, e2$mean[i, , "gamma"], e2$se[i, , "gamma"], col_k(k))
    lines(x, e2$mean[i, , "gamma"], col = col_k(k), lwd = 1.6)
    if (k > 1) lines(x, e2$mean[i, , "alpha"], col = col_k(k), lwd = 1.1, lty = 2)
  }
  last <- length(e2$gens)                       # direct labels above the plateaus
  for (k in show_k) {
    i <- which(e2$scenarios$k == k)
    text(2000, e2$mean[i, last, "gamma"], paste("k =", k), pos = 3, cex = 0.9,
         col = "grey20", offset = 0.3)
  }
  legend("topright", legend = c("Whole landscape", "Per fragment"), col = "grey30",
         lwd = c(1.6, 1.1), lty = c(1, 2), bty = "n", cex = 0.9)
  panel_title("c", paste(J_next, "individuals in k fragments"))

  # ---- (d) half-lives against the number of fragments -----------------------------
  par(mar = panel_mar)
  k <- e2$scenarios$k; hl <- e2$half_life; th <- res$theory$exp2_half
  finite_max <- max(c(hl[, c("gamma", "gamma_hi", "alpha_hi")], th)[is.finite(
                    c(hl[, c("gamma", "gamma_hi", "alpha_hi")], th))])
  top <- finite_max * 3.2
  plot(NA, xlim = c(0.8, 1.3 * max(k)), ylim = c(1, top), log = "xy",
       xlab = "Number of fragments, k", ylab = "Richness half-life (generations)")
  k_star <- sqrt(e2$scenarios$theta0[1] * e2$scenarios$J[1])
  # threshold k* (dotted), stopped below the "never halves" label
  segments(k_star, 1, k_star, finite_max * 1.1, lty = 3, col = "grey45")
  text(k_star, 1.3, expression(k^"*" ~ "=" ~ sqrt(theta[0] * J)), pos = 2, cex = 0.85,
       col = "grey30", offset = 0.3)
  ok <- is.finite(th[, "gamma"])
  lines(k[ok], th[ok, "gamma"], col = "grey45", lwd = 1.2)           # theory lines
  lines(k, th[, "alpha"], col = "grey45", lwd = 1.2, lty = 2)
  for (metric in c("gamma", "alpha")) {
    ok <- is.finite(hl[, metric])
    hi <- pmin(hl[ok, paste0(metric, "_hi")], top)
    segments(k[ok], hl[ok, paste0(metric, "_lo")], k[ok], hi, col = "grey30")
    points(k[ok], hl[ok, metric], pch = if (metric == "gamma") 21 else 22,
           bg = if (metric == "gamma") "grey20" else "white", col = "black", cex = 1.3)
  }
  never <- !is.finite(hl[, "gamma"])
  if (any(never)) {
    arrows(k[never], finite_max * 1.15, k[never], top * 0.9, length = 0.05, lwd = 1.2)
    text(k[never], sqrt(finite_max * 1.15 * top * 0.9), "never\nhalves", pos = 2,
         cex = 0.85, offset = 0.3)
  }
  # Each entry shows the simulated points and the theory line drawn through them
  legend("topleft", legend = c("Whole landscape", "Per fragment"),
         pch = c(21, 22), pt.bg = c("grey20", "white"), pt.cex = 1.2, lty = c(1, 2),
         col = "grey30", lwd = 1.2, bty = "n", cex = 0.9, seg.len = 2.4)
  panel_title("d", "Half-life vs number of fragments")

  # ================= Row 3: Experiment 3, connectivity ===========================
  row_heading("Experiment 3: connectivity", exp_col[3])

  # ---- (e) dispersal between the largest number of fragments ---------------------
  par(mar = panel_mar)
  k_c <- max(e3$scenarios$k)
  Nf_c <- e3$scenarios$J[1] / k_c
  show_m <- intersect(c(0, 0.01, 0.1, 1), e3$scenarios$m)
  col_m <- colorRampPalette(greens)(length(show_m))
  x <- time_x(e3$gens)
  single <- which(e2$scenarios$k == 1)
  plot(NA, xlim = c(0.5, 1e4), ylim = c(0, 1.25 * max(e3$mean[, , "gamma"])),
       log = "x", xaxt = "n", xlab = xlab_t, ylab = "Landscape species richness",
       yaxs = "i")
  time_axis()
  lines(time_x(e2$gens), e2$mean[single, , "gamma"], col = "grey45", lwd = 1.2, lty = 2)
  for (j in seq_along(show_m)) {
    i <- which(e3$scenarios$k == k_c & e3$scenarios$m == show_m[j])
    band(x, e3$mean[i, , "gamma"], e3$se[i, , "gamma"], col_m[j])
    lines(x, e3$mean[i, , "gamma"], col = col_m[j], lwd = 1.6)
  }
  legend("topright", legend = c("None", signif(Nf_c * show_m[-1] / 2, 3), "Single block"),
         col = c(col_m, "grey45"), lwd = c(rep(1.6, length(show_m)), 1.2),
         lty = c(rep(1, length(show_m)), 2), bty = "n", cex = 0.9,
         title = "Immigrants per generation", title.adj = 0)
  panel_title("e", paste(k_c, "fragments of", Nf_c, "individuals"))

  # ---- (f) richness after 100 generations against dispersal ----------------------
  par(mar = panel_mar)
  ti <- which(e3$gens == 100)
  sc3 <- e3$scenarios
  immigrants <- (sc3$J / sc3$k) * sc3$m / 2   # per fragment per generation
  iso_x <- 1e-4                                # where "no dispersal" is drawn
  xpos <- ifelse(sc3$m == 0, iso_x, immigrants)
  ymax <- 1.65 * max(e3$mean[, ti, ] + 1.96 * e3$se[, ti, ])
  plot(NA, xlim = c(0.6 * iso_x, 60), ylim = c(0, ymax), log = "x", xaxt = "n",
       xlab = "Immigrants per fragment per generation",
       ylab = "Richness at generation 100", yaxs = "i")
  axis(1, at = c(iso_x, 1e-3, 1e-2, 1e-1, 1, 10),
       labels = expression(0, 10^-3, 10^-2, 0.1, 1, 10))
  text(10^mean(log10(c(iso_x, 5e-4))), par("usr")[3], "//", xpd = NA, cex = 0.9)
  abline(v = 1, lty = 3, col = "grey45")
  text(1, 0.62 * ymax, "1 migrant per\ngeneration", pos = 2, cex = 0.85, col = "grey30",
       offset = 0.25)
  for (kk in sort(unique(sc3$k))) {
    i <- which(sc3$k == kk)
    i <- i[order(xpos[i])]
    for (metric in c("gamma", "alpha")) {
      band(xpos[i], e3$mean[i, ti, metric], e3$se[i, ti, metric], col_k(kk))
      lines(xpos[i], e3$mean[i, ti, metric], col = col_k(kk), lwd = 1.5,
            lty = if (metric == "gamma") 1 else 2)
      points(xpos[i], e3$mean[i, ti, metric], col = col_k(kk), cex = 0.7,
             pch = if (metric == "gamma") 16 else 1)
    }
  }
  legend("topleft", legend = paste("k =", sort(unique(sc3$k))),
         col = col_k(sort(unique(sc3$k))), lwd = 1.5, bty = "n", cex = 0.9)
  legend("topright", legend = c("Landscape", "Per fragment"), col = "grey30",
         lwd = 1.5, lty = c(1, 2), bty = "n", cex = 0.9)
  panel_title("f", "Landscape vs fragment richness")

  invisible(file)
}


## ---- Run --------------------------------------------------------------------------
# (part3_local_test.R sets options(part3_figure.run = FALSE) to reuse plot_part3)
if (getOption("part3_figure.run", TRUE)) {
  load(file.path(part3_root, "results", "part 3", "part3_summary.rda"))  # part3_results
  out_file <- file.path(part3_root, "results", "part 3 figures", "part3_results_figure.pdf")
  plot_part3(part3_results, out_file)
  plot_part3(part3_results, sub("\\.pdf$", ".png", out_file))
  cat("Figure saved to", out_file, "(and a .png copy)\n")
}
