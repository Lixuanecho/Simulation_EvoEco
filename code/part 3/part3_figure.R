# ==============================================================================
#  Part 3: the results figure (six panels) from the summary file
# ------------------------------------------------------------------------------
#  Run from the project root:   Rscript "code/part 3/part3_figure.R"
#  Input:   results/part 3/part3_summary.rda        (from part3_summarise.R)
#  Output:  results/part 3 figures/part3_results_figure.pdf
#  Optional PNG (600 dpi): set PART3_EXPORT_PNG=true; requires pdftools.
#  PDF rendering uses only standard R graphics; no Cairo, Quartz or system fonts.
#  Compact 3-by-2 layout with internal legends and fixed physical margins.
#  Panel d includes a derived debt half-time from the mean trajectory and
#  the expected Ewens asymptote; no new simulations or bootstrap CIs are used.
# ==============================================================================

model_file <- file.path("code", "part 3", "part3_model.R")
if (!file.exists(model_file)) stop("Run this script from the repository root.")
source(model_file)


## ---- Drawing helpers -----------------------------------------------------------

# Standard PDF font mapping, supplied by grDevices (not an OS font lookup).
part3_font <- "Helvetica"

# Use plotmath for scientific notation rather than raw Unicode. This avoids
# missing glyphs in PDF devices. Normal text remains in Helvetica; mathematical
# symbols may use the device's symbol font.

# Draw a small axis-break symbol without adding a text label.
axis_break <- function(x) {
  u <- par("usr")
  dx <- diff(u[1:2]) * 0.025 / par("pin")[1]
  dy <- diff(u[3:4]) * 0.024 / par("pin")[2]
  centre <- if (par("xlog")) log10(x) else x
  from_x <- function(z) if (par("xlog")) 10^z else z
  from_y <- function(z) if (par("ylog")) 10^z else z
  for (shift in c(-dx, dx)) {
    segments(from_x(centre + shift - dx * 0.6), from_y(u[3] - dy),
             from_x(centre + shift + dx * 0.6), from_y(u[3] + dy),
             xpd = TRUE, lwd = 0.8, col = "#262626")
  }
}

# Generation 0 (just after habitat loss) is drawn at 0.5 on the log time axis.
time_x <- function(g) ifelse(g == 0, 0.5, g)

# Log time axis with a "0" slot, minor ticks and a break mark between 0 and 1.
# gap.axis = 0.25 keeps the adjacent "0" and "1" tick labels visible.
time_axis <- function() {
  axis(1, at = c(0.5, 1, 10, 100, 1000, 10000),
       labels = expression(0, 1, 10, 10^2, 10^3, 10^4), gap.axis = 0.25)
  axis(1, at = c(2:9, 2:9 * 10, 2:9 * 100, 2:9 * 1000), labels = FALSE, tcl = -0.15)
  axis_break(sqrt(0.5))
}

# 95% confidence band of the mean (mean +/- 1.96 standard errors).
band <- function(x, mean, se, col) {
  polygon(c(x, rev(x)), c(mean - 1.96 * se, rev(mean + 1.96 * se)),
          col = adjustcolor(col, alpha.f = 0.18), border = NA)
}

# Normalised coordinates inside a plotting rectangle. Works for log axes too.
plot_x <- function(x) {
  u <- par("usr"); z <- u[1] + x * (u[2] - u[1])
  if (par("xlog")) 10^z else z
}
plot_y <- function(y) {
  u <- par("usr"); z <- u[3] + y * (u[4] - u[3])
  if (par("ylog")) 10^z else z
}

# Separate panel letter and title, at identical physical heights across rows.
panel_title <- function(letter, title) {
  y <- 1 + 0.13 / par("pin")[2]
  if (is.language(title)) title <- as.expression(title)
  text(plot_x(-0.58 / par("pin")[1]), plot_y(y), letter,
       adj = c(0, 0.5), font = 2, cex = 1.25, xpd = NA)
  text(plot_x(0), plot_y(y), title,
       adj = c(0, 0.5), font = 1, cex = 1.04, xpd = NA)
}

# Heading and experiment-to-experiment links in a separate layout cell.
row_heading <- function(title, col, transition = "") {
  par(mai = c(0, 0, 0, 0), xpd = FALSE)
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
  rect(0.012, 0.26, 0.022, 0.83, col = col, border = NA)
  text(0.032, 0.56, title, adj = c(0, 0.5), font = 2, cex = 1.10)
  if (nzchar(transition)) {
    text(0.988, 0.56, transition, adj = c(1, 0.5), col = "grey30", cex = 0.84)
  }
  segments(0.012, 0.06, 0.988, 0.06, col = "#D6D6D6", lwd = 0.65)
}

# Draw a single legend entry in normalised plot coordinates. Keep its line and
# text within a pre-allocated width, measured using the actual PDF font metrics.
key_entry <- function(x, y, label, col = "grey30", lty = 1,
                      lwd = 1.2, pch = NA, bg = "white", cex = 0.87,
                      max_width = 1 - x - 0.015, symbol_width = 0.085) {
  if (is.language(label)) label <- as.expression(label)
  start <- x + symbol_width + 0.018
  available <- (max_width - symbol_width - 0.018) * par("pin")[1]
  if (available <= 0) stop("Insufficient space for a legend entry.")
  w <- strwidth(label, units = "inches", cex = cex)
  if (is.finite(w) && w > available) cex <- cex * available / w
  if (!is.na(lty)) segments(plot_x(x), plot_y(y), plot_x(x + symbol_width),
                              plot_y(y), col = col, lty = lty, lwd = lwd)
  if (!is.na(pch)) points(plot_x(x + symbol_width / 2), plot_y(y), pch = pch,
                          bg = bg, col = col, cex = 0.96)
  text(plot_x(start), plot_y(y), label, adj = c(0, 0.5), cex = cex)
}

# Time at which half of the *eventual* richness loss has occurred. This is
# distinct from the richness half-life (time to S(0)/2). Under isolation,
# with no new species, the expected asymptote is the Ewens expectation for k
# ancestral lineages, one from each fragment. Use interpolation of the mean
# simulated richness trajectory; no replicate-level CI is inferred here.
debt_half_time <- function(gens, richness, asymptote) {
  if (length(gens) != length(richness) || any(!is.finite(gens)) ||
      any(!is.finite(richness)) || !is.finite(asymptote) ||
      length(gens) < 2L || any(diff(gens) <= 0) || gens[1] != 0) {
    stop("Invalid richness trajectory for extinction-debt half-time.")
  }
  if (richness[1] <= asymptote) return(NA_real_)
  target <- (richness[1] + asymptote) / 2
  j <- which(richness <= target)[1L]
  if (is.na(j)) return(Inf)
  if (j == 1L) return(gens[1])
  gens[j-1L] + (gens[j] - gens[j-1L]) *
    (richness[j-1L] - target) / (richness[j-1L] - richness[j])
}

# The expected number of species in an Ewens sample of n individuals.
# Local implementation keeps the definition explicit and does not depend on
# an optional package or on the availability of a stored debt column.
expected_terminal_richness <- function(k, theta) {
  if (k < 1 || k != as.integer(k) || !is.finite(theta) || theta <= 0) {
    stop("Invalid Ewens parameters.")
  }
  sum(theta / (theta + seq_len(k) - 1))
}

# Muted single-hue ramps (light to dark): blue for habitat amount,
# orange for fragmentation, and green for dispersal.
blues   <- c("#6BAED6", "#4292C6", "#2171B5", "#08519C", "#08306B")
oranges <- c("#F4A261", "#E98436", "#C86225", "#A4471B", "#80320E")
greens  <- c("#74B77B", "#43A05B", "#168443", "#005A32")
exp_col <- c(blues[4], oranges[3], greens[3])   # one tag colour per experiment

# Colour for k fragments: black for the single block, oranges from k = 5 to 100.
col_k <- function(k) {
  ramp <- colorRampPalette(oranges)(101)
  pos  <- pmin(pmax(round(100 * log(k / 5) / log(20)), 0), 100) + 1
  ifelse(k == 1, "#000000", ramp[pos])
}


## ---- The figure -----------------------------------------------------------------
plot_part3 <- function(res, file, width = 7.08, height = 8.85) {
  dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
  if (!dir.exists(dirname(file))) stop("Cannot create output directory: ", dirname(file))
  file <- file.path(normalizePath(dirname(file), mustWork = TRUE), basename(file))

  # Optional PNG is rendered from the canonical PDF, not redrawn on a
  # different platform-specific graphics device. No package is auto-installed.
  if (grepl("\\.png$", file, ignore.case = TRUE)) {
    if (!requireNamespace("pdftools", quietly = TRUE)) {
      stop("Optional PNG export requires the pdftools package.", call. = FALSE)
    }
    pdf_tmp <- tempfile(fileext = ".pdf")
    on.exit(unlink(pdf_tmp), add = TRUE)
    plot_part3(res, pdf_tmp, width = width, height = height)
    return(invisible(export_part3_png(pdf_tmp, file)))
  }
  if (!grepl("\\.pdf$", file, ignore.case = TRUE)) stop("Expected a .pdf or .png output.")

  # Render to a temporary file first; never report success for stale output.
  tmp <- tempfile(pattern = "part3-", tmpdir = dirname(file), fileext = ".pdf")
  on.exit(unlink(tmp), add = TRUE)
  old_device <- grDevices::dev.cur()
  grDevices::pdf(file = tmp, width = width, height = height,
                 pointsize = 9, family = part3_font, bg = "white",
                 paper = "special", version = "1.4", useDingbats = FALSE,
                 onefile = TRUE)
  output_device <- grDevices::dev.cur()
  if (output_device == old_device || output_device == 1L ||
      names(output_device) != "pdf") {
    stop("PDF graphics device did not open: ", file, call. = FALSE)
  }
  on.exit({
    if (output_device %in% grDevices::dev.list()) grDevices::dev.off(output_device)
  }, add = TRUE)

  # Three headings, three equally sized pairs of plotting rectangles.
  par(omi = c(0.06, 0.06, 0.06, 0.06))
  layout(matrix(c(1, 1, 2, 3,
                  4, 4, 5, 6,
                  7, 7, 8, 9), ncol = 2, byrow = TRUE),
         heights = rep(c(0.27, 2.60), 3))
  par(family = part3_font, font = 1, font.axis = 1, font.lab = 1,
      las = 1, bty = "l", tcl = -0.24, mgp = c(2.25, 0.55, 0),
      cex = 1, mex = 1, cex.axis = 0.92, cex.lab = 0.97, lwd = 0.8,
      fg = "#262626", col.axis = "#262626", col.lab = "#262626",
      col = "#262626", xpd = FALSE)
  panel_mai <- c(0.48, 0.69, 0.31, 0.17)

  e1 <- res$exp1; e2 <- res$exp2; e3 <- res$exp3
  J_levels <- sort(unique(e1$scenarios$J))
  col_J <- colorRampPalette(blues)(length(J_levels))
  if (length(J_levels) > 5L) stop("Panel a key expects at most five remnant sizes.")
  xlab_t <- "Generations since habitat loss"
  J_next <- e2$scenarios$J[1]                    # remnant size carried into Exp 2

  # ================= Row 1: Experiment 1, habitat amount ========================
  # Use the intermediate remnant as the subdivision baseline.
  row_heading("Experiment 1: habitat amount", exp_col[1],
              paste0("J = ", J_next, " -> Experiment 2"))

  # ---- (a) richness through time in one remnant of J individuals ----------------
  par(mai = panel_mai, xpd = FALSE)
  rows <- which(e1$scenarios$theta0 == min(e1$scenarios$theta0))
  x <- time_x(e1$gens)
  plot(NA, xlim = c(0.5, 1e4), ylim = c(0, 1.35 * max(e1$mean[rows, , "gamma"] + 1.96 * e1$se[rows, , "gamma"], na.rm = TRUE)),
       log = "x", xaxt = "n", xlab = xlab_t, ylab = "Species richness", yaxs = "i")
  time_axis()
  for (i in rows) {
    col <- col_J[match(e1$scenarios$J[i], J_levels)]
    band(x, e1$mean[i, , "gamma"], e1$se[i, , "gamma"], col)
    lines(x, e1$mean[i, , "gamma"], col = col, lwd = 1.5)
    lines(x, res$theory$exp1_gamma[i, ], col = "black", lty = 2, lwd = 0.7)
  }
  # Two columns occupy the empty upper-right corner, above the trajectories.
  text(plot_x(0.27), plot_y(0.95), "Individuals left", adj = c(0, 0.5), cex = 0.89)
  a_labels <- c(paste("J =", formatC(J_levels, big.mark = ",", format = "d")), "Coalescent")
  a_col <- c(col_J, "black")
  for (j in seq_along(a_labels)) {
    col_id <- (j - 1L) %/% 3L
    row_id <- (j - 1L) %% 3L
    key_entry(c(0.27, 0.64)[col_id+1L], 0.84 - 0.085 * row_id,
              a_labels[j], col = a_col[j], lty = if (j <= length(J_levels)) 1 else 2,
              lwd = if (j <= length(J_levels)) 1.5 else 0.7,
              max_width = 0.345, symbol_width = 0.085)
  }
  panel_title("a", bquote("One remnant (" * theta[0] * " = " *
                           .(min(e1$scenarios$theta0)) * ")"))

  # ---- (b) half-life against J / theta0 ------------------------------------------
  par(mai = panel_mai, xpd = FALSE)
  sc <- e1$scenarios; hl <- e1$half_life
  ratio <- sc$J / sc$theta0
  xr <- range(ratio) * c(0.6, 1.6)
  plot(NA, xlim = xr, ylim = range(hl[, c("gamma_lo", "gamma_hi")], finite = TRUE) * c(0.6, 1.8),
       log = "xy", xlab = expression("Remnant size / pre-loss diversity, " * J/theta[0]),
       ylab = "Richness half-life (generations)")
  xx <- 10^seq(log10(xr[1]), log10(xr[2]), length.out = 100)
  # Retain the finite-size term in the analytical approximation.
  lines(xx, half_life_approx(xx, 1), col = "grey45", lwd = 1.2)
  segments(ratio, hl[, "gamma_lo"], ratio, hl[, "gamma_hi"], col = "grey30")
  points(ratio, hl[, "gamma"], pch = ifelse(sc$theta0 == min(sc$theta0), 21, 24),
         bg = col_J[match(sc$J, J_levels)], col = "black", cex = 1.3)
  theta_levels <- sort(unique(sc$theta0))
  for (j in seq_along(theta_levels)) {
    key_entry(0.02, 0.92 - 0.085 * (j-1L), bquote(theta[0] == .(theta_levels[j])),
              col = "black", pch = c(21, 24)[j], bg = "grey85", lty = NA,
              max_width = 0.55)
  }
  key_entry(0.02, 0.92 - 0.085 * length(theta_levels),
            expression("Theory, " * 2 * sqrt(1 + J/theta[0])),
            col = "grey45", max_width = 0.65)
  panel_title("b", expression("Half-life" %~~% {2 * sqrt(1 + J/theta[0])}))

  # ================= Row 2: Experiment 2, fragmentation per se ==================
  # Carry contrasting isolation scenarios into the dispersal comparison.
  row_heading("Experiment 2: fragmentation per se", exp_col[2],
              paste0("k = ", paste(sort(unique(e3$scenarios$k)), collapse = " and "),
                     " -> Experiment 3"))

  # ---- (c) the same J individuals split into k fragments --------------------------
  par(mai = panel_mai, xpd = FALSE)
  show_k <- intersect(c(1, 10, 100), e2$scenarios$k)
  x <- time_x(e2$gens)
  plot(NA, xlim = c(0.5, 1e4), ylim = c(0, 1.23 * max(e2$mean[, , "gamma"] + 1.96 * e2$se[, , "gamma"], na.rm = TRUE)),
       log = "x", xaxt = "n", xlab = xlab_t, ylab = "Species richness", yaxs = "i")
  time_axis()
  for (k in show_k) {
    i <- which(e2$scenarios$k == k)
    band(x, e2$mean[i, , "gamma"], e2$se[i, , "gamma"], col_k(k))
    lines(x, e2$mean[i, , "gamma"], col = col_k(k), lwd = 1.5)
    if (k > 1) lines(x, e2$mean[i, , "alpha"], col = col_k(k), lwd = 1.1, lty = 2)
  }
  key_entry(0.52, 0.92, "Whole landscape", lwd = 1.5, max_width = 0.465)
  key_entry(0.52, 0.835, "Per fragment", lty = 2, lwd = 1.1, max_width = 0.465)
  # Direct labels above terminal plateaus, separated by at least one text height.
  label_y <- vapply(show_k, function(kk) {
    i <- which(e2$scenarios$k == kk)
    e2$mean[i, length(e2$gens), "gamma"]
  }, numeric(1))
  label_y <- label_y + 0.026 * diff(par("usr")[3:4])
  ord <- order(label_y)
  for (jj in seq_along(ord)[-1L]) {
    label_y[ord[jj]] <- max(label_y[ord[jj]], label_y[ord[jj-1L]] +
                             0.065 * diff(par("usr")[3:4]))
  }
  text(plot_x(0.81), label_y, paste("k =", show_k), adj = c(0.5, 0),
       cex = 0.89, col = "grey25")
  panel_title("c", paste(J_next, "individuals in k fragments"))

  # ---- (d) half-lives against the number of fragments -----------------------------
  par(mai = panel_mai, xpd = FALSE)
  k <- e2$scenarios$k; hl <- e2$half_life; th <- res$theory$exp2_half
  ord <- order(k)
  # Additional response requested in the reference figure: time to repay half
  # of the expected eventual extinction debt, not time to lose half of S(0).
  terminal <- vapply(seq_along(k), function(i) {
    expected_terminal_richness(k[i], e2$scenarios$theta0[i])
  }, numeric(1))
  debt <- vapply(seq_along(k), function(i) {
    debt_half_time(e2$gens, e2$mean[i, , "gamma"], terminal[i])
  }, numeric(1))
  all_hl <- c(hl[, c("gamma", "gamma_hi", "alpha_hi")], th, debt)
  finite_max <- max(all_hl[is.finite(all_hl)])
  top <- max(75, finite_max * 3.2)
  positive <- c(hl[, c("gamma", "gamma_lo", "alpha", "alpha_lo")], th, debt)
  bottom <- min(1, 0.85 * min(positive[is.finite(positive) & positive > 0]))
  plot(NA, xlim = c(0.8, 1.45 * max(k)), ylim = c(bottom, top), log = "xy",
       xaxt = "n", xlab = "Number of fragments, k", ylab = "Half-life (generations)")
  axis(1, at = sort(unique(k)), labels = sort(unique(k)))
  k_star <- isolation_half_life_boundary(e2$scenarios$J[1], e2$scenarios$theta0[1])
  segments(k_star, bottom, k_star, finite_max * 1.14, lty = 3, col = "grey50")
  text(k_star, plot_y(0.055), bquote(k^"*" == .(k_star)), pos = 2,
       cex = 0.84, col = "grey35", offset = 0.25)
  ok <- ord[is.finite(th[ord, "gamma"]) & th[ord, "gamma"] > 0]
  lines(k[ok], th[ok, "gamma"], col = "grey45", lwd = 1.2)
  lines(k[ord], th[ord, "alpha"], col = "grey45", lwd = 1.2, lty = 2)
  # Debt estimates come from the mean trajectory; the dot-dash line joins
  # estimates, and must not be described as a theoretical prediction or CI.
  ok_debt <- ord[is.finite(debt[ord]) & debt[ord] > 0]
  lines(k[ok_debt], debt[ok_debt], col = "grey50", lty = 4, lwd = 1.15)
  for (metric in c("gamma", "alpha")) {
    ok <- which(is.finite(hl[, metric]) & hl[, metric] > 0)
    upper <- hl[ok, paste0(metric, "_hi")]
    lower <- hl[ok, paste0(metric, "_lo")]
    hi <- ifelse(is.finite(upper), upper, top * 0.90)
    ci <- is.finite(lower) & lower > 0 & is.finite(hi) & hi > 0
    segments(k[ok][ci], lower[ci], k[ok][ci], hi[ci], col = "grey30")
    unresolved <- !is.finite(upper)
    if (any(unresolved)) arrows(k[ok][unresolved], top * 0.72,
      k[ok][unresolved], top * 0.90, length = 0.04, col = "grey30")
    points(k[ok], hl[ok, metric], pch = if (metric == "gamma") 21 else 22,
           bg = if (metric == "gamma") "grey20" else "white", col = "black", cex = 1.10)
  }
  points(k[ok_debt], debt[ok_debt], pch = 24, bg = "grey75", col = "grey20", cex = 1.15)
  not_reached <- which(!is.finite(hl[, "gamma"]))
  if (length(not_reached)) {
    for (i in not_reached) {
      arrows(k[i], plot_y(0.78), k[i], plot_y(0.96), length = 0.05, lwd = 1.1)
      msg <- if (is.finite(k_star) && k[i] >= k_star) "Never\nhalves" else "Not\nreached"
      text(k[i], plot_y(0.88), msg, pos = 2, cex = 0.79, offset = 0.20)
    }
  }
  key_entry(0.015, 0.93, "Landscape, richness", pch = 21, bg = "grey20", max_width = 0.65)
  key_entry(0.015, 0.845, "Landscape, debt", pch = 24, bg = "grey75", lty = 4, max_width = 0.65)
  key_entry(0.015, 0.76, "Per fragment, richness", pch = 22, bg = "white", lty = 2, max_width = 0.65)
  panel_title("d", "Half-life vs number of fragments")

  # ================= Row 3: Experiment 3, connectivity ===========================
  row_heading("Experiment 3: connectivity", exp_col[3])

  # ---- (e) dispersal between the largest number of fragments ---------------------
  par(mai = panel_mai, xpd = FALSE)
  k_c <- max(e3$scenarios$k)
  Nf_c <- e3$scenarios$J[1] / k_c
  show_m <- intersect(c(0, 0.01, 0.1, 1), e3$scenarios$m)
  col_m <- colorRampPalette(greens)(length(show_m))
  x <- time_x(e3$gens)
  single <- which(e2$scenarios$k == 1)
  e_rows <- which(e3$scenarios$k == k_c & e3$scenarios$m %in% show_m)
  e_max <- max(e3$mean[e_rows, , "gamma"] + 1.96 * e3$se[e_rows, , "gamma"],
               e2$mean[single, , "gamma"], na.rm = TRUE)
  plot(NA, xlim = c(0.5, 1e4), ylim = c(0, 1.25 * e_max),
       log = "x", xaxt = "n", xlab = xlab_t, ylab = "Landscape species richness",
       yaxs = "i")
  time_axis()
  lines(time_x(e2$gens), e2$mean[single, , "gamma"], col = "grey45", lwd = 1.2, lty = 2)
  for (j in seq_along(show_m)) {
    i <- which(e3$scenarios$k == k_c & e3$scenarios$m == show_m[j])
    band(x, e3$mean[i, , "gamma"], e3$se[i, , "gamma"], col_m[j])
    lines(x, e3$mean[i, , "gamma"], col = col_m[j], lwd = 1.5)
  }
  # Reserve the upper-right corner: the time series descend away from this area.
  text(plot_x(0.51), plot_y(0.96), "Immigrants per fragment\nper generation",
       adj = c(0, 1), cex = 0.86)
  m_labels <- ifelse(show_m == 0, "None",
                     vapply(Nf_c * show_m / 2, function(z) format(signif(z, 3), trim = TRUE),
                            character(1)))
  e_labels <- c(m_labels, "Single block")
  for (j in seq_along(e_labels)) {
    key_entry(0.59, 0.79 - 0.076 * (j - 1L), e_labels[j],
              col = c(col_m, "grey45")[j], lty = c(rep(1, length(show_m)), 2)[j],
              lwd = c(rep(1.5, length(show_m)), 1.2)[j], max_width = 0.395)
  }
  panel_title("e", paste(k_c, "fragments of", Nf_c, "individuals"))


  # ---- (f) richness after 100 generations against dispersal ----------------------
  par(mai = panel_mai, xpd = FALSE)

  ti <- which(e3$gens == 100)
  if (length(ti) != 1L) stop("Experiment 3 needs a unique generation-100 record.")

  sc3 <- e3$scenarios
  immigrants <- (sc3$J / sc3$k) * sc3$m / 2   # per fragment per generation
  iso_x <- 1e-4                                # where "no dispersal" is drawn
  xpos <- ifelse(sc3$m == 0, iso_x, immigrants)

  ymax <- max(30, 1.65 * max(e3$mean[, ti, ] + 1.96 * e3$se[, ti, ], na.rm = TRUE))

  plot(NA,
       xlim = c(0.6 * iso_x, 60),
       ylim = c(0, ymax),
       log = "x",
       xaxt = "n",
       xlab = "Immigrants per fragment per generation",
       ylab = "Richness at generation 100",
       yaxs = "i")

  axis(1,
       at = c(iso_x, 1e-3, 1e-2, 1e-1, 1, 10),
       labels = expression(0, 10^{-3}, 10^{-2}, 0.1, 1, 10),
       gap.axis = 0.25)

  axis_break(sqrt(iso_x * 5e-4))

  # Reference scale, not an estimated threshold.
  abline(v = 1, lty = 3, col = "grey45")

  for (kk in sort(unique(sc3$k))) {
    i <- which(sc3$k == kk)
    i <- i[order(xpos[i])]

    for (metric in c("gamma", "alpha")) {
      band(xpos[i], e3$mean[i, ti, metric], e3$se[i, ti, metric], col_k(kk))
      lines(xpos[i], e3$mean[i, ti, metric],
            col = col_k(kk),
            lwd = 1.5,
            lty = if (metric == "gamma") 1 else 2)
      points(xpos[i], e3$mean[i, ti, metric],
             col = col_k(kk),
             cex = 0.7,
             pch = if (metric == "gamma") 16 else 1)
    }
  }

  # Keep fragment-count legend on the left and line-type legend on the right.
  # Positioning is based on the actual logarithmic x scale.
  ref_x <- (log10(1) - par("usr")[1]) / diff(par("usr")[1:2])

  k_levels <- sort(unique(sc3$k))
  for (j in seq_along(k_levels)) {
    key_entry(
      0.025, 0.92 - 0.085 * (j - 1L),
      paste("k =", k_levels[j]),
      col = col_k(k_levels[j]),
      max_width = min(0.35, ref_x - 0.05)
    )
  }

  # Right-side legend: align Landscape, Per fragment, and the reference-line label.
  right_x <- ref_x + 0.028
  symbol_width <- 0.065
  text_x <- right_x + symbol_width + 0.018
  max_width <- 0.985 - right_x

  legend_cex <- 0.82
  labels_for_fit <- c(
    "Landscape",
    "Per fragment",
    "1 immigrant",
    "per fragment",
    "per generation"
  )

  available <- (0.985 - text_x) * par("pin")[1]
  required <- max(strwidth(labels_for_fit, units = "inches", cex = legend_cex))
  legend_cex <- legend_cex * min(1, available / required)

  key_entry(
    right_x, 0.92, "Landscape",
    col = "grey30", lty = 1, lwd = 1.5,
    max_width = max_width,
    symbol_width = symbol_width,
    cex = legend_cex
  )

  key_entry(
    right_x, 0.835, "Per fragment",
    col = "grey30", lty = 2, lwd = 1.5,
    max_width = max_width,
    symbol_width = symbol_width,
    cex = legend_cex
  )

  key_entry(
    right_x, 0.75, "1 immigrant",
    col = "grey45", lty = 3, lwd = 0.8,
    max_width = max_width,
    symbol_width = symbol_width,
    cex = legend_cex
  )

  text(plot_x(text_x), plot_y(0.695),
       "per fragment",
       adj = c(0, 0.5),
       cex = legend_cex,
       col = "grey35")

  text(plot_x(text_x), plot_y(0.640),
       "per generation",
       adj = c(0, 0.5),
       cex = legend_cex,
       col = "grey35")

  panel_title("f", "Landscape vs fragment richness")

  grDevices::dev.off(output_device)
  if (!file.exists(tmp) || is.na(file.info(tmp)$size) || file.info(tmp)$size <= 0) {
    stop("PDF was not created: ", file, call. = FALSE)
  }
  signature <- readBin(tmp, what = "raw", n = 5L)
  if (!identical(signature, charToRaw("%PDF-"))) stop("Invalid PDF output.")
  if (!file.copy(tmp, file, overwrite = TRUE)) stop("Cannot write PDF: ", file)
  invisible(normalizePath(file, mustWork = TRUE))
}


# Optional conversion of the completed PDF. 
export_part3_png <- function(pdf_file, png_file) {
  if (!requireNamespace("pdftools", quietly = TRUE)) {
    stop("Optional PNG export requires pdftools: install.packages('pdftools')")
  }
  tmp_png <- tempfile(fileext = ".png")
  on.exit(unlink(tmp_png), add = TRUE)
  pdftools::pdf_convert(pdf_file, format = "png", pages = 1L,
                        filenames = tmp_png, dpi = 600, verbose = FALSE)
  if (!file.exists(tmp_png) || file.info(tmp_png)$size <= 0 ||
      !file.copy(tmp_png, png_file, overwrite = TRUE)) {
    stop("PNG was not created: ", png_file)
  }
  invisible(normalizePath(png_file, mustWork = TRUE))
}

## ---- Run --------------------------------------------------------------------------
# Run from the repository root. The local-test script can disable this block
# with options(part3_figure.run = FALSE) and reuse plot_part3().
if (getOption("part3_figure.run", TRUE)) {
  input_file <- file.path("results", "part 3", "part3_summary.rda")
  if (!file.exists(input_file)) {
    stop("Missing summary file: ", input_file, " (run from the repository root)")
  }
  summary_env <- new.env(parent = emptyenv())
  load(input_file, envir = summary_env)
  if (!exists("part3_results", envir = summary_env, inherits = FALSE)) {
    stop("The summary file does not contain part3_results.")
  }
  part3_results <- summary_env$part3_results
  out_file <- file.path("results", "part 3 figures", "part3_results_figure.pdf")
  out_file <- plot_part3(part3_results, out_file)
  cat("PDF:", out_file, "\n")
  if (tolower(Sys.getenv("PART3_EXPORT_PNG", unset = "false")) %in% c("true", "1")) {
    png_file <- export_part3_png(out_file, sub("\\.pdf$", ".png", out_file))
    cat("PNG:", png_file, "\n")
  }
}
