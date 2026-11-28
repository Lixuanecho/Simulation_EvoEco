# =============================================================================
# figure_part1.R  --  Part 1 figure: panels a and b side by side (local run)
#
# Runs panel_a.R and panel_b.R (each still saves its own panel, as before) and
# then draws both panels next to each other on one 10 x 5 in page. It uses the
# plotting functions of those two scripts, so the combined figure always looks
# exactly like the two single panels.
#
# Usage: run from the project root (the Simulation_EvoEco folder)
#   Rscript "code/part 1/figure_part1.R"        (terminal), or
#   source("code/part 1/figure_part1.R")        (R/RStudio, working dir = project root)
# Input:  the same as panel_a.R and panel_b.R (HPC results in results/part 1/)
# Output: results/part 1 figures/figure_part1.pdf and figure_part1.png
#         (10 x 5 in, PNG at 300 dpi), plus the outputs of panel_a.R and panel_b.R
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
root       <- find_project_root(file.path("code", "part 1", "figure_part1.R"))
code_dir   <- file.path(root, "code", "part 1")
figure_dir <- file.path(root, "results", "part 1 figures")   # figures
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

# ---- The two panels ---------------------------------------------------------
# Each panel script runs in its own environment, because both start with
# rm(list = ls()), which would otherwise delete the paths defined above. The
# environments keep each script's data and plotting function for the figure.
panel_a <- new.env()
source(file.path(code_dir, "panel_a.R"), local = panel_a)
panel_b <- new.env()
source(file.path(code_dir, "panel_b.R"), local = panel_b)

# ---- Plotting ---------------------------------------------------------------
# One row of two 5 x 5 in panels. Each panel function sets its own margins, so
# both halves are identical to the single-panel files.
draw_figure <- function() {
  old_par <- par(mfrow = c(1, 2))
  on.exit(par(old_par))
  with(panel_a, plot_panel_a(det, sto, initial_adults, simulation_length,
                             det_cols, sto_cols))
  with(panel_b, plot_panel_b(ext, simulation_length))
}

figure_width  <- 2 * panel_a$panel_size   # 10 in
figure_height <- panel_a$panel_size       #  5 in

pdf(file.path(figure_dir, "figure_part1.pdf"), width = figure_width, height = figure_height)
draw_figure()
invisible(dev.off())

png(file.path(figure_dir, "figure_part1.png"), width = figure_width, height = figure_height,
    units = "in", res = 300)
draw_figure()
invisible(dev.off())

cat("Saved figure_part1.pdf and figure_part1.png in", figure_dir, "\n")
