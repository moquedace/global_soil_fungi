rm(list = ls())
gc()

# Figure 9: decline of the ectomycorrhizal (EcM) metrics toward warm climates
# in all the samples and at the sites where an EcM host plant was recorded.
#
# design: one frame in mm, drawn with base graphics.
# - a to c: EcM-Lin, EcM:AM and EcM:Sap against the same temperature, that of
#   the warmest quarter (bio10), so the three compare. EcM-Lin has another
#   leading predictor (wettest quarter); its slopes are in Table S4
# - lines: the segmented regression behind the ratios of 13_host_plants.R, that is, the
#   break of all the samples kept fixed and the slopes of each set (weighted
#   least squares, w_decluster); band: pointwise 95 % interval from the
#   bootstrap of the 2 degree blocks, as in 13_host_plants.R. The sets differ by colour,
#   by line (dashed, solid) and by circle (open, filled)
# - circles: weighted mean of the samples in classes of 2 degrees, means and
#   not medians because the regression is of the mean; only classes with
#   min_n samples and min_blocks blocks; the lines stop where these classes
#   stop
# - diamond and bar above each panel: the break and its 95 % interval
# - bars under each panel: number of blocks of each set per class, the
#   support of the comparison (blocks, not samples: the Baltic countries hold
#   38.6 % of the samples and hide the rest). The classes below 2 and from 36
#   degrees, with 6 samples in all, are in the regression but not in the axis
# - row below: slope above the break at the host sites over that of all the
#   samples, with its 95 % interval (slope_ratio.csv), in %; dashed line at
#   100, the same decline in both sets
#
# checks: the slopes recomputed here equal those of slope_ratio.csv
#
# inputs (paths$tables/host_plants): samples_host.csv, slope_ratio.csv and
#   segmented.csv (13_host_plants.R)
# outputs: paths$figures/fig09_host_temperature.png and .pdf;
#   paths$tables/fig09_host_temperature.csv (classes)

library(dplyr)
library(readr)
library(tibble)
library(ragg)

source(file.path(getOption("soil_fungi.root", "."), "scripts/00_config.R"))
source(file.path(getOption("soil_fungi.root", "."), "scripts/functions/figure_common.R"))

options(scipen = 999)

# control --------------------------------------------------------------------

fig_height_mm <- 112
n_boot <- 1000
nseed <- 666
class_width <- 2
min_n <- 20
min_blocks <- 10
temp_var <- "chelsa_bio10"
targets <- c("ecm_lineage_q0", "ecm_am_logratio", "ecm_sapro_logratio")
n_model_samples <- 4130
n_host_samples <- 2870
x_limits <- c(2, 36)
# y axis of each panel: limits and labelled guides
axis_info <- tibble::tribble(
  ~variable,            ~ymin, ~ymax, ~tick_low, ~tick_high, ~tick_step,
  "ecm_lineage_q0",     0,     23,    0,         20,         5,
  "ecm_am_logratio",    -4,    9,     -4,        8,          2,
  "ecm_sapro_logratio", -9.5,  1,     -8,        0,          2
)
ink <- "#203439"
set_colors <- c(all = "#667588", host = "#006E67")
set_lty <- c(all = 2, host = 1)
bar_colors <- c(all = "#CFD7DF", host = "#418C84")
col_break <- "#A05519"
host_file <- function(f) file.path(paths$tables, "host_plants", f)
t1 <- Sys.time()

# data -----------------------------------------------------------------------

stop_if_missing(c(host_file("samples_host.csv"), host_file("slope_ratio.csv"), host_file("segmented.csv")))
s <- read_csv_pt(host_file("samples_host.csv")) %>%
  dplyr::select(sample_id, spatial_block, w_decluster, host_any, dplyr::all_of(c(temp_var, targets))) %>%
  dplyr::mutate(is_host = host_any == "ecm", temp = .data[[temp_var]])
if (nrow(s) != n_model_samples || sum(s$is_host) != n_host_samples || anyNA(s[c("temp", targets)])) {
  stop("samples_host.csv is not the expected one: ", nrow(s), " samples, ", sum(s$is_host), " with host")
}
ratio <- read_csv_pt(host_file("slope_ratio.csv")) %>%
  dplyr::filter(temperature == temp_var, variable %in% targets)
breaks <- read_csv_pt(host_file("segmented.csv")) %>%
  dplyr::filter(set == "all", temperature == temp_var, variable %in% targets) %>%
  dplyr::select(variable, break_c, break_lo, break_hi)
stopifnot(nrow(ratio) == length(targets), nrow(breaks) == length(targets))
in_set <- list(all = rep(TRUE, nrow(s)), host = s$is_host)

# classes of temperature: mean of each response, samples and blocks
s$class_low <- floor(s$temp / class_width) * class_width
class_rows <- list()
for (g in names(in_set)) {
  for (t in targets) {
    class_rows[[length(class_rows) + 1]] <- s[in_set[[g]], ] %>%
      dplyr::mutate(y = .data[[t]]) %>%
      dplyr::group_by(class_low) %>%
      dplyr::summarise(
        n_samples = dplyr::n(),
        n_blocks = dplyr::n_distinct(spatial_block),
        temp_mean = sum(w_decluster * temp) / sum(w_decluster),
        y_mean = sum(w_decluster * y) / sum(w_decluster),
        temp_min = min(temp),
        temp_max = max(temp),
        .groups = "drop"
      ) %>%
      dplyr::mutate(set = g, variable = t, shown = n_samples >= min_n & n_blocks >= min_blocks, .before = 1)
  }
}
classes <- dplyr::bind_rows(class_rows)

# lines ----------------------------------------------------------------------

# terms of the segmented line: value at the break, slope below, slope above
# (13_host_plants.R)
seg_terms <- function(x, k) cbind(1, pmin(x - k, 0), pmax(x - k, 0))
fit_fixed <- function(x, y, w, k) {
  sw <- sqrt(w)
  stats::.lm.fit(seg_terms(x, k) * sw, y * sw)$coefficients
}
block_rows <- split(seq_len(nrow(s)), s$spatial_block)
line_rows <- list()
slope_rows <- list()
for (t in targets) {
  k <- ratio$break_fixed[ratio$variable == t]
  grids <- lapply(names(in_set), function(g) {
    z <- classes[classes$set == g & classes$variable == t & classes$shown, ]
    sort(unique(c(k, seq(min(z$temp_min), max(z$temp_max), length.out = 150))))
  })
  names(grids) <- names(in_set)
  # the same draw of blocks for the two sets, as in the ratio of 13_host_plants.R
  set.seed(nseed)
  boot <- lapply(grids, function(v) matrix(NA_real_, nrow = length(v), ncol = n_boot))
  for (b in seq_len(n_boot)) {
    i <- unlist(block_rows[sample.int(length(block_rows), replace = TRUE)], use.names = FALSE)
    for (g in names(in_set)) {
      j <- i[in_set[[g]][i]]
      boot[[g]][, b] <- seg_terms(grids[[g]], k) %*% fit_fixed(s$temp[j], s[[t]][j], s$w_decluster[j], k)
    }
  }
  for (g in names(in_set)) {
    j <- which(in_set[[g]])
    cf <- fit_fixed(s$temp[j], s[[t]][j], s$w_decluster[j], k)
    band <- apply(boot[[g]], 1, stats::quantile, probs = c(0.025, 0.975), names = FALSE)
    line_rows[[length(line_rows) + 1]] <- tibble::tibble(
      set = g, variable = t, temp = grids[[g]], fit = as.numeric(seg_terms(grids[[g]], k) %*% cf),
      low = band[1, ], high = band[2, ]
    )
    slope_rows[[length(slope_rows) + 1]] <- tibble::tibble(set = g, variable = t, slope_here = cf[3])
  }
}
lines_all <- dplyr::bind_rows(line_rows)
# the slopes of the figure are those of the paper (samples_host.csv keeps 4
# decimals, hence the tolerance)
slopes <- dplyr::bind_rows(slope_rows)
slopes$slope_20 <- vapply(seq_len(nrow(slopes)), function(i) {
  r <- ratio[ratio$variable == slopes$variable[i], ]
  if (slopes$set[i] == "all") r$above_all else r$above_host
}, numeric(1))
if (any(abs(slopes$slope_here - slopes$slope_20) > 0.002)) {
  print(slopes)
  stop("the slopes do not match slope_ratio.csv")
}

# the limits of the axes are fixed: a mean or a band outside them stops the
# script, except the line of EcM-Lin below 0 lineages, which is not drawn
for (t in targets) {
  ax <- axis_info[axis_info$variable == t, ]
  p <- classes$y_mean[classes$variable == t & classes$shown]
  l <- lines_all[lines_all$variable == t, ]
  low <- if (ax$ymin == 0) min(p) else min(p, l$low)
  if (low < ax$ymin || max(p, l$high) > ax$ymax) stop("the y axis of ", t, " cuts the data")
}

# drawing --------------------------------------------------------------------

# a true minus sign in the labels of the axes
num_label <- function(v) sub("^-", "\u2212", format(v, trim = TRUE))
pct <- function(v) sprintf("%.0f", 100 * v)

# everything in one frame in mm (180 x 112), the size of the figure
draw_figure <- function() {
  graphics::par(mar = rep(0, 4), xaxs = "i", yaxs = "i", family = "Arial", fg = ink, col = ink)
  graphics::plot.new()
  graphics::plot.window(c(0, fig_width_mm), c(0, fig_height_mm))
  # text of a given size in points (device with pointsize 12)
  label <- function(x, y, s, size = 7, col = ink, bold = FALSE, adj = 0.5) {
    graphics::text(x, y, s, cex = size / 12, col = col, font = if (bold) 2 else 1, adj = c(adj, 0.5))
  }

  # key
  key_x <- c(all = 4, host = 45)
  key_text <- c(all = paste0("All samples (", format(n_model_samples, big.mark = ","), ")"),
                host = paste0("EcM host recorded (", format(n_host_samples, big.mark = ","), ")"))
  for (g in names(in_set)) {
    graphics::segments(key_x[[g]], 108, key_x[[g]] + 7, 108, col = set_colors[[g]], lwd = 2, lty = set_lty[[g]])
    graphics::points(key_x[[g]] + 3.5, 108, pch = 21, bg = if (g == "all") "white" else set_colors[[g]],
                     col = set_colors[[g]], cex = 0.66)
    label(key_x[[g]] + 9, 108, key_text[[g]], 7, set_colors[[g]], TRUE, 0)
  }
  label(89, 108, "Bars: spatial blocks", 6.4, set_colors[["all"]], FALSE, 0)
  label(113, 108, "Bands: 95% CI", 6.4, set_colors[["all"]], FALSE, 0)
  graphics::points(135, 108, pch = 18, col = col_break, cex = 0.85)
  label(137, 108, "Breakpoint (95% CI)", 6.5, col_break, FALSE, 0)

  for (i in seq_along(targets)) {
    t <- targets[i]
    ax <- axis_info[axis_info$variable == t, ]
    b <- breaks[breaks$variable == t, ]
    r <- ratio[ratio$variable == t, ]
    left <- 8 + 59 * (i - 1)
    px <- function(v) left + (v - x_limits[1]) * 50 / diff(x_limits)
    py <- function(v) 48 + 39 * (v - ax$ymin) / (ax$ymax - ax$ymin)
    label(left - 5, 100, panel_title(t), 8.4, ink, TRUE, 0)

    # guides, darker at 0
    ticks <- seq(ax$tick_low, ax$tick_high, by = ax$tick_step)
    graphics::segments(left, py(ticks), left + 50, py(ticks), col = ifelse(ticks == 0, "#B7C3C4", "#E6EBEC"),
                       lwd = 0.65)
    label(left - 1.5, py(ticks), num_label(ticks), 6.5, set_colors[["all"]], FALSE, 1)

    # break and its interval; flat ends (lend = 1), so a bar ends at its value
    graphics::segments(px(b$break_c), 48, px(b$break_c), 90, col = "#BA956F", lty = 3)
    graphics::segments(px(b$break_lo), 90, px(b$break_hi), 90, col = col_break, lwd = 1.6, lend = 1)
    graphics::points(px(b$break_c), 90, pch = 18, col = col_break, cex = 0.88)
    label(px(b$break_c), 94, paste0(formatC(b$break_c, format = "f", digits = 1), " \u00b0C"), 7, col_break, TRUE)

    # bands, lines and means of the classes
    graphics::clip(left, left + 50, 48, 87)
    for (g in names(in_set)) {
      d <- lines_all[lines_all$variable == t & lines_all$set == g, ]
      z <- classes[classes$variable == t & classes$set == g & classes$shown, ]
      full <- g == "all"
      graphics::polygon(px(c(d$temp, rev(d$temp))), py(c(d$low, rev(d$high))), border = NA,
                        col = grDevices::adjustcolor(set_colors[[g]], 0.15))
      graphics::lines(px(d$temp), py(d$fit), col = set_colors[[g]], lwd = if (full) 1.65 else 2.1, lty = set_lty[[g]])
      graphics::points(px(z$temp_mean), py(z$y_mean), pch = 21, col = if (full) set_colors[[g]] else "white",
                       bg = if (full) "white" else set_colors[[g]], cex = 0.68, lwd = 0.85)
    }
    graphics::clip(0, fig_width_mm, 0, fig_height_mm)

    # blocks per class, 16 blocks per mm; the same in the three panels
    for (g in names(in_set)) {
      d <- classes[classes$variable == t & classes$set == g & classes$class_low >= x_limits[1] &
                     classes$class_low < x_limits[2], ]
      graphics::rect(px(d$class_low + 0.1), 37, px(d$class_low + class_width - 0.1), 37 + d$n_blocks / 16,
                     col = bar_colors[[g]], border = NA)
    }
    label(left - 1, 37 + c(0, 100) / 16, c("0", "100"), 6.2, set_colors[["all"]], FALSE, 1)
    label(px(seq(5, 35, 5)), 34, seq(5, 35, 5), 6.4, set_colors[["all"]])

    # slope above the break at the host sites, % of that of all the samples
    pr <- function(v) left + 50 * v
    graphics::segments(left, 10, left + 50, 10, col = "#CCD7D7", lwd = 1)
    graphics::segments(left + 50, 7.8, left + 50, 13, col = set_colors[["all"]], lty = 2)
    graphics::segments(pr(r$ratio_lo), 10, pr(r$ratio_hi), 10, col = set_colors[["host"]], lwd = 2.6, lend = 1)
    graphics::points(pr(r$ratio), 10, pch = 21, bg = set_colors[["host"]], col = "white", cex = 1.05)
    label(left + 25, 15, paste0(pct(r$ratio), "%  (", pct(r$ratio_lo), "\u2013", pct(r$ratio_hi), "%)"), 8,
          set_colors[["host"]], TRUE)
    label(pr(c(0, 0.5, 1)), 5.5, c("0", "50", "100%"), 6.5, set_colors[["all"]])
  }
  label(92, 29, paste0("Mean temperature of the warmest quarter (\u00b0C)     |     ",
                       "Points show weighted means in 2 \u00b0C classes"), 7.3)
  graphics::segments(3, 25.5, 177, 25.5, col = "#CAD5D3")
  label(92, 21, "Slope above the breakpoint at EcM host sites relative to all samples (95% CI)", 7.6, ink, TRUE)
}

# figure ---------------------------------------------------------------------

# PNG (ragg) and PDF (cairo), as save_figure_pair of figure_common.R, which
# takes only ggplot figures
write_figure <- function(open_device) {
  open_device()
  on.exit(grDevices::dev.off())
  draw_figure()
}
ensure_dir(paths$figures)
file_png <- file.path(paths$figures, "fig09_host_temperature.png")
file_pdf <- file.path(paths$figures, "fig09_host_temperature.pdf")
write_figure(function() {
  ragg::agg_png(file_png, width = fig_width_mm, height = fig_height_mm, units = "mm", res = dpi_out,
                pointsize = 12, background = "white")
})
write_figure(function() {
  grDevices::cairo_pdf(file_pdf, width = fig_width_mm / 25.4, height = fig_height_mm / 25.4, pointsize = 12,
                       bg = "white")
})
write_table(classes, "fig09_host_temperature.csv", digits = 4)

# check ----------------------------------------------------------------------
# expected: slopes equal to slope_ratio.csv (checked above); breaks 16.75,
# 15.75 and 19.00; decline kept 77, 64 and 27 %; the host line above that of
# all the samples in the three panels, and close to flat in EcM:Sap

print(slopes %>% dplyr::mutate(dplyr::across(c(slope_here, slope_20), ~ round(.x, 4))), n = Inf)
print(breaks)
print(ratio %>% dplyr::transmute(variable, kept = round(100 * ratio), low = round(100 * ratio_lo),
                                 high = round(100 * ratio_hi)))
print(classes %>% dplyr::filter(variable == targets[1]) %>%
        dplyr::select(set, class_low, n_samples, n_blocks, shown), n = Inf)
message("elapsed: ", format(Sys.time() - t1))
