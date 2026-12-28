rm(list = ls()); gc()

# Figures 4, 5, S2 and S3: the six maps with the area of applicability (AOA),
# their uncertainty, their change at equal sequencing depth and the number of
# similar training samples.
# - Figure 4: the medians with the land outside the AOA hatched
# - Figure 5: the width of the 90 % prediction interval (q95 - q05), with the
#   same hatching
# - Figure S2: the change of the maps when every sample has the same
#   sequencing depth (17_depth_maps.R), beyond the overall change of level,
#   as a fraction of the width of the 50 % interval of the original map
# - Figure S3: the land outside the AOA and, inside it, the number of
#   training samples within the threshold of the cell (LPD, Schumacher et al.
#   2025; 18_area_of_applicability.R)
# choices:
# - the uncertainty is the width of the 90 % interval, the quantity evaluated
#   in the hold-out (coverage), read in the unit of the response. Its class
#   breaks come from the sample of one 250 m cell in each 5 km, by the rule
#   of 06_figures4_5_7_maps.R (seven classes by quantiles, rounded)
# - the colours and the class breaks of the medians are read from
#   fig04_05_map_breaks.csv (06_figures4_5_7_maps.R), not computed again
# - the AOA is at 5 km and a pixel of the printed panel at ~17 km:
#   a pixel is hatched when half of its land or more is outside
# - hatching, not grey: the prediction stays readable under it; stripes dark
#   on the light classes and light on the dark ones, so they show on both
#
# inputs: maps_print/<response>_qrf_8857_fig45.tif and
#   prediction_sample_5km.parquet (05_prepare_map_sample.R, in
#   paths$figures/data); fig04_05_map_breaks.csv (paths$tables);
#   <response>_aoa_8857_5km.tif (derived/aoa);
#   <response>_depth_test_8857_5km.tif (derived/depth_test)
# outputs: paths$figures/fig04_predicted_median, fig05_prediction_uncertainty,
#   figs02_depth_change and figs03_similar_samples (.png and .pdf);
#   paths$tables/fig05_width_breaks.csv

library(terra)
library(sf)
library(dplyr)
library(readr)
library(tibble)
library(ggplot2)
library(patchwork)
library(ragg)
library(arrow)

source(file.path(getOption("soil_fungi.root", "."), "scripts/00_config.R"))
source(file.path(getOption("soil_fungi.root", "."), "scripts/functions/figure_common.R"))

options(scipen = 999)
sf::sf_use_s2(FALSE)

# control --------------------------------------------------------------------

fig_height_mm <- 169
# the hatching: stripes of hatch_width pixels, one in each hatch_period (at
# 600 dpi, 0.13 mm of each 0.51 mm)
hatch_period <- 12
hatch_width <- 3
hatch_dark <- "#30383B"
hatch_light <- "#FFFFFF"
# width of the 90 % interval: number of classes and their ramp, light to dark
# brown
n_class <- 7
width_colors <- c("#FBF3E6", "#F0DFC0", "#DFC18E", "#C99C59", "#AA7537", "#825128", "#583521")
# support: the land outside in orange, inside from light to dark blue
col_outside <- "#C9661E"
lpd_colors <- c("#C3DDEE", "#8FBAD6", "#5A90B5", "#326789", "#173F5B")
lpd_cuts <- c(5, 15, 40, 100)
lpd_labels <- c("outside the area of applicability", "1 to 4", "5 to 14", "15 to 39", "40 to 99", "100 or more")

# change with equal depth, in widths of the 50 % interval: brown lower, teal
# higher, the middle class warm so it differs from the grey of no prediction
depth_cuts <- c(-0.5, -0.25, -0.1, 0.1, 0.25, 0.5)
depth_colors <- c("#8C510A", "#BF812D", "#DFC27D", "#EFECE4", "#80CDC1", "#35978F", "#01665E")
depth_labels <- c("< \u22120.5", "\u22120.5 to \u22120.25", "\u22120.25 to \u22120.1", "\u22120.1 to 0.1",
                  "0.1 to 0.25", "0.25 to 0.5", "> 0.5")

f_map <- stats::setNames(file.path(dir_fig_data, "maps_print", paste0(targets, "_qrf_8857_fig45.tif")), targets)
f_aoa <- stats::setNames(file.path(project_root, "derived", "aoa", paste0(targets, "_aoa_8857_5km.tif")), targets)
f_depth <- stats::setNames(
  file.path(project_root, "derived", "depth_test", paste0(targets, "_depth_test_8857_5km.tif")), targets
)
f_breaks <- file.path(paths$tables, "fig04_05_map_breaks.csv")
f_sample <- file.path(dir_fig_data, "prediction_sample_5km.parquet")
stop_if_missing(c(f_map, f_aoa, f_breaks, f_sample, f_depth))

t1 <- Sys.time()

# functions --------------------------------------------------------------------

lum <- function(col) {
  z <- grDevices::col2rgb(col) / 255
  0.2126 * z[1, ] + 0.7152 * z[2, ] + 0.0722 * z[3, ]
}

# diagonal stripes on the cells of out: the classes n + 1 (dark) and n + 2
# (light) of the colours; cells in rows, as the values of terra
hatch_cells <- function(cls, out, nc, colors) {
  i <- seq_along(cls) - 1L
  k <- which(out & !is.na(cls) & (i %/% nc + i %% nc) %% hatch_period < hatch_width)
  cls[k] <- length(colors) + ifelse(lum(colors)[cls[k]] > 0.5, 1L, 2L)
  cls
}

# legend strip: a block per class, the breaks at the joints, a thicker tick
# at 0
legend_strip <- function(colors, labels, zero = 0) {
  n <- length(colors)
  ticks <- data.frame(x = seq_along(labels), lab = labels)
  leg <- ggplot2::ggplot(data.frame(i = seq_len(n), color = colors)) +
    ggplot2::geom_rect(ggplot2::aes(xmin = i - 1, xmax = i, ymin = 0, ymax = 0.22, fill = color)) +
    ggplot2::scale_fill_identity() +
    ggplot2::geom_segment(data = ticks, ggplot2::aes(x = x, xend = x, y = 0, yend = -0.07),
                          linewidth = 0.15, colour = col_tick) +
    ggplot2::geom_text(data = ticks, ggplot2::aes(x = x, y = -0.22, label = lab),
                       size = 2.15, colour = col_text) +
    ggplot2::coord_cartesian(xlim = c(-0.05, n + 0.05), ylim = c(-0.42, 0.25), expand = FALSE, clip = "off") +
    ggplot2::theme_void()
  if (zero > 0) {
    leg <- leg + ggplot2::annotate("segment", x = zero, xend = zero, y = 0.22, yend = -0.075,
                                   linewidth = 0.4, colour = "#30383B")
  }
  leg
}

# one row of keys for the whole figure: a swatch and its text; hatch TRUE
# draws the stripes; heading: a line above the swatches, from x_heading
key_row <- function(keys, heading = NULL, x_heading = 1) {
  p <- ggplot2::ggplot(keys) +
    ggplot2::geom_rect(ggplot2::aes(xmin = x, xmax = x + 5, ymin = 0, ymax = 1, fill = color)) +
    ggplot2::scale_fill_identity() +
    ggplot2::geom_text(ggplot2::aes(x = x + 6.2, y = 0.5, label = label), hjust = 0, size = 2.15, colour = col_text) +
    ggplot2::coord_cartesian(xlim = c(0, 180), ylim = c(-0.4, if (is.null(heading)) 1.4 else 3), expand = FALSE,
                             clip = "off") +
    ggplot2::theme_void()
  if (!is.null(heading)) {
    p <- p + ggplot2::annotate("text", x = x_heading, y = 2.1, label = heading, hjust = 0, size = 2.15,
                               colour = col_text)
  }
  for (k in which(keys$hatch)) {
    # 5 x 2 mm at 600 dpi
    m <- hatch_cells(rep(1L, 118 * 47), rep(TRUE, 118 * 47), 118, keys$color[k])
    img <- native_map(m, c(keys$color[k], hatch_dark, hatch_light), 47, 118)
    p <- p + ggplot2::annotation_raster(img, keys$x[k], keys$x[k] + 5, 0, 1, interpolate = FALSE)
  }
  p
}

map_panel <- function(img, legend, title) {
  p <- map_base(img, base) +
    ggplot2::labs(title = title) +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 8, margin = ggplot2::margin(b = 3)))
  if (is.null(legend)) p else p / legend + patchwork::plot_layout(heights = c(1, 0.12))
}

assemble <- function(panels, keys, height = 0.022) {
  patchwork::wrap_plots(patchwork::wrap_plots(panels, ncol = 2), keys, ncol = 1, heights = c(1, height)) &
    ggplot2::theme(plot.margin = ggplot2::margin(2, 2, 2, 2))
}

# data ----------------------------------------------------------------------------

base <- map_layers()
breaks <- read_csv_pt(f_breaks)
if (!setequal(breaks$target_var, targets)) stop("responses of the table of breaks")

# the breaks of a band and response, from the labels of the classes: the last
# number of each class but the open one at the end
breaks_of <- function(band, target) {
  d <- breaks[breaks$band == band & breaks$target_var == target, ]
  d <- d[order(d$class), ]
  num <- regmatches(d$label, gregexpr("-?[0-9][0-9.,]*", d$label))
  b <- as.numeric(gsub(",", "", vapply(num[-nrow(d)], function(x) x[length(x)], character(1))))
  if (anyNA(b) || is.unsorted(b, strictly = TRUE)) stop(band, " ", target, ": breaks not read")
  # with the minus sign
  list(b = b, colors = d$color, labels = gsub("^-", "\u2212", vapply(num[-nrow(d)], function(x) x[length(x)],
                                                                     character(1))))
}

# width of the 90 % interval in the unit of the figures: breaks at the
# quantiles that split the land in n_class equal parts, rounded to the
# coarsest step that keeps them distinct (nice_breaks of
# 06_figures4_5_7_maps.R), labels with one number of decimals, and the share
# of the land in each class
width_breaks <- function(target) {
  cols <- paste0(target, c("_q05", "_q95"))
  s <- arrow::read_parquet(f_sample, col_select = dplyr::all_of(cols))
  v <- (s[[cols[2]]] - s[[cols[1]]]) * scale_of(target)
  if (anyNA(v) || any(v < 0)) stop(target, ": width of the interval missing or negative")
  inner <- stats::quantile(v, seq_len(n_class - 1) / n_class, names = FALSE)
  step <- 10^(floor(log10(diff(stats::quantile(v, c(0.01, 0.99), names = FALSE)))) - 1)
  b <- inner
  for (u in step * c(10, 5, 2, 1, 0.5, 0.2, 0.1)) {
    b <- round(inner / u) * u
    if (!anyDuplicated(b)) break
  }
  if (is.unsorted(b, strictly = TRUE)) stop(target, ": breaks of the width not distinct")
  digits <- which(vapply(0:4, function(d) all(abs(round(b, d) - b) < 1e-9), logical(1)))[1] - 1
  lab <- formatC(b, format = "f", digits = if (is.na(digits)) 4 else digits, big.mark = ",")
  share <- tabulate(findInterval(v, b) + 1, nbins = n_class) / length(v)
  list(
    b = b, colors = width_colors, labels = lab,
    table = tibble::tibble(
      band = "width90", target_var = target, class = seq_len(n_class),
      label = c(paste0("< ", lab[1]), paste0(head(lab, -1), " \u2013 ", tail(lab, -1)),
                paste0("\u2265 ", lab[length(lab)])),
      color = width_colors, share_sample = round(100 * share, 1)
    )
  )
}

panels <- list(median = list(), width = list(), lpd = list(), depth = list())
breaks_width <- list()
for (t in targets) {
  i <- match(t, targets)
  r <- terra::rast(f_map[[t]])
  names(r) <- stat_names
  # share of the 5 km cells of each pixel outside the AOA, and their mean LPD
  a <- terra::resample(terra::rast(f_aoa[[t]])[[c("AOA", "LPD")]], r[[1]], method = "average")
  a <- terra::values(a)
  out <- !is.na(a[, "AOA"]) & a[, "AOA"] <= 0.5
  for (band in c("median", "width")) {
    # the mean width of the 250 m cells of a pixel is the difference between
    # the means of its two quantiles
    v <- if (band == "median") r[["median"]] else r[["q95"]] - r[["q05"]]
    v <- terra::values(v, mat = FALSE) * scale_of(t)
    b <- if (band == "median") breaks_of(band, t) else width_breaks(t)
    if (band == "width") breaks_width[[t]] <- b$table
    cls <- findInterval(v, b$b) + 1L
    cls[!is.finite(v)] <- NA_integer_
    img <- native_map(hatch_cells(cls, out, terra::ncol(r), b$colors), c(b$colors, hatch_dark, hatch_light),
                      terra::nrow(r), terra::ncol(r))
    title <- panel_title(t)
    if (band == "width") {
      # "a)  EcM-Lin, 90% interval width (lineages)"
      title <- sub(" (", ", 90% interval width (", title, fixed = TRUE)
      title <- sub("(%)", "(percentage points)", title, fixed = TRUE)
    }
    panels[[band]][[t]] <- map_panel(img, legend_strip(b$colors, b$labels, sum(which(b$b == 0))), title)
  }
  l <- a[, "LPD"]
  cls <- ifelse(is.na(l), NA_integer_, ifelse(out, 1L, findInterval(l, lpd_cuts) + 2L))
  img <- native_map(cls, c(col_outside, lpd_colors), terra::nrow(r), terra::ncol(r))
  panels$lpd[[t]] <- map_panel(img, NULL, paste0(letters[i], ")  ", resp_info$abbrev[i]))
  d <- terra::values(terra::resample(terra::rast(f_depth[[t]])[["shift_depth"]], r[[1]], method = "average"), mat = FALSE)
  cls <- findInterval(d, depth_cuts) + 1L
  cls[!is.finite(d)] <- NA_integer_
  img <- native_map(cls, depth_colors, terra::nrow(r), terra::ncol(r))
  panels$depth[[t]] <- map_panel(img, NULL, paste0(letters[i], ")  ", resp_info$abbrev[i]))
  rm(r, a, out, v, b, l, d, cls, img)
  gc()
}

# figures ----------------------------------------------------------------------------

keys_aoa <- tibble::tribble(
  ~x,  ~color,      ~hatch, ~label,
  1,   "#E6E8E9",   TRUE,   "outside the area of applicability",
  52,  col_land_na, FALSE,  "no prediction"
)
save_figure_pair(assemble(panels$median, key_row(keys_aoa)), "fig04_predicted_median", fig_height_mm)
save_figure_pair(assemble(panels$width, key_row(keys_aoa)), "fig05_prediction_uncertainty", fig_height_mm)
keys_lpd <- tibble::tibble(
  x = c(1, 48, 67, 87, 108, 129, 154),
  color = c(col_outside, lpd_colors, col_land_na),
  hatch = FALSE,
  label = c(lpd_labels, "no prediction")
)
keys_lpd <- key_row(keys_lpd, "inside, number of similar training samples", 48)
save_figure_pair(assemble(panels$lpd, keys_lpd, 0.05), "figs03_similar_samples", 146)

keys_depth <- tibble::tibble(
  x = c(1, 19, 45, 71, 94, 116, 138, 153),
  color = c(depth_colors, col_land_na),
  hatch = FALSE,
  label = c(depth_labels, "no prediction")
)
keys_depth <- key_row(keys_depth, "change beyond the overall level, in widths of the 50% prediction interval of the original map")
save_figure_pair(assemble(panels$depth, keys_depth, 0.05), "figs02_depth_change", 146)

# breaks of the width -----------------------------------------------------------------

breaks_width <- dplyr::bind_rows(breaks_width)
write_table(breaks_width, "fig05_width_breaks.csv")
# expected: seven classes per response, each with 6 to 26 % of the land
print(breaks_width %>% dplyr::select(target_var, class, label, share_sample), n = Inf)

message("figures: ", paths$figures)
message("elapsed: ", format(Sys.time() - t1))
