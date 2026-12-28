rm(list = ls())
gc()

# Two checks reported in the Results and in Text S5: the decline of the EcM
# metrics at host sites without the samples of unknown host status, and the
# biomes of the land with high fungal diversity and a high unidentified fraction.
#
# method:
# - ratio: the calculation of 13_host_plants.R: break of all the samples
#   kept fixed, slope above it by weighted least squares (w_decluster), host
#   sites over the reference set, 95 % interval from the bootstrap of the 2
#   degree blocks. The reference is all the samples (check) or
#   the samples of known status (host or no host)
# - shares: classes of the bivariate map (terciles of the predicted median over all the
#   250 m cells) on the systematic sample of 5 km, equal area
#
# inputs: samples_host.csv and slope_ratio.csv (13_host_plants.R, in
#   paths$tables/host_plants); prediction_sample_5km.parquet and
#   prediction_distribution_250m.parquet (05_prepare_map_sample.R);
#   surface_bivariate_pairs.csv (11_numbers_in_text.R)
# outputs (paths$tables):
#   host_ratio_known_status.csv: response, temperature, reference set,
#     samples, blocks, slopes, ratio and interval
#   high_dark_high_diversity_by_biome.csv: biome, cells, share of the
#     high-high area, share of the biome in that area (%)

library(dplyr)
library(readr)
library(tibble)
library(arrow)

source(file.path(getOption("soil_fungi.root", "."), "scripts/00_config.R"))
source(file.path(getOption("soil_fungi.root", "."), "scripts/functions/figure_common.R"))

options(scipen = 999)

# control --------------------------------------------------------------------

n_boot <- 1000
nseed <- 666
n_model_samples <- 4130
n_unknown <- 773
# the pairs response x temperature of the text
pairs_tab <- tibble::tribble(
  ~variable,            ~temperature,
  "ecm_lineage_q0",     "chelsa_bio08",
  "ecm_lineage_q0",     "chelsa_bio10",
  "ecm_am_logratio",    "chelsa_bio10",
  "ecm_sapro_logratio", "chelsa_bio10"
)
# tropical moist, dry and coniferous forests and tropical savannas
tropical_codes <- c(1, 2, 3, 7)
host_file <- function(f) file.path(paths$tables, "host_plants", f)
t1 <- Sys.time()

# ratio without the unknown samples --------------------------------------------

# as in 13_host_plants.R
seg_terms <- function(x, k) cbind(1, pmin(x - k, 0), pmax(x - k, 0))
slope_above <- function(x, y, w, k) {
  sw <- sqrt(w)
  stats::lm.fit(seg_terms(x, k) * sw, y * sw)$coefficients[[3]]
}
boot_rows <- function(rows) {
  unlist(rows[sample.int(length(rows), replace = TRUE)], use.names = FALSE)
}

smp_host <- read_csv_pt(stop_if_missing(host_file("samples_host.csv")))
ratio_ref <- read_csv_pt(stop_if_missing(host_file("slope_ratio.csv")))
if (nrow(smp_host) != n_model_samples || sum(smp_host$host_any == "unknown") != n_unknown) {
  stop("samples_host.csv is not the expected one")
}
reference_sets <- list(
  all_samples = rep(TRUE, nrow(smp_host)),
  known_status = smp_host$host_any != "unknown"
)
one_ratio <- function(v, tv, set_name) {
  set.seed(nseed)
  d <- smp_host[reference_sets[[set_name]], ]
  xx <- d[[tv]]
  yy <- d[[v]]
  ww <- d$w_decluster
  hh <- d$host_any == "ecm"
  k <- ratio_ref$break_fixed[ratio_ref$variable == v & ratio_ref$temperature == tv]
  rows <- split(seq_len(nrow(d)), d$spatial_block)
  two <- function(i) {
    h <- i[hh[i]]
    c(slope_above(xx[i], yy[i], ww[i], k), slope_above(xx[h], yy[h], ww[h], k))
  }
  est <- two(seq_len(nrow(d)))
  bt <- vapply(seq_len(n_boot), function(b) two(boot_rows(rows)), numeric(2))
  ci <- stats::quantile(bt[2, ] / bt[1, ], c(0.025, 0.975), na.rm = TRUE, names = FALSE)
  tibble::tibble(
    variable = v, temperature = tv, reference = set_name,
    n_reference = nrow(d), n_host = sum(hh), n_blocks = length(rows), break_fixed = k,
    above_reference = est[1], above_host = est[2],
    ratio = est[2] / est[1], ratio_lo = ci[1], ratio_hi = ci[2]
  )
}
ratio_tab <- dplyr::bind_rows(lapply(names(reference_sets), function(set_name) {
  dplyr::bind_rows(lapply(seq_len(nrow(pairs_tab)), function(j) {
    one_ratio(pairs_tab$variable[j], pairs_tab$temperature[j], set_name)
  }))
}))

# the estimates with all the samples are those of 13_host_plants.R (samples_host.csv has
# 4 decimals, so a small difference is expected); the interval has other seeds
chk <- ratio_tab %>%
  dplyr::filter(reference == "all_samples") %>%
  dplyr::inner_join(ratio_ref %>% dplyr::select(variable, temperature, ratio_expected = ratio),
                    by = c("variable", "temperature"))
if (nrow(chk) != nrow(pairs_tab) || max(abs(chk$ratio - chk$ratio_expected)) > 0.002) {
  stop("the ratios with all the samples differ from slope_ratio.csv")
}
write_table(ratio_tab, "host_ratio_known_status.csv", digits = 4)

# where the high-high land lies -------------------------------------------------

smp <- arrow::read_parquet(
  stop_if_missing(file.path(dir_fig_data, "prediction_sample_5km.parquet")),
  col_select = c("biome_code", "biome", "fungi_q1_median", "dark_genus_frac_median")
)
dist <- arrow::read_parquet(stop_if_missing(file.path(dir_fig_data, "prediction_distribution_250m.parquet")))
upper_tercile <- function(target) {
  stats::quantile(dist_values(dist, target, "median") * scale_of(target), 2 / 3, names = FALSE)
}
is_high <- smp$fungi_q1_median * scale_of("fungi_q1") >= upper_tercile("fungi_q1") &
  smp$dark_genus_frac_median * scale_of("dark_genus_frac") >= upper_tercile("dark_genus_frac")
share_high <- 100 * mean(is_high)

by_biome <- smp %>%
  dplyr::mutate(high = is_high) %>%
  dplyr::group_by(biome_code, biome) %>%
  dplyr::summarise(cells = dplyr::n(), cells_high = sum(high), .groups = "drop") %>%
  dplyr::mutate(
    share_of_high_area = 100 * cells_high / sum(cells_high),
    share_of_biome = 100 * cells_high / cells
  ) %>%
  dplyr::arrange(dplyr::desc(cells_high))
write_table(by_biome, "high_dark_high_diversity_by_biome.csv", digits = 4)
share_tropical <- sum(by_biome$share_of_high_area[by_biome$biome_code %in% tropical_codes])

# the area is the one of the bivariate classes
pair_ref <- read_csv_pt(stop_if_missing(file.path(paths$tables, "surface_bivariate_pairs.csv"))) %>%
  dplyr::filter(x == "dark_genus_frac", y == "fungi_q1", ix == 3, iy == 3)
if (nrow(pair_ref) != 1 || abs(pair_ref$share - share_high) > 0.01) {
  stop("the high-high area differs from surface_bivariate_pairs.csv")
}

# check -----------------------------------------------------------------------

print(as.data.frame(ratio_tab %>% dplyr::select(variable, temperature, reference, n_reference, n_blocks,
                                                ratio, ratio_lo, ratio_hi)), digits = 3)
print(as.data.frame(by_biome %>% dplyr::select(biome, share_of_high_area, share_of_biome)), digits = 3)
message("high-high area: ", round(share_high, 2), " % of the land; tropical forests and savannas: ",
        round(share_tropical, 2), " % of it")
message("elapsed: ", format(Sys.time() - t1))
