rm(list = ls()); gc()

# numbers of the article on the signs of EcM:AM, the width of the prediction
# intervals, sequencing depth and the area of applicability (AOA) that the
# tables of 17_depth_maps.R and 18_area_of_applicability.R do not give
# (Results; Texts S1 and S3). No model is fitted here.
#
# sections and definitions:
# - signs: EcM:AM over the land (prediction_sample_5km.parquet, one 250 m cell
#   in each 5 km). Four classes that add to 100 %: more EcM, more AM, equal reads (0)
#   and the value of the samples without either guild. The zero replacement
#   gave the 93 samples without either guild three values (91, 1 and 1
#   samples), so a cell is in the last class when its median is one of the
#   three (neither_tol: the responses are rounded to 4 decimals in the
#   models). In each
#   class, the share of the cells whose 50 % interval has both signs
#   (q25 < 0 < q75)
# - width: the width of the 90 % interval (q95 - q05) over the same cells:
#   median, Spearman with the predicted median, and the place of a biome in
#   the order of the median widths (biomes with 1 % of the land or more)
# - depth_maps: the 5 km maps at equal depth (two seeds) against the
#   published ones: Spearman, land inside the published 50 % and 90 %
#   intervals without removing the overall shift; the maps of the raw counts
#   without the 414 samples of fewer reads against the published ones; the
#   four classes of EcM:AM. At equal depth the value of the samples without
#   either guild is a narrow range (neither_equal), because the replacement
#   changes a little between the ten draws
# - depth_regions: change of EcM-Lin beyond the overall shift, in deserts and
#   tundra, from the ecoregions of 17_depth_maps.R
# - depth_samples: the samples at equal depth (mean of the ten draws)
#   against the raw counts: change by group of detected guilds, biome
#   medians, signs of EcM:AM; spatial structure of depth (intraclass
#   correlation of log10 of the reads among the 2-degree blocks, one-way
#   random effects) and its Spearman with the 146 covariates
# - holdout_aoa: the test samples of the 100 hold-outs against the AOA:
#   DI of each one to the training samples of its own run, in the predictor
#   space of the final model (weights: its importance, negative to 0;
#   or equal weights), against the threshold of the AOA; and the land inside
#   with the threshold that the hold-outs would give (75 % quantile + 1.5
#   IQR of these DI, at most their maximum)
# the table written (below) has the numbers as they are in the manuscript:
#   each one must agree with the value computed here, rounded to the same
#   decimals. rule "=": rounds to it; "<", ">": the text says less than or
#   more than. Values without a written number are kept as information
#
# inputs: prediction_sample_5km.parquet (paths$figures/data);
#   derived/depth_test (17_depth_maps.R) and derived/aoa
#   (18_area_of_applicability.R); fig01_samples_biomes.csv and
#   fig08_predictor_importance.csv (paths$tables); pred_obs_full.csv of the
#   spatial hold-out (paths$models_holdout); rarefied_responses.parquet and
#   responses_glosed.csv (paths$responses); covariates_glosed_250m.csv
#   (paths$model_table)
# output (paths$tables): numbers_depth_applicability.csv: section, key,
#   response, item, value, unit, written, digits, rule, agrees
# a few minutes with 6 processes (one per response), a few GB each

library(terra)
library(dplyr)
library(readr)
library(tibble)
library(arrow)
library(matrixStats)

source(file.path(getOption("soil_fungi.root", "."), "scripts/00_config.R"))
source(file.path(getOption("soil_fungi.root", "."), "scripts/functions/figure_common.R"))

options(scipen = 999)

# control --------------------------------------------------------------------

n_workers <- min(n_cores, 6)
log_ratios <- resp_info$target_var[resp_info$kind == "diverging"]
# EcM:AM of the samples without either guild, in the raw counts (the first in
# 91 of the 93) and at equal depth (range of the mean of the ten draws)
neither_values <- c(-0.34452, -0.23157, -0.74184)
neither_tol <- 0.00012
neither_equal <- c(-0.0008, 0.0018)
zero_tol <- 1e-9
min_land_share <- 0.01
n_modelled <- 4130
n_covariates <- 146

f_sample <- file.path(dir_fig_data, "prediction_sample_5km.parquet")
f_depth <- stats::setNames(
  file.path(project_root, "derived", "depth_test", paste0(targets, "_depth_test_8857_5km.tif")), targets
)
f_regions <- file.path(project_root, "derived", "depth_test", "depth_test_ecoregions.csv")
f_aoa <- stats::setNames(file.path(project_root, "derived", "aoa", paste0(targets, "_aoa_8857_5km.tif")), targets)
f_thresholds <- file.path(project_root, "derived", "aoa", "aoa_thresholds.csv")
f_modelled <- file.path(paths$tables, "fig01_samples_biomes.csv")
f_importance <- file.path(paths$tables, "fig08_predictor_importance.csv")
f_pred_obs <- stats::setNames(file_holdout(targets, "pred_obs", "pred_obs_full.csv"), targets)
f_equal_depth <- file.path(paths$responses, "rarefaction", "rarefied_responses.parquet")
stop_if_missing(c(f_sample, f_depth, f_regions, f_aoa, f_thresholds, f_modelled, f_importance, f_pred_obs,
                  f_equal_depth, file_responses, file_covariates))

deserts <- "Deserts & Xeric Shrublands"
conifers <- "Temperate Conifer Forests"
mediterranean <- "Mediterranean Forests, Woodlands & Scrub"
steppes <- "Temperate Grasslands, Savannas & Shrublands"
savannas <- "Tropical & Subtropical Grasslands, Savannas & Shrublands"
moist <- "Tropical & Subtropical Moist Broadleaf Forests"
cold <- c("Tundra", "Boreal Forests/Taiga")

# the numbers as written in the manuscript (main text and Texts S1 and S3)
written <- tibble::tribble(
  ~key,                      ~response,   ~written, ~digits, ~rule,
  "share_more_ecm",          "EcM:AM",    70.7,     1,       "=",
  "share_more_am",           "EcM:AM",    9.4,      1,       "=",
  "share_equal",             "EcM:AM",    1.0,      1,       "=",
  "share_neither",           "EcM:AM",    18.9,     1,       "=",
  "both_signs_more_ecm",     "EcM:AM",    47,       0,       "=",
  "both_signs_more_am",      "EcM:AM",    94,       0,       "=",
  "both_signs_neither",      "EcM:AM",    92,       0,       "=",
  "width_rho",               "EcM-Lin",   0.64,     2,       "=",
  "width_rho",               "Dark-Gen",  0.78,     2,       "=",
  "width_rho",               "EcM:Sap",   -0.17,    2,       "=",
  "width_rho",               "EcM:AM",    -0.21,    2,       "=",
  "width_median",            "EcM-Lin",   20,       0,       "=",
  "width_median",            "Div-q1",    272,      0,       "=",
  "width_rank_deserts",      "EcM-Lin",   1,        0,       "=",
  "width_rank_moist",        "EcM-Lin",   2,        0,       "=",
  "width_rank_deserts",      "Div-q1",    1,        0,       "=",
  "width_rank_steppes",      "EcM:AM",    1,        0,       "=",
  "width_rank_steppes",      "EcM:Sap",   1,        0,       "=",
  "rho_published_min",       "Div-q1",    0.95,     2,       "=",
  "rho_published_max",       "EcM-Lin",   0.99,     2,       "=",
  "inside_50_min",           "EcM-Lin",   83.7,     1,       "=",
  "inside_50_min",           "EcM:AM",    95.0,     1,       "=",
  "inside_50_min",           "EcM:Sap",   95.3,     1,       "=",
  "inside_50_min",           "Dark-Gen",  99.6,     1,       ">",
  "inside_50_min",           "Sim<97",    99.6,     1,       ">",
  "inside_50_min",           "Div-q1",    99.6,     1,       "=",
  "inside_90_min",           "EcM-Lin",   99.9,     1,       ">",
  "inside_90_min",           "EcM:AM",    99.9,     1,       ">",
  "inside_90_min",           "EcM:Sap",   99.9,     1,       ">",
  "inside_90_min",           "Dark-Gen",  99.9,     1,       ">",
  "inside_90_min",           "Sim<97",    99.9,     1,       ">",
  "inside_90_min",           "Div-q1",    99.9,     1,       ">",
  "without_414_level_max",   "EcM-Lin",   3,        0,       "<",
  "without_414_level_max",   "Dark-Gen",  3,        0,       "<",
  "without_414_level_max",   "Sim<97",    3,        0,       "<",
  "without_414_level_max",   "Div-q1",    3,        0,       "<",
  "without_414_level_max",   "EcM:AM",    0.07,     2,       "=",
  "without_414_level_max",   "EcM:Sap",   0.07,     2,       "<",
  "without_414_rho_min",     "Div-q1",    0.96,     2,       "=",
  "without_414_rho_max",     "EcM-Lin",   0.99,     2,       "=",
  "raw_5km_more_ecm",        "EcM:AM",    72.3,     1,       "=",
  "raw_5km_more_am",         "EcM:AM",    10.3,     1,       "=",
  "raw_5km_equal",           "EcM:AM",    1.2,      1,       "=",
  "raw_5km_neither",         "EcM:AM",    16.3,     1,       "=",
  "equal_5km_more_ecm",      "EcM:AM",    72.9,     1,       "=",
  "equal_5km_more_am",       "EcM:AM",    10.4,     1,       "=",
  "equal_5km_equal",         "EcM:AM",    0.1,      1,       "<",
  "equal_5km_neither",       "EcM:AM",    16.7,     1,       "=",
  "deserts_shift_min",       "EcM-Lin",   -14,      0,       "=",
  "deserts_shift_max",       "EcM-Lin",   -13,      0,       "=",
  "tundra_shift_min",        "EcM-Lin",   11,       0,       "=",
  "tundra_shift_max",        "EcM-Lin",   12,       0,       "=",
  "sample_change_abs",       "Dark-Gen",  0.1,      1,       "<",
  "sample_change_abs",       "Sim<97",    0.1,      1,       "<",
  "n_equal_depth",           "all",       3716,     0,       "=",
  "n_both_guilds",           "all",       2524,     0,       "=",
  "n_ecm_only",              "all",       957,      0,       "=",
  "n_no_ecm",                "all",       235,      0,       "=",
  "change_both_guilds",      "EcM:AM",    -0.02,    2,       "=",
  "change_both_guilds",      "EcM:Sap",   0.00,     2,       "=",
  "change_ecm_only",         "EcM:AM",    -3.2,     1,       "=",
  "change_no_ecm",           "EcM:Sap",   3.5,      1,       "=",
  "ecm_only_cold",           "all",       47,       0,       "=",
  "no_ecm_deserts",          "all",       50,       0,       "=",
  "conifers_deserts_raw",    "EcM-Lin",   10.0,     1,       "=",
  "conifers_deserts_equal",  "EcM-Lin",   10.4,     1,       "=",
  "mediterranean_deserts_raw",   "EcM-Lin", 10.0,   1,       "=",
  "mediterranean_deserts_equal", "EcM-Lin", 11.0,   1,       "=",
  "tropical_dry_raw_min",    "Div-q1",    2.8,      1,       "=",
  "tropical_dry_raw_max",    "Div-q1",    3.2,      1,       "=",
  "tropical_dry_equal_min",  "Div-q1",    2.5,      1,       "=",
  "tropical_dry_equal_max",  "Div-q1",    2.9,      1,       "=",
  "n_neither",               "EcM:AM",    93,       0,       "=",
  "n_neither_main_value",    "EcM:AM",    91,       0,       "=",
  "neither_value_equal",     "EcM:AM",    0.002,    3,       "=",
  "n_with_a_guild",          "EcM:AM",    3647,     0,       "=",
  "n_sign_changes",          "EcM:AM",    27,       0,       "=",
  "guild_share_deserts",     "all",       0.2,      1,       "=",
  "depth_icc",               "all",       0.31,     2,       "=",
  "depth_rho_covariates",    "all",       0.36,     2,       "=",
  "test_inside_model",       "Sim<97",    96.9,     1,       "=",
  "test_inside_model",       "Div-q1",    98.9,     1,       "=",
  "test_inside_equal",       "EcM:AM",    97.6,     1,       "=",
  "test_inside_equal",       "Div-q1",    99.1,     1,       "=",
  "land_inside_holdout",     "Sim<97",    90.3,     1,       "=",
  "land_inside_holdout",     "Div-q1",    98.4,     1,       "=",
  "test_median_di",          "Dark-Gen",  0.19,     2,       "=",
  "test_median_di",          "Div-q1",    0.25,     2,       "="
)

t1 <- Sys.time()

# functions --------------------------------------------------------------------

# one row of the table of results
num <- function(section, key, response, item, value, unit = "%") {
  tibble::tibble(section = section, key = key, response = response, item = item,
                 value = unname(as.numeric(value)), unit = unit)
}

# share of x in the four classes of EcM:AM; neither: logical, the cells at the
# value of the samples without either guild
am_classes <- function(x, neither) {
  100 * c(more_ecm = mean(x > zero_tol & !neither), more_am = mean(x < -zero_tol & !neither),
          equal = mean(abs(x) <= zero_tol & !neither), neither = mean(neither))
}

# TRUE where x is one of the three values of the samples without either guild
is_neither <- function(x) {
  out <- rep(FALSE, length(x))
  for (v in neither_values) out <- out | abs(x - v) < neither_tol
  out
}

# some columns of the pred_obs_full.csv of a response: the quantiles are empty
# in the training rows, which come first, and reading them all warns of the
# type guessed from those rows
read_pred_obs <- function(t, columns) {
  readr::read_delim(f_pred_obs[[t]], delim = ";", col_select = dplyr::all_of(columns),
                    show_col_types = FALSE, progress = FALSE)
}

# worker: all that comes from the large files of one response
response_numbers <- function(t) {
  ab <- resp_info$abbrev[match(t, resp_info$target_var)]
  k <- if (resp_info$unit[match(t, resp_info$target_var)] == "fraction") 100 else 1
  unit <- if (k == 100) "percentage points" else resp_info$unit[match(t, resp_info$target_var)]
  out <- list()

  # width of the 90 % interval over the land
  bands <- c("median", "q05", "q25", "q75", "q95")
  s <- arrow::read_parquet(f_sample, col_select = dplyr::all_of(c("biome", paste0(t, "_", bands))))
  med <- s[[paste0(t, "_median")]]
  width <- s[[paste0(t, "_q95")]] - s[[paste0(t, "_q05")]]
  if (anyNA(med) || anyNA(width)) stop(t, ": cells of the sample without prediction")
  land <- table(s$biome) / nrow(s)
  by_biome <- tapply(width, s$biome, stats::median)
  by_biome <- by_biome[names(land)[land >= min_land_share]]
  narrow <- rank(by_biome, ties.method = "min")
  wide <- rank(-by_biome, ties.method = "min")
  out$width <- dplyr::bind_rows(
    num("width", "width_rho", ab, "Spearman of the predicted median and the width",
        stats::cor(med, width, method = "spearman"), "rho"),
    num("width", "width_median", ab, "median width over the land", k * stats::median(width), unit),
    num("width", "width_over_median", ab, "median width over the median prediction",
        if (t %in% log_ratios) NA else stats::median(width) / stats::median(med), "ratio"),
    num("width", "width_rank_deserts", ab, "place of deserts, from the narrowest biome", narrow[deserts], "place"),
    num("width", "width_rank_moist", ab, "place of tropical moist forests, from the narrowest biome",
        narrow[moist], "place"),
    num("width", "width_rank_steppes", ab, "place of temperate grasslands, from the widest biome",
        wide[steppes], "place")
  )

  # signs of EcM:AM over the land
  if (t == "ecm_am_logratio") {
    neither <- is_neither(med)
    both <- s[[paste0(t, "_q25")]] < 0 & s[[paste0(t, "_q75")]] > 0
    cl <- am_classes(med, neither)
    more_ecm <- med > zero_tol & !neither
    more_am <- med < -zero_tol & !neither
    share_in <- function(i, biome) 100 * mean(!is.na(s$biome[i]) & s$biome[i] == biome)
    out$signs <- dplyr::bind_rows(
      num("signs", "share_more_ecm", ab, "land with more EcM than AM reads", cl["more_ecm"]),
      num("signs", "share_more_am", ab, "land with more AM than EcM reads", cl["more_am"]),
      num("signs", "share_equal", ab, "land with equal reads", cl["equal"]),
      num("signs", "share_neither", ab, "land at the values of the samples without either guild", cl["neither"]),
      num("signs", "both_signs_more_ecm", ab, "more EcM: 50% interval with both signs", 100 * mean(both[more_ecm])),
      num("signs", "both_signs_more_am", ab, "more AM: 50% interval with both signs", 100 * mean(both[more_am])),
      num("signs", "both_signs_neither", ab, "neither: 50% interval with both signs", 100 * mean(both[neither])),
      num("signs", "neither_main_value", ab, "neither: cells at -0.34",
          100 * mean(abs(med[neither] - neither_values[1]) < neither_tol)),
      num("signs", "more_am_savannas", ab, "more AM: cells in tropical savannas", share_in(more_am, savannas)),
      num("signs", "more_am_deserts", ab, "more AM: cells in deserts", share_in(more_am, deserts)),
      num("signs", "neither_deserts", ab, "neither: cells in deserts", share_in(neither, deserts))
    )
  }
  rm(s, med, width)
  gc()

  # maps of the depth test (5 km)
  bands <- c("published", "q05", "q25", "q75", "q95", "raw", "raw_b", "equal", "equal_b")
  v <- terra::values(terra::rast(f_depth[[t]])[[bands]])
  v <- v[!is.na(v[, "published"]), , drop = FALSE]
  if (anyNA(v)) stop(t, ": cells of the depth test with a band missing")
  rho <- function(b) stats::cor(v[, "published"], v[, b], method = "spearman")
  inside <- function(b, lo, hi) 100 * mean(v[, b] >= v[, lo] & v[, b] <= v[, hi])
  # change of the mean of the map: difference (log-ratios) or %
  level <- function(b) {
    m <- mean(v[, b])
    m0 <- mean(v[, "published"])
    if (t %in% log_ratios) m - m0 else 100 * (m / m0 - 1)
  }
  equal <- c("equal", "equal_b")
  raw <- c("raw", "raw_b")
  rho_equal <- vapply(equal, rho, numeric(1))
  rho_raw <- vapply(raw, rho, numeric(1))
  in_50 <- vapply(equal, inside, numeric(1), lo = "q25", hi = "q75")
  in_90 <- vapply(equal, inside, numeric(1), lo = "q05", hi = "q95")
  level_raw <- vapply(raw, level, numeric(1))
  out$depth_maps <- dplyr::bind_rows(
    num("depth_maps", "rho_published_min", ab, "Spearman, equal depth and published, lower seed",
        min(rho_equal), "rho"),
    num("depth_maps", "rho_published_max", ab, "Spearman, equal depth and published, higher seed",
        max(rho_equal), "rho"),
    num("depth_maps", "inside_50_min", ab, "equal depth inside the published 50% interval, lower seed", min(in_50)),
    num("depth_maps", "inside_90_min", ab, "equal depth inside the published 90% interval, lower seed", min(in_90)),
    num("depth_maps", "without_414_level_max", ab, "change of the mean without the 414 samples, larger seed",
        max(abs(level_raw)), if (t %in% log_ratios) "log units" else "%"),
    num("depth_maps", "without_414_rho_min", ab, "Spearman, without the 414 samples and published, lower seed",
        min(rho_raw), "rho"),
    num("depth_maps", "without_414_rho_max", ab, "Spearman, without the 414 samples and published, higher seed",
        max(rho_raw), "rho")
  )
  if (t == "ecm_am_logratio") {
    cl_raw <- am_classes(v[, "raw"], is_neither(v[, "raw"]))
    cl_equal <- am_classes(v[, "equal"], v[, "equal"] >= neither_equal[1] & v[, "equal"] <= neither_equal[2])
    out$classes_5km <- dplyr::bind_rows(
      num("depth_maps", paste0("raw_5km_", names(cl_raw)), ab, paste("raw counts, class", names(cl_raw)), cl_raw),
      num("depth_maps", paste0("equal_5km_", names(cl_equal)), ab, paste("equal depth, class", names(cl_equal)),
          cl_equal)
    )
  }
  rm(v)
  gc()

  # test samples of the hold-outs against the AOA
  w <- importance[importance$target_var == t, ]
  po <- read_pred_obs(t, c("run", "sample_id", "data"))
  ids <- sort(unique(po$sample_id))
  x <- as.matrix(covariates[match(ids, covariates$sample_id), w$predictor])
  if (length(ids) != n_modelled || anyNA(x)) stop(t, ": samples or covariates missing")
  po$i <- match(po$sample_id, ids)
  runs <- split(po[, c("i", "data")], po$run)
  z <- scale(x)
  di_land <- terra::values(terra::rast(f_aoa[[t]])[["DI"]], mat = FALSE)
  di_land <- di_land[!is.na(di_land)]
  test_di <- function(weight) {
    d <- as.matrix(stats::dist(sweep(z, 2, weight, "*")))
    # mean distance between the training samples, without the diagonal
    d_mean <- sum(d) / (nrow(d) * (nrow(d) - 1))
    unlist(lapply(runs, function(r) {
      matrixStats::rowMins(d[r$i[r$data == "test"], r$i[r$data == "train"], drop = FALSE]) / d_mean
    }), use.names = FALSE)
  }
  thr <- thresholds[thresholds$target_var == t, ]
  thr <- stats::setNames(thr$threshold, thr$variant)
  di_model <- test_di(pmax(w$importance, 0))
  di_equal <- test_di(rep(1, nrow(w)))
  q <- stats::quantile(di_model, c(0.25, 0.75), names = FALSE)
  thr_holdout <- min(q[2] + 1.5 * (q[2] - q[1]), max(di_model))
  out$holdout <- dplyr::bind_rows(
    num("holdout_aoa", "test_inside_model", ab, "test samples inside the AOA, weights of the final model",
        100 * mean(di_model <= thr[["main"]])),
    num("holdout_aoa", "test_inside_equal", ab, "test samples inside the AOA, equal weights",
        100 * mean(di_equal <= thr[["equal"]])),
    num("holdout_aoa", "land_inside_holdout", ab, "land inside with the threshold of the hold-outs",
        100 * mean(di_land <= thr_holdout)),
    num("holdout_aoa", "test_median_di", ab, "median DI of the test samples", stats::median(di_model), "DI"),
    num("holdout_aoa", "land_median_di", ab, "median DI of the land", stats::median(di_land), "DI")
  )
  dplyr::bind_rows(out)
}

# data ---------------------------------------------------------------------------

modelled <- read_csv_pt(f_modelled) %>% dplyr::select(sample_id, biome)
raw_all <- read_csv_pt(file_responses) %>%
  dplyr::select(sample_id, reads_fungi, ecm_rel, am_rel, dplyr::all_of(targets)) %>%
  dplyr::inner_join(modelled, by = "sample_id")
covariates <- read_csv_pt(file_covariates)
importance <- read_csv_pt(f_importance) %>% dplyr::select(target_var, predictor, importance)
thresholds <- read_csv_pt(f_thresholds)
equal_depth <- arrow::read_parquet(f_equal_depth) %>%
  dplyr::group_by(sample_id) %>%
  dplyr::summarise(dplyr::across(dplyr::all_of(targets), mean), .groups = "drop")
if (nrow(modelled) != n_modelled || nrow(raw_all) != n_modelled) stop("samples: ", nrow(raw_all))

# large files, one process per response ------------------------------------------------

cl <- parallel::makeCluster(min(n_workers, length(targets)), type = "PSOCK")
tryCatch({
  parallel::clusterExport(cl, c(
    "resp_info", "log_ratios", "neither_values", "neither_tol", "neither_equal", "zero_tol", "min_land_share",
    "n_modelled", "f_sample", "f_depth", "f_aoa", "f_pred_obs", "deserts", "moist", "steppes", "savannas",
    "importance", "covariates", "thresholds", "num", "am_classes", "is_neither", "read_pred_obs"
  ))
  res_large <- parallel::parLapplyLB(cl, targets, response_numbers, chunk.size = 1)
}, finally = parallel::stopCluster(cl))
message(format(Sys.time(), "%H:%M:%S"), " maps and hold-outs of the six responses")

# regions ------------------------------------------------------------------------------

shift <- read_csv_pt(f_regions) %>%
  dplyr::filter(target_var == "ecm_lineage_q0", comparison %in% c("depth", "depth_b"), biome_code %in% c(11, 13)) %>%
  dplyr::group_by(biome_code, comparison) %>%
  dplyr::summarise(pct = 100 * sum(mean_deviation * n_cells) / sum(mean_level * n_cells), .groups = "drop")
if (nrow(shift) != 4) stop("ecoregions of the depth test: ", nrow(shift), " rows")
shift_of <- function(code) shift$pct[shift$biome_code == code]
res_regions <- dplyr::bind_rows(
  num("depth_regions", "deserts_shift_min", "EcM-Lin", "change beyond the shift in deserts, one seed",
      min(shift_of(13))),
  num("depth_regions", "deserts_shift_max", "EcM-Lin", "change beyond the shift in deserts, other seed",
      max(shift_of(13))),
  num("depth_regions", "tundra_shift_min", "EcM-Lin", "change beyond the shift in tundra, one seed",
      min(shift_of(11))),
  num("depth_regions", "tundra_shift_max", "EcM-Lin", "change beyond the shift in tundra, other seed",
      max(shift_of(11)))
)

# samples ------------------------------------------------------------------------------

# the samples with 1,158 reads or more, raw and at equal depth
d <- raw_all %>% dplyr::inner_join(equal_depth, by = "sample_id", suffix = c("", "_eq"))
has_ecm <- d$ecm_rel > 0
has_am <- d$am_rel > 0
median_change <- function(target, i) stats::median(d[[paste0(target, "_eq")]][i] - d[[target]][i])
# median change per sample, % of the raw value (samples above 0)
median_change_pct <- function(target) {
  i <- d[[target]] > 0
  100 * stats::median(d[[paste0(target, "_eq")]][i] / d[[target]][i] - 1)
}
biome_median <- function(column) tapply(d[[column]], d$biome, stats::median)
lin_raw <- biome_median("ecm_lineage_q0")
lin_eq <- biome_median("ecm_lineage_q0_eq")
div_raw <- biome_median("fungi_q1")
div_eq <- biome_median("fungi_q1_eq")
tropical_dry <- function(m) as.numeric(outer(m[c(savannas, moist)], m[c(steppes, deserts)], "/"))
# sign of EcM:AM, rounded so that a zero stays a zero
sign_of <- function(x) sign(round(x, 6))
any_guild <- has_ecm | has_am
changed <- sign_of(d$ecm_am_logratio) != sign_of(d$ecm_am_logratio_eq)
neither_all <- raw_all$ecm_rel == 0 & raw_all$am_rel == 0
in_deserts <- raw_all$biome == deserts

# depth: intraclass correlation among the blocks (one-way random effects,
# unbalanced) and Spearman with the covariates
blocks <- read_pred_obs("fungi_q1", c("sample_id", "spatial_block")) %>% dplyr::distinct()
if (nrow(blocks) != n_modelled) stop("blocks: ", nrow(blocks), " samples")
log_reads <- log10(raw_all$reads_fungi)
block <- blocks$spatial_block[match(raw_all$sample_id, blocks$sample_id)]
icc_of <- function(x, g) {
  n_g <- as.numeric(table(g))
  m_g <- as.numeric(tapply(x, g, mean))
  k <- length(n_g)
  n <- length(x)
  ms_between <- sum(n_g * (m_g - mean(x))^2) / (k - 1)
  ms_within <- sum((x - stats::ave(x, g))^2) / (n - k)
  n0 <- (n - sum(n_g^2) / n) / (k - 1)
  (ms_between - ms_within) / (ms_between + (n0 - 1) * ms_within)
}
layers <- read_stack_catalog()$layer
if (length(layers) != n_covariates) stop("layers of the catalog: ", length(layers))
x_all <- as.matrix(covariates[match(raw_all$sample_id, covariates$sample_id), layers])
# a covariate constant over the samples has no correlation (NA, with a warning)
rho_depth <- suppressWarnings(stats::cor(x_all, log_reads, method = "spearman", use = "pairwise.complete.obs"))[, 1]

res_samples <- dplyr::bind_rows(
  num("depth_samples", "sample_change_abs", "Dark-Gen", "median change per sample, absolute value",
      abs(median_change_pct("dark_genus_frac"))),
  num("depth_samples", "sample_change_abs", "Sim<97", "median change per sample, absolute value",
      abs(median_change_pct("frac_reads_below97"))),
  num("depth_samples", "n_equal_depth", "all", "modelled samples with 1,158 reads or more", nrow(d), "samples"),
  num("depth_samples", "n_both_guilds", "all", "with EcM and AM reads", sum(has_ecm & has_am), "samples"),
  num("depth_samples", "n_ecm_only", "all", "with EcM and without AM reads", sum(has_ecm & !has_am), "samples"),
  num("depth_samples", "n_no_ecm", "all", "without EcM reads", sum(!has_ecm), "samples"),
  num("depth_samples", "change_both_guilds", "EcM:AM", "median change, with EcM and AM reads",
      median_change("ecm_am_logratio", has_ecm & has_am), "log units"),
  num("depth_samples", "change_both_guilds", "EcM:Sap", "median change, with EcM and AM reads",
      median_change("ecm_sapro_logratio", has_ecm & has_am), "log units"),
  num("depth_samples", "change_ecm_only", "EcM:AM", "median change, with EcM and without AM reads",
      median_change("ecm_am_logratio", has_ecm & !has_am), "log units"),
  num("depth_samples", "change_no_ecm", "EcM:Sap", "median change, without EcM reads",
      median_change("ecm_sapro_logratio", !has_ecm), "log units"),
  num("depth_samples", "ecm_only_cold", "all", "tundra and taiga: samples with EcM and without AM reads",
      100 * mean((has_ecm & !has_am)[d$biome %in% cold])),
  num("depth_samples", "no_ecm_deserts", "all", "deserts: samples without EcM reads",
      100 * mean(!has_ecm[d$biome == deserts])),
  num("depth_samples", "conifers_deserts_raw", "EcM-Lin", "temperate conifer forests over deserts, raw",
      lin_raw[conifers] / lin_raw[deserts], "ratio"),
  num("depth_samples", "conifers_deserts_equal", "EcM-Lin", "temperate conifer forests over deserts, equal depth",
      lin_eq[conifers] / lin_eq[deserts], "ratio"),
  num("depth_samples", "mediterranean_deserts_raw", "EcM-Lin", "Mediterranean biome over deserts, raw",
      lin_raw[mediterranean] / lin_raw[deserts], "ratio"),
  num("depth_samples", "mediterranean_deserts_equal", "EcM-Lin", "Mediterranean biome over deserts, equal depth",
      lin_eq[mediterranean] / lin_eq[deserts], "ratio"),
  num("depth_samples", "tropical_dry_raw_min", "Div-q1",
      "tropical savannas and moist forests over temperate grasslands and deserts, raw, lowest",
      min(tropical_dry(div_raw)), "ratio"),
  num("depth_samples", "tropical_dry_raw_max", "Div-q1", "the same, raw, highest", max(tropical_dry(div_raw)), "ratio"),
  num("depth_samples", "tropical_dry_equal_min", "Div-q1", "the same, equal depth, lowest", min(tropical_dry(div_eq)),
      "ratio"),
  num("depth_samples", "tropical_dry_equal_max", "Div-q1", "the same, equal depth, highest", max(tropical_dry(div_eq)),
      "ratio"),
  num("depth_samples", "n_neither", "EcM:AM", "samples without either guild", sum(neither_all), "samples"),
  num("depth_samples", "n_neither_main_value", "EcM:AM", "of these, at -0.34",
      sum(abs(raw_all$ecm_am_logratio[neither_all] - neither_values[1]) < neither_tol), "samples"),
  num("depth_samples", "neither_value_equal", "EcM:AM", "median value of these samples at equal depth",
      stats::median(d$ecm_am_logratio_eq[!any_guild]), "log ratio"),
  num("depth_samples", "n_with_a_guild", "EcM:AM", "samples with at least one of the two guilds", sum(any_guild),
      "samples"),
  num("depth_samples", "n_sign_changes", "EcM:AM", "of these, with another sign at equal depth",
      sum(changed[any_guild]), "samples"),
  num("depth_samples", "guild_share_deserts", "all", "deserts: median share of EcM and AM in the fungal reads",
      100 * stats::median((raw_all$ecm_rel + raw_all$am_rel)[in_deserts])),
  num("depth_samples", "depth_icc", "all", "intraclass correlation of log10 reads among 2-degree blocks",
      icc_of(log_reads, block), "ICC"),
  num("depth_samples", "depth_rho_covariates", "all", "largest absolute Spearman of reads and a covariate",
      max(abs(rho_depth), na.rm = TRUE), "rho")
)

# against the text ---------------------------------------------------------------------

res <- dplyr::bind_rows(res_large, res_regions, res_samples)
if (anyDuplicated(res[, c("key", "response")])) stop("a key twice for the same response")
lost <- dplyr::anti_join(written, res, by = c("key", "response"))
if (nrow(lost) > 0) stop("written but not computed: ", paste(lost$key, lost$response, collapse = "; "))
res <- res %>%
  dplyr::left_join(written, by = c("key", "response")) %>%
  dplyr::mutate(
    agrees = dplyr::case_when(
      is.na(rule) ~ NA,
      is.na(value) ~ FALSE,
      rule == "=" ~ abs(value - written) <= 0.5 * 10^(-digits) + 1e-9,
      rule == "<" ~ value < written,
      rule == ">" ~ value > written
    ),
    value = round(value, 5)
  )
write_table(res, "numbers_depth_applicability.csv")

# check --------------------------------------------------------------------------------
# expected: every written number agrees

print(res %>% dplyr::select(section, key, response, value, unit, rule, written, agrees), n = Inf, width = Inf)
n_written <- sum(!is.na(res$agrees))
message("numbers of the text: ", n_written, ", agree: ", sum(res$agrees, na.rm = TRUE))
if (any(!res$agrees, na.rm = TRUE)) {
  message("DIFFERENT:")
  print(res %>% dplyr::filter(!agrees), n = Inf, width = Inf)
}
message("elapsed: ", format(Sys.time() - t1))
