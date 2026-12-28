rm(list = ls()); gc()

# area of applicability (AOA) of the six predicted maps, at 5 km: where do
# the maps rely on extrapolation? (Text S3; Figures 4, 5 and S3)
#
# method (Meyer & Pebesma 2021, doi:10.1111/2041-210X.13650), with
# functions/aoa_functions.R on top of CAST:
# - dissimilarity index (DI) of a cell: distance to the nearest training
#   sample in the space of the predictors of the final model, scaled by
#   the training data and weighted by the permutation importance of the
#   forest (%IncMSE, unscaled), over the mean distance between the training
#   samples
# - threshold: 75 % quantile plus 1.5 IQR of the DI of the training samples,
#   each to the nearest sample outside its fold in the cross-validation of
#   the final model (20 folds of 2-degree blocks x 10 repeats; each repeat is
#   one partition and the DI of the ten are pooled)
# - inside the AOA: DI <= threshold. Local point density (LPD, Schumacher et
#   al. 2025, doi:10.5194/gmd-18-10185-2025): training samples within the
#   threshold of the cell
# - the cells and the covariates are those of 17_depth_maps.R (5 km stack);
#   the training samples keep their 250 m values, as in the model. The table
#   aoa_training_cells.csv gives the DI of the 5 km cells that hold the
#   samples, which would be 0 if the 5 km mean changed nothing
# - the statements of the text on the maps (map_contrasts.R), with the
#   published maps, over all the land and only inside the AOA
# - the distance on the map to the nearest sample (great circle, as in
#   12_holdout_checks.R) against the AOA: land far from the samples is not
#   extrapolation when its environment was sampled elsewhere
# - the width of the 90 % interval of the maps inside and outside the AOA
# - sensitivity: the threshold without cross-validation (same DI), and the
#   DI with the scaled importance and with equal weights (own thresholds),
#   on one cell in sens_every
#
# inputs: <response>_model_bundle.rds (paths$models_final);
#   derived/depth_test_work/full (cells and covariates of 17_depth_maps.R:
#   run it first); maps_5km (paths$figures/data)
# outputs (derived/aoa/):
#   <response>_aoa_8857_5km.tif  bands DI, AOA (1 inside, 0 outside), LPD
#   n_outside_8857_5km.tif       number of the six responses outside
#   aoa_summary.csv              response: threshold, land inside,
#     sensitivity
#   aoa_n_outside.csv            land by number of responses outside
#   aoa_biomes.csv, aoa_ecoregions.csv  land inside, by response
#   aoa_distance.csv             land inside by distance to the nearest sample
#   aoa_interval_width.csv       width of the 90 % interval, inside and outside
#   aoa_contrasts.csv            the statements of the text, all the land and
#     inside the AOA
#   aoa_thresholds.csv, aoa_partitions.csv, aoa_weights.csv
#   aoa_training_cells.csv       DI of the 5 km cells with samples
#   aoa_info.csv                 date, versions, md5 of the inputs
#   aoa_maps.png                 maps of the AOA (a check)
# working folder: derived/aoa_work. A second run takes from it what is done;
#   it starts over when an input or a setting changes (run_key)
# cost: about 20 min with 28 processes

library(caret)
library(quantregForest)
library(CAST)
library(FNN)
library(matrixStats)
library(terra)
library(sf)
library(dplyr)
library(tidyr)
library(purrr)
library(readr)
library(tibble)
library(ggplot2)
library(foreach)
library(doParallel)
library(DescTools)
library(arrow)

source(file.path(getOption("soil_fungi.root", "."), "scripts/00_config.R"))
source(file.path(getOption("soil_fungi.root", "."), "scripts/functions/model_common.R"))
source(file.path(getOption("soil_fungi.root", "."), "scripts/functions/figure_common.R"))
source(file.path(getOption("soil_fungi.root", "."), "scripts/functions/map_contrasts.R"))
file_aoa_functions <- file.path(project_root, "scripts", "functions", "aoa_functions.R")
source(file_aoa_functions)

options(scipen = 999)

# control --------------------------------------------------------------------

res_map <- 5000
n_workers <- n_cores
# rows of each matrix product of the LPD (4,130 samples: ~170 MB for 5,000
# rows); fewer rows need less memory and give the same counts
lpd_rows <- 5000
# cells of each chunk where the LPD is also counted by CAST
n_check <- 5
# the sensitivity to the weights uses one cell in this many
sens_every <- 20
# rank correlations of the statements: one cell in this many (as in
# 17_depth_maps.R)
rank_every <- 20
n_published <- 4130
# mean radius of the Earth, km
earth_km <- 6371.0088
# to bump when the code of the DI changes: the stored results are made again
run_version <- 1

dir_cells <- file.path(project_root, "derived", "depth_test_work", "full")
dir_work <- file.path(project_root, "derived", "aoa_work")
dir_out <- file.path(project_root, "derived", "aoa")
file_run_key <- file.path(dir_work, "run_key.rds")
file_cells <- file.path(dir_cells, "cells.rds")
if (!file.exists(file_cells)) stop("run 17_depth_maps.R first (cells and covariates): ", dir_cells)
files_x <- list.files(file.path(dir_cells, "x"), pattern = "^x_[0-9]+[.]rds$", full.names = TRUE)
files_bundle <- stats::setNames(
  file.path(paths$models_final, targets, paste0(targets, "_model_bundle.rds")), targets
)
files_map <- stats::setNames(
  file.path(dir_fig_data, "maps_5km", paste0(targets, "_qrf_8857_5km.tif")), targets
)
stop_if_missing(c(files_bundle, files_map))

t1 <- Sys.time()

# functions --------------------------------------------------------------------

say <- function(...) message(format(Sys.time(), "%H:%M:%S"), " ", ...)
mins_since <- function(t0) round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)

# files are written as _part and renamed
save_local <- function(x, file) {
  part <- paste0(file, "_part")
  saveRDS(x, part, compress = FALSE)
  if (file.exists(file)) file.remove(file)
  if (!file.rename(part, file)) stop("could not rename ", part)
  invisible(file)
}

# worker: the training part of one response: weights, partitions, DI of the
# samples and thresholds
train_response <- function(job) {
  if (file.exists(job$file)) return("kept")
  b <- readRDS(job$file_bundle)
  mf <- b$model_fit
  vars <- setdiff(names(mf$trainingData), ".outcome")
  if (!setequal(vars, b$predictors) || !setequal(vars, rownames(mf$finalModel$importance))) {
    stop(job$target, ": predictors of the training data, the bundle and the forest differ")
  }
  train <- as.data.frame(mf$trainingData)[, vars, drop = FALSE]
  if (nrow(train) != n_published || length(b$samples) != n_published) stop(job$target, ": ", nrow(train), " samples")
  weights <- list(
    main = aoa_weights_rf(mf, vars, scaled = FALSE),
    scaled = aoa_weights_rf(mf, vars, scaled = TRUE),
    equal = aoa_weights_equal(vars)
  )
  parts <- aoa_partitions_caret(mf)
  td <- list(
    main = aoa_train_di(train, vars, weights$main$weight, parts, lpd = TRUE),
    scaled = aoa_train_di(train, vars, weights$scaled$weight, parts, lpd = FALSE),
    equal = aoa_train_di(train, vars, weights$equal$weight, parts, lpd = FALSE),
    no_cv = aoa_train_di(train, vars, weights$main$weight, NULL, lpd = FALSE)
  )
  save_local(list(target = job$target, samples = b$samples, td = td, weights = weights), job$file)
  "done"
}

# worker: DI, AOA and LPD of one chunk of cells for one response; the
# training part is read once and kept while the response is the same
predict_aoa <- function(job) {
  if (file.exists(job$file_out)) return("kept")
  if (!exists("w_key", envir = .GlobalEnv) || !identical(get("w_key", envir = .GlobalEnv), job$file_train)) {
    assign("w_train", readRDS(job$file_train)$td, envir = .GlobalEnv)
    assign("w_key", job$file_train, envir = .GlobalEnv)
  }
  td <- get("w_train", envir = .GlobalEnv)
  x <- readRDS(job$file_x)[, td$main$variables, drop = FALSE]
  r <- aoa_predict(x, td$main, lpd = TRUE, chunk_rows = lpd_rows, cast_rows = nrow(x), n_check = n_check)
  out <- cbind(DI = r$DI, AOA = r$AOA, LPD = r$LPD, DI_scaled = NA_real_, DI_equal = NA_real_)
  s <- seq(1, nrow(x), by = sens_every)
  for (v in c("scaled", "equal")) {
    out[s, paste0("DI_", v)] <- aoa_predict(x[s, , drop = FALSE], td[[v]], lpd = FALSE)$DI
  }
  save_local(out, job$file_out)
  "done"
}

# land inside by group (biome or ecoregion): cells of the group and % inside
share_by <- function(inside, group) {
  tibble::tibble(group = group, inside = inside) %>%
    dplyr::filter(!is.na(group)) %>%
    dplyr::group_by(group) %>%
    dplyr::summarise(n_cells = dplyr::n(), pct_inside = 100 * mean(inside), .groups = "drop")
}

# working folder: starts over when an input or a setting changes ----------------

run_key <- list(
  run_version = run_version,
  bundle_md5 = unname(tools::md5sum(files_bundle)),
  cells_md5 = unname(tools::md5sum(file_cells)),
  x_files = basename(files_x),
  x_bytes = file.size(files_x),
  functions_md5 = unname(tools::md5sum(file_aoa_functions)),
  sens_every = sens_every,
  cast = aoa_check_cast()
)
if (anyNA(unlist(run_key))) stop("md5 of an input not read")
if (!file.exists(file_run_key) || !identical(readRDS(file_run_key), run_key)) {
  if (dir.exists(dir_work)) unlink(dir_work, recursive = TRUE)
  ensure_dir(dir_work)
  save_local(run_key, file_run_key)
}
ensure_dir(file.path(dir_work, "train"))
ensure_dir(file.path(dir_work, "out"))
file_train <- stats::setNames(file.path(dir_work, "train", paste0(targets, "_train.rds")), targets)

# run --------------------------------------------------------------------------

cells <- readRDS(file_cells)
files_di <- list()
cl <- parallel::makeCluster(n_workers, type = "PSOCK")
tryCatch({
  parallel::clusterExport(cl, c(
    "lpd_rows", "n_check", "sens_every", "n_published", "save_local", "aoa_cast_min_version",
    "aoa_check_cast", "aoa_threshold", "aoa_weights_rf", "aoa_weights_equal", "aoa_check_partitions",
    "aoa_partitions_caret", "aoa_scale", "aoa_cast_traindi", "aoa_train_di", "aoa_cast_rows", "aoa_predict"
  ))
  invisible(parallel::clusterEvalQ(cl, {
    suppressPackageStartupMessages({
      library(dplyr)
      library(quantregForest)
      library(CAST)
      library(FNN)
      library(matrixStats)
    })
    NULL
  }))
  # the check of the LPD draws cells at random
  parallel::clusterSetRNGStream(cl, 666)

  t0 <- Sys.time()
  jobs <- lapply(targets, function(t) list(target = t, file_bundle = files_bundle[[t]], file = file_train[[t]]))
  st <- unlist(parallel::parLapplyLB(cl, jobs, train_response, chunk.size = 1))
  say("DI of the training samples: ", sum(st == "done"), " responses, ", sum(st == "kept"), " kept (",
      mins_since(t0), " min)")

  for (t in targets) {
    t0 <- Sys.time()
    ensure_dir(file.path(dir_work, "di", t))
    files_di[[t]] <- file.path(dir_work, "di", t, sub("^x_", "di_", basename(files_x)))
    jobs <- lapply(seq_along(files_x), function(i) {
      list(file_train = file_train[[t]], file_x = files_x[i], file_out = files_di[[t]][i])
    })
    st <- unlist(parallel::parLapplyLB(cl, jobs, predict_aoa, chunk.size = 1))
    say(resp_info$abbrev[match(t, resp_info$target_var)], ": ", sum(st == "done"), " chunks, ", sum(st == "kept"),
        " kept (", mins_since(t0), " min)")
  }
}, finally = parallel::stopCluster(cl))

# tables ------------------------------------------------------------------------

md <- read_model_data()
g5 <- grid_template(res_map)
xy <- sf::sf_project(from = "EPSG:4326", to = grid$crs, pts = as.matrix(md$support[, c("longitude", "latitude")]))
sample_cell <- terra::cellFromXY(g5, xy)

inside <- matrix(NA, nrow = nrow(cells), ncol = length(targets), dimnames = list(NULL, targets))
maps_all <- list()
files_raster <- stats::setNames(file.path(dir_work, "out", paste0(targets, "_aoa_8857_5km.tif")), targets)
tab <- list()
for (t in targets) {
  tr <- readRDS(file_train[[t]])
  p <- do.call(rbind, lapply(files_di[[t]], readRDS))
  if (nrow(p) != nrow(cells) || anyNA(p[, c("DI", "AOA", "LPD")])) stop(t, ": cells without DI")
  inside[, t] <- p[, "AOA"] == 1
  thr <- vapply(tr$td, `[[`, numeric(1), "threshold")
  s <- !is.na(p[, "DI_scaled"])
  tab$summary[[t]] <- tibble::tibble(
    target_var = t,
    abbrev = abbrev_of(t),
    predictors = length(tr$td$main$variables),
    threshold = thr[["main"]],
    pct_inside = 100 * mean(p[, "AOA"]),
    median_di = stats::median(p[, "DI"]),
    q95_di = stats::quantile(p[, "DI"], 0.95, names = FALSE),
    # the DI of the samples when held out: how far, in the predictors, the
    # cross-validation tested the model
    median_di_cv = stats::median(tr$td$main$trainDI),
    q95_di_cv = stats::quantile(tr$td$main$trainDI, 0.95, names = FALSE),
    median_lpd = stats::median(p[, "LPD"]),
    pct_lpd_under_10 = 100 * mean(p[, "LPD"] < 10),
    threshold_no_cv = thr[["no_cv"]],
    pct_inside_no_cv = 100 * mean(p[, "DI"] <= thr[["no_cv"]]),
    # the two sets of weights and the main one, on the same cells
    pct_inside_same_cells = 100 * mean(p[s, "AOA"]),
    pct_inside_scaled = 100 * mean(p[s, "DI_scaled"] <= thr[["scaled"]]),
    pct_inside_equal = 100 * mean(p[s, "DI_equal"] <= thr[["equal"]])
  )
  tab$thresholds[[t]] <- dplyr::bind_rows(lapply(names(tr$td), function(v) {
    a <- attr(tr$td[[v]], "aoa")
    tibble::tibble(
      target_var = t,
      variant = v,
      threshold = tr$td[[v]]$threshold,
      mean_distance = tr$td[[v]]$trainDist_avrgmean,
      n_partitions = nrow(a$partitions),
      threshold_partition_min = min(a$partitions$threshold_partition),
      threshold_partition_max = max(a$partitions$threshold_partition),
      n_untested = sum(a$partitions$n_untested),
      pct_training_above = 100 * mean(tr$td[[v]]$trainDI > tr$td[[v]]$threshold)
    )
  }))
  tab$partitions[[t]] <- attr(tr$td$main, "aoa")$partitions %>% dplyr::mutate(target_var = t, .before = 1)
  tab$weights[[t]] <- dplyr::bind_rows(tr$weights$main$table, tr$weights$scaled$table) %>%
    dplyr::mutate(target_var = t, .before = 1)
  tab$biomes[[t]] <- share_by(inside[, t], cells$biome_code) %>% dplyr::mutate(target_var = t, .before = 1)
  tab$ecoregions[[t]] <- share_by(inside[, t], cells$eco_id) %>% dplyr::mutate(target_var = t, .before = 1)
  # the 5 km cells that hold the samples
  i <- match(unique(sample_cell), cells$cell_5km)
  i <- i[!is.na(i)]
  tab$training_cells[[t]] <- tibble::tibble(
    target_var = t,
    n_cells = length(i),
    pct_inside = 100 * mean(p[i, "AOA"]),
    median_di = stats::median(p[i, "DI"]),
    q95_di = stats::quantile(p[i, "DI"], 0.95, names = FALSE),
    threshold = thr[["main"]]
  )
  map <- terra::rast(files_map[[t]])
  names(map) <- stat_names
  map <- terra::values(map[[c("median", "q05", "q95")]])[cells$cell_5km, ] * scale_of(t)
  if (anyNA(map)) stop(t, ": cells without the published map")
  maps_all[[t]] <- map[, "median"]
  # width of the 90 % interval outside over inside: in the median of the cells
  # and against the inside cells of the same class of predicted median (ten
  # classes), because the width follows the median in most responses
  width <- map[, "q95"] - map[, "q05"]
  med_class <- findInterval(map[, "median"], stats::quantile(map[, "median"], seq(0.1, 0.9, 0.1), names = FALSE))
  width_in <- tapply(width[inside[, t]], factor(med_class[inside[, t]], levels = 0:9), stats::median)
  ratio_class <- width[!inside[, t]] / width_in[as.character(med_class[!inside[, t]])]
  tab$interval_width[[t]] <- tibble::tibble(
    target_var = t,
    n_outside = sum(!inside[, t]),
    width90_inside = stats::median(width[inside[, t]]),
    width90_outside = stats::median(width[!inside[, t]]),
    ratio = width90_outside / width90_inside,
    ratio_same_median = stats::median(ratio_class[is.finite(ratio_class)]),
    spearman_di = stats::cor(p[s, "DI"], width[s], method = "spearman")
  )

  r <- terra::rast(g5, nlyrs = 3)
  m <- matrix(NA_real_, nrow = terra::ncell(r), ncol = 3)
  m[cells$cell_5km, ] <- p[, c("DI", "AOA", "LPD")]
  terra::values(r) <- m
  names(r) <- c("DI", "AOA", "LPD")
  terra::writeRaster(r, files_raster[[t]], datatype = "FLT4S", NAflag = nodata_out, gdal = gdal_opt, overwrite = TRUE)
  rm(p, r, m)
  gc()
  say(abbrev_of(t), ": ", round(tab$summary[[t]]$pct_inside, 1), " % of the land inside the AOA")
}
tab <- lapply(tab, dplyr::bind_rows)
tab$biomes <- tab$biomes %>%
  dplyr::rename(biome_code = group) %>%
  dplyr::left_join(biome_info %>% dplyr::select(biome_code, biome), by = "biome_code") %>%
  dplyr::mutate(share_land = 100 * n_cells / nrow(cells))
tab$ecoregions <- tab$ecoregions %>%
  dplyr::rename(eco_id = group) %>%
  dplyr::left_join(cells %>%
                     dplyr::distinct(eco_id, .keep_all = TRUE) %>%
                     dplyr::select(eco_id, eco_name, biome_code), by = "eco_id") %>%
  dplyr::mutate(share_land = 100 * n_cells / nrow(cells))

# responses outside in each cell
n_outside <- as.integer(rowSums(!inside))
k_outside <- 0:length(targets)
pct_outside <- vapply(k_outside, function(k) 100 * mean(n_outside == k), numeric(1))
tab$n_outside <- tibble::tibble(n_outside = k_outside, pct_land = pct_outside)
r <- g5
v <- rep(NA_integer_, terra::ncell(r))
v[cells$cell_5km] <- n_outside
terra::values(r) <- v
names(r) <- "n_outside"
file_n <- file.path(dir_work, "out", "n_outside_8857_5km.tif")
terra::writeRaster(r, file_n, datatype = "INT1U", NAflag = 255, overwrite = TRUE,
                   gdal = c("COMPRESS=DEFLATE", "TILED=YES"))

# distance on the map to the nearest sample and the AOA. The search runs on
# the unit sphere, where the chord grows with the arc, so the nearest sample
# is the same
unit_xyz <- function(ll) {
  a <- ll * pi / 180
  cbind(cos(a[, 2]) * cos(a[, 1]), cos(a[, 2]) * sin(a[, 1]), sin(a[, 2]))
}
ll <- sf::sf_project(from = grid$crs, to = "EPSG:4326", pts = terra::xyFromCell(g5, cells$cell_5km))
chord <- FNN::get.knnx(unit_xyz(as.matrix(md$support[, c("longitude", "latitude")])), unit_xyz(ll), k = 1)$nn.dist[, 1]
km <- 2 * earth_km * asin(pmin(chord / 2, 1))
tab$distance <- dplyr::bind_rows(lapply(list(c(0, 100), c(100, 250), c(250, 500), c(500, 1000), c(1000, Inf),
                                             c(0, 500), c(500, Inf), c(0, Inf)), function(b) {
  i <- which((km > b[1] | b[1] == 0) & km <= b[2])
  dplyr::bind_cols(
    tibble::tibble(km_from = b[1], km_to = b[2], n_cells = length(i), pct_land = 100 * length(i) / nrow(cells),
                   pct_inside_all = 100 * mean(n_outside[i] == 0)),
    tibble::as_tibble(as.list(100 * colMeans(inside[i, , drop = FALSE])))
  )
}))

# the statements of the text, all the land and inside the AOA
maps_in <- lapply(stats::setNames(targets, targets), function(t) ifelse(inside[, t], maps_all[[t]], NA_real_))
tab$contrasts <- contrast_sets(list(all_land = maps_all, inside_aoa = maps_in), cells$biome_code, rank_every) %>%
  dplyr::mutate(holds_inside = inside_aoa >= low & inside_aoa <= high)

# maps ---------------------------------------------------------------------------

file_png <- file.path(dir_work, "out", "aoa_maps.png")
grDevices::png(file_png, width = 2400, height = 2100, res = 200)
tryCatch({
  graphics::par(mfrow = c(4, 2))
  for (t in targets) {
    terra::plot(terra::rast(files_raster[[t]])[["AOA"]], type = "classes", levels = c("outside", "inside"),
                col = c("#C9661E", "#A9C9E2"), axes = FALSE, mar = c(0.2, 0.2, 1.6, 6),
                main = paste0(abbrev_of(t), ", ", round(tab$summary$pct_inside[tab$summary$target_var == t], 1),
                              " % inside"))
  }
  terra::plot(terra::rast(file_n), type = "classes", axes = FALSE, mar = c(0.2, 0.2, 1.6, 6),
              col = grDevices::hcl.colors(7, "YlOrBr", rev = TRUE), main = "responses outside")
}, finally = grDevices::dev.off())

# outputs --------------------------------------------------------------------------

info <- tibble::tribble(
  ~key,             ~value,
  "date",           format(Sys.time(), "%Y-%m-%d %H:%M"),
  "samples",        as.character(n_published),
  "cells_5km",      as.character(nrow(cells)),
  "bundles_md5",    paste(targets, run_key$bundle_md5, collapse = ", "),
  "functions_md5",  run_key$functions_md5,
  "processes",      as.character(n_workers),
  "R",              R.version.string,
  "CAST",           run_key$cast,
  "FNN",            as.character(utils::packageVersion("FNN")),
  "terra",          as.character(utils::packageVersion("terra"))
)
ensure_dir(dir_out)
save_table <- function(x, name) {
  x <- x %>% dplyr::mutate(dplyr::across(tidyselect::where(is.double), ~ round(.x, 5)))
  write_csv_project(x, file.path(dir_out, name))
}
for (nm in names(tab)) save_table(tab[[nm]], paste0("aoa_", nm, ".csv"))
save_table(info, "aoa_info.csv")
if (!all(file.copy(c(file_png, file_n, files_raster), dir_out, overwrite = TRUE))) stop("outputs not copied")
say("outputs: ", dir_out)

# check ------------------------------------------------------------------------------
# expected: thresholds of the partitions close to each other; the 5 km cells
# with samples almost all inside; 36 % of the land over 500 km from any
# sample (as in 12_holdout_checks.R); the column all_land of the contrasts equal to the
# column text

round_all <- function(x, d = 3) dplyr::mutate(x, dplyr::across(tidyselect::where(is.double), ~ round(.x, d)))
print(tab$summary %>% dplyr::select(-target_var) %>% round_all(), n = Inf, width = Inf)
print(tab$thresholds %>% round_all(4), n = Inf, width = Inf)
print(tab$training_cells %>% round_all(), n = Inf, width = Inf)
print(tab$n_outside %>% round_all(2), n = Inf)
print(tab$distance %>% round_all(1), n = Inf, width = Inf)
print(tab$interval_width %>% round_all(2), n = Inf, width = Inf)
print(tab$biomes %>%
        dplyr::mutate(abbrev = abbrev_of(target_var)) %>%
        dplyr::select(biome_code, biome, share_land, abbrev, pct_inside) %>%
        tidyr::pivot_wider(names_from = abbrev, values_from = pct_inside) %>%
        round_all(1), n = Inf, width = Inf)
print(tab$contrasts %>% dplyr::select(-id, -uses) %>% round_all(), n = Inf, width = Inf)
message("elapsed: ", format(Sys.time() - t1))
