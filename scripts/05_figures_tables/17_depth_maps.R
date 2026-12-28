rm(list = ls()); gc()

# depth test on the maps: does the variation of sequencing depth among the
# samples put a regional bias in the six predicted maps? (Text S1; Figure S2)
#
# method:
# - five forests per response, all with the predictors, the mtry and the
#   number of trees of the final model (03_modeling/02_fit_final_model.R):
#   published (the final model: 4,130 samples, raw values); raw and raw_b
#   (raw values of the 3,716 samples with 1,158 reads or more, two seeds);
#   equal and equal_b (mean of the ten draws of 04_rarefaction_check.R at
#   1,158 reads, same samples and seeds). equal against raw is the effect of
#   depth; raw_b against raw, the noise of the forest; raw against
#   published, the effect of the 414 samples left out
# - prediction on the 5 km stack (06_stack_5km.R), in the 5 km cells that
#   hold a cell of the sample of 05_prepare_map_sample.R (their biome and
#   ecoregion come from it). The final model is predicted there too, so
#   every comparison uses the same covariates; it is checked against the
#   mean of the 250 m map in each 5 km cell
# - depth moves the level of four responses. The question is what is left
#   after that, so each map is first brought to the level of the map it is
#   compared with (ratio of the means over the land; difference of the means
#   for the log ratios). What is left is the deviation, in the unit of the
#   response, summarized by ecoregion
#
# rule, set before the run: the map of a response stays with the raw counts
# when both are met:
# - contrasts: every statement of the text listed in contrast_info
#   (functions/map_contrasts.R) that uses the response holds with equalized
#   depth, with the two seeds
# - interval: in at least 95 % of the land, the prediction with equalized
#   depth, at the level of the raw one, is inside the 50 % interval (q25 to
#   q75) of the final model
#
# choices:
# - the six responses, although Dark-Gen and Sim<97 do not change with depth
#   at the samples: they show the size of the noise in a map without the
#   effect
# - ecoregions (WWF) as the regions, weighted by their area: the noise of
#   single cells averages out
# - a quick pass before the real one (one cell in 500, forests of 20 trees),
#   through the same code down to the figure, so an error shows in the first
#   minutes; its results are not kept
# - the predictors and the tuning of the final models are kept: a new
#   selection with the equalized values would mix the change of predictors
#   with that of depth
#
# inputs: <response>_model_bundle.rds (paths$models_final); the model table
#   (model_common.R); paths$responses/rarefaction/rarefied_responses.parquet;
#   data/stack_5km; prediction_sample_5km.parquet and maps_5km
#   (paths$figures/data)
# outputs (derived/depth_test/; units of the figures, fractions in %):
#   <response>_depth_test_8857_5km.tif  bands published, q05, q25, q75, q95
#     (final model), raw, raw_b, equal, equal_b (medians), shift_depth
#     and shift_noise (deviation of equal and of raw_b from raw, as a
#     fraction of the width of the 50 % interval of the final model)
#   depth_test_agreement.csv   response and comparison: correlation, overall
#     change, deviation by ecoregion, land inside the intervals, terciles
#   depth_test_biomes.csv      medians by biome in each version
#   depth_test_ecoregions.csv  deviation by ecoregion
#   depth_test_contrasts.csv   the statements of the text in each version
#   depth_test_rule.csv        the rule, by response
#   depth_test_info.csv        date, versions, samples, md5 of the inputs
#   depth_test_shifts.png      maps of shift_depth and shift_noise (a check)
# working folder: derived/depth_test_work (covariates in chunks, forests and
#   predictions, ~8 GB). A second run takes from it what is done and only
#   makes the tables again; it starts over when an input or a setting
#   changes (run_key). 18_area_of_applicability.R reads its cells
# cost: about 25 min with 28 processes

library(caret)
library(quantregForest)
library(DescTools)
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
library(arrow)

source(file.path(getOption("soil_fungi.root", "."), "scripts/00_config.R"))
source(file.path(getOption("soil_fungi.root", "."), "scripts/functions/model_common.R"))
source(file.path(getOption("soil_fungi.root", "."), "scripts/functions/figure_common.R"))
# the statements of the text (contrast_info) and tercile_class
source(file.path(getOption("soil_fungi.root", "."), "scripts/functions/map_contrasts.R"))

options(scipen = 999)

# control --------------------------------------------------------------------

res_map <- 5000
n_workers <- n_cores
# the tables keep whole maps in memory, ~6 GB per process
n_workers_tables <- min(n_cores, 6)
# cells per job: each job predicts them with the five forests of a response
chunk_rows <- 25000
n_trees <- 500
# the refits and their seeds; the published model is the final one
seeds <- c(raw = 666, raw_b = 667, equal = 666, equal_b = 667)
versions <- c("published", names(seeds))
# quick pass
quick_every <- 500
quick_trees <- 20
quick_chunk_rows <- 2000
# quantiles as in 01_predict_tiles.R and rounding of the model table
# (prepare_target)
probs <- c(median = 0.5, q05 = 0.05, q25 = 0.25, q75 = 0.75, q95 = 0.95)
round_digits <- 4
# rule: % of the land inside the 50 % interval
min_inside_50 <- 95
# biomes compared: those with at least this % of the land
min_biome_share <- 1
# modelled samples: all, and those that reach the equal depth
n_published <- 4130
n_rarefied <- 3716
# to bump when the code of the fits or of the predictions changes: the stored
# forests and predictions are then made again
run_version <- 1

# the maps compared: b is brought to the level of a
comparisons <- list(
  depth = c(a = "raw", b = "equal"),
  depth_b = c(a = "raw_b", b = "equal_b"),
  noise = c(a = "raw", b = "raw_b"),
  samples_left_out = c(a = "published", b = "raw"),
  grid_5km = c(a = "map_250m", b = "published")
)

dir_stack <- file.path(project_root, "data", paste0("stack_", res_label(res_map)))
file_catalog <- file.path(paths$stack, "catalog.csv")
file_catalog_5km <- file.path(dir_stack, "catalog.csv")
file_rarefied <- file.path(paths$responses, "rarefaction", "rarefied_responses.parquet")
files_bundle <- stats::setNames(
  file.path(paths$models_final, targets, paste0(targets, "_model_bundle.rds")), targets
)
file_sample <- file.path(dir_fig_data, "prediction_sample_5km.parquet")
files_map <- stats::setNames(
  file.path(dir_fig_data, "maps_5km", paste0(targets, "_qrf_8857_5km.tif")), targets
)
dir_out <- file.path(project_root, "derived", "depth_test")
dir_work <- file.path(project_root, "derived", "depth_test_work")
dir_quick <- file.path(dir_work, "quick")
dir_full <- file.path(dir_work, "full")
file_run_key <- file.path(dir_work, "run_key.rds")
file_quick_done <- file.path(dir_work, "quick_done.rds")
stop_if_missing(c(file_responses, file_covariates, file_catalog, file_catalog_5km, file_rarefied, files_bundle,
                  file_sample, files_map))
# the quantiles come from a function inside quantregForest 1.4-0, the version
# of the models and of the maps
if (utils::packageVersion("quantregForest") != "1.4.0") {
  stop("quantregForest 1.4.0 expected, found ", utils::packageVersion("quantregForest"))
}

t1 <- Sys.time()

# functions of the forests ---------------------------------------------------

say <- function(...) message(format(Sys.time(), "%H:%M:%S"), " ", ...)
mins_since <- function(t0) round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)

# files are written as _part and renamed, so a run stopped half way
# never leaves an incomplete file under the final name
save_local <- function(x, file) {
  part <- paste0(file, "_part")
  saveRDS(x, part, compress = FALSE)
  if (file.exists(file)) file.remove(file)
  if (!file.rename(part, file)) stop("could not rename ", part)
  invisible(file)
}

# per-tree values and quantiles, as in 01_predict_tiles.R (same result as
# predict.quantregForest 1.4-0)
qrf_values <- function(model, x) {
  rf <- model
  class(rf) <- "randomForest"
  nodes <- attr(stats::predict(rf, newdata = x, nodes = TRUE), "nodes")
  vn <- model$valuesNodes
  v <- matrix(NA_real_, nrow = nrow(nodes), ncol = ncol(nodes))
  for (j in seq_len(ncol(nodes))) v[, j] <- vn[nodes[, j], j]
  v
}
qrf_quantiles <- function(model, x, probs) {
  q <- quantregForest:::rowQuantilesType7(qrf_values(model, x), unname(probs))
  colnames(q) <- names(probs)
  q
}

# worker: one layer of the 5 km stack at the cells used (w_cells), cleaned as
# the model table
read_layer <- function(file) {
  v <- round(terra::values(terra::rast(file), mat = FALSE)[w_cells], round_digits)
  v[!is.finite(v)] <- NA
  v
}

# worker: one refit, stored in the working folder
fit_version <- function(job) {
  if (file.exists(job$file)) return("kept")
  set.seed(job$seed)
  m <- quantregForest::quantregForest(x = job$x, y = job$y, mtry = job$mtry, ntree = job$n_trees)
  save_local(pad_values_nodes(m), job$file)
  "fitted"
}

# worker: one chunk of cells and the five forests of a response, read once
# and kept while the response is the same
predict_chunk <- function(job) {
  if (file.exists(job$file_pred)) return("kept")
  if (!exists("w_key", envir = .GlobalEnv) || !identical(get("w_key", envir = .GlobalEnv), job$files_model)) {
    assign("w_models", lapply(job$files_model, readRDS), envir = .GlobalEnv)
    assign("w_key", job$files_model, envir = .GlobalEnv)
  }
  models <- get("w_models", envir = .GlobalEnv)
  x <- readRDS(job$file_x)[, job$predictors, drop = FALSE]
  # the published model gives its median and interval, the refits the median
  out <- qrf_quantiles(models$published, x, probs)
  colnames(out)[1] <- "published"
  for (v in names(seeds)) {
    q <- qrf_quantiles(models[[v]], x, probs)[, "median", drop = FALSE]
    colnames(q) <- v
    out <- cbind(out, q)
  }
  save_local(out, job$file_pred)
  "predicted"
}

# functions of the comparison ------------------------------------------------

is_log_ratio <- function(t) resp_info$kind[match(t, resp_info$target_var)] == "diverging"

# change of the level from a to b over the land: difference of the means for
# the log ratios, ratio of the means for the others
level_change <- function(a, b, t) if (is_log_ratio(t)) mean(b) - mean(a) else mean(b) / mean(a)
# b at the level of a
at_level <- function(a, b, t) if (is_log_ratio(t)) b - level_change(a, b, t) else b / level_change(a, b, t)

# quantiles weighted by area
wtd_quantile <- function(x, w, p) {
  ok <- is.finite(x) & is.finite(w)
  x <- x[ok]
  w <- w[ok]
  o <- order(x)
  cw <- cumsum(w[o]) / sum(w)
  vapply(p, function(q) x[o][which(cw >= q)[1]], numeric(1))
}

# mean level and mean deviation by ecoregion
by_ecoregion <- function(eco_id, level, deviation) {
  tibble::tibble(eco_id = eco_id, level = level, deviation = deviation) %>%
    dplyr::filter(!is.na(eco_id)) %>%
    dplyr::group_by(eco_id) %>%
    dplyr::summarise(
      mean_level = mean(level),
      mean_deviation = mean(deviation),
      n_cells = dplyr::n(),
      .groups = "drop"
    )
}

# worker: everything of one response (the comparisons, the biomes, the
# ecoregions and the raster)
summarise_response <- function(job) {
  t <- job$target
  cells <- readRDS(job$file_cells)
  p <- do.call(rbind, lapply(job$files_pred, readRDS))
  if (nrow(p) != nrow(cells)) stop(t, ": ", nrow(p), " predictions for ", nrow(cells), " cells")
  if (anyNA(p)) stop(t, ": ", sum(is.na(p)), " missing predictions")
  map_250m <- terra::values(terra::rast(job$file_map)[[1]], mat = FALSE)[cells$cell_5km]
  if (anyNA(map_250m)) stop(t, ": ", sum(is.na(map_250m)), " cells without the published 250 m map")
  p <- cbind(p, map_250m = map_250m) * scale_of(t)
  maps <- c("map_250m", versions)
  ranks <- apply(p[, maps], 2, rank)

  rows <- list()
  regions <- list()
  for (nm in names(comparisons)) {
    a <- p[, comparisons[[nm]][["a"]]]
    b <- p[, comparisons[[nm]][["b"]]]
    b_level <- at_level(a, b, t)
    eco <- by_ecoregion(cells$eco_id, a, b_level - a)
    # relative to the level of the ecoregion; no meaning for a log ratio
    eco$relative <- if (is_log_ratio(t)) NA_real_ else 100 * eco$mean_deviation / eco$mean_level
    dq <- wtd_quantile(eco$mean_deviation, eco$n_cells, c(0.05, 0.5, 0.95))
    rq <- if (is_log_ratio(t)) rep(NA_real_, 3) else wtd_quantile(eco$relative, eco$n_cells, c(0.05, 0.5, 0.95))
    class_a <- tercile_class(a)
    class_b <- tercile_class(b)
    rows[[nm]] <- tibble::tibble(
      target_var = t,
      abbrev = resp_info$abbrev[match(t, resp_info$target_var)],
      comparison = nm,
      map_a = comparisons[[nm]][["a"]],
      map_b = comparisons[[nm]][["b"]],
      spearman = stats::cor(ranks[, comparisons[[nm]][["a"]]], ranks[, comparisons[[nm]][["b"]]]),
      # in % for the ratios, in the unit of the log ratio for the others
      overall_change = if (is_log_ratio(t)) level_change(a, b, t) else 100 * (level_change(a, b, t) - 1),
      region_dev_p05 = dq[1],
      region_dev_p50 = dq[2],
      region_dev_p95 = dq[3],
      region_rel_p05 = rq[1],
      region_rel_p50 = rq[2],
      region_rel_p95 = rq[3],
      inside_50 = 100 * mean(b_level >= p[, "q25"] & b_level <= p[, "q75"]),
      inside_90 = 100 * mean(b_level >= p[, "q05"] & b_level <= p[, "q95"]),
      same_tercile = 100 * mean(class_a == class_b),
      opposite_tercile = 100 * mean(abs(class_a - class_b) == 2)
    )
    regions[[nm]] <- eco %>% dplyr::mutate(target_var = t, comparison = nm, .before = 1)
  }

  biomes <- tibble::as_tibble(p[, maps]) %>%
    dplyr::mutate(biome_code = cells$biome_code) %>%
    dplyr::filter(biome_code %in% biome_rows$biome_code) %>%
    dplyr::group_by(biome_code) %>%
    dplyr::summarise(dplyr::across(dplyr::all_of(maps), stats::median), n_cells = dplyr::n(), .groups = "drop") %>%
    dplyr::mutate(target_var = t, share_land = 100 * n_cells / nrow(cells), .before = 1)

  # raster: the maps and the deviations over the width of the published 50 %
  # interval (one scale for the six responses; above 0.5, the deviation is
  # larger than half of the interval)
  width <- p[, "q75"] - p[, "q25"]
  width[width <= 0] <- NA
  shift <- function(a, b) (at_level(p[, a], p[, b], t) - p[, a]) / width
  out <- cbind(p[, c("published", names(probs)[-1], names(seeds))], shift_depth = shift("raw", "equal"),
               shift_noise = shift("raw", "raw_b"))
  r <- terra::rast(grid_template(res_map), nlyrs = ncol(out))
  m <- matrix(NA_real_, nrow = terra::ncell(r), ncol = ncol(out))
  m[cells$cell_5km, ] <- out
  terra::values(r) <- m
  names(r) <- colnames(out)
  part <- sub("\\.tif$", "_part.tif", job$file_raster)
  terra::writeRaster(r, part, datatype = "FLT4S", NAflag = nodata_out, gdal = gdal_opt, overwrite = TRUE)
  if (file.exists(job$file_raster)) file.remove(job$file_raster)
  if (!file.rename(part, job$file_raster)) stop("could not rename ", part)

  list(agreement = dplyr::bind_rows(rows), regions = dplyr::bind_rows(regions), biomes = biomes)
}

# maps of the deviations, depth beside noise, one row per response
draw_shifts <- function(files_raster, file_png) {
  brk <- c(-1, -0.5, -0.25, -0.1, 0.1, 0.25, 0.5, 1)
  cols <- c("#8C510A", "#BF812D", "#DFC27D", "#E8E8E8", "#80CDC1", "#35978F", "#01665E")
  label <- c(shift_depth = "depth", shift_noise = "noise of the forest")
  grDevices::png(file_png, width = 2400, height = 3600, res = 200)
  tryCatch({
    graphics::par(mfrow = c(length(files_raster), 2))
    for (t in names(files_raster)) {
      r <- terra::rast(files_raster[[t]])
      for (b in names(label)) {
        # beyond the last breaks the value goes to the last class
        z <- terra::clamp(r[[b]], -0.999, 0.999)
        terra::plot(z, breaks = brk, col = cols, axes = FALSE, mar = c(0.2, 0.2, 1.6, 6),
                    main = paste0(resp_info$abbrev[match(t, resp_info$target_var)], ", ", label[[b]]))
      }
    }
  }, finally = grDevices::dev.off())
  invisible(file_png)
}

# one pass: forests, predictions, tables, rasters and figure ------------------

# pass: dir, n_trees, rank_every (the correlations between surfaces use one
# cell in this many); the covariates and the cells are already in dir
run_pass <- function(pass) {
  ensure_dir(file.path(pass$dir, "models"))
  ensure_dir(file.path(pass$dir, "out"))
  file_cells <- file.path(pass$dir, "cells.rds")
  files_x <- list.files(file.path(pass$dir, "x"), pattern = "^x_[0-9]+[.]rds$", full.names = TRUE)
  file_model <- function(t, v) file.path(pass$dir, "models", paste0(t, "_", v, ".rds"))

  t0 <- Sys.time()
  jobs <- list()
  for (t in targets) {
    if (!file.exists(file_model(t, "published"))) save_local(published[[t]]$model, file_model(t, "published"))
    for (v in names(seeds)) {
      jobs[[length(jobs) + 1]] <- list(
        file = file_model(t, v),
        x = train_x[, published[[t]]$predictors],
        y = if (startsWith(v, "equal")) y_equal[[t]] else y_raw[[t]],
        mtry = published[[t]]$mtry,
        n_trees = pass$n_trees,
        seed = seeds[[v]]
      )
    }
  }
  st <- unlist(parallel::parLapplyLB(cl, jobs, fit_version, chunk.size = 1))
  say(sum(st == "fitted"), " forests fitted, ", sum(st == "kept"), " kept (", mins_since(t0), " min)")

  files_pred <- list()
  for (t in targets) {
    t0 <- Sys.time()
    ensure_dir(file.path(pass$dir, "pred", t))
    files_pred[[t]] <- file.path(pass$dir, "pred", t, sub("^x_", "p_", basename(files_x)))
    files_model <- stats::setNames(vapply(versions, function(v) file_model(t, v), character(1)), versions)
    jobs <- lapply(seq_along(files_x), function(i) {
      list(
        files_model = files_model,
        predictors = published[[t]]$predictors,
        file_x = files_x[i],
        file_pred = files_pred[[t]][i]
      )
    })
    st <- unlist(parallel::parLapplyLB(cl, jobs, predict_chunk, chunk.size = 1))
    say(resp_info$abbrev[match(t, resp_info$target_var)], ": ", sum(st == "predicted"), " chunks predicted, ",
        sum(st == "kept"), " kept (", mins_since(t0), " min)")
  }

  t0 <- Sys.time()
  files_raster <- stats::setNames(file.path(pass$dir, "out", paste0(targets, "_depth_test_8857_5km.tif")), targets)
  jobs <- lapply(targets, function(t) {
    list(
      target = t,
      file_cells = file_cells,
      files_pred = files_pred[[t]],
      file_map = files_map[[t]],
      file_raster = files_raster[[t]]
    )
  })
  cl_tables <- cl[seq_len(min(n_workers_tables, length(cl)))]
  res <- parallel::parLapplyLB(cl_tables, jobs, summarise_response, chunk.size = 1)
  agreement <- dplyr::bind_rows(lapply(res, `[[`, "agreement"))
  biomes <- dplyr::bind_rows(lapply(res, `[[`, "biomes")) %>%
    dplyr::left_join(biome_info %>% dplyr::select(biome_code, biome), by = "biome_code")
  cells <- readRDS(file_cells)
  regions <- dplyr::bind_rows(lapply(res, `[[`, "regions")) %>%
    dplyr::left_join(cells %>%
                       dplyr::distinct(eco_id, .keep_all = TRUE) %>%
                       dplyr::select(eco_id, eco_name, biome_code), by = "eco_id")
  med <- lapply(stats::setNames(targets, targets), function(t) {
    do.call(rbind, lapply(files_pred[[t]], function(f) readRDS(f)[, versions])) * scale_of(t)
  })
  # the statements of the text in every version (map_contrasts.R)
  sets <- lapply(stats::setNames(versions, versions), function(v) lapply(med, function(m) m[, v]))
  contrasts <- contrast_sets(sets, cells$biome_code, pass$rank_every, min_biome_share) %>%
    dplyr::mutate(holds = equal >= low & equal <= high & equal_b >= low & equal_b <= high)
  rule <- dplyr::bind_rows(lapply(targets, function(t) {
    a <- agreement %>% dplyr::filter(target_var == t, comparison %in% c("depth", "depth_b"))
    s <- contrasts %>% dplyr::filter(grepl(t, uses, fixed = TRUE))
    b <- biomes %>% dplyr::filter(target_var == t, share_land >= min_biome_share)
    tibble::tibble(
      target_var = t,
      abbrev = a$abbrev[1],
      spearman_biomes = stats::cor(b$raw, b$equal, method = "spearman"),
      spearman_biomes_noise = stats::cor(b$raw, b$raw_b, method = "spearman"),
      contrasts = nrow(s),
      contrasts_held = sum(s$holds),
      inside_50 = min(a$inside_50),
      map_stays = all(s$holds) && min(a$inside_50) >= min_inside_50
    )
  }))
  file_png <- file.path(pass$dir, "out", "depth_test_shifts.png")
  draw_shifts(files_raster, file_png)
  say("tables, rasters and figure (", mins_since(t0), " min)")
  list(
    agreement = agreement,
    biomes = biomes,
    regions = regions,
    contrasts = contrasts,
    rule = rule,
    files_raster = files_raster,
    file_png = file_png,
    n_cells = nrow(cells)
  )
}

# published models ------------------------------------------------------------

published <- lapply(files_bundle, function(f) {
  b <- readRDS(f)
  fm <- b$model_fit$finalModel
  vars <- rownames(fm$importance)
  if (!inherits(fm, "quantregForest")) stop(f, ": the final model is not a quantregForest")
  if (!setequal(vars, b$predictors)) stop(f, ": predictors of the forest differ from the bundle")
  if (length(b$samples) != n_published || fm$ntree != n_trees) {
    stop(f, ": ", length(b$samples), " samples and ", fm$ntree, " trees")
  }
  list(
    model = pad_values_nodes(fm),
    predictors = vars,
    mtry = fm$mtry,
    samples = b$samples,
    y = unname(fm$y)
  )
})

# training values --------------------------------------------------------------

md <- read_model_data()
# the table is the one of the published models: same samples, same values
for (t in targets) {
  y_table <- round(md$data[[t]][match(published[[t]]$samples, md$data$sample_id)], round_digits)
  if (!isTRUE(all.equal(published[[t]]$y, y_table, tolerance = 1e-8))) {
    stop(t, ": the values of the table differ from those of the published model")
  }
}
rarefied <- arrow::read_parquet(file_rarefied) %>%
  dplyr::filter(sample_id %in% md$data$sample_id) %>%
  dplyr::group_by(sample_id) %>%
  dplyr::summarise(dplyr::across(dplyr::all_of(targets), mean), n_draws = dplyr::n(), .groups = "drop")
train <- md$data %>% dplyr::filter(sample_id %in% rarefied$sample_id)
rarefied <- rarefied[match(train$sample_id, rarefied$sample_id), ]
if (nrow(train) != n_rarefied || any(rarefied$n_draws != 10)) stop("rarefied samples: ", nrow(train))

layers_use <- md$covariates[md$covariates %in% unlist(lapply(published, `[[`, "predictors"))]
train_x <- round(as.matrix(train[, layers_use]), round_digits)
y_raw <- lapply(stats::setNames(targets, targets), function(t) round(train[[t]], round_digits))
y_equal <- lapply(stats::setNames(targets, targets), function(t) round(rarefied[[t]], round_digits))
if (!all(is.finite(train_x)) || !all(is.finite(unlist(c(y_raw, y_equal))))) {
  stop("missing values in the training data")
}
say(nrow(train), " of ", n_published, " samples with equalized depth, ", length(layers_use), " layers, mtry ",
    toString(vapply(published, `[[`, numeric(1), "mtry")))

# working folder: starts over when an input or a setting changes ----------------

run_key <- list(
  run_version = run_version,
  bundle_md5 = unname(tools::md5sum(files_bundle)),
  input_md5 = unname(tools::md5sum(c(file_responses, file_covariates, file_rarefied, file_catalog_5km))),
  sample_bytes = file.size(file_sample),
  seeds = seeds,
  n_trees = n_trees,
  probs = probs,
  round_digits = round_digits,
  chunk_rows = chunk_rows,
  quantregForest = as.character(utils::packageVersion("quantregForest"))
)
if (anyNA(unlist(run_key))) stop("md5 of an input not read")
if (!file.exists(file_run_key) || !identical(readRDS(file_run_key), run_key)) {
  if (dir.exists(dir_work)) unlink(dir_work, recursive = TRUE)
  ensure_dir(dir_work)
  save_local(run_key, file_run_key)
}

# cells and covariates in chunks; cells.rds goes last, so
# the folder is complete when it is there
store_cells <- function(dir, cells, x, rows) {
  ensure_dir(file.path(dir, "x"))
  s <- split(seq_len(nrow(x)), ceiling(seq_len(nrow(x)) / rows))
  for (i in seq_along(s)) save_local(x[s[[i]], , drop = FALSE], file.path(dir, "x", sprintf("x_%04d.rds", i)))
  save_local(cells, file.path(dir, "cells.rds"))
}

# run --------------------------------------------------------------------------

cl <- parallel::makeCluster(n_workers, type = "PSOCK")
out <- tryCatch({
  parallel::clusterExport(cl, c(
    "versions", "seeds", "probs", "round_digits", "res_map", "comparisons", "resp_info", "biome_rows", "scale_of",
    "grid", "grid_template", "nodata_out", "gdal_opt", "pad_values_nodes", "save_local", "qrf_values",
    "qrf_quantiles", "is_log_ratio", "level_change", "at_level", "wtd_quantile", "tercile_class", "by_ecoregion"
  ))
  invisible(parallel::clusterEvalQ(cl, {
    suppressPackageStartupMessages({
      library(dplyr)
      library(terra)
      library(quantregForest)
    })
    options(scipen = 999)
    NULL
  }))

  if (!file.exists(file.path(dir_full, "cells.rds"))) {
    t0 <- Sys.time()
    g5 <- grid_template(res_map)
    files_layer <- file.path(dir_stack, paste0(layers_use, ".tif"))
    stop_if_missing(files_layer)
    terra::compareGeom(terra::rast(files_layer[1]), g5, crs = FALSE, res = TRUE)
    # the sample has one 250 m cell inside each 5 km cell
    cells <- arrow::read_parquet(
      file_sample,
      col_select = dplyr::all_of(c("x", "y", "eco_id", "eco_name", "biome_code"))
    )
    cells$cell_5km <- terra::cellFromXY(g5, cbind(cells$x, cells$y))
    if (anyNA(cells$cell_5km) || anyDuplicated(cells$cell_5km)) stop("sampled cells off the 5 km grid or repeated")
    cells <- cells[order(cells$cell_5km), ]
    w_cells <- cells$cell_5km
    parallel::clusterExport(cl, "w_cells")
    x <- do.call(cbind, parallel::parLapplyLB(cl, files_layer, read_layer, chunk.size = 1))
    colnames(x) <- layers_use
    parallel::clusterEvalQ(cl, {
      rm(w_cells)
      gc()
      NULL
    })
    ok <- stats::complete.cases(x)
    say(nrow(x), " cells of 5 km, ", sum(!ok), " without some covariate (left out), ", mins_since(t0), " min")
    cells <- cells[ok, ]
    x <- x[ok, , drop = FALSE]
    quick <- seq(1, nrow(x), by = quick_every)
    store_cells(dir_quick, cells[quick, ], x[quick, ], quick_chunk_rows)
    store_cells(dir_full, cells, x, chunk_rows)
    rm(x, cells)
    gc()
    say("covariates in chunks (", mins_since(t0), " min)")
  }

  if (!file.exists(file_quick_done)) {
    t0 <- Sys.time()
    say("quick pass")
    invisible(run_pass(list(dir = dir_quick, n_trees = quick_trees, rank_every = 1)))
    save_local(Sys.time(), file_quick_done)
    unlink(dir_quick, recursive = TRUE)
    say("quick pass done (", mins_since(t0), " min); real pass")
  }
  run_pass(list(dir = dir_full, n_trees = n_trees, rank_every = 20))
}, finally = parallel::stopCluster(cl))

# outputs -----------------------------------------------------------------------

info <- tibble::tribble(
  ~key,                   ~value,
  "date",                 format(Sys.time(), "%Y-%m-%d %H:%M"),
  "samples_published",    as.character(n_published),
  "samples_equal_depth",  as.character(nrow(train)),
  "reads_equal_depth",    toString(unique(arrow::read_parquet(file_rarefied, col_select = "reads_fungi")[[1]])),
  "cells_5km",            as.character(out$n_cells),
  "layers",               as.character(length(layers_use)),
  "trees",                as.character(n_trees),
  "seeds",                paste(names(seeds), seeds, collapse = ", "),
  "responses_md5",        run_key$input_md5[1],
  "covariates_md5",       run_key$input_md5[2],
  "rarefied_md5",         run_key$input_md5[3],
  "bundles_md5",          paste(targets, run_key$bundle_md5, collapse = ", "),
  "processes",            as.character(n_workers),
  "R",                    R.version.string,
  "quantregForest",       as.character(utils::packageVersion("quantregForest")),
  "terra",                as.character(utils::packageVersion("terra"))
)
ensure_dir(dir_out)
save_table <- function(x, name) {
  x <- x %>% dplyr::mutate(dplyr::across(tidyselect::where(is.double), ~ round(.x, 4)))
  write_csv_project(x, file.path(dir_out, name))
}
save_table(out$agreement, "depth_test_agreement.csv")
save_table(out$biomes, "depth_test_biomes.csv")
save_table(out$regions, "depth_test_ecoregions.csv")
save_table(out$contrasts, "depth_test_contrasts.csv")
save_table(out$rule, "depth_test_rule.csv")
save_table(info, "depth_test_info.csv")
if (!all(file.copy(c(out$file_png, out$files_raster), dir_out, overwrite = TRUE))) stop("outputs not copied")
say("outputs: ", dir_out)

# check --------------------------------------------------------------------------
# expected:
# - ~5.2 million cells, few or none without a covariate
# - grid_5km: Spearman near 1 and overall change near 0; the column published
#   of the contrasts close to the column text (published 250 m map)
# - depth: overall change of about -24 % (EcM-Lin), -18 % (Div-q1), -0.36
#   (EcM:AM), +0.39 (EcM:Sap) and less than 1 % (Dark-Gen, Sim<97)
# - map_stays TRUE for the six responses

print(out$agreement %>%
        dplyr::select(abbrev, comparison, spearman, overall_change, region_dev_p05, region_dev_p95, region_rel_p05,
                      region_rel_p95, inside_50, inside_90, same_tercile, opposite_tercile) %>%
        dplyr::mutate(dplyr::across(tidyselect::where(is.double), ~ round(.x, 3))),
      n = Inf, width = Inf)
print(out$contrasts %>%
        dplyr::select(-id, -uses) %>%
        dplyr::mutate(dplyr::across(tidyselect::where(is.double), ~ round(.x, 3))),
      n = Inf, width = Inf)
print(out$rule, n = Inf, width = Inf)
message("elapsed: ", format(Sys.time() - t1))
