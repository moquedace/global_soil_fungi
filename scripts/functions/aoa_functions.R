# area of applicability (AOA) of a spatial prediction model, on top of CAST
#
# Meyer, H., Pebesma, E. (2021) Predicting into unknown space? Estimating the
# area of applicability of spatial prediction models. Methods in Ecology and
# Evolution 12: 1620-1633. doi:10.1111/2041-210X.13650
# Schumacher, F., Knoth, C., Ludwig, M., Meyer, H. (2025) Estimation of local
# training data point densities to support the assessment of spatial
# prediction uncertainty. Geosci. Model Dev. 18: 10185-10202 (LPD).
#
# generic functions, no project paths: used by
# scripts/05_figures_tables/18_area_of_applicability.R. Written against the
# source of CAST 1.1.2 and caret 7.1-0.
#
# the method (CAST::trainDI and CAST::aoa, read line by line):
# - the predictors of the model are scaled by the mean and sd of the
#   training data and multiplied by weights (variable importance)
# - DI of a new point: Euclidean distance to the nearest training point,
#   divided by the mean distance between all pairs of training points
# - DI of the training data: the same, to the nearest training point that is
#   not in the same cross-validation fold
# - threshold: 75 % quantile plus 1.5 IQR of the training DI, at most its
#   maximum (the "outlier-removed maximum" of the paper; CAST issues #46 and
#   #65); AOA = DI <= threshold
# - LPD: number of training points within the threshold (DI < threshold)
#
# why these functions and not CAST::aoa(model) alone:
# 1. CAST takes the CV folds from the model only when model$control$method is
#    exactly "cv"; with "repeatedcv" (the final models: 20 folds by
#    spatial block x 10 repeats) it drops the CV without error and the
#    threshold comes from the nearest neighbour of all the training data, too
#    small (CAST trainDI.R, aoa_get_folds). Here every repeat is one
#    partition, given to CAST::trainDI as CVtest/CVtrain, and the training DI
#    of all partitions are pooled before the threshold rule
# 2. CAST weighs the variables with caret::varImp(model); the caret method
#    "qrf" has no varImp function (caret 7.1-0, models.RData: qrf without
#    varImp, rf and ranger with it), so varImp.train falls back to
#    filterVarImp, a loess R2 of each predictor alone, without any warning.
#    Here the weights come from the forest itself (aoa_weights_rf)
# 3. the distances are always computed by CAST (trainDI, aoa); the only own
#    steps are the pooling of the partitions, the threshold rule (checked
#    equal to CAST in every partition) and the LPD of large rasters, by
#    blocks of matrix products, checked against CAST in every call
# 4. CAST::aoa reads the threshold as trainDI$thres, a partial match of
#    "threshold": the trainDI objects made here keep no other element whose
#    name starts with "thres" (an ambiguous partial match gives NULL and an
#    empty AOA); the extra information goes in attr(x, "aoa")
#
# requires CAST >= 1.1.2, FNN, matrixStats, dplyr, tibble.

aoa_cast_min_version <- "1.1.2"

aoa_check_cast <- function() {
  v <- utils::packageVersion("CAST")
  if (v < aoa_cast_min_version) stop("CAST >= ", aoa_cast_min_version, " needed, found ", v)
  invisible(as.character(v))
}

# threshold rule ------------------------------------------------------------

# the rule of CAST::trainDI 1.1.2 (lines 235-241): 75 % quantile plus 1.5
# IQR (quantile type 7), at most the maximum
aoa_threshold <- function(di) {
  di <- di[is.finite(di)]
  if (length(di) == 0) stop("no finite DI for the threshold")
  thr <- stats::quantile(di, 0.75, names = FALSE) + 1.5 * stats::IQR(di)
  min(thr, max(di))
}

# weights --------------------------------------------------------------------

# weights of a caret model whose finalModel is a randomForest (rf, qrf):
# permutation importance (%IncMSE, needs importance = TRUE in the fit).
# scaled = FALSE: the mean increase of the MSE (the
# same importance as the figures of the models; Strobl & Zeileis 2008 on the
# scaled one); scaled = TRUE: divided by its standard error, what
# randomForest::importance gives by default and CAST uses for a caret "rf".
# Negative weights go to 0 (as CAST); a weight that is not finite (sd 0, a
# variable never used by the forest, with scaled = TRUE) goes to 0 too.
# Returns the one-row data.frame CAST expects and a table of the weights
aoa_weights_rf <- function(model, variables, scaled = FALSE) {
  fm <- model$finalModel
  if (!inherits(fm, "randomForest")) stop("the final model is not a randomForest")
  imp <- fm$importance
  if (is.null(imp) || !"%IncMSE" %in% colnames(imp)) {
    stop("no permutation importance in the forest: fit it with importance = TRUE")
  }
  miss <- setdiff(variables, rownames(imp))
  if (length(miss) > 0) stop("variables without importance: ", paste(miss, collapse = ", "))
  inc <- imp[variables, "%IncMSE"]
  sdv <- fm$importanceSD
  if (is.null(names(sdv))) names(sdv) <- rownames(imp)
  sdv <- sdv[variables]
  w <- if (scaled) inc / sdv else inc
  reason <- ifelse(!is.finite(w), "not finite", ifelse(w < 0, "negative", NA_character_))
  w[!is.finite(w) | w < 0] <- 0
  if (all(w == 0)) stop("every weight is 0")
  weight <- as.data.frame(as.list(stats::setNames(unname(w), variables)), check.names = FALSE)
  list(
    weight = weight,
    table = tibble::tibble(variable = variables, inc_mse = unname(inc), inc_mse_sd = unname(sdv),
                           scaled = scaled, weight = unname(w), set_to_zero = reason)
  )
}

aoa_weights_equal <- function(variables) {
  list(
    weight = as.data.frame(as.list(stats::setNames(rep(1, length(variables)), variables)), check.names = FALSE),
    table = tibble::tibble(variable = variables, inc_mse = NA_real_, inc_mse_sd = NA_real_, scaled = NA,
                           weight = 1, set_to_zero = NA_character_)
  )
}

# partitions -------------------------------------------------------------------

# a partition is one complete pass of a cross-validation: a list of folds,
# CVtrain (training rows of each fold) and CVtest (held-out rows), every row
# held out at most once, as CAST::trainDI expects. Checks the rows, the
# overlap and adds the count of rows never held out
aoa_check_partitions <- function(partitions, n) {
  lapply(partitions, function(p) {
    if (length(p$CVtrain) != length(p$CVtest) || length(p$CVtest) == 0) {
      stop(p$id, ": CVtrain and CVtest of different lengths or empty")
    }
    for (k in seq_along(p$CVtest)) {
      tr <- p$CVtrain[[k]]
      te <- p$CVtest[[k]]
      if (length(te) == 0 || length(tr) < 2) stop(p$id, ", fold ", k, ": empty test or train")
      if (anyNA(c(tr, te)) || any(c(tr, te) < 1) || any(c(tr, te) > n)) stop(p$id, ", fold ", k, ": rows outside 1..n")
      if (length(intersect(tr, te)) > 0) stop(p$id, ", fold ", k, ": rows in train and test")
    }
    held <- unlist(p$CVtest)
    if (anyDuplicated(held)) stop(p$id, ": a row held out in more than one fold")
    p$n_folds <- as.numeric(length(p$CVtest))
    p$n_tested <- as.numeric(length(held))
    p$n_untested <- as.numeric(n - length(held))
    p
  })
}

# the repeats of a caret model trained with "cv" or "repeatedcv": one
# partition per repeat, from control$index (training rows) and
# control$indexOut (held-out rows, same order). The repeat of each resample
# comes from the names of control$index (Repeat<k>_... as made by
# make_repeated_group_folds, or ...Rep<k> as made by caret)
aoa_partitions_caret <- function(model) {
  ctl <- model$control
  method <- tolower(ctl$method)
  if (!method %in% c("cv", "repeatedcv")) stop("CV method not supported: ", ctl$method)
  index <- ctl$index
  index_out <- ctl$indexOut
  if (is.null(index) || is.null(index_out) || length(index) != length(index_out)) {
    stop("control$index and control$indexOut missing or of different lengths")
  }
  if (method == "cv") {
    rep_id <- rep("Repeat1", length(index))
  } else {
    nm <- names(index)
    m <- regmatches(nm, regexpr("Rep(eat)?[0-9]+", nm))
    if (length(m) != length(index)) stop("the repeats cannot be read from the names of control$index")
    rep_id <- paste0("Repeat", sub("Rep(eat)?", "", m))
  }
  ids <- unique(rep_id)
  parts <- lapply(ids, function(r) {
    k <- which(rep_id == r)
    list(id = r, CVtrain = unname(index[k]), CVtest = unname(index_out[k]))
  })
  aoa_check_partitions(parts, nrow(model$trainingData))
}

# single train/test splits (e.g. the runs of a performance model): one
# partition per split
aoa_partitions_splits <- function(train_rows, test_rows, ids, n) {
  if (length(train_rows) != length(test_rows) || length(ids) != length(test_rows)) stop("lengths differ")
  parts <- lapply(seq_along(ids), function(k) {
    list(id = ids[k], CVtrain = list(train_rows[[k]]), CVtest = list(test_rows[[k]]))
  })
  aoa_check_partitions(parts, n)
}

# scaling ------------------------------------------------------------------------

# rows of x scaled and weighted as CAST::aoa does (aoa.R lines 333-350):
# the center and scale of the training data, the weights by variable
aoa_scale <- function(x, train_di) {
  v <- train_di$variables
  ctr <- train_di$scaleparam[["scaled:center"]]
  scl <- train_di$scaleparam[["scaled:scale"]]
  if (!identical(names(ctr), v) || !identical(names(scl), v)) stop("scaling parameters not in the order of the variables")
  w <- unlist(train_di$weight[1, v, drop = TRUE])
  if (length(w) != length(v) || anyNA(w)) stop("weights do not match the variables")
  x <- if (is.matrix(x)) x[, v, drop = FALSE] else as.matrix(as.data.frame(x)[, v, drop = FALSE])
  x <- sweep(x, 2, ctr, "-")
  x <- sweep(x, 2, scl, "/")
  sweep(x, 2, w, "*")
}

# training DI --------------------------------------------------------------------

# CAST::trainDI with explicit weights and folds; stops on the messages that
# mean CAST changed the inputs (weights ignored, categorical predictors)
aoa_cast_traindi <- function(train, variables, weight, partition, method, algorithm, lpd) {
  msgs <- character(0)
  td <- withCallingHandlers(
    CAST::trainDI(
      train = train, variables = variables, weight = weight,
      CVtest = if (is.null(partition)) NULL else partition$CVtest,
      CVtrain = if (is.null(partition)) NULL else partition$CVtrain,
      method = method, useWeight = TRUE, useCV = TRUE, LPD = lpd, verbose = FALSE, algorithm = algorithm
    ),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  bad <- grepl("ignored|categorical|negative weights", msgs)
  if (any(bad)) stop("CAST changed the inputs: ", paste(msgs[bad], collapse = " | "))
  if (!is.null(partition) && any(grepl("No model and no CV", msgs))) stop("CAST did not take the folds")
  td
}

# DI of the training data over the partitions (NULL: no cross-validation,
# the nearest other training point). Every distance by CAST::trainDI, one
# call per partition; the scaling, the weights and the mean distance must
# come out the same in every call. The training DI of the partitions are
# pooled (a location tested in r partitions counts r times; one never held
# out in a partition is left out of it, as CAST does) and the threshold rule
# is applied to the pool; in every partition the threshold of CAST must
# equal aoa_threshold of its own DI.
# lpd = TRUE adds the LPD of the training data with the pooled threshold:
# for each held-out location, the training points of its fold within the
# threshold (DI < threshold, as CAST). Own code, checked against
# CAST::trainDI(LPD = TRUE) in the first partition with the threshold of
# that partition.
# Returns a CAST trainDI object (trainDI = the pooled DI, threshold = the
# pooled threshold) with attr(x, "aoa"): table of the partitions, long table
# of the training DI (partition, row, di, lpd), checks.
aoa_train_di <- function(train, variables, weight, partitions = NULL, method = "L2", algorithm = "brute",
                         lpd = TRUE, tol = 1e-9) {
  aoa_check_cast()
  train <- as.data.frame(train)[, variables, drop = FALSE]
  if (anyNA(train)) stop("NA in the training data")
  n <- nrow(train)
  if (!is.null(weight) && !identical(names(weight), variables)) weight <- weight[, variables, drop = FALSE]
  parts <- if (is.null(partitions)) list(NULL) else partitions
  tds <- lapply(parts, function(p) aoa_cast_traindi(train, variables, weight, p, method, algorithm, lpd = FALSE))
  ref <- tds[[1]]
  w_in <- unlist(weight[1, variables, drop = TRUE])
  if (!isTRUE(all.equal(unname(unlist(ref$weight[1, variables, drop = TRUE])), unname(w_in), tolerance = 1e-12))) {
    stop("the weights in the trainDI of CAST differ from the weights given")
  }
  for (td in tds[-1]) {
    if (!identical(td$scaleparam, ref$scaleparam) || !identical(td$weight, ref$weight) ||
        !identical(td$trainDist_avrgmean, ref$trainDist_avrgmean)) {
      stop("scaling, weights or mean distance differ between partitions")
    }
  }
  ids <- if (is.null(partitions)) "no_cv" else vapply(partitions, `[[`, character(1), "id")
  thr_part <- vapply(tds, `[[`, numeric(1), "threshold")
  thr_rule <- vapply(tds, function(td) aoa_threshold(td$trainDI), numeric(1))
  if (any(abs(thr_part - thr_rule) > tol)) stop("aoa_threshold differs from the threshold of CAST")
  di_long <- tibble::tibble(
    partition = rep(ids, each = n),
    row = rep(seq_len(n), times = length(tds)),
    di = unlist(lapply(tds, `[[`, "trainDI"))
  )
  di_long <- di_long[is.finite(di_long$di), ]
  thr <- aoa_threshold(di_long$di)
  checks <- list(max_diff_threshold_rule = max(abs(thr_part - thr_rule)))
  if (lpd) {
    xw <- aoa_scale(train, ref)
    dmat <- as.matrix(stats::dist(xw)) / ref$trainDist_avrgmean
    # the held-out rows of each partition and the training rows of their fold
    lpd_part <- function(p, threshold) {
      if (is.null(p)) {
        d <- dmat
        diag(d) <- NA
        return(tibble::tibble(row = seq_len(n), lpd = rowSums(d < threshold, na.rm = TRUE),
                              di_own = apply(d, 1, min, na.rm = TRUE)))
      }
      dplyr::bind_rows(lapply(seq_along(p$CVtest), function(k) {
        te <- p$CVtest[[k]]
        tr <- p$CVtrain[[k]]
        d <- dmat[te, tr, drop = FALSE]
        tibble::tibble(row = te, lpd = rowSums(d < threshold), di_own = apply(d, 1, min))
      }))
    }
    # check against CAST in the first partition, with its own threshold
    chk <- aoa_cast_traindi(train, variables, weight, parts[[1]], method, algorithm, lpd = TRUE)
    own <- lpd_part(parts[[1]], chk$threshold)
    cast_lpd <- chk$trainLPD[own$row]
    checks$lpd_rows_checked <- nrow(own)
    checks$lpd_mismatch <- sum(own$lpd != cast_lpd)
    checks$max_diff_di_own <- max(abs(own$di_own - chk$trainDI[own$row]))
    if (checks$lpd_mismatch > 0) stop("LPD of the training data differs from CAST in ", checks$lpd_mismatch, " rows")
    if (checks$max_diff_di_own > 1e-8) stop("own distances differ from CAST: ", checks$max_diff_di_own)
    lp <- dplyr::bind_rows(lapply(seq_along(parts), function(i) {
      lpd_part(parts[[i]], thr) %>% dplyr::mutate(partition = ids[i])
    }))
    di_long <- di_long %>%
      dplyr::left_join(lp %>% dplyr::select(partition, row, lpd), by = c("partition", "row"))
    if (anyNA(di_long$lpd)) stop("LPD missing for some held-out rows")
  }
  out <- ref
  out$trainDI <- di_long$di
  out$threshold <- thr
  if (lpd) {
    out$trainLPD <- di_long$lpd
    out$avrgLPD <- round(mean(di_long$lpd))
  }
  if (sum(startsWith(names(out), "thres")) != 1) stop("more than one element named thres* in the trainDI")
  if (!identical(out$thres, thr)) stop("trainDI$thres does not give the threshold")
  part_num <- function(field) vapply(partitions, function(p) as.numeric(p[[field]]), numeric(1))
  part_tab <- tibble::tibble(
    partition = ids,
    n_folds = if (is.null(partitions)) NA_real_ else part_num("n_folds"),
    n_tested = if (is.null(partitions)) as.numeric(n) else part_num("n_tested"),
    n_untested = if (is.null(partitions)) 0 else part_num("n_untested"),
    threshold_partition = thr_part
  )
  attr(out, "aoa") <- list(
    partitions = part_tab,
    di_long = di_long,
    threshold_pooled = thr,
    n_train = n,
    cast_version = aoa_check_cast(),
    checks = checks
  )
  class(out) <- "trainDI"
  out
}

# new data -----------------------------------------------------------------------

# CAST::aoa on rows of a data.frame. CAST 1.1.2 fails on a single row (the
# sapply of aoa.R line 338 returns a vector, and rowSums of line 354 stops):
# that row goes twice and the first result is kept.
# The formals are x and tdi on purpose: an argument "train" given in ...
# would match a formal "train_di" by partial matching, and CAST would get the
# training data as trainDI
aoa_cast_rows <- function(x, tdi, ...) {
  one <- nrow(x) == 1
  r <- CAST::aoa(if (one) x[c(1, 1), , drop = FALSE] else x, trainDI = tdi, verbose = FALSE, ...)
  if (one) {
    r$DI <- r$DI[1]
    r$AOA <- r$AOA[1]
    if (!is.null(r$LPD)) r$LPD <- r$LPD[1]
  }
  r
}

# DI, AOA and LPD of new data (rows = cells; a row with any NA stays NA).
# DI and AOA by CAST::aoa with the trainDI given, in pieces of cast_rows
# rows (CAST keeps a few copies of its input).
# LPD (lpd = TRUE) by blocks of chunk_rows: the squared distances to every
# training point by a single matrix product of augmented rows,
# [a, 1, |a|^2] . [-2b, |b|^2, 1] = |a - b|^2, and the count within the
# squared radius (threshold x mean distance)^2, the same as DI < threshold
# of CAST. Checks in every call: AOA = (DI <=
# threshold), the nearest distance of the blocks equal to the DI of CAST
# (tol), and the LPD of CAST::aoa(LPD = TRUE, all training points) at
# n_check rows drawn from the rows with data equal to the LPD of the blocks.
# Returns list(DI, AOA, LPD, checks)
aoa_predict <- function(newdata, train_di, lpd = TRUE, chunk_rows = 10000, cast_rows = 100000, n_check = 200,
                        tol = 1e-6, algorithm = "brute") {
  v <- train_di$variables
  x <- if (is.matrix(newdata)) newdata[, v, drop = FALSE] else as.matrix(as.data.frame(newdata)[, v, drop = FALSE])
  ok <- which(rowSums(is.na(x)) == 0)
  thr <- train_di$threshold
  di <- rep(NA_real_, nrow(x))
  aoa <- rep(NA_integer_, nrow(x))
  lp <- if (lpd) rep(NA_integer_, nrow(x)) else NULL
  checks <- list(n_rows = nrow(x), n_data = length(ok), max_diff_di = NA_real_, lpd_checked = 0L,
                 lpd_mismatch = NA_integer_)
  if (length(ok) == 0) return(list(DI = di, AOA = aoa, LPD = lp, checks = checks))
  for (s in split(seq_along(ok), ceiling(seq_along(ok) / cast_rows))) {
    r <- aoa_cast_rows(as.data.frame(x[ok[s], , drop = FALSE]), train_di, LPD = FALSE, method = train_di$method,
                       algorithm = algorithm)
    di[ok[s]] <- r$DI
    aoa[ok[s]] <- as.integer(r$AOA)
  }
  if (anyNA(di[ok])) stop("CAST gave NA DI for rows with data")
  if (!identical(aoa[ok], as.integer(di[ok] <= thr))) stop("AOA of CAST differs from DI <= threshold")
  if (lpd) {
    b <- aoa_scale(train_di$train, train_di)
    bt <- cbind(-2 * b, rowSums(b^2), 1)
    avrg <- train_di$trainDist_avrgmean
    r2 <- (thr * avrg)^2
    dmin <- numeric(length(ok))
    for (s in split(seq_along(ok), ceiling(seq_along(ok) / chunk_rows))) {
      a <- aoa_scale(x[ok[s], , drop = FALSE], train_di)
      d2 <- tcrossprod(cbind(a, 1, rowSums(a^2)), bt)
      dmin[s] <- sqrt(pmax(matrixStats::rowMins(d2), 0)) / avrg
      lp[ok[s]] <- as.integer(rowSums(d2 < r2))
    }
    checks$max_diff_di <- max(abs(dmin - di[ok]))
    if (checks$max_diff_di > tol) stop("nearest distance of the blocks differs from CAST: ", checks$max_diff_di)
    if (n_check > 0) {
      sel <- ok[sort(sample.int(length(ok), min(n_check, length(ok))))]
      rc <- aoa_cast_rows(as.data.frame(x[sel, , drop = FALSE]), train_di, train = train_di$train, LPD = TRUE,
                          maxLPD = nrow(train_di$train), method = train_di$method, algorithm = algorithm)
      checks$lpd_checked <- length(sel)
      checks$lpd_mismatch <- sum(as.integer(rc$LPD) != lp[sel])
      if (checks$lpd_mismatch > 0) stop("LPD of the blocks differs from CAST in ", checks$lpd_mismatch, " rows")
      if (max(abs(rc$DI - di[sel])) > 1e-12) stop("DI of CAST with and without LPD differ")
    }
  }
  list(DI = di, AOA = aoa, LPD = lp, checks = checks)
}
