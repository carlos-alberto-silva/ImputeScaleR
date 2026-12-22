# Compare imputed with observed samples.
.is_score <- function(records, obs, nn, weights) {
  p <- records$attributes
  k <- sum(grepl("^neighbor_[0-9]+$", names(nn)))
  nn <- as.data.frame(nn)
  w <- .is_weights(as.matrix(nn[, paste0("dist_", seq_len(k)), drop = FALSE]),
                   weights)
  d <- matrix(match(unlist(nn[, paste0("neighbor_", seq_len(k))]), p$ref_id),
              ncol = k)
  o <- match(obs, p$ref_id)
  avg <- function(v) rowSums(matrix(v[d], ncol = k) * w)
  vars <- names(p)[vapply(p, is.numeric, TRUE)]
  pred <- as.data.frame(lapply(stats::setNames(vars, vars), function(v) {
    r <- records$ratios[[v]]
    if (is.null(r)) avg(p[[v]]) else {
      (r$scale * avg(r$num) / pmax(avg(r$den), 1e-9))^r$power
    }
  }), check.names = FALSE)
  seen <- as.data.frame(p)[o, vars, drop = FALSE]
  rownames(seen) <- NULL
  stats <- if (length(vars)) .is_metrics(seen, pred)
  se <- if (k > 1L) as.data.frame(lapply(stats::setNames(vars, vars), function(v) {
    .is_se(matrix(as.numeric(p[[v]])[d], ncol = k), w)
  }), check.names = FALSE)
  shared <- vapply(records$overlap, function(m) {
    a <- matrix(0, length(o), ncol(m))
    for (j in seq_len(k)) a <- a + m[d[, j], , drop = FALSE] * w[, j]
    b <- m[o, , drop = FALSE]
    t <- rowSums(a) + rowSums(b)
    mean(ifelse(t > 0, 2 * rowSums(pmin(a, b)) / t, 1))
  }, 1)
  list(stats = stats, overlap = shared, pred = pred, seen = seen, se = se)
}

.is_random_nn <- function(obs, k) {
  d <- vapply(obs, function(z) {
    base::sample(setdiff(unique(obs), z), k, replace = TRUE)
  }, character(k))
  out <- as.data.frame(matrix(d, ncol = k, byrow = TRUE))
  names(out) <- paste0("neighbor_", seq_len(k))
  out[paste0("dist_", seq_len(k))] <- 0
  out
}

.is_validation <- function(records, obs, nn, k, weights, label, seed) {
  s <- .is_score(records, obs, nn, weights)
  overlap <- NULL
  if (length(records$overlap)) {
    set.seed(seed)
    r <- replicate(20L, .is_score(records, obs, .is_random_nn(obs, k),
                                  "equal")$overlap)
    r <- matrix(r, nrow = length(s$overlap))
    overlap <- data.frame(measure = names(s$overlap),
                          imputed = unname(s$overlap), random_neighbor = rowMeans(r))
  }
  uncertainty <- if (!is.null(s$se)) do.call(rbind, lapply(names(s$se), function(v) {
    e <- abs(s$pred[[v]] - s$seen[[v]])
    ratio <- sqrt(mean(e^2) / mean(s$se[[v]]^2))
    data.frame(attribute = v, rmse = sqrt(mean(e^2)), expected = sqrt(mean(s$se[[v]]^2)),
               error_ratio = ratio, within_90 = mean(e <= 1.645 * s$se[[v]]),
               within_90_calibrated = mean(e <= 1.645 * ratio * s$se[[v]]))
  }))
  structure(list(label = label, k = k, n = length(obs), stats = s$stats,
                 overlap = overlap, observed = s$seen, se = s$se,
                 uncertainty = uncertainty,
                 predictions = cbind(observed = obs, s$pred, as.data.frame(nn))),
            class = "imputation_validation")
}

#' Cross-validate imputation
#'
#' The model is refitted without each fold, and a sample can never be its own
#' neighbor.
#'
#' @inheritParams fit_imputation
#' @param x Data frame with one row per field sample.
#' @param folds Number of folds, or a vector with one fold label per row. Pass
#'   spatial blocks here: random folds are optimistic when plots are clustered.
#' @param weights Neighbor weighting; see [get_records()].
#' @param ... Further arguments of [fit_imputation()], such as `engine`.
#' @return An `imputation_validation` with the accuracy of every plot attribute, plus
#'   the overlap measures of the records. Overlap is the shared share of a
#'   distribution, from 0 to 1 (Bray-Curtis similarity): trees per hectare over
#'   DBH classes and basal area over species for tree lists, load over height
#'   for voxels. Each is given next to its value for randomly chosen neighbors.
#'   With `k` of 2 or more, `$uncertainty` checks the standard errors that
#'   [map_attributes()] can map: the RMSE of the withheld plots, the RMSE
#'   `expected` from the standard errors, their ratio, and the share of plots
#'   within the 90 percent interval before and after multiplying by the ratio.
#' @seealso [accuracy_metrics()] for RMSE, bias and other metrics, and
#'   [plot.imputation_validation()] for the 1:1 figure.
#' @export
cross_validate <- function(x, records, ref_id = NULL,
                              method = "randomForest", k = 1L, folds = 10L,
                              weights = "distance", ..., seed = 1L) {
  x <- as.data.frame(x)
  if (is.null(ref_id)) ref_id <- x$ref_id
  ref_id <- as.character(ref_id)
  if (length(ref_id) != nrow(x)) stop("Provide 'ref_id', one per row.", call. = FALSE)
  if (anyDuplicated(ref_id)) {
    stop("Each plot must appear once. For footprints use ",
         "cross_validate_footprints().", call. = FALSE)
  }
  folds <- .is_folds(folds, nrow(x), seed)
  nn <- vector("list", nrow(x))
  for (f in unique(folds)) {
    te <- which(folds == f)
    fit <- fit_imputation(x[-te, , drop = FALSE], records, ref_id[-te],
                        method = method, k = k, ..., seed = seed)
    r <- as.data.frame(find_neighbors(fit, x[te, , drop = FALSE]))
    for (i in seq_along(te)) nn[[te[i]]] <- r[i, ]
  }
  nn <- do.call(rbind, nn)
  nn$target <- seq_len(nrow(nn))
  ok <- !is.na(nn$neighbor_1)
  .is_validation(records, ref_id[ok], nn[ok, ], k, weights, method, seed)
}

.is_folds <- function(folds, n, seed) {
  if (length(folds) == n) return(as.character(folds))
  set.seed(seed)
  as.character(base::sample(rep_len(seq_len(min(folds, n)), n)))
}

#' Cross-validate the field to footprint to wall-to-wall chain
#'
#' Withholds field plots from both stages and predicts them from the image
#' predictors alone, so errors of the first stage are included. Validating
#' stage 2 against imputed footprints would hide them.
#'
#' @param x_plots Data frame, one row per plot, holding `ref_id`, the lidar
#'   metrics and the image predictors.
#' @param footprints Data frame of footprints with both sets of predictors.
#' @param records See [fit_imputation()].
#' @param lidar_vars,image_vars Predictor names of stage 1 and stage 2.
#' @param method1,method Methods of stage 1 and stage 2.
#' @param exclude Optional function `(test, footprints)` returning `TRUE` for
#'   footprints to withhold with a fold, for example those near its plots.
#' @param k,folds,weights,seed See [cross_validate()].
#' @param max_n Maximum footprints used in stage 2.
#' @param ... Passed to [fit_imputation()] in stage 2.
#' @return An `imputation_validation`.
#' @export
cross_validate_footprints <- function(x_plots, footprints, records,
                                      lidar_vars, image_vars,
                                      method1 = "randomForest",
                                      method = "randomForest",
                                      exclude = NULL, k = 1L, folds = 5L,
                                      weights = "distance", max_n = 1000L, ...,
                                      seed = 1L) {
  x_plots <- as.data.frame(x_plots)
  footprints <- as.data.frame(footprints)
  id <- as.character(x_plots$ref_id)
  folds <- .is_folds(folds, nrow(x_plots), seed)
  nn <- vector("list", nrow(x_plots))
  for (f in unique(folds)) {
    te <- which(folds == f)
    s1 <- fit_imputation(x_plots[-te, ], records, id[-te], method = method1,
                       x_vars = lidar_vars, seed = seed)
    fp <- footprints
    if (!is.null(exclude)) fp <- fp[!exclude(x_plots[te, ], fp), , drop = FALSE]
    s2 <- suppressMessages(upscale_footprints(
      s1, fp, x_vars = image_vars, method = method, k = k, max_n = max_n, ...,
      seed = seed))
    r <- as.data.frame(find_neighbors(s2, x_plots[te, ], k = k))
    for (i in seq_along(te)) nn[[te[i]]] <- r[i, ]
  }
  nn <- do.call(rbind, nn)
  ok <- !is.na(nn$neighbor_1)
  .is_validation(records, id[ok], nn[ok, ], k, weights,
                 paste0("field -> footprint (", method1, ") -> image (",
                        method, ")"), seed)
}

#' @export
print.imputation_validation <- function(x, digits = 3, ...) {
  cat("Imputation validation: ", x$label, ", k = ", x$k, ", n = ", x$n, "\n",
      sep = "")
  s <- x$stats[c("attribute", "r", "r2", "rmse", "rmse_pct", "rmse_scaled", "bias",
                 "bias_pct")]
  s[-1L] <- lapply(s[-1L], signif, digits)
  print(s, row.names = FALSE)
  if (!is.null(x$overlap)) {
    t <- x$overlap
    t[-1L] <- lapply(t[-1L], round, digits)
    print(t, row.names = FALSE)
  }
  if (!is.null(x$uncertainty)) {
    cat("Uncertainty (standard errors against errors of withheld samples):\n")
    t <- x$uncertainty
    t[-1L] <- lapply(t[-1L], signif, digits)
    print(t, row.names = FALSE)
  }
  invisible(x)
}
