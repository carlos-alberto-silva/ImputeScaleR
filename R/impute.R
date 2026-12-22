# Impute -----------------------------------------------------------------------

.is_nn_table <- function(object, id, dist, extra = NULL) {
  k <- ncol(id)
  out <- list(target = seq_len(nrow(id)))
  for (j in seq_len(k)) {
    out[[paste0("neighbor_", j)]] <- object$plots$ref_id[object$ref_plot[id[, j]]]
  }
  for (j in seq_len(k)) out[[paste0("dist_", j)]] <- dist[, j]
  out$novelty <- dist[, 1L] / object$threshold
  out <- data.table::as.data.table(out)
  if (length(extra)) out <- cbind(out, extra)
  out[]
}

#' Impute neighbors to tabular targets
#'
#' Use for ICESat-2 segments, GEDI footprints or any table of predictors.
#'
#' @param object A `imputer` from [fit_imputation()].
#' @param newdata Data frame with the predictors.
#' @param k Neighbors per target.
#' @param keep Columns of `newdata` to carry over, for example coordinates.
#' @return A data table with `target` (row of `newdata`), neighbors `neighbor_1..k`,
#'   distances `dist_1..k`, and `novelty`: distance to the best neighbor relative
#'   to the 95th percentile among references. Values above 1 flag conditions
#'   the references do not represent. Rows with missing predictors are `NA`.
#' @export
find_neighbors <- function(object, newdata, k = object$k, keep = NULL) {
  stopifnot(inherits(object, "imputer"))
  m <- .is_check_x(newdata, object$x_vars)
  k <- min(as.integer(k), object$n_ref)
  ok <- stats::complete.cases(m)
  id <- matrix(NA_integer_, nrow(m), k)
  dist <- matrix(NA_real_, nrow(m), k)
  if (any(ok)) {
    if (object$engine == "local") {
      nn <- .is_knn(unname(.is_encode(object$encoder, m[ok, , drop = FALSE])),
                    object$zref, k, object$metric)
    } else {
      nn <- .is_impute_ee_table(object, m[ok, , drop = FALSE], k)
    }
    id[ok, ] <- nn$id
    dist[ok, ] <- nn$dist
  }
  extra <- if (!is.null(keep)) as.data.frame(newdata)[, keep, drop = FALSE]
  .is_nn_table(object, id, dist, extra)
}

.is_impute_ee_table <- function(object, m, k, chunk = 1000L) {
  ee <- .is_ee()
  zn <- .is_znames(object$d)
  cls <- .is_knn_classifiers(object, k)
  id <- dist <- NULL
  for (s in seq.int(1L, nrow(m), by = chunk)) {
    i <- s:min(s + chunk - 1L, nrow(m))
    fc <- .is_table_to_ee(cbind(as.data.frame(m[i, , drop = FALSE]),
                                ref = seq_along(i)))
    if (object$encoder$type == "random") {
      z <- .is_ee_feature_array(fc$randomColumn("z1", s), "z1")
    } else if (object$encoder$type == "ee_linear") {
      x <- .is_ee_feature_array(fc, object$x_vars)
      z <- x$matrixMultiply(object$encoder$A$matrixTranspose())$
        add(object$encoder$b$matrixTranspose()$`repeat`(0L, length(i)))
    } else {
      for (j in seq_along(zn)) {
        fc <- fc$classify(object$encoder$classifiers[[j]], zn[j])
      }
      z <- .is_ee_feature_array(fc, zn)$divide(
        ee$Array(list(object$encoder$scale))$`repeat`(0L, length(i)))
    }
    zfc <- .is_ee_zref(z, ee$List(fc$aggregate_array("ref")), zn)
    out <- .is_info(ee$Dictionary(list(
      ref = zfc$aggregate_array("ref"),
      id = zfc$classify(cls$id, "v")$aggregate_array("v"),
      d = zfc$classify(cls$dist, "v")$aggregate_array("v"))))
    o <- order(unlist(out$ref))
    id <- rbind(id, matrix(unlist(out$id), ncol = k, byrow = TRUE)[o, , drop = FALSE])
    dist <- rbind(dist, matrix(unlist(out$d), ncol = k, byrow = TRUE)[o, , drop = FALSE])
  }
  list(id = id, dist = dist)
}

.is_knn_classifiers <- function(object, k) {
  ee <- .is_ee()
  zn <- as.list(.is_znames(object$d))
  ref <- object$zref
  if (object$engine == "local") {
    ref <- as.data.frame(ref)
    names(ref) <- unlist(zn)
    ref$ref <- seq_len(nrow(ref))
    ref <- .is_table_to_ee(ref)
  }
  # One class per reference, so the "nearest class" is the nearest reference.
  cls <- ee$Classifier$minimumDistance(object$metric, as.integer(k))$
    train(ref, "ref", zn)
  list(id = cls, dist = cls$setOutputMode("REGRESSION"))
}

.is_weights <- function(dist, weights) {
  if (weights == "equal") array(1 / ncol(dist), dim(dist)) else {
    w <- 1 / (1 + dist)
    w / rowSums(w)
  }
}

# Standard error of prediction from the disagreement of k neighbors: their
# weighted variance, unbiased, plus the error of the mean itself.
.is_se <- function(y, w) {
  s2 <- rowSums(w^2)
  m <- rowSums(w * y)
  v <- pmax(rowSums(w * y^2) - m^2, 0) / (1 - s2)
  sqrt(v * (1 + s2))
}

#' Get the field records of imputed neighbors
#'
#' @param object An `imputer`.
#' @param nn Output of [find_neighbors()] or [extract_neighbors()].
#' @param weights With several neighbors, `"distance"` (1 / (1 + d)) or `"equal"`.
#' @return A data table with one row per target and record (tree,
#'   voxel, ...). Density columns, such as trees per hectare,
#'   are multiplied by the neighbor weight, so sums over a target stay on their
#'   original per-area basis. Plots without records yield no rows.
#' @export
get_records <- function(object, nn, weights = c("distance", "equal")) {
  weights <- match.arg(weights)
  nn <- as.data.frame(nn)
  k <- sum(grepl("^neighbor_[0-9]+$", names(nn)))
  dist <- as.matrix(nn[, paste0("dist_", seq_len(k)), drop = FALSE])
  w <- .is_weights(dist, weights)
  long <- data.table::data.table(
    target = rep(nn$target, k),
    ref_id = as.character(unlist(nn[, paste0("neighbor_", seq_len(k))],
                                use.names = FALSE)),
    weight = as.numeric(w))
  long <- long[!is.na(long$ref_id), ]
  # The same neighbor can be reached through several footprints.
  long <- data.table::as.data.table(
    stats::aggregate(weight ~ target + ref_id, data = long, FUN = sum))
  .is_join(object, long, "target")
}

.is_join <- function(object, long, by) {
  if (is.null(object$records$data)) {
    stop("Only attributes were given to field_records(); there are no records to get.",
         call. = FALSE)
  }
  out <- merge(long, object$records$data, by = "ref_id", allow.cartesian = TRUE,
               sort = FALSE)
  for (v in object$records$density) {
    data.table::set(out, j = v, value = out[[v]] * out$weight)
  }
  data.table::setcolorder(out, by)
  data.table::setorderv(out, c(by, "ref_id"))
  out[]
}

#' Place imputed records in the landscape
#'
#' Copies the records of the best neighbor, with their measured layout, to every
#' target, so that a field of imputed cells becomes one scene: fuel voxels for a
#' physics-based fire model, a stem map, or anything else with coordinates.
#'
#' @param object An `imputer` whose [field_records()] have `coords`.
#' @param nn Output of [find_neighbors()] or [extract_neighbors()], one row per
#'   grid cell.
#' @param x,y Coordinates of the cell centres in a projected system (metres).
#' @param ground Optional ground elevation of each cell, added to `z`.
#' @param rotate Rotate each square plot by a random multiple of 90 degrees,
#'   which breaks up visible repetition of the same neighbor. A column `azimuth`
#'   turns along.
#' @param cell Cell size in metres. Must equal the plot size, otherwise the
#'   scene has gaps or overlaps. Circular plots leave the corners empty.
#' @param seed Random seed for `rotate`.
#' @return A data table of records with landscape coordinates `x`, `y`, `z`, and
#'   `height`, the height above ground (0 for records without `z`). Plots are
#'   not blended at cell edges.
#' @export
place_records <- function(object, nn, x, y, ground = 0, cell = NULL,
                         rotate = FALSE, seed = 1L) {
  if (is.null(object$records$coords)) {
    stop("These records have no coordinates. Name them in 'coords' of ",
         "field_records(), or use simulate_positions().", call. = FALSE)
  }
  block <- object$records$plot_size
  if (!is.null(cell) && any(abs(block - cell) > 1e-6 * block)) {
    stop(sprintf("Cells of %g m do not match plots of %g x %g m.",
                 cell[1L], block[1L], block[2L]), call. = FALSE)
  }
  if (rotate && block[1L] != block[2L]) {
    stop("Only square plots can be rotated.", call. = FALSE)
  }
  n <- nrow(nn)
  if (length(x) != n || length(y) != n || !length(ground) %in% c(1L, n)) {
    stop("'x', 'y' and 'ground' need one value per row of 'nn'.", call. = FALSE)
  }
  ground <- rep_len(ground, n)
  long <- data.table::data.table(target = seq_len(n), ref_id = nn[["neighbor_1"]])
  out <- merge(long[!is.na(long$ref_id), ], object$records$data, by = "ref_id",
               allow.cartesian = TRUE, sort = FALSE)
  i <- out$target
  dx <- out$x
  dy <- out$y
  if (rotate) {
    set.seed(seed)
    q <- base::sample(0:3, n, replace = TRUE)[i]
    if (is.numeric(out[["azimuth"]])) {
      data.table::set(out, j = "azimuth", value = (out$azimuth - 90 * q) %% 360)
    }
    r <- cbind(dx, -dy, -dx, dy)[cbind(seq_along(q), q + 1L)]
    dy <- cbind(dy, dx, -dy, -dx)[cbind(seq_along(q), q + 1L)]
    dx <- r
  }
  data.table::set(out, j = "height", value = if (is.null(out[["z"]])) numeric(nrow(out)) else out$z)
  data.table::set(out, j = "x", value = x[i] + dx)
  data.table::set(out, j = "y", value = y[i] + dy)
  data.table::set(out, j = "z", value = ground[i] + out$height)
  data.table::setcolorder(out, c("target", "ref_id", "x", "y", "z", "height"))
  data.table::setorderv(out, "target")
  out[]
}
