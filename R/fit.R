# Fit --------------------------------------------------------------------------

#' Fit an imputation model
#'
#' Learns which reference samples resemble a target from its predictors, so
#' that a target can inherit everything recorded at its most similar references
#' (neighbors). Targets can be ICESat-2 segments, GEDI footprints or pixels.
#'
#' @param x Predictors of the reference observations, one row per reference:
#'   a data frame, or, with `stack`, reference points (`sf` or `SpatVector`)
#'   at which the stack is sampled. With `engine = "gee"` it may also be an
#'   Earth Engine `FeatureCollection` that already holds the predictors and a
#'   `ref_id` property containing the plot identifier.
#' @param records What the references pass on, from [field_records()].
#' @param ref_id Identifier of the field plot behind each reference. For field plots this is the
#'   plot itself. For footprints it is the plot imputed to that footprint,
#'   which is how field to footprint to wall-to-wall chaining works; see
#'   [upscale_footprints()]. Defaults to column `ref_id` of `x`.
#' @param method Similarity measure. All methods of `yaImpute::yai()` keep their
#'   names there:
#'   * `"randomForest"` (default): forest proximity, as in Hudak et al. (2008).
#'   * `"msn"`, `"msn2"`, `"msnPP"`: most similar neighbour, by canonical
#'     correlation (`"msnPP"` uses projection pursuit and needs 'ccaPP').
#'   * `"gnn"`: gradient nearest neighbour, canonical correspondence analysis
#'     of the records' composition (square-root species basal area for tree
#'     lists).
#'   * `"mahalanobis"`, `"ica"`, `"euclidean"`, `"raw"`, `"gower"`: unsupervised
#'     distances. At full rank `"ica"` ranks neighbors exactly as
#'     `"mahalanobis"`.
#'   * `"random"`: random neighbors, a baseline.
#'
#'   Two methods are not in yaImpute: `"pmm"` matches on the attributes a
#'   random forest predicts, and `"nn"` (experimental) on those a neural
#'   network predicts.
#' @param engine `"local"` trains in R and converts the trained model to Earth
#'   Engine objects when mapping; every method supports it. `"gee"` trains on
#'   the Earth Engine servers and supports all but `"randomForest"` (Earth
#'   Engine does not expose terminal nodes; `"pmm"` is the forest-based
#'   alternative), `"msnPP"` and `"nn"`.
#' @param x_vars Predictor names. Defaults to all numeric columns of `x`, or
#'   all bands of `stack`.
#' @param stack Optional predictors sampled at `x`: an Earth Engine image or a
#'   `SpatRaster`.
#' @param scale Sampling scale in metres when `stack` is used. Use the scale of
#'   the intended map.
#' @param k Default number of neighbors per target. `1` keeps the variance and
#'   the realism of the field data; larger values reduce error but average.
#' @param steer Plot attributes that steer supervised methods, used as they
#'   are. Defaults to the choice made by [field_records()].
#' @param dims Number of coordinates kept from the random-forest proximity.
#'   All of them (`dims = Inf`) reproduce the proximity ranking exactly, but
#'   each one is a forest that Earth Engine must evaluate.
#' @param ridge Ridge added to correlation matrices. Zero reproduces yaImpute;
#'   about 0.01 to 0.1 stabilises methods that invert them when there are many
#'   correlated bands and few plots.
#' @param p_val,n_vec Canonical vectors kept by the `"msn"` family: those
#'   significant at `p_val`, or exactly `n_vec`. `n_vec` also applies to
#'   `"gnn"`, which otherwise keeps all axes.
#' @param rf_mode `"regression"`, or `"classes"` to bin responses as yaImpute
#'   does by default.
#' @param rf_args,nn_args Lists of tuning arguments. `rf_args`: `ntree` (per
#'   response), `nodesize`, `maxnodes`, and others of
#'   [randomForest::randomForest()]. `nn_args`: `size`, `decay`, `maxit`,
#'   `ensemble`, `folds`.
#' @param seed Random seed.
#' @return An object of class `imputer`.
#' @references
#' Crookston and Finley (2008) \doi{10.18637/jss.v023.i10};
#' Hudak et al. (2008) \doi{10.1016/j.rse.2007.10.009};
#' Falkowski et al. (2010) \doi{10.1139/X09-183}.
#' @examples
#' \dontrun{
#' trees <- field_records(tree_table, summary = "trees",
#'                        plots = plot_metrics$plot_id)
#' fit <- fit_imputation(plot_metrics, trees, ref_id = plot_metrics$plot_id,
#'                     x_vars = c("rh50", "rh98", "cover"))
#' nn  <- find_neighbors(fit, footprints)
#' get_records(fit, nn)
#' }
#' @export
fit_imputation <- function(x, records, ref_id = NULL,
                         method = c("randomForest", "msn", "msn2", "msnPP",
                                    "gnn", "mahalanobis", "ica", "euclidean",
                                    "raw", "gower", "random", "pmm", "nn"),
                         engine = c("local", "gee"),
                         x_vars = NULL, stack = NULL, scale = 30, k = 1L,
                         steer = NULL, dims = 10L, ridge = 0,
                         p_val = 0.05, n_vec = NULL,
                         rf_mode = c("regression", "classes"),
                         rf_args = list(), nn_args = list(), seed = 1L) {
  method <- match.arg(method)
  engine <- match.arg(engine)
  rf_mode <- match.arg(rf_mode)
  if (!method %in% .is_supported[[engine]]) {
    stop("method = '", method, "' cannot be trained in Earth Engine",
         if (method == "randomForest") " (it does not expose terminal nodes)",
         ". Use engine = 'local', which converts the trained model to Earth ",
         "Engine for mapping, or one of: ",
         paste(.is_supported$gee, collapse = ", "), ".", call. = FALSE)
  }
  if (!inherits(records, "field_records")) {
    stop("'records' must come from field_records().", call. = FALSE)
  }
  ids <- records$attributes$ref_id
  y_all <- if (!is.null(steer)) {
    .is_check_x(records$attributes, steer)
  } else if (method == "gnn") {
    if (is.null(records$composition)) {
      stop("Method 'gnn' needs field_records() with 'composition'.", call. = FALSE)
    }
    records$composition
  } else {
    records$steer
  }
  if (method == "gnn" && any(y_all < 0)) {
    stop("Method 'gnn' needs non-negative attributes.", call. = FALSE)
  }
  colnames(y_all) <- paste0("y", seq_len(ncol(y_all)))
  is_fc <- .is_is_ee(x, "featurecollection")
  if (is_fc && engine == "local") {
    stop("A FeatureCollection needs engine = 'gee'.", call. = FALSE)
  }
  if (!is.null(stack)) {
    local <- .is_local(stack)
    if (local && engine == "gee") {
      stop("A local raster needs engine = 'local'.", call. = FALSE)
    }
    if (is.null(x_vars)) {
      x_vars <- if (local) names(stack) else
        unlist(.is_info(.is_ee()$Image(stack)$bandNames()))
    }
  }

  # Resolve neighbors ------------------------------------------------------------
  if (!is_fc) {
    n_in <- nrow(x)
    if (is.null(ref_id)) {
      ref_id <- if ("ref_id" %in% names(x)) x[["ref_id"]] else
        stop("Provide 'ref_id'.", call. = FALSE)
    }
    if (inherits(ref_id, "data.frame")) ref_id <- ref_id[[1L]]
    ref_id <- as.character(ref_id)
    if (length(ref_id) != n_in) stop("'ref_id' must have one value per row of 'x'.",
                                    call. = FALSE)
    ix <- match(ref_id, ids)
    if (anyNA(ix)) {
      stop("Plot(s) absent from the records: ",
           paste(utils::head(unique(ref_id[is.na(ix)]), 5L), collapse = ", "),
           ". Declare plots without records in field_records(), in 'plots' or 'attributes'.", call. = FALSE)
    }
  }

  # Sample the stack -------------------------------------------------------------
  fc <- NULL
  if (!is.null(stack) && !is_fc) {
    if (engine == "gee") {
      fc <- .is_sample_fc(stack, x, x_vars, scale)
    } else {
      s <- .is_extract(stack, x, x_vars, scale)
      ix <- ix[s$row]
      x <- s
    }
  }

  obj <- list(method = method, engine = engine,
              metric = if (method == "gower") "manhattan" else "euclidean",
              k = as.integer(k), records = records,
              plots = records$attributes)
  if (engine == "local") {
    x <- as.data.frame(x)
    if (is.null(x_vars)) {
      x_vars <- setdiff(names(x)[vapply(x, is.numeric, TRUE)], "ref_id")
    }
    m <- .is_check_x(x, x_vars)
    ok <- stats::complete.cases(m)
    if (!all(ok)) {
      warning(sum(!ok), " reference(s) with missing predictors were dropped.",
              call. = FALSE)
    }
    m <- m[ok, , drop = FALSE]
    ix <- ix[ok]
    if (nrow(m) < 10L) stop("Fewer than 10 usable references.", call. = FALSE)
    if (method %in% c("randomForest", "pmm") &&
        any(!grepl("^[A-Za-z_][A-Za-z0-9_]*$", x_vars))) {
      stop("Predictor names must be letters, digits or underscores.",
           call. = FALSE)
    }
    y <- y_all[ix, , drop = FALSE]
    y <- y[, apply(y, 2L, stats::sd) > 0, drop = FALSE]
    set.seed(seed)
    enc <- switch(method,
      randomForest = .is_encode_rf(m, y, rf_args, dims, rf_mode == "classes"),
      random = list(type = "random", seed = as.integer(seed)),
      pmm = .is_encode_pmm(m, y, rf_args),
      nn = .is_encode_nn(m, y, nn_args),
      .is_encode_linear(m, y, method, ridge, p_val, n_vec))
    zref <- if (is.null(enc$zref)) .is_encode(enc, m) else enc$zref
    dimnames(zref) <- NULL
    # Typical distance between different neighbors: the scale for novelty.
    probe <- if (nrow(zref) > 2000L) base::sample(nrow(zref), 2000L) else
      seq_len(nrow(zref))
    nb <- .is_knn(zref[probe, , drop = FALSE], zref, 2L, obj$metric)
    enc$zref <- NULL
    obj <- c(obj, list(
      encoder = enc, x_vars = x_vars, d = ncol(zref), zref = zref,
      ref_plot = ix, n_ref = length(ix),
      threshold = unname(stats::quantile(nb$dist[, 2L], 0.95))))
  } else {
    ee <- .is_ee()
    if (is_fc) {
      if (is.null(x_vars)) stop("Provide 'x_vars' for a FeatureCollection.",
                                call. = FALSE)
      dn <- as.character(unlist(.is_info(x$aggregate_array("ref_id"))))
      ix <- match(dn, ids)
      if (!length(ix) || anyNA(ix)) {
        stop("Every feature needs a 'ref_id' property naming a plot of the ",
             "records.", call. = FALSE)
      }
      if (length(ix) > 5000L) stop("Use at most 5000 references.", call. = FALSE)
      idx <- ee$List$sequence(1L, length(ix))
      fc <- ee$FeatureCollection(x$toList(length(ix))$zip(idx)$map(
        reticulate::py_func(function(r) {
          r <- ee$List(r)
          ee$Feature(r$get(0L))$set("ref", r$get(1L))
        })))
    } else if (is.null(fc)) {
      x <- as.data.frame(x)
      if (is.null(x_vars)) {
        x_vars <- setdiff(names(x)[vapply(x, is.numeric, TRUE)], "ref_id")
      }
      m <- .is_check_x(x, x_vars)
      fc <- .is_table_to_ee(cbind(as.data.frame(m), ref = seq_len(nrow(m))))
    }
    y <- y_all[ix, , drop = FALSE]
    y <- y[, apply(y, 2L, stats::sd) > 0, drop = FALSE]
    yl <- lapply(seq_len(ncol(y)), function(j) ee$List(as.list(unname(y[, j]))))
    fc <- fc$filter(ee$Filter$notNull(as.list(x_vars)))$map(
      # py_func() reserves the argument name "f".
      reticulate::py_func(function(feature) {
        i <- ee$Number(feature$get("ref"))$subtract(1L)
        for (j in seq_along(yl)) {
          feature <- feature$set(colnames(y)[j], yl[[j]]$get(i))
        }
        feature
      }))
    f <- if (method == "random") {
      list(encoder = list(type = "random", seed = as.integer(seed)), d = 1L,
           zref = fc$randomColumn("z1", as.integer(seed)))
    } else {
      .is_fit_ee(fc, x_vars, colnames(y), method, ridge, p_val, n_vec, rf_args,
                 seed)
    }
    cls <- ee$Classifier$minimumDistance(obj$metric, 2L)$
      train(f$zref, "ref", as.list(.is_znames(f$d)))$setOutputMode("REGRESSION")
    d2 <- f$zref$classify(cls, "d")$aggregate_array("d")
    d2 <- matrix(unlist(.is_info(d2)), ncol = 2L, byrow = TRUE)[, 2L]
    obj <- c(obj, list(
      encoder = f$encoder, x_vars = x_vars, d = f$d, zref = f$zref,
      ref_plot = ix, n_ref = length(d2),
      threshold = unname(stats::quantile(d2, 0.95))))
  }
  class(obj) <- "imputer"
  obj
}

#' @export
print.imputer <- function(x, ...) {
  cat("Imputer (", x$records$type, "): method '", x$method, "', trained ",
      if (x$engine == "gee") "in Earth Engine" else "locally", "\n",
      "  references: ", x$n_ref, "  plots: ",
      length(unique(x$ref_plot)), "  records: ",
      nrow(x$records$data), "\n",
      "  predictors: ", length(x$x_vars), "  coordinates: ", x$d,
      "  default k: ", x$k, "\n", sep = "")
  if (x$encoder$type == "rf") {
    cat(sprintf("  coordinates keep %.0f%% of forest proximity variation\n",
                100 * x$encoder$captured))
  }
  invisible(x)
}
