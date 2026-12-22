# Internal helpers -----------------------------------------------------------

.is_ee <- function() {
  if (!requireNamespace("reticulate", quietly = TRUE)) {
    stop("Install 'reticulate' for Earth Engine support.", call. = FALSE)
  }
  if (!reticulate::py_module_available("ee")) {
    stop("The Earth Engine Python API ('ee') was not found. Configure Python ",
         "and call ee_initialize() first.", call. = FALSE)
  }
  reticulate::import("ee", convert = TRUE)
}

.is_r <- function(x) {
  if (inherits(x, "python.builtin.object")) reticulate::py_to_r(x) else x
}

.is_info <- function(x) .is_r(x$getInfo())

.is_is_ee <- function(x, what = "") {
  inherits(x, "python.builtin.object") &&
    any(grepl(what, class(x), ignore.case = TRUE))
}

# Table -> ee.FeatureCollection. Earth Engine rejects null geometries in GeoJSON,
# so rows get a dummy point that nothing uses.
.is_table_to_ee <- function(dt) {
  dt <- as.data.frame(dt)
  json <- jsonlite::toJSON(dt, dataframe = "rows", digits = NA, na = "null")
  json <- sub("^\\[", "", sub("\\]$", "", json))
  # Each row object becomes the properties of a feature.
  rows <- strsplit(json, "},{", fixed = TRUE)[[1L]]
  rows[1L] <- sub("^\\{", "", rows[1L])
  rows[length(rows)] <- sub("\\}$", "", rows[length(rows)])
  json <- paste0(
    '{"type":"FeatureCollection","features":[',
    paste0('{"type":"Feature","geometry":{"type":"Point",',
           '"coordinates":[0,0]},"properties":{', rows, "}}",
           collapse = ","), "]}"
  )
  py_json <- reticulate::import("json", convert = FALSE)
  .is_ee()$FeatureCollection(py_json$loads(json))
}

.is_matrix_to_ee <- function(m) {
  .is_ee()$Array(lapply(seq_len(nrow(m)), function(i) as.list(unname(m[i, ]))))
}

.is_check_x <- function(x, vars) {
  miss <- setdiff(vars, names(x))
  if (length(miss)) {
    stop("Predictors missing from the data: ", paste(miss, collapse = ", "),
         call. = FALSE)
  }
  m <- as.matrix(as.data.frame(x)[, vars, drop = FALSE])
  if (!is.numeric(m)) stop("Predictors must be numeric.", call. = FALSE)
  storage.mode(m) <- "double"
  m
}

# k nearest references in embedding space, exact, chunked.
.is_knn <- function(z, zref, k, metric = "euclidean", chunk = 2000L) {
  k <- min(k, nrow(zref))
  id <- matrix(NA_integer_, nrow(z), k)
  d <- matrix(NA_real_, nrow(z), k)
  r2 <- rowSums(zref^2)
  for (s in seq.int(1L, nrow(z), by = chunk)) {
    i <- s:min(s + chunk - 1L, nrow(z))
    zi <- z[i, , drop = FALSE]
    d2 <- if (metric == "euclidean") {
      outer(rowSums(zi^2), r2, "+") - 2 * tcrossprod(zi, zref)
    } else {
      Reduce(`+`, lapply(seq_len(ncol(zref)), function(b) {
        abs(outer(zi[, b], zref[, b], "-"))
      }))
    }
    for (j in seq_along(i)) {
      o <- if (k == 1L) which.min(d2[j, ]) else order(d2[j, ])[seq_len(k)]
      id[i[j], ] <- o
      # Recompute from differences: the expanded form loses digits near zero.
      e <- zref[o, , drop = FALSE] - rep(zi[j, ], each = k)
      d[i[j], ] <- if (metric == "euclidean") sqrt(rowSums(e^2)) else
        rowSums(abs(e))
    }
  }
  list(id = id, dist = d)
}

.is_sym_power <- function(m, p, tol = 1e-10) {
  e <- eigen(m, symmetric = TRUE)
  keep <- e$values > tol * max(e$values)
  v <- e$vectors[, keep, drop = FALSE]
  v %*% (t(v) * e$values[keep]^p)
}
