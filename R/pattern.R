# Spatial pattern: test it in the field, simulate it in the landscape ----------

.is_pattern_class <- function(hi, lo, alpha) {
  ifelse(hi <= alpha / 2, "clustered", ifelse(lo <= alpha / 2, "regular", "random"))
}

#' Monte Carlo test of spatial pattern
#'
#' Classifies every plot as `"clustered"`, `"regular"` or `"random"` by
#' comparing it with simulations of complete spatial randomness.
#'
#' With `x` and `y`, the statistic is Ripley's K, averaged over distances up to
#' half the plot radius. Simulated points share the circular plot, so no edge
#' correction is needed. With `counts`, for subplot tallies without positions,
#' it is the variance-to-mean ratio, which reflects pattern at the spacing of
#' the subplots only. Small tallies have little power: `"random"` then means
#' that no departure was detected, not that the pattern is random.
#'
#' @param id Plot identifier of every point, or of every row of `counts`.
#' @param x,y Point coordinates relative to the plot centre (m).
#' @param radius Plot radius (m).
#' @param counts Matrix with one row per plot and one column per equal-sized
#'   subplot.
#' @param nsim Number of simulations.
#' @param alpha Two-sided significance level.
#' @param min_n Plots with fewer points are returned as `NA`.
#' @param seed Random seed.
#' @return A data frame with `ref_id`, `n`, `index` (above 1 for clustering),
#'   `p` (two-sided) and `pattern`.
#' @export
test_spatial_pattern <- function(id, x = NULL, y = NULL, radius = NULL, counts = NULL,
                         nsim = 999L, alpha = 0.05, min_n = 8L, seed = 1L) {
  set.seed(seed)
  row <- function(d, n, index = NA_real_, sim = NULL, obs = index) {
    if (is.null(sim)) {
      return(data.frame(ref_id = d, n = n, index = NA_real_, p = NA_real_,
                        pattern = NA_character_))
    }
    hi <- (1 + sum(sim >= obs - 1e-12)) / (length(sim) + 1)
    lo <- (1 + sum(sim <= obs + 1e-12)) / (length(sim) + 1)
    data.frame(ref_id = d, n = n, index = index, p = min(1, 2 * min(hi, lo)),
               pattern = .is_pattern_class(hi, lo, alpha))
  }
  if (!is.null(counts)) {
    counts <- as.matrix(counts)
    if (length(id) != nrow(counts) || ncol(counts) < 2L || anyNA(counts)) {
      stop("'counts' needs one complete row per 'id' and two or more subplots.",
           call. = FALSE)
    }
    q <- ncol(counts)
    vmr <- function(m, n) colSums((m - n / q)^2) / (q - 1) / (n / q)
    return(do.call(rbind, lapply(seq_along(id), function(i) {
      n <- sum(counts[i, ])
      if (n < max(min_n, 1)) return(row(as.character(id[i]), n))
      row(as.character(id[i]), n, vmr(cbind(counts[i, ]), n),
          vmr(stats::rmultinom(nsim, n, rep(1 / q, q)), n))
    })))
  }
  if (is.null(x) || is.null(y) || is.null(radius)) {
    stop("Give 'x', 'y' and 'radius', or 'counts'.", call. = FALSE)
  }
  if (any(x^2 + y^2 > (radius * 1.001)^2)) {
    stop("Points fall outside the plot radius.", call. = FALSE)
  }
  r <- seq(radius / 20, radius / 2, length.out = 10L)
  k_mean <- function(px, py) {
    d <- as.numeric(stats::dist(cbind(px, py)))
    # Pairs within r, relative to r^2 so that all distances count alike.
    mean(vapply(r, function(h) sum(d <= h) / h^2, 1))
  }
  do.call(rbind, lapply(split(seq_along(id), as.character(id)), function(i) {
    n <- length(i)
    d <- as.character(id[i[1L]])
    if (n < max(min_n, 2)) return(row(d, n))
    sim <- replicate(nsim, {
      a <- stats::runif(n, 0, 2 * pi)
      h <- radius * sqrt(stats::runif(n))
      k_mean(h * cos(a), h * sin(a))
    })
    obs <- k_mean(x[i], y[i])
    row(d, n, obs / mean(sim), sim, obs)
  })) -> out
  rownames(out) <- NULL
  out
}

# n points in a cell centred on (0, 0); (cx, cy) keeps rows aligned over cells.
.is_scatter <- function(n, cell, pattern, cx, cy, opt) {
  u <- function(m) stats::runif(m, -cell / 2, cell / 2)
  if (pattern == "random") return(cbind(u(n), u(n)))
  if (pattern == "clustered") {
    m <- max(1L, stats::rpois(1L, opt$parents * cell^2 / 1e4))
    j <- sample.int(m, n, replace = TRUE)
    wrap <- function(v) (v + cell / 2) %% cell - cell / 2
    return(cbind(wrap(u(m)[j] + stats::rnorm(n, 0, opt$spread)),
                 wrap(u(m)[j] + stats::rnorm(n, 0, opt$spread))))
  }
  ang <- if (pattern == "rows") opt$angle * pi / 180 else 0
  across <- if (pattern == "rows") opt$row_spacing else cell / sqrt(n)
  along <- cell^2 / (n * across)
  half <- cell * 0.75
  # Centre of the cell in row coordinates.
  ca <- cx * cos(ang) + cy * sin(ang)
  cb <- -cx * sin(ang) + cy * cos(ang)
  for (try in 1:60) {
    a <- seq(ceiling((ca - half) / across), floor((ca + half) / across)) * across
    b <- seq(ceiling((cb - half) / along), floor((cb + half) / along)) * along
    g <- expand.grid(a = a - ca, b = b - cb)
    px <- g$a * cos(ang) - g$b * sin(ang)
    py <- g$a * sin(ang) + g$b * cos(ang)
    keep <- which(px >= -cell / 2 & px < cell / 2 & py >= -cell / 2 & py < cell / 2)
    if (length(keep) >= n) break
    along <- along * 0.95
    if (pattern == "regular") across <- across * 0.95
  }
  if (length(keep) < n) return(cbind(u(n), u(n)))
  keep <- keep[sample.int(length(keep), n)]
  jit <- function(s) stats::rnorm(n, 0, opt$jitter * s)
  ja <- jit(across)
  jb <- jit(along)
  clip <- function(v) pmin(pmax(v, -cell / 2), cell / 2)
  cbind(clip(px[keep] + ja * cos(ang) - jb * sin(ang)),
        clip(py[keep] + ja * sin(ang) + jb * cos(ang)))
}

#' Simulate individual positions for imputed records
#'
#' Turns imputed densities, such as trees per hectare, into individuals with
#' map coordinates. **Positions are simulated**, not predicted: imputation tells
#' what stands in a cell, not where. Within a cell only the number of
#' individuals and their attributes come from the neighbors.
#'
#' Whole individuals are drawn by systematic sampling over all cells, so the
#' landscape total matches the imputed density to within one individual.
#'
#' @param object An `imputer` whose records has a per-hectare density column,
#'   as with `summary = "trees"` in [field_records()].
#' @param nn Output of [find_neighbors()] or [extract_neighbors()], one row per
#'   cell.
#' @param x,y Cell centres in a projected system (m), one per row of `nn`.
#' @param cell Cell size (m).
#' @param pattern `"random"`, `"clustered"`, `"regular"` or `"rows"`: one
#'   value, one per cell, or a vector named by plot, which gives every cell
#'   the pattern of its best neighbor (missing ones become `"random"`).
#' @param parents Clusters per hectare for `"clustered"`.
#' @param spread Standard deviation (m) of positions around a cluster centre.
#' @param row_spacing Distance between rows (m).
#' @param angle Direction of rows, degrees counter-clockwise from the y axis.
#' @param jitter Displacement in `"regular"` and `"rows"`, as a fraction of the
#'   spacing.
#' @param weights See [get_records()].
#' @param replace_coords Records with measured coordinates are refused, because
#'   [place_records()] keeps their layout. `TRUE` simulates new positions anyway.
#' @param seed Random seed.
#' @return A data table with one row per individual: `target`, `ref_id`, `x`,
#'   `y`, `pattern` and the columns of the records.
#' @seealso [test_spatial_pattern()], [plot_scene_3d()]
#' @export
simulate_positions <- function(object, nn, x, y, cell = 30, pattern = "random",
                             parents = 40, spread = 2.5, row_spacing = 3,
                             angle = 0, jitter = 0.1,
                             weights = c("distance", "equal"),
                             replace_coords = FALSE, seed = 1L) {
  if (!is.null(object$records$coords) && !replace_coords) {
    stop("These records have measured coordinates: use place_records(), or set ",
         "'replace_coords = TRUE' to simulate new ones.", call. = FALSE)
  }
  den <- object$records$density
  if (length(den) != 1L) {
    stop("simulate_positions() needs a records with exactly one density column.",
         call. = FALSE)
  }
  n <- nrow(nn)
  if (length(x) != n || length(y) != n) {
    stop("'x' and 'y' need one value per row of 'nn'.", call. = FALSE)
  }
  if (!is.null(names(pattern))) {
    pattern <- unname(pattern[as.character(nn[["neighbor_1"]])])
    pattern[is.na(pattern)] <- "random"
  }
  if (!length(pattern) %in% c(1L, n)) {
    stop("'pattern' needs one value, one per cell, or names of plots.",
         call. = FALSE)
  }
  pattern <- rep_len(as.character(pattern), n)
  bad <- setdiff(pattern, c("random", "clustered", "regular", "rows"))
  if (length(bad)) stop("Unknown pattern: ", paste(bad, collapse = ", "),
                        call. = FALSE)
  nn <- as.data.frame(nn)
  nn$target <- seq_len(n)
  rec <- get_records(object, nn, match.arg(weights))
  set.seed(seed)
  # Expected individuals per record, made whole without changing the total.
  cum <- cumsum(rec[[den]] * cell^2 / 1e4)
  hits <- floor(cum + stats::runif(1L))
  out <- rec[rep(seq_len(nrow(rec)), diff(c(0, hits))), ]
  if (!nrow(out)) return(out)
  opt <- list(parents = parents, spread = spread, row_spacing = row_spacing,
              angle = angle, jitter = jitter)
  px <- py <- numeric(nrow(out))
  for (i in split(seq_len(nrow(out)), out$target)) {
    t <- out$target[i[1L]]
    p <- .is_scatter(length(i), cell, pattern[t], x[t], y[t], opt)
    px[i] <- x[t] + p[, 1L]
    py[i] <- y[t] + p[, 2L]
  }
  data.table::set(out, j = "x", value = px)
  data.table::set(out, j = "y", value = py)
  data.table::set(out, j = "pattern", value = pattern[out$target])
  data.table::set(out, j = c(den, "weight"), value = NULL)
  data.table::setcolorder(out, c("target", "ref_id", "x", "y", "pattern"))
  out[]
}
