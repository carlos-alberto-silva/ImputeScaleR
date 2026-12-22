# Field -> footprint/segment -> wall-to-wall --------------------------------

#' Chain field plots to footprints or segments to wall-to-wall predictors
#'
#' Stage 1 (`object`) links field plots to ICESat-2 segments or GEDI footprints
#' through lidar metrics. This function imputes a field plot to every footprint
#' and fits stage 2, which links the footprints to image predictors. The many
#' footprints then act as references, each carrying a real field record.
#'
#' @param object Stage 1 `imputer`, trained on lidar metrics.
#' @param footprints Lidar metrics of the segments or footprints. A data frame
#'   that also holds the image predictors `x_vars`, or an `sf`/`SpatVector`
#'   when `stack` is given.
#' @param x_vars,stack,scale,method,engine,... Passed to [fit_imputation()].
#' @param max_novelty Footprints whose best neighbor is further than this (in
#'   units of `novelty`) are dropped: no field plot represents them.
#' @param max_n Maximum number of footprints, sampled at random. Earth Engine
#'   compares every pixel with every reference.
#' @param seed Random seed.
#' @return A stage 2 `imputer`; the footprint imputation is in
#'   `$stage1`.
#' @export
upscale_footprints <- function(object, footprints, x_vars = NULL, stack = NULL,
                             scale = 30, method = "randomForest",
                             engine = "local", ...,
                             max_novelty = 1, max_n = 2000L, seed = 1L) {
  tab <- if (inherits(footprints, "SpatVector")) {
    as.data.frame(footprints)
  } else if (inherits(footprints, "sf")) {
    sf::st_drop_geometry(footprints)
  } else {
    as.data.frame(footprints)
  }
  if (is.null(stack) && is.null(x_vars)) {
    stop("Provide 'stack', or 'x_vars' naming the image predictors.",
         call. = FALSE)
  }
  nn <- find_neighbors(object, tab, k = 1L)
  keep <- which(!is.na(nn$neighbor_1) & nn$novelty <= max_novelty)
  dropped <- nrow(tab) - length(keep)
  if (length(keep) > max_n) {
    set.seed(seed)
    keep <- sort(base::sample(keep, max_n))
  }
  message(sprintf("%d of %d footprints used (%d without a representative plot).",
                  length(keep), nrow(tab), dropped))
  fp <- if (is.null(stack)) tab[keep, , drop = FALSE] else footprints[keep, ]
  out <- fit_imputation(fp, object$records, ref_id = nn$neighbor_1[keep],
                      method = method, engine = engine, x_vars = x_vars,
                      stack = stack, scale = scale,
                      seed = seed, ...)
  out$stage1 <- nn
  out
}
