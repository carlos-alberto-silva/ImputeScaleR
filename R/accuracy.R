#' Accuracy of imputed attributes
#'
#' Compares observed with imputed values. Use it on the result of
#' [cross_validate()], whose samples were withheld: a sample compared with
#' itself as neighbor would look perfect.
#'
#' @param ... One or more results of [cross_validate()] or
#'   [cross_validate_footprints()], named to compare methods. Alternatively
#'   two vectors or data frames, observed first and imputed second.
#' @return A data frame with one row per attribute (and model): `n`, the means,
#'   `r`, `r2` (1 minus the residual over the total sum of squares; negative
#'   when the mean of the observations would do better), `rmse`, `mae` and
#'   `bias` (imputed minus observed) in the units of the attribute, `rmse_pct`
#'   and `bias_pct` relative to the observed mean, and `rmse_scaled`, the RMSE
#'   divided by the standard deviation of the observations. The last compares
#'   attributes and methods, like the scaled RMSD of the package yaImpute.
#' @seealso [plot.imputation_validation()] for the 1:1 figure.
#' @examples
#' g <- gedi_example
#' lists <- field_records(g$trees, summary = "trees", plots = g$plots$plot_id)
#' v <- cross_validate(g$plots, lists, ref_id = g$plots$plot_id, k = 5,
#'                     method = "msn", x_vars = c("rh50", "rh75", "rh98"))
#' accuracy_metrics(v)
#' plot(v, attributes = c("BA", "HL"))
#' @export
accuracy_metrics <- function(...) {
  m <- list(...)
  if (!length(m)) stop("Give a validation, or observed and imputed values.", call. = FALSE)
  valid <- vapply(m, inherits, TRUE, "imputation_validation")
  if (!any(valid)) {
    if (length(m) != 2L) stop("Give observed and imputed values.", call. = FALSE)
    if (!is.data.frame(m[[1L]])) m <- lapply(m, function(v) data.frame(value = v))
    return(.is_metrics(m[[1L]], m[[2L]]))
  }
  if (!all(valid)) stop("Do not mix validations with other objects.", call. = FALSE)
  if (length(m) == 1L && is.null(names(m))) return(m[[1L]]$stats)
  lab <- vapply(m, function(v) v$label, "")
  if (!is.null(names(m))) lab <- ifelse(nzchar(names(m)), names(m), lab)
  do.call(rbind, lapply(seq_along(m), function(i) {
    data.frame(model = lab[i], m[[i]]$stats)
  }))
}

.is_metrics <- function(obs, imp) {
  vars <- names(obs)[vapply(obs, function(v) is.numeric(v) || is.logical(v), TRUE)]
  if (!length(vars) || !all(vars %in% names(imp)) || nrow(obs) != nrow(imp)) {
    stop("Observed and imputed values do not match.", call. = FALSE)
  }
  do.call(rbind, lapply(vars, function(v) {
    ok <- stats::complete.cases(obs[[v]], imp[[v]])
    o <- as.numeric(obs[[v]][ok])
    e <- as.numeric(imp[[v]][ok]) - o
    rmse <- sqrt(mean(e^2))
    ratio <- function(a, b) if (isTRUE(b != 0)) a / b else NA_real_
    data.frame(attribute = v, n = length(o), mean_observed = mean(o),
               mean_imputed = mean(o + e),
               r = suppressWarnings(stats::cor(o + e, o)),
               r2 = 1 - ratio(sum(e^2), sum((o - mean(o))^2)),
               rmse = rmse, rmse_pct = 100 * ratio(rmse, mean(o)),
               rmse_scaled = ratio(rmse, stats::sd(o)), mae = mean(abs(e)),
               bias = mean(e), bias_pct = 100 * ratio(mean(e), mean(o)))
  }))
}

#' Observed against imputed values, with the 1:1 line
#'
#' @param x Result of [cross_validate()] or [cross_validate_footprints()].
#' @param attributes Attributes to draw. The default is all, at most nine.
#' @param labels Optional panel titles, named by attribute.
#' @param palette Name of a palette of [grDevices::hcl.colors()] for the density
#'   of samples, drawn instead of points above 500 samples.
#' @param bins Number of bins per axis of the density.
#' @param ... Not used.
#' @return `x`, invisibly.
#' @seealso [accuracy_metrics()]
#' @export
plot.imputation_validation <- function(x, attributes = NULL, labels = NULL,
                                       palette = "Inferno", bins = 45L, ...) {
  have <- x$stats$attribute
  if (is.null(attributes)) attributes <- utils::head(have, 9L)
  miss <- setdiff(attributes, have)
  if (length(miss)) stop("Not validated: ", paste(miss, collapse = ", "), call. = FALSE)
  k <- length(attributes)
  nc <- ceiling(sqrt(k))
  if (k <= 4L && k != 1L) nc <- if (k == 4L) 2L else k
  old <- graphics::par(mfrow = c(ceiling(k / nc), nc), mar = c(3.6, 3.8, 2.6, 0.8),
                       mgp = c(2.2, 0.5, 0), tcl = -0.25, las = 1, pty = "s")
  on.exit(graphics::par(old))
  pal <- rev(grDevices::hcl.colors(256L, palette))
  for (v in attributes) {
    o <- as.numeric(x$observed[[v]])
    p <- as.numeric(x$predictions[[v]])
    s <- x$stats[have == v, ]
    # A few extreme samples should not squeeze the rest into a corner.
    top <- if (length(o) > 500L) stats::quantile(c(o, p), 0.998) else max(o, p)
    lim <- c(min(0, o, p), top)
    if (diff(lim) <= 0) lim <- lim + c(-0.5, 0.5)
    graphics::plot(NA, xlim = lim, ylim = lim, xlab = "Imputed", ylab = "Observed",
                   xaxs = "i", yaxs = "i", bty = "l", col.lab = "#444444")
    if (length(o) > 500L) {
      b <- seq(lim[1L], lim[2L], length.out = bins + 1L)
      f <- function(z) factor(findInterval(z, b, rightmost.closed = TRUE), seq_len(bins))
      n <- unclass(table(f(p), f(o)))
      n[n == 0] <- NA
      graphics::image(b, b, matrix(log(n), bins), col = pal, add = TRUE)
    } else {
      graphics::points(p, o, pch = 21, col = "white", lwd = 0.5, cex = 1.1,
                       bg = grDevices::adjustcolor(pal[170L], 0.7), xpd = NA)
    }
    graphics::abline(0, 1, lty = 2, lwd = 1.5, col = "#444444")
    title <- if (v %in% names(labels)) labels[[v]] else v
    graphics::title(title, adj = 0, line = 1.4, cex.main = 1.1)
    graphics::mtext(sprintf("RMSE %s (%.0f%%)   bias %s (%.0f%%)   r %.2f",
                            format(signif(s$rmse, 3)), s$rmse_pct,
                            format(signif(s$bias, 2)), s$bias_pct, s$r),
                    side = 3, line = 0.25, adj = 0, cex = 0.62, col = "#444444")
  }
  invisible(x)
}
