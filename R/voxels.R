#' View imputed voxels in 3-D
#'
#' Draws voxels, such as those returned by [place_records()], as cubes colored
#' by one of their values.
#'
#' @param voxels Data frame with voxel centres `x`, `y`, `z` (m) and the column
#'   named by `value`.
#' @param value Column that sets the color.
#' @param voxel_size Edge length of a voxel (m).
#' @param palette Name of a palette of [grDevices::hcl.colors()], for example
#'   `"Inferno"`, `"Viridis"` or `"Mako"`.
#' @param limits Values at the two ends of the palette. The default is the 1st
#'   and 99th percentile. Values outside take the end colors.
#' @param log Color by the logarithm of `value`?
#' @param fill Share of the voxel edge that is drawn, so that gaps show.
#' @param max_voxels Refuse larger scenes.
#' @param background Background color.
#' @inheritParams plot_scene_3d
#' @return Invisibly, a list with the `limits` and `colors` of the palette.
#' @seealso [place_records()], [plot_scene_3d()]
#' @examplesIf interactive() && requireNamespace("rgl", quietly = TRUE)
#' plot_voxels_3d(subset(fuel_example$voxels, plot_id == "V01"))
#' @export
plot_voxels_3d <- function(voxels, value = "bulk_density", voxel_size = 1,
                           palette = "Inferno", limits = NULL, log = FALSE,
                           fill = 0.92, max_voxels = 2e5, background = "white",
                           file = NULL, theta = 30, phi = -65, zoom = 0.7,
                           size = c(1200, 800)) {
  if (!requireNamespace("rgl", quietly = TRUE)) {
    stop("Install the package 'rgl' to draw 3-D scenes.", call. = FALSE)
  }
  d <- as.data.frame(voxels)
  miss <- setdiff(c("x", "y", "z", value), names(d))
  if (length(miss)) stop("'voxels' lacks: ", paste(miss, collapse = ", "), call. = FALSE)
  if (!is.numeric(d[[value]])) stop("'", value, "' must be numeric.", call. = FALSE)
  if (nrow(d) > max_voxels) {
    stop(sprintf("%d voxels exceed 'max_voxels'. Draw a smaller area.", nrow(d)),
         call. = FALSE)
  }
  if (!is.null(file) && !grepl("\\.(html|png)$", file)) {
    stop("'file' must end in .html or .png.", call. = FALSE)
  }
  d <- d[stats::complete.cases(d[c("x", "y", "z", value)]), ]
  if (!nrow(d)) stop("There are no voxels to draw.", call. = FALSE)
  v <- d[[value]]
  if (log && any(v <= 0)) stop("'log' needs positive values.", call. = FALSE)
  if (is.null(limits)) limits <- unname(stats::quantile(v, c(0.01, 0.99)))
  f <- if (log) base::log else identity
  span <- diff(f(limits))
  u <- if (span > 0) pmin(pmax((f(v) - f(limits[1L])) / span, 0), 1) else rep(0.5, length(v))
  pal <- grDevices::hcl.colors(256L, palette)
  old <- options(rgl.useNULL = !interactive() && !grepl("png$", paste0(file, "")))
  on.exit(options(old), add = TRUE)
  rgl::open3d(windowRect = c(40, 40, 40 + size[1L], 40 + size[2L]))
  if (!interactive()) on.exit(try(rgl::close3d(), silent = TRUE), add = TRUE)
  rgl::bg3d(background)
  # Eight corners and six outward faces of a cube.
  k <- as.matrix(expand.grid(x = c(-1, 1), y = c(-1, 1), z = c(-1, 1))) * fill * voxel_size / 2
  q <- c(1, 3, 4, 2, 5, 6, 8, 7, 1, 2, 6, 5, 3, 7, 8, 4, 1, 5, 7, 3, 2, 4, 8, 6)
  n <- nrow(d)
  i <- rep(seq_len(n), each = length(q))
  p <- cbind(d$x[i] - min(d$x), d$y[i] - min(d$y), d$z[i]) + k[rep(q, n), ]
  rgl::quads3d(p, color = pal[1L + round(255 * u)][i], specular = "black")
  rgl::aspect3d("iso")
  .is_scene_view(theta, phi, zoom)
  .is_scene_save(file, size, "Imputed voxels")
  invisible(list(limits = limits, colors = pal))
}
