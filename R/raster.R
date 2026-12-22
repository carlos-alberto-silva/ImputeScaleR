# Local rasters ----------------------------------------------------------------

# TRUE for a local raster, FALSE for an Earth Engine image.
.is_local <- function(x) {
  if (inherits(x, "python.builtin.object")) return(FALSE)
  if (inherits(x, "SpatRaster")) return(TRUE)
  stop("Give an Earth Engine image or a 'SpatRaster' of the package terra ",
       "(open files with terra::rast()).", call. = FALSE)
}

.is_need_terra <- function() {
  if (!requireNamespace("terra", quietly = TRUE)) {
    stop("Install the package 'terra' to work with rasters.", call. = FALSE)
  }
}

.is_vect <- function(x, crs) {
  if (!inherits(x, "SpatVector")) x <- terra::vect(sf::st_as_sf(x))
  if (nzchar(terra::crs(x)) && nzchar(crs)) terra::project(x, crs) else x
}

# Apply fun(matrix of cells x layers) -> matrix block by block, so rasters larger
# than memory work. The matrix returned must have one column per name.
.is_blockwise <- function(r, names, fun, file = NULL, overwrite = FALSE) {
  if (!is.null(file) && file.exists(file) && !overwrite) {
    stop("'", file, "' exists. Use overwrite = TRUE to replace it.", call. = FALSE)
  }
  out <- terra::rast(r, nlyrs = length(names))
  names(out) <- names
  terra::readStart(r)
  on.exit(terra::readStop(r))
  # Predictors, reference distances and results share the memory.
  n <- max(1L, ceiling(terra::ncell(r) / 2.5e5))
  rows <- unique(round(seq(0, nrow(r), length.out = min(n, nrow(r)) + 1L)))
  terra::writeStart(out, if (is.null(file)) "" else file, overwrite = overwrite,
                    datatype = "FLT4S")
  for (i in seq_len(length(rows) - 1L)) {
    m <- terra::readValues(r, rows[i] + 1L, rows[i + 1L] - rows[i], mat = TRUE)
    terra::writeValues(out, fun(m), rows[i] + 1L, rows[i + 1L] - rows[i])
  }
  terra::writeStop(out)
}

.is_map_local <- function(object, stack, aoi, k, file, overwrite) {
  .is_need_terra()
  if (object$engine != "local") {
    stop("A model trained in Earth Engine cannot map a local raster. Fit it with ",
         "engine = 'local'.", call. = FALSE)
  }
  miss <- setdiff(object$x_vars, names(stack))
  if (length(miss)) {
    stop("Layers missing from the raster: ", paste(miss, collapse = ", "), call. = FALSE)
  }
  r <- stack[[object$x_vars]]
  if (!is.null(aoi)) {
    if (!inherits(aoi, "SpatExtent")) aoi <- .is_vect(aoi, terra::crs(r))
    r <- terra::crop(r, aoi, mask = inherits(aoi, "SpatVector"))
  }
  k <- min(as.integer(k), object$n_ref)
  pn <- paste0("neighbor_", seq_len(k))
  dn <- paste0("dist_", seq_len(k))
  .is_blockwise(r, c(pn, dn, "novelty"), function(m) {
    colnames(m) <- object$x_vars
    v <- matrix(NA_real_, nrow(m), 2L * k + 1L)
    ok <- stats::complete.cases(m)
    if (any(ok)) {
      nn <- .is_knn(unname(.is_encode(object$encoder, m[ok, , drop = FALSE])),
                    object$zref, k, object$metric)
      v[ok, ] <- cbind(matrix(object$ref_plot[nn$id], ncol = k), nn$dist,
                       nn$dist[, 1L] / object$threshold)
    }
    v
  }, file, overwrite)
}

.is_attributes_local <- function(object, map, vars, weights, infl = NULL) {
  .is_need_terra()
  p <- as.data.frame(object$plots)
  k <- .is_image_k(map)
  .is_blockwise(map[[c(paste0("neighbor_", seq_len(k)), paste0("dist_", seq_len(k)))]],
                c(vars, if (length(infl)) paste0(vars, "_se")), function(m) {
    id <- matrix(as.integer(m[, seq_len(k)]), ncol = k)
    w <- .is_weights(m[, k + seq_len(k), drop = FALSE], weights)
    avg <- function(v) rowSums(matrix(v[id], ncol = k) * w)
    fit <- vapply(vars, function(v) {
      r <- object$records$ratios[[v]]
      if (is.null(r)) avg(as.numeric(p[[v]])) else {
        (r$scale * avg(r$num) / pmax(avg(r$den), 1e-9))^r$power
      }
    }, numeric(nrow(m)))
    se <- if (length(infl)) vapply(vars, function(v) {
      infl[[v]] * .is_se(matrix(as.numeric(p[[v]])[id], ncol = k), w)
    }, numeric(nrow(m)))
    matrix(c(fit, se), nrow = nrow(m))
  })
}

.is_extract_local <- function(r, points, bands) {
  .is_need_terra()
  v <- terra::extract(r[[bands]], .is_vect(points, terra::crs(r)), ID = FALSE)
  v <- cbind(row = seq_len(nrow(v)), v)
  v <- v[stats::complete.cases(v), , drop = FALSE]
  if (!nrow(v)) stop("The raster has no valid pixels at the points.", call. = FALSE)
  names(v) <- c("row", bands)
  v
}

# Area (ha) that each reference covers in each zone, by exact pixel fractions.
.is_zones_local <- function(object, map, zones, weights) {
  .is_need_terra()
  k <- .is_image_k(map)
  pn <- paste0("neighbor_", seq_len(k))
  r <- map[[c(pn, paste0("dist_", seq_len(k)))]]
  z <- .is_vect(zones, terra::crs(map))
  e <- terra::align(terra::ext(z), r, snap = "out")
  r <- terra::crop(r, terra::intersect(e, terra::ext(r)))
  r <- c(r, terra::cellSize(r, unit = "ha"))
  v <- terra::extract(r, z, exact = TRUE)
  v <- v[!is.na(v[[pn[1L]]]), , drop = FALSE]
  w <- .is_weights(as.matrix(v[1L + k + seq_len(k)]), weights)
  data.table::data.table(
    zone = rep(v$ID, k),
    ref_id = object$plots$ref_id[as.integer(unlist(v[pn], use.names = FALSE))],
    area = as.numeric(w) * rep(v$fraction * v[[2L * k + 2L]], k))
}

# Reading Earth Engine images ---------------------------------------------------

.is_region_box <- function(image, region) {
  ee <- .is_ee()
  if (is.null(region)) region <- ee$Image(image)$geometry()
  if (is.numeric(region)) {
    if (length(region) != 4L) {
      stop("'region' must be c(xmin, ymin, xmax, ymax) in degrees.", call. = FALSE)
    }
    b <- region
  } else if (inherits(region, "python.builtin.object")) {
    xy <- matrix(unlist(.is_info(region$bounds(1)$coordinates())), ncol = 2L, byrow = TRUE)
    b <- c(min(xy[, 1L]), min(xy[, 2L]), max(xy[, 1L]), max(xy[, 2L]))
  } else {
    if (inherits(region, "SpatVector")) region <- sf::st_as_sf(region)
    b <- as.numeric(sf::st_bbox(sf::st_transform(sf::st_as_sf(region), 4326)))
  }
  if (anyNA(b) || any(!is.finite(b)) || b[3L] - b[1L] > 90 || b[3L] <= b[1L] || b[4L] <= b[2L]) {
    stop("Give 'region': the image has no usable limits.", call. = FALSE)
  }
  b
}

.is_utm <- function(b) {
  zone <- floor(((b[1L] + b[3L]) / 2 + 180) / 6) %% 60 + 1
  sprintf("EPSG:%d", as.integer((if (b[2L] + b[4L] < 0) 32700 else 32600) + zone))
}

.is_box_extent <- function(b, crs) {
  # Edges bend when projected, so follow them.
  s <- seq(0, 1, length.out = 21L)
  x <- b[1L] + (b[3L] - b[1L]) * c(s, s, rep(0:1, each = 21L))
  y <- b[2L] + (b[4L] - b[2L]) * c(rep(0:1, each = 21L), s, s)
  p <- sf::st_as_sf(data.frame(x, y), coords = c("x", "y"), crs = 4326)
  as.numeric(sf::st_bbox(sf::st_transform(p, crs)))
}

.is_read_image <- function(image, region, bands, scale, crs, max_pixels, tile, file = NULL,
                           overwrite = FALSE) {
  .is_need_terra()
  ee <- .is_ee()
  img <- ee$Image(image)
  if (is.null(bands)) bands <- unlist(.is_info(img$bandNames()))
  b <- .is_region_box(image, region)
  if (is.null(crs)) crs <- .is_utm(b)
  e <- .is_box_extent(b, crs)
  if (is.null(scale)) {
    scale <- max(1, ceiling(sqrt((e[3L] - e[1L]) * (e[4L] - e[2L]) / max_pixels)))
  }
  # Snap to multiples of the scale: neighboring regions then share one grid.
  e <- c(floor(e[1:2] / scale), ceiling(e[3:4] / scale)) * scale
  nx <- as.integer(round((e[3L] - e[1L]) / scale))
  ny <- as.integer(round((e[4L] - e[2L]) / scale))
  if (as.numeric(nx) * ny > max_pixels * 1.2) {
    stop(sprintf(paste("%d x %d pixels exceed 'max_pixels'. Use a coarser 'scale' or a smaller",
                       "region, or export the image with Earth Engine's batch tasks."), nx, ny),
         call. = FALSE)
  }
  geom <- if (inherits(region, "python.builtin.object")) region else
    ee$Geometry$Rectangle(as.list(b), "EPSG:4326", FALSE)
  img <- img$select(as.list(bands))$clip(geom)$toFloat()$unmask(-9999, FALSE)
  py <- reticulate::import_from_path(
    "ee_tiles", system.file("python", package = "ImputeScaleR", mustWork = TRUE))
  dir <- tempfile("tiles")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  f <- unlist(py$fetch(img, crs, scale, e[1L], e[4L], nx, ny, as.integer(tile), dir))
  parts <- lapply(f, terra::rast)
  r <- if (length(parts) == 1L) parts[[1L]] else terra::merge(terra::sprc(parts))
  names(r) <- bands
  if (is.null(file)) {
    r <- terra::classify(r, cbind(-9999, NA))
    # Values must outlive the tile files.
    out <- terra::rast(r)
    terra::values(out) <- terra::values(r)
    names(out) <- bands
    return(out)
  }
  terra::classify(r, cbind(-9999, NA), filename = file, overwrite = overwrite,
                  datatype = "FLT4S", gdal = c("COMPRESS=DEFLATE", "PREDICTOR=3"))
}

#' Download a map from Earth Engine
#'
#' Saves an Earth Engine image, such as the result of [map_neighbors()] or
#' [map_attributes()], as a GeoTIFF on your computer. The area is read in tiles,
#' without Google Drive. A downloaded neighbor map works offline in
#' [map_attributes()], [extract_neighbors()] and [summarize_zones()].
#'
#' @param map Earth Engine image.
#' @param file File to write, ending in `.tif`.
#' @param region Area to download: an Earth Engine geometry, `sf` or
#'   `SpatVector` object, or `c(xmin, ymin, xmax, ymax)` in degrees. The default
#'   is the area the image was clipped to. Pixels are masked to an Earth Engine
#'   geometry; for the others the bounding box is saved.
#' @param scale Pixel size in metres. Use the scale at which the predictors of
#'   the model were sampled.
#' @param bands Band names; all by default.
#' @param crs Projected coordinate system in metres, for example
#'   `"EPSG:32616"`. The default is the UTM zone of the area.
#' @param overwrite Replace an existing file?
#' @param max_pixels Refuse larger areas, which are better exported with the
#'   batch tasks of Earth Engine.
#' @param tile Tile size in pixels. Tiles that are too heavy for Earth Engine are
#'   split automatically.
#' @return The map as a `SpatRaster` linked to `file`.
#' @seealso [plot_map()]
#' @export
download_map <- function(map, file, region = NULL, scale = 30, bands = NULL,
                         crs = NULL, overwrite = FALSE, max_pixels = 2.5e7,
                         tile = 256L) {
  if (!inherits(map, "python.builtin.object")) {
    stop("'map' must be an Earth Engine image.", call. = FALSE)
  }
  if (!is.character(file) || !grepl("\\.tiff?$", file, ignore.case = TRUE)) {
    stop("'file' must end in .tif.", call. = FALSE)
  }
  if (file.exists(file) && !overwrite) {
    stop("'", file, "' exists. Use overwrite = TRUE to replace it.", call. = FALSE)
  }
  .is_read_image(map, region, bands, scale, crs, max_pixels, tile, file, overwrite)
}

#' Plot a map, with or without downloading it
#'
#' Draws an Earth Engine image directly, or a map on your computer: a
#' `SpatRaster`, or the name of a file saved by [download_map()].
#'
#' @param map Earth Engine image, `SpatRaster` or file name.
#' @param bands Bands to draw, one panel each. The default leaves out the
#'   neighbor identities, whose numbers have no order.
#' @param region Area to draw; see [download_map()].
#' @param scale For Earth Engine images, pixel size in metres. The default suits
#'   the size of the figure. **At a coarser scale than the model's, Earth Engine
#'   averages the predictors first, so this preview can differ from the full map.**
#' @param palette Name of a palette of [grDevices::hcl.colors()].
#' @param limits Values at the ends of the palette, `c(low, high)` or a list
#'   named by band. The default is the 1st and 99th percentile.
#' @param labels Optional panel titles, named by band.
#' @param na_color Color of pixels without a value.
#' @param max_pixels Number of pixels drawn at most.
#' @return Invisibly, the `SpatRaster` that was drawn.
#' @seealso [download_map()]
#' @examplesIf requireNamespace("terra", quietly = TRUE)
#' r <- terra::rast(system.file("extdata/florida_dem.tif", package = "ImputeScaleR"))
#' names(r) <- "elevation"
#' plot_map(r, labels = c(elevation = "Elevation (m)"))
#' @export
plot_map <- function(map, bands = NULL, region = NULL, scale = NULL,
                     palette = "Inferno", limits = NULL, labels = NULL,
                     na_color = "#dfe6ea", max_pixels = 2.5e5) {
  .is_need_terra()
  if (is.character(map)) {
    if (!file.exists(map)) stop("File not found: ", map, call. = FALSE)
    map <- terra::rast(map)
  }
  local <- .is_local(map)
  have <- if (local) names(map) else unlist(.is_info(.is_ee()$Image(map)$bandNames()))
  if (is.null(bands)) {
    bands <- have[!grepl("^neighbor_[0-9]+$", have)]
    if (!length(bands)) bands <- have
    bands <- utils::head(bands, 9L)
  }
  miss <- setdiff(bands, have)
  if (length(miss)) stop("No such band: ", paste(miss, collapse = ", "), call. = FALSE)
  if (local) {
    r <- map[[bands]]
    if (!is.null(region)) {
      if (is.numeric(region)) {
        region <- sf::st_as_sfc(sf::st_bbox(
          stats::setNames(region, c("xmin", "ymin", "xmax", "ymax")), crs = 4326))
      }
      r <- terra::crop(r, .is_vect(region, terra::crs(r)))
    }
    if (terra::ncell(r) > max_pixels) {
      r <- terra::spatSample(r, max_pixels, method = "regular", as.raster = TRUE)
    }
  } else {
    r <- .is_read_image(map, region, bands, scale, NULL,
                        if (is.null(scale)) max_pixels else 4e6, 256L)
  }
  pal <- grDevices::hcl.colors(256L, palette)
  if (length(bands) > 1L) {
    nc <- ceiling(sqrt(length(bands)))
    old <- graphics::par(mfrow = c(ceiling(length(bands) / nc), nc))
    on.exit(graphics::par(old))
  }
  for (b in bands) {
    v <- terra::values(r[[b]], mat = FALSE)
    v <- v[is.finite(v)]
    if (!length(v)) stop("Band ", b, " has no values in this area.", call. = FALSE)
    lim <- if (is.list(limits)) limits[[b]] else limits
    if (is.null(lim)) lim <- unname(stats::quantile(v, c(0.01, 0.99)))
    if (diff(lim) <= 0) lim <- lim + c(-0.5, 0.5)
    terra::plot(terra::clamp(r[[b]], lim[1L], lim[2L]), col = pal, type = "continuous",
                range = lim, colNA = na_color, axes = FALSE, box = TRUE,
                maxcell = max_pixels, mar = c(1, 1, 2.2, 4.5))
    graphics::mtext(if (b %in% names(labels)) labels[[b]] else b, side = 3, line = 0.4,
                    adj = 0, font = 2)
    w <- diff(graphics::par("usr")[1:2])
    if (!terra::is.lonlat(r, perhaps = TRUE, warn = FALSE)) {
      d <- pretty(c(0, w / 3), 1)[2L]
      if (d > w / 2) d <- d / 2
      terra::sbar(d, xy = "bottomleft", type = "line", lwd = 3, col = "#333333",
                  labels = if (d >= 1000) paste(d / 1000, "km") else paste(d, "m"), cex = 0.8)
    }
  }
  invisible(r)
}
