# Earth Engine mapping ---------------------------------------------------------

.is_points_fc <- function(geom) {
  if (inherits(geom, "SpatVector")) geom <- sf::st_as_sf(geom)
  geom <- sf::st_transform(sf::st_as_sf(geom), 4326)
  xy <- sf::st_coordinates(geom)
  json <- paste0(
    '{"type":"FeatureCollection","features":[', paste0(sprintf(paste0(
      '{"type":"Feature","geometry":{"type":"Point","coordinates":[%.8f,%.8f]},',
      '"properties":{"ref":%d}}'), xy[, 1L], xy[, 2L], seq_len(nrow(xy))),
      collapse = ","), "]}")
  .is_ee()$FeatureCollection(
    reticulate::import("json", convert = FALSE)$loads(json))
}

# A fixed grid: by default Earth Engine samples on the projection of the first
# band, so the same point could read different pixels from stack and from map.
.is_sample_fc <- function(stack, geom, bands, scale, tile_scale = 4L) {
  .is_ee()$Image(stack)$select(as.list(bands))$sampleRegions(
    collection = .is_points_fc(geom), scale = scale,
    projection = "EPSG:4326", tileScale = tile_scale)
}

# Each scattered point makes Earth Engine compute a whole tile against every
# reference. On a memory error use smaller tiles, then fewer points per request.
.is_with_less_memory <- function(i, get, tile_scale = 4L) {
  tryCatch(get(i, tile_scale), error = function(e) {
    if (!grepl("memory|timed out", conditionMessage(e), ignore.case = TRUE)) stop(e)
    if (tile_scale < 16L) return(.is_with_less_memory(i, get, 16L))
    if (length(i) < 2L) stop(e)
    h <- length(i) %/% 2L
    rbind(.is_with_less_memory(i[seq_len(h)], get, 16L),
          .is_with_less_memory(i[-seq_len(h)], get, 16L))
  })
}

.is_extract <- function(stack, geom, bands, scale, chunk = 1000L) {
  if (.is_local(stack)) return(.is_extract_local(stack, geom, bands))
  ee <- .is_ee()
  if (inherits(geom, "SpatVector")) geom <- sf::st_as_sf(geom)
  cols <- c("ref", bands)
  out <- list()
  for (s in seq.int(1L, nrow(geom), by = chunk)) {
    i <- s:min(s + chunk - 1L, nrow(geom))
    out[[length(out) + 1L]] <- .is_with_less_memory(i, function(j, tile_scale) {
      fc <- .is_sample_fc(stack, geom[j, ], bands, scale, tile_scale)
      v <- .is_info(fc$reduceColumns(ee$Reducer$toList(length(cols)),
                                     as.list(cols))$get("list"))
      if (!length(v)) return(NULL)
      v <- matrix(unlist(v), ncol = length(cols), byrow = TRUE)
      v[, 1L] <- j[v[, 1L]]
      v
    })
  }
  out <- do.call(rbind, out)
  if (is.null(out)) stop("The stack has no valid pixels at the points.",
                         call. = FALSE)
  out <- as.data.frame(out)
  names(out) <- c("row", bands)
  out[order(out$row), ]
}

#' Sample predictors at reference points
#'
#' Reads image predictors on the grid the package maps on. Sample at the scale
#' at which the map will be made: predictors read at 10 m and at 30 m differ
#' enough to change which neighbor is nearest.
#'
#' @param stack Earth Engine image, or a `SpatRaster` on your computer.
#' @param points `sf` or `SpatVector` points.
#' @param bands Band names; all by default.
#' @param scale Scale in metres. Local rasters are read at their own resolution.
#' @return A data frame with `row`, the row of `points`, and one column per
#'   band. Points over masked pixels are absent.
#' @export
extract_predictors <- function(stack, points, bands = NULL, scale = 30) {
  if (is.null(bands)) {
    bands <- if (.is_local(stack)) names(stack) else
      unlist(.is_info(.is_ee()$Image(stack)$bandNames()))
  }
  .is_extract(stack, points, bands, scale)
}

#' Map neighbors wall-to-wall, in Earth Engine or on your computer
#'
#' With an Earth Engine image the map is computed in the cloud. With a local
#' `SpatRaster` of the same predictors everything runs on your computer, block by
#' block, and no Earth Engine account is needed.
#'
#' @param object An `imputer`. Local rasters need a model trained with
#'   `engine = "local"`; Earth Engine images take either.
#' @param stack Earth Engine image or `SpatRaster` whose bands include the
#'   predictors, under the names used in the model.
#' @param aoi Optional area: an Earth Engine geometry for images; `sf`,
#'   `SpatVector` or `SpatExtent` for local rasters.
#' @param k Neighbors per pixel.
#' @param file,overwrite For local rasters, an optional GeoTIFF to write to.
#' @return An image of the same kind as `stack` with bands `neighbor_1..k` (row
#'   number of the neighbor in `object$plots`), `dist_1..k` and `novelty`.
#'   Through it every pixel points to a complete field record. Save Earth Engine
#'   maps with [download_map()] and draw either kind with [plot_map()].
#' @export
map_neighbors <- function(object, stack, aoi = NULL, k = object$k, file = NULL,
                          overwrite = FALSE) {
  stopifnot(inherits(object, "imputer"))
  if (.is_local(stack)) return(.is_map_local(object, stack, aoi, k, file, overwrite))
  if (!is.null(file)) stop("Save Earth Engine maps with download_map().", call. = FALSE)
  ee <- .is_ee()
  k <- min(as.integer(k), object$n_ref)
  z <- .is_encode_image(object, stack)
  cls <- .is_knn_classifiers(object, k)
  pn <- paste0("neighbor_", seq_len(k))
  dn <- paste0("dist_", seq_len(k))
  id <- z$classify(cls$id, "id")
  d <- z$classify(cls$dist, "d")
  if (k > 1L) {
    id <- id$arrayFlatten(list(as.list(pn)))
    d <- d$arrayFlatten(list(as.list(dn)))
  } else {
    id <- id$rename(pn)
    d <- d$rename(dn)
  }
  from <- as.list(seq_along(object$ref_plot))
  to <- as.list(object$ref_plot)
  id <- ee$Image$cat(lapply(pn, function(b) {
    id$select(b)$toInt()$remap(from, to)$rename(b)
  }))
  out <- id$addBands(d)$addBands(
    d$select("dist_1")$divide(object$threshold)$rename("novelty"))$toFloat()
  if (!is.null(aoi)) out <- out$clip(aoi)
  out
}

.is_image_k <- function(img) {
  b <- if (.is_local(img)) names(img) else unlist(.is_info(img$bandNames()))
  k <- sum(grepl("^neighbor_[0-9]+$", b))
  if (!k) stop("'map' must come from map_neighbors().", call. = FALSE)
  k
}

# Factor per attribute that brings the standard errors in line with the errors
# of withheld plots.
.is_inflation <- function(vars, k, calibration) {
  if (k < 2L) {
    stop("Uncertainty needs several neighbors: use map_neighbors(k = 5) or more.",
         call. = FALSE)
  }
  out <- stats::setNames(rep(1, length(vars)), vars)
  if (is.null(calibration)) return(out)
  u <- if (inherits(calibration, "imputation_validation")) calibration$uncertainty
  if (is.null(u)) {
    stop("'calibration' must be a result of cross_validate() with k of 2 or more.",
         call. = FALSE)
  }
  if (calibration$k != k) {
    stop(sprintf("The calibration has k = %d, the map k = %d.", calibration$k, k),
         call. = FALSE)
  }
  f <- u$error_ratio[match(vars, u$attribute)]
  if (anyNA(f)) stop("Not validated: ", paste(vars[is.na(f)], collapse = ", "), call. = FALSE)
  stats::setNames(f, vars)
}

.is_image_weights <- function(img, k, weights) {
  ee <- .is_ee()
  if (weights == "equal" || k == 1L) {
    return(lapply(seq_len(k), function(j) ee$Image$constant(1 / k)))
  }
  w <- lapply(seq_len(k), function(j) {
    img$select(paste0("dist_", j))$add(1)$pow(-1)
  })
  tot <- Reduce(function(a, b) a$add(b), w)
  lapply(w, function(v) v$divide(tot))
}

#' Attribute maps from a neighbor map
#'
#' Any plot attribute follows from the neighbors, so all layers are mutually
#' consistent.
#'
#' @param object A `imputer`.
#' @param map Result of [map_neighbors()]: an Earth Engine image or a
#'   `SpatRaster`, computed locally or downloaded.
#' @param vars Numeric columns of `object$plots`; all of them by default. Any
#'   column added there, for example volume, can be mapped too.
#' @param weights Neighbor weighting; see [get_records()].
#' @param uncertainty Add a band `<attribute>_se` with the standard error of
#'   prediction of every pixel? It needs a map with several neighbors, better
#'   five or more: it measures how much the plots most similar to the pixel
#'   disagree with each other.
#' @param calibration Optional result of [cross_validate()] made with the same
#'   `k`. The standard errors are then multiplied by the ratio of the errors
#'   found for withheld plots to the errors expected.
#' @details The standard error describes one pixel compared with one new field
#'   plot. Errors of neighboring pixels are alike, so the uncertainty of a stand
#'   or landscape total does not follow from adding pixels as if they were
#'   independent. It cannot show conditions without any similar plot: read it
#'   next to `novelty`, where values above 1 mark extrapolation.
#' @return An image of the same kind as `map` with one band per attribute. Ratios such as
#'   QMD are formed from averaged components, as they would be from the pooled
#'   records.
#' @export
map_attributes <- function(object, map, vars = NULL,
                                weights = c("distance", "equal"),
                           uncertainty = FALSE, calibration = NULL) {
  weights <- match.arg(weights)
  p <- object$plots
  if (is.null(vars)) vars <- names(p)[vapply(p, is.numeric, TRUE)]
  .is_check_x(p, vars)
  local <- .is_local(map)
  k <- .is_image_k(map)
  infl <- if (uncertainty) .is_inflation(vars, k, calibration)
  if (local) return(.is_attributes_local(object, map, vars, weights, infl))
  ee <- .is_ee()
  w <- .is_image_weights(map, k, weights)
  from <- as.list(seq_len(nrow(p)))
  avg <- function(values) {
    Reduce(function(a, b) a$add(b), lapply(seq_len(k), function(j) {
      map$select(paste0("neighbor_", j))$toInt()$
        remap(from, as.list(as.numeric(values)))$toDouble()$multiply(w[[j]])
    }))
  }
  mean_of <- lapply(vars, function(v) {
    r <- object$records$ratios[[v]]
    img <- if (is.null(r)) avg(p[[v]]) else {
      avg(r$num)$divide(avg(r$den)$max(1e-9))$multiply(r$scale)$pow(r$power)
    }
    img$rename(v)
  })
  if (uncertainty) {
    s2 <- Reduce(function(a, b) a$add(b), lapply(w, function(v) v$pow(2)))
    mean_of <- c(mean_of, lapply(vars, function(v) {
      y <- as.numeric(p[[v]])
      avg(y^2)$subtract(avg(y)$pow(2))$max(0)$divide(s2$multiply(-1)$add(1))$
        multiply(s2$add(1))$sqrt()$multiply(infl[[v]])$rename(paste0(v, "_se"))
    }))
  }
  # Band arithmetic drops the area the map was clipped to.
  ee$Image$cat(mean_of)$toFloat()$clip(map$geometry())
}

#' Read neighbors from a neighbor map at points
#'
#' @param object A `imputer`.
#' @param map Result of [map_neighbors()]: an Earth Engine image or a
#'   `SpatRaster`, computed locally or downloaded.
#' @param points `sf` or `SpatVector` points.
#' @param scale Scale in metres, for Earth Engine images.
#' @return The same table as [find_neighbors()], ready for
#'   [get_records()]; `target` is the row of `points`.
#' @export
extract_neighbors <- function(object, map, points, scale = 30) {
  k <- .is_image_k(map)
  pn <- paste0("neighbor_", seq_len(k))
  dn <- paste0("dist_", seq_len(k))
  v <- .is_extract(map, points, c(pn, dn, "novelty"), scale)
  names(v)[1L] <- "target"
  for (p in pn) v[[p]] <- object$plots$ref_id[v[[p]]]
  data.table::as.data.table(v)
}

#' Pooled records for zones
#'
#' Tallies the area assigned to each neighbor inside every polygon,
#' and the records are combined in proportion. With an Earth Engine map this
#' happens in the cloud and no raster is downloaded. For tree lists the result is the stand tree
#' list that growth models need.
#'
#' @param object An `imputer`.
#' @param map Result of [map_neighbors()]: an Earth Engine image or a
#'   `SpatRaster`, computed locally or downloaded.
#' @param zones `sf` or `SpatVector` polygons, or an Earth Engine geometry.
#' @param scale Scale in metres, for Earth Engine images.
#' @param weights Neighbor weighting; see [get_records()].
#' @return A data table with one row per zone and record: `zone`,
#'   `ref_id`, `weight` (share of the mapped area) and the record, with density
#'   columns expressed per unit area of the zone. Attribute `"neighbors"` holds
#'   the neighbor shares and the mapped area `area_ha` of each zone.
#' @export
summarize_zones <- function(object, map, zones, scale = 30,
                           weights = c("distance", "equal")) {
  weights <- match.arg(weights)
  res <- if (.is_local(map)) .is_zones_local(object, map, zones, weights) else
    .is_zones_ee(object, map, zones, scale, weights)
  if (!nrow(res)) stop("No mapped pixels inside the zones.", call. = FALSE)
  res <- data.table::as.data.table(
    stats::aggregate(area ~ zone + ref_id, data = res, FUN = sum))
  tot <- tapply(res$area, res$zone, sum)
  data.table::set(res, j = "area_ha",
                  value = as.numeric(tot[as.character(res$zone)]))
  data.table::set(res, j = "weight", value = res$area / res$area_ha)
  data.table::set(res, j = "area", value = NULL)
  out <- .is_join(object, res[, c("zone", "ref_id", "weight")], "zone")
  data.table::setattr(out, "neighbors", res)
  out[]
}

.is_zones_ee <- function(object, map, zones, scale, weights) {
  ee <- .is_ee()
  if (inherits(zones, "python.builtin.object")) {
    geoms <- list(zones)
  } else {
    if (inherits(zones, "SpatVector")) zones <- sf::st_as_sf(zones)
    zones <- sf::st_transform(sf::st_as_sf(zones), 4326)
    path <- tempfile(fileext = ".geojson")
    on.exit(unlink(path), add = TRUE)
    sf::st_write(sf::st_sf(geometry = sf::st_geometry(zones)), path, quiet = TRUE)
    gj <- jsonlite::read_json(path, simplifyVector = FALSE)
    geoms <- lapply(gj$features, function(f) ee$Geometry(f$geometry))
  }
  k <- .is_image_k(map)
  w <- .is_image_weights(map, k, weights)
  red <- ee$Reducer$sum()$group(groupField = 1L, groupName = "ref_id")
  res <- lapply(seq_along(geoms), function(i) {
    req <- lapply(seq_len(k), function(j) {
      ee$Image$pixelArea()$divide(1e4)$multiply(w[[j]])$
        addBands(map$select(paste0("neighbor_", j))$toInt())$
        reduceRegion(reducer = red, geometry = geoms[[i]], scale = scale,
                     maxPixels = 1e10, tileScale = 4L)$get("groups")
    })
    g <- unlist(.is_info(ee$List(req)), recursive = FALSE)
    if (!length(g)) return(NULL)
    data.table::data.table(
      zone = i,
      ref_id = object$plots$ref_id[vapply(g, function(r) as.integer(r$ref_id), 1L)],
      area = vapply(g, function(r) as.numeric(r$sum), 1))
  })
  data.table::rbindlist(res)
}
