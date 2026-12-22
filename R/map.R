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
.is_sample_fc <- function(stack, geom, bands, scale) {
  .is_ee()$Image(stack)$select(as.list(bands))$sampleRegions(
    collection = .is_points_fc(geom), scale = scale,
    projection = "EPSG:4326", tileScale = 4L)
}

.is_extract <- function(stack, geom, bands, scale, chunk = 1000L) {
  ee <- .is_ee()
  if (inherits(geom, "SpatVector")) geom <- sf::st_as_sf(geom)
  cols <- c("ref", bands)
  out <- list()
  for (s in seq.int(1L, nrow(geom), by = chunk)) {
    i <- s:min(s + chunk - 1L, nrow(geom))
    fc <- .is_sample_fc(stack, geom[i, ], bands, scale)
    v <- .is_info(fc$reduceColumns(ee$Reducer$toList(length(cols)),
                                   as.list(cols))$get("list"))
    if (!length(v)) next
    v <- matrix(unlist(v), ncol = length(cols), byrow = TRUE)
    v[, 1L] <- i[v[, 1L]]
    out[[length(out) + 1L]] <- v
  }
  if (!length(out)) stop("The stack has no valid pixels at the points.",
                         call. = FALSE)
  out <- as.data.frame(do.call(rbind, out))
  names(out) <- c("row", bands)
  out[order(out$row), ]
}

#' Sample predictors at reference points
#'
#' Reads image predictors on the grid the package maps on. Sample at the scale
#' at which the map will be made: predictors read at 10 m and at 30 m differ
#' enough to change which neighbor is nearest.
#'
#' @param stack Earth Engine image.
#' @param points `sf` or `SpatVector` points.
#' @param bands Band names; all by default.
#' @param scale Scale in metres.
#' @return A data frame with `row`, the row of `points`, and one column per
#'   band. Points over masked pixels are absent.
#' @export
extract_predictors <- function(stack, points, bands = NULL, scale = 30) {
  if (is.null(bands)) {
    bands <- unlist(.is_info(.is_ee()$Image(stack)$bandNames()))
  }
  .is_extract(stack, points, bands, scale)
}

#' Map neighbors wall-to-wall in Earth Engine
#'
#' @param object A `imputer`, trained with either engine.
#' @param stack Earth Engine image whose bands include the predictors.
#' @param aoi Optional Earth Engine geometry used to clip.
#' @param k Neighbors per pixel.
#' @return An Earth Engine image with float bands `neighbor_1..k` (row number of the
#'   neighbor in `object$plots`), `dist_1..k` and `novelty`. Through it
#'   every pixel points to a complete field record. Export it with
#'   `map_download()`.
#' @export
map_neighbors <- function(object, stack, aoi = NULL, k = object$k) {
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
  sum(grepl("^neighbor_[0-9]+$", unlist(.is_info(img$bandNames()))))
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
#' @param map Image from [map_neighbors()].
#' @param vars Numeric columns of `object$plots`; all of them by default. Any
#'   column added there, for example volume, can be mapped too.
#' @param weights Neighbor weighting; see [get_records()].
#' @return An Earth Engine image with one band per attribute. Ratios such as
#'   QMD are formed from averaged components, as they would be from the pooled
#'   records.
#' @export
map_attributes <- function(object, map, vars = NULL,
                                weights = c("distance", "equal")) {
  weights <- match.arg(weights)
  ee <- .is_ee()
  p <- object$plots
  if (is.null(vars)) vars <- names(p)[vapply(p, is.numeric, TRUE)]
  .is_check_x(p, vars)
  k <- .is_image_k(map)
  w <- .is_image_weights(map, k, weights)
  from <- as.list(seq_len(nrow(p)))
  avg <- function(values) {
    Reduce(function(a, b) a$add(b), lapply(seq_len(k), function(j) {
      map$select(paste0("neighbor_", j))$toInt()$
        remap(from, as.list(as.numeric(values)))$toDouble()$multiply(w[[j]])
    }))
  }
  ee$Image$cat(lapply(vars, function(v) {
    r <- object$records$ratios[[v]]
    img <- if (is.null(r)) avg(p[[v]]) else {
      avg(r$num)$divide(avg(r$den)$max(1e-9))$multiply(r$scale)$pow(r$power)
    }
    img$rename(v)
  }))$toFloat()
}

#' Read neighbors from a neighbor map at points
#'
#' @param object A `imputer`.
#' @param map Image from [map_neighbors()].
#' @param points `sf` or `SpatVector` points.
#' @param scale Scale in metres.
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
#' Earth Engine tallies the area assigned to each neighbor inside every polygon,
#' and the records are combined in proportion. No raster is downloaded, so
#' this scales to large landscapes. For tree lists the result is the stand tree
#' list that growth models need.
#'
#' @param object An `imputer`.
#' @param map Image from [map_neighbors()].
#' @param zones `sf` or `SpatVector` polygons, or an Earth Engine geometry.
#' @param scale Scale in metres.
#' @param weights Neighbor weighting; see [get_records()].
#' @return A data table with one row per zone and record: `zone`,
#'   `ref_id`, `weight` (share of the mapped area) and the record, with density
#'   columns expressed per unit area of the zone. Attribute `"neighbors"` holds
#'   the neighbor shares and the mapped area `area_ha` of each zone.
#' @export
summarize_zones <- function(object, map, zones, scale = 30,
                           weights = c("distance", "equal")) {
  weights <- match.arg(weights)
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
  res <- data.table::rbindlist(res)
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
