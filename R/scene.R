# 3-D scenes -------------------------------------------------------------------

.is_utm_region <- function(extent, crs, buffer) {
  e <- as.numeric(extent) + c(-buffer, buffer, -buffer, buffer)
  box <- sf::st_bbox(c(xmin = e[1L], ymin = e[3L], xmax = e[2L], ymax = e[4L]),
                     crs = sf::st_crs(crs))
  list(e = e, epsg = paste0("EPSG:", sf::st_crs(crs)$epsg), box = box)
}

.is_fetch <- function(img, extent, crs, scale, buffer) {
  if (is.na(sf::st_crs(crs)$epsg) || isTRUE(sf::st_is_longlat(sf::st_crs(crs)))) {
    stop("'crs' must be a projected EPSG code in metres.", call. = FALSE)
  }
  r <- .is_utm_region(extent, crs, buffer)
  ee <- .is_ee()
  region <- ee$Geometry$Rectangle(as.list(r$e[c(1, 3, 2, 4)]), r$epsg, FALSE)
  url <- ee$Image(img)$getDownloadURL(list(
    region = region, crs = r$epsg, scale = scale, format = "GEO_TIFF"))
  f <- tempfile(fileext = ".tif")
  utils::download.file(url, f, mode = "wb", quiet = TRUE)
  terra::rast(f)
}

#' Ground elevation and imagery for a 3-D scene
#'
#' `get_terrain()` reads a file or fetches elevation from Earth Engine;
#' `get_imagery()` fetches a true-colour image to drape on it.
#'
#' SRTM and NASADEM are radar *surface* models: under dense forest they lie
#' several metres above the ground. In the United States prefer `"3dep"`, a
#' lidar-based terrain model, elsewhere your own terrain model.
#'
#' @param source For `get_terrain()`, `"3dep"` (10 m, United States), `"nasadem"`
#'   or `"srtm"` (30 m, near-global), an Earth Engine image, a `SpatRaster` or
#'   a file name. For `get_imagery()`, `"sentinel2"`, `"naip"` (United States),
#'   an Earth Engine image with three bands scaled 0-255, a `SpatRaster` or a
#'   file name.
#' @param extent `c(xmin, xmax, ymin, ymax)` in `crs`.
#' @param crs Projected coordinate system, such as `"EPSG:32616"`.
#' @param scale Pixel size (m).
#' @param buffer Margin around `extent` (m).
#' @param dates Start and end date of the imagery.
#' @return A `SpatRaster` in `crs`.
#' @export
get_terrain <- function(source = "3dep", extent, crs, scale = 10, buffer = 15) {
  if (is.character(source) && !file.exists(source)) {
    ee <- .is_ee()
    source <- switch(source,
      # Interpolate tiles before mosaicking: a mosaic has a 1-degree grid.
      "3dep" = ee$ImageCollection("USGS/3DEP/10m_collection")$select("elevation")$
        map(reticulate::py_func(function(tile) {
          ee$Image(tile)$resample("bilinear")
        }))$mosaic(),
      nasadem = ee$Image("NASA/NASADEM_HGT/001")$select("elevation")$
        resample("bilinear"),
      srtm = ee$Image("USGS/SRTMGL1_003")$select("elevation")$
        resample("bilinear"),
      stop("Unknown elevation source or missing file: ", source, call. = FALSE))
    source <- source$toFloat()
  }
  .is_scene_raster(source, extent, crs, scale, buffer, "bilinear")[[1L]]
}

#' @rdname get_terrain
#' @export
get_imagery <- function(source = "sentinel2", extent, crs, scale = 10,
                        buffer = 15, dates = c("2023-01-01", "2024-01-01")) {
  if (is.character(source) && !file.exists(source)) {
    ee <- .is_ee()
    r <- .is_utm_region(extent, crs, buffer)
    area <- ee$Geometry$Rectangle(as.list(r$e[c(1, 3, 2, 4)]), r$epsg, FALSE)
    source <- switch(source,
      sentinel2 = ee$ImageCollection("COPERNICUS/S2_SR_HARMONIZED")$
        filterBounds(area)$filterDate(dates[1L], dates[2L])$
        filter(ee$Filter$lt("CLOUDY_PIXEL_PERCENTAGE", 20))$
        select(list("B4", "B3", "B2"))$median()$
        visualize(min = 0, max = 2000, gamma = 1.2),
      naip = ee$ImageCollection("USDA/NAIP/DOQQ")$filterBounds(area)$
        filterDate(dates[1L], dates[2L])$select(list("R", "G", "B"))$mosaic(),
      stop("Unknown image source or missing file: ", source, call. = FALSE))
  }
  r <- .is_scene_raster(source, extent, crs, scale, buffer, "near")[[1:3]]
  # 255 would become missing when the image is saved in 8 bits.
  if (isTRUE(max(terra::minmax(r, compute = TRUE)) == 255)) {
    r <- terra::clamp(r, upper = 254)
  }
  r
}

.is_scene_raster <- function(source, extent, crs, scale, buffer, method) {
  if (is.character(source)) source <- terra::rast(source)
  if (!inherits(source, "SpatRaster")) {
    return(.is_fetch(source, extent, crs, scale, buffer))
  }
  e <- as.numeric(extent) + c(-buffer, buffer, -buffer, buffer)
  out <- terra::project(source, terra::rast(terra::ext(e), resolution = scale,
                                            crs = crs), method = method)
  if (all(is.na(terra::values(out[[1L]])))) {
    stop("The raster does not cover the scene.", call. = FALSE)
  }
  out
}

# Radius of the crown, relative to its maximum, from base (0) to top (1).
.is_crown_profile <- function(form, u) {
  switch(form,
         cone = ifelse(u < 0.12, 0.35 + 0.65 * u / 0.12, (1 - u) / 0.88),
         ellipsoid = 2 * sqrt(pmax(u * (1 - u), 0)),
         umbrella = pmin(1, 2.2 * u^0.6) * sqrt(pmax(1 - u^3, 0)),
         stop("Unknown crown form '", form, "'.", call. = FALSE))
}

# One triangle mesh for many solids of revolution. All arguments are vectors
# over solids; `prof` holds relative radii at the relative heights `u`.
.is_solids <- function(x, y, base, len, rad, u, prof, sides) {
  n <- length(x)
  a <- seq(0, 2 * pi, length.out = sides + 1L)[-1L]
  m <- length(u)
  ring <- rep(seq_len(m), each = sides)
  vx <- cos(a)[rep(seq_len(sides), m)] * prof[ring]
  vy <- sin(a)[rep(seq_len(sides), m)] * prof[ring]
  k <- sides * m
  i <- rep(seq_len(n), each = k)
  v <- rbind(x[i] + rep(vx, n) * rad[i], y[i] + rep(vy, n) * rad[i],
             base[i] + rep(u[ring], n) * len[i])
  s <- seq_len(sides)
  nxt <- c(s[-1L], 1L)
  f <- do.call(cbind, lapply(seq_len(m - 1L), function(j) {
    lo <- (j - 1L) * sides
    hi <- j * sides
    cbind(rbind(lo + s, lo + nxt, hi + s), rbind(lo + nxt, hi + nxt, hi + s))
  }))
  list(v = v, f = as.integer(f) + rep((seq_len(n) - 1L) * k, each = length(f)),
       solid = i)
}

# Line trees: a stem and whorls of branches. Conifer branches shorten towards
# the top and droop; others rise. Returns segment end points, two per segment.
.is_line_trees <- function(x, y, z, ht, base, rad, form, whorls = 7L,
                           branches = 5L) {
  n <- length(x)
  u <- (seq_len(whorls) - 1) / whorls
  g <- expand.grid(b = seq_len(branches), w = seq_len(whorls), i = seq_len(n))
  uw <- u[g$w]
  a <- 2 * pi * (g$b / branches + g$w * 0.382) + g$i * 2.4
  prof <- numeric(length(uw))
  for (f in unique(form)) {
    k <- form[g$i] == f
    prof[k] <- .is_crown_profile(f, pmax(uw[k], 0.12))
  }
  len <- rad[g$i] * prof
  h0 <- z[g$i] + base[g$i] + uw * (ht - base)[g$i]
  slope <- ifelse(form[g$i] == "cone", -0.2, 0.5)
  # Tips stay between the ground and the tree top.
  h1 <- pmax(pmin(h0 + slope * len, z[g$i] + ht[g$i]), z[g$i])
  m <- length(len)
  list(
    stem = cbind(rep(x, each = 2L), rep(y, each = 2L),
                 as.numeric(rbind(z, z + ht))),
    branch = cbind(as.numeric(rbind(x[g$i], x[g$i] + len * cos(a))),
                   as.numeric(rbind(y[g$i], y[g$i] + len * sin(a))),
                   as.numeric(rbind(h0, h1))),
    tree = rep(g$i, each = 2L), segments = m + n)
}

# Vertices (3 x n), triangles (3 x m) and whether a triangle is stem.
.is_read_obj <- function(file) {
  l <- trimws(readLines(file, warn = FALSE))
  key <- sub("[[:space:]].*$", "", l)
  arg <- function(k) strsplit(sub("^[^[:space:]]+[[:space:]]+", "", l[key == k]),
                              "[[:space:]]+")
  v <- vapply(arg("v"), function(a) as.numeric(a[1:3]), numeric(3L))
  face <- arg("f")
  if (!length(v) || !length(face)) stop("The model has no faces.", call. = FALSE)
  # Material, object or group names tell the stem from the foliage.
  stem <- grepl("bark|trunk|stem|wood|bole", l, ignore.case = TRUE)
  part <- function(k) {
    c(FALSE, stem[key %in% k])[cumsum(key %in% k)[key == "f"] + 1L]
  }
  bark <- if (any(key == "usemtl")) part("usemtl") else part(c("g", "o"))
  seen <- cumsum(key == "v")[key == "f"]
  tri <- lapply(seq_along(face), function(i) {
    k <- as.integer(sub("/.*$", "", face[[i]]))
    k <- ifelse(k < 0, seen[i] + 1L + k, k)
    m <- length(k)
    rbind(k[1L], k[2:(m - 1L)], k[3:m])
  })
  list(v = v, f = do.call(cbind, tri),
       bark = rep(bark, vapply(tri, ncol, 1L)))
}

# Keep the part of trees between heights `from` and `cut`, lean it by `lean`
# degrees towards `azimuth` (clockwise from north) about its lower end, and rest
# it on the ground. `drop` is the ground at the tip minus that at the base.
.is_tilt <- function(v, ht, cut, lean, azimuth, drop, from = 0) {
  h <- pmax(pmin(v[3L, ], cut), from) - from
  a <- lean * pi / 180
  ux <- sin(azimuth * pi / 180)
  uy <- cos(azimuth * pi / 180)
  along <- v[1L, ] * ux + v[2L, ] * uy
  far <- along * cos(a) + h * sin(a)
  z <- from + h * cos(a) - along * sin(a)
  z <- ifelse(lean > 0, pmax(z, 0.03), z) + drop * far / ht
  rbind(v[1L, ] + (far - along) * ux, v[2L, ] + (far - along) * uy, z)
}

#' Simulate lean and fall direction
#'
#' Inventories usually record that a tree leans or lies on the ground, but not
#' by how much or in which direction. This fills those gaps so that the trees
#' can be drawn. The values are **simulated**, not predicted.
#'
#' @param trees Data frame with a column `status`. Trees with status
#'   `"leaning"` and `"down"` get missing values of `lean` (degrees from
#'   vertical) and `azimuth` (degrees clockwise from north) filled in, and so do
#'   snapped and fallen trees of a column `fire_class` (5 to 8, see
#'   [plot_scene_3d()]). Values already present are kept.
#' @param direction Main direction of fall, degrees clockwise from north, for
#'   example downwind of a storm. `NULL` draws all directions equally.
#' @param spread Standard deviation around `direction` (degrees).
#' @param lean Range of angles for leaning trees.
#' @param seed Random seed.
#' @return `trees` with `lean`, `azimuth` and the flag `lean_simulated`.
#' @seealso [plot_scene_3d()]
#' @export
simulate_fall <- function(trees, direction = NULL, spread = 25, lean = c(15, 45),
                          seed = 1L) {
  if (is.null(trees[["status"]]) && is.null(trees[["fire_class"]])) {
    stop("'trees' lacks a column 'status' or 'fire_class'.", call. = FALSE)
  }
  out <- data.table::as.data.table(as.data.frame(trees))
  if (is.null(out[["status"]])) data.table::set(out, j = "status", value = "live")
  n <- nrow(out)
  set.seed(seed)
  a <- if (is.null(out[["lean"]])) rep(NA_real_, n) else as.numeric(out$lean)
  z <- if (is.null(out[["azimuth"]])) rep(NA_real_, n) else as.numeric(out$azimuth)
  fire <- if (is.null(out[["fire_class"]])) integer(n) else .is_fire_class(out$fire_class)
  tilt <- out$status %in% c("leaning", "down") | fire >= 5L
  fill <- tilt & (is.na(a) | is.na(z))
  sim_a <- ifelse(fire %in% 5:7, 0, ifelse(
    out$status %in% "down" | fire == 8L, 90, stats::runif(n, lean[1L], lean[2L])))
  sim_z <- if (is.null(direction)) stats::runif(n, 0, 360) else {
    stats::rnorm(n, direction, spread) %% 360
  }
  a <- ifelse(is.na(a), ifelse(tilt, sim_a, 0), a)
  z <- ifelse(is.na(z), ifelse(tilt, sim_z, 0), z)
  data.table::set(out, j = "lean", value = a)
  data.table::set(out, j = "azimuth", value = z)
  data.table::set(out, j = "lean_simulated", value = fill)
  out[]
}

# Unit model: base at z = 0, height 1, widest horizontal extent 1, centred.
.is_model <- function(model, up) {
  if (is.character(model)) {
    if (!file.exists(model)) stop("Model not found: ", model, call. = FALSE)
    if (!grepl("\\.obj(\\.txt)?$", model, ignore.case = TRUE)) {
      stop("Tree models must be .obj files: ", model, call. = FALSE)
    }
    m <- .is_read_obj(model)
  } else if (inherits(model, "mesh3d")) {
    f <- cbind(model$it, model$ib[1:3, , drop = FALSE],
               model$ib[c(1, 3, 4), , drop = FALSE])
    if (is.null(f) || !ncol(f)) stop("The model has no faces.", call. = FALSE)
    m <- list(v = t(t(model$vb[1:3, , drop = FALSE]) / model$vb[4L, ]), f = f,
              bark = rep(FALSE, ncol(f)))
  } else {
    stop("'models' must hold .obj files or 'mesh3d' objects.", call. = FALSE)
  }
  v <- m$v
  if (up == "y") v <- rbind(v[1L, ], -v[3L, ], v[2L, ])
  v <- v[, as.integer(m$f), drop = FALSE]
  if (anyNA(v)) stop("The model refers to missing vertices.", call. = FALSE)
  lo <- apply(v, 1L, min)
  size <- apply(v, 1L, max) - lo
  if (size[3L] <= 0 || max(size[1:2]) <= 0) {
    stop("The model is flat. Check 'model_up'.", call. = FALSE)
  }
  v <- rbind(v[1:2, , drop = FALSE] - (lo[1:2] + size[1:2] / 2), v[3L, ] - lo[3L]) /
    c(rep(max(size[1:2]), 2L), size[3L])
  structure(v, bark = rep(m$bark, each = 3L))
}

.is_scene_color <- function(value) {
  # Distinct greens to browns, assigned by abundance.
  pal <- c("#3f7d3a", "#8fb04c", "#1f5c57", "#b08a3c", "#6d9f8f", "#5b6b2f",
           "#9c5f3c", "#7a8f86")
  lev <- names(sort(table(value), decreasing = TRUE))
  stats::setNames(c(pal, rep("#8a8a80", max(0, length(lev) - length(pal))))[
    seq_along(lev)], lev)
}

#' View an imputed forest in 3-D
#'
#' Draws individuals from [simulate_positions()] as stems and crowns on terrain.
#' Sizes and species come from the neighbors; positions are simulated, and crown
#' width is estimated from `crown_width` unless the records hold it.
#'
#' @param trees Data frame with `x`, `y`, `dbh` (cm), `ht` (m) and `species`.
#'   Optional columns are `crown_ratio` (0-1, share of height with live crown)
#'   and `crown_width` (m). Damage is drawn from the optional columns `status`
#'   (`"dead"` and `"down"` trees are grey and leafless), `broken_ht` (m, height
#'   of the break; `ht` is then the height before breakage), `lean` (degrees
#'   from vertical, 90 on the ground) and `azimuth` (direction of the lean,
#'   degrees clockwise from north). See [simulate_fall()]. Fire damage is drawn
#'   from `fire_class`, see Details.
#' @param dem Optional `SpatRaster` of elevation in the system of `x` and `y`,
#'   for example from [get_terrain()]. Without it the ground is flat.
#' @param image Optional three-band `SpatRaster` draped on the ground, for
#'   example from [get_imagery()].
#' @param form Crown form, `"cone"`, `"ellipsoid"` or `"umbrella"`: one value
#'   or a vector named by species. Unnamed species become ellipsoids.
#' @param colors Optional crown colours named by species.
#' @param crown_ratio,crown_width Used where `trees` lacks the columns.
#'   `crown_width` is a function of DBH (cm) returning metres. The default is a
#'   generic line for display, not a published species equation.
#' @param style `"solid"` crowns, or `"lines"`: a stem with branch lines, which
#'   is lighter and shows trees behind each other.
#' @param models Optional named list or vector of 3-D models by species: paths
#'   to Wavefront `.obj` files or `rgl` `mesh3d` objects. The name `"default"`
#'   serves all other species. A model is stretched to the height and crown
#'   width of every tree and takes the species colour, except parts whose
#'   material or group is named bark, trunk, stem, wood or bole, which are
#'   brown. Textures are not used. A light pine comes with the package:
#'   `system.file("extdata", "pine.obj.txt", package = "ImputeScaleR")`.
#' @param model_up Axis that points up in the models, `"y"` (usual) or `"z"`.
#' @param max_faces Limit to the triangles drawn from `models`.
#' @param sides Sides of each solid. Fewer is faster.
#' @param exaggerate Vertical exaggeration of the terrain, not of the trees.
#' @param max_trees Scenes with more are refused, to protect the browser.
#' @param file Optional output: `.html` for an interactive page, `.png` for a
#'   picture.
#' @param theta,phi,zoom Initial viewpoint, see `rgl::view3d()`.
#' @param size Width and height of the scene in pixels.
#' @param legend Show the ten most abundant species.
#' @details
#' `fire_class` takes the eight visual classes of SilvaLiDAR Air, as numbers or
#' as `"F1"` to `"F8"`; `0` or `NA` is unburned.
#'
#' * F1 intact
#' * F2 stem scorch: charred stem, crown lightly browned
#' * F3 partial crown loss: lower crown lost, the rest browned, by the optional
#'   column `crown_scorch` (0-1, default 0.5)
#' * F4 crown consumed: charred stem with charred bare branches
#' * F5 snapped, crown attached: the top hinges over at the break
#' * F6 snapped without crown, broken low
#' * F7 snag: charred, crownless, broken high
#' * F8 fallen, with root plate
#'
#' Break heights of F5 to F7 are simulated unless `broken_ht` is given. For snags
#' that did not burn use `status = "snag"`, which equals `"dead"`.
#' @return Invisibly, a data frame of the trees drawn, with `z` and crown sizes.
#'   In an interactive session the scene also opens in a window.
#' @export
plot_scene_3d <- function(trees, dem = NULL, image = NULL, form = "ellipsoid",
                       colors = NULL, crown_ratio = 0.4,
                       crown_width = function(dbh) 0.8 + 0.17 * dbh,
                       style = c("solid", "lines"), models = NULL,
                       model_up = c("y", "z"), max_faces = 3e6, sides = 7L,
                       exaggerate = 1, max_trees = 30000L, file = NULL,
                       theta = 0, phi = -72, zoom = 0.45, size = c(1200, 800),
                       legend = TRUE) {
  if (!requireNamespace("rgl", quietly = TRUE)) {
    stop("Install the package 'rgl' to draw 3-D scenes.", call. = FALSE)
  }
  style <- match.arg(style)
  model_up <- match.arg(model_up)
  t <- as.data.frame(trees)
  miss <- setdiff(c("x", "y", "dbh", "ht", "species"), names(t))
  if (length(miss)) stop("'trees' lacks: ", paste(miss, collapse = ", "),
                         call. = FALSE)
  if (nrow(t) > max_trees) {
    stop(sprintf(paste("%d trees exceed 'max_trees' (%d). Draw a smaller area",
                       "or raise the limit."), nrow(t), as.integer(max_trees)),
         call. = FALSE)
  }
  if (!is.null(file) && !grepl("\\.(html|png)$", file)) {
    stop("'file' must end in .html or .png.", call. = FALSE)
  }
  if (is.null(t$crown_ratio)) t$crown_ratio <- rep_len(crown_ratio, nrow(t))
  t$crown_ratio[is.na(t$crown_ratio)] <- crown_ratio
  t$crown_ratio <- pmin(pmax(t$crown_ratio, 0.05), 1)
  if (is.null(t$crown_width)) t$crown_width <- rep_len(NA_real_, nrow(t))
  gap <- is.na(t$crown_width)
  t$crown_width[gap] <- crown_width(t$dbh[gap])
  t$form <- if (is.null(names(form))) rep_len(form, nrow(t)) else {
    ifelse(t$species %in% names(form), form[t$species], "ellipsoid")
  }
  pal <- .is_scene_color(t$species)
  pal[intersect(names(colors), names(pal))] <-
    colors[intersect(names(colors), names(pal))]

  t$style <- rep_len(style, nrow(t))
  if (length(models)) {
    if (is.null(names(models))) stop("'models' must be named by species.", call. = FALSE)
    key <- ifelse(t$species %in% names(models), t$species,
                  if ("default" %in% names(models)) "default" else NA)
    models <- lapply(as.list(models)[unique(key[!is.na(key)])], .is_model, model_up)
    faces <- sum(vapply(models, ncol, 1L)[key[!is.na(key)]]) / 3
    if (faces > max_faces) {
      stop(sprintf(paste("The models need %.1f million triangles, above 'max_faces'.",
                         "Use simpler models or a smaller area."), faces / 1e6),
           call. = FALSE)
    }
    t$style[!is.na(key)] <- "model"
  }

  fill <- function(name, value) {
    v <- if (is.null(t[[name]])) rep(NA_real_, nrow(t)) else as.numeric(t[[name]])
    ifelse(is.na(v), value, v)
  }
  t$broken_ht <- fill("broken_ht", t$ht)
  t$lean <- fill("lean", 0)
  t$azimuth <- fill("azimuth", NA_real_)
  if (any(t$lean < 0 | t$lean > 90)) stop("'lean' must be 0-90 degrees.", call. = FALSE)
  fire <- if (is.null(t[["fire_class"]])) integer(nrow(t)) else .is_fire_class(t$fire_class)
  t$drop <- numeric(nrow(t))
  t$z <- numeric(nrow(t))
  if (!is.null(dem) && nrow(t)) {
    z <- terra::extract(dem, as.matrix(t[, c("x", "y")]), method = "bilinear")[, 1L]
    if (anyNA(z)) {
      near <- terra::extract(dem, as.matrix(t[, c("x", "y")]))[, 1L]
      z[is.na(z)] <- near[is.na(z)]
    }
    if (anyNA(z)) stop(sum(is.na(z)), " tree(s) lie outside 'dem'.", call. = FALSE)
    t$z <- z * exaggerate
    # Fallen trees follow the slope.
    t$lean[fire == 8L & t$lean == 0] <- 90
    d <- which(t$lean > 80 & !is.na(t$azimuth))
    if (length(d)) {
      a <- t$azimuth[d] * pi / 180
      tip <- terra::extract(dem, cbind(t$x[d] + t$ht[d] * sin(a),
                                       t$y[d] + t$ht[d] * cos(a)),
                            method = "bilinear")[, 1L] * exaggerate
      t$drop[d] <- ifelse(is.na(tip), 0, tip - t$z[d])
    }
  }
  # Local coordinates: single precision graphics cannot hold UTM northings.
  ox <- if (nrow(t)) min(t$x) else 0
  oy <- if (nrow(t)) min(t$y) else 0
  px <- t$x - ox
  py <- t$y - oy

  old <- options(rgl.useNULL = !interactive() && !grepl("png$", paste0(file, "")))
  on.exit(options(old), add = TRUE)
  rgl::open3d(windowRect = c(40, 40, 40 + size[1L], 40 + size[2L]))
  if (!interactive()) on.exit(try(rgl::close3d(), silent = TRUE), add = TRUE)
  rgl::bg3d("white")
  .is_scene_ground(t, dem, image, ox, oy, exaggerate)
  if (nrow(t)) {
    t$key <- if (length(models)) key else NA_character_
    p <- .is_pieces(t, unname(pal[t$species]))
    ox2 <- px[p$tree]
    oy2 <- py[p$tree]
    # Crown base relative to the living height, before any fire damage.
    cb <- pmin(p$ht, p$broken_ht) * (1 - p$crown_ratio)
    floor_h <- cb + p$low * (p$ht - cb)
    # Model branches count as bark, so crownless trees need the plain stem.
    p$style[p$style == "model" & !p$foliage & p$fire != 5L] <- "solid"
    zero <- function(i) numeric(length(i))
    # v: vertices of upright trees standing at the origin, m per primitive.
    put <- function(v, i, m, low = 0) {
      low <- rep_len(low, length(i))
      hv <- matrix(v[3L, ], m)
      ok <- colSums(hv < matrix(p$to[i], m)) > 0 &
        colSums(hv > matrix(pmax(p$from[i], low), m)) > 0
      ok <- rep(ok | colSums(hv > 0) == 0 & p$from[i][seq(1L, length(i), m)] == 0,
                each = m)
      i <- i[ok]
      w <- v[, ok, drop = FALSE]
      w[3L, ] <- pmax(w[3L, ], low[ok])
      q <- .is_tilt(w, p$ht[i], p$to[i], p$lean[i], p$azimuth[i], p$drop[i],
                    p$from[i])
      list(p = cbind(q[1L, ] + ox2[i], q[2L, ] + oy2[i], q[3L, ] + p$z[i]),
           i = i, ok = ok)
    }
    solid <- function(m, i, col, low = NULL) {
      f <- as.integer(m$f)
      if (!length(f)) return(invisible())
      k <- i[m$solid[f]]
      q <- put(m$v[, f, drop = FALSE], k, 3L, if (is.null(low)) 0 else low[k])
      if (length(q$i)) rgl::triangles3d(q$p, color = col[q$i], specular = "black")
    }
    i <- which(p$style == "solid" | p$fire >= 2L & p$style != "model")
    if (length(i)) {
      top <- ifelse(p$foliage | p$broken_ht < p$ht, cb + 0.3 * (p$ht - cb), p$ht)
      top <- ifelse(p$fire >= 4L | p$from > 0 | p$bare, p$ht, top)
      solid(.is_solids(zero(i), zero(i), zero(i), top[i], p$dbh[i] / 200, c(0, 1),
                       c(1, 0.4), 5L), i, p$bark)
    }
    for (f in unique(p$form[p$style == "solid" & p$foliage])) {
      i <- which(p$style == "solid" & p$foliage & p$form == f)
      u <- if (f == "cone") c(0, 0.12, 1) else c(0, 0.15, 0.4, 0.7, 0.9, 1)
      solid(.is_solids(zero(i), zero(i), cb[i], (p$ht - cb)[i],
                       p$crown_width[i] / 2, u, .is_crown_profile(f, u), sides),
            i, p$leaf, floor_h)
    }
    # Dead trees and consumed crowns keep bare branches in every style.
    i <- which(p$style == "lines" | p$bare)
    if (length(i)) {
      l <- .is_line_trees(zero(i), zero(i), zero(i), p$ht[i], cb[i],
                          p$crown_width[i] / 2 * ifelse(p$bare[i], 0.6, 1),
                          p$form[i])
      q <- put(t(l$stem), rep(i, each = 2L), 2L)
      if (length(q$i)) rgl::segments3d(q$p, color = p$bark[q$i], lwd = 2, lit = FALSE)
      b <- i[l$tree]
      on <- p$foliage[b] | p$bare[b]
      if (any(on)) {
        q <- put(t(l$branch)[, on, drop = FALSE], b[on], 2L, floor_h[b[on]])
        if (length(q$i)) {
          rgl::segments3d(q$p, color = p$twig[q$i], lwd = 1, lit = FALSE)
        }
      }
    }
    for (m in names(models)) {
      i <- which(p$style == "model" & p$key == m)
      if (!length(i)) next
      v <- models[[m]]
      k <- rep(i, each = ncol(v))
      bk <- rep(attr(v, "bark"), length(i))
      on <- bk | p$foliage[k]
      w <- rbind(v[1L, ] * p$crown_width[k], v[2L, ] * p$crown_width[k],
                 v[3L, ] * p$ht[k])[, on, drop = FALSE]
      if (!ncol(w)) next
      q <- put(w, k[on], 3L, ifelse(bk[on], 0, floor_h[k[on]]))
      rgl::triangles3d(q$p, color = ifelse(bk[on][q$ok], p$bark[q$i], p$leaf[q$i]),
                       specular = "black")
    }
    i <- which(p$fire == 8L)
    if (length(i)) {
      solid(.is_solids(zero(i), zero(i), zero(i), pmax(0.2, p$dbh[i] * 0.009),
                       pmax(0.35, p$dbh[i] * 0.019), c(0, 0.5, 1), c(0.7, 1, 0.5),
                       8L), i, rep("#5c4026", nrow(p)))
    }
  }
  if (legend && nrow(t)) {
    top <- utils::head(pal, 10L)
    rgl::legend3d("topright", legend = names(top), pch = 16, col = top,
                  title = "Species (positions simulated)", bty = "n", cex = 1.1)
  }
  rgl::aspect3d("iso")
  .is_scene_view(theta, phi, zoom)
  .is_scene_save(file, size, "Imputed forest (simulated positions)")
  attr(t, "colors") <- pal
  invisible(t)
}

# Turn the scene about its vertical axis by `theta`, then tilt it. The angle
# `theta` of rgl::view3d() would roll the horizon instead.
.is_scene_view <- function(theta, phi, zoom) {
  rgl::view3d(theta = 0, phi = phi, zoom = zoom)
  m <- rgl::par3d("userMatrix") %*% rgl::rotationMatrix(theta * pi / 180, 0, 0, 1)
  rgl::par3d(userMatrix = m)
}

.is_scene_save <- function(file, size, title) {
  if (is.null(file)) return(invisible())
  if (grepl("html$", file)) {
    w <- rgl::rglwidget(width = size[1L], height = size[2L])
    htmlwidgets::saveWidget(w, normalizePath(file, mustWork = FALSE),
                            selfcontained = nzchar(Sys.which("pandoc")), title = title)
  } else {
    rgl::snapshot3d(file, webshot = FALSE)
  }
  invisible()
}

# Files in 8 bits use 255 for missing values. A pixel with some bands missing is
# therefore a bright one, not a gap.
.is_scene_bright <- function(v) {
  miss <- is.na(v)
  gap <- rowSums(miss, dims = 2L) == dim(v)[3L]
  v[miss] <- 255
  v[rep(gap, dim(v)[3L])] <- 0
  v
}

.is_scene_ground <- function(t, dem, image, ox, oy, exaggerate) {
  if (is.null(dem)) {
    if (is.null(image)) {
      if (!nrow(t)) return(invisible())
      e <- c(range(t$x), range(t$y)) + c(-5, 5, -5, 5)
    } else e <- as.numeric(as.vector(terra::ext(image)))
    gx <- e[1:2]
    gy <- e[3:4]
    gz <- matrix(0, 2L, 2L)
  } else {
    gx <- terra::xFromCol(dem, seq_len(ncol(dem)))
    gy <- rev(terra::yFromRow(dem, seq_len(nrow(dem))))
    gz <- terra::as.matrix(dem[[1L]], wide = TRUE)
    gz <- t(gz[rev(seq_len(nrow(gz))), , drop = FALSE]) * exaggerate
  }
  X <- matrix(gx, length(gx), length(gy))
  Y <- matrix(gy, length(gx), length(gy), byrow = TRUE)
  if (is.null(image)) {
    rgl::surface3d(X - ox, Y - oy, gz, color = "#b9ae93", lit = FALSE)
    return(invisible())
  }
  e <- as.numeric(as.vector(terra::ext(image)))
  v <- terra::as.array(image)[, , 1:3]
  v <- .is_scene_bright(v)
  png <- tempfile(fileext = ".png")
  grDevices::png(png, ncol(image), nrow(image))
  graphics::par(mar = c(0, 0, 0, 0))
  graphics::plot.new()
  graphics::plot.window(0:1, 0:1, xaxs = "i", yaxs = "i")
  graphics::rasterImage(grDevices::as.raster(pmin(pmax(v, 0), 255) / 255),
                        0, 0, 1, 1, interpolate = FALSE)
  grDevices::dev.off()
  rgl::surface3d(X - ox, Y - oy, gz, color = "white", specular = "black",
                 texture = png, texture_s = (X - e[1L]) / (e[2L] - e[1L]),
                 texture_t = (Y - e[3L]) / (e[4L] - e[3L]), lit = FALSE)
  invisible()
}
