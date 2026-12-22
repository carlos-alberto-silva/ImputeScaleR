skip_if_not_installed("terra"); skip_if_not_installed("sf")
s <- simulate_treelists(80); pay <- field_records(s$trees, summary = "trees"); vars <- c("h", "cov", "red"); set.seed(4)
r <- terra::rast(nrows = 40, ncols = 50, xmin = 650000, xmax = 651500, ymin = 3340000, ymax = 3341200, crs = "EPSG:32616", nlyrs = 4)
names(r) <- c("unused", vars); terra::values(r) <- cbind(1, runif(2000, 0, 25), runif(2000, 0, 1.2), runif(2000)); r[["h"]][7] <- NA
xy <- terra::xyFromCell(r, 1:2000)
test_that("a local raster maps the same plots as the table of its pixels", {
  for (m in c("randomForest", "msn", "pmm", "gower")) { f <- fit_imputation(s$x, pay, method = m, x_vars = vars, k = 2); map <- map_neighbors(f, r); expect_s4_class(map, "SpatRaster")
    t <- suppressWarnings(find_neighbors(f, as.data.frame(r, na.rm = FALSE))); v <- terra::values(map); expect_identical(f$plots$ref_id[v[, "neighbor_1"]], t$neighbor_1); expect_identical(f$plots$ref_id[v[, "neighbor_2"]], t$neighbor_2)
    expect_equal(unname(v[, "dist_2"]), t$dist_2, tolerance = 1e-5); expect_equal(unname(v[, "novelty"]), t$novelty, tolerance = 1e-5); expect_true(is.na(v[7, 1])) }
})
f <- fit_imputation(s$x, pay, method = "msn", x_vars = vars, k = 2); map <- map_neighbors(f, r); pts <- sf::st_as_sf(as.data.frame(xy[c(1, 7, 99, 1500), ]), coords = c("x", "y"), crs = 32616)
test_that("blocks, files and areas of interest do not change the map", {
  big <- terra::disagg(r, 12); expect_gt(terra::ncell(big), 2.5e5); file <- tempfile(fileext = ".tif"); b <- map_neighbors(f, big, file = file); expect_true(file.exists(file))
  expect_equal(terra::values(terra::aggregate(b[["neighbor_1"]], 12, max)), terra::values(map[["neighbor_1"]]), ignore_attr = TRUE)
  expect_error(map_neighbors(f, r, file = file), "exists"); a <- map_neighbors(f, r, aoi = terra::ext(650300, 650900, 3340300, 3340900)); expect_equal(dim(a), c(20, 20, 5))
  expect_equal(terra::extract(a, cbind(650315, 3340315)), terra::extract(map, cbind(650315, 3340315)), ignore_attr = TRUE)
})
test_that("attributes, points and zones agree with the records", {
  a <- map_attributes(f, map); nn <- extract_neighbors(f, map, sf::st_transform(pts, 4326)); expect_equal(nn$target, c(1, 3, 4)); e <- get_records(f, nn)
  h <- e[, .(BA = sum(pi / 40000 * dbh^2 * tph), TPH = sum(tph), HL = sum(dbh^2 * tph * ht) / sum(dbh^2 * tph)), target]; v <- terra::extract(a, sf::st_coordinates(pts)[c(1, 3, 4), ])
  for (b in c("BA", "TPH", "HL")) expect_equal(v[[b]], h[[b]], tolerance = 1e-4); expect_equal(v$QMD, sqrt(h$BA / h$TPH * 40000 / pi), tolerance = 1e-4)
  z <- sf::st_as_sf(sf::st_buffer(sf::st_as_sf(as.data.frame(xy[1025, , drop = FALSE]), coords = c("x", "y"), crs = 32616), 200)); y <- summarize_zones(f, map, sf::st_transform(z, 4326)); d <- attr(y, "neighbors"); expect_equal(sum(d$weight), 1); expect_equal(d$area_ha[1], pi * 4, tolerance = .02)
  expect_equal(y[, sum(pi / 40000 * dbh^2 * tph)], terra::extract(a[["BA"]], terra::vect(z), fun = mean, exact = TRUE)$BA, tolerance = .01)
})
test_that("predictors are read from local rasters for fitting", {
  p <- extract_predictors(r, pts); expect_equal(p$row, c(1, 3, 4)); expect_equal(p$h, terra::values(r)[c(1, 99, 1500), "h"], ignore_attr = TRUE)
  at <- sf::st_as_sf(as.data.frame(xy[101:160, ]), coords = c("x", "y"), crs = 32616); id <- s$x$ref_id[1:60]; g <- fit_imputation(at, pay, ref_id = id, method = "euclidean", stack = r[[vars]]); expect_equal(g$x_vars, vars)
  expect_identical(g$plots$ref_id[terra::values(map_neighbors(g, r)[["neighbor_1"]])[101:160]], id)
})
test_that("maps are drawn and mistakes explained", {
  file <- tempfile(fileext = ".tif"); terra::writeRaster(c(map, map_attributes(f, map)), file); png(tempfile()); on.exit(dev.off())
  expect_equal(names(plot_map(file)), c("dist_1", "dist_2", "novelty", "TPH", "BA", "QMD", "HL")[match(names(plot_map(file)), c("dist_1", "dist_2", "novelty", "TPH", "BA", "QMD", "HL"))]); expect_false("neighbor_1" %in% names(plot_map(map)))
  expect_no_error(plot_map(file, "BA", limits = c(0, 30), labels = c(BA = "Basal area"), palette = "Viridis", max_pixels = 500)); expect_error(plot_map(map, "nope"), "No such band"); expect_error(plot_map("none.tif"), "not found")
  expect_error(map_neighbors(f, r[["h"]]), "missing"); expect_error(map_neighbors(f, "a.tif"), "terra::rast"); expect_error(map_attributes(f, r), "map_neighbors"); expect_error(download_map(map, "a.tif"), "Earth Engine image")
  expect_error(fit_imputation(pts, pay, ref_id = s$x$ref_id[1:4], stack = r, engine = "gee", method = "msn"), "engine = 'local'")
})
test_that("regions become UTM extents", { b <- c(-85.7, 29.9, -85.3, 30.2); expect_equal(.is_utm(b), "EPSG:32616"); expect_equal(.is_utm(c(-60, -10, -59, -9)), "EPSG:32721"); e <- .is_box_extent(b, "EPSG:32616"); expect_equal((e[3] - e[1]) / 1000, 38.7, tolerance = .02) })

test_that("standard errors follow their formula, calibrate and map", {
  y <- rbind(c(1, 5, 9)); w <- rbind(rep(1 / 3, 3)); expect_equal(.is_se(y, w), sd(y) * sqrt(1 + 1 / 3)); expect_equal(.is_se(rbind(c(4, 4)), rbind(c(.7, .3))), 0)
  set.seed(1); big <- matrix(rnorm(2e5 * 5, 3, 2), ncol = 5); u <- matrix(runif(1e6), ncol = 5); u <- u / rowSums(u); e <- rnorm(2e5, 3, 2) - rowSums(u * big); expect_equal(sqrt(mean(.is_se(big, u)^2)), sqrt(mean(e^2)), tolerance = .01)
  g <- fit_imputation(s$x, pay, method = "msn", x_vars = vars, k = 5); v <- cross_validate(s$x, pay, method = "msn", x_vars = vars, k = 5, folds = 5); m <- map_neighbors(g, r); a <- map_attributes(g, m, c("BA", "HL"), uncertainty = TRUE); expect_equal(names(a), c("BA", "HL", "BA_se", "HL_se"))
  b <- map_attributes(g, m, "BA", uncertainty = TRUE, calibration = v); q <- v$uncertainty$error_ratio[v$uncertainty$attribute == "BA"]; expect_equal(terra::values(b)[, 2], terra::values(a)[, 3] * q, tolerance = 1e-5); expect_equal(terra::values(a)[, 1], terra::values(b)[, 1])
  expect_true(all(v$uncertainty$within_90_calibrated > .75)); expect_output(print(v), "Uncertainty"); expect_equal(v$uncertainty$rmse, v$stats$rmse)
  expect_error(map_attributes(g, map_neighbors(g, r, k = 1), "BA", uncertainty = TRUE), "several"); expect_error(map_attributes(f, map, "BA", uncertainty = TRUE, calibration = v), "k = 5"); expect_error(map_attributes(g, m, "BA", uncertainty = TRUE, calibration = 1), "cross_validate")
})
