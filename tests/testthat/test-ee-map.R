# Live checks. Run with EE_PROJECT set and Python configured for Earth Engine.
skip_if(Sys.getenv("EE_PROJECT") == "", "EE_PROJECT is not set")
skip_if_not_installed("reticulate")
skip_if_not(reticulate::py_module_available("ee"), "no Earth Engine Python API")
eval(ee_fixture)

test_that("pmm trains in GEE and its table and map predictions agree", {
  f <- fit_imputation(ref, pay, method = "pmm", x_vars = bands, k = 2, engine = "gee", rf_args = list(ntree = 30L))
  expect_equal(agree(find_neighbors(f, new), extract_neighbors(f, map_neighbors(f, stack), new_pts, 10)), 1)
})
test_that("random plots work with both engines", {
  for (e in c("local", "gee")) { f <- fit_imputation(ref, pay, method = "random", x_vars = bands, engine = e)
    expect_gt(length(unique(extract_neighbors(f, map_neighbors(f, stack), new_pts, 10)$neighbor_1)), 15) }
})
test_that("references can be sampled from the stack or given as a FeatureCollection", {
  a <- find_neighbors(fit_imputation(ref, pay, method = "euclidean", x_vars = bands), new)$neighbor_1
  for (e in c("local", "gee")) { f <- fit_imputation(pts[1:120, ], pay, ref_id = ref$ref_id, method = "euclidean", stack = stack, scale = 10, engine = e)
    expect_identical(find_neighbors(f, new)$neighbor_1, a) }
  f <- fit_imputation(.is_table_to_ee(ref), pay, method = "euclidean", x_vars = bands, engine = "gee"); expect_identical(find_neighbors(f, new)$neighbor_1, a)
})
test_that("attributes and zonal records agree with the plots", {
  f <- fit_imputation(ref, pay, method = "msn", x_vars = bands, k = 2); map <- map_neighbors(f, stack); nn <- extract_neighbors(f, map, new_pts, 10)
  a <- .is_extract(map_attributes(f, map), new_pts, c("BA", "TPH", "QMD", "HL"), 10); e <- get_records(f, nn)
  h <- e[, .(BA = sum(pi / 40000 * dbh^2 * tph), TPH = sum(tph), HL = sum(dbh^2 * tph * ht) / sum(dbh^2 * tph)), target]
  expect_equal(a$BA, h$BA, tolerance = 1e-4); expect_equal(a$TPH, h$TPH, tolerance = 1e-4); expect_equal(a$HL, h$HL, tolerance = 1e-4)
  expect_equal(a$QMD, sqrt(h$BA / h$TPH * 40000 / pi), tolerance = 1e-4)
  z <- sf::st_buffer(sf::st_transform(new_pts[1:2, ], 32616), 250); y <- summarize_zones(f, map, z, 10); d <- attr(y, "neighbors")
  expect_equal(d[, sum(weight), zone]$V1, c(1, 1)); expect_equal(unique(d$area_ha), rep(pi * .25^2 * 100, 2), tolerance = .02)
  mean_ba <- unlist(.is_info(map_attributes(f, map, "BA")$reduceRegion(ee$Reducer$mean(), ee$Geometry$Point(as.list(unname(sf::st_coordinates(new_pts)[1, ])))$buffer(250), 10)))
  expect_equal(y[zone == 1, sum(pi / 40000 * dbh^2 * tph)], unname(mean_ba), tolerance = .02)
})

test_that("scattered points are read from a map with many references", {
  v <- c(sprintf("A%02d", 0:63), "elevation"); big <- ee$ImageCollection("GOOGLE/SATELLITE_EMBEDDING/V1/ANNUAL")$filterDate("2023-01-01", "2024-01-01")$mosaic()$addBands(ee$Image("NASA/NASADEM_HGT/001")$select("elevation"))
  f <- fit_imputation(florida_plots, field_records(florida_trees, summary = "trees", plots = florida_plots$plot_id), ref_id = florida_plots$plot_id, x_vars = v, method = "euclidean", k = 5); set.seed(4)
  p <- sf::st_as_sf(data.frame(lon = runif(60, -85.7, -85.3), lat = runif(60, 30, 30.4)), coords = c("lon", "lat"), crs = 4326); g <- extract_neighbors(f, map_neighbors(f, big), p, 30); l <- find_neighbors(f, extract_predictors(big, p, v, 30))
  expect_equal(nrow(g), nrow(l)); expect_equal(g$neighbor_1, l$neighbor_1)
})
