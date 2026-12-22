# Live checks. Run with EE_PROJECT set and Python configured for Earth Engine.
skip_if(Sys.getenv("EE_PROJECT") == "", "EE_PROJECT is not set"); skip_if_not_installed("terra")
skip_if_not_installed("reticulate"); skip_if_not(reticulate::py_module_available("ee"), "no Earth Engine Python API")
eval(ee_fixture)
test_that("downloading, plotting and local mapping agree with Earth Engine", {
  f <- fit_imputation(ref, pay, method = "msn", x_vars = bands, k = 2); box <- c(-85.52, 30.10, -85.49, 30.12); aoi <- ee$Geometry$Rectangle(as.list(box)); map <- map_neighbors(f, stack, aoi)
  file <- tempfile(fileext = ".tif"); r <- download_map(map, file, scale = 30); expect_true(file.exists(file)); expect_equal(terra::res(r), c(30, 30)); expect_equal(names(r), c("neighbor_1", "neighbor_2", "dist_1", "dist_2", "novelty"))
  x <- tempfile(fileext = ".tif"); px <- download_map(stack, x, region = box, scale = 30, tile = 64L); local <- map_neighbors(f, px); a <- terra::values(r[["neighbor_1"]]); b <- terra::values(local[["neighbor_1"]]); expect_equal(dim(a), dim(b)); ok <- !is.na(a) & !is.na(b)
  expect_gt(mean(ok), .8); expect_gt(mean(a[ok] == b[ok]), .999)
  p <- download_map(map_attributes(f, map, "BA"), tempfile(fileext = ".tif"), scale = 30); q <- terra::values(map_attributes(f, r, "BA")); i <- is.finite(q) & is.finite(terra::values(p)); expect_equal(q[i], terra::values(p)[i], tolerance = 1e-4)
  y <- download_map(map_attributes(f, map, c("BA", "HL"), uncertainty = TRUE), tempfile(fileext = ".tif"), scale = 30); z <- map_attributes(f, r, c("BA", "HL"), uncertainty = TRUE); expect_equal(names(y), names(z)); for (n in c("BA_se", "HL_se")) { a <- terra::values(y[[n]]); b <- terra::values(z[[n]]); i <- is.finite(a) & is.finite(b); expect_gt(sum(i), 1000); expect_equal(a[i], b[i], tolerance = 1e-3) }
  png(tempfile()); on.exit(dev.off()); v <- plot_map(map, "novelty", max_pixels = 2000); expect_lt(terra::ncell(v), 3000); expect_error(plot_map(stack, "A00"), "region"); expect_error(download_map(map, file), "exists"); expect_error(download_map(map, tempfile(fileext = ".tif"), scale = 1, max_pixels = 1e4), "max_pixels")
})
