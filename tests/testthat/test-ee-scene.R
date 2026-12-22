skip_if(Sys.getenv("EE_PROJECT") == "", "EE_PROJECT is not set")
skip_if_not_installed("reticulate")
skip_if_not(reticulate::py_module_available("ee"), "no Earth Engine Python API")
.is_ee()$Initialize(project = Sys.getenv("EE_PROJECT"))

test_that("fetched terrain equals Earth Engine's own elevation, and imagery is aligned", {
  skip_if_not_installed("terra")
  ext <- c(657000, 657300, 3349700, 3350000); crs <- "EPSG:32616"
  p <- expand.grid(x = c(657055, 657155, 657245), y = c(3349755, 3349855, 3349945))
  pt <- sf::st_as_sf(p, coords = c("x", "y"), crs = 32616)
  ee <- .is_ee()
  for (s in c("3dep", "nasadem")) {
    d <- get_terrain(s, ext, crs, scale = 10)
    raw <- if (s == "3dep") ee$ImageCollection("USGS/3DEP/10m_collection")$mosaic() else ee$Image("NASA/NASADEM_HGT/001")
    v <- .is_info(raw$select("elevation")$reduceRegions(.is_points_fc(pt), ee$Reducer$first(), if (s == "3dep") 10 else 30)$sort("ref")$aggregate_array("first"))
    got <- terra::extract(d, as.matrix(p))[, 1]
    expect_lt(max(abs(got - unlist(v))), if (s == "3dep") 1 else 3)
    expect_gt(diff(range(terra::values(d))), 0.5)
  }
  i <- get_imagery("naip", ext, crs, scale = 2, dates = c("2021-01-01", "2024-01-01"))
  expect_equal(terra::nlyr(i), 3); expect_gt(sd(terra::values(i[[1]])), 5)
})
