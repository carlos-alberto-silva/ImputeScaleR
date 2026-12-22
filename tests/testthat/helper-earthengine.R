# Shared fixture of the live tests; evaluated only when they are not skipped.
ee_fixture <- quote({
ee <- .is_ee()
ee$Initialize(project = Sys.getenv("EE_PROJECT"))

bands <- c("A00", "A05", "A16", "A33", "elevation")
stack <- ee$ImageCollection("GOOGLE/SATELLITE_EMBEDDING/V1/ANNUAL")$
  filterDate("2022-01-01", "2023-01-01")$filterBounds(ee$Geometry$Point(list(-85.5, 30.1)))$
  mosaic()$addBands(ee$Image("NASA/NASADEM_HGT/001")$select("elevation"))$select(as.list(bands))
set.seed(5)
pts <- sf::st_as_sf(data.frame(lon = runif(260, -85.65, -85.35), lat = runif(260, 30.05, 30.19)),
                    coords = c("lon", "lat"), crs = 4326)
val <- .is_extract(stack, pts, bands, 10)
pts <- pts[val$row, ]; val$row <- NULL
s <- simulate_treelists(120)
ref <- cbind(ref_id = s$x$ref_id, val[1:120, ]); pay <- field_records(s$trees, summary = "trees")
new <- val[121:160, ]; new_pts <- pts[121:160, ]
agree <- function(a, b) mean(as.matrix(a[, .(neighbor_1, neighbor_2)]) == as.matrix(b[, .(neighbor_1, neighbor_2)]))
})
