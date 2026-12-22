# Builds the example datasets. Run from the package folder; `src` holds the working
# files made from USFS FIA DataMart, GEDI L2A, TreeMap and Earth Engine.
library(data.table); library(ImputeScaleR); src <- Sys.getenv("IMPUTE_SRC"); bands <- sprintf("A%02d", 0:63)
plain <- function(d) { d <- as.data.frame(d); rownames(d) <- NULL; d }
small <- function(d) { for (v in names(d)) if (is.double(d[[v]])) d[[v]] <- round(d[[v]], if (v %in% c("lon", "lat")) 5 else if (v %in% bands) 4 else 2); plain(d) }

# 1. Real: USFS FIA plots and trees, Florida Panhandle
f <- readRDS(file.path(src, "fia_panhandle.rds")); x <- copy(as.data.table(f$x$s30)); setnames(x, "ref_id", "plot_id")
id <- setNames(sprintf("FL%04d", seq_len(nrow(x))), x$plot_id); t <- as.data.table(f$trees)[plot_id %in% x$plot_id]
x[, `:=`(plot_id = unname(id[plot_id]), land = c("forest", "nonforest", "water")[status], status = NULL)]; setcolorder(x, c("plot_id", "lon", "lat", "year", "land"))
florida_plots <- small(x); t[, plot_id := unname(id[plot_id])]; florida_trees <- small(t[order(plot_id)])

# 2. Real predictors: 64 pixels of 30 m, read from Earth Engine
s <- readRDS(file.path(src, "fia_scene.rds")); dem <- terra::unwrap(s$dem); img <- terra::unwrap(s$img)
ee <- reticulate::import("ee"); ee$Initialize(project = Sys.getenv("EE_PROJECT"))
c0 <- as.numeric(sf::st_coordinates(sf::st_transform(sf::st_sfc(sf::st_point(c(-85.36, 30.27)), crs = 4326), 32616)))
cells <- expand.grid(x = c0[1] - 120 + 30 * (1:8 - .5), y = c0[2] - 120 + 30 * (1:8 - .5)); d0 <- ee$Image("NASA/NASADEM_HGT/001")$select("elevation")
stack <- ee$ImageCollection("GOOGLE/SATELLITE_EMBEDDING/V1/ANNUAL")$filterDate("2023-01-01", "2024-01-01")$mosaic()$addBands(d0)$addBands(ee$Terrain$slope(d0))
v <- extract_predictors(stack, sf::st_as_sf(cells, coords = c("x", "y"), crs = 32616), c(bands, "elevation", "slope"), 30)
florida_cells <- small(cbind(cells[v$row, ], v[c(bands, "elevation", "slope")])); stopifnot(nrow(florida_cells) == 64)
terra::writeRaster(round(dem, 2), "inst/extdata/florida_dem.tif", overwrite = TRUE, datatype = "FLT4S", gdal = c("COMPRESS=DEFLATE", "PREDICTOR=3"))
terra::writeRaster(img, "inst/extdata/florida_naip.tif", overwrite = TRUE, datatype = "INT1U", gdal = c("COMPRESS=DEFLATE", "PREDICTOR=2"))

# 3. GEDI chain: real footprints; plots carry real GEDI metrics but SIMULATED tree lists
m <- readRDS(file.path(src, "michael_demo.rds")); p <- as.data.table(m$plots); if (!"plot_id" %in% names(p)) setnames(p, "ref_id", "plot_id")
rh <- c("rh25", "rh50", "rh75", "rh95", "rh98", "cover_proxy"); keep <- c("lon", "lat", rh, bands, "elevation", "slope")
gedi_example <- list(plots = small(p[, c("plot_id", keep), with = FALSE]), trees = small(m$trees), footprints = small(as.data.table(m$footprints)[, keep, with = FALSE]))

# 4. SIMULATED fuel voxels: 40 plots of 10 x 10 m, voxels of 1 m
set.seed(20); n <- 40; cover <- runif(n); shrub <- runif(n)
vox <- rbindlist(lapply(seq_len(n), function(i) { g <- CJ(x = -4.5:4.5, y = -4.5:4.5)
  litter <- g[, .(x, y, z = .5, bulk_density = round(rgamma(.N, 4, 4 / (.3 + .9 * cover[i])), 3), fuel = "litter")]
  a <- g[runif(.N) < .7 * shrub[i]]; sh <- if (nrow(a)) a[, .(z = seq(1.5, 1.5 + rpois(1, 1.2)), bulk_density = round(runif(1, .2, .8), 3), fuel = "shrub"), .(x, y)]
  k <- rpois(1, 5 * cover[i]); cr <- if (k) rbindlist(lapply(seq_len(k), function(j) { o <- runif(2, -4, 4); h <- runif(1, 8, 16); q <- CJ(x = -4.5:4.5, y = -4.5:4.5, z = seq(.5, 15.5))
    q[(x - o[1])^2 + (y - o[2])^2 <= (1.9 * (1 - pmax(0, (z - h * .6) / (h * .45))))^2 & z > h * .5 & z < h, .(x, y, z, bulk_density = .12, fuel = "canopy")] }))
  u <- rbind(litter, sh, cr, fill = TRUE); cbind(plot_id = sprintf("V%02d", i), u[, .(bulk_density = sum(bulk_density), fuel = fuel[1]), .(x, y, z)]) }))
fuel_example <- list(voxels = plain(vox), plots = data.frame(plot_id = sprintf("V%02d", seq_len(n)), canopy_cover = round(pmin(pmax(cover + rnorm(n, 0, .05), 0), 1), 3), shrub_index = round(pmin(pmax(shrub + rnorm(n, 0, .05), 0), 1), 3)))

# 5. SIMULATED wildlife detections at 150 camera sites
set.seed(11); n <- 150; site <- sprintf("S%03d", seq_len(n)); cover <- runif(n); water <- runif(n)
pr <- cbind(deer = plogis(5 * (cover - .5)), quail = plogis(-8 * (cover - .4)), otter = plogis(-10 * (water - .25)), panther = .08 * cover)
y <- matrix(rbinom(length(pr), 1, pr), n, dimnames = list(NULL, colnames(pr))); nights <- sample(20:60, n, TRUE); w <- which(y == 1, arr.ind = TRUE)
det <- data.frame(site_id = site[w[, 1]], species = colnames(y)[w[, 2]], detections = 1 + rpois(nrow(w), 2)); det <- plain(det[order(det$site_id), ])
total <- tapply(det$detections, factor(det$site_id, site), sum); total[is.na(total)] <- 0
wildlife_example <- list(detections = det, sites = data.frame(site_id = site, richness = rowSums(y), y, per_100_nights = round(100 * as.numeric(total) / nights, 1), nights = nights),
  predictors = data.frame(site_id = site, forest_cover = round(cover + rnorm(n, 0, .05), 3), water_distance = round(water + rnorm(n, 0, .05), 3)))
for (o in c("florida_plots", "florida_trees", "florida_cells", "gedi_example", "fuel_example", "wildlife_example")) save(list = o, file = file.path("data", paste0(o, ".rda")), compress = "xz", version = 2)
cat("done\n"); print(file.size(list.files("data", full.names = TRUE)) / 1e3)
