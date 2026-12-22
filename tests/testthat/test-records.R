# Wildlife: 150 survey sites, detections driven by forest cover and distance to water.
wildlife <- function(n = 150, seed = 11) {
  set.seed(seed); site <- sprintf("S%03d", seq_len(n)); cover <- runif(n); water <- runif(n)
  p <- cbind(deer = plogis(5 * (cover - .5)), quail = plogis(-8 * (cover - .4)), otter = plogis(-10 * (water - .25)), panther = .08 * cover)
  y <- matrix(rbinom(length(p), 1, p), n, dimnames = list(site, colnames(p))); hours <- sample(20:60, n, TRUE); w <- which(y == 1, arr.ind = TRUE)
  list(x = data.frame(site_id = site, ndvi = cover + rnorm(n, 0, .05), wet = water + rnorm(n, 0, .05), noise = rnorm(n)), y = y,
       seen = data.frame(site_id = site[w[, 1]], species = colnames(y)[w[, 2]], camera = "cam.jpg"),
       sites = data.frame(site_id = site, richness = rowSums(y), y, per_hour = rowSums(y) / hours))
}
w <- wildlife()
rec <- field_records(w$seen, id = "site_id", attributes = w$sites, composition = colnames(w$y), overlap = list(species = w$y))

test_that("wildlife records impute, keep empty sites and beat random plots", {
  expect_s3_class(rec, "field_records"); expect_gt(sum(w$sites$richness == 0), 3); expect_equal(nrow(rec$attributes), 150)
  for (m in c("randomForest", "msn", "gnn", "euclidean")) {
    v <- cross_validate(w$x, rec, ref_id = w$x$site_id, x_vars = c("ndvi", "wet", "noise"), method = m, ridge = .05)
    expect_gt(v$overlap$imputed, v$overlap$random_neighbor + .1)
  }
  f <- fit_imputation(w$x, rec, ref_id = w$x$site_id, x_vars = c("ndvi", "wet"), method = "euclidean")
  nn <- find_neighbors(f, w$x, k = 1); expect_equal(nn$neighbor_1, w$x$site_id)
  g <- get_records(f, nn); expect_equal(nrow(g), nrow(w$seen)); expect_true(all(c("species", "camera") %in% names(g)))
  expect_setequal(setdiff(nn$target, g$target), which(w$sites$richness == 0))
  expect_error(simulate_positions(f, nn, 1:150, 1:150), "density column"); expect_error(place_records(f, nn, 1:150, 1:150), "no coordinates")
})

test_that("a measured stem map keeps its layout, and is not re-simulated by accident", {
  s <- simulate_treelists(40, seed = 3); tr <- s$trees; set.seed(1); tr$east <- runif(nrow(tr), -10, 10); tr$north <- runif(nrow(tr), -10, 10); tr$lean <- 20; tr$azimuth <- 10
  r <- field_records(tr, summary = "trees", plots = s$x$ref_id, coords = c("east", "north"), plot_size = 20)
  plain <- field_records(tr, summary = "trees", plots = s$x$ref_id); expect_equal(r$attributes, plain$attributes)
  f <- fit_imputation(s$x, r, x_vars = c("h", "cov"), method = "euclidean"); cells <- expand.grid(x = 5e5 + 20 * 0:4, y = 33e5 + 20 * 0:3)
  nn <- find_neighbors(f, s$x[1:20, ], k = 1); p <- place_records(f, nn, cells$x, cells$y, ground = 50, cell = 20)
  o <- tr[tr$plot_id %in% s$x$ref_id[1:20], ]; expect_equal(nrow(p), nrow(o)); i <- match(o$plot_id, s$x$ref_id)
  expect_equal(sort(p$x), sort(cells$x[i] + o$east)); expect_equal(sort(p$y), sort(cells$y[i] + o$north)); expect_true(all(p$z == 50 & p$height == 0))
  q <- place_records(f, nn, cells$x, cells$y, rotate = TRUE, seed = 4); turn <- (10 - q$azimuth) %% 360
  # A plot turned counter-clockwise by 90 degrees maps (east, north) to (-north, east).
  k <- turn == 90; expect_true(any(k)); m <- match(paste(q$ref_id, q$dbh)[k], paste(tr$plot_id, tr$dbh))
  expect_equal(q$x[k] - cells$x[q$target[k]], -tr$north[m]); expect_equal(q$y[k] - cells$y[q$target[k]], tr$east[m])
  expect_error(place_records(f, nn, cells$x, cells$y, cell = 30), "do not match"); expect_error(simulate_positions(f, nn, cells$x, cells$y), "measured coordinates")
  expect_gt(nrow(simulate_positions(f, nn, cells$x, cells$y, 20, replace_coords = TRUE)), 0)
})

test_that("common input mistakes are explained", {
  d <- data.frame(plot_id = "a", x = 500000, y = 3300000, z = 1, bulk_density = 1); a <- data.frame(plot_id = "a", v = 1); fuels <- function(d, ...) field_records(d, summary = "fuels", coords = c("x", "y", "z"), ...)
  expect_error(field_records(d), "Give either"); expect_error(field_records(d, attributes = a, summary = "trees"), "Give either"); expect_error(field_records(d, summary = "birds"), "trees")
  expect_error(fuels(d, plot_size = 20, voxel_size = 1), "plot centre"); expect_error(fuels(d, voxel_size = 1), "plot_size")
  d$x <- d$y <- 1; expect_error(fuels(transform(d, z = -1), plot_size = 20, voxel_size = 1), "above ground"); expect_error(fuels(d, plot_size = 20), "voxel_size")
  expect_error(field_records(d, attributes = a, coords = "x", plot_size = 5), "two"); expect_error(field_records(d, attributes = a, coords = c("x", "q"), plot_size = 5), "not in")
  expect_error(field_records(transform(d, east = 1), attributes = a, coords = c("east", "y"), plot_size = 5), "also has")
  expect_error(field_records(rbind(d, transform(d, plot_id = "b")), attributes = a), "without a row"); expect_error(field_records(d, attributes = a, plots = "a"), "goes with")
  g <- fuels(transform(d, bulk = 2)[, names(d) != "bulk_density"], plot_size = 2, voxel_size = 1, cols = c(load = "bulk")); expect_equal(g$attributes$LOAD, .5); expect_output(print(g), "coordinates: x, y, z")
  # Coordinates may be stored in any order of names.
  k <- field_records(data.frame(plot_id = "a", E = 1, N = 2, H = 3, item = "nest"), attributes = a, coords = c("E", "N", "H"), plot_size = 10); expect_equal(unlist(k$data[1, c("x", "y", "z")]), c(x = 1, y = 2, z = 3))
})
