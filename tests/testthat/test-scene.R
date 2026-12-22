ring <- function(n, R) { a <- runif(n, 0, 2 * pi); r <- R * sqrt(runif(n)); cbind(r * cos(a), r * sin(a)) }

test_that("test_spatial_pattern recovers known patterns from positions", {
  set.seed(4)
  g <- expand.grid(x = seq(-16, 16, 4), y = seq(-16, 16, 4)); g <- g[g$x^2 + g$y^2 <= 17^2, ]
  one <- function(kind) switch(kind, random = ring(50, 17), regular = as.matrix(g),
    clustered = { p <- ring(5, 13); q <- p[sample(5, 50, TRUE), ] + matrix(rnorm(100, 0, 1), 50); q })
  k <- rep(c("random", "regular", "clustered"), each = 12)
  pts <- do.call(rbind, lapply(seq_along(k), function(i) data.frame(id = sprintf("%02d", i), one(k[i])) |> setNames(c("id", "x", "y"))))
  r <- test_spatial_pattern(pts$id, pts$x, pts$y, radius = 17.5, nsim = 199)
  expect_equal(r$pattern[k == "regular"], rep("regular", 12)); expect_equal(r$pattern[k == "clustered"], rep("clustered", 12))
  expect_gte(sum(r$pattern[k == "random"] == "random"), 9)
  expect_true(all(r$index[k == "clustered"] > 1) && all(r$index[k == "regular"] < 1))
})

test_that("false positive rate of both tests is near alpha", {
  set.seed(9)
  cnt <- t(rmultinom(600, 40, rep(1, 4)))
  expect_lt(mean(test_spatial_pattern(1:600, counts = cnt, nsim = 499)$pattern != "random"), 0.08)
  p <- lapply(1:200, function(i) data.frame(i, ring(25, 10))); p <- do.call(rbind, p)
  expect_lt(mean(test_spatial_pattern(p[[1]], p[[2]], p[[3]], radius = 10, nsim = 99)$pattern != "random"), 0.11)
  expect_true(is.na(test_spatial_pattern("a", counts = matrix(c(1, 0, 0, 1), 1))$pattern))
})

sim <- simulate_treelists(80); pay <- field_records(sim$trees, summary = "trees", plots = c(sim$x$ref_id))
fit <- fit_imputation(sim$x, pay, ref_id = sim$x$ref_id, x_vars = c("h", "cov", "red"), method = "euclidean")
grid <- expand.grid(x = 5e5 + 30 * (0:5) + 15, y = 33e5 + 30 * (0:5) + 15)
nn <- find_neighbors(fit, sim$x[1:36, ], k = 1)

test_that("positions conserve totals, stay in their cells and carry ref_id records", {
  want <- sum(get_records(fit, nn)$tph) * 0.09
  for (p in c("random", "clustered", "regular", "rows")) {
    s <- simulate_positions(fit, nn, grid$x, grid$y, 30, pattern = p, angle = 20)
    expect_lte(abs(nrow(s) - want), 1)
    expect_true(all(abs(s$x - grid$x[s$target]) <= 15 + 1e-6 & abs(s$y - grid$y[s$target]) <= 15 + 1e-6))
    expect_equal(s$ref_id, as.character(nn$neighbor_1[s$target]))
  }
  key <- function(d) paste(d$ref_id, d$dbh, d$ht, d$species)
  expect_true(all(key(s) %in% key(pay$data)))
  expect_identical(s, simulate_positions(fit, nn, grid$x, grid$y, 30, pattern = "rows", angle = 20))
})

test_that("simulated patterns are recognised by the test, and rows align over cells", {
  idx <- function(p, ...) { s <- simulate_positions(fit, nn, grid$x, grid$y, 30, pattern = p, ...)
    cx <- 500090; cy <- 3300090; i <- (s$x - cx)^2 + (s$y - cy)^2 <= 40^2
    test_spatial_pattern(rep("a", sum(i)), s$x[i] - cx, s$y[i] - cy, radius = 40, nsim = 99) }
  expect_equal(idx("clustered", parents = 30, spread = 1.5)$pattern, "clustered")
  expect_lt(idx("regular")$index, idx("clustered")$index)
  s <- simulate_positions(fit, nn, grid$x, grid$y, 30, pattern = "rows", row_spacing = 3, jitter = 0)
  expect_lt(max(abs(s$x / 3 - round(s$x / 3))), 1e-6)
})

test_that("patterns can follow the ref_id", {
  pat <- setNames(rep("rows", 5), nn$neighbor_1[1:5])
  s <- simulate_positions(fit, nn, grid$x, grid$y, 30, pattern = pat)
  expect_equal(s$pattern == "rows", s$ref_id %in% names(pat))
  expect_error(simulate_positions(fit, nn, grid$x, grid$y, pattern = "spiral"), "Unknown pattern")
  expect_error(simulate_positions(fit, nn, grid$x[-1], grid$y), "one value per row")
})

test_that("crown meshes have the requested size", {
  u <- c(0, .15, .4, .7, .9, 1)
  m <- .is_solids(c(10, 50), c(0, 5), c(2, 3), c(8, 4), c(1.5, 2), c(0, .5, 1), .is_crown_profile("ellipsoid", c(0, .5, 1)), 8L)
  a <- m$v[, m$solid == 1]; expect_equal(range(a[3, ]), c(2, 10)); expect_equal(max(a[1, ]), 11.5)
  expect_equal(max(m$f), ncol(m$v)); expect_true(all(is.finite(m$v)))
  for (f in c("cone", "ellipsoid", "umbrella")) { p <- .is_crown_profile(f, seq(0, 1, .01)); expect_true(min(p) >= 0 && max(p) <= 1 && max(p) > .95) }
})

test_that("trees stand on the terrain and the page is written", {
  skip_if_not_installed("rgl"); skip_if_not_installed("terra"); skip_if_not_installed("htmlwidgets")
  dem <- terra::rast(terra::ext(499985, 500195, 3299985, 3300195), resolution = 10, crs = "EPSG:32616")
  terra::values(dem) <- 20 + 0.1 * (terra::xFromCell(dem, seq_len(terra::ncell(dem))) - 5e5)
  img <- c(dem, dem, dem) * 4
  s <- simulate_positions(fit, nn, grid$x, grid$y, 30)
  f <- tempfile(fileext = ".html")
  t <- plot_scene_3d(s, dem, img, form = c(PIPA2 = "cone"), file = f)
  expect_equal(t$z, 20 + 0.1 * (s$x - 5e5), tolerance = 1e-3)
  expect_gt(file.size(f), 1e4)
  expect_error(plot_scene_3d(s, max_trees = 5), "max_trees")
  s$x <- s$x + 1e4; expect_error(plot_scene_3d(s, dem), "outside")
})

test_that("the draped image is not flipped", {
  skip_if_not_installed("rgl"); skip_if_not_installed("terra"); skip_on_cran(); skip_on_ci()
  dem <- terra::rast(terra::ext(0, 100, 0, 100), resolution = 10, crs = "EPSG:32616"); terra::values(dem) <- 0
  xy <- terra::xyFromCell(dem, 1:100)
  img <- c(dem, dem, dem); terra::values(img) <- cbind(255 * (xy[, 2] > 50), 255 * (xy[, 1] > 50), 0)   # red = north, green = east
  f <- tempfile(fileext = ".png")
  none <- data.frame(x = numeric(), y = numeric(), dbh = numeric(), ht = numeric(), species = character())
  plot_scene_3d(none, dem, img, file = tempfile(fileext = ".html"))   # an empty scene is allowed
  dev <- tryCatch({ rgl::open3d(useNULL = FALSE); rgl::close3d(); TRUE }, error = function(e) FALSE)
  skip_if(!dev, "no OpenGL device")
  plot_scene_3d(none, dem, img, file = f, phi = 0, zoom = 0.7, size = c(400, 400))
  a <- png::readPNG(f); h <- dim(a)[1]; w <- dim(a)[2]
  at <- function(r, c) round(a[round(h * r), round(w * c), 1:2])
  expect_equal(at(.4, .4), c(1, 0)); expect_equal(at(.4, .6), c(1, 1)); expect_equal(at(.6, .4), c(0, 0)); expect_equal(at(.6, .6), c(0, 1))
})

test_that("line trees keep height and crown width", {
  l <- .is_line_trees(c(0, 50), c(0, 0), c(3, 0), c(10, 20), c(4, 10), c(2, 3), c("cone", "ellipsoid"))
  expect_equal(range(l$stem[1:2, 3]), c(3, 13)); b <- l$branch[l$tree == 1, ]
  expect_lte(max(sqrt(b[, 1]^2 + b[, 2]^2)), 2 + 1e-9); expect_gt(max(sqrt(b[, 1]^2 + b[, 2]^2)), 1.8)
  expect_true(all(b[, 3] >= 3 & b[, 3] <= 13))
})

test_that("obj models are read, turned upright, scaled and limited", {
  skip_if_not_installed("rgl"); skip_if_not_installed("htmlwidgets")
  f <- tempfile(fileext = ".obj")   # y-up pyramid, 4 wide and 8 high, one quad and four triangles
  writeLines(c("v 8 1 -2", "v 12 1 -2", "v 12 1 2", "v 8 1 2", "v 10 9 0", "f 1 2 3 4", "f 1 2 5", "f 2 3 5", "f 3 4 5", "f 4 1 5"), f)
  m <- .is_model(f, "y"); expect_equal(ncol(m), 18)
  expect_equal(apply(m, 1, range), cbind(c(-.5, .5), c(-.5, .5), c(0, 1)))
  expect_equal(unname(m[1:2, m[3, ] == 1][, 1]), c(0, 0))
  expect_false(any(attr(m, "bark")))
  writeLines(c("v 0 0 0", "v 1 0 0", "v 0 0 1", "v 0 2 0", "usemtl Bark_01", "f 1/1/1 2/2/2 3/3/3", "usemtl leaf", "f -4 -3 -1", "f 2 3 4"), g <- tempfile(fileext = ".obj"))
  expect_equal(attr(.is_model(g, "y"), "bark"), rep(c(TRUE, FALSE, FALSE), each = 3))
  pine <- .is_model(system.file("extdata", "pine.obj.txt", package = "ImputeScaleR"), "y")
  expect_true(any(attr(pine, "bark")) && !all(attr(pine, "bark")))
  s <- simulate_positions(fit, nn, grid$x, grid$y, 30); out <- tempfile(fileext = ".html")
  t <- plot_scene_3d(s, models = c(PIPA2 = f), style = "lines", file = out)
  expect_equal(t$style == "model", t$species == "PIPA2"); expect_true(all(t$style[t$species != "PIPA2"] == "lines"))
  expect_true(all(plot_scene_3d(s, models = list(default = f), file = out)$style == "model"))
  expect_error(plot_scene_3d(s, models = c(default = f), max_faces = 10), "max_faces")
  expect_error(plot_scene_3d(s, models = c(default = "none.obj")), "not found")
  expect_error(plot_scene_3d(s, models = f), "named by species")
})

test_that("trees break, lean and fall geometrically", {
  tip <- function(h, cut, lean, az, drop = 0) as.numeric(.is_tilt(cbind(c(0, 0, h)), h, cut, lean, az, drop))
  expect_equal(tip(20, 20, 0, 0), c(0, 0, 20)); expect_equal(tip(20, 8, 0, 0), c(0, 0, 8))
  expect_equal(tip(20, 20, 30, 90), c(10, 0, 20 * cos(pi / 6)))      # leans east
  expect_equal(tip(20, 20, 90, 180), c(0, -20, 0.03))                # lies to the south
  expect_equal(tip(20, 20, 90, 0, drop = -4), c(0, 20, 0.03 - 4))    # follows the slope
  v <- .is_tilt(rbind(c(1, -1), 0, c(5, 5)), 20, 20, 90, 90, 0); expect_true(all(v[3, ] >= 0.03))
})

test_that("simulate_fall fills gaps only", {
  d <- data.frame(status = c("live", "leaning", "down", "down"), azimuth = c(NA, NA, NA, 10), lean = c(NA, NA, NA, 85))
  f <- simulate_fall(d, direction = 300, spread = 5)
  expect_equal(f$lean[c(1, 3, 4)], c(0, 90, 85)); expect_equal(f$azimuth[4], 10); expect_true(f$lean[2] >= 15 && f$lean[2] <= 45)
  expect_equal(f$lean_simulated, c(FALSE, TRUE, TRUE, FALSE)); expect_lt(abs(f$azimuth[3] - 300), 25)
  expect_error(simulate_fall(data.frame(x = 1)), "status")
})

test_that("dead trees travel with the ref_id but not into live attributes", {
  tr <- data.frame(plot_id = c("a", "a", "b"), dbh = c(20, 30, 25), ht = 15, species = "PITA", tph = 50, status = c("live", "dead", "down"), broken_ht = c(NA, 6, NA))
  p <- field_records(tr, summary = "trees"); expect_equal(p$attributes$BA, c(pi / 40000 * 400 * 50, 0)); expect_equal(p$attributes$TPH, c(50, 0))
  expect_equal(nrow(p$data), 3); expect_equal(p$data$broken_ht, c(NA, 6, NA))
  expect_equal(field_records(tr[, names(tr) != "status"], summary = "trees")$attributes$TPH, c(100, 50))
  skip_if_not_installed("rgl"); skip_if_not_installed("htmlwidgets")
  d <- simulate_fall(cbind(tr, x = c(0, 5, 10), y = 0)); pine <- system.file("extdata", "pine.obj.txt", package = "ImputeScaleR")
  for (s in c("solid", "lines")) expect_equal(nrow(plot_scene_3d(d, style = s, file = tempfile(fileext = ".html"))), 3)
  expect_equal(nrow(plot_scene_3d(d, models = c(default = pine), file = tempfile(fileext = ".html"))), 3)
  d$broken_ht <- 15; d$lean <- 0; p <- .is_pieces(transform(d, crown_width = 3, drop = 0, style = "solid"), rep("#00ff00", 3))
  expect_equal(p$bare, c(FALSE, TRUE, TRUE)); expect_equal(p$foliage, c(TRUE, FALSE, FALSE))
})

test_that("damage measured in the field reaches the 3-D scene unchanged", {
  tr <- sim$trees; set.seed(2); k <- sample(nrow(tr), 400); tr$status <- "live"; tr$lean <- tr$azimuth <- tr$broken_ht <- NA_real_
  tr$status[k] <- "leaning"; tr$lean[k] <- runif(400, 5, 60); tr$azimuth[k] <- runif(400, 0, 360)
  b <- setdiff(seq_len(nrow(tr)), k)[1:300]; tr$status[b] <- "broken"; tr$broken_ht[b] <- tr$ht[b] * .5
  fit <- fit_imputation(sim$x, field_records(tr, summary = "trees", plots = sim$x$ref_id), ref_id = sim$x$ref_id, x_vars = c("h", "cov", "red"), method = "euclidean")
  s <- simulate_fall(simulate_positions(fit, find_neighbors(fit, sim$x[1:36, ], k = 1), grid$x, grid$y, 30))
  expect_gt(sum(s$status == "leaning"), 10); expect_false(any(s$lean_simulated))
  m <- merge(as.data.frame(s)[s$status != "live", ], tr, by.x = c("ref_id", "dbh", "ht"), by.y = c("plot_id", "dbh", "ht"))
  l <- m$status.x == "leaning"; expect_equal(m$lean.x[l], m$lean.y[l]); expect_equal(m$azimuth.x[l], m$azimuth.y[l]); expect_equal(m$broken_ht.x, m$broken_ht.y)
  skip_if_not_installed("rgl"); skip_if_not_installed("htmlwidgets")
  d <- plot_scene_3d(s, file = tempfile(fileext = ".html")); expect_equal(d$lean, s$lean)
})

test_that("fire classes F1 to F8 resolve into the right pieces", {
  d <- data.frame(ht = 20, broken_ht = 20, lean = 0, azimuth = NA_real_, drop = 0, fire_class = paste0("F", rep(1:8, 40)))
  p <- .is_pieces(d, rep("#3f7d3a", nrow(d))); lower <- p[p$from == 0, ]; top <- p[p$from > 0, ]
  expect_equal(nrow(lower), 320); expect_equal(sort(unique(top$fire)), 5:7); expect_equal(nrow(top), 120)
  expect_true(all(lower$leaf[lower$fire == 1] == "#3f7d3a") && all(lower$bark[lower$fire == 1] != "#201b18") && all(p$bark[p$fire > 1] == "#201b18"))
  expect_equal(sort(unique(p$fire[p$bare])), 4); expect_false(any(p$foliage[p$fire %in% c(4, 6, 7)])); expect_true(all(top$foliage == (top$fire == 5)))
  at <- function(k) range(lower$to[lower$fire == k] / 20)
  expect_true(at(5)[1] >= .12 && at(5)[2] <= .62); expect_true(at(6)[1] >= .298 && at(6)[2] <= .638); expect_true(at(7)[1] >= .48 && at(7)[2] <= .86)
  expect_equal(unique(lower$lean[lower$fire == 8]), 90); expect_true(all(lower$lean[lower$fire < 8] == 0))
  # The top hangs from the break and never goes under the ground.
  tip <- .is_tilt(rbind(0, 0, top$ht), top$ht, top$to, top$lean, top$azimuth, 0, top$from); hinge <- .is_tilt(rbind(0, 0, top$from), top$ht, top$to, top$lean, top$azimuth, 0, top$from)
  expect_equal(hinge[3, ], top$from, ignore_attr = TRUE); expect_true(all(tip[3, ] >= .03)); expect_equal(colSums((tip - hinge)^2), (top$ht - top$from)^2, tolerance = 1e-6, ignore_attr = TRUE)
  m <- .is_pieces(transform(d, broken_ht = 9, azimuth = 45), rep("#3f7d3a", 320)); expect_equal(unique(m$to[m$from == 0 & m$fire %in% 5:7]), 9); expect_equal(unique(m$azimuth), 45)
  a <- .is_pieces(transform(d[rep(3, 2), ], crown_scorch = c(.2, .9)), rep("#3f7d3a", 2)); expect_lt(a$low[1], a$low[2])
  expect_equal(.is_fire_class(c("F3", 7, NA, 0)), c(3, 7, 0, 0)); expect_error(.is_fire_class(9), "1-8")
})

test_that("all fire classes draw in all styles", {
  skip_if_not_installed("rgl"); skip_if_not_installed("htmlwidgets")
  d <- data.frame(x = 1:9 * 8, y = 0, dbh = 30, ht = 18, species = "PITA", fire_class = 0:8); pine <- system.file("extdata", "pine.obj.txt", package = "ImputeScaleR")
  for (a in list(list(style = "solid"), list(style = "lines"), list(models = c(default = pine)))) {
    f <- tempfile(fileext = ".html"); expect_silent(do.call(plot_scene_3d, c(list(d, form = "cone", file = f), a))); expect_gt(file.size(f), 1e4) }
  s <- simulate_fall(d, direction = 90, spread = 0); expect_equal(s$azimuth, c(0, 0, 0, 0, 0, 90, 90, 90, 90)); expect_equal(s$lean, c(rep(0, 8), 90))
})

test_that("theta turns the scene about the vertical axis without rolling it", {
  skip_if_not_installed("rgl"); old <- options(rgl.useNULL = TRUE); on.exit(options(old)); rgl::open3d(); on.exit(rgl::close3d(), add = TRUE)
  up <- function(theta) { ImputeScaleR:::.is_scene_view(theta, -70, 1); (rgl::par3d("userMatrix") %*% c(0, 0, 1, 0))[1:3] }
  expect_equal(up(35), up(0), tolerance = 1e-6); expect_equal(up(35)[1], 0, tolerance = 1e-6)
})

test_that("bright pixels survive being saved in 8 bits", {
  v <- array(100, c(1, 3, 3)); v[1, 2, 1] <- NA; v[1, 3, ] <- NA
  b <- .is_scene_bright(v); expect_equal(b[1, 1, ], rep(100, 3)); expect_equal(b[1, 2, ], c(255, 100, 100)); expect_equal(b[1, 3, ], rep(0, 3))
  skip_if_not_installed("terra"); r <- terra::rast(terra::ext(0, 100, 0, 100), resolution = 10, crs = "EPSG:32616", nlyrs = 3); terra::values(r) <- cbind(rep(255, 100), 120, 90)
  f <- tempfile(fileext = ".tif"); terra::writeRaster(r, f, datatype = "INT2S"); g <- get_imagery(f, c(20, 80, 20, 80), "EPSG:32616", scale = 10, buffer = 0); h <- tempfile(fileext = ".tif"); terra::writeRaster(g, h, datatype = "INT1U"); expect_false(anyNA(terra::values(terra::rast(h)))); expect_equal(max(terra::values(g)), 254)
})
