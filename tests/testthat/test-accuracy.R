test_that("metrics match their definitions", {
  o <- c(10, 20, 30, 40); p <- c(12, 18, 33, 45); m <- accuracy_metrics(o, p); e <- p - o
  expect_equal(m$rmse, sqrt(mean(e^2))); expect_equal(m$bias, 2); expect_equal(m$bias_pct, 8); expect_equal(m$mae, 3)
  expect_equal(m$r2, 1 - sum(e^2) / sum((o - 25)^2)); expect_equal(m$rmse_scaled, m$rmse / sd(o)); expect_equal(m$rmse_pct, 100 * m$rmse / 25); expect_equal(m$r, cor(o, p))
  z <- accuracy_metrics(o, o); expect_equal(c(z$rmse, z$bias, z$r2), c(0, 0, 1))
  expect_equal(accuracy_metrics(c(o, NA), c(p, 1))$n, 4)
  expect_error(accuracy_metrics(o), "observed and imputed"); expect_error(accuracy_metrics(data.frame(a = 1), data.frame(b = 1)), "match")
  expect_true(is.na(accuracy_metrics(c(0, 0), c(1, 1))$rmse_pct))
})
test_that("validations give metrics, a comparison and a 1:1 figure", {
  w <- quadrats(); s <- field_records(w$seen, id = "site_id", attributes = w$sites); xv <- c("ndvi", "wet")
  cv <- function(m) cross_validate(w$x, s, ref_id = w$x$site_id, method = m, folds = 5, x_vars = xv)
  a <- cv("msn"); b <- cv("random"); t <- accuracy_metrics(a); i <- match(a$predictions$observed, w$sites$site_id)
  expect_equal(a$observed$richness, w$sites$richness[i]); expect_equal(t$rmse[t$attribute == "richness"], sqrt(mean((a$predictions$richness - w$sites$richness[i])^2)))
  expect_false(any(a$predictions$observed == a$predictions$neighbor_1))
  k <- accuracy_metrics(MSN = a, Random = b); expect_setequal(k$model, c("MSN", "Random")); r <- k[k$attribute == "richness", ]; expect_lt(r$rmse[1], r$rmse[2])
  expect_output(print(a), "rmse"); expect_error(accuracy_metrics(a, 1:3), "mix")
  f <- tempfile(fileext = ".png"); png(f); expect_silent(plot(a, attributes = c("richness", "per_hour"))); big <- a; j <- rep(seq_len(150), 5); big$observed <- a$observed[j, ]; big$predictions <- a$predictions[j, ]; expect_silent(plot(big)); dev.off(); expect_gt(file.size(f), 3000)
  expect_error(plot(a, attributes = "nope"), "Not validated")
})
test_that("voxels are drawn", {
  skip_if_not_installed("rgl"); old <- options(rgl.useNULL = TRUE); on.exit(options(old)); v <- subset(fuel_example$voxels, plot_id == "V01")
  r <- plot_voxels_3d(v, limits = c(0, 2)); expect_equal(r$limits, c(0, 2)); expect_length(r$colors, 256)
  expect_no_error(plot_voxels_3d(v[1:3, ], log = TRUE, palette = "Viridis")); f <- tempfile(fileext = ".html"); skip_if_not_installed("htmlwidgets"); plot_voxels_3d(v, file = f); expect_true(file.exists(f))
  expect_error(plot_voxels_3d(v, value = "load"), "lacks"); expect_error(plot_voxels_3d(v, value = "fuel"), "numeric"); expect_error(plot_voxels_3d(v, max_voxels = 5), "exceed"); expect_error(plot_voxels_3d(v[0, ]), "no voxels"); expect_error(plot_voxels_3d(v, file = "a.jpg"), "end in")
})
test_that("the pine forest and the credited pine model work together", {
  skip_if_not_installed("rgl"); skip_if_not_installed("terra"); old <- options(rgl.useNULL = TRUE); on.exit(options(old)); p <- pine_forest
  expect_true(all(c("live", "broken", "dead", "down", "leaning") %in% p$status)); dem <- terra::rast(system.file("extdata", "florida_dem.tif", package = "ImputeScaleR")); expect_false(anyNA(terra::extract(dem, as.matrix(p[c("x", "y")]))[[1]]))
  f <- system.file("extdata", "pine_evolveduk.obj.txt", package = "ImputeScaleR"); expect_match(paste(readLines(f, 3), collapse = " "), "CC BY 4.0")
  m <- ImputeScaleR:::.is_model(f, "y"); b <- matrix(attr(m, "bark"), 3)[1, ]; expect_true(any(b) && any(!b)); expect_equal(range(m[3, ]), c(0, 1))
  expect_no_error(plot_scene_3d(p[1:4, ], dem, models = c(default = f)))
})
