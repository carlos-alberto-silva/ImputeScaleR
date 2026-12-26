s <- simulate_treelists()
vars <- setdiff(names(s$x), "ref_id")
pay <- field_records(s$trees, summary = "trees")
new <- simulate_treelists(60, seed = 9)$x
fit <- function(m, ...) fit_imputation(s$x, pay, method = m, x_vars = vars, ...)
D <- function(f, x) as.matrix(dist(.is_encode(f$encoder, as.matrix(x[vars]))))
X <- scale(as.matrix(s$x[vars]))
Y <- scale(pay$steer)

test_that("tree-list attributes match hand calculation", {
  tr <- data.frame(plot_id = c("a", "a", "b"), dbh = c(10, 20, 30), ht = c(8, 12, 20),
                   species = c("x", "y", "x"), tph = c(100, 50, 10))
  p <- field_records(tr, summary = "trees", plots = c("a", "b", "water"))$attributes
  expect_equal(p$BA, c(100 * pi * .01 / 4 + 50 * pi * .04 / 4, 10 * pi * .09 / 4, 0))
  expect_equal(p$TPH, c(150, 10, 0)); expect_equal(p$SPP, c("y", "x", "none"))
  expect_equal(p$QMD[1], sqrt((100 * 100 + 50 * 400) / 150))
  expect_equal(p$HL[1], (100 * 100 * 8 + 50 * 400 * 12) / 30000)
})
test_that("msn equals canonical-correlation distances from stats::cancor", {
  cc <- cancor(X, Y); z <- X %*% cc$xcoef[, seq_along(cc$cor)] * sqrt(nrow(X) - 1)
  r <- cc$cor; full <- fit("msn", n_vec = length(r)); f2 <- fit("msn2", n_vec = length(r))
  expect_equal(D(full, s$x), as.matrix(dist(z %*% diag(r))), tolerance = 1e-6, ignore_attr = TRUE)
  expect_equal(D(f2, s$x), as.matrix(dist(z %*% diag(r / sqrt(1 - r^2)))), tolerance = 1e-6, ignore_attr = TRUE)
})
test_that("mahalanobis and ica match stats::mahalanobis and fastICA", {
  S <- solve(cov(s$x[vars])); a <- as.matrix(s$x[vars])
  expect_equal(D(fit("mahalanobis"), s$x)[1, ], sqrt(mahalanobis(a, a[1, ], S, inverted = TRUE)), tolerance = 1e-6, ignore_attr = TRUE)
  skip_if_not_installed("fastICA"); ic <- fastICA::fastICA(X, ncol(X), method = "C")
  expect_equal(D(fit("ica"), s$x), as.matrix(dist(X %*% ic$K %*% ic$W)), tolerance = 1e-4, ignore_attr = TRUE)
})
test_that("gower matches the gower package", {
  skip_if_not_installed("gower")
  x <- s$x[vars]; inside <- as.data.frame(lapply(x, function(v) pmin(pmax(sample(v, 60), min(v)), max(v))))
  nn <- find_neighbors(fit("gower"), inside, k = 3); g <- gower::gower_topn(inside, x, n = 3)
  expect_equal(as.matrix(nn[, .(dist_1, dist_2, dist_3)]), t(g$distance), tolerance = 1e-6, ignore_attr = TRUE)
  expect_identical(nn$neighbor_1, s$x$ref_id[g$index[1, ]])
})
test_that("gnn matches CCA derived from the reciprocal-averaging eigenproblem", {
  y <- pay$composition
  P <- y / sum(y); r <- rowSums(P); cc <- colSums(P); xc <- sweep(X, 2, colSums(X * r))
  XRX <- t(xc) %*% (xc * r); M <- solve(XRX) %*% t(xc) %*% P %*% diag(1 / cc) %*% t(P) %*% xc
  e <- eigen(M); k <- sum(Re(e$values) > 1e-9); lam <- Re(e$values[1:k]); B <- Re(e$vectors[, 1:k, drop = FALSE])
  B <- B %*% diag(1 / sqrt(diag(t(B) %*% XRX %*% B)), k); z <- xc %*% B %*% diag(sqrt(lam / sum(lam)), k)
  expect_equal(D(fit("gnn"), s$x), as.matrix(dist(z)), tolerance = 1e-6, ignore_attr = TRUE)
})
test_that("full-rank randomForest coordinates reproduce forest proximity for new data", {
  for (mode in c("regression", "classes")) {
    f <- fit("randomForest", dims = Inf, rf_mode = mode, rf_args = list(ntree = 25))
    nd <- function(x) do.call(cbind, lapply(f$encoder$forests, function(r) attr(predict(r, x[vars], nodes = TRUE), "nodes")))
    a <- nd(new); b <- nd(s$x); prox <- t(apply(a, 1, function(v) colMeans(t(b) == v)))
    z <- .is_encode(f$encoder, as.matrix(new[vars])); d2 <- outer(rowSums(z^2), rowSums(f$zref^2), "+") - 2 * z %*% t(f$zref)
    dif <- d2 - 2 * (1 - prox)                       # equal up to a constant per target: same ranking
    expect_lt(max(apply(dif, 1, function(v) diff(range(v)))), 1e-6)
  }
})
test_that("serialised trees reproduce every encoder coordinate", {
  read_tree <- function(txt, x) { l <- strsplit(strsplit(trimws(txt), "\n")[[1]], " +"); n <- setNames(l, sub(")", "", sapply(l, `[`, 1), fixed = TRUE))
    vapply(seq_len(nrow(x)), function(i) { id <- 1; repeat { z <- n[[as.character(id)]]; if (tail(z, 1) == "*") return(as.numeric(z[length(z) - 1])); L <- n[[as.character(2 * id)]]; id <- 2 * id + !(x[[L[2]]][i] <= as.numeric(L[4])) } }, 1) }
  for (m in c("randomForest", "pmm")) { f <- fit(m, dims = 4, rf_args = list(ntree = 8)); st <- .is_forest_strings(f$encoder, vars)
    z <- sapply(st, function(tt) rowMeans(sapply(tt, read_tree, x = new))); if (m == "pmm") z <- sweep(z, 2, f$encoder$scale, "/")
    expect_equal(z, .is_encode(f$encoder, as.matrix(new[vars])), tolerance = 1e-6, ignore_attr = TRUE) }
})
test_that("expansion conserves trees and k = 1 returns the ref_id tree list verbatim", {
  f <- fit("randomForest"); nn <- find_neighbors(f, new, k = 1); e <- get_records(f, nn)
  one <- e[target == 5]; src <- s$trees[s$trees$plot_id == nn$neighbor_1[5], ]
  expect_equal(sort(one$dbh), sort(src$dbh)); expect_equal(sum(one$tph), sum(src$tph))
  n3 <- find_neighbors(f, new, k = 3); e3 <- get_records(f, n3); w <- unique(e3[, .(target, ref_id, weight)])
  expect_equal(w[, sum(weight), target]$V1, rep(1, 60))
})
test_that("treeless plots, missing values and bad input are handled", {
  x <- rbind(s$x, transform(s$x[1:5, ], ref_id = paste0("W", 1:5), h = -20, cov = -1))
  for (m in c("msn", "gnn", "randomForest")) { f <- fit_imputation(x, field_records(s$trees, summary = "trees", plots = x$ref_id), method = m, x_vars = vars)
    nn <- find_neighbors(f, x[151:155, ]); expect_true(all(grepl("^W", nn$neighbor_1))); expect_equal(nrow(get_records(f, nn)), 0) }
  y <- new; y$h[3] <- NA; expect_true(is.na(find_neighbors(f, y)$neighbor_1[3]))
  expect_error(fit_imputation(x, pay, x_vars = vars), "absent from the records")
  expect_error(fit_imputation(s$x, pay, engine = "gee"), "terminal nodes")
  expect_error(cross_validate(rbind(s$x, s$x), pay), "once")
})
test_that("supervised imputation beats random plots; random does not", {
  for (m in c("randomForest", "msn", "pmm", "nn")) { v <- cross_validate(s$x, pay, method = m, folds = 5, x_vars = vars)
    expect_gt(v$overlap$imputed[1], v$overlap$random_neighbor[1] + .05); expect_false(any(v$predictions$neighbor_1 == v$predictions$observed)) }
  v <- cross_validate(s$x, pay, method = "random", folds = 5, x_vars = vars)
  expect_lt(abs(v$overlap$imputed[1] - v$overlap$random_neighbor[1]), .05)
})
test_that("two-stage chain carries real plots to image predictors", {
  fp <- simulate_treelists(600, seed = 4)$x; fp$ref_id <- NULL
  s1 <- fit_imputation(s$x, pay, x_vars = c("h", "cov")); s2 <- suppressMessages(upscale_footprints(s1, fp, x_vars = c("h", "red", "cov")))
  expect_true(all(find_neighbors(s2, new)$neighbor_1 %in% s$x$ref_id))
  v <- cross_validate_footprints(s$x, fp, pay, c("h", "cov"), c("h", "red", "cov"))
  expect_gt(v$overlap$imputed[1], v$overlap$random_neighbor[1])
})
test_that("voxel blocks are imputed and placed in 3-D without gaps or losses", {
  set.seed(3); ids <- sprintf("B%02d", 1:40); size <- runif(40, 1, 12)
  g <- expand.grid(x = c(-3, -1, 1, 3), y = c(-3, -1, 1, 3), z = seq(0.5, 11.5))
  vox <- do.call(rbind, lapply(1:40, function(i) { v <- g[g$z < size[i], ]; cbind(ref_id = ids[i], v, bulk_density = runif(nrow(v), .1, .3)) }))
  p <- field_records(vox, id = "ref_id", summary = "fuels", coords = c("x", "y", "z"), plot_size = 8, voxel_size = c(2, 2, 1), plots = c(ids, "bare"))
  i <- vox$ref_id == "B07"; expect_equal(p$attributes$LOAD[7], sum(vox$bulk_density[i] * 4) / 64)
  x <- data.frame(ref_id = c(ids, "bare"), h = c(size, 0) + rnorm(41, 0, .1), v = rnorm(41))
  f <- fit_imputation(x, p, method = "msn"); cells <- expand.grid(cx = 4 + 8 * 0:4, cy = 4 + 8 * 0:3)
  nn <- find_neighbors(f, data.frame(h = seq(0, 11, length.out = 20), v = 0)); ground <- 100 + cells$cx / 10
  for (rot in c(FALSE, TRUE)) {
    sc <- place_records(f, nn, cells$cx, cells$cy, ground, cell = 8, rotate = rot)
    expect_false(any(duplicated(sc[, .(x, y, z)]))); expect_equal(sc$z - sc$height, ground[sc$target])
    expect_true(all(abs(sc$x - cells$cx[sc$target]) < 4 & abs(sc$y - cells$cy[sc$target]) < 4))
    kg <- sum(sc$bulk_density) * 4; expect_equal(kg, sum(p$attributes$LOAD[match(nn$neighbor_1, p$attributes$ref_id)]) * 64)
  }
  expect_error(place_records(f, nn, cells$cx, cells$cy, cell = 10), "do not match")
  expect_gt(cross_validate(x, p, method = "msn")$overlap$imputed, .6)
})
test_that("generic records work with records of any type or none", {
  a <- data.frame(ref_id = s$x$ref_id, richness = s$x$h + 5)
  f <- fit_imputation(s$x, field_records(data.frame(ref_id = rep(s$x$ref_id, 2), photo = "a.jpg"), id = "ref_id", attributes = a), x_vars = vars, method = "msn")
  expect_equal(nrow(get_records(f, find_neighbors(f, new))), 120)
  f <- fit_imputation(s$x, field_records(id = "ref_id", attributes = a), x_vars = vars)
  expect_error(get_records(f, find_neighbors(f, new)), "no records"); expect_s3_class(cross_validate(s$x, field_records(id = "ref_id", attributes = a), x_vars = vars, folds = 3), "imputation_validation")
})
test_that("forest leaves without references contribute zero, not NA", {
  f <- fit("randomForest", rf_args = list(ntree = 10)); x <- as.matrix(new[vars])
  nd <- attr(predict(f$encoder$forests[[1]], x, nodes = TRUE), "nodes")[1, 1]
  lv <- f$encoder$leaves[[1]][[1]]; f$encoder$leaves[[1]][[1]] <- lv[rownames(lv) != nd, , drop = FALSE]
  expect_false(anyNA(.is_encode(f$encoder, x))); expect_false(any(grepl("NA", unlist(.is_forest_strings(f$encoder, vars)))))
})

test_that("requests that exceed the memory limit are made smaller", {
  log <- list(); get <- function(i, ts) { log[[length(log) + 1L]] <<- c(length(i), ts); if (ts < 16L || length(i) > 3L) stop("User memory limit exceeded."); cbind(i, ts) }
  r <- .is_with_less_memory(11:20, get); expect_equal(r[, 1], 11:20, ignore_attr = TRUE); expect_equal(log[[1]], c(10, 4)); expect_equal(log[[2]], c(10, 16))
  expect_error(.is_with_less_memory(1:4, function(i, ts) stop("Band not found")), "Band not found"); expect_error(.is_with_less_memory(1:4, function(i, ts) stop("memory")), "memory")
})
