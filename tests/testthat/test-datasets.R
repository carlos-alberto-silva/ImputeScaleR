# Runs the README code itself, so the published examples cannot drift from the package.
readme <- function() Filter(file.exists, c("../../README.md", "../../../README.md", "../../00_pkg_src/ImputeScaleR/README.md"))
test_that("example datasets are consistent", {
  expect_equal(nrow(florida_plots), 1468); expect_equal(anyDuplicated(florida_plots$plot_id), 0); expect_true(all(florida_trees$plot_id %in% florida_plots$plot_id))
  expect_true(all(sprintf("A%02d", 0:63) %in% names(florida_cells))); expect_false(anyNA(florida_plots)); expect_false(anyNA(florida_cells))
  expect_true(all(gedi_example$trees$plot_id %in% gedi_example$plots$plot_id)); expect_setequal(names(gedi_example$footprints), setdiff(names(gedi_example$plots), "plot_id"))
  expect_true(all(abs(unlist(fuel_example$voxels[c("x", "y")])) < 5)); expect_equal(anyDuplicated(fuel_example$voxels[c("plot_id", "x", "y", "z")]), 0)
  expect_true(any(wildlife_example$sites$richness == 0)); expect_equal(sum(wildlife_example$sites$richness), nrow(wildlife_example$detections))
})
test_that("README examples run as written", {
  skip_on_cran(); f <- readme(); skip_if(!length(f), "README not in the built package"); skip_if_not_installed("terra"); skip_if_not_installed("rgl")
  old <- options(rgl.useNULL = TRUE); on.exit(options(old)); l <- readLines(f[1]); a <- which(l == "```r"); b <- which(l == "```")
  blocks <- vapply(a, function(i) paste(l[(i + 1):(min(b[b > i]) - 1)], collapse = "\n"), ""); e <- new.env(parent = asNamespace("ImputeScaleR"))
  pick <- function(k) { x <- blocks[grepl(k, blocks, fixed = TRUE)]; expect_length(x, 1); sub("map <- map_neighbors(s2, stack, aoi)", "", sub("library(ImputeScaleR)", "", x, fixed = TRUE), fixed = TRUE) }
  for (k in c("# 1. Field records", "g     <- gedi_example", "f     <- fuel_example", "w    <- wildlife_example")) expect_no_error(eval(parse(text = pick(k)), e))
  expect_equal(nrow(e$cells), 64); expect_gt(nrow(e$list), 100); expect_gt(nrow(e$stems), 100); expect_gt(nrow(e$scene), 1000)
  h <- terra::extract(e$dem, as.matrix(as.data.frame(e$stems)[c("x", "y")]))[[1]]; expect_false(anyNA(h))
})
