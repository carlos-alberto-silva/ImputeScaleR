# Live checks. Run with EE_PROJECT set and Python configured for Earth Engine.
skip_if(Sys.getenv("EE_PROJECT") == "", "EE_PROJECT is not set")
skip_if_not_installed("reticulate")
skip_if_not(reticulate::py_module_available("ee"), "no Earth Engine Python API")
eval(ee_fixture)

for (m in setdiff(.is_supported$gee, c("random", "pmm"))) test_that(paste("model trained in GEE equals model trained in R:", m), {
  a <- find_neighbors(fit_imputation(ref, pay, method = m, x_vars = bands, k = 2), new)
  f <- fit_imputation(ref, pay, method = m, x_vars = bands, k = 2, engine = "gee")
  b <- find_neighbors(f, new); expect_equal(agree(a, b), 1); expect_equal(b$dist_1, a$dist_1, tolerance = 1e-4)
  g <- extract_neighbors(f, map_neighbors(f, stack), new_pts, 10); expect_equal(agree(a, g), 1)
})
