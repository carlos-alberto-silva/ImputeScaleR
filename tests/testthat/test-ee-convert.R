# Live checks. Run with EE_PROJECT set and Python configured for Earth Engine.
skip_if(Sys.getenv("EE_PROJECT") == "", "EE_PROJECT is not set")
skip_if_not_installed("reticulate")
skip_if_not(reticulate::py_module_available("ee"), "no Earth Engine Python API")
eval(ee_fixture)

for (m in setdiff(.is_supported$local, c("msnPP", "random"))) test_that(paste("local model converted to GEE gives R's plots:", m), {
  f <- fit_imputation(ref, pay, method = m, x_vars = bands, k = 2)
  r <- find_neighbors(f, new); g <- extract_neighbors(f, map_neighbors(f, stack), new_pts, 10)
  expect_equal(nrow(g), 40); expect_equal(agree(r, g), 1)
  expect_equal(g$dist_1, r$dist_1, tolerance = 1e-3); expect_equal(g$novelty, r$novelty, tolerance = 1e-3)
})
