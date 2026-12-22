#' Florida Panhandle forest inventory plots and trees
#'
#' Real field data: 1,468 plots of the USDA Forest Service Forest Inventory and
#' Analysis (FIA) program, measured 2019 to 2025, and their 25,630 trees.
#' Plots without trees are included. **Public FIA coordinates are deliberately
#' shifted**, mostly by up to 0.5 mile, so predictors do not match plots
#' exactly and accuracy is understated.
#'
#' @format `florida_plots`, a data frame with one row per plot: `plot_id`
#'   (renumbered), `lon`, `lat` (degrees, public coordinates), `year` measured,
#'   `land` (`forest`, `nonforest`, `water`), `A00` to `A63` (AlphaEarth
#'   annual satellite embedding of that year), `elevation` (m) and `slope`
#'   (degrees) from NASADEM, all at 30 m.
#'
#'   `florida_trees`, a data frame with one row per tree: `plot_id`, `dbh`
#'   (cm), `ht` (m, before any breakage), `species` (USDA PLANTS symbol),
#'   `common` name, `crown_ratio`, `status` (`live`, `leaning`, `broken`,
#'   `dead`, `down`), `broken_ht` (height of the break, m) and `tph` (trees per
#'   hectare that the tree represents). Broken and dead are measured; leaning
#'   and down are inferred from wind and weather damage codes, and down trees
#'   are undercounted.
#' @source FIA DataMart, <https://apps.fs.usda.gov/fia/datamart/>. Satellite
#'   embedding: "The AlphaEarth Foundations Satellite Embedding dataset is
#'   produced by Google and Google DeepMind" (CC-BY 4.0). NASADEM: NASA JPL.
#' @seealso [florida_cells]
#' @examples
#' trees <- field_records(florida_trees, summary = "trees",
#'                        plots = florida_plots$plot_id)
#' trees
"florida_plots"

#' @rdname florida_plots
"florida_trees"

#' Map cells for imputing without Earth Engine
#'
#' 64 cells of 30 m near Panama City, Florida, with the predictors of
#' [florida_plots], so a small area can be imputed offline. The package folder
#' `extdata` holds a matching terrain model, `florida_dem.tif` (USGS 3DEP), and
#' aerial image, `florida_naip.tif` (USDA NAIP).
#'
#' @format A data frame with 64 rows: cell centre `x`, `y` (m, EPSG:32616),
#'   `A00` to `A63` for 2023, `elevation` and `slope`.
#' @source Google Earth Engine; see [florida_plots] for attribution.
#' @examples
#' trees <- field_records(florida_trees, summary = "trees",
#'                        plots = florida_plots$plot_id)
#' vars <- c(sprintf("A%02d", 0:63), "elevation")
#' fit <- fit_imputation(florida_plots, trees, ref_id = florida_plots$plot_id,
#'                       x_vars = vars, method = "euclidean")
#' cells <- find_neighbors(fit, florida_cells)
#' head(get_records(fit, cells))
"florida_cells"

#' GEDI footprints and plots for two-stage imputation
#'
#' Example for [upscale_footprints()] in the area of Hurricane Michael. The
#' footprints and all predictors are real; **the tree lists are simulated**, so
#' use it to learn the workflow, not to judge accuracy.
#'
#' @format A list with
#' * `plots`: 220 plots with `plot_id`, `lon`, `lat`, GEDI relative heights
#'   `rh25` to `rh98` (m), `cover_proxy` (derived from the relative heights),
#'   `A00` to `A63`, `elevation` and `slope`;
#' * `trees`: 3,450 simulated trees (`plot_id`, `dbh`, `ht`, `species`, `tph`);
#' * `footprints`: 907 GEDI footprints with the same predictors.
#' @source NASA GEDI L2A through Google Earth Engine; tree lists simulated from
#'   USDA Forest Service TreeMap attributes.
#' @examples
#' g <- gedi_example
#' trees <- field_records(g$trees, summary = "trees", plots = g$plots$plot_id)
#' s1 <- fit_imputation(g$plots, trees, ref_id = g$plots$plot_id,
#'                      x_vars = c("rh50", "rh75", "rh98"), method = "msn")
#' s2 <- upscale_footprints(s1, g$footprints, x_vars = sprintf("A%02d", 0:63),
#'                          method = "msn")
#' s2
"gedi_example"

#' Simulated fuel voxels
#'
#' Forty plots of 10 x 10 m filled with 1 m fuel voxels. **All simulated.**
#'
#' @format A list with
#' * `voxels`: `plot_id`, voxel centre `x`, `y` (m from the plot centre) and `z`
#'   (m above ground), `bulk_density` (kg per cubic metre) and `fuel` (`litter`,
#'   `shrub`, `canopy`);
#' * `plots`: `plot_id` and the predictors `canopy_cover` and `shrub_index`.
#' @source Simulated; see `data-raw/datasets.R` in the source repository.
#' @examples
#' f <- fuel_example
#' fuels <- field_records(f$voxels, summary = "fuels", coords = c("x", "y", "z"),
#'                        plot_size = 10, voxel_size = 1)
#' fit <- fit_imputation(f$plots, fuels, ref_id = f$plots$plot_id,
#'                       x_vars = c("canopy_cover", "shrub_index"),
#'                       method = "euclidean")
#' cells <- expand.grid(x = 10 * 1:3, y = 10 * 1:3)
#' cells$canopy_cover <- seq(0.1, 0.9, 0.1)
#' cells$shrub_index <- 0.5
#' head(place_records(fit, find_neighbors(fit, cells), cells$x, cells$y))
"fuel_example"

#' Simulated wildlife survey
#'
#' Camera-trap detections at 150 sites, including sites where nothing was
#' detected. **All simulated.**
#'
#' @format A list with
#' * `detections`: `site_id`, `species` and number of `detections`;
#' * `sites`: `site_id`, `richness`, presence (0/1) of `deer`, `quail`, `otter`
#'   and `panther`, detections `per_100_nights` and camera `nights`;
#' * `predictors`: `site_id`, `forest_cover` and `water_distance` (scaled, with
#'   noise).
#' @source Simulated; see `data-raw/datasets.R` in the source repository.
#' @examples
#' w <- wildlife_example
#' seen <- field_records(w$detections, id = "site_id", attributes = w$sites)
#' fit <- fit_imputation(w$predictors, seen, ref_id = w$predictors$site_id,
#'                       x_vars = c("forest_cover", "water_distance"),
#'                       method = "euclidean")
#' new <- data.frame(forest_cover = c(0.9, 0.1), water_distance = c(0.8, 0.1))
#' get_records(fit, find_neighbors(fit, new))
"wildlife_example"
