![ImputeScaleR](readme/cover.png)

![licence](https://img.shields.io/badge/Licence-GPL--3-blue.svg)
![status](https://img.shields.io/badge/Status-in%20development-orange.svg)

<img src="man/figures/logo.png" align="right" width="170" alt="ImputeScaleR hexagon icon"/>

**ImputeScaleR: An R Package for Scaling Field Samples to Landscapes by Nearest Neighbour Imputation.**

Author: Carlos Alberto Silva

Instead of one predicted value, every pixel, ICESat-2 segment or GEDI footprint receives the
**identity of its most similar field samples**, and with it everything recorded there: a tree list,
fuel voxels in 3-D, a species list, or any other table. Models are trained in R and converted to
Google Earth Engine objects, or trained in Earth Engine from R.

It works next to [ICESat2VegR](https://github.com/carlos-alberto-silva/ICESat2VegR) and
[rGEDI](https://github.com/carlos-alberto-silva/rGEDI) and depends on neither.

| Imputed forest | The same forest after a simulated fire |
|---|---|
| ![](readme/close_up_lines.jpg) | ![](readme/close_up_burned.jpg) |

*Tree lists from real FIA plots. Tree positions, crown widths, lean and all fire classes are simulated.*

# Getting started

```r
install.packages("remotes")
remotes::install_github("carlos-alberto-silva/ImputeScaleR")

# Optional: maps in Earth Engine, 3-D views
install.packages(c("reticulate", "sf", "terra", "rgl", "htmlwidgets", "png"))
```

Mapping in Earth Engine needs the Python package `earthengine-api` and your own Earth Engine project.
If you use ICESat2VegR, `ICESat2VegR_configure()` installs it. Then, once per session:

```r
ee <- reticulate::import("ee")
ee$Initialize(project = "your-project")
```

# Example datasets

They load with the package and need neither Earth Engine nor downloads.

| Dataset | Contents | Origin |
|---|---|---|
| `florida_plots`, `florida_trees` | 1,468 plots and 25,630 trees with satellite predictors | Real: USFS FIA (public, shifted coordinates) |
| `florida_cells` | 64 map cells of 30 m, with a terrain model and aerial image in `extdata` | Real: AlphaEarth, NASADEM, 3DEP, NAIP |
| `gedi_example` | 220 plots and 907 GEDI footprints | Real GEDI and predictors, **simulated tree lists** |
| `fuel_example` | 40 plots of fuel voxels in 3-D | **Simulated** |
| `wildlife_example` | Detections at 150 camera sites | **Simulated** |

# A first example, offline

```r
library(ImputeScaleR)

# 1. Field records. `plots` keeps the plots without trees
trees <- field_records(florida_trees, summary = "trees", plots = florida_plots$plot_id)

# 2. Learn which plots resemble a pixel
vars <- c(sprintf("A%02d", 0:63), "elevation")
fit  <- fit_imputation(florida_plots, trees, ref_id = florida_plots$plot_id, x_vars = vars)

# 3. Most similar plot of each 30 m cell, and its complete tree list
cells <- find_neighbors(fit, florida_cells)
list  <- get_records(fit, cells)            # tph * 0.09 = trees in a 30 m cell

# 4. A virtual forest on real terrain
stems <- simulate_positions(fit, cells, florida_cells$x, florida_cells$y, cell = 30)
dem   <- terra::rast(system.file("extdata/florida_dem.tif", package = "ImputeScaleR"))
naip  <- terra::rast(system.file("extdata/florida_naip.tif", package = "ImputeScaleR"))
plot_scene_3d(stems, dem, naip, style = "lines")
```

# How the functions connect

```mermaid
flowchart TD
  A[field_records] --> C[fit_imputation]
  B[extract_predictors] --> C
  C --> D[find_neighbors]
  C --> U[upscale_footprints]
  C --> M[map_neighbors]
  U --> M
  M --> MA[map_attributes]
  M --> E[extract_neighbors]
  M --> Z[summarize_zones]
  D --> G[get_records]
  E --> G
  D --> P[place_records]
  E --> P
  D --> S[simulate_positions]
  E --> S
  T[test_spatial_pattern] --> S
  S --> F[simulate_fall]
  F --> V[plot_scene_3d]
  S --> V
  TE[get_terrain] --> V
  I[get_imagery] --> V
  A --> X[cross_validate]
  A --> Y[cross_validate_footprints]
```

## Field records

Everything starts with `field_records()`. What it holds is up to you:

| Field data | Give | Then |
|---|---|---|
| Any list (species, wildlife, photos, soil) | `attributes`, one row per plot | `get_records()` |
| Tree list | `summary = "trees"` | also `simulate_positions()` |
| Items with a measured position | `coords = c("x", "y")`, `plot_size` | `place_records()` |
| Fuel voxels | `coords = c("x", "y", "z")`, `plot_size`, `voxel_size`, `summary = "fuels"` | `place_records()` |

`x` and `y` are metres from the plot centre and `z` is height above ground.

For wildlife, include sites without detections (presence-only data do not suit the method), use attributes that
allow for survey effort, and match image and survey dates. An imputed species list means that a pixel
resembles sites where those species were recorded, not that the animals are there.

## Wall-to-wall in Earth Engine

```r
aoi   <- ee$Geometry$Rectangle(c(-85.40, 30.24, -85.32, 30.30))
dem   <- ee$Image("NASA/NASADEM_HGT/001")$select("elevation")
stack <- ee$ImageCollection("GOOGLE/SATELLITE_EMBEDDING/V1/ANNUAL")$
  filterDate("2023-01-01", "2024-01-01")$mosaic()$addBands(dem)

map    <- map_neighbors(fit, stack, aoi)        # neighbor_1..k, dist_1..k, novelty
layers <- map_attributes(fit, map)              # BA, TPH, QMD, HL from the same neighbors
zones  <- summarize_zones(fit, map, polygons)   # pooled records per polygon, computed in GEE
pixels <- get_records(fit, extract_neighbors(fit, map, points))   # tree list per pixel

# Train inside Earth Engine instead, called from R
fit <- fit_imputation(florida_plots, trees, ref_id = florida_plots$plot_id, x_vars = vars,
                      method = "msn", engine = "gee")
```

`stack` can be any Earth Engine image. For your own plots, read the predictors with
`extract_predictors(stack, points, scale = 30)` **at the scale of the map**.

![](readme/michael_tree_list_maps.jpg)
*Hurricane Michael area, Florida. Workflow demonstration with simulated tree lists.*

## Field to ICESat-2 or GEDI to wall-to-wall

```r
g     <- gedi_example
bands <- sprintf("A%02d", 0:63)
lists <- field_records(g$trees, summary = "trees", plots = g$plots$plot_id)

s1 <- fit_imputation(g$plots, lists, ref_id = g$plots$plot_id, x_vars = c("rh50", "rh75", "rh98"))
s2 <- upscale_footprints(s1, g$footprints, x_vars = bands)   # footprints become the references
map <- map_neighbors(s2, stack, aoi)
```

`cross_validate_footprints()` withholds plots from both stages. For ICESat-2, use the segment heights
of ICESat2VegR in place of the relative heights.

## Fuel voxels in 3-D

```r
f     <- fuel_example
fuels <- field_records(f$voxels, summary = "fuels", coords = c("x", "y", "z"),
                       plot_size = 10, voxel_size = 1)
fit3d <- fit_imputation(f$plots, fuels, ref_id = f$plots$plot_id,
                        x_vars = c("canopy_cover", "shrub_index"))

grid <- expand.grid(x = 10 * 1:5, y = 10 * 1:5)
grid$canopy_cover <- grid$x / 50
grid$shrub_index  <- grid$y / 50
scene <- place_records(fit3d, find_neighbors(fit3d, grid), grid$x, grid$y, cell = 10)
```

Plots are copied unchanged and are not blended at cell edges.

## Wildlife, or any other list

```r
w    <- wildlife_example
seen <- field_records(w$detections, id = "site_id", attributes = w$sites)
fitw <- fit_imputation(w$predictors, seen, ref_id = w$predictors$site_id,
                       x_vars = c("forest_cover", "water_distance"))
get_records(fitw, find_neighbors(fitw, data.frame(forest_cover = 0.9, water_distance = 0.8)))
```

## 3-D views, damaged and burned trees

```r
dem <- get_terrain("3dep", extent, "EPSG:32616")          # or "nasadem", "srtm", your own file
img <- get_imagery("naip", extent, "EPSG:32616", scale = 1, dates = c("2021-01-01", "2024-01-01"))
plot_scene_3d(stems, dem, img, form = c(PITA = "cone"), file = "forest.html")
plot_scene_3d(stems, dem, img, models = c(PITA = "pine.obj", default = "oak.obj"))   # your own models
```

Imputation says *what* stands in a pixel, not *where*: positions are simulated as `"random"`,
`"clustered"`, `"regular"` or `"rows"`. `test_spatial_pattern()` classifies field plots by Monte Carlo
simulation (Ripley's K with tree positions, or subplot counts without), and a pattern named by
plot travels with it. Crown widths are a generic function of DBH unless you supply them.
SRTM and NASADEM include part of the canopy; prefer a lidar terrain model.

Damaged trees: add any of these columns to the field data and they follow each tree into the scene:
`status` (`live`, `leaning`, `broken`, `dead`, `down`), `broken_ht` (height of the break, m; `ht` is
the height before breakage), `lean` (stem angle from vertical, 90 = on the ground) and `azimuth`
(direction of the lean, degrees clockwise from north). `simulate_fall(stems)` fills in only what was
not measured and flags it in `lean_simulated`. Dead and down trees do not count in BA, TPH, QMD or HL.

Burned trees: `fire_class` takes the eight visual classes of SilvaLiDAR Air: F1 intact, F2 stem
scorch, F3 partial crown loss (share in `crown_scorch`), F4 crown consumed, F5 snapped with crown,
F6 snapped without crown, F7 snag, F8 fallen. Unburned snags use `status = "snag"`.

![](readme/fire_classes.jpg)

## Accuracy so far

Ten-fold cross-validation on the real FIA plots (random forest, 30 m): imputed and measured DBH
distributions overlap by about 0.40, against 0.26 for randomly chosen plots; basal area in forest plots
reaches r = 0.25. Shifted public coordinates probably lower these numbers. Use precise plot coordinates
for real applications, and run `cross_validate()` on your own data.

Not yet tested: `msnPP`, ICESat-2 segments over Florida, and measured fuel voxels.

## Methods

| Method | Train in R, convert | Train in GEE |
|---|---|---|
| `randomForest` (default), `msnPP`, `nn` | yes | no |
| `msn`, `msn2`, `gnn`, `mahalanobis`, `ica`, `euclidean`, `raw`, `gower`, `random`, `pmm` | yes | yes |

All names except `pmm` and `nn` are those of `yaImpute::yai()`. Differences from yaImpute:

* `randomForest` proximity is represented by `dims` coordinates (10 by default), each one a
  converted forest. `dims = Inf` ranks neighbors exactly as the full proximity matrix. Defaults are
  smaller regression forests; `rf_mode = "classes"` bins responses as yaImpute does.
* `gnn` keeps treeless plots as neighbors. Factor predictors are not supported.
* `pmm` matches on random forest predictions; `nn` (experimental) on neural network predictions.

Earth Engine limits a request to about 10 MB and compares every pixel with every reference, so
keep references to a few thousand. Mask water and other land that has no field plots.

## References

Crookston and Finley (2008) *J. Stat. Softw.* 23(10); Hudak et al. (2008) *Remote Sens. Environ.*
112:2232; Falkowski et al. (2010) *Can. J. For. Res.* 40:184; Hudak et al. (2014) *For. Sci.*
60:253; Hudak et al. (2016) *Can. J. Remote Sens.* 42:411.

# Reporting issues

Please open an [issue](https://github.com/carlos-alberto-silva/ImputeScaleR/issues) or write to
Dr. Silva (<c.silva@ufl.edu>).

# Citing ImputeScaleR

Silva, C.A. (2026). ImputeScaleR: Scale Field Samples to Landscapes by Nearest Neighbour Imputation.
R package version 0.0.1. <https://github.com/carlos-alberto-silva/ImputeScaleR>

# Data credits

USDA Forest Service FIA, TreeMap and NAIP; NASA GEDI and NASADEM; USGS 3DEP. The AlphaEarth
Foundations Satellite Embedding dataset is produced by Google and Google DeepMind (CC-BY 4.0).

# Disclaimer

**ImputeScaleR comes with no guarantee, expressed or implied, and the authors hold no responsibility
for its use or reliability of its outputs.**
