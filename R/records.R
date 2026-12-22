# Field records: what a reference passes on to its targets ---------------------

#' Field records to impute
#'
#' Holds anything recorded at field plots, sites, scans or transects: a tree
#' list, fuel voxels, a species list, wildlife detections, photographs. Every
#' plot is linked to its records and to one row of summary attributes. The
#' attributes train the supervised methods and can be mapped and validated; the
#' records are passed on untouched, whatever they are.
#'
#' Give the attributes yourself, or let `summary` compute them:
#'
#' * `"trees"` needs `dbh` (cm), `ht` (m), `species` and `tph` (trees per
#'   hectare that a record represents). Attributes are `BA` (m2/ha), `TPH`
#'   (trees/ha), `QMD` (cm), `HL` (Lorey's height, m) and dominant species `SPP`.
#' * `"fuels"` needs `coords` in 3-D, `plot_size`, `voxel_size` and a column of
#'   bulk density (kg/m3). Attributes are `LOAD` (kg/m2), `HTOP` (highest fuel,
#'   m), `HLOAD` (load-weighted mean height, m) and the load of every stratum.
#'
#' @section Coordinates:
#' Name the coordinate columns in `coords` when records have a measured position
#' in the plot. `x` and `y` are metres from the plot centre (not map
#' coordinates, because a plot is copied to many pixels) and `z` is height above
#' ground (not elevation). [place_records()] then sets them in the landscape.
#' Records without coordinates can only be given simulated positions, by
#' [simulate_positions()].
#'
#' @section Counts and wildlife:
#' Include plots where nothing was found, otherwise absence cannot be imputed;
#' presence-only data do not suit the method. Give attributes that are
#' comparable among plots, such as detections per unit of effort. An imputed
#' record says that a pixel resembles plots where it was recorded, not that it
#' is there now.
#'
#' @param data Optional data frame with any number of records per plot.
#' @param id Name of the plot identifier, in `data` and in `attributes`.
#' @param attributes Data frame with one row per plot, including plots without
#'   records. Do not combine with `summary`.
#' @param summary `"trees"` or `"fuels"`, see above.
#' @param plots With `summary`, identifiers of all plots, so that those without
#'   records are kept. Maps need such plots over water, fields and clearcuts.
#' @param coords Names of the coordinate columns, `c(x, y)` or `c(x, y, z)`.
#' @param plot_size Horizontal size of the square or rectangle that the records
#'   cover, `c(x, y)` or one number (m). Required with `coords`.
#' @param voxel_size Voxel edge lengths, `c(x, y, z)` or one number (m), for
#'   `summary = "fuels"`.
#' @param density Columns of `data` expressed per unit area. They are scaled by
#'   neighbor weight when several plots are pooled. Set by `summary = "trees"`.
#' @param cols With `summary`, a named vector from the names above to those in
#'   `data`, for example `c(dbh = "DIAM", load = "bulk")`. The role `load`
#'   defaults to `"bulk_density"`.
#' @param breaks With `summary`, limits of DBH classes (cm) or of height strata
#'   (m).
#' @param n_species Number of most abundant species whose basal area steers the
#'   supervised methods, with `summary = "trees"`.
#' @param dead_status Values of an optional column `status` that mark dead or
#'   fallen trees. They are imputed with the plot but left out of the
#'   attributes, which describe living trees.
#' @param steer Attributes that train the supervised methods. Defaults to all
#'   numeric ones, or to the choice made by `summary`.
#' @param composition Optional non-negative attributes, such as abundance by
#'   species, used by method `"gnn"`.
#' @param overlap Optional named list of numeric matrices, one row per row of
#'   `attributes`, holding distributions to compare in validation.
#' @return An object of class `field_records`.
#' @seealso [fit_imputation()], [get_records()], [place_records()]
#' @examples
#' sites <- data.frame(site = c("a", "b", "c"), richness = c(2, 1, 0))
#' seen <- data.frame(site = c("a", "a", "b"), species = c("deer", "fox", "deer"))
#' field_records(seen, id = "site", attributes = sites)
#' @export
field_records <- function(data = NULL, id = "plot_id", attributes = NULL,
                          summary = NULL, plots = NULL, coords = NULL,
                          plot_size = NULL, voxel_size = NULL, density = NULL,
                          cols = NULL, breaks = NULL, n_species = 3L,
                          dead_status = c("dead", "snag", "down"),
                          steer = NULL, composition = NULL, overlap = list()) {
  if (is.null(attributes) == is.null(summary)) {
    stop("Give either 'attributes', a table with one row per plot, or ",
         "'summary', \"trees\" or \"fuels\".", call. = FALSE)
  }
  if (!is.null(coords)) {
    coords <- as.character(coords)
    if (!length(coords) %in% 2:3 || is.null(data)) {
      stop("'coords' names two (x, y) or three (x, y, z) columns of 'data'.",
           call. = FALSE)
    }
    miss <- setdiff(coords, names(data))
    if (length(miss)) stop("Coordinate column(s) not in 'data': ",
                           paste(miss, collapse = ", "), call. = FALSE)
    if (is.null(plot_size) || !length(plot_size) %in% 1:2 ||
        any(!is.finite(plot_size) | plot_size <= 0)) {
      stop("Records with coordinates need 'plot_size' (m).", call. = FALSE)
    }
    plot_size <- rep_len(as.numeric(plot_size), 2L)
    axes <- c("x", "y", "z")[seq_along(coords)]
    clash <- setdiff(intersect(axes, names(data)), coords)
    if (length(clash)) {
      stop("'data' also has column(s) named ", paste(clash, collapse = ", "),
           ". Rename them, they are not the coordinates.", call. = FALSE)
    }
    xyz <- as.data.frame(data)[, coords, drop = FALSE]
    if (!all(vapply(xyz, is.numeric, TRUE)) || anyNA(xyz)) {
      stop("Coordinates must be numeric and complete.", call. = FALSE)
    }
    if (any(abs(xyz[[1L]]) > plot_size[1L] / 2 + 1e-6 |
            abs(xyz[[2L]]) > plot_size[2L] / 2 + 1e-6)) {
      stop("Records fall outside the plot. 'x' and 'y' must be metres from the ",
           "plot centre, within half of 'plot_size'.", call. = FALSE)
    }
    if (length(coords) == 3L && any(xyz[[3L]] < 0)) {
      stop("'z' must be height above ground, not negative.", call. = FALSE)
    }
    data <- as.data.frame(data)
    names(data)[match(coords, names(data))] <- axes
  }
  if (is.null(summary)) {
    if (!is.null(plots)) {
      stop("'plots' goes with 'summary'. Here, give every plot a row in ",
           "'attributes'.", call. = FALSE)
    }
    out <- .is_records_table(data, attributes, id, density, steer, composition,
                             overlap)
  } else if (identical(summary, "trees")) {
    use <- c(id = id)
    use[names(cols)] <- cols
    out <- .is_records_trees(data, plots, use, dead_status, n_species,
                             if (is.null(breaks)) c(seq(0, 80, 5), Inf) else breaks)
    out$density <- union(out$density, density)
  } else if (identical(summary, "fuels")) {
    if (length(coords) != 3L || is.null(voxel_size)) {
      stop("summary = \"fuels\" needs 'coords' (x, y, z), 'plot_size' and ",
           "'voxel_size'.", call. = FALSE)
    }
    load <- if ("load" %in% names(cols)) cols[["load"]] else "bulk_density"
    out <- .is_records_fuels(
      data, plot_size, voxel_size, load, plots,
      cols = c(id = id),
      breaks = if (is.null(breaks)) c(0, 0.5, 2, 5, 10, 20, Inf) else breaks)
  } else {
    stop("'summary' must be \"trees\" or \"fuels\".", call. = FALSE)
  }
  if (!is.null(summary)) {
    if (!is.null(steer)) {
      out$steer <- .is_check_x(out$attributes, steer)
      if (anyNA(out$steer)) stop("Steering attributes contain missing values.",
                                 call. = FALSE)
    }
    if (!is.null(composition)) {
      out$composition <- .is_check_x(out$attributes, composition)
    }
    out$overlap[names(overlap)] <- overlap
  }
  out$coords <- if (!is.null(coords)) axes
  out$plot_size <- plot_size
  out
}

.is_records_table <- function(data, attributes, id, density, steer, composition,
                              overlap) {
  a <- data.table::as.data.table(attributes)
  if (!id %in% names(a)) stop("'attributes' lacks column '", id, "'.", call. = FALSE)
  data.table::setnames(a, id, "ref_id")
  data.table::set(a, j = "ref_id", value = as.character(a$ref_id))
  if (anyDuplicated(a$ref_id) || anyNA(a$ref_id)) {
    stop("'attributes' needs exactly one row per plot.", call. = FALSE)
  }
  if (!is.null(data)) {
    data <- data.table::as.data.table(as.data.frame(data))
    if (!id %in% names(data)) stop("'data' lacks column '", id, "'.", call. = FALSE)
    data.table::setnames(data, id, "ref_id")
    data.table::set(data, j = "ref_id", value = as.character(data$ref_id))
    lost <- setdiff(data$ref_id, a$ref_id)
    if (length(lost)) {
      stop("Plot(s) in 'data' without a row in 'attributes': ",
           paste(utils::head(lost, 5L), collapse = ", "), call. = FALSE)
    }
    miss <- setdiff(density, names(data))
    if (length(miss)) stop("Density column(s) not in 'data': ",
                           paste(miss, collapse = ", "), call. = FALSE)
  }
  if (is.null(steer)) steer <- names(a)[vapply(a, is.numeric, TRUE)]
  bad <- vapply(overlap, nrow, 1L) != nrow(a)
  if (any(bad)) stop("Overlap matrices need one row per plot.", call. = FALSE)
  .is_new_records("table", data, a, density, .is_check_x(a, steer),
              if (!is.null(composition)) .is_check_x(a, composition), overlap)
}

.is_new_records <- function(type, data, attributes, density, steer, composition,
                        overlap, ratios = list(), ...) {
  if (anyNA(steer)) stop("Steering attributes contain missing values.", call. = FALSE)
  data.table::setcolorder(attributes, "ref_id")
  structure(list(type = type, data = data, attributes = attributes,
                 density = density, steer = steer, composition = composition,
                 overlap = overlap, ratios = ratios, ...),
            class = "field_records")
}

#' @export
print.field_records <- function(x, ...) {
  cat("Field records (", x$type, "): ", nrow(x$attributes), " plots",
      if (!is.null(x$data)) paste0(", ", nrow(x$data), " records"), "\n",
      "  attributes: ", paste(setdiff(names(x$attributes), "ref_id"),
                              collapse = ", "), "\n", sep = "")
  if (!is.null(x$coords)) {
    cat("  coordinates: ", paste(x$coords, collapse = ", "), " in plots of ",
        paste(x$plot_size, collapse = " x "), " m\n", sep = "")
  }
  invisible(x)
}

# Sum `value` by neighbor (rows) and class (columns); absent combinations are 0.
.is_tab <- function(value, ref_id, group, ids) {
  t <- tapply(value, list(factor(ref_id, levels = ids), group), sum)
  t[is.na(t)] <- 0
  t
}

.is_records_trees <- function(trees, plots = NULL,
                             cols = c(id = "plot_id", dbh = "dbh", ht = "ht",
                                      species = "species", tph = "tph"),
                             dead_status = c("dead", "snag", "down"),
                             n_species = 3L, breaks = c(seq(0, 80, 5), Inf)) {
  std <- c(id = "ref_id", dbh = "dbh", ht = "ht", species = "species", tph = "tph")
  given <- c(id = "plot_id", std[-1L])
  given[names(cols)] <- cols
  miss <- setdiff(given, names(trees))
  if (length(miss)) stop("Columns missing from 'trees': ",
                         paste(miss, collapse = ", "), call. = FALSE)
  tr <- data.table::as.data.table(as.data.frame(trees))
  data.table::setnames(tr, unname(given), unname(std[names(given)]))
  data.table::set(tr, j = "ref_id", value = as.character(tr$ref_id))
  data.table::set(tr, j = "species", value = as.character(tr$species))
  bad <- !is.finite(tr$dbh) | !is.finite(tr$tph) | !is.finite(tr$ht) |
    tr$dbh <= 0 | tr$tph <= 0 | is.na(tr$species)
  if (any(bad)) {
    stop(sum(bad), " tree record(s) have missing or non-positive dbh/tph, or ",
         "missing ht/species. Fix or drop them first.", call. = FALSE)
  }
  ids <- unique(c(as.character(plots), tr$ref_id))
  tph <- tr$tph
  if (!is.null(tr$status)) tph[tr$status %in% dead_status] <- 0
  ba <- pi / 40000 * tr$dbh^2 * tph
  s <- function(v) as.numeric(.is_tab(v, tr$ref_id, rep(1L, nrow(tr)), ids))
  BA <- s(ba)
  TPH <- s(tph)
  sp <- .is_tab(ba, tr$ref_id, tr$species, ids)
  sp <- sp[, order(-colSums(sp)), drop = FALSE]
  a <- data.table::data.table(
    ref_id = ids, BA = BA, TPH = TPH,
    QMD = ifelse(TPH > 0, sqrt(BA / TPH * 40000 / pi), 0),
    HL = ifelse(BA > 0, s(ba * tr$ht) / BA, 0),
    SPP = ifelse(BA > 0, colnames(sp)[max.col(sp, ties.method = "first")], "none"))
  top <- sp[, seq_len(min(n_species, ncol(sp))), drop = FALSE]
  .is_new_records(
    "trees", tr, a, "tph",
    steer = cbind(sqrt(BA), sqrt(TPH), a$QMD, a$HL, sqrt(top)),
    composition = sqrt(sp),
    overlap = list(
      dbh = .is_tab(tph, tr$ref_id, cut(tr$dbh, breaks, right = FALSE), ids),
      species = sp),
    # Attributes that must be recomputed, not averaged, when neighbors are pooled.
    ratios = list(
      QMD = list(num = BA, den = TPH, scale = 40000 / pi, power = 0.5),
      HL = list(num = BA * a$HL, den = BA, scale = 1, power = 1)))
}

.is_records_fuels <- function(voxels, block, voxel, load = "bulk_density",
                           plots = NULL,
                           cols = c(id = "ref_id", x = "x", y = "y", z = "z"),
                           breaks = c(0, 0.5, 2, 5, 10, 20, Inf)) {
  std <- c(id = "ref_id", x = "x", y = "y", z = "z")
  given <- std
  given[names(cols)] <- cols
  miss <- setdiff(c(given, load), names(voxels))
  if (length(miss)) stop("Columns missing from 'voxels': ",
                         paste(miss, collapse = ", "), call. = FALSE)
  block <- rep_len(block, 2L)
  voxel <- rep_len(voxel, 3L)
  v <- data.table::as.data.table(as.data.frame(voxels))
  data.table::setnames(v, unname(given), unname(std[names(given)]))
  data.table::set(v, j = "ref_id", value = as.character(v$ref_id))
  if (any(abs(v$x) > block[1L] / 2 | abs(v$y) > block[2L] / 2)) {
    stop("Records fall outside the plot. 'x' and 'y' must be relative to the ",
         "plot centre.", call. = FALSE)
  }
  if (anyNA(v[[load]]) || any(v[[load]] < 0) || any(v$z < 0)) {
    stop("Bulk density and height must be non-negative.", call. = FALSE)
  }
  ids <- unique(c(as.character(plots), v$ref_id))
  kg <- v[[load]] * prod(voxel) / prod(block)
  strata <- .is_tab(kg, v$ref_id, cut(v$z, breaks, right = FALSE), ids)
  colnames(strata) <- paste0("LOAD_", seq_len(ncol(strata)))
  total <- rowSums(strata)
  top <- tapply(v$z, factor(v$ref_id, levels = ids), max)
  top[is.na(top)] <- 0
  moment <- as.numeric(.is_tab(kg * v$z, v$ref_id, rep(1L, nrow(v)), ids))
  a <- data.table::data.table(ref_id = ids, LOAD = as.numeric(total),
                              HTOP = as.numeric(top),
                              HLOAD = ifelse(total > 0, moment / total, 0),
                              strata)
  .is_new_records(
    "fuels", v, a, density = NULL,
    steer = cbind(sqrt(total), as.numeric(top), a$HLOAD, sqrt(strata)),
    composition = sqrt(strata), overlap = list(height_profile = strata),
    ratios = list(HLOAD = list(num = moment, den = as.numeric(total), scale = 1,
                               power = 1)),
    voxel_size = voxel)
}
