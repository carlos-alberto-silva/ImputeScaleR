# Encoders in Earth Engine ----------------------------------------------------

# Text form of one tree for each column of `values` (rows = node numbers).
.is_tree_strings <- function(rf, k, vars, values = NULL) {
  tree <- randomForest::getTree(rf, k, labelVar = FALSE)
  num <- function(v, digits) formatC(v, digits = digits, format = "g", width = 1)
  n <- nrow(tree)
  head <- character(n)
  node <- integer(n)
  pos <- 0L
  visit <- function(i, id, rule) {
    if (id > 2^53 - 1) stop("Tree too deep for Earth Engine.", call. = FALSE)
    pos <<- pos + 1L
    head[pos] <<- paste0(format(id, scientific = FALSE), ") ", rule, " 1 0 ")
    node[pos] <<- i
    if (tree[i, "status"] != -1) {
      v <- vars[tree[i, "split var"]]
      s <- num(tree[i, "split point"], 12L)
      visit(tree[i, "left daughter"], 2 * id, paste(v, "<=", s))
      visit(tree[i, "right daughter"], 2 * id + 1, paste(v, ">", s))
    }
  }
  if (n == 1L || tree[1L, "status"] == -1) {
    head <- "1) root 1 0 "
    node <- 1L
  } else {
    visit(1L, 1, "root")
  }
  leaf <- tree[node, "status"] == -1
  if (is.null(values)) {
    values <- matrix(tree[, "prediction"], ncol = 1L,
                     dimnames = list(seq_len(n), NULL))
  }
  row <- match(node, as.integer(rownames(values)))
  vapply(seq_len(ncol(values)), function(j) {
    x <- values[row, j]
    # randomForest can leave a leaf without references (dummy split of a node
    # with constant response): it contributes nothing, as in .is_encode().
    x[is.na(x)] <- 0
    v <- ifelse(leaf, num(x, 8L), "0")
    paste0(paste0(head, v, ifelse(leaf, " *", ""), collapse = "\n"), "\n")
  }, "")
}

.is_ensemble <- function(strings) {
  .is_ee()$Classifier$decisionTreeEnsemble(as.list(strings))$
    setOutputMode("REGRESSION")
}

.is_forest_strings <- function(enc, vars) {
  if (enc$type == "pmm") {
    return(lapply(enc$forests, function(f) {
      vapply(seq_len(f$ntree), function(t) .is_tree_strings(f, t, vars), "")
    }))
  }
  all <- do.call(rbind, lapply(seq_along(enc$forests), function(j) {
    f <- enc$forests[[j]]
    do.call(rbind, lapply(seq_len(f$ntree), function(t) {
      .is_tree_strings(f, t, vars, enc$leaves[[j]][[t]])
    }))
  }))
  lapply(seq_len(ncol(all)), function(d) all[, d])
}

.is_znames <- function(d) paste0("z", seq_len(d))

# Affine map z = A x + b on an image, returned as named bands.
.is_affine_image <- function(img, A, b, names, flatten = TRUE) {
  ee <- .is_ee()
  out <- ee$Image(A)$matrixMultiply(img)$add(ee$Image(b))
  if (flatten) {
    out <- out$arrayProject(list(0L))$arrayFlatten(list(as.list(names)))
  }
  out
}

.is_encode_image <- function(object, stack) {
  ee <- .is_ee()
  img <- ee$Image(stack)$select(as.list(object$x_vars))
  enc <- object$encoder
  zn <- .is_znames(object$d)
  if (enc$type == "random") {
    return(ee$Image$random(enc$seed)$updateMask(
      img$mask()$reduce(ee$Reducer$min()))$rename("z1"))
  }
  if (enc$type %in% c("linear", "ee_linear", "nn")) {
    col <- img$toDouble()$toArray()$toArray(1L)
    if (enc$type == "linear") {
      A <- .is_matrix_to_ee(t(enc$W))
      b <- .is_matrix_to_ee(-crossprod(enc$W, enc$center))
      return(.is_affine_image(col, A, b, zn))
    }
    if (enc$type == "ee_linear") {
      return(.is_affine_image(col, enc$A, enc$b, zn))
    }
    h <- .is_affine_image(col, .is_matrix_to_ee(enc$a1),
                          .is_matrix_to_ee(matrix(enc$b1)), NULL, FALSE)
    h <- h$multiply(-1)$exp()$add(1)$pow(-1)
    return(.is_affine_image(h, .is_matrix_to_ee(enc$a2),
                            .is_matrix_to_ee(matrix(enc$b2)), zn))
  }
  if (enc$type == "ee_pmm") {
    cls <- enc$classifiers
    div <- rep(1, length(cls))
  } else {
    str <- .is_forest_strings(enc, object$x_vars)
    bytes <- sum(nchar(unlist(str)))
    if (bytes > 9e6) {
      stop(sprintf(paste0(
        "The converted forest is %.1f MB; Earth Engine accepts about 10 MB per ",
        "request. Reduce rf_args (ntree, maxnodes) or 'dims'."), bytes / 1e6),
        call. = FALSE)
    }
    cls <- lapply(str, .is_ensemble)
    div <- if (enc$type == "pmm") enc$scale else rep(1, length(cls))
  }
  bands <- lapply(seq_along(cls), function(j) {
    b <- img$classify(cls[[j]], zn[j])$toDouble()
    if (enc$type == "ee_pmm") b$divide(ee$Image$constant(ee$Number(enc$scale[[j]])))
    else b$divide(div[j])
  })
  # divide() keeps the left band name, so the bands are already z1..zd.
  ee$Image$cat(bands)
}

# Training inside Earth Engine -------------------------------------------------

.is_ee_feature_array <- function(fc, cols) {
  ee <- .is_ee()
  ee$Array(fc$reduceColumns(
    ee$Reducer$toList(length(cols)), as.list(cols))$get("list"))
}

# n x d ee.Array plus row metadata -> FeatureCollection with z columns.
.is_ee_zref <- function(z, ref, names) {
  ee <- .is_ee()
  rows <- ee$List(z$toList())$zip(ref)
  ee$FeatureCollection(rows$map(reticulate::py_func(function(r) {
    r <- ee$List(r)
    ee$Feature(NULL, ee$Dictionary$fromLists(as.list(names), ee$List(r$get(0L))))$
      set("ref", r$get(1L))
  })))
}

.is_fit_ee <- function(fc, x_vars, y_names, method, ridge, p_val, n_vec,
                       rf_args, seed) {
  ee <- .is_ee()
  p <- length(x_vars)
  q <- length(y_names)
  ref <- ee$List(fc$aggregate_array("ref"))
  if (method != "pmm") {
    m <- .is_ee_feature_array(fc, c(x_vars, y_names))
    n <- m$length()$get(list(0L))
    x <- m$slice(1L, 0L, p)
    y <- m$slice(1L, p, p + q)
    big <- function(row) row$`repeat`(0L, n)
    tr <- function(a) a$matrixTranspose()
    `%mm%` <- function(a, b) a$matrixMultiply(b)
    stat <- function(a, reducer) a$reduce(reducer, list(0L))
    ident <- ee$Array$identity(p)
    # Symmetric matrix power. Earth Engine returns one eigenpair per ROW:
    # [value, vector...]. Null directions get weight zero.
    pow <- function(a, e) {
      ev <- a$eigen()
      val <- ev$slice(1L, 0L, 1L)
      vec <- ev$slice(1L, 1L)
      keep <- val$gt(ee$Number(val$get(list(0L, 0L)))$multiply(1e-10))
      safe <- val$multiply(keep)$add(keep$multiply(-1)$add(1))
      tr(vec) %mm% safe$pow(e)$multiply(keep)$matrixToDiag() %mm% vec
    }
    # Leading eigenpairs of k; values come to R because they fix the dimension.
    leading <- function(k) {
      ev <- k$eigen()
      list(values = pmax(unlist(.is_info(ev$slice(1L, 0L, 1L))), 0),
           vectors = tr(ev$slice(1L, 1L)))
    }
    mu <- stat(x, ee$Reducer$mean())                              # 1 x p
    sdx <- stat(x, ee$Reducer$sampleStdDev())
    if (method %in% c("raw", "gower")) {
      w <- ident
      d <- p
      sdx <- if (method == "raw") mu$multiply(0)$add(1) else {
        stat(x, ee$Reducer$max())$subtract(stat(x, ee$Reducer$min()))$
          multiply(p)
      }
    } else {
      xs <- x$subtract(big(mu))$divide(big(sdx))
      d <- p
      if (method == "euclidean") {
        w <- ident
      } else if (method == "gnn") {
        # Rows without trees have weight zero and drop out of the sums.
        pr <- y$divide(ee$Number(y$reduce(ee$Reducer$sum(), list(0L, 1L))$
                                   get(list(0L, 0L))))
        r <- pr$reduce(ee$Reducer$sum(), list(1L))                # n x 1
        e <- r %mm% stat(pr, ee$Reducer$sum())
        qbar <- pr$subtract(e)$divide(e$max(1e-300)$sqrt())$multiply(e$gt(0))
        rp <- r$`repeat`(1L, p)
        xw <- xs$subtract(big(stat(xs$multiply(rp), ee$Reducer$sum())))$
          multiply(rp$sqrt())
        w0 <- pow((tr(xw) %mm% xw)$add(ident$multiply(ridge)), -0.5)
        a <- w0 %mm% tr(xw) %mm% qbar
        ev <- leading(a %mm% tr(a))
        d <- sum(ev$values > 1e-10)
        if (!d) {
          stop("Method 'gnn' needs species composition that varies among plots.",
               call. = FALSE)
        }
        if (!is.null(n_vec)) d <- min(d, n_vec)
        i <- seq_len(d)
        wt <- sqrt(ev$values[i] / sum(ev$values))
        w <- w0 %mm% ev$vectors$slice(1L, 0L, d) %mm% .is_matrix_to_ee(diag(wt, d))
      } else {
        cov_of <- function(a, b) (tr(a) %mm% b)$divide(n$subtract(1L))
        w <- pow(cov_of(xs, xs)$add(ident$multiply(ridge)), -0.5)
        if (method == "ica") {
          w <- w$multiply(ee$Number(n)$divide(ee$Number(n)$subtract(1L))$sqrt())
        }
        if (method %in% c("msn", "msn2")) {
          ys <- y$subtract(big(stat(y, ee$Reducer$mean())))$
            divide(big(stat(y, ee$Reducer$sampleStdDev())))
          a <- w %mm% cov_of(xs, ys) %mm%
            pow(cov_of(ys, ys)$add(ee$Array$identity(q)$multiply(ridge)), -0.5)
          ev <- leading(a %mm% tr(a))
          rho <- sqrt(pmin(ev$values[seq_len(min(p, q))], 1))
          d <- if (is.null(n_vec)) {
            .is_n_canonical(rho, .is_info(n), p, q, p_val)
          } else min(n_vec, length(rho))
          wt <- .is_canonical_weights(rho[seq_len(d)], method)
          w <- w %mm% ev$vectors$slice(1L, 0L, d) %mm%
            .is_matrix_to_ee(diag(wt, d))
        }
      }
    }
    A <- tr(w) %mm% tr(sdx$pow(-1))$matrixToDiag()                 # d x p
    b <- (A %mm% tr(mu))$multiply(-1)                              # d x 1
    z <- (x %mm% tr(A))$add(big(tr(b)))
    return(list(encoder = list(type = "ee_linear", A = A, b = b), d = d,
                zref = .is_ee_zref(z, ref, .is_znames(d))))
  }

  # Predictive matching: one Earth Engine forest per response.
  a <- utils::modifyList(list(ntree = 100L, nodesize = 5L, maxnodes = NULL,
                              folds = 5L), rf_args)
  forest <- function(data, y) {
    ee$Classifier$smileRandomForest(
      numberOfTrees = as.integer(a$ntree),
      minLeafPopulation = as.integer(a$nodesize),
      maxNodes = if (is.null(a$maxnodes)) NULL else as.integer(a$maxnodes),
      seed = as.integer(seed)
    )$setOutputMode("REGRESSION")$train(data, y, as.list(x_vars))
  }
  zn <- .is_znames(q)
  folded <- fc$randomColumn("tl_fold", as.integer(seed))
  parts <- lapply(seq_len(a$folds), function(f) {
    te <- ee$Filter$And(ee$Filter$gte("tl_fold", (f - 1) / a$folds),
                        ee$Filter$lt("tl_fold", f / a$folds))
    tr <- folded$filter(te$Not())
    out <- folded$filter(te)
    for (j in seq_len(q)) out <- out$classify(forest(tr, y_names[j]), zn[j])
    out
  })
  oof <- ee$FeatureCollection(parts)$flatten()
  scale <- lapply(y_names, function(y) fc$aggregate_sample_sd(y))
  z <- .is_ee_feature_array(oof, zn)$divide(
    ee$Array(list(scale))$`repeat`(0L, oof$size()))
  list(encoder = list(type = "ee_pmm", scale = scale,
                      classifiers = lapply(y_names, function(y) forest(fc, y))),
       d = q, zref = .is_ee_zref(z, ee$List(oof$aggregate_array("ref")), zn))
}
