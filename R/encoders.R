# Local encoders -------------------------------------------------------------
# Every method reduces to: encode x into z, then Euclidean k-NN in z.

.is_supported <- list(
  local = c("randomForest", "msn", "msn2", "msnPP", "gnn", "mahalanobis", "ica",
            "euclidean", "raw", "gower", "random", "pmm", "nn"),
  gee = c("msn", "msn2", "gnn", "mahalanobis", "ica", "euclidean", "raw",
          "gower", "random", "pmm"))

# Number of canonical vectors whose correlations differ from zero, by Rao's F
# approximation (Gittins 1985), the rule used by yaImpute.
.is_n_canonical <- function(rho, n, p, q, p_val) {
  s <- min(p, q)
  i <- seq_len(s)
  a <- p - i + 1
  b <- q - i + 1
  wilks <- rev(cumprod(rev(1 - rho[i]^2)))
  t <- ifelse(a^2 + b^2 > 5, sqrt(pmax(a^2 * b^2 - 4, 0) / (a^2 + b^2 - 5)), 1)
  t[!is.finite(t) | t == 0] <- 1
  df1 <- a * b
  df2 <- (n - 1 - (p + q + 1) / 2) * t - (df1 - 2) / 2
  w <- wilks^(1 / t)
  ok <- cumprod(df2 >= 1) == 1
  pv <- rep(NA_real_, s)
  pv[ok] <- stats::pf((1 - w[ok]) / w[ok] * df2[ok] / df1[ok], df1[ok], df2[ok],
                      lower.tail = FALSE)
  max(1L, sum(pv <= p_val, na.rm = TRUE))
}

.is_canonical_weights <- function(rho, method) {
  if (method == "msn2") {
    if (any(1 - rho^2 < 1e-10)) {
      stop("msn2 is undefined with canonical correlations of 1 (too few ",
           "references for the number of predictors). Use 'msn'.", call. = FALSE)
    }
    rho / sqrt(1 - rho^2)
  } else {
    rho
  }
}

.is_encode_linear <- function(x, y, method, ridge, p_val, n_vec) {
  p <- ncol(x)
  mu <- colMeans(x)
  sdx <- apply(x, 2L, stats::sd)
  if (method == "raw") {
    return(list(type = "linear", center = mu, W = diag(p)))
  }
  if (any(sdx == 0)) {
    stop("Constant predictor(s): ", paste(colnames(x)[sdx == 0], collapse = ", "),
         call. = FALSE)
  }
  if (method == "gower") {
    span <- apply(x, 2L, function(v) diff(range(v)))
    return(list(type = "linear", center = mu, W = diag(1 / (span * p), p)))
  }
  xs <- sweep(sweep(x, 2L, mu), 2L, sdx, "/")
  if (method == "euclidean") {
    w <- diag(p)
  } else if (method == "msnPP") {
    if (!requireNamespace("ccaPP", quietly = TRUE)) {
      stop("Install 'ccaPP' for method = 'msnPP'.", call. = FALSE)
    }
    robust <- function(m) apply(m, 2L, function(v) {
      r <- ccaPP::fastMAD(v)
      if (r$MAD == 0) c(mean(v), stats::sd(v)) else c(r$center, r$MAD)
    })
    rx <- robust(x)
    ry <- robust(y)
    mu <- rx[1L, ]
    sdx <- rx[2L, ]
    cc <- ccaPP::ccaGrid(sweep(sweep(x, 2L, mu), 2L, sdx, "/"),
                         sweep(sweep(y, 2L, ry[1L, ]), 2L, ry[2L, ], "/"),
                         k = min(p, ncol(y)), method = "spearman",
                         fallback = TRUE)
    nv <- if (is.null(n_vec)) {
      .is_n_canonical(cc$cor, nrow(x), p, ncol(y), p_val)
    } else min(n_vec, length(cc$cor))
    i <- seq_len(nv)
    w <- as.matrix(cc$A)[, i, drop = FALSE] %*% diag(cc$cor[i], nv)
  } else if (method == "gnn") {
    # Canonical correspondence analysis. Treeless plots carry no composition,
    # so they do not shape the axes but are still placed on them as neighbors.
    has <- rowSums(y) > 0
    yy <- y[has, colSums(y[has, , drop = FALSE]) > 0, drop = FALSE]
    pr <- yy / sum(yy)
    r <- rowSums(pr)
    e <- outer(r, colSums(pr))
    qbar <- (pr - e) / sqrt(e)
    xh <- xs[has, , drop = FALSE]
    xw <- sweep(xh, 2L, colSums(xh * r)) * sqrt(r)
    w0 <- .is_sym_power(crossprod(xw) + diag(ridge, p), -0.5)
    s <- svd(w0 %*% crossprod(xw, qbar))
    nv <- sum(s$d^2 > 1e-10)
    if (!nv) {
      stop("Method 'gnn' needs species composition that varies among plots.",
           call. = FALSE)
    }
    if (!is.null(n_vec)) nv <- min(nv, n_vec)
    i <- seq_len(nv)
    w <- w0 %*% s$u[, i, drop = FALSE] %*%
      diag(s$d[i] / sqrt(sum(s$d^2)), nv)
  } else {
    w <- .is_sym_power(stats::cov(xs) + diag(ridge, p), -0.5)
    if (method == "ica") {
      # At full rank FastICA rotates whitened data, and rotations keep
      # distances: the independent components need not be computed. FastICA
      # whitens with n, not n - 1.
      w <- w * sqrt(nrow(x) / (nrow(x) - 1))
    }
    if (method %in% c("msn", "msn2")) {
      ys <- scale(y)
      cxy <- stats::cov(xs, ys)
      cyy <- stats::cov(ys) + diag(ridge, ncol(y))
      s <- svd(w %*% cxy %*% .is_sym_power(cyy, -0.5))
      rho <- pmin(s$d, 1)
      nv <- if (is.null(n_vec)) {
        .is_n_canonical(rho, nrow(x), p, ncol(y), p_val)
      } else min(n_vec, length(rho))
      i <- seq_len(nv)
      w <- w %*% s$u[, i, drop = FALSE] %*%
        diag(.is_canonical_weights(rho[i], method), nv)
    }
  }
  list(type = "linear", center = mu, W = w / sdx)
}

.is_fit_forests <- function(x, y, rf_args, classes = FALSE) {
  if (!requireNamespace("randomForest", quietly = TRUE)) {
    stop("Install 'randomForest'.", call. = FALSE)
  }
  args <- utils::modifyList(list(ntree = 60L, nodesize = 5L, maxnodes = 16L),
                            rf_args)
  lapply(seq_len(ncol(y)), function(j) {
    v <- y[, j]
    if (classes) {
      # yaImpute's rfMode = "buildClasses": classify into equal-width bins.
      b <- pretty(v, n = min(20, grDevices::nclass.Sturges(v)), min.n = 1)
      v <- factor(floor(v / diff(b)[1L]))
    }
    # Presence or class attributes are regressed on purpose.
    withCallingHandlers(
      do.call(randomForest::randomForest, c(list(x = x, y = v), args)),
      warning = function(w) {
        if (grepl("five or fewer unique values", conditionMessage(w))) {
          invokeRestart("muffleWarning")
        }
      })
  })
}

# Random-forest proximity turned into coordinates.
#
# With H the one-hot matrix of terminal nodes (one column per leaf of every
# tree), 1 - proximity is half the squared distance between rows of H. The
# principal axes of H are linear in H, so each coordinate of a new observation
# is a sum over trees of one number per leaf: itself a regression forest with
# relabelled leaves. That is what makes RF-kNN deployable in Earth Engine.
.is_encode_rf <- function(x, y, rf_args, dims, classes) {
  forests <- .is_fit_forests(x, y, rf_args, classes)
  nodes <- lapply(forests, function(f) {
    attr(stats::predict(f, x, nodes = TRUE), "nodes")
  })
  n <- nrow(x)
  total <- sum(vapply(nodes, ncol, 1L))
  g <- matrix(0, n, n)
  for (nd in nodes) for (t in seq_len(ncol(nd))) {
    for (i in split(seq_len(n), nd[, t])) g[i, i] <- g[i, i] + 1
  }
  g <- g / total
  gc <- sweep(sweep(g, 1L, rowMeans(g)), 2L, colMeans(g)) + mean(g)
  e <- eigen(gc, symmetric = TRUE)
  d <- min(dims, sum(e$values > 1e-8 * e$values[1L]))
  # Leaf score = sum of U / sqrt(lambda) over the references in that leaf.
  u <- sweep(e$vectors[, seq_len(d), drop = FALSE], 2L,
             sqrt(e$values[seq_len(d)]), "/")
  leaves <- lapply(nodes, function(nd) lapply(seq_len(ncol(nd)), function(t) {
    # Mean over trees (what decisionTreeEnsemble returns) must equal z.
    rowsum(u, nd[, t])
  }))
  list(type = "rf", forests = forests, leaves = leaves, d = d,
       captured = sum(e$values[seq_len(d)]) / sum(e$values[e$values > 0]),
       proximity = g)
}

.is_encode_pmm <- function(x, y, rf_args) {
  forests <- .is_fit_forests(x, y, rf_args)
  sdy <- apply(y, 2L, stats::sd)
  # Out-of-bag predictions: references are placed as if they were new. A
  # reference that was in every bootstrap sample has none.
  oob <- vapply(forests, function(f) {
    v <- as.numeric(f$predicted)
    v[!is.finite(v)] <- stats::predict(f, x)[!is.finite(v)]
    v
  }, numeric(nrow(x)))
  list(type = "pmm", forests = forests, scale = sdy,
       zref = sweep(oob, 2L, sdy, "/"))
}

.is_fit_nets <- function(xs, ys, a) {
  p <- ncol(xs)
  q <- ncol(ys)
  h <- a$size
  b1 <- a1 <- NULL
  a2 <- NULL
  b2 <- numeric(q)
  for (m in seq_len(a$ensemble)) {
    net <- nnet::nnet(xs, ys, size = h, linout = TRUE, decay = a$decay,
                      maxit = a$maxit, trace = FALSE, MaxNWts = 1e6)
    w1 <- matrix(net$wts[seq_len(h * (p + 1L))], nrow = h, byrow = TRUE)
    w2 <- matrix(net$wts[-seq_len(h * (p + 1L))], nrow = q, byrow = TRUE)
    b1 <- c(b1, w1[, 1L])
    a1 <- rbind(a1, w1[, -1L, drop = FALSE])
    b2 <- b2 + w2[, 1L] / a$ensemble
    a2 <- cbind(a2, w2[, -1L, drop = FALSE] / a$ensemble)
  }
  # An averaged ensemble is one wider network.
  list(a1 = a1, b1 = b1, a2 = a2, b2 = b2)
}

.is_net_predict <- function(net, xs) {
  h <- stats::plogis(sweep(tcrossprod(xs, net$a1), 2L, net$b1, "+"))
  sweep(tcrossprod(h, net$a2), 2L, net$b2, "+")
}

.is_encode_nn <- function(x, y, nn_args) {
  if (!requireNamespace("nnet", quietly = TRUE)) {
    stop("Install 'nnet'.", call. = FALSE)
  }
  a <- utils::modifyList(
    list(size = 6L, decay = 1, maxit = 200L, ensemble = 5L, folds = 5L), nn_args)
  mu <- colMeans(x)
  sdx <- apply(x, 2L, stats::sd)
  xs <- sweep(sweep(x, 2L, mu), 2L, sdx, "/")
  ys <- scale(y)
  net <- .is_fit_nets(xs, ys, a)
  # References are encoded out of fold, so they sit where new data would.
  fold <- base::sample(rep_len(seq_len(a$folds), nrow(x)))
  zref <- matrix(0, nrow(x), ncol(y))
  for (f in seq_len(a$folds)) {
    te <- fold == f
    sub <- .is_fit_nets(xs[!te, , drop = FALSE], ys[!te, , drop = FALSE], a)
    zref[te, ] <- .is_net_predict(sub, xs[te, , drop = FALSE])
  }
  net$b1 <- net$b1 - as.numeric(net$a1 %*% (mu / sdx))
  net$a1 <- sweep(net$a1, 2L, sdx, "/")
  c(list(type = "nn", zref = zref), net)
}

.is_encode <- function(enc, x) {
  switch(enc$type,
    random = matrix(stats::runif(nrow(x)), ncol = 1L),
    linear = sweep(x, 2L, enc$center) %*% enc$W,
    nn = .is_net_predict(enc, x),
    pmm = {
      z <- vapply(enc$forests, function(f) as.numeric(stats::predict(f, x)),
                  numeric(nrow(x)))
      sweep(matrix(z, nrow = nrow(x)), 2L, enc$scale, "/")
    },
    rf = {
      z <- matrix(0, nrow(x), enc$d)
      nt <- 0L
      for (j in seq_along(enc$forests)) {
        nd <- attr(stats::predict(enc$forests[[j]], x, nodes = TRUE), "nodes")
        nd <- matrix(nd, nrow = nrow(x))
        for (t in seq_len(ncol(nd))) {
          lv <- enc$leaves[[j]][[t]]
          add <- lv[match(nd[, t], as.integer(rownames(lv))), , drop = FALSE]
          # A leaf without references shares nothing with any of them.
          add[is.na(add)] <- 0
          z <- z + add
        }
        nt <- nt + ncol(nd)
      }
      unname(z / nt)
    }
  )
}
