# Fire damage classes ----------------------------------------------------------
# The eight visual classes and their looks follow SilvaLiDAR Air (C. A. Silva).

.is_hash <- function(i, salt) {
  v <- sin(i * 12.9898 + salt * 78.233) * 43758.5453
  v - floor(v)
}

.is_mix <- function(a, b, q) {
  q <- pmin(pmax(rep_len(q, length(a)), 0), 1)
  m <- grDevices::col2rgb(a) * rep(1 - q, each = 3L) +
    grDevices::col2rgb(b)[, rep_len(seq_along(b), length(a)), drop = FALSE] *
      rep(q, each = 3L)
  grDevices::rgb(t(m), maxColorValue = 255)
}

.is_fire_class <- function(v) {
  k <- suppressWarnings(as.integer(sub("^[Ff]", "", as.character(v))))
  if (any(is.na(k) & !is.na(v)) || any(!k %in% c(NA, 0:8))) {
    stop("'fire_class' must be 1-8 or F1-F8; 0 or NA for unburned trees.",
         call. = FALSE)
  }
  ifelse(is.na(k), 0L, k)
}

# Resolve damage into drawable pieces: one row per tree, plus one for every top
# that snapped. A piece spans the heights from-to, hinges at `from`, and shows
# foliage above `low`.
.is_pieces <- function(t, leaf) {
  n <- nrow(t)
  id <- seq_len(n)
  k <- if (is.null(t[["fire_class"]])) integer(n) else .is_fire_class(t$fire_class)
  gone <- if (is.null(t[["status"]])) logical(n) else {
    t$status %in% c("dead", "snag", "down")
  }
  h <- function(salt) .is_hash(id, salt)
  t$fire <- k
  t$from <- numeric(n)
  t$to <- pmin(t$ht, t$broken_ht)
  # Break height as a share of the height, unless it was measured.
  q <- ifelse(k == 5L, 0.12 + 0.50 * h(761),
              ifelse(k == 6L, 0.298 + 0.34 * h(881), 0.48 + 0.38 * h(2437)))
  snap <- k %in% 5:7
  t$to <- ifelse(snap & t$broken_ht >= t$ht, q * t$ht, t$to)
  t$lean[k == 8L & t$lean == 0] <- 90
  fell <- k %in% 5:8 & is.na(t$azimuth)
  t$azimuth[fell] <- 360 * h(4441)[fell]
  t$azimuth[is.na(t$azimuth)] <- 0
  # Share of the crown lost from below, and its colour.
  scorch <- if (is.null(t[["crown_scorch"]])) rep(NA_real_, n) else t$crown_scorch
  if (any(scorch < 0 | scorch > 1, na.rm = TRUE)) {
    stop("'crown_scorch' must be a share from 0 to 1.", call. = FALSE)
  }
  s3 <- pmax(ifelse(is.na(scorch), 0.5, scorch), 0.1)
  keep <- ifelse(k == 2L, 0.82 + 0.14 * h(1693), ifelse(k == 3L, 1 - 0.45 * s3,
                 ifelse(k == 5L, 0.28 + 0.42 * h(823), 0.30 + 0.46 * h(941))))
  s <- ifelse(k == 2L, 0.48, ifelse(k == 3L, pmax(0.25, s3), 1))
  front <- pmin(pmax(0.03 + 0.70 * (1 - keep) + 0.22 * s, 0), 0.95)
  burnt <- k %in% c(2L, 3L, 5L, 8L)
  t$low <- ifelse(burnt, front, 0)
  brown <- .is_mix(.is_mix(leaf, "#604e28", pmin(0.18 + 0.42 * s + 0.20 * front, 0.72)),
                   "#302a24", 0.6 * pmax((s - 0.62) / 0.38, 0))
  t$leaf <- ifelse(burnt, brown, leaf)
  t$bark <- ifelse(k >= 2L, "#201b18", ifelse(gone, "#8d8983", "#6b5442"))
  t$twig <- ifelse(k == 4L, "#302a24", ifelse(gone, "#8d8983", t$leaf))
  t$foliage <- !gone & !k %in% c(4L, 6L, 7L)
  t$bare <- (gone & k < 2L) | k == 4L
  t$tree <- id
  up <- t[snap, , drop = FALSE]
  if (nrow(up)) {
    # The top hinges over at the break and stops at the ground.
    up$from <- up$to
    up$to <- up$ht
    tilt <- ifelse(up$fire == 5L, 84 + 24 * 0.457, 100)
    len <- pmax(up$to - up$from, 0.01)
    rest <- acos(pmin(pmax((0.10 - up$from) / len, -1), 1)) * 180 / pi
    up$lean <- pmin(tilt, rest)
    up$drop <- 0
    t$foliage[snap] <- FALSE
    t <- rbind(t, up)
  }
  t
}
