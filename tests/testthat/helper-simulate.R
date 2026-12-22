# Simulated plots with a known link between structure and predictors.
simulate_treelists <- function(n = 150, p_noise = 3, seed = 1) {
  set.seed(seed)
  site <- runif(n); pine <- runif(n)
  dens <- round(runif(n, 5, 45)); id <- sprintf("P%03d", seq_len(n))
  trees <- do.call(rbind, lapply(seq_len(n), function(i) {
    dbh <- 5 + rweibull(dens[i], 2.2, 8 + 25 * site[i])
    data.frame(plot_id = id[i], dbh = dbh, ht = 1.3 + 30 * (1 - exp(-0.035 * dbh)),
               species = ifelse(runif(dens[i]) < pine[i], "PIPA2", 
                                sample(c("QULA2", "PIEL"), dens[i], TRUE)), tph = 1 / 0.04)
  }))
  x <- data.frame(ref_id = id, h = 25 * site + rnorm(n), cov = dens / 45 + rnorm(n, 0, .08),
                  red = pine + rnorm(n, 0, .12))
  for (j in seq_len(p_noise)) x[[paste0("n", j)]] <- rnorm(n)
  list(x = x, trees = trees)
}
# Plant lists: 150 quadrats, presence driven by canopy cover and distance to water.
quadrats <- function(n = 150, seed = 11) {
  set.seed(seed); site <- sprintf("S%03d", seq_len(n)); cover <- runif(n); water <- runif(n)
  p <- cbind(palmetto = plogis(5 * (cover - .5)), wiregrass = plogis(-8 * (cover - .4)), fern = plogis(-10 * (water - .25)), orchid = .08 * cover)
  y <- matrix(rbinom(length(p), 1, p), n, dimnames = list(site, colnames(p))); hours <- sample(20:60, n, TRUE); w <- which(y == 1, arr.ind = TRUE)
  list(x = data.frame(site_id = site, ndvi = cover + rnorm(n, 0, .05), wet = water + rnorm(n, 0, .05), noise = rnorm(n)), y = y,
       seen = data.frame(site_id = site[w[, 1]], species = colnames(y)[w[, 2]], photo = "q.jpg"),
       sites = data.frame(site_id = site, richness = rowSums(y), y, per_hour = rowSums(y) / hours))
}
