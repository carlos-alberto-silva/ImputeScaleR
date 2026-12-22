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
