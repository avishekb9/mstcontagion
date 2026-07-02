test_that("mst_gauss_hmm converges and identifies a high-stress state", {
  set.seed(4)
  n <- 1000
  state <- rep(1, n)
  state[300:500] <- 2; state[800:850] <- 2
  x <- ifelse(state == 1, rnorm(n, 0, 1), rnorm(n, 2, 1.5))
  fit <- mst_gauss_hmm(x, iters = 100)
  expect_true(all(c("mu", "sg", "A", "gamma", "loglik", "iters") %in% names(fit)))
  expect_equal(nrow(fit$gamma), n)
  hi <- which.max(fit$mu)
  expect_gt(mean(fit$gamma[300:500, hi]), 0.5)
})

test_that("mst_regime_dating runs on the bundled panel and returns a sane crisis share", {
  skip_on_cran()
  data(returns_prices, package = "mstcontagion")
  dates <- as.Date(returns_prices$date, format = "%d-%m-%Y")
  ret <- as.matrix(returns_prices[, -1])
  storage.mode(ret) <- "double"
  out <- mst_regime_dating(ret, dates)
  expect_true(is.data.frame(out$regimes))
  share <- mean(out$regimes$crisis)
  expect_gt(share, 0.05)
  expect_lt(share, 0.60)
})
