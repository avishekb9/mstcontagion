test_that("mst_embed_lags column-binds the right lags", {
  v <- 1:10
  m <- mst_embed_lags(v, 3)
  expect_equal(dim(m), c(8L, 3L))
  expect_equal(m[1, ], c(3, 2, 1))
  expect_equal(m[8, ], c(10, 9, 8))
})

test_that("mst_iaaft preserves the exact marginal distribution", {
  set.seed(1)
  x <- rnorm(200)
  s <- mst_iaaft(x, n_iter = 50)
  expect_equal(sort(s), sort(x))
  expect_equal(length(s), length(x))
})

test_that("mst_transfer_entropy recovers a known directed coupling", {
  # y_t = 0.8 * x_{t-1} + noise; x is independent noise. TE(x->y) should be
  # clearly positive and much larger than TE(y->x), which should be near zero.
  set.seed(42)
  n <- 3000
  x <- rnorm(n)
  y <- numeric(n); y[1] <- rnorm(1)
  for (t in 2:n) y[t] <- 0.8 * x[t - 1] + 0.1 * rnorm(1)
  te_fwd <- mst_transfer_entropy(x, y, k = 4, lag = 1)
  te_bwd <- mst_transfer_entropy(y, x, k = 4, lag = 1)
  expect_gt(te_fwd, 0.3)
  expect_lt(te_bwd, 0.05)
  expect_gt(te_fwd, te_bwd)
})

test_that("mst_ksg_cmi is non-negative for independent series (up to estimator noise)", {
  set.seed(7)
  n <- 800
  x <- rnorm(n); y <- rnorm(n); z <- rnorm(n)
  val <- mst_ksg_cmi(x, y, z, k = 4)
  expect_gt(val, -0.05)  # KSG estimator can be slightly negative under independence; must not be large
})

test_that("mst_surrogate_test returns a valid p-value and consistent structure", {
  set.seed(11)
  n <- 400
  x <- rnorm(n)
  y <- numeric(n); y[1] <- rnorm(1)
  for (t in 2:n) y[t] <- 0.7 * x[t - 1] + 0.1 * rnorm(1)
  res <- mst_surrogate_test(x, y, k = 4, lag = 1, B = 49, seed = 5)
  expect_true(all(c("te", "surr_mean", "surr_sd", "z", "p") %in% names(res)))
  expect_true(res$p >= 1 / 50 && res$p <= 1)
  expect_gt(res$z, 0)
})
