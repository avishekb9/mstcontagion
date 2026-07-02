test_that("mst_connectedness returns DY12 and BK18 tables with the right shape", {
  set.seed(21)
  n <- 400; nassets <- 5
  ret <- matrix(rnorm(n * nassets, sd = 0.01), ncol = nassets,
                dimnames = list(NULL, paste0("A", 1:nassets)))
  # inject a lead-lag coupling so the VAR isn't degenerate
  ret[2:n, 2] <- 0.3 * ret[1:(n - 1), 1] + 0.7 * ret[2:n, 2]

  out <- mst_connectedness(ret, p = 2, h = 20)
  expect_true(is.data.frame(out$dy12))
  expect_equal(nrow(out$dy12), nassets)
  expect_true(all(c("asset", "to", "from", "net") %in% names(out$dy12)))

  expect_true(is.data.frame(out$bk18))
  expect_equal(nrow(out$bk18), nassets)
  expect_true(all(c("net_short", "net_medium", "net_long") %in% names(out$bk18)))
})
