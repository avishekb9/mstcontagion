test_that("mst_episodes / mst_cap_episodes split and cap contiguous runs correctly", {
  dates <- as.Date("2020-01-01") + 0:19
  sel <- dates[c(2:5, 10:12, 15:19)]
  eps <- mst_episodes(dates, sel)
  expect_equal(length(eps), 3)
  expect_equal(unname(vapply(eps, length, integer(1))), c(4L, 3L, 5L))

  capped <- mst_cap_episodes(eps, budget = 6)
  expect_lte(sum(vapply(capped, length, integer(1))), 9)  # largest-first greedy; first episode always kept
  expect_true(length(capped) >= 1)
})

test_that("mst_regime_network runs end-to-end on a small synthetic panel", {
  set.seed(9)
  n <- 200; nassets <- 4
  detail <- matrix(rnorm(n * nassets), ncol = nassets, dimnames = list(NULL, paste0("A", 1:nassets)))
  # inject a directed coupling A1 -> A2
  detail[2:n, 2] <- 0.6 * detail[1:(n - 1), 1] + 0.3 * detail[2:n, 2]
  eps <- list(1:n)
  out <- mst_regime_network(detail, eps, k = 4, lag = 1, B = 19, cores = 1, seed = 1)
  expect_equal(dim(out$te_obs), c(nassets, nassets))
  expect_equal(length(out$net_obs), nassets)
  expect_true(all(out$node_q >= 0 & out$node_q <= 1, na.rm = TRUE))
})

test_that("mst_weekly_aggregate sums non-overlapping 5-day blocks and drops the remainder", {
  ret <- matrix(1:24, ncol = 2, dimnames = list(NULL, c("A", "B")))
  out <- mst_weekly_aggregate(ret, 1:12)  # 12 rows -> 2 full weeks, 2 rows dropped
  expect_equal(dim(out), c(2L, 2L))
  expect_equal(as.numeric(out["A", ]), c(sum(1:5), sum(6:10)))
})
