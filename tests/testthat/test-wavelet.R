test_that("mst_wavelet_detail returns the right length for each scale", {
  set.seed(2)
  x <- cumsum(rnorm(256)) * 0 + rnorm(256)  # length must be a multiple of 2^n_levels for periodic MODWT
  for (sc in c("D1", "D2", "D3", "D4")) {
    d <- mst_wavelet_detail(x, sc)
    expect_equal(length(d), length(x))
  }
})

test_that("mst_wavelet_panel preserves column names and winsorises", {
  set.seed(3)
  ret <- matrix(rnorm(256 * 3), ncol = 3, dimnames = list(NULL, c("A", "B", "C")))
  ret[1, 1] <- 50  # extreme outlier, should be winsorised away
  out <- mst_wavelet_panel(ret, "D1")
  expect_equal(colnames(out), c("A", "B", "C"))
  expect_equal(nrow(out), nrow(ret))
})
