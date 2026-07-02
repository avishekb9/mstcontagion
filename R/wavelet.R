#' Maximal-overlap discrete wavelet detail coefficients
#'
#' Extracts the detail (band-pass) coefficients of one wavelet scale from a
#' return series via the maximal-overlap discrete wavelet transform (MODWT,
#' Percival and Walden, 2000), using a periodic boundary. `D1` isolates
#' variation on a 2-4 trading-day cycle, through `D4` at roughly 16-32 days.
#' @param x numeric vector, a single asset's return series
#' @param scale character, one of `"D1"`, `"D2"`, `"D3"`, `"D4"`
#' @param wf character, wavelet filter name passed to [waveslim::modwt()]
#'   (default `"la8"`, the least-asymmetric 8-tap filter used throughout the
#'   paper)
#' @param n_levels integer, number of decomposition levels (default 4)
#' @return a numeric vector of detail coefficients, the same length as `x`
#' @export
mst_wavelet_detail <- function(x, scale = c("D1", "D2", "D3", "D4"), wf = "la8", n_levels = 4L) {
  scale <- match.arg(scale)
  waveslim::modwt(x, wf, n_levels, "periodic")[[tolower(scale)]]
}

#' Wavelet detail coefficients for every asset in a return panel
#'
#' Applies [mst_wavelet_detail()] column-wise to a return matrix.
#' @param returns numeric matrix, assets as columns
#' @param scale character, one of `"D1"`, `"D2"`, `"D3"`, `"D4"`
#' @param wf character, wavelet filter name (default `"la8"`)
#' @param n_levels integer, number of decomposition levels (default 4)
#' @param winsorise logical, winsorise each column at the 0.1%/99.9%
#'   quantiles before decomposition (default `TRUE`, matching the paper)
#' @return a numeric matrix the same shape as `returns`, one column of detail
#'   coefficients per asset
#' @export
mst_wavelet_panel <- function(returns, scale = c("D1", "D2", "D3", "D4"), wf = "la8",
                               n_levels = 4L, winsorise = TRUE) {
  scale <- match.arg(scale)
  returns <- as.matrix(returns)
  if (winsorise) {
    returns <- apply(returns, 2, function(x) {
      q <- stats::quantile(x, c(.001, .999))
      pmin(pmax(x, q[1]), q[2])
    })
  }
  out <- apply(returns, 2, function(x) mst_wavelet_detail(x, scale, wf, n_levels))
  colnames(out) <- colnames(returns)
  out
}
