#' Run the full directed-contagion pipeline on a return panel
#'
#' Convenience wrapper that chains regime dating, wavelet decomposition, the
#' regime-conditioned directed transfer-entropy network, the linear
#' connectedness cross-check, and (optionally) the non-synchronous-trading
#' robustness check, mirroring the analysis in Parida, Bhandari and Sahu
#' (2026). For full control over any one step (custom episode capping,
#' per-scale looping, alternative pair sets for the robustness check) call the
#' underlying functions directly: [mst_regime_dating()],
#' [mst_wavelet_panel()], [mst_regime_network()], [mst_connectedness()],
#' [mst_weekly_robustness()].
#' @param returns numeric matrix, assets as columns, raw daily log returns
#' @param dates a `Date` vector, one per row of `returns`
#' @param scale character, the wavelet scale for the regime-conditioned
#'   network (default `"D1"`)
#' @param nmax integer, day budget per regime passed to [mst_cap_episodes()]
#'   (default 800)
#' @param B integer number of surrogates for both the network and the
#'   robustness check (default 1000)
#' @param robustness_pairs an optional list of length-2 character vectors for
#'   [mst_weekly_robustness()]; if `NULL` (default), the robustness check is
#'   skipped
#' @param cores integer number of parallel cores (default 1)
#' @param seed optional integer random seed
#' @return a list with elements `regime` (from [mst_regime_dating()]),
#'   `network` (from [mst_regime_network()], crisis regime only), `linear`
#'   (from [mst_connectedness()]), and `robustness` (from
#'   [mst_weekly_robustness()], or `NULL` if `robustness_pairs` was not
#'   supplied)
#' @export
mst_run_pipeline <- function(returns, dates, scale = c("D1", "D2", "D3", "D4"),
                              nmax = 800L, B = 1000L, robustness_pairs = NULL,
                              cores = 1L, seed = NULL) {
  scale <- match.arg(scale)
  returns <- as.matrix(returns)
  w <- apply(returns, 2, function(x) {
    q <- stats::quantile(x, c(.001, .999)); pmin(pmax(x, q[1]), q[2])
  })
  colnames(w) <- colnames(returns)

  regime <- mst_regime_dating(w, dates)
  crisis_dates <- regime$regimes$date[regime$regimes$crisis]

  detail <- mst_wavelet_panel(w, scale, winsorise = FALSE)
  eps <- mst_cap_episodes(mst_episodes(dates, crisis_dates), nmax)
  network <- mst_regime_network(detail, eps, B = B, cores = cores, seed = seed)

  linear <- mst_connectedness(w)

  robustness <- if (is.null(robustness_pairs)) NULL else
    mst_weekly_robustness(w, dates, crisis_dates, robustness_pairs, B = B, cores = cores, seed = seed)

  list(regime = regime, network = network, linear = linear, robustness = robustness)
}
