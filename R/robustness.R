#' Aggregate a contiguous daily episode into non-overlapping weekly blocks
#'
#' Sums log returns within each non-overlapping 5-trading-day block (log
#' returns are additive), dropping a final partial block of fewer than 5
#' days.
#' @param returns numeric matrix, assets as columns, full-sample daily
#'   returns (typically already winsorised)
#' @param episode_ix integer vector, row indices of one contiguous episode
#' @return an assets-by-weeks numeric matrix, or `NULL` if the episode is
#'   shorter than one week
#' @export
mst_weekly_aggregate <- function(returns, episode_ix) {
  n <- length(episode_ix); nb <- n %/% 5L
  if (nb < 1L) return(NULL)
  keep <- episode_ix[seq_len(nb * 5L)]
  idx_mat <- matrix(keep, ncol = 5L, byrow = TRUE)
  out <- apply(idx_mat, 1, function(rows) colSums(returns[rows, , drop = FALSE]))
  rownames(out) <- colnames(returns)
  out
}

#' Non-synchronous-trading (timezone) robustness check
#'
#' Directed transfer entropy is estimated at daily, lag-one resolution, which
#' cannot on its own separate genuine information transmission from the
#' mechanical effect of non-overlapping trading hours (e.g. Tokyo closing
#' before New York opens). This re-tests a set of directed pairs on
#' non-overlapping weekly return aggregates, where the one-day settlement
#' offset is a small fraction of the horizon, using the same estimator and
#' surrogate design as [mst_regime_network()] applied to a small,
#' investigator-chosen set of pairs rather than the full network (weekly
#' aggregation makes the full N-by-N cube impractical at adequate surrogate
#' counts).
#' @param returns numeric matrix, assets as columns, full-sample daily
#'   returns (typically already winsorised)
#' @param dates a `Date` vector, one per row of `returns`
#' @param regime_dates a `Date` vector, the subset of `dates` defining the
#'   regime to test (e.g. crisis-regime dates from [mst_regime_dating()])
#' @param pairs a list of length-2 character vectors `c(source, destination)`
#'   naming columns of `returns`
#' @param k integer neighbour order (default 4)
#' @param lag integer embedding lag (default 1)
#' @param B integer number of surrogates (default 999)
#' @param cores integer number of parallel cores (default 1)
#' @param seed optional integer random seed
#' @return a data frame with one row per pair: `src`, `dst`, `n_weeks`,
#'   `te_obs`, `surr_mean`, `surr_sd`, `z`, `p`, and `q` (Benjamini-Hochberg
#'   across the tested pairs)
#' @export
mst_weekly_robustness <- function(returns, dates, regime_dates, pairs, k = 4L, lag = 1L, B = 999L, cores = 1L, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  eps <- mst_episodes(dates, regime_dates)
  wk_eps <- Filter(Negate(is.null), lapply(eps, function(ix) mst_weekly_aggregate(returns, ix)))

  te_pooled_pair <- function(wk_list, src_nm, dst_nm) {
    Xt1 <- Spast <- Dpast <- list()
    for (e in seq_along(wk_list)) {
      M <- wk_list[[e]]; se <- M[src_nm, ]; de <- M[dst_nm, ]
      n <- length(de); if (n <= lag + 2) next
      Dp <- mst_embed_lags(de, lag); Sp <- mst_embed_lags(se, lag); m <- nrow(Dp)
      Dpast[[e]] <- Dp[-m, , drop = FALSE]; Spast[[e]] <- Sp[-m, , drop = FALSE]; Xt1[[e]] <- de[(lag + 1):n]
    }
    list(te = mst_ksg_cmi(unlist(Xt1), do.call(rbind, Spast), do.call(rbind, Dpast), k),
         n_weeks = sum(vapply(Xt1, length, integer(1))))
  }

  rows <- lapply(pairs, function(pr) {
    src <- pr[1]; dst <- pr[2]
    obs <- te_pooled_pair(wk_eps, src, dst)
    surr_te <- unlist(parallel::mclapply(seq_len(B), function(b) {
      surr_eps <- lapply(wk_eps, function(M) { M2 <- M; M2[src, ] <- mst_iaaft(M[src, ]); M2 })
      te_pooled_pair(surr_eps, src, dst)$te
    }, mc.cores = cores))
    p_val <- (1 + sum(surr_te >= obs$te)) / (1 + B)
    z <- (obs$te - mean(surr_te)) / stats::sd(surr_te)
    data.frame(src = src, dst = dst, n_weeks = obs$n_weeks, te_obs = obs$te,
               surr_mean = mean(surr_te), surr_sd = stats::sd(surr_te), z = z, p = p_val)
  })
  out <- do.call(rbind, rows)
  out$q <- stats::p.adjust(out$p, "BH")
  out
}
