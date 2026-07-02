#' Split a date selection into contiguous episodes
#'
#' @param dates a `Date` vector, the full series' dates in order
#' @param sel_dates a `Date` vector, the subset of `dates` to select (e.g.
#'   crisis-regime dates)
#' @return a list of integer index vectors into `dates`, one per contiguous run
#' @export
mst_episodes <- function(dates, sel_dates) {
  ix <- which(dates %in% sel_dates); if (!length(ix)) return(list())
  g <- cumsum(c(1, diff(ix) != 1)); split(ix, g)
}

#' Cap a list of episodes at a total-day budget
#'
#' Keeps whole episodes, largest first, until the cumulative length would
#' exceed `budget` (always keeping at least the first, largest episode). Used
#' to bound the regime-conditioned network estimate to a tractable sample
#' size while preserving embedding integrity (no episode is split).
#' @param eps a list of integer index vectors, as returned by [mst_episodes()]
#' @param budget integer, the maximum total number of days to keep
#' @return a list of integer index vectors, a subset of `eps`
#' @export
mst_cap_episodes <- function(eps, budget) {
  eps <- eps[order(-sapply(eps, length))]; keep <- list(); tot <- 0
  for (e in eps) {
    if (tot + length(e) <= budget || !length(keep)) { keep[[length(keep) + 1]] <- e; tot <- tot + length(e) }
  }
  keep
}

#' Regime-conditioned directed transfer-entropy network
#'
#' The paper's central estimand: a directed, surrogate-tested transfer-entropy
#' network pooled over every day in a set of episodes (typically one regime,
#' crisis or tranquil), at one wavelet scale. Detail coefficients are
#' z-scored within each episode (volatility-invariant); the lag-embedding is
#' built within each episode and the resulting tuples are stacked across
#' episodes for the k-NN estimator (valid, since tuples are exchangeable
#' points and no tuple spans an episode gap). IAAFT surrogates are drawn per
#' source-episode, preserving each episode's own spectrum, then re-embedded
#' and stacked identically to the observed network.
#' @param detail numeric matrix of wavelet detail coefficients (one column
#'   per asset, e.g. from [mst_wavelet_panel()]), full sample length
#' @param episodes a list of integer index vectors into `detail`'s rows, as
#'   returned by [mst_episodes()] or [mst_cap_episodes()]
#' @param k integer neighbour order for the KSG estimator (default 4)
#' @param lag integer embedding lag (default 1)
#' @param B integer number of surrogates (default 1000)
#' @param cores integer number of parallel cores (default 1)
#' @param seed optional integer random seed
#' @return a list with elements `te_obs` (assets x assets observed
#'   transfer-entropy matrix), `edge_p` (assets x assets uncorrected
#'   edge-level p-values), `net_obs` (named vector of net directional
#'   strength per asset), `node_p` and `node_q` (raw and Benjamini-Hochberg
#'   node-level p-values against the surrogate null of net strength)
#' @export
mst_regime_network <- function(detail, episodes, k = 4L, lag = 1L, B = 1000L, cores = 1L, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  nm <- colnames(detail); N <- ncol(detail)
  Z <- lapply(episodes, function(ix) { M <- scale(detail[ix, , drop = FALSE]); colnames(M) <- nm; M })
  cols <- lapply(seq_len(N), function(i) lapply(Z, function(M) M[, i]))

  te_pooled <- function(src_eps, dst_eps) {
    Xt1 <- Spast <- Dpast <- list()
    for (e in seq_along(dst_eps)) {
      de <- dst_eps[[e]]; se <- src_eps[[e]]; n <- length(de); if (n <= lag + 2) next
      Dp <- mst_embed_lags(de, lag); Sp <- mst_embed_lags(se, lag); m <- nrow(Dp)
      Dpast[[e]] <- Dp[-m, , drop = FALSE]; Spast[[e]] <- Sp[-m, , drop = FALSE]; Xt1[[e]] <- de[(lag + 1):n]
    }
    mst_ksg_cmi(unlist(Xt1), do.call(rbind, Spast), do.call(rbind, Dpast), k)
  }
  ord <- expand.grid(src = 1:N, dst = 1:N); ord <- ord[ord$src != ord$dst, ]; P <- nrow(ord)
  node_net <- function(M) { M <- pmax(M, 0); rowSums(M) - colSums(M) }

  te_mat <- function(srccols) {
    v <- unlist(parallel::mclapply(seq_len(P), function(r) te_pooled(srccols[[ord$src[r]]], cols[[ord$dst[r]]]), mc.cores = cores))
    M <- matrix(0, N, N, dimnames = list(nm, nm)); M[cbind(ord$src, ord$dst)] <- v; M
  }
  te_obs <- te_mat(cols); net_obs <- node_net(te_obs)

  surr <- parallel::mclapply(seq_len(N), function(i) lapply(seq_len(B), function(b) lapply(cols[[i]], mst_iaaft)), mc.cores = cores)
  net_null <- matrix(0, N, B); edge_ge <- matrix(0L, N, N)
  for (b in seq_len(B)) {
    srcb <- lapply(seq_len(N), function(i) surr[[i]][[b]])
    Mb <- te_mat(srcb); edge_ge <- edge_ge + (Mb >= te_obs); net_null[, b] <- node_net(Mb)
  }
  edge_p <- (1 + edge_ge) / (1 + B); diag(edge_p) <- NA
  node_p <- sapply(seq_len(N), function(i) (1 + sum(abs(net_null[i, ]) >= abs(net_obs[i]))) / (1 + B))

  list(te_obs = te_obs, edge_p = edge_p, net_obs = net_obs,
       net_null_mean = rowMeans(net_null), net_null_sd = apply(net_null, 1, stats::sd),
       node_p = node_p, node_q = stats::p.adjust(node_p, "BH"), assets = nm)
}
