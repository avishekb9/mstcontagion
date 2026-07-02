## Low-level KSG/Frenzel-Pompe conditional-mutual-information estimator, all in
## the max (Chebyshev) norm. Ported verbatim from the validated reference
## implementation used to produce every number in Parida, Bhandari and Sahu
## (2026); do not change this file's numerical behaviour without re-validating
## against the closed-form Gaussian MI and a known directed-coupling system.

#' k-th smallest value of each row, without a full sort
#' @param M numeric matrix
#' @param k integer, which order statistic to return per row
#' @return numeric vector of the k-th smallest value in each row
#' @keywords internal
.row_kth <- function(M, k) {
  n <- nrow(M); cur <- M
  for (s in seq_len(k - 1L)) {
    mn <- max.col(-cur, ties.method = "first")
    cur[cbind(seq_len(n), mn)] <- Inf
  }
  cur[cbind(seq_len(n), max.col(-cur, ties.method = "first"))]
}

#' Exact distance to the k-th nearest neighbour under the max norm
#'
#' FNN's k-d-tree is L2-only; since L_inf <= L_2 <= sqrt(d)*L_inf, the true
#' L_inf k-NN are contained in the L2 ball of radius sqrt(d)*eps_inf. Pulls an
#' inflated L2 candidate list, recomputes exact Chebyshev distances, and
#' widens adaptively until every point's candidate list provably covers the
#' true k-NN radius.
#' @param M numeric matrix, points as rows
#' @param k integer neighbour order
#' @return numeric vector of k-NN distances
#' @keywords internal
.maxnorm_knn_dist <- function(M, k) {
  n <- nrow(M); d <- ncol(M)
  ek <- numeric(n); todo <- seq_len(n)
  kq <- min(n - 1L, max(k + 1L, ceiling(k * sqrt(d) * 3) + 5L))
  repeat {
    nn  <- FNN::get.knnx(M, M[todo, , drop = FALSE], k = kq + 1L, algorithm = "kd_tree")
    idx <- nn$nn.index
    cd  <- matrix(0, nrow(idx), kq + 1L)
    for (c in seq_len(d)) { col <- M[, c]; cd <- pmax(cd, abs(matrix(col[idx], nrow(idx), kq + 1L) - col[todo])) }
    cd[idx == todo] <- Inf
    ekt <- .row_kth(cd, k)
    covered <- (sqrt(d) * ekt <= nn$nn.dist[, kq + 1L] + 1e-9) | (kq >= n - 1L)
    ek[todo[covered]] <- ekt[covered]
    todo <- todo[!covered]
    if (!length(todo) || kq >= n - 1L) return(ek)
    kq <- min(n - 1L, kq * 4L)
  }
}

#' Count points with Chebyshev distance strictly less than eps (excluding self)
#' @param v numeric vector (1-d case) or NULL
#' @param eps numeric vector, per-point radius
#' @return integer vector of counts
#' @keywords internal
.count_1d <- function(v, eps) {
  sv <- sort(v)
  hi <- findInterval(v + eps - 1e-12, sv)
  lo <- findInterval(v - eps, sv)
  pmax(hi - lo - 1L, 0L)
}

#' Count neighbours within a per-point radius, multivariate case
#' @param M numeric matrix, points as rows
#' @param eps numeric vector, per-point radius
#' @return integer vector of counts
#' @keywords internal
.count_kd <- function(M, eps) {
  n <- nrow(M); d <- ncol(M)
  cnt <- integer(n); todo <- seq_len(n); kk <- min(n - 1L, 32L)
  repeat {
    nn  <- FNN::get.knnx(M, M[todo, , drop = FALSE], k = kk + 1L, algorithm = "kd_tree")
    idx <- nn$nn.index
    cd  <- matrix(0, nrow(idx), kk + 1L)
    for (c in seq_len(d)) { col <- M[, c]; cd <- pmax(cd, abs(matrix(col[idx], nrow(idx), kk + 1L) - col[todo])) }
    cd[idx == todo] <- Inf
    cnt[todo] <- rowSums(cd < eps[todo])
    covered <- (sqrt(d) * eps[todo]) <= nn$nn.dist[, kk + 1L] + 1e-9
    todo <- todo[!covered]
    if (!length(todo) || kk >= n - 1L) break
    kk <- min(n - 1L, kk * 4L)
  }
  cnt
}

#' @keywords internal
.count_within <- function(M, eps) {
  M <- as.matrix(M)
  if (ncol(M) == 1L) .count_1d(M[, 1], eps) else .count_kd(M, eps)
}

#' KSG/Frenzel-Pompe conditional mutual information, I(X;Y|Z)
#'
#' Kraskov-Stoegbauer-Grassberger nearest-neighbour mutual-information
#' estimator, conditioned following Frenzel and Pompe (2007), all distances in
#' the max (Chebyshev) norm.
#' @param X numeric vector or matrix
#' @param Y numeric vector or matrix
#' @param Z numeric vector or matrix, the conditioning set
#' @param k integer, neighbour order (default 4, as used throughout the paper)
#' @return a single numeric value, the estimated conditional mutual
#'   information in nats
#' @references
#' Kraskov, A., Stoegbauer, H. and Grassberger, P. (2004). Estimating mutual
#' information. *Physical Review E*, 69(6), 066138.
#' \doi{10.1103/PhysRevE.69.066138}
#'
#' Frenzel, S. and Pompe, B. (2007). Partial mutual information for coupling
#' analysis of multivariate time series. *Physical Review Letters*, 99(20),
#' 204101. \doi{10.1103/PhysRevLett.99.204101}
#' @export
mst_ksg_cmi <- function(X, Y, Z, k = 4L) {
  X <- as.matrix(X); Y <- as.matrix(Y); Z <- as.matrix(Z)
  eps <- .maxnorm_knn_dist(cbind(X, Y, Z), k)
  digamma(k) + mean(digamma(.count_within(Z, eps) + 1) -
                     digamma(.count_within(cbind(X, Z), eps) + 1) -
                     digamma(.count_within(cbind(Y, Z), eps) + 1))
}

#' Lag-embed a univariate series
#'
#' Column-binds v_t, v_{t-1}, ..., v_{t-(lag-1)} for a numeric vector v.
#' @param v numeric vector
#' @param lag integer embedding dimension
#' @return a numeric matrix with `length(v) - lag + 1` rows and `lag` columns
#' @export
mst_embed_lags <- function(v, lag) {
  n <- length(v)
  do.call(cbind, lapply(seq_len(lag) - 1L, function(d) v[(lag - d):(n - d)]))
}

#' Directed transfer entropy between two series
#'
#' TE(src -> dst) = I(dst_\{t+1\}; src_t^\{(lag)\} | dst_t^\{(lag)\}), the
#' conditional mutual information between the target's one-step-ahead future
#' and the source's lagged history, conditioning out the target's own lagged
#' history (Schreiber, 2000).
#' @param src numeric vector, the candidate source series
#' @param dst numeric vector, the candidate destination (target) series, same
#'   length as `src`
#' @param k integer neighbour order for the KSG estimator (default 4)
#' @param lag integer embedding lag (default 1, i.e. next-day prediction)
#' @return a single numeric value, the estimated transfer entropy in nats
#' @references
#' Schreiber, T. (2000). Measuring information transfer. *Physical Review
#' Letters*, 85(2), 461-464. \doi{10.1103/PhysRevLett.85.461}
#' @export
mst_transfer_entropy <- function(src, dst, k = 4L, lag = 1L) {
  n <- length(dst)
  Dpast <- mst_embed_lags(dst, lag)
  Spast <- mst_embed_lags(src, lag)
  m <- nrow(Dpast)
  Dpast <- Dpast[-m, , drop = FALSE]
  Spast <- Spast[-m, , drop = FALSE]
  Xt1   <- dst[(lag + 1L):n]
  mst_ksg_cmi(Xt1, Spast, Dpast, k)
}

#' IAAFT surrogate of a series
#'
#' Iterative Amplitude-Adjusted Fourier Transform surrogate (Schreiber and
#' Schmitz, 1996): alternately imposes the series' Fourier amplitude spectrum
#' and its empirical amplitude distribution until the rank order stabilises.
#' Used as the significance null for [mst_transfer_entropy()]: it preserves
#' both the linear autocorrelation structure and the marginal distribution of
#' the source series while destroying any coupling to the target.
#' @param x numeric vector
#' @param n_iter integer, maximum number of alternating-projection iterations
#'   (default 100)
#' @return a numeric vector the same length as `x`, one surrogate draw
#' @references
#' Schreiber, T. and Schmitz, A. (1996). Improved surrogate data for
#' nonlinearity tests. *Physical Review Letters*, 77(4), 635-638.
#' \doi{10.1103/PhysRevLett.77.635}
#' @export
mst_iaaft <- function(x, n_iter = 100L) {
  n <- length(x); sx <- sort(x); amp <- Mod(stats::fft(x))
  s <- x[sample.int(n)]; prev <- NULL
  for (it in seq_len(n_iter)) {
    S <- stats::fft(s); ph <- S / pmax(Mod(S), 1e-12)
    s2 <- Re(stats::fft(amp * ph, inverse = TRUE)) / n
    r  <- rank(s2, ties.method = "first")
    s  <- sx[r]
    if (!is.null(prev) && all(r == prev)) break
    prev <- r
  }
  s
}

#' Surrogate-tested transfer entropy for one directed pair
#'
#' Computes the observed [mst_transfer_entropy()] and refers it to `B`
#' [mst_iaaft()] surrogates of the source series, returning an upper-tail
#' p-value (transfer entropy is non-negative, so only large values are
#' evidence of directed dependence).
#' @param src numeric vector, source series
#' @param dst numeric vector, destination series
#' @param k integer neighbour order (default 4)
#' @param lag integer embedding lag (default 1)
#' @param B integer number of surrogates (default 999)
#' @param cores integer number of parallel cores for surrogate generation
#'   (default 1; use `parallel::detectCores() - 2` for production runs)
#' @param seed optional integer random seed for reproducible surrogate draws
#' @return a list with elements `te` (observed transfer entropy), `surr_mean`,
#'   `surr_sd`, `z`, and `p` (upper-tail surrogate p-value)
#' @export
mst_surrogate_test <- function(src, dst, k = 4L, lag = 1L, B = 999L, cores = 1L, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  te_obs <- mst_transfer_entropy(src, dst, k, lag)
  surr_te <- unlist(parallel::mclapply(seq_len(B), function(b) {
    mst_transfer_entropy(mst_iaaft(src), dst, k, lag)
  }, mc.cores = cores))
  p_val <- (1 + sum(surr_te >= te_obs)) / (1 + B)
  z <- (te_obs - mean(surr_te)) / stats::sd(surr_te)
  list(te = te_obs, surr_mean = mean(surr_te), surr_sd = stats::sd(surr_te), z = z, p = p_val)
}
