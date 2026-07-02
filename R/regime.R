#' Two-state Gaussian hidden Markov model (Baum-Welch EM)
#'
#' Scaled forward-backward Baum-Welch estimation of a 2-state Gaussian
#' Markov-switching model, base R only (no external HMM package), for full
#' reproducibility. Standard Hamilton (1989) / Kim-Nelson regime-switching
#' estimator with Gaussian emissions.
#' @param x numeric vector, the series to date regimes on (a global stress
#'   factor in the paper's usage)
#' @param iters integer, maximum EM iterations (default 200)
#' @param tol numeric, log-likelihood convergence tolerance (default 1e-6)
#' @return a list with elements `mu`, `sg` (per-state mean/sd), `A` (2x2
#'   transition matrix), `gamma` (smoothed state posteriors), `loglik`, and
#'   `iters`
#' @references
#' Hamilton, J. D. (1989). A new approach to the economic analysis of
#' nonstationary time series and the business cycle. *Econometrica*, 57(2),
#' 357-384. \doi{10.2307/1912559}
#' @export
mst_gauss_hmm <- function(x, iters = 200L, tol = 1e-6) {
  n <- length(x); K <- 2L
  mu <- stats::quantile(x, c(.4, .9)); sg <- rep(stats::sd(x), K)
  A  <- matrix(c(.98, .02, .05, .95), 2, 2, byrow = TRUE); pi0 <- c(.9, .1)
  dens <- function() sapply(1:K, function(k) stats::dnorm(x, mu[k], sg[k]))
  ll_old <- -Inf; it <- 1L
  for (it in seq_len(iters)) {
    B <- pmax(dens(), 1e-300)
    a <- matrix(0, n, K); cscale <- numeric(n)
    a[1, ] <- pi0 * B[1, ]; cscale[1] <- sum(a[1, ]); a[1, ] <- a[1, ] / cscale[1]
    for (t in 2:n) { a[t, ] <- (a[t - 1, ] %*% A) * B[t, ]; cscale[t] <- sum(a[t, ]); a[t, ] <- a[t, ] / cscale[t] }
    b <- matrix(0, n, K); b[n, ] <- 1
    for (t in (n - 1):1) b[t, ] <- (A %*% (B[t + 1, ] * b[t + 1, ])) / cscale[t + 1]
    g <- a * b; g <- g / rowSums(g)
    xi <- matrix(0, K, K)
    for (t in 1:(n - 1)) { m <- (a[t, ] %o% (B[t + 1, ] * b[t + 1, ])) * A; xi <- xi + m / sum(m) }
    A   <- xi / rowSums(xi)
    pi0 <- g[1, ]
    for (k in 1:K) { gk <- g[, k]; mu[k] <- sum(gk * x) / sum(gk); sg[k] <- sqrt(sum(gk * (x - mu[k])^2) / sum(gk)) }
    ll <- sum(log(cscale))
    if (abs(ll - ll_old) < tol) break
    ll_old <- ll
  }
  list(mu = mu, sg = sg, A = A, gamma = g, loglik = ll_old, iters = it)
}

#' Endogenous crisis/tranquil regime dating
#'
#' Dates crisis and tranquil regimes from a return panel by fitting a 2-state
#' Gaussian Markov-switching model ([mst_gauss_hmm()]) to the first principal
#' component of 22-day rolling realised volatility across all assets (a
#' global financial-stress factor), replacing hand-picked calendar windows
#' with a tested, data-identified partition.
#' @param returns numeric matrix, assets as columns, winsorised or raw daily
#'   log returns
#' @param dates a `Date` vector, one per row of `returns`
#' @param roll_width integer, rolling-volatility window in trading days
#'   (default 22)
#' @param min_episode_days integer, minimum contiguous run length for a
#'   crisis episode to be reported (default 20)
#' @return a list with elements `regimes` (a data frame of `date`, `stress`,
#'   `p_crisis`, `crisis`) and `episodes` (a data frame of dated contiguous
#'   crisis episodes at least `min_episode_days` long)
#' @export
mst_regime_dating <- function(returns, dates, roll_width = 22L, min_episode_days = 20L) {
  returns <- as.matrix(returns)
  w <- apply(returns, 2, function(x) {
    q <- stats::quantile(x, c(.001, .999)); pmin(pmax(x, q[1]), q[2])
  })
  RV <- apply(w, 2, function(x) zoo::rollapply(x, width = roll_width, FUN = stats::sd, fill = NA, align = "right"))
  ok <- stats::complete.cases(RV); RVc <- scale(RV[ok, ]); d_ok <- dates[ok]
  pc <- stats::prcomp(RVc, center = FALSE, scale. = FALSE)
  stress <- pc$x[, 1]
  if (mean(stress[RVc[, 1] > 0]) < 0) stress <- -stress
  stress <- as.numeric(scale(stress))

  fit <- mst_gauss_hmm(stress)
  hi  <- which.max(fit$mu)
  p_crisis <- fit$gamma[, hi]
  crisis   <- p_crisis > 0.5

  rle_c <- rle(crisis); ends <- cumsum(rle_c$lengths); starts <- ends - rle_c$lengths + 1
  epis  <- data.frame(state = ifelse(rle_c$values, "crisis", "calm"),
                       start = d_ok[starts], end = d_ok[ends], days = rle_c$lengths)
  epis  <- epis[epis$state == "crisis" & epis$days >= min_episode_days, ]

  list(
    regimes  = data.frame(date = d_ok, stress = round(stress, 4), p_crisis = round(p_crisis, 4), crisis = crisis),
    episodes = epis,
    fit      = fit
  )
}
