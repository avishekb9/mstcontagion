#' Diebold-Yilmaz / Barunik-Krehlik linear connectedness cross-check
#'
#' An independent, linear-VAR benchmark for the nonparametric directed
#' transfer-entropy network: full-sample directional TO/FROM/NET
#' connectedness per asset (Diebold and Yilmaz, 2012), plus a frequency-band
#' split into short/medium/long horizons (Barunik and Krehlik, 2018).
#' Agreement between this linear, full-sample benchmark and the directed-TE
#' source/sink map cross-validates the directionality; horizon resolution
#' within a regime is what transfer entropy adds beyond the frequency bands
#' here.
#' @param returns numeric matrix, assets as columns, winsorised or raw daily
#'   log returns
#' @param p integer VAR lag order (default 4)
#' @param h integer forecast horizon for the variance decomposition (default
#'   100)
#' @param bands numeric length-4 vector of frequency-band boundaries in
#'   radians, passed to `frequencyConnectedness::spilloverBK12()`'s
#'   `partition` argument (default splits short <=5 trading days, medium 5-20
#'   days, long >20 days)
#' @return a list with elements `dy12` (a data frame of asset, to, from, net,
#'   ordered by net) and `bk18` (a data frame of asset, net_short,
#'   net_medium, net_long, or `NULL` if the frequency decomposition fails)
#' @references
#' Diebold, F. X. and Yilmaz, K. (2012). Better to give than to receive:
#' predictive directional measurement of volatility spillovers. *International
#' Journal of Forecasting*, 28(1), 57-66.
#' \doi{10.1016/j.ijforecast.2011.02.006}
#'
#' Barunik, J. and Krehlik, T. (2018). Measuring the frequency dynamics of
#' financial connectedness and systemic risk. *Journal of Financial
#' Econometrics*, 16(2), 271-296. \doi{10.1093/jjfinec/nby001}
#' @export
mst_connectedness <- function(returns, p = 4L, h = 100L, bands = c(pi + 1e-5, 2 * pi / 5, 2 * pi / 20, 0)) {
  returns <- as.matrix(returns); nm <- colnames(returns)
  w <- apply(returns, 2, function(x) {
    q <- stats::quantile(x, c(.001, .999)); pmin(pmax(x, q[1]), q[2])
  })
  colnames(w) <- nm

  fit <- vars::VAR(w, p = p, type = "const")
  sp  <- frequencyConnectedness::spilloverDY12(fit, n.ahead = h, no.corr = FALSE)
  to_ <- as.numeric(frequencyConnectedness::to(sp)[[1]])
  from_ <- as.numeric(frequencyConnectedness::from(sp)[[1]])
  net_ <- as.numeric(frequencyConnectedness::net(sp)[[1]])
  dy <- data.frame(asset = nm, to = round(to_, 2), from = round(from_, 2), net = round(net_, 2))
  dy <- dy[order(-dy$net), ]

  bk <- tryCatch(
    frequencyConnectedness::spilloverBK12(fit, n.ahead = h, no.corr = FALSE, partition = bands),
    error = function(e) NULL
  )
  nb <- NULL
  if (!is.null(bk)) {
    n_bands <- length(bands) - 1L
    net_bands <- lapply(seq_len(n_bands), function(b) as.numeric(frequencyConnectedness::net(bk)[[b]]))
    nb <- data.frame(asset = nm, net_short = round(net_bands[[1]], 2),
                      net_medium = round(net_bands[[2]], 2), net_long = round(net_bands[[3]], 2))
  }
  list(dy12 = dy, bk18 = nb)
}
