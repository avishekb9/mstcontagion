## Full-scale reproduction of the headline crisis-regime network in
## Parida, Bhandari and Sahu (2026), using only exported mstcontagion
## functions. B = 1000 surrogates across a 26x26 cube is CPU-intensive
## (several hours single-core; minutes with cores = parallel::detectCores()
## - 2 on a multi-core machine). For a fast illustrative run see
## vignette("replication", package = "mstcontagion").
##
## Usage: Rscript reproduce_paper.R [B] [scale] [nmax] [cores]
##   B      surrogate count            (default 1000)
##   scale  wavelet scale D1..D4       (default "D1")
##   nmax   day budget per regime      (default 800)
##   cores  parallel cores             (default 1)

suppressMessages(library(mstcontagion))

a <- commandArgs(TRUE)
B     <- if (length(a) >= 1) as.integer(a[1]) else 1000L
scale <- if (length(a) >= 2) a[2] else "D1"
nmax  <- if (length(a) >= 3) as.integer(a[3]) else 800L
cores <- if (length(a) >= 4) as.integer(a[4]) else 1L

data(returns_prices, package = "mstcontagion")
dates <- as.Date(returns_prices$date, format = "%d-%m-%Y")
ret <- as.matrix(returns_prices[, -1]); storage.mode(ret) <- "double"

robustness_pairs <- list(
  c("S&P 500", "Nikkei 225"), c("Nikkei 225", "S&P 500"),
  c("S&P/TSX Composite", "Nikkei 225"), c("Nikkei 225", "S&P/TSX Composite"),
  c("IPC MEXICO", "Nikkei 225"), c("Nikkei 225", "IPC MEXICO")
)

out <- mst_run_pipeline(ret, dates, scale = scale, nmax = nmax, B = B,
                         robustness_pairs = robustness_pairs, cores = cores, seed = 20260702L)

cat(sprintf("\nCrisis share of trading days: %.1f%%\n", 100 * mean(out$regime$regimes$crisis)))
cat("\nNet directional TE strength (top 6 senders):\n")
net <- sort(out$network$net_obs, decreasing = TRUE)
print(round(head(net, 6), 4))
cat("\nDY12 net connectedness (top 6 senders):\n")
print(head(out$linear$dy12, 6), row.names = FALSE)
cat("\nNon-synchronous-trading robustness check:\n")
print(out$robustness, row.names = FALSE)

RESULTS_DIR <- file.path(getwd(), "mstcontagion_results")
dir.create(RESULTS_DIR, showWarnings = FALSE)
write.csv(out$regime$regimes, file.path(RESULTS_DIR, "stress_regimes.csv"), row.names = FALSE)
write.csv(as.data.frame(out$network$te_obs), file.path(RESULTS_DIR, "te_network.csv"))
write.csv(out$linear$dy12, file.path(RESULTS_DIR, "dy12_directional.csv"), row.names = FALSE)
write.csv(out$robustness, file.path(RESULTS_DIR, "weekly_robustness.csv"), row.names = FALSE)
cat(sprintf("\nWrote results to %s\n", RESULTS_DIR))
