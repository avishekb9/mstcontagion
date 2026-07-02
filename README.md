# mstcontagion

> **Directed, Scale-Resolved Transfer-Entropy Networks of Cross-Asset Financial Contagion**

[![License: GPL-3](https://img.shields.io/badge/License-GPL%203-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![R-CMD-check](https://github.com/avishekb9/mstcontagion/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/avishekb9/mstcontagion/actions/workflows/R-CMD-check.yaml)
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/)

`mstcontagion` is an R package implementing the directed, scale-resolved
contagion framework of Parida, Bhandari and Sahu (2026), *Directed,
Scale-Resolved Information-Flow Networks of Cross-Asset Contagion across
Data-Identified Crisis Regimes: A Test of Robust-yet-Fragile Transmission*
(working paper, Indian Institute of Technology Bhubaneswar). The paper is in
submission; this repository is the package's canonical source.

## Highlights

- **Endogenous regime dating**: a 2-state Gaussian Markov-switching model on
  a rolling-volatility stress factor identifies crisis and tranquil episodes
  from the data, rather than imposing calendar windows.
- **Directed transfer-entropy network**: a Kraskov-Stoegbauer-Grassberger /
  Frenzel-Pompe conditional mutual-information estimator on maximal-overlap
  wavelet detail coefficients, tested against IAAFT surrogate networks under
  node-level Benjamini-Hochberg false-discovery control.
- **Linear cross-check**: an independent Diebold-Yilmaz (2012) /
  Barunik-Krehlik (2018) VAR-based connectedness benchmark.
- **Non-synchronous-trading robustness check**: re-estimates chosen
  sender-receiver pairs on non-overlapping weekly return aggregates, to
  separate genuine information transmission from a timezone artefact at
  daily, lag-one resolution.
- **Bundled data**: 26 global equity/FX/commodity markets, daily log returns,
  2007-01-02 to 2025-11-27, plus the paper's data-identified regime dates.
- **Two vignettes**: methodology overview; a fast illustrative replication of
  the headline crisis-regime network.

## Installation

Development version from GitHub:

```r
# install.packages("remotes")
remotes::install_github("avishekb9/mstcontagion", build_vignettes = TRUE)
```

From a local source tarball:

```r
install.packages("mstcontagion_0.1.0.tar.gz", repos = NULL, type = "source")
```

## Quick start

```r
library(mstcontagion)

x <- rnorm(400)
y <- numeric(400); y[1] <- rnorm(1)
for (t in 2:400) y[t] <- 0.7 * x[t - 1] + 0.15 * rnorm(1)

mst_transfer_entropy(x, y)  # x -> y: clearly positive
mst_transfer_entropy(y, x)  # y -> x: near zero
```

Full pipeline on the bundled data:

```r
data(returns_prices)
dates <- as.Date(returns_prices$date, format = "%d-%m-%Y")
ret <- as.matrix(returns_prices[, -1])

out <- mst_run_pipeline(ret, dates, scale = "D1", B = 1000, cores = 4)
```

See `vignette("methodology")` and `vignette("replication")`, and the
full-scale reproduction script at
`system.file("scripts/reproduce_paper.R", package = "mstcontagion")`.

## Citation

```r
citation("mstcontagion")
```

## Authors

Ipsita Parida, Avishek Bhandari, Hitesh Kumar Sahu (corresponding author).
School of Humanities, Social Sciences and Management, Indian Institute of
Technology Bhubaneswar.

## License

GPL-3
