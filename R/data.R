#' Daily returns, 26 global markets, 2007-2025
#'
#' Daily log returns for twenty-six global equity, foreign-exchange and
#' commodity markets, 2007-01-02 to 2025-11-27, used throughout Parida,
#' Bhandari and Sahu (2026). Column names are the asset labels used in the
#' paper's figures and tables.
#'
#' @format A data frame with 5,524 rows (trading days) and 27 columns: `date`
#'   (character, `dd-mm-yyyy`) followed by 26 numeric columns of daily log
#'   returns: Gold, Silver, Copper, Crude Oil, Natural Gas, S&P 500, DAX 30,
#'   CAC 40, FTSE 100, Nikkei 225, FTSE MIB, S&P/TSX Composite, SSE Composite,
#'   BSE SENSEX, BIST 100, IBOVESPA, IPC MEXICO, IDX COMPOSITE, IMOEX, EUR,
#'   GBP, JPY, CHF, CNY, INR, CAD.
#' @source Bloomberg / national exchange closing series; see the paper's Data
#'   section and the companion Data in Brief article for provenance and
#'   cleaning details.
"returns_prices"

#' Endogenous crisis/tranquil regime dates
#'
#' Daily crisis-regime membership from the paper's 2-state Gaussian
#' Markov-switching model ([mst_regime_dating()]) fitted to a global
#' financial-stress factor, bundled so that downstream analyses can be
#' reproduced without re-fitting the HMM.
#'
#' @format A data frame with one row per trading day: `date` (Date),
#'   `stress` (numeric, standardised stress factor), `p_crisis` (numeric,
#'   smoothed posterior probability of the high-stress state), `crisis`
#'   (logical, `p_crisis > 0.5`).
"stress_regimes"
