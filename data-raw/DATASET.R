## Build data/*.rda from the raw CSVs shipped in inst/extdata/. Re-run this
## script (from the package root) after updating either source file.
returns_prices <- read.csv("inst/extdata/Returns_prices.csv", check.names = FALSE)
names(returns_prices)[1] <- "date"

stress_regimes <- read.csv("inst/extdata/stress_regimes.csv")
stress_regimes$date <- as.Date(stress_regimes$date)
stress_regimes$crisis <- as.logical(stress_regimes$crisis)

usethis::use_data(returns_prices, overwrite = TRUE)
usethis::use_data(stress_regimes, overwrite = TRUE)
