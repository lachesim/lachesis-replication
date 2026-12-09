# 05_is_check.R -- Section 5.2: the importance-sampling oracle against the grid
# oracle in instance A (worlds A-PS, A-G, A-LN, A-2d; information sets Z, W, ZW).
# lachesim's importance sampling draws a fixed bank of N mechanisms from the
# prior: given the causes, from P(Theta | z) (the residual bank shifted by the
# cause effect); otherwise from P(Theta). Weights are p(w | theta).
# Output: output/values_is.tex, output/is_compare.csv, output/is_vs_grid_summary.csv
# Runtime: about 30 minutes.

source("R/worlds.R")
source("R/macros.R")
dir.create("output", showWarnings = FALSE)

n_eval <- 1000
N_bank <- 1e5
tgrid <- seq(0.1, 5, by = 0.1)
integ <- function(v) sum(diff(c(0, tgrid)) * v) / max(tgrid)
ctl <- oracle_control(n_is = N_bank)

# Set run_bank <- FALSE to recompute only the macros from output/is_vs_grid_summary.csv.
if (!exists("run_bank")) run_bank <- TRUE
if (run_bank) {
rows <- list()
for (nm in names(worlds_A)) {
  t0 <- Sys.time()
  s <- simulate(worlds_A[[nm]], n = n_eval, seed = 20261204)
  for (I in c("Z", "W", "ZW")) {
    g <- oracle(s, I, tgrid, method = "grid", accuracy = FALSE)
    i <- suppressWarnings(oracle(s, I, tgrid, method = "is", control = ctl, accuracy = FALSE))
    d <- abs(i$S - g$S)
    rows[[paste(nm, I)]] <- data.frame(world = nm, info = I, max_abs = max(d), mean_abs = mean(d),
      q99_abs = unname(quantile(d, 0.99)),
      miss_grid = integ(colMeans(g$varS)), miss_is = integ(colMeans(i$varS)),
      ess_med = median(i$ess), ess_p05 = unname(quantile(i$ess, 0.05)), share_ess_lt500 = mean(i$ess < 500))
  }
  cat(sprintf("%s done in %.0f s\n", nm, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
res <- do.call(rbind, rows); rownames(res) <- NULL
write.csv(res, "output/is_vs_grid_summary.csv", row.names = FALSE)
}
res <- read.csv("output/is_vs_grid_summary.csv")

## Macros ----------------------------------------------------------------------------
fmt_k <- function(x) gsub(",", "\\\\,", formatC(round(x, -3), format = "d", big.mark = ","))
# Given Z alone the bank is drawn from P(Theta | z) itself and all weights are equal
# (ESS = N), so the ESS range is reported over the sets with indicators (W, ZW).
rw <- res[res$info != "Z", ]
vals <- c(
  visNbank = "10^{5}", visNeval = format(n_eval),
  visMeanAbs = fmt_pow10(max(res$mean_abs)), visQ = fmt_pow10(max(res$q99_abs)),
  visMax = fmt(max(res$max_abs), 3),
  visMissDiff = fmt_pow10(max(abs(res$miss_grid - res$miss_is))),
  visEssLo = fmt_k(min(rw$ess_med)), visEssHi = fmt_k(max(rw$ess_med)),
  visEssLowShare = fmt(100 * max(res$share_ess_lt500), 1))
write_macros(vals, "output/values_is.tex", "Section 5.2 importance sampling vs grid (scripts/05_is_check.R)")

cmp <- compare_macros(vals)
write.csv(cmp, "output/is_compare.csv", row.names = FALSE)
cat(sprintf("%d macros; %d identical to the paper (v0.18).\n", nrow(cmp), sum(cmp$same)))
print(cmp[!cmp$same, ], row.names = FALSE)
print(res, digits = 3, row.names = FALSE)
