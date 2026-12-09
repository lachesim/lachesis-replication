# 04_peak.R -- Section 6.3: the peak time extracted from the oracle hazard
# h*(t | x) versus the individual peak time t*_i, in instance B, for the four
# information sets. Peaks are located on a fine log-time grid (600 points).
# The grid oracle is used: its cost hardly depends on the number of time points.
# Output: output/values_peak.tex, output/peak_compare.csv,
#         output/peak_B_summary.csv, output/peak_B_individual.csv (Figure 6a-b)

source("R/worlds.R")
source("R/macros.R")
dir.create("output", showWarnings = FALSE)

n_eval <- 2000
s <- simulate(w_B, n = n_eval, seed = 20261206)
tf <- exp(seq(log(0.02), log(20), length.out = 600))
peak_of <- function(H) {
  j <- apply(H, 1, which.max)
  cbind(log_t = log(tf[j]), log_h = log(H[cbind(seq_len(nrow(H)), j)]), interior = j > 1 & j < length(tf))
}
ind <- cbind(log_t = s$truth$log_tpk, log_h = s$truth$log_hpk)
rows <- list(); keep <- list()
for (I in c("none", "Z", "W", "ZW")) {
  o <- oracle(s, I, tf, method = "grid", accuracy = FALSE)
  pk <- peak_of(o$h); pb <- peak_of(o$hbar)
  dt <- pk[, "log_t"] - ind[, "log_t"]; dh <- pk[, "log_h"] - ind[, "log_h"]
  rows[[I]] <- data.frame(info = I, mean_dlogt = mean(dt), sd_dlogt = sd(dt), share_later = mean(dt > 0),
    cor_logt = if (sd(pk[, "log_t"]) > 0) cor(pk[, "log_t"], ind[, "log_t"]) else NA,
    mean_dlogh = mean(dh), cor_logh = if (sd(pk[, "log_h"]) > 0) cor(pk[, "log_h"], ind[, "log_h"]) else NA,
    share_interior = mean(pk[, "interior"]), mean_dlogt_hbar = mean(pb[, "log_t"] - ind[, "log_t"]))
  keep[[I]] <- data.frame(info = I, ind_log_t = ind[, "log_t"], orc_log_t = pk[, "log_t"],
                          ind_log_h = ind[, "log_h"], orc_log_h = pk[, "log_h"], Z1 = s$data$Z1)
  cat(I, "done\n")
}
res <- do.call(rbind, rows)
write.csv(res, "output/peak_B_summary.csv", row.names = FALSE)
write.csv(do.call(rbind, keep), "output/peak_B_individual.csv", row.names = FALSE)

## Macros ----------------------------------------------------------------------------
r <- function(I, col) res[res$info == I, col]
vals <- c(
  vpkN = format(n_eval),
  vpkTnone = fmt(r("none", "mean_dlogt"), 3), vpkTZ = fmt(r("Z", "mean_dlogt"), 3),
  vpkTZW = fmt(r("ZW", "mean_dlogt"), 3),
  vpkSdZ = fmt(r("Z", "sd_dlogt"), 2), vpkSdZW = fmt(r("ZW", "sd_dlogt"), 2),
  vpkCorZ = fmt(r("Z", "cor_logt"), 2), vpkCorZW = fmt(r("ZW", "cor_logt"), 2),
  vpkLaterZ = fmt(100 * r("Z", "share_later"), 0),
  vpkHZW = fmt(r("ZW", "mean_dlogh"), 2),
  vpkBarZ = fmt(r("Z", "mean_dlogt_hbar"), 3), vpkBarZW = fmt(r("ZW", "mean_dlogt_hbar"), 3))
write_macros(vals, "output/values_peak.tex", "Section 6.3 peak-time comparison (scripts/04_peak.R)")

cmp <- compare_macros(vals)
write.csv(cmp, "output/peak_compare.csv", row.names = FALSE)
cat(sprintf("%d macros; %d identical to the paper (v0.18).\n", nrow(cmp), sum(cmp$same)))
print(cmp[!cmp$same, ], row.names = FALSE)
print(res, digits = 3, row.names = FALSE)
