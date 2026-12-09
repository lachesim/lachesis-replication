# 02_mech.R -- Section 6.4: (i) instance B, discrimination (Harrell's C) of single
# variables, including the true mechanism coordinates; (ii) instance A, share of
# Var(eta) left unexplained by each information set, for the residual families
# with equal Var(eta) and the same indicators.
# Output: output/values_mech.tex, output/mech_compare.csv,
#         output/mech_B_cindex.csv, output/mech_A_resid_share.csv

source("R/worlds.R")
source("R/macros.R")
library(survival)
dir.create("output", showWarnings = FALSE)
seed <- 20261208

## (i) Instance B: Harrell's C -------------------------------------------------------
nB <- 20000
s <- simulate(w_B, n = nB, seed = seed)
d <- s$data
col <- function(label) s$legend$column[s$legend$label == label]
d$W_time <- d[[col("time")]]; d$W_height <- d[[col("height")]]
d$log_tpk <- s$truth$log_tpk; d$log_hpk <- s$truth$log_hpk
# C oriented so that the stated direction means higher risk:
# higher Z2 or height = higher risk; later peak = lower risk
cfun <- function(x, risk_up) {
  cc <- concordance(Surv(time, status) ~ x, data = d, reverse = risk_up)
  c(C = cc$concordance, se = sqrt(cc$var))
}
cB <- rbind(Z2 = cfun(d$Z2, TRUE), W_time = cfun(d$W_time, FALSE), W_height = cfun(d$W_height, TRUE),
            true_log_hpk = cfun(d$log_hpk, TRUE), true_log_tpk = cfun(d$log_tpk, FALSE),
            Z1 = cfun(d$Z1, FALSE))
cB <- data.frame(variable = rownames(cB), cB, n = nB, row.names = NULL)
write.csv(cB, "output/mech_B_cindex.csv", row.names = FALSE)

## (ii) Instance A: share of Var(eta) left unexplained --------------------------------
nA <- 2000
rA <- do.call(rbind, lapply(c("A-PS", "A-G", "A-LN"), function(nm) {
  sA <- simulate(worlds_A[[nm]], n = nA, seed = seed)
  sh <- sapply(c("Z", "W", "ZW"), function(I) remaining_share(oracle(sA, I, 1, accuracy = FALSE))[["eta"]])
  data.frame(world = nm, share_Z = sh[["Z"]], share_W = sh[["W"]], share_ZW = sh[["ZW"]], n = nA)
}))
write.csv(rA, "output/mech_A_resid_share.csv", row.names = FALSE)

## Macros ----------------------------------------------------------------------------
C <- function(v) cB$C[cB$variable == v]
sh <- function(nm, col) rA[rA$world == nm, col]
vals <- c(
  vmcN = format(nB), vmcCZtwo = fmt(C("Z2"), 3), vmcCZone = fmt(C("Z1"), 3),
  vmcCWtime = fmt(C("W_time"), 3), vmcCtrueH = fmt(C("true_log_hpk"), 3), vmcCtrueT = fmt(C("true_log_tpk"), 3),
  vmcCse = fmt(ceiling(1000 * max(cB$se)) / 1000, 3),
  vmcZshare = fmt(mean(rA$share_Z), 3),
  vmcPS = fmt(sh("A-PS", "share_ZW"), 3), vmcG = fmt(sh("A-G", "share_ZW"), 3), vmcLN = fmt(sh("A-LN", "share_ZW"), 3),
  vmcNA = format(nA))
write_macros(vals, "output/values_mech.tex", "Section 6.4 (scripts/02_mech.R)")

cmp <- compare_macros(vals)
write.csv(cmp, "output/mech_compare.csv", row.names = FALSE)
cat(sprintf("%d macros; %d identical to the paper (v0.18).\n", nrow(cmp), sum(cmp$same)))
print(cmp[!cmp$same, ], row.names = FALSE)
print(cB, digits = 3); print(rA, digits = 3)
