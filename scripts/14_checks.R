# 14_checks.R -- Supplement S4.3 (validation) and Section 3.3-3.4 (law of T, timing)
source("R/worlds.R")
set_B <- function(f = 1, s = 1) world(mech(2),
  population(mean = c(log_tpk = 0, log_hpk = log(1.5)), sd = s * c(log_tpk = 0.5, log_hpk = 0.4), cor = -0.3),
  causes(Z1 = cause_binary(0.4), Z2 = cause_normal(), Z3 = cause_normal(), cor = cause_cor,
         direction = list(Z1 = c(log_tpk = 1, log_hpk = -1), Z2 = c(log_hpk = 1), Z3 = c(log_tpk = 1, log_hpk = 1)),
         R2 = cause_R2 * f))
tp <- c(0.5, 1, 2, 3, 5)
for (cc in list(c(0.1, 1), c(1, 1), c(2, 1), c(1, 0.5), c(1, 2))) {
  Te <- simulate(set_B(cc[1], cc[2]), n = 1e6, seed = 77)$truth$T_event
  cat("R2 x", cc[1], " SD x", cc[2], " S:", round(sapply(tp, function(t) mean(Te > t)), 4), "\n")
}
all <- c(list(B = w_B), worlds_A)
tt <- seq(0.1, 5, by = 0.1)
for (nm in names(all)) {
  s <- simulate(all[[nm]], n = 1000, seed = 3)
  cat(nm, "oracle seconds (Z, W, ZW):",
      sapply(c("Z", "W", "ZW"), function(I) system.time(oracle(all[[nm]], I, tt, newdata = s$data))[3]), "\n")
  print(checks(all[[nm]], n = 1e4, seed = 1))
}
