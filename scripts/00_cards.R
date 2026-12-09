# 00_cards.R -- derived quantities of the instance cards (Appendix B and Section 4)
# compared with the prototype values printed in the paper (draft v0.18).
# Output: output/cards_compare.csv

source("R/worlds.R")
dir.create("output", showWarnings = FALSE)

# Prototype values as printed in the paper (3 decimals).
proto <- read.csv(text = "
world,quantity,proto
A,mu_eta,-0.367
A,mu_nu,-0.693
A-G,gamma variance v,0.275
A-PS,stable index alpha,0.916
A-1d,B[eta Z1],0.632
A-1d,B[eta Z2],0.253
A-1d,B[eta Z3],0.253
A-2d,B[eta Z3],0.089
A-2d,B[nu Z3],0.089
A-1d,Sigma_zeta[eta eta],0.316
A-1d,explained share of Var(eta),0.507
A-2d,Sigma_zeta[eta eta],0.421
A-2d,Sigma_zeta[eta nu],-0.021
A-2d,Sigma_zeta[nu nu],0.082
A-2d,generalized R2,0.408
A-2d,corr(log h(1) log H(3)),0.996
A,loading level,0.963
A,loading cum,0.948
A,loading accel,2.112
A,loading nuis2,0.556
A,nuisance loading nuis1,0.707
A,nuisance loading nuis2,0.632
A,feature mean level,0.050
A,feature mean cum,1.308
A,feature mean accel,-0.692
A-PS,lambda_C,0.313
A-G,lambda_C,0.310
A-LN,lambda_C,0.312
A-2d,lambda_C,0.312
B,mean log_hpk,0.405
B,B[log_tpk Z1],0.280
B,B[log_hpk Z1],-0.280
B,B[log_hpk Z2],0.121
B,B[log_tpk Z3],0.083
B,B[log_hpk Z3],0.083
B,Sigma_zeta[tpk tpk],0.219
B,Sigma_zeta[tpk hpk],-0.054
B,Sigma_zeta[hpk hpk],0.124
B,generalized R2,0.331
B,Lambda[time tpk],1.549
B,Lambda[height hpk],1.936
B,Lambda[shape tpk],1.174
B,Lambda[shape hpk],1.174
B,Lambda[aggr tpk],-0.869
B,Lambda[aggr hpk],0.869
B,Lambda[nuis2 hpk],1.118
B,nuisance loading nuis1,0.707
B,nuisance loading nuis2,0.632
B,lambda_C,0.324
")

eff <- function(w) w$derived$effects
ins <- function(w) w$derived$instrument
Lam <- function(w, i, j) ins(w)$Lambda[i, j]

# corr(log h(1), log H(3)) in the A-2d population (Gaussian, independent eta and nu),
# by a product midpoint rule on +-8 SD.
corr_level_cum <- function() {
  u <- seq(-8, 8, length.out = 801); du <- u[2] - u[1]
  g <- expand.grid(a = u, b = u)
  wt <- dnorm(g$a) * dnorm(g$b) * du^2
  th <- cbind(eta = mean_A[["eta"]] + 0.8 * g$a, nu = mean_A[["nu"]] + 0.3 * g$b)
  l1 <- log(mech_hazard(mech(1), 1, th))[, 1]
  l2 <- log(mech_cumhaz(mech(1), 3, th))[, 1]
  m1 <- sum(wt * l1); m2 <- sum(wt * l2)
  sum(wt * (l1 - m1) * (l2 - m2)) / sqrt(sum(wt * (l1 - m1)^2) * sum(wt * (l2 - m2)^2))
}

pkg <- c(
  "A|mu_eta" = mean_A[["eta"]],
  "A|mu_nu" = mean_A[["nu"]],
  "A-G|gamma variance v" = w_AG$derived$residual$par$v,
  "A-PS|stable index alpha" = w_APS$derived$residual$par$alpha,
  "A-1d|B[eta Z1]" = eff(w_ALN)$B["eta", "Z1"],
  "A-1d|B[eta Z2]" = eff(w_ALN)$B["eta", "Z2"],
  "A-1d|B[eta Z3]" = eff(w_ALN)$B["eta", "Z3"],
  "A-2d|B[eta Z3]" = eff(w_A2d)$B["eta", "Z3"],
  "A-2d|B[nu Z3]" = eff(w_A2d)$B["nu", "Z3"],
  "A-1d|Sigma_zeta[eta eta]" = eff(w_ALN)$Sigma_zeta["eta", "eta"],
  "A-1d|explained share of Var(eta)" = eff(w_ALN)$share[["eta"]],
  "A-2d|Sigma_zeta[eta eta]" = eff(w_A2d)$Sigma_zeta["eta", "eta"],
  "A-2d|Sigma_zeta[eta nu]" = eff(w_A2d)$Sigma_zeta["eta", "nu"],
  "A-2d|Sigma_zeta[nu nu]" = eff(w_A2d)$Sigma_zeta["nu", "nu"],
  "A-2d|generalized R2" = eff(w_A2d)$R2_joint,
  "A-2d|corr(log h(1) log H(3))" = corr_level_cum(),
  "A|loading level" = Lam(w_A2d, 1, "level"),
  "A|loading cum" = Lam(w_A2d, 2, "cum"),
  "A|loading accel" = Lam(w_A2d, 3, "accel"),
  "A|loading nuis2" = Lam(w_A2d, 5, "level"),
  "A|nuisance loading nuis1" = ins(w_A2d)$gamma[["nuis1"]],
  "A|nuisance loading nuis2" = ins(w_A2d)$gamma[["nuis2"]],
  "A|feature mean level" = ins(w_A2d)$m_g[["level"]],
  "A|feature mean cum" = ins(w_A2d)$m_g[["cum"]],
  "A|feature mean accel" = ins(w_A2d)$m_g[["accel"]],
  "A-PS|lambda_C" = w_APS$derived$censoring$rate,
  "A-G|lambda_C" = w_AG$derived$censoring$rate,
  "A-LN|lambda_C" = w_ALN$derived$censoring$rate,
  "A-2d|lambda_C" = w_A2d$derived$censoring$rate,
  "B|mean log_hpk" = log(1.5),
  "B|B[log_tpk Z1]" = eff(w_B)$B["log_tpk", "Z1"],
  "B|B[log_hpk Z1]" = eff(w_B)$B["log_hpk", "Z1"],
  "B|B[log_hpk Z2]" = eff(w_B)$B["log_hpk", "Z2"],
  "B|B[log_tpk Z3]" = eff(w_B)$B["log_tpk", "Z3"],
  "B|B[log_hpk Z3]" = eff(w_B)$B["log_hpk", "Z3"],
  "B|Sigma_zeta[tpk tpk]" = eff(w_B)$Sigma_zeta["log_tpk", "log_tpk"],
  "B|Sigma_zeta[tpk hpk]" = eff(w_B)$Sigma_zeta["log_tpk", "log_hpk"],
  "B|Sigma_zeta[hpk hpk]" = eff(w_B)$Sigma_zeta["log_hpk", "log_hpk"],
  "B|generalized R2" = eff(w_B)$R2_joint,
  "B|Lambda[time tpk]" = Lam(w_B, 1, "log_tpk"),
  "B|Lambda[height hpk]" = Lam(w_B, 2, "log_hpk"),
  "B|Lambda[shape tpk]" = Lam(w_B, 3, "log_tpk"),
  "B|Lambda[shape hpk]" = Lam(w_B, 3, "log_hpk"),
  "B|Lambda[aggr tpk]" = Lam(w_B, 4, "log_tpk"),
  "B|Lambda[aggr hpk]" = Lam(w_B, 4, "log_hpk"),
  "B|Lambda[nuis2 hpk]" = Lam(w_B, 6, "log_hpk"),
  "B|nuisance loading nuis1" = ins(w_B)$gamma[["nuis1"]],
  "B|nuisance loading nuis2" = ins(w_B)$gamma[["nuis2"]],
  "B|lambda_C" = w_B$derived$censoring$rate)

key <- strsplit(names(pkg), "|", fixed = TRUE)
out <- data.frame(world = vapply(key, `[`, "", 1), quantity = vapply(key, `[`, "", 2),
                  lachesim = unname(pkg))
out <- merge(proto, out, by = c("world", "quantity"), sort = FALSE)
out$diff <- out$lachesim - out$proto
out$same_to_3dp <- abs(out$diff) <= 0.0005 + 1e-9
# Both prototype and package estimate the instrument moments and the censoring
# rate from a pilot sample, so these quantities carry Monte Carlo error.
out$note <- ifelse(out$same_to_3dp, "",
  ifelse(grepl("^(loading|feature mean)", out$quantity), "pilot Monte Carlo: instrument calibration",
  ifelse(out$quantity == "lambda_C", "pilot Monte Carlo: censoring rate", "CHECK")))
write.csv(out, "output/cards_compare.csv", row.names = FALSE)

cat(sprintf("%d quantities; %d agree to 3 decimals.\n", nrow(out), sum(out$same_to_3dp)))
print(out[!out$same_to_3dp, c("world", "quantity", "proto", "lachesim", "diff", "note")], digits = 4,
      row.names = FALSE)
