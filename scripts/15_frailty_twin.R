# 15_frailty_twin.R -- Sections 2.1, 2.3 and Supplement S2: the frailty world (A-G), its degenerate
# twin, and the population relations of all worlds.
# Needs output/demo64_frailty_fits.csv (06_equiv.R). Output: output/twin_km.csv, twin_hr.csv,
# twin_par.csv, relations.csv, twin_prediction.csv
source("R/worlds.R"); library(survival)
B <- w_AG$derived$effects$B["eta", ]; v <- w_AG$derived$residual$par$v; k <- 1.5
alpha <- w_APS$derived$residual$par$alpha
# the residual log-frailty has mean zero; b0 refers to a frailty of mean one
b0 <- log(log(2)) - sum(B * c(0.4, 0, 0)) - (digamma(1 / v) + log(v))
tt <- seq(0.05, 5, 0.05); H0 <- exp(b0) * tt^k
nd <- data.frame(Z1 = c(1, 0), Z2 = 0, Z3 = 0); o <- oracle(w_AG, "Z", tt, newdata = nd, accuracy = FALSE)
hr <- exp(B[1]) * (1 + v * H0) / (1 + v * H0 * exp(B[1]))
stopifnot(max(abs(hr - o$h[1, ] / o$h[2, ])) < 1e-6)
write.csv(data.frame(t = tt, hr = hr, h0 = o$h[2, ], h1 = o$h[1, ]), "output/twin_hr.csv", row.names = FALSE)
write.csv(data.frame(par = c("b0", "b1", "v", "k", "alpha"), val = c(b0, B[1], v, k, alpha)), "output/twin_par.csv", row.names = FALSE)

# Table S1: hazard ratio on t in [0.05, 5]; time ratio between the 10th and 90th percentiles
prof <- function(w) {
  s <- simulate(w, n = 2e5, seed = 20261207); wn <- grep("^W[0-9]+$", names(s$data), value = TRUE)
  data.frame(Z1 = c(1, 0), Z2 = 0, Z3 = 0, as.list(colMeans(s$data[, wn])))
}
qinv <- function(S, p, tf) exp(approx(rev(S), rev(log(tf)), xout = p, ties = "ordered")$y)
p <- seq(0.9, 0.1, by = -0.01); tf <- exp(seq(log(1e-3), log(300), length.out = 1500))
ws <- c(worlds_A[c("A-PS", "A-G", "A-LN")], list(B = w_B))
tab <- do.call(rbind, lapply(names(ws), function(nm) do.call(rbind, lapply(c("Z", "ZW"), function(I) {
  nd <- prof(ws[[nm]]); o <- oracle(ws[[nm]], I, tt, newdata = nd, accuracy = FALSE); r <- o$h[1, ] / o$h[2, ]
  S <- oracle(ws[[nm]], I, tf, newdata = nd, accuracy = FALSE)$S; q <- qinv(S[1, ], p, tf) / qinv(S[2, ], p, tf)
  data.frame(world = nm, info = I, hr_min = min(r), hr_max = max(r), tr_min = min(q), tr_max = max(q))
}))))
print(tab, digits = 4); write.csv(tab, "output/relations.csv", row.names = FALSE)

# Table S3: oracle given Z in the two worlds (closed form), 1e5 individuals
n <- 1e5; s <- simulate(w_AG, n = n, seed = 21); et <- s$truth$eta
lp <- b0 + drop(as.matrix(s$data[, c("Z1", "Z2", "Z3")]) %*% B)
r <- rowMeans(sapply(tt, function(t) {
  So <- (1 + v * exp(lp) * t^k)^(-1 / v); Si <- exp(-exp(et) * t^k)
  c(brier = mean(So * (1 - So)), intrinsic = mean(Si * (1 - Si)), missing = mean((Si - So)^2))
}))
conc <- function(x, y) concordance(y ~ x)$concordance
s0 <- simulate(twin(w_AG, info = "Z"), n = n, seed = 22); lp0 <- b0 + drop(as.matrix(s0$data[, c("Z1", "Z2", "Z3")]) %*% B)
pred <- c(r, share = unname(r["missing"] / r["brier"]), C_T_frailty = 1 - conc(lp, s$truth$T_event),
          C_T_twin = 1 - conc(lp0, s0$truth$T_event), C_individual = conc(lp, et))
print(pred, digits = 4); write.csv(data.frame(quantity = names(pred), value = pred), "output/twin_prediction.csv", row.names = FALSE)

# Figure 2a
cols <- c("Z1", "Z2", "Z3", "time", "status")
big <- rbind(cbind(simulate(w_AG, n = 20000, seed = 1)$data[, cols], w = "AG"),
             cbind(simulate(twin(w_AG, info = "Z"), n = 20000, seed = 2)$data[, cols], w = "AG0"))
cat("stratified log-rank p =", 1 - pchisq(survdiff(Surv(time, status) ~ w + strata(Z1), big)$chisq, 1), "\n")
km <- do.call(rbind, lapply(split(big, list(big$w, big$Z1)), function(q) {
  x <- summary(survfit(Surv(time, status) ~ 1, q), times = seq(0, 4.95, 0.03), extend = TRUE)
  data.frame(w = q$w[1], Z1 = q$Z1[1], t = x$time, S = x$surv)
}))
write.csv(km, "output/twin_km.csv", row.names = FALSE)
