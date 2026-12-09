# 06_equiv.R -- Section 6 / Figure 1: world A-G (gamma frailty on the level) and
# its equivalent twin A-G0 given the causes, which draws T from S*(t | z).
# Both produce (Z, T~, delta) with the same law; their mechanism truth differs.
# A gamma-frailty Weibull model (the analyst's method, as in the prototype) is
# fitted to R samples from each world.
# Output: output/values_equiv.tex, output/equiv_compare.csv, output/demo64_frailty_fits.csv

source("R/worlds.R")
source("R/macros.R")
library(survival)
dir.create("output", showWarnings = FALSE)

tw_AG <- twin(w_AG, info = "Z")             # A-G0
cols <- c("Z1", "Z2", "Z3", "time", "status")
sim_AG  <- function(n, seed) simulate(w_AG, n = n, seed = seed)$data[, cols]
sim_AG0 <- function(n, seed) simulate(tw_AG, n = n, seed = seed)$data[, cols]

## Same law: large samples, log-rank test of world stratified by Z1 -----------------
nbig <- 20000
dAG <- sim_AG(nbig, 1); dAG0 <- sim_AG0(nbig, 2)
dd <- rbind(cbind(dAG, w = 0), cbind(dAG0, w = 1))
lr_p <- 1 - pchisq(survdiff(Surv(time, status) ~ w + strata(Z1), data = dd)$chisq, 1)
cens <- c(AG = mean(dAG$status == 0), AG0 = mean(dAG0$status == 0))

## Observable hazard ratio of Z1 at z2 = z3 = 0, at t = 5 -----------------------------
o <- oracle(w_AG, "Z", 5, newdata = data.frame(Z1 = c(1, 0), Z2 = 0, Z3 = 0), accuracy = FALSE)
hr_obs_end <- o$h[1, 1] / o$h[2, 1]

## Gamma-frailty Weibull fits (copied from the prototype) -----------------------------
negll <- function(par, d) {
  lam <- exp(par[1]); k <- exp(par[2]); beta <- par[3:5]; vv <- exp(par[6])
  lp <- drop(as.matrix(d[, c("Z1", "Z2", "Z3")]) %*% beta)
  Lam <- lam * exp(lp) * d$time^k
  logS <- -log1p(vv * Lam) / vv
  logh <- log(lam * k) + (k - 1) * log(d$time) + lp - log1p(vv * Lam)
  -sum(d$status * logh + logS)
}
fit_frailty <- function(d) {
  st <- c(log(0.5), log(1.2), 0, 0, 0, log(0.5))
  o <- optim(st, negll, d = d, method = "BFGS", control = list(maxit = 500, reltol = 1e-10))
  c(v = exp(o$par[6]), hr1 = exp(o$par[3]), kappa = exp(o$par[2]), conv = o$convergence)
}
R <- 200; n <- 2000
fits <- do.call(rbind, lapply(seq_len(R), function(r) {
  rbind(data.frame(rep = r, world = "AG",  t(fit_frailty(sim_AG(n, 1000 + r)))),
        data.frame(rep = r, world = "AG0", t(fit_frailty(sim_AG0(n, 2000 + r)))))
}))
write.csv(fits, "output/demo64_frailty_fits.csv", row.names = FALSE)
ok <- fits[fits$conv == 0, ]
m <- function(wd, col, f) f(ok[ok$world == wd, col])

## Macros ----------------------------------------------------------------------------
vals <- c(
  veqV = fmt(w_AG$derived$residual$par$v, 3),
  veqHRind = fmt(exp(w_AG$derived$effects$B["eta", "Z1"]), 2),
  veqHRobsEnd = fmt(hr_obs_end, 2),
  veqR = format(R), veqN = format(n), veqNbig = format(nbig),
  veqCens = fmt(100 * mean(cens), 0), veqLogrankP = fmt(lr_p, 2),
  veqVhatAG = fmt(m("AG", "v", mean), 3), veqVsdAG = fmt(m("AG", "v", sd), 3),
  veqVhatAGzero = fmt(m("AG0", "v", mean), 3), veqVsdAGzero = fmt(m("AG0", "v", sd), 3),
  veqHRhatAG = fmt(m("AG", "hr1", mean), 2), veqHRhatAGzero = fmt(m("AG0", "hr1", mean), 2))
write_macros(vals, "output/values_equiv.tex", "Section 6 equivalence demonstration (scripts/06_equiv.R)")

cmp <- compare_macros(vals)
write.csv(cmp, "output/equiv_compare.csv", row.names = FALSE)
cat(sprintf("%d macros; %d identical to the paper (v0.18).\n", nrow(cmp), sum(cmp$same)))
print(cmp[!cmp$same, ], row.names = FALSE)
cat(sprintf("converged fits: AG %d, AG0 %d; censored shares %.3f / %.3f\n",
            sum(ok$world == "AG"), sum(ok$world == "AG0"), cens[1], cens[2]))
