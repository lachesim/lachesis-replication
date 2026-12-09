# The worlds of the paper (instances A and B), built with lachesim.
# Sourced by every script in scripts/.

library(lachesim)

# Causes shared by both instances: Z1 binary (thresholded latent normal),
# Z2 and Z3 standard normal; latent correlations 0.2 (Z1, Z2), 0.3 (Z1, Z3), 0.3 (Z2, Z3).
cause_cor <- matrix(c(1.0, 0.2, 0.3,
                      0.2, 1.0, 0.3,
                      0.3, 0.3, 1.0), 3)
cause_R2 <- c(Z1 = 0.15, Z2 = 0.10, Z3 = 0.10)

# Instance B: log-logistic hazards in peak coordinates (M02) ------------------------
make_world_B <- function(precision = 1) {
  pop <- population(mean = c(log_tpk = 0, log_hpk = log(1.5)),
                    sd = c(log_tpk = 0.5, log_hpk = 0.4), cor = -0.3)
  cz <- causes(Z1 = cause_binary(0.4), Z2 = cause_normal(), Z3 = cause_normal(), cor = cause_cor,
               direction = list(Z1 = c(log_tpk = 1, log_hpk = -1), Z2 = c(log_hpk = 1),
                                Z3 = c(log_tpk = 1, log_hpk = 1)),
               R2 = cause_R2)
  ind <- indicators(
    time   = indicator(direction = c(log_tpk = 1), reliability = 0.6),
    height = indicator(direction = c(log_hpk = 1), reliability = 0.6),
    shape  = indicator(direction = c(log_tpk = 1, log_hpk = 1), reliability = 0.4),
    aggr   = indicator(direction = c(log_tpk = -1, log_hpk = 1), reliability = 0.4),
    nuis1  = indicator(nuisance = 0.5),
    nuis2  = indicator(direction = c(log_hpk = 1), reliability = 0.2, nuisance = 0.4),
    noise1 = indicator(), noise2 = indicator())
  world(mech(2), pop, cz, ind, censoring(tau = 5, share = 0.3), precision = precision)
}

# Instance A: Weibull hazards with a random level (M01) -----------------------------
mean_A <- c(eta = log(log(2)), nu = log(0.5))   # typical median event time 1, shape 1.5

indicators_A <- function() indicators(
  features = list(level = feat_logh(1), cum = feat_logH(3), accel = feat_coord("nu")),
  level  = indicator(direction = c(level = 1), reliability = 0.6),
  cum    = indicator(direction = c(cum = 1), reliability = 0.6),
  accel  = indicator(direction = c(accel = 1), reliability = 0.4),
  nuis1  = indicator(nuisance = 0.5),
  nuis2  = indicator(direction = c(level = 1), reliability = 0.2, nuisance = 0.4),
  noise1 = indicator(), noise2 = indicator())

# A-2d: bivariate Gaussian residual; Z3 along (1, 1). The indicators are calibrated here.
make_world_A2d <- function() {
  cz <- causes(Z1 = cause_binary(0.4), Z2 = cause_normal(), Z3 = cause_normal(), cor = cause_cor,
               direction = list(Z1 = c(eta = 1), Z2 = c(eta = 1), Z3 = c(eta = 1, nu = 1)), R2 = cause_R2)
  world(mech(1), population(mean_A, c(eta = 0.8, nu = 0.3)), cz, indicators_A(), censoring(tau = 5, share = 0.3))
}

# One-dimensional worlds: nu fixed, residual of eta from `family`; all causes along eta;
# the instrument of A-2d is reused, so the four worlds share one measurement model.
make_world_A1 <- function(family, instrument = w_A2d) {
  cz <- causes(Z1 = cause_binary(0.4), Z2 = cause_normal(), Z3 = cause_normal(), cor = cause_cor,
               direction = list(Z1 = c(eta = 1), Z2 = c(eta = 1), Z3 = c(eta = 1)), R2 = cause_R2)
  world(mech(1), population(mean_A, c(eta = 0.8, nu = 0), residual = c(eta = family)), cz, indicators_A(),
        censoring(tau = 5, share = 0.3), instrument_from = instrument)
}

w_B   <- make_world_B()
w_A2d <- make_world_A2d()
w_APS <- make_world_A1("pstable")
w_AG  <- make_world_A1("loggamma")
w_ALN <- make_world_A1("gaussian")
worlds_A <- list(`A-PS` = w_APS, `A-G` = w_AG, `A-LN` = w_ALN, `A-2d` = w_A2d)
