# Learners used in the knob experiments. Each takes training data, test data and a time
# grid and returns an n_test x length(times) matrix of predicted survival probabilities.
library(survival)

.step <- function(tt, S, times) S[, findInterval(times, tt) + 1L, drop = FALSE]   # S has a leading column of 1
.fml <- function(v, env = parent.frame()) {                  # env: where the training data live
  stats::as.formula(paste("Surv(time, status) ~", paste(v, collapse = " + ")), env = env)
}

fit_cox <- function(train, test, v, times) {
  m <- coxph(.fml(v), data = train, ties = "breslow", x = FALSE)
  bh <- basehaz(m, centered = TRUE)
  lp <- predict(m, newdata = test, type = "lp")               # centred at the training means
  .step(bh$time, cbind(1, exp(-outer(exp(lp), bh$hazard))), times)
}
fit_aft <- function(dist) function(train, test, v, times) {
  m <- survreg(.fml(v), data = train, dist = dist)
  z <- outer(-predict(m, newdata = test, type = "lp"), log(times), "+") / m$scale
  if (dist == "loglogistic") 1 / (1 + exp(z)) else exp(-exp(z))
}
fit_rsf <- function(train, test, v, times) {
  m <- randomForestSRC::rfsrc(.fml(v), data = train[, c("time", "status", v)], ntree = 300, nodesize = 15,
                              ntime = 100, importance = "none")
  p <- predict(m, newdata = test[, v, drop = FALSE])
  .step(p$time.interest, cbind(1, p$survival), times)
}
learners <- list(Cox = fit_cox, `AFT log-logistic` = fit_aft("loglogistic"),
                 `AFT Weibull` = fit_aft("weibull"), RSF = fit_rsf)
