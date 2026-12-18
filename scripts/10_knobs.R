# 10_knobs.R -- Pilot: two worlds with knobs. How far is each learner from the oracle
# as one design factor is turned?
# World A = instance A-2d (monotone individual hazards), world B = instance B (single-peaked).
# Knobs: information  c (measurement error covariance / c; T does not change),
#        heterogeneity s (sd of every mechanism coordinate x s; cause R2 and indicator
#        reliabilities are held fixed, so the distribution of T changes).
# Distance = time-averaged mean of (S*_ZW - S_hat)^2 over (0, 5], the estimation term of the
# Brier decomposition. Learners use all of (Z, W). Common random numbers across knob settings.
# Output: output/knobs_raw.csv, output/knobs_info.csv
# Usage: Rscript scripts/10_knobs.R [reps] [cores]
source("R/worlds.R"); source("R/learners.R")
options(rf.cores = 1, mc.cores = 1)
a <- commandArgs(TRUE)
reps <- if (length(a) > 0) as.integer(a[1]) else 40L
cores <- if (length(a) > 1) as.integer(a[2]) else 2L
n_train <- 500; n_test <- 1000; n_big <- 10000; reps_big <- 2
times <- seq(0.1, 5, by = 0.1)
cvals <- 2^c(-4, -2, 0, 2, 4, 6); svals <- c(0.25, 0.5, 0.75, 1, 1.5, 2)

scale_sd <- function(w, s) {
  p <- w$design$population
  update(w, population = population(p$mean, p$sd * s, cor = p$cor))
}
base <- list(A = w_A2d, B = w_B)
grid <- rbind(expand.grid(world = c("A", "B"), knob = "information", value = cvals, stringsAsFactors = FALSE),
              expand.grid(world = c("A", "B"), knob = "heterogeneity", value = svals, stringsAsFactors = FALSE))

one <- function(i) {
  g <- grid[i, ]; w <- base[[g$world]]
  w <- if (g$knob == "information") update(w, precision = g$value) else scale_sd(w, g$value)
  te <- simulate(w, n = n_test, seed = 777)
  o <- oracle(te, "ZW", times, method = "grid", accuracy = FALSE)
  S <- o$S
  th <- as.matrix(te$truth[, w$design$population$coords])
  Si <- mech_survival(w$design$mech, times, th)
  v <- grep("^(Z|W)[0-9]+$", names(te$data), value = TRUE)
  run <- function(n, seed, which) {
    tr <- simulate(w, n = n, seed = seed, keep_innovations = FALSE)
    set.seed(seed)
    d <- sapply(which, function(k) mean((learners[[k]](tr$data, te$data, v, times) - S)^2))
    data.frame(g, n = n, seed = seed, learner = which, dist = d, row.names = NULL)
  }
  raw <- rbind(do.call(rbind, lapply(seq_len(reps), function(r) run(n_train, 1000 + r, names(learners)))),
               do.call(rbind, lapply(seq_len(reps_big), function(r) run(n_big, 5000 + r, names(learners)[1:3]))))
  cat(sprintf("%s %s %g done\n", g$world, g$knob, g$value), file = stderr())
  list(raw = raw, info = data.frame(g, intrinsic = mean(Si * (1 - Si)), missing = mean(o$varS), cens = mean(te$data$status == 0)))
}
t0 <- Sys.time()
res <- parallel::mclapply(seq_len(nrow(grid)), one, mc.cores = cores, mc.preschedule = FALSE)
bad <- vapply(res, inherits, logical(1), "try-error"); if (any(bad)) stop(res[[which(bad)[1]]])
write.csv(do.call(rbind, lapply(res, `[[`, "raw")), "output/knobs_raw.csv", row.names = FALSE)
write.csv(do.call(rbind, lapply(res, `[[`, "info")), "output/knobs_info.csv", row.names = FALSE)
cat(sprintf("done in %.1f min\n", as.numeric(Sys.time() - t0, units = "mins")))
