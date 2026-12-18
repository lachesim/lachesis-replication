# 16_two_worlds.R -- Section 4 and Supplement S5: individual and population hazards of worlds A and B.
# Output: output/worlds_individuals.csv, worlds_one.csv, worlds_summary.csv
source("R/worlds.R")
t <- seq(0.02, 5, 0.02); ind <- one <- sm <- list()
for (nm in c("A", "B")) {
  w <- if (nm == "A") w_A2d else w_B; cd <- w$design$population$coords
  s <- simulate(w, n = 1e5, seed = 31); th <- as.matrix(s$truth[, cd])
  q <- function(x) quantile(x, c(0.1, 0.5, 0.9), names = FALSE)
  f <- if (nm == "A") { k <- 1 + exp(th[, 2]); list(median_time = exp((log(log(2)) - th[, 1]) / k), shape = k) }
       else list(peak_time = exp(th[, 1]), peak_height = exp(th[, 2]), shape = 1 + exp(th[, 1] + th[, 2]))
  ph <- oracle(w, "none", t, newdata = s$data[1:2, ], accuracy = FALSE)$h[1, ]
  sm[[nm]] <- rbind(do.call(rbind, lapply(names(f), function(a) data.frame(world = nm, quantity = a, q10 = q(f[[a]])[1], q50 = q(f[[a]])[2], q90 = q(f[[a]])[3]))),
    data.frame(world = nm, quantity = "T_quartiles", t(setNames(quantile(s$truth$T_event, c(0.25, 0.5, 0.75), names = FALSE), c("q10", "q50", "q90")))),
    data.frame(world = nm, quantity = "population_peak(time,height)", q10 = t[which.max(ph)], q50 = max(ph), q90 = NA))
  ind[[nm]] <- do.call(rbind, lapply(1:40, function(i) data.frame(world = nm, id = i, t = t, h = as.vector(mech_hazard(w$design$mech, t, th[i, , drop = FALSE])))))
  # one individual per world, for illustration
  i <- if (nm == "A") which(th[, 1] > 0.35 & th[, 1] < 0.5 & abs(th[, 2] + 0.693) < 0.1)[1] else
                      which(th[, 1] < -0.45 & th[, 1] > -0.6 & th[, 2] > 0.75 & th[, 2] < 0.9)[1]
  os <- sapply(c("Z", "ZW"), function(I) oracle(w, I, t, newdata = s$data[c(i, i), ], accuracy = FALSE)$h[1, ])
  one[[nm]] <- data.frame(world = nm, t = t, truth = as.vector(mech_hazard(w$design$mech, t, th[i, , drop = FALSE])), pop = ph, os)
}
write.csv(do.call(rbind, ind), "output/worlds_individuals.csv", row.names = FALSE)
write.csv(do.call(rbind, one), "output/worlds_one.csv", row.names = FALSE)
sm <- do.call(rbind, sm); print(sm, digits = 3); write.csv(sm, "output/worlds_summary.csv", row.names = FALSE)
