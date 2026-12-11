# 03_dial.R -- Section 6.2: information dial in instance B.
# P(Theta), causes, T and censoring are fixed; the indicator error covariance is
# divided by c (world precision c), so the information Lambda' Psi^-1 Lambda is
# multiplied by c with the allocation across directions unchanged. Common random
# numbers across c: the innovations of the c = 1 sample are reused.
# The missing-information term is E Var(S_Theta(t) | X) from the conditional
# mechanism distribution (missing_mux), time-averaged over (0, 5].
# Output: output/values_dial.tex, output/dial_compare.csv, output/dial_B.csv, output/dial_B_ref.csv

source("R/worlds.R")
source("R/macros.R")
dir.create("output", showWarnings = FALSE)

n_eval <- 1000
cvals <- c(1/16, 1/8, 1/4, 1/2, 1, 2, 4, 8, 16, 64)
s1 <- simulate(w_B, n = n_eval, seed = 20261205)
tgrid <- seq(0.1, 5, by = 0.1)

# Information spectrum at c = 1 (given no covariates) and its standardised eigenvectors
sp <- info_spectrum(w_B)
Sig <- w_B$design$population$Sigma
e <- eigen(Sig, symmetric = TRUE)
Sh <- e$vectors %*% diag(sqrt(e$values)) %*% t(e$vectors)
Shi <- solve(Sh)
V <- Shi %*% sp$directions
V <- sweep(V, 2, sqrt(colSums(V^2)), "/")      # unit eigenvectors in standardised coordinates

# Reference information sets that do not depend on c
ref <- brier_decompose(s1, info = c("none", "Z"), times = tgrid, method = "grid")$integrated
intrinsic <- ref$intrinsic[1]

rows <- list()
for (cc in cvals) {
  wc <- update(w_B, precision = cc)
  sc <- simulate(wc, innovations = s1$innovations)
  dec <- brier_decompose(sc, info = c("W", "ZW"), times = tgrid, method = "grid")$integrated
  for (I in c("W", "ZW")) {
    o <- oracle(sc, I, 1, accuracy = FALSE)
    rem <- sapply(1:2, function(k) {
      a <- as.vector(Shi %*% V[, k])                    # v' Sigma^-1/2 Theta has prior variance 1
      mean(apply(o$post_cov, 1, function(C) drop(t(a) %*% C %*% a)))
    })
    ins <- wc$derived$instrument
    lam_t <- ins$Lambda["time", "log_tpk"]
    rows[[length(rows) + 1]] <- data.frame(
      c = cc, info = I, lambda1 = cc * sp$values[1], lambda2 = cc * sp$values[2],
      rel_time = Sig[1, 1] * lam_t^2 / (Sig[1, 1] * lam_t^2 + ins$psi[["time"]] + ins$gamma[["time"]]^2),
      missing = dec$missing_mux[dec$info == I], missing_truth = dec$missing[dec$info == I],
      intrinsic = intrinsic, rem_dir1 = rem[1], rem_dir2 = rem[2])
  }
  cat(sprintf("c = %g done\n", cc))
}
res <- do.call(rbind, rows)
res$share_missing <- res$missing / (res$missing + res$intrinsic)
write.csv(res, "output/dial_B.csv", row.names = FALSE)
write.csv(ref, "output/dial_B_ref.csv", row.names = FALSE)

## Macros ----------------------------------------------------------------------------
sh_ref <- function(I) { m <- ref$missing_mux[ref$info == I]; m / (m + intrinsic) }
r1 <- function(I, col, cc = 1) res[res$c == cc & res$info == I, col]
W <- res[res$info == "W", ]
max_dev <- max(abs(c(W$rem_dir1 - 1 / (1 + W$lambda1), W$rem_dir2 - 1 / (1 + W$lambda2))))
vals <- c(
  vdlIntr = fmt(intrinsic, 4),
  vdlShNone = fmt(100 * sh_ref("none"), 1), vdlShZ = fmt(100 * sh_ref("Z"), 1),
  vdlShW = fmt(100 * r1("W", "share_missing"), 1), vdlShZW = fmt(100 * r1("ZW", "share_missing"), 1),
  vdlShWlo = fmt(100 * r1("W", "share_missing", 1/16), 1), vdlShWhi = fmt(100 * r1("W", "share_missing", 64), 2),
  vdlEigA = fmt(sp$values[1], 2), vdlEigB = fmt(sp$values[2], 2),
  vdlMaxDev = fmt_pow10(max_dev),
  vdlRelLo = fmt(r1("W", "rel_time", 1/16), 2), vdlRelHi = fmt(r1("W", "rel_time", 64), 2),
  vdlN = format(n_eval))
write_macros(vals, "output/values_dial.tex", "Section 6.2 information dial (scripts/03_dial.R)")

cmp <- compare_macros(vals)
write.csv(cmp, "output/dial_compare.csv", row.names = FALSE)
cat(sprintf("%d macros; %d identical to the paper (v0.18).\n", nrow(cmp), sum(cmp$same)))
print(cmp[!cmp$same, ], row.names = FALSE)
print(res[, c("c", "info", "share_missing", "rem_dir1", "rem_dir2", "rel_time")], digits = 3, row.names = FALSE)
