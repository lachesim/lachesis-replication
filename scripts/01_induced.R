# 01_induced.R -- Section 6.1: population relationships are induced, not specified.
# Observable hazard ratio and time ratio of the binary cause Z1, from the oracle,
# given X = Z and X = (Z, W), in A-PS, A-G, A-LN and B.
# Reference profile: z2 = z3 = 0 and W at its population mean (mean of a sample
# of 2e5); Z1 = 1 is compared with Z1 = 0.
# Output: output/values_induced.tex, output/induced_compare.csv,
#         output/induced_hr_curves.csv, output/induced_B_time_ratio.csv

source("R/worlds.R")
source("R/macros.R")
dir.create("output", showWarnings = FALSE)

# Reference profiles z1 = 1 and z1 = 0, with W at its population mean.
profiles <- function(w, seed = 20261207) {
  s <- simulate(w, n = 2e5, seed = seed)
  wn <- grep("^W[0-9]+$", names(s$data), value = TRUE)
  wbar <- colMeans(s$data[, wn])
  data.frame(Z1 = c(1, 0), Z2 = 0, Z3 = 0, as.list(wbar))
}

## Instance A ------------------------------------------------------------------------
tA <- seq(0.1, 5, by = 0.1)
curvesA <- list(); summA <- list()
for (nm in c("A-PS", "A-G", "A-LN")) {
  w <- worlds_A[[nm]]
  nd <- profiles(w)
  hr <- sapply(c("Z", "ZW"), function(I) { o <- oracle(w, I, tA, newdata = nd); o$h[1, ] / o$h[2, ] })
  curvesA[[nm]] <- data.frame(world = nm, t = tA, hr_Z = hr[, "Z"], hr_ZW = hr[, "ZW"])
  summA[[nm]] <- data.frame(world = nm, hrZ_min = min(hr[, "Z"]), hrZ_max = max(hr[, "Z"]),
                            hrZW_min = min(hr[, "ZW"]), hrZW_max = max(hr[, "ZW"]))
}
summA <- do.call(rbind, summA)
b1 <- w_APS$derived$effects$B["eta", "Z1"]
alpha <- w_APS$derived$residual$par$alpha

## Instance B ------------------------------------------------------------------------
tB <- seq(0.05, 5, by = 0.05)
ndB <- profiles(w_B)[2:1, ]                     # row 1: z1 = 0, row 2: z1 = 1
oZ <- oracle(w_B, "Z", tB, newdata = ndB)
oZW <- oracle(w_B, "ZW", tB, newdata = ndB)
hrBZ <- oZ$h[2, ] / oZ$h[1, ]; hrBZW <- oZW$h[2, ] / oZW$h[1, ]
# quadrature: hazard ratios against a 120 x 120 Gauss-Hermite rule
oZ120 <- oracle(w_B, "Z", tB, newdata = ndB, control = oracle_control(n_gh = 120), accuracy = FALSE)
gh_diff <- max(abs(oZ120$h[2, ] / oZ120$h[1, ] - hrBZ))
# time ratio Q1(p) / Q0(p) at survival probabilities p
aft <- exp(w_B$derived$effects$B["log_tpk", "Z1"])
tf <- exp(seq(log(1e-3), log(200), length.out = 4000))
qinv <- function(S, p) exp(stats::approx(rev(S), rev(log(tf)), xout = p)$y)
p <- seq(0.95, 0.05, by = -0.01)
fZ <- oracle(w_B, "Z", tf, newdata = ndB, accuracy = FALSE)$S
fZW <- oracle(w_B, "ZW", tf, newdata = ndB, accuracy = FALSE)$S
trB <- data.frame(p = p, tr_Z = qinv(fZ[2, ], p) / qinv(fZ[1, ], p), tr_ZW = qinv(fZW[2, ], p) / qinv(fZW[1, ], p))
# exactness of the AFT given Z: max |S*(t | z1 = 1) - S*(t / aft | z1 = 0)|
err_aft <- max(abs(oracle(w_B, "Z", tB, newdata = ndB[2, ], accuracy = FALSE)$S -
                   oracle(w_B, "Z", tB / aft, newdata = ndB[1, ], accuracy = FALSE)$S))
# shift of the posterior mean of Theta caused by Z1 at fixed W
pm <- oracle(w_B, "ZW", 1, newdata = ndB, accuracy = FALSE)$post_mean
dsh <- pm[2, c("log_tpk", "log_hpk")] - pm[1, c("log_tpk", "log_hpk")]
bB <- w_B$derived$effects$B[, "Z1"]
shift_angle <- acos(sum(dsh * c(1, -1)) / sqrt(sum(dsh^2) * 2)) * 180 / pi
shift_len <- sqrt(sum(dsh^2) / sum(bB^2))

## Macros ----------------------------------------------------------------------------
g <- function(nm, col) summA[summA$world == nm, col]
vals <- c(
  vinHRind = fmt(exp(b1), 2),
  vinPSZ = fmt(exp(alpha * b1), 3),
  vinPSZWlo = fmt(g("A-PS", "hrZW_min"), 2), vinPSZWhi = fmt(g("A-PS", "hrZW_max"), 2),
  vinGZlo = fmt(g("A-G", "hrZ_min"), 2), vinLNZlo = fmt(g("A-LN", "hrZ_min"), 2),
  vinGZWlo = fmt(min(g("A-G", "hrZW_min"), g("A-LN", "hrZW_min")), 2),
  vinGZWhi = fmt(max(g("A-G", "hrZW_max"), g("A-LN", "hrZW_max")), 2),
  vinAFT = fmt(aft, 3), vinAFTerr = fmt_pow10(max(err_aft, 1e-16)),
  vinBHRZlo = fmt(min(hrBZ), 2), vinBHRZhi = fmt(max(hrBZ), 2),
  vinTRZWlo = fmt(min(trB$tr_ZW), 3), vinTRZWhi = fmt(max(trB$tr_ZW), 3),
  vinShiftAngle = fmt(shift_angle, 1), vinShiftLen = fmt(shift_len, 2),
  vinGHdiff = fmt_pow10(gh_diff), vinTmaxA = "5")
write_macros(vals, "output/values_induced.tex", "Section 6.1 induced relationships (scripts/01_induced.R)")
write.csv(rbind(do.call(rbind, curvesA), data.frame(world = "B", t = tB, hr_Z = hrBZ, hr_ZW = hrBZW)),
          "output/induced_hr_curves.csv", row.names = FALSE)
write.csv(trB, "output/induced_B_time_ratio.csv", row.names = FALSE)

cmp <- compare_macros(vals)
write.csv(cmp, "output/induced_compare.csv", row.names = FALSE)
cat(sprintf("%d macros; %d identical to the paper (v0.18).\n", nrow(cmp), sum(cmp$same)))
print(cmp[!cmp$same, ], row.names = FALSE)
cat(sprintf("A-PS given Z: hazard ratio range %.6f-%.6f (theory exp(alpha b1) = %.6f)\n",
            g("A-PS", "hrZ_min"), g("A-PS", "hrZ_max"), exp(alpha * b1)))
