# 08_fig5_dial.R -- Figure 5 (fig_dial_B.pdf): information dial in instance B.
# Reads output/dial_B.csv and output/dial_B_ref.csv from 03_dial.R.
# Output: output/fig_dial_B.pdf

source("R/plot_style.R")

res <- read.csv("output/dial_B.csv")
ref <- read.csv("output/dial_B_ref.csv")
col_W <- "#1F5FA8"; col_ZW <- "#2E8B57"; col_Z <- "#C0501A"; col_l2 <- "#7B2D8E"
lc <- log2(sort(unique(res$c)))
at <- c(-4, -2, 0, 2, 4, 6); lab <- c("1/16", "1/4", "1", "4", "16", "64")
intr <- res$intrinsic[1]
irr <- function(I) { d <- res[res$info == I, ]; d <- d[order(d$c), ]; d$intrinsic + d$missing }
ref_irr <- function(I) ref$intrinsic[ref$info == I] + ref$missing_mux[ref$info == I]

fig_open("output/fig_dial_B.pdf", width = 6.8, height = 3.2)
par(mfrow = c(1, 2), mar = c(3.3, 4.6, 2.6, 1.2), mgp = c(3.1, 0.55, 0))

yl <- range(c(intr, irr("W"), irr("ZW"), ref_irr("none"), ref_irr("Z")))
yl <- yl + c(-0.15, 0.1) * diff(yl)
plot(NA, xlim = range(lc) + c(-0.4, 0.4), ylim = yl, xaxt = "n", xlab = "", ylab = "Irreducible Brier score")
axis(1, at = at, labels = lab)
title(xlab = expression("Information scale " * italic(c) * " (default " * italic(c) * " = 1)"), line = 2.1)
abline(v = 0, lty = 3, col = col_ref)
abline(h = ref_irr("none"), lty = 2, lwd = 1.6, col = "#777777")
abline(h = ref_irr("Z"), lty = 2, lwd = 1.6, col = col_Z)
abline(h = intr, lwd = 1.6)
lines(lc, irr("W"), col = col_W, lwd = 2, type = "o", pch = 16, cex = 0.7)
lines(lc, irr("ZW"), col = col_ZW, lwd = 2, type = "o", pch = 16, cex = 0.7)
text(max(lc) + 0.3, ref_irr("none"), expression(italic(X) == symbol("\306")), adj = c(1, -0.4), col = "#777777", cex = 0.75)
text(max(lc) + 0.3, ref_irr("Z"), expression(italic(X) == italic(Z)), adj = c(1, -0.4), col = col_Z, cex = 0.75)
text(lc[2] + 0.4, irr("W")[2] + 0.04 * diff(yl), expression(italic(X) == italic(W)), adj = 0, col = col_W, cex = 0.75)
text(lc[1] - 0.3, intr + 0.35 * (irr("ZW")[1] - intr), expression(italic(X) == "(" * italic(Z) * ", " * italic(W) * ")"),
     adj = 0, col = col_ZW, cex = 0.75)
text(max(lc) + 0.3, intr, expression("intrinsic: fixed by " * italic(P) * "(" * Theta * ")"), adj = c(1, 1.5), cex = 0.75)
panel_head("a", "Indicators remove only the missing part")

W <- res[res$info == "W", ]; W <- W[order(W$c), ]
par(mgp = c(2.3, 0.55, 0))
plot(NA, xlim = range(lc) + c(-0.4, 0.4), ylim = c(0.004, 1.1), log = "y", xaxt = "n", yaxt = "n",
     xlab = "", ylab = expression("Remaining variance share, " * italic(X) == italic(W)))
title(xlab = expression("Information scale " * italic(c)), line = 2.1)
axis(1, at = at, labels = lab); axis(2, at = c(0.01, 0.1, 1), labels = c("0.01", "0.1", "1"))
abline(v = 0, lty = 3, col = col_ref)
cc <- 2^seq(min(lc), max(lc), length.out = 200)
lam <- c(W$lambda1[W$c == 1], W$lambda2[W$c == 1])
lines(log2(cc), 1 / (1 + cc * lam[1]), col = col_W, lwd = 1.6)
lines(log2(cc), 1 / (1 + cc * lam[2]), col = col_l2, lwd = 1.6)
points(lc, W$rem_dir1, col = col_W, pch = 21, bg = "white", lwd = 1.5, cex = 0.8)
points(lc, W$rem_dir2, col = col_l2, pch = 21, bg = "white", lwd = 1.5, cex = 0.8)
text(4.5, 1 / (1 + 16 * lam[2]) * 1.3, expression(lambda[2]), col = col_l2, adj = 0, cex = 0.85)
text(4.5, 1 / (1 + 16 * lam[1]) * 0.38, expression(lambda[1]), col = col_W, adj = 0, cex = 0.85)
text(-3.6, 0.02, expression("lines: " * 1 / (1 + italic(c) * lambda[italic(k)])), adj = 0, cex = 0.72)
text(-3.6, 0.012, expression("points: computed from " * mu[italic(x)]), adj = 0, cex = 0.72)
panel_head("b", "The spectrum predicts what is revealed")
invisible(dev.off())
cat("Wrote output/fig_dial_B.pdf\n")
