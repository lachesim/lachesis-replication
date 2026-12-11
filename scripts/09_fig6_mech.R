# 09_fig6_mech.R -- Figure 6 (fig_mech_B.pdf): (a, b) oracle peak time against the
# individual peak time in instance B; (c) univariate Harrell's C.
# Reads output/peak_B_individual.csv (04_peak.R) and output/mech_B_cindex.csv (02_mech.R).
# Output: output/fig_mech_B.pdf

source("R/plot_style.R")

pk <- read.csv("output/peak_B_individual.csv")
cB <- read.csv("output/mech_B_cindex.csv")

fig_open("output/fig_mech_B.pdf", width = 6.8, height = 3.2)
layout(matrix(1:3, 1), widths = c(1, 1, 1.25))
lim <- c(-1.9, 1.9)
scatter <- function(I, letter, title, left) {
  d <- pk[pk$info == I, ]
  par(mar = c(3.3, if (left) 3.6 else 1.2, 2.6, 0.6))
  plot(d$ind_log_t, d$orc_log_t, xlim = lim, ylim = lim, xaxs = "i", yaxs = "i", pch = 16, cex = 0.35,
       col = grDevices::adjustcolor(col_dark, 0.35), xlab = "Individual log peak time",
       ylab = if (left) "Log peak time, oracle hazard" else "", xaxt = "n", yaxt = "n")
  axis(1, at = -1:1); axis(2, at = -1:1, labels = left)
  abline(0, 1, lty = 2, col = col_ref, lwd = 1.3)
  sh <- mean(d$orc_log_t - d$ind_log_t); r <- cor(d$orc_log_t, d$ind_log_t)
  text(-1.75, 1.65, sprintf("mean shift %+.2f\ncorrelation %.2f", sh, r), adj = c(0, 1), cex = 0.75)
  panel_head(letter, title)
}
scatter("Z", "a", expression("Given " * italic(Z)), TRUE)
scatter("ZW", "b", expression("Given (" * italic(Z) * ", " * italic(W) * ")"), FALSE)

ord <- c("true_log_tpk", "W_time", "Z1", "true_log_hpk", "W_height", "Z2")
labs <- list(true_log_tpk = "true peak time", W_time = expression(italic(W)[time]),
             Z1 = expression(italic(Z)[1] * " (cause, time)"), true_log_hpk = "true peak height",
             W_height = expression(italic(W)[height]), Z2 = expression(italic(Z)[2] * " (cause, height)"))
cols <- c(rep("#2E7D5B", 3), rep("#B8860B", 3))
C <- cB$C[match(ord, cB$variable)]
par(mar = c(3.3, 7.6, 2.6, 0.8))
plot(NA, xlim = c(0.48, 0.72), ylim = c(0.5, 6.5), yaxt = "n", xlab = "Harrell's C (univariate)", ylab = "")
abline(v = 0.5, col = col_ref)
segments(0.5, 1:6, C, 1:6, col = cols, lwd = 1.8)
points(C, 1:6, pch = 16, col = cols, cex = 1.5)
for (k in 1:6) axis(2, at = k, labels = labs[[ord[k]]], tick = TRUE, cex.axis = 0.75)
panel_head("c", "C barely sees peak height")
invisible(dev.off())
cat("Wrote output/fig_mech_B.pdf\n")
