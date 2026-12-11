# 07_fig4_induced.R -- Figure 4 (fig_induced.pdf): population relationships
# induced by the same individual effect of Z1. Reads the curves written by
# 01_induced.R (run that script first).
# Output: output/fig_induced.pdf

source("R/worlds.R")
source("R/plot_style.R")

hr <- read.csv("output/induced_hr_curves.csv")
tr <- read.csv("output/induced_B_time_ratio.csv")
hr_ind <- exp(w_APS$derived$effects$B["eta", "Z1"])
aft <- exp(w_B$derived$effects$B["log_tpk", "Z1"])

fig_open("output/fig_induced.pdf", width = 6.5, height = 5.4)
par(mfrow = c(2, 2), mar = c(3.3, 3.6, 2.6, 2.6), oma = c(0, 0, 0, 0.5))

panel_A <- function(col, letter, title) {
  plot(NA, xlim = c(0, 5), ylim = c(1, 2), xaxs = "i", xlab = expression("Time " * italic(t)),
       ylab = expression("Hazard ratio of " * italic(Z)[1]))
  abline(h = hr_ind, lty = 2, col = col_ref)
  text(0.15, hr_ind + 0.06, "individual hazard ratio", adj = 0, col = "#666666", cex = 0.75)
  ends <- sapply(names(col_world), function(nm) tail(hr[hr$world == nm, col], 1))
  ylab <- spread_labels(ends, 0.09)
  for (nm in names(col_world)) {
    d <- hr[hr$world == nm, ]
    lines(d$t, d[[col]], col = col_world[[nm]], lwd = 2.2)
    text(5.05, ylab[[nm]], nm, adj = 0, col = col_world[[nm]], cex = 0.75, xpd = NA)
  }
  panel_head(letter, title)
}
panel_A("hr_Z", "a", expression("A, given " * italic(Z) * ": PH only under positive stable"))
panel_A("hr_ZW", "b", expression("A, given (" * italic(Z) * ", " * italic(W) * "): PH in no world"))

d <- hr[hr$world == "B", ]
plot(NA, xlim = c(0, 5), ylim = c(0.5, 1.1), xaxs = "i", xlab = expression("Time " * italic(t)),
     ylab = expression("Hazard ratio of " * italic(Z)[1]))
abline(h = 1, col = col_grid)
lines(d$t, d$hr_Z, col = col_dark, lwd = 2.2)
lines(d$t, d$hr_ZW, col = col_dark, lwd = 2.2, lty = 2)
text(2.5, 0.78, expression("given " * italic(Z)), cex = 0.8)
text(1.5, 1.05, expression("given (" * italic(Z) * ", " * italic(W) * ")"), cex = 0.8)
panel_head("c", "B: hazard ratio changes over time")

plot(NA, xlim = c(0, 1), ylim = c(1, 1.4), xaxs = "i", xlab = expression("Proportion with event, " * 1 - italic(S)^"*"),
     ylab = expression("Quantile time ratio of " * italic(Z)[1]))
abline(h = aft, lty = 2, col = col_ref)
text(0.06, aft + 0.025, "individual time ratio", adj = 0, col = "#666666", cex = 0.75)
lines(1 - tr$p, tr$tr_Z, col = col_dark, lwd = 2.2)
lines(1 - tr$p, tr$tr_ZW, col = col_dark, lwd = 2.2, lty = 2)
text(0.95, aft - 0.03, expression("given " * italic(Z)), adj = 1, cex = 0.8)
text(0.95, max(tr$tr_ZW) + 0.03, expression("given (" * italic(Z) * ", " * italic(W) * ")"), adj = 1, cex = 0.8)
panel_head("d", expression("B: exact AFT given " * italic(Z) * " only"))
invisible(dev.off())
cat("Wrote output/fig_induced.pdf\n")
