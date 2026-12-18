# 13_fig_demo.R -- Demonstration figure. Reads output/demo_raw.csv and output/demo_info.csv from 12_demo.R.
# Output: output/fig_demo.png (information dial) and output/fig_demo_het.png (heterogeneity dial, supplement)
raw <- read.csv("output/demo_raw.csv"); info <- read.csv("output/demo_info.csv")
r <- raw[raw$n == 500, ]; r$d <- 1000 * r$dist
lv <- c("Cox", "AFT log-logistic"); col <- c("#C0501A", "#1F5FA8"); pch <- c(15, 16); lty <- c(2, 1)
draw <- function(k, file, xl, lab, ymax, ymax_c) {
  v <- sort(unique(r$value[r$knob == k])); x <- log2(v)
  grDevices::png(file, width = 7.2, height = 2.6, units = "in", res = 400, type = "cairo"); on.exit(dev.off())
  par(mfrow = c(1, 3), mar = c(3.4, 3.4, 2.2, 0.6), mgp = c(2.1, 0.5, 0), tcl = -0.25, las = 1, bty = "l",
      cex = 0.75, cex.axis = 0.95, cex.lab = 1.05)
  ax <- function() { axis(1, x, FALSE); for (i in seq_along(x)) axis(1, x[i], lab[i], tick = FALSE, gap.axis = -1) }
  hd <- function(l, t) { mtext(l, 3, 0.6, adj = -0.16, font = 2, cex = 0.85); mtext(t, 3, 0.6, adj = 0, cex = 0.72) }
  for (w in c("A", "B")) {
    plot(NA, xlim = range(x), ylim = c(0, ymax), xaxt = "n", xlab = xl, ylab = "Distance to oracle (x 1000)"); ax()
    for (j in 1:2) { q <- r[r$knob == k & r$world == w & r$learner == lv[j], ]
      m <- tapply(q$d, q$value, mean); s <- tapply(q$d, q$value, sd) / sqrt(table(q$value))
      arrows(x, m - 2 * s, x, m + 2 * s, length = 0, col = col[j])
      lines(x, m, type = "o", col = col[j], pch = pch[j], lty = lty[j], lwd = 1.5) }
    if (w == "A") legend("topleft", c("Cox", "Log-logistic AFT"), col = col, pch = pch, lty = lty, lwd = 1.5, bty = "n")
    hd(if (w == "A") "a" else "b", if (w == "A") "World A: monotone hazards" else "World B: single-peaked hazards")
  }
  q <- info[info$knob == k & info$world == "B", ]; q <- q[order(q$value), ]
  z <- r[r$knob == k & r$world == "B" & r$learner == "Cox", ]
  plot(x, 1000 * q$missing, type = "o", pch = 1, lwd = 1.8, ylim = c(0, ymax_c), xaxt = "n", xlab = xl, ylab = "Error (x 1000)"); ax()
  lines(x, tapply(z$d, z$value, mean), type = "o", pch = 15, lty = 2, lwd = 1.5, col = col[1])
  legend(if (k == "information") "topright" else "topleft", c("Missing information", "Cox: model error"),
         col = c("black", col[1]), pch = c(1, 15), lty = 1:2, lwd = 1.5, bty = "n")
  hd("c", "World B: source of error")
}
draw("information", "output/fig_demo.png", "Information in W (c)", c("1/16", "1/4", "1", "4", "16", "64"), 8, 14.5)
draw("heterogeneity", "output/fig_demo_het.png", "Heterogeneity (SD multiplier s)", c("0.25", "0.5", "0.75", "1", "1.5", "2"), 11, 30)
