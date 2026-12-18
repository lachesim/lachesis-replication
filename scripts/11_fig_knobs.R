# 11_fig_knobs.R -- Figure of the knob pilot. Reads output/knobs_raw.csv and output/knobs_info.csv
# from 10_knobs.R. Output: output/fig_knobs.png, output/knobs_pairs.csv
raw <- read.csv("output/knobs_raw.csv"); info <- read.csv("output/knobs_info.csv")
raw$d <- 1000 * raw$dist; r <- raw[raw$n == min(raw$n), ]
lv <- c("AFT log-logistic", "AFT Weibull", "Cox", "RSF")
sty <- data.frame(row.names = lv, col = c("#1F5FA8", "#3A8F6A", "#C0501A", "#7B2D8E"), pch = c(16, 17, 15, 18), lty = c(1, 4, 2, 3))

# Paired differences RSF - Cox and log-logistic - Weibull (same training sets)
pr <- do.call(rbind, lapply(split(r, list(r$world, r$knob, r$value), drop = TRUE), function(q) {
  g <- function(a, b) { x <- q$d[q$learner == a][order(q$seed[q$learner == a])] - q$d[q$learner == b][order(q$seed[q$learner == b])]
                        c(mean(x), sd(x) / sqrt(length(x))) }
  a <- g("RSF", "Cox"); b <- g("AFT log-logistic", "AFT Weibull")
  data.frame(q[1, c("world", "knob", "value")], rsf_cox = a[1], se1 = a[2], ll_wb = b[1], se2 = b[2]) }))
write.csv(pr, "output/knobs_pairs.csv", row.names = FALSE); print(pr, digits = 3, row.names = FALSE)

grDevices::png("output/fig_knobs.png", width = 7.2, height = 4.9, units = "in", res = 400, type = "cairo")
par(mfrow = c(2, 3), mar = c(3.4, 3.4, 2.2, 0.6), oma = c(1.7, 0, 0, 0), mgp = c(2.1, 0.5, 0), tcl = -0.25, las = 1, bty = "l",
    cex = 0.75, cex.axis = 0.95, cex.lab = 1.05)
let <- 0
head_ <- function(t) { let <<- let + 1; mtext(letters[let], 3, 0.6, adj = -0.16, font = 2, cex = 0.85); mtext(t, 3, 0.6, adj = 0, cex = 0.72) }
for (k in c("information", "heterogeneity")) {
  v <- sort(unique(r$value[r$knob == k])); x <- log2(v)
  xl <- if (k == "information") "Information in W (c)" else "Heterogeneity (SD multiplier s)"
  lab <- if (k == "information") c("1/16", "1/4", "1", "4", "16", "64") else v
  for (w in c("A", "B")) {
    plot(NA, xlim = range(x), ylim = c(0, 10.5), xaxt = "n", xlab = xl, ylab = "Distance to oracle (x 1000)")
    axis(1, x, FALSE); for (i in seq_along(x)) axis(1, x[i], lab[i], tick = FALSE, gap.axis = -1); abline(v = 0, col = "#CCCCCC", lty = 3)
    for (l in lv) { q <- r[r$knob == k & r$world == w & r$learner == l, ]
      m <- tapply(q$d, q$value, mean); s <- tapply(q$d, q$value, sd) / sqrt(table(q$value))
      arrows(x, m - 2 * s, x, m + 2 * s, length = 0, col = sty[l, "col"])
      lines(x, m, type = "o", col = sty[l, "col"], pch = sty[l, "pch"], lty = sty[l, "lty"], lwd = 1.5) }
    head_(if (w == "A") "World A: monotone hazards" else "World B: single-peaked hazards")
  }
  q <- info[info$knob == k & info$world == "B", ]; q <- q[order(q$value), ]
  cx <- tapply(r$d[r$knob == k & r$world == "B" & r$learner == "Cox"], r$value[r$knob == k & r$world == "B" & r$learner == "Cox"], mean)
  yl <- c(0, if (k == "information") 13 else 28)
  plot(x, 1000 * q$missing, type = "o", pch = 1, lwd = 1.8, ylim = yl, xaxt = "n", xlab = xl, ylab = "Error (x 1000)")
  axis(1, x, FALSE); for (i in seq_along(x)) axis(1, x[i], lab[i], tick = FALSE, gap.axis = -1); abline(v = 0, col = "#CCCCCC", lty = 3)
  lines(x, cx, type = "o", pch = 15, lty = 2, lwd = 1.5, col = sty["Cox", "col"])
  legend(if (k == "information") "topright" else "topleft", c("Missing information", "Cox: distance to oracle"), col = c("black", sty["Cox", "col"]),
         pch = c(1, 15), lty = 1:2, lwd = 1.5, bty = "n", cex = 0.95)
  head_("World B: source of error")
}
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE); plot.new()
legend("bottom", lv, col = sty$col, pch = sty$pch, lty = sty$lty, lwd = 1.5, ncol = 4, text.width = 0.17, bty = "n", cex = 1)
invisible(dev.off())
