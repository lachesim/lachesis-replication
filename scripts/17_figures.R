# 17_figures.R -- Figures 2, 3, 4 and S2 of the paper, in base R graphics.
# Run from the project root after 06_equiv.R, 12_demo.R, 15_frailty_twin.R and 16_two_worlds.R.
# Output: output/fig_twin.png, output/fig_worlds.png, output/fig_sources.png, output/fig_sources_het.png
O <- "output/"
BLUE <- "#1F5FA8"; RED <- "#C0501A"; GREY <- "#6B6B6B"
lw <- function(pt) pt * 96 / 72                  # line width in points -> R lwd
alpha <- function(col, a) adjustcolor(col, alpha.f = a)

open_png <- function(file, w, h) {
  png(file.path(O, file), width = w, height = h, units = "in", res = 400, pointsize = 9)
  par(mgp = c(2.1, 0.55, 0), tcl = -0.3, las = 1, bty = "l", cex.axis = 7 / 9, cex.lab = 1,
      xaxs = "i", yaxs = "i")
}
panel <- function(xlim, ylim, xlab, ylab, main, letter, dx = 0.03, xat = NULL, xlabels = TRUE) {
  plot.new(); plot.window(xlim, ylim)
  if (is.null(xat)) axis(1) else axis(1, at = xat, labels = xlabels)
  axis(2); box(bty = "l")
  # a vertical phantom gives every title the same baseline, with or without plotmath
  main <- if (is.character(main)) bquote(.(main) * vphantom("Agy")) else bquote(.(main[[1]]) * vphantom("Agy"))
  title(xlab = xlab, ylab = ylab)
  title(main = main, adj = 0, line = 0.7, font.main = 1, cex.main = 1)
  mtext(letter, side = 3, line = 0.7, at = grconvertX(dx, "nfc", "user"), adj = 0, font = 2, cex = 10 / 9)
}

## Figure 2: frailty world and its degenerate twin -----------------------------------------
fig_twin <- function() {
  km <- read.csv(file.path(O, "twin_km.csv"))
  p <- with(read.csv(file.path(O, "twin_par.csv")), setNames(val, par))
  fits <- read.csv(file.path(O, "demo64_frailty_fits.csv"))
  open_png("fig_twin.png", 7, 5)
  par(mfrow = c(2, 2), mar = c(3.4, 3.6, 2.2, 0.8))

  panel(c(0, 5), c(0, 1.02), "Time", "Survival probability", "Observed data: identical", "a")
  for (z in 0:1) {
    q <- km[km$w == "AG" & km$Z1 == z, ];  lines(q$t, q$S, col = BLUE, lwd = lw(2.6))
    q <- km[km$w == "AG0" & km$Z1 == z, ]; lines(q$t, q$S, col = RED, lwd = lw(1.4), lty = "33")
  }
  text(1.75, 0.47, expression(italic(z)[1] == 0), adj = c(0, 0)); text(0.12, 0.16, expression(italic(z)[1] == 1), adj = c(0, 0))
  legend("topright", c("Frailty world", "Degenerate twin"), col = c(BLUE, RED), lwd = lw(c(2.6, 1.4)),
         lty = c("solid", "33"), bty = "n", seg.len = 2.5)

  t <- seq(0.01, 5, length.out = 300)
  H0 <- exp(p[["b0"]]) * t^p[["k"]]; base <- p[["k"]] * t^(p[["k"]] - 1) * exp(p[["b0"]]); v <- p[["v"]]
  panel(c(0, 5), c(0, 5.6), "Time", "Individual hazard", expression("Individual hazards at " * italic(z) == 0 * ": different"), "b")
  for (g in qgamma((0:39 + 0.5) / 40, shape = 1 / v, scale = v)) lines(t, base * g, col = alpha(BLUE, 0.55), lwd = lw(0.5))
  lines(t, base / (1 + v * H0), col = RED, lwd = lw(2.2), lty = "42")
  legend("topleft", c("Frailty world: 40 individuals", "Twin: every individual"), col = c(alpha(BLUE, 0.55), RED),
         lwd = lw(c(0.5, 2.2)), lty = c("solid", "42"), bty = "n", seg.len = 2.5)

  b1 <- exp(p[["b1"]])
  panel(c(0, 5), c(1, 2.05), "Time", expression("Individual hazard ratio of " * italic(z)[1]), "Individual hazard ratio: different", "c")
  abline(h = b1, col = BLUE, lwd = lw(2.2))
  lines(t, b1 * (1 + v * H0) / (1 + v * H0 * b1), col = RED, lwd = lw(2.2), lty = "42")
  text(4.9, 1.92, "Frailty world", col = BLUE, adj = c(1, 0))
  text(2.1, 1.46, "Twin (also the population\nhazard ratio in both worlds)", col = RED, adj = c(0, 0))

  br <- seq(0, 0.54, by = 0.03)
  cnt <- function(x) tabulate(findInterval(x[x >= 0 & x <= max(br)], br, rightmost.closed = TRUE), length(br) - 1)
  cA <- cnt(fits$v[fits$world == "AG"]); c0 <- cnt(fits$v[fits$world == "AG0"])
  panel(c(-0.02, 0.56), c(0, 70), "Estimated frailty variance", "Samples (of 200)", "Same estimates, different truth", "d")
  rect(head(br, -1), 0, br[-1], cA, col = alpha(BLUE, 0.35), border = NA)
  lines(rep(br, each = 2), c(0, rep(c0, each = 2), 0), col = RED, lwd = lw(1.6))
  par(xpd = NA)
  for (k in 1:2) {
    x <- c(v, 0)[k]; col <- c(BLUE, RED)[k]
    points(x, 46, pch = 25, col = col, bg = col, cex = 1.3); text(x + 0.018, 46, "True value", col = col, adj = c(0, 0.5))
  }
  par(xpd = FALSE)
  legend("topright", c("Estimates, frailty world", "Estimates, twin"), fill = c(alpha(BLUE, 0.35), NA),
         border = c(NA, RED), bty = "n")
  dev.off()
}

## Figure 3: individual and population hazards in the two worlds -----------------------------
fig_worlds <- function() {
  I <- read.csv(file.path(O, "worlds_individuals.csv")); N <- read.csv(file.path(O, "worlds_one.csv"))
  ttl <- c(A = "World A: every hazard rises", B = "World B: every hazard rises, then falls")
  open_png("fig_worlds.png", 7, 5)
  par(mfrow = c(2, 2), mar = c(3.4, 3.6, 2.2, 0.8))
  for (w in c("A", "B")) {
    one <- N[N$world == w, ]; Iw <- I[I$world == w, ]
    panel(c(0, 5), c(0, 5.5), "Time", "Hazard", ttl[[w]], c(A = "a", B = "b")[[w]])
    for (id in unique(Iw$id)) with(Iw[Iw$id == id, ], lines(t, h, col = alpha(BLUE, 0.55), lwd = lw(0.6)))
    lines(one$t, one$pop, col = RED, lwd = lw(2.4))
    if (w == "B") legend("topright", c("40 individuals", "Population hazard"), col = c(alpha(BLUE, 0.55), RED),
                         lwd = lw(c(0.6, 2.4)), bty = "n", seg.len = 2.5)
  }
  for (w in c("A", "B")) {
    one <- N[N$world == w, ]
    panel(c(0, 5), c(0, 4.2), "Time", "Hazard", paste0("World ", w, ": one individual"), c(A = "c", B = "d")[[w]])
    lines(one$t, one$truth, col = BLUE, lwd = lw(2.2)); lines(one$t, one$pop, col = RED, lwd = lw(1.8))
    lines(one$t, one$Z, col = GREY, lwd = lw(1.6), lty = "11"); lines(one$t, one$ZW, col = "black", lwd = lw(1.6), lty = "41")
    if (w == "B") legend("topright", legend = c("Own hazard", "Oracle, no covariates",
                         expression("Oracle given " * italic(Z)), expression("Oracle given (" * italic(Z) * ", " * italic(W) * ")")),
                         col = c(BLUE, RED, GREY, "black"), lwd = lw(c(2.2, 1.8, 1.6, 1.6)),
                         lty = c("solid", "solid", "11", "41"), bty = "n", seg.len = 2.5)
  }
  dev.off()
}

## Figure 4 and S2: sources of error and the favoured model ---------------------------------
fig_sources <- function(knob, xlab, labs, file, y1, y2, loc) {
  raw <- read.csv(file.path(O, "demo_raw.csv")); info <- read.csv(file.path(O, "demo_info.csv"))
  raw <- raw[raw$n == 500 & raw$knob == knob, ]; raw$d <- raw$dist * 1000
  summ <- function(w, l) {
    s <- raw[raw$world == w & raw$learner == l, ]
    m <- tapply(s$d, s$value, mean); se <- tapply(s$d, s$value, function(x) sd(x) / sqrt(length(x)))
    list(mean = m[order(as.numeric(names(m)))], se = se[order(as.numeric(names(se)))])
  }
  i <- info[info$knob == knob & info$world == "B", ]; i <- i[order(i$value), ]
  xs <- 0:5
  open_png(file, 7.1, 2.55)
  par(mfrow = c(1, 3), mar = c(3.4, 3.6, 2.2, 0.6))
  ax <- function(ylab, ylim, main, letter) {
    panel(c(-0.3, 5.3), ylim, xlab, ylab, main, letter, xat = xs, xlabels = labs)
  }
  ax("Error (\u00d7 1000)", c(0, y1), "World B: source of error", "a")
  cb <- summ("B", "Cox")
  lines(xs, i$missing * 1000, lwd = lw(1.6)); points(xs, i$missing * 1000, pch = 21, bg = "white", cex = 1.1)
  lines(xs, cb$mean, col = RED, lwd = lw(1.6), lty = "42"); points(xs, cb$mean, pch = 15, col = RED, cex = 0.9)
  legend(loc, c("Missing information", "Excess error, Cox"), col = c("black", RED), lwd = lw(1.6),
         lty = c("solid", "42"), pch = c(21, 15), pt.bg = "white", bty = "n", seg.len = 2.5)
  for (w in c("A", "B")) {
    ax("Excess error (\u00d7 1000)", c(0, y2), paste0("World ", w, ": excess error"), c(A = "b", B = "c")[[w]])
    for (k in 1:2) {
      l <- c("Cox", "AFT log-logistic")[k]; col <- c(RED, BLUE)[k]; z <- summ(w, l)
      segments(xs, z$mean - 2 * z$se, xs, z$mean + 2 * z$se, col = col, lwd = lw(1))
      lines(xs, z$mean, col = col, lwd = lw(1.6), lty = c("42", "solid")[k])
      points(xs, z$mean, pch = c(15, 16)[k], col = col, cex = 0.9)
    }
    if (w == "A") legend("topleft", c("Cox", "Log-logistic AFT"), col = c(RED, BLUE), lwd = lw(1.6),
                         lty = c("42", "solid"), pch = c(15, 16), bty = "n", seg.len = 2.5)
  }
  dev.off()
}

fig_twin()
fig_worlds()
fig_sources("information", expression("Information in " * italic(W) * " (" * italic(c) * ")"),
            c("1/16", "1/4", "1", "4", "16", "64"), "fig_sources.png", 14, 8, "topright")
fig_sources("heterogeneity", expression("Heterogeneity (" * italic(s) * ")"),
            c("0.25", "0.5", "0.75", "1", "1.5", "2"), "fig_sources_het.png", 30, 11, "topleft")
