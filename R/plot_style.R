# Shared figure style for the paper figures (base R graphics, PDF output).

col_world <- c(`A-PS` = "#7B2D8E", `A-G` = "#1F5FA8", `A-LN` = "#4C9A8F")
col_dark <- "#333333"; col_ref <- "#888888"; col_grid <- "#CCCCCC"

# Open a PDF device with the common settings; returns invisibly.
fig_open <- function(file, width = 6.5, height = 5.2) {
  grDevices::pdf(file, width = width, height = height, family = "Helvetica", useDingbats = FALSE)
  graphics::par(mgp = c(2.1, 0.55, 0), tcl = -0.3, las = 1, cex.axis = 0.8, cex.lab = 0.95,
                bty = "l", lend = 1)
}

# Panel letter (bold, top left, outside the plot region) and title.
panel_head <- function(letter, title) {
  graphics::mtext(letter, side = 3, line = 1.1, adj = -0.2, font = 2, cex = 1)
  graphics::mtext(title, side = 3, line = 1.1, adj = 0, cex = 0.85)
}

# Spread label positions so that neighbours are at least `gap` apart (keeps order).
spread_labels <- function(y, gap) {
  o <- order(y); z <- y[o]
  for (i in seq_along(z)[-1]) z[i] <- max(z[i], z[i - 1] + gap)
  shift <- (mean(y[o]) - mean(z)); z <- z + shift
  out <- y; out[o] <- z; out
}
