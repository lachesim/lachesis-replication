# Helpers: format numbers as LaTeX macros and compare them with the paper's
# prototype values (proto/values_demo_v018.tex, paper draft v0.18).

fmt <- function(x, digits) formatC(x, format = "f", digits = digits)

# 3.2e-5 -> "3\\times10^{-5}"; 1e-16 -> "10^{-16}"
fmt_pow10 <- function(x) {
  e <- floor(log10(x)); m <- round(x / 10^e)
  if (m == 10) { m <- 1; e <- e + 1 }
  if (m == 1) sprintf("10^{%d}", e) else sprintf("%d\\times10^{%d}", m, e)
}

# Read \newcommand{\name}{value} macros, one per line; the value may contain braces.
read_macros <- function(file) {
  ln <- grep("^\\\\newcommand\\{\\\\[A-Za-z]+\\}\\{", readLines(file, warn = FALSE), value = TRUE)
  ln <- sub("%.*$", "", ln)
  name <- sub("^\\\\newcommand\\{\\\\([A-Za-z]+)\\}\\{.*$", "\\1", ln)
  val <- sub("^\\\\newcommand\\{\\\\[A-Za-z]+\\}\\{(.*)\\}\\s*$", "\\1", ln)
  stats::setNames(val, name)
}

write_macros <- function(vals, file, header = NULL) {
  writeLines(c(if (!is.null(header)) paste("%", header),
               sprintf("\\newcommand{\\%s}{%s}", names(vals), vals)), file)
}

compare_macros <- function(vals, proto_file = "proto/values_demo_v018.tex") {
  p <- read_macros(proto_file)
  data.frame(macro = names(vals), proto = unname(p[names(vals)]), lachesim = unname(vals),
             same = unname(p[names(vals)]) == unname(vals), stringsAsFactors = FALSE)
}
