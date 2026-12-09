# Run all replication scripts in order, from the project root.
scripts <- sort(list.files("scripts", pattern = "^[0-9]{2}_.*[.]R$", full.names = TRUE))
for (f in scripts) {
  message("== ", f)
  source(f, local = new.env())
}
# All macros in one file for the paper: \input{values_all}
vt <- setdiff(sort(list.files("output", pattern = "^values_.*[.]tex$", full.names = TRUE)), "output/values_all.tex")
writeLines(unlist(lapply(vt, readLines)), "output/values_all.tex")
writeLines(capture.output(sessionInfo()), "output/sessionInfo.txt")
