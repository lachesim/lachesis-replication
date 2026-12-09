# Run all replication scripts in order, from the project root.
scripts <- sort(list.files("scripts", pattern = "^[0-9]{2}_.*[.]R$", full.names = TRUE))
for (f in scripts) {
  message("== ", f)
  source(f, local = new.env())
}
writeLines(capture.output(sessionInfo()), "output/sessionInfo.txt")
