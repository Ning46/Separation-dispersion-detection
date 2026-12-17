#printing results the for the different peptide numbers 
for (nm in names(sep_out)) {
  cat("\n---", nm, "---\n")
  print(sep_out[[nm]])
}