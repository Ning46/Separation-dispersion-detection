# Rebuild the three RQ2 inputs from the two local DDA tables and msqrob2::pe.
# See 02-workflow-optimisation.pdf, pp. 3-8, for sample annotation,
# missing-value encoding and filtering. The column names below are for DDA.

read_dda <- function(file, sample_pattern, contaminant_column, expected_samples,
                     protein_pattern = ".") {
  # Identify sample columns from the headers and read only the required fields.
  header <- names(read.delim(file, nrows = 0, quote = "", comment.char = ""))
  samples <- grep(sample_pattern, header, value = TRUE)
  annotations <- c("Proteins", "Reverse", contaminant_column)
  if (length(samples) != expected_samples || !all(annotations %in% header)) {
    stop("Unexpected sample or annotation columns in ", file, call. = FALSE)
  }
  keep_columns <- header %in% c(annotations, samples)
  peptides <- read.delim(
    file, quote = "", comment.char = "",
    colClasses = ifelse(keep_columns, NA_character_, "NULL")
  )

  # Retain unambiguous protein assignments and exclude contaminants and decoys.
  protein <- peptides[["Proteins"]]
  keep <- !is.na(protein) & nzchar(protein) &
    !grepl(";|CON__|REV__", protein) &
    !(peptides[[contaminant_column]] %in% "+") &
    !(peptides[["Reverse"]] %in% "+") &
    grepl(protein_pattern, protein)

  # Record detection per peptide and sample. Keep partial missingness.
  intensity <- as.matrix(peptides[keep, samples, drop = FALSE])
  detected <- 1L * (!is.na(intensity) & intensity > 0)
  rownames(detected) <- NULL
  observed <- rowSums(detected) > 0
  list(D = detected[observed, , drop = FALSE], id = protein[keep][observed],
       group = NULL)
}

read_pe <- function() {
  suppressPackageStartupMessages({
    library(QFeatures)
    library(msqrob2)
  })
  data("pe", package = "msqrob2", envir = environment())
  peptides <- pe[["peptide"]]
  detected <- 1L * !is.na(assay(peptides))
  protein <- as.character(rowData(peptides)$Proteins)

  pe <- aggregateFeatures(pe, i = "peptide", fcol = "Proteins", name = "protein")
  proteins <- pe[["protein"]]
  counts <- as.matrix(aggcounts(proteins))
  total <- rowData(proteins)$.n
  manual <- rowsum(detected, protein)[rownames(counts), , drop = FALSE]
  stopifnot(
    all(counts == manual),
    all(total == as.numeric(table(protein)[rownames(counts)])),
    identical(colnames(counts), rownames(colData(pe)))
  )

  # Keep the protein-intensity indicator for the RQ1 count audit.
  list(D = detected, id = protein, group = colData(pe)$condition,
       Y = counts, n = total, wrong = 1L * !is.na(assay(proteins)))
}

dir.create("results/inputs", recursive=TRUE, showWarnings=FALSE)
# Source from the repository root; raw DDA tables are in data/.
cptac_file <- "data/peptides.txt"
mock_file <- "data/peptides9vs9.txt"

# CPTAC compares 6A with 6B, three samples in each group.
cptac <- read_dda(
  cptac_file, "^Intensity\\.6[AB]_", "Potential.contaminant",
  expected_samples = 6L, protein_pattern = "_(UPS|YEAST)$"
)
cptac$group <- as.integer(grepl("^Intensity\\.6B_", colnames(cptac$D)))
stopifnot(identical(tabulate(cptac$group + 1L, nbins = 2L), c(3L, 3L)))

# Mock uses OR only. real.R assigns groups separately for each split.
mock <- read_dda(mock_file, "^Intensity\\.OR\\.", "Contaminant", expected_samples = 9L)
pe_data <- read_pe()

saveRDS(cptac, "results/inputs/cptac.rds")
saveRDS(mock, "results/inputs/mock.rds")
saveRDS(pe_data, "results/inputs/pe.rds")
