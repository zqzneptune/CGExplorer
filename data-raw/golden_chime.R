# Writes tests/testthat/fixtures/golden_chime.csv: the reference
# implementation's answers for the synthetic designs in
# tests/testthat/helper-chime-designs.R. The package is not involved, so the
# stored numbers are an independent check on it.
#
# Run from the package root:
#   CHIME_REF_SCRIPT=/path/to/chime.R Rscript data-raw/golden_chime.R

source(file.path("tests", "testthat", "helper-chime-designs.R"))
ref <- load_reference(Sys.getenv("CHIME_REF_SCRIPT"))
designs <- parity_designs()
out <- do.call(rbind, lapply(names(designs), function(n) {
  s <- run_reference(ref, designs[[n]])$scores
  data.frame(Design = n, s[c("Gene", "Drug", parity_columns)])
}))
out[parity_columns] <- lapply(out[parity_columns], signif, 12)
dir.create(file.path("tests", "testthat", "fixtures"), showWarnings = FALSE)
utils::write.csv(out, file.path("tests", "testthat", "fixtures", "golden_chime.csv"),
                 row.names = FALSE, quote = FALSE)
