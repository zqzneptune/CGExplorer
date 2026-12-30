# Writes the mock input files in inst/extdata/: a layout (as an Excel sheet
# drawn like the plate, and as a text list), a manifest and one plate reader
# export per biological replicate. Needs the WriteXLS package.
#
# The files have the structure of real instrument exports, but every number
# in them comes from chime_simulate() and every name is invented.
#
# Run from the package root: Rscript data-raw/mock_screen.R

pkgload::load_all(".", quiet = TRUE)

out_dir <- file.path("inst", "extdata")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write_tsv <- function(x, name) {
  utils::write.table(x, file.path(out_dir, name), sep = "\t", quote = FALSE,
                     row.names = FALSE, na = "")
}

n_growth <- 24L
empty_plate <- 0.06   # what the plastic and the medium add to every reading
ds <- chime_simulate(
  n_strains = 340, n_screens = 3, n_reads = n_growth, seed = 11,
  control_label = "Untreated",
  artifacts = chime_artifacts(edge = 0.1, evaporation_plates = 1,
                              blank_contamination = 0.06, outlier_fraction = 0.003)
)

# --- layout ----------------------------------------------------------------
first <- ds$wells[ds$wells$Plate_ID == ds$plates$Plate_ID[1], ]
first <- first[order(first$Row, first$Col), ]
write_tsv(first[c("Well", "Gene", "Type")], "layout.txt")

grid <- matrix(first$Gene, nrow = 16, byrow = TRUE)
grid[grid == "Empty"] <- ""
sheet <- data.frame(LETTERS[1:16], grid)
names(sheet) <- c("Plate", 1:24)
WriteXLS::WriteXLS(sheet, file.path(out_dir, "layout.xlsx"), SheetNames = "Layout")

# --- manifest --------------------------------------------------------------
p <- ds$plates
slots <- c("S1L1", "S1L2")
slot <- slots[ifelse(p$Drug == "Untreated", 1L, 2L)]
file <- sprintf("reads_rep%d.txt", p$Bio_Rep)
start <- as.Date("2026-01-05") + 7 * (p$Bio_Rep - 1)
manifest <- data.frame(
  Plate_ID = sprintf("%s_%d", ifelse(p$Drug == "Untreated", "Ctrl", "DrugA"), p$Bio_Rep),
  Batch_ID = sprintf("Rep%d", p$Bio_Rep),
  Start_Date = format(start),
  Media = p$Media, Drug = p$Drug, Bio_Rep = p$Bio_Rep, Tech_Rep = p$Tech_Rep,
  Growth_File = file, Growth_Slot = slot,
  Stain_File = file, Stain_Slot = slot
)
write_tsv(manifest, "manifest.txt")

# --- plate reader exports --------------------------------------------------
# One block per plate and read: a title, a header naming the plate slot and
# the clock time, then the plate as a grid of ODs.
block <- function(slot, time, od) {
  grid <- matrix(sprintf("%.3f", od), nrow = 16, byrow = TRUE)
  c("Results of Photometric1", "",
    sprintf("\tPlate: %s; Date: %s; Time: %s - Wavelength: 594", slot,
            format(time, "%Y/%m/%d", tz = "UTC"), format(time, "%H:%M:%S", tz = "UTC")),
    "", paste0("\t", apply(grid, 1, paste, collapse = "\t")), "")
}

wells <- first$Well
set.seed(11)
# an empty well still gets a reading: the bare plastic
with_empty <- function(od) {
  i <- is.na(od)
  od[i] <- stats::rnorm(sum(i), 0.04, 0.004)
  od + empty_plate
}
for (f in unique(file)) {
  rows <- which(file == f)
  t0 <- as.POSIXct(paste(start[rows[1]], "09:00:00"), tz = "UTC")
  txt <- character()
  for (cycle in seq_len(n_growth)) for (i in rows) {
    r <- ds$reads[ds$reads$Plate_ID == p$Plate_ID[i] & ds$reads$Cycle == cycle, ]
    at <- t0 + (cycle - 1) * 3600 + (match(i, rows) - 1) * 120
    txt <- c(txt, block(slot[i], at, with_empty(r$OD[match(wells, r$Well)])))
  }
  # the stain read follows in the same file, after the staining pause
  for (i in rows) {
    s <- ds$stain[ds$stain$Plate_ID == p$Plate_ID[i], ]
    at <- t0 + (n_growth - 1 + 5) * 3600 + (match(i, rows) - 1) * 120
    txt <- c(txt, block(slot[i], at, with_empty(s$Biofilm_Stain_OD_Raw[match(wells, s$Well)])))
  }
  writeLines(txt, file.path(out_dir, f))
}
