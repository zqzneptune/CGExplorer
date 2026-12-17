# Write a synthetic Tecan 384-well export. `reads` is a data.frame with columns
# slot, time (POSIXct) and value (scalar OD for all wells, or a function(well_index)).
write_fake_tecan <- function(path, reads) {
  out <- c("Results of Photometric1", "")
  for (i in seq_len(nrow(reads))) {
    tm <- reads$time[i]
    out <- c(out, sprintf("\tPlate: %s; Date: %s; Time: %s - Wavelength: 594",
                          reads$slot[i], format(tm, "%Y/%m/%d", tz = "UTC"), format(tm, "%H:%M:%S", tz = "UTC")), "")
    v <- reads$value[[i]]
    vals <- if (is.function(v)) v(1:384) else rep(v, 384)
    m <- matrix(vals, nrow = 16, byrow = TRUE)
    out <- c(out, apply(m, 1, function(r) paste0("\t", paste(sprintf("%.3f", r), collapse = "\t"))), "")
  }
  writeLines(out, path)
  invisible(path)
}

fake_layout <- function() {
  wells <- as.vector(t(outer(LETTERS[1:16], 1:24, function(r, c) sprintf("%s%02d", r, c))))
  data.frame(Well = wells,
             Gene = ifelse(seq_along(wells) <= 8, "Blank", paste0("g", seq_along(wells))),
             Type = ifelse(seq_along(wells) <= 8, "Blank", "Mutant"),
             stringsAsFactors = FALSE)
}

fake_manifest <- function(...) {
  base <- data.frame(Plate_ID = "P1", Batch_ID = "2026-01-01_X", Start_Date = "2026-01-01",
                     Media = "M", Drug = "Untreated", Bio_Rep = 1L, Tech_Rep = 1L, Status_Flags = "",
                     Growth_File = "run.txt", Growth_Slot = "S1", PostSwap_Slot = "S1", Swap_Cycle = NA,
                     Stain_File = "run.txt", Stain_Slot = "S1", stringsAsFactors = FALSE)
  mods <- list(...)
  for (n in names(mods)) base[[n]] <- mods[[n]]
  base
}
