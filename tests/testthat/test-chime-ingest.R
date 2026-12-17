t0 <- as.POSIXct("2026-01-01 08:00:00", tz = "UTC")

test_that("chime_trapz_auc integrates sorted finite points", {
  expect_equal(chime_trapz_auc(c(0, 1, 2), c(0, 1, 1)), 1.5)
  expect_equal(chime_trapz_auc(c(2, 0, 1), c(1, 0, 1)), 1.5)
  expect_equal(chime_trapz_auc(c(0, 1, NA, 2), c(0, 1, 5, 1)), 1.5)
  expect_true(is.na(chime_trapz_auc(1, 1)))
})

test_that("chime_read_tecan parses blocks and numbers cycles per slot", {
  f <- tempfile(fileext = ".txt")
  reads <- data.frame(slot = c("S1", "S2", "S1"), time = t0 + c(0, 60, 3600))
  reads$value <- list(0.1, 0.2, function(i) i / 1000)
  write_fake_tecan(f, reads)
  od <- chime_read_tecan(f)
  expect_equal(nrow(od), 3 * 384)
  expect_equal(sort(unique(od$Cycle[od$Slot == "S1"])), 1:2)
  expect_equal(od$OD[od$Slot == "S1" & od$Cycle == 2 & od$Well == "A02"], 0.002)
  expect_equal(od$OD[od$Slot == "S1" & od$Cycle == 2 & od$Well == "B01"], 0.025)
  expect_s3_class(od$DateTime, "POSIXct")
  expect_error(chime_read_tecan(tempfile()), "not found")
})

test_that("chime_growth_cutoff_cycle drops appended staining reads only", {
  # 24 growth reads at 30 min, then 2 stain reads after a 5 h pause
  tt <- c(t0 + (0:23) * 1800, t0 + 23 * 1800 + c(5, 5.2) * 3600)
  sd <- data.frame(Cycle = seq_along(tt), DateTime = tt)
  expect_equal(chime_growth_cutoff_cycle(sd), 24L)
  # Same pause but followed by many reads: a logging gap, keep everything
  tt2 <- c(t0 + (0:23) * 1800, t0 + 23 * 1800 + 5 * 3600 + (0:9) * 1800)
  expect_equal(chime_growth_cutoff_cycle(data.frame(Cycle = seq_along(tt2), DateTime = tt2)), length(tt2))
  # Early pause (before cycle 20) is never a staining cutoff
  tt3 <- c(t0 + (0:4) * 1800, t0 + 4 * 1800 + 5 * 3600)
  expect_equal(chime_growth_cutoff_cycle(data.frame(Cycle = 1:6, DateTime = tt3)), 6L)
})

test_that("chime_ingest_plates stitches a slot swap and uses the final stain cycle", {
  dir <- tempfile(); dir.create(dir)
  tt <- t0 + (0:24) * 1800
  growth <- rbind(
    data.frame(slot = "S1", time = tt),
    data.frame(slot = "S2", time = tt + 60)
  )
  growth$value <- c(as.list(ifelse(seq_along(tt) <= 10, 0.11, 9)),        # S1 valid only before swap
                    as.list(ifelse(seq_along(tt) <= 10, 9, 0.5)))         # S2 valid only after swap
  stain <- data.frame(slot = "S2", time = max(tt) + c(5, 5.5) * 3600)
  stain$value <- list(1.0, 2.0)
  write_fake_tecan(file.path(dir, "run.txt"), rbind(growth, stain))

  pm <- fake_manifest(Growth_Slot = "S1", PostSwap_Slot = "S2", Swap_Cycle = 11L, Stain_Slot = "S2")
  ing <- chime_ingest_plates(pm, fake_layout(), raw_dir = dir, platform = "XX")
  k <- ing$kinetic_df
  expect_equal(sort(unique(k$Cycle)), 1:25)           # staining reads trimmed
  expect_true(all(k$OD[k$Cycle <= 10] == 0.11))       # pre-swap from S1
  expect_true(all(k$OD[k$Cycle >= 11] == 0.5))        # post-swap from S2
  expect_equal(unique(k$Platform), "XX")
  expect_equal(unique(ing$stain_df$Biofilm_Stain_OD_Raw), 2.0)  # final stain cycle
  expect_equal(unique(ing$stain_df$Stain_Cycle_Used), 27L)
  expect_false(any(k$Is_Inplate_Control))             # in-plate controls off by default
})

test_that("chime_blank_correct excludes contaminated and in-plate blanks", {
  dir <- tempfile(); dir.create(dir)
  tt <- t0 + (0:3) * 3600
  # Blanks (wells 1-8) read 0.1, except well 1 (A01) which reads 1.0; mutants read 0.6
  reads <- data.frame(slot = "S1", time = tt)
  reads$value <- rep(list(function(i) ifelse(i == 1, 1.0, ifelse(i <= 8, 0.1, 0.6))), length(tt))
  write_fake_tecan(file.path(dir, "g.txt"), reads)
  pm <- fake_manifest(Growth_File = "g.txt", Stain_File = NA, Stain_Slot = NA)

  ing <- chime_ingest_plates(pm, fake_layout(), raw_dir = dir)
  # Without QC, A01 drags nothing (median of 8 blanks is still 0.1)
  out0 <- chime_blank_correct(ing$kinetic_df, ing$stain_df)
  expect_equal(unique(out0$kinetic_df$Blank_Med_OD), 0.1)

  # Make A01..A04 dirty: median over all blanks would be 0.55; QC exclusion restores 0.1
  reads$value <- rep(list(function(i) ifelse(i <= 4, 1.0, ifelse(i <= 8, 0.1, 0.6))), length(tt))
  write_fake_tecan(file.path(dir, "g.txt"), reads)
  ing <- chime_ingest_plates(pm, fake_layout(), raw_dir = dir)
  qc <- list(well_table = data.frame(Plate_ID = "P1", Well = sprintf("A%02d", 1:4), Phage_QC_Status = "BLANK_CONTAM"))
  expect_equal(unique(chime_blank_correct(ing$kinetic_df, ing$stain_df)$kinetic_df$Blank_Med_OD), 0.55)
  out <- chime_blank_correct(ing$kinetic_df, ing$stain_df, phage_qc = qc)
  expect_equal(unique(out$kinetic_df$Blank_Med_OD), 0.1)
  ep <- out$endpoint_df
  expect_equal(nrow(ep), 384)
  expect_equal(ep$Growth_AUC[ep$Well == "A09"], 0.5 * 3, tolerance = 1e-12)
  expect_true(all(is.na(ep$Biofilm_Stain_OD)))

  # In-plate controls (opt-in): flagged blanks are never used as blanks
  lay <- fake_layout(); lay$Is_Inplate_Control <- lay$Well %in% sprintf("A%02d", 1:4)
  ing2 <- chime_ingest_plates(pm, lay, raw_dir = dir)
  expect_equal(unique(chime_blank_correct(ing2$kinetic_df, ing2$stain_df)$kinetic_df$Blank_Med_OD), 0.1)
})
