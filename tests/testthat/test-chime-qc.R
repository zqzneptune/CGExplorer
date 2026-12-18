dirty <- function(...) chime_simulate(n_screens = 2, n_reads = 8, seed = 3, ...)

test_that("a contaminated blank is flagged and an ordinary well is not", {
  ds <- dirty(artifacts = chime_artifacts(blank_contamination = 0.4))
  fl <- chime_flag_wells(ds)
  expect_equal(nrow(fl), nrow(ds$wells))
  expect_true(all(fl$QC_Flag[fl$Type == "Mutant" & fl$Growth_Delta_OD > 0.2] == "OK"))
  grew <- fl[fl$QC_Flag == "Blank well grew", ]
  expect_gt(nrow(grew), 0)
  expect_true(all(grew$Type == "Blank"))
  expect_true(all(grew$Growth_Delta_OD > 0.05))
  # and the simulator agrees about which wells those are
  truth <- chime_truth(ds, "wells")
  expect_true(all(paste(grew$Plate_ID, grew$Well) %in% paste(truth$Plate_ID, truth$Well)))
})

test_that("thresholds decide what is flagged", {
  ds <- dirty()
  expect_equal(sum(chime_flag_wells(ds, min_growth = 0)$QC_Flag != "OK"),
               sum(chime_flag_wells(ds, min_growth = 0, flag_library = FALSE)$QC_Flag != "OK"))
  loose <- chime_flag_wells(ds, min_growth = 0.001)
  tight <- chime_flag_wells(ds, min_growth = 0.5)
  expect_gt(sum(tight$QC_Flag == "No growth"), sum(loose$QC_Flag == "No growth"))
  expect_equal(sum(chime_flag_wells(ds, flag_library = FALSE)$QC_Flag == "No growth"), 0)
  expect_gt(sum(chime_flag_wells(ds, max_od = 0.5)$QC_Flag == "Above the detector range"), 0)
})

test_that("flags go on the dataset and are counted", {
  ds <- dirty(artifacts = chime_artifacts(blank_contamination = 0.4))
  fl <- chime_flag_wells(ds)
  out <- chime_apply_flags(ds, fl)
  expect_equal(sum(out$plates$N_Flagged), sum(fl$QC_Flag != "OK"))
  expect_equal(nrow(out$well_flags), nrow(fl))
  expect_false(any(chime_endpoints(out)$QC_OK[chime_endpoints(out)$QC_Flag == "Blank well grew"]))
  expect_error(chime_apply_flags(ds, data.frame(Plate_ID = "nope", Well = "A01", QC_Flag = "x")),
               "not in the dataset")

  # an earlier decision can be kept
  manual <- data.frame(Plate_ID = ds$wells$Plate_ID[1], Well = ds$wells$Well[1],
                       QC_Flag = "Looked wrong down the microscope", stringsAsFactors = FALSE)
  held <- chime_apply_flags(chime_apply_flags(ds, manual), fl, keep_existing = TRUE)
  expect_true("Looked wrong down the microscope" %in% held$well_flags$QC_Flag)
})

test_that("a plate fails only when its controls say it cannot be read", {
  ds <- dirty()
  v <- chime_plate_qc(ds)
  expect_equal(nrow(v), nrow(ds$plates))
  expect_true(all(v$QC_Passed))
  expect_true(all(v$QC_Reason == "met the automated criteria"))

  # a plate fails when every blank counts as grown ...
  all_blank <- chime_plate_qc(ds, blank_growth = -1)
  expect_false(any(all_blank$QC_Passed))
  expect_true(all(grepl("every blank well grew", all_blank$QC_Reason)))
  # ... or when no control counts as grown
  no_wt <- chime_plate_qc(ds, min_growth = 1e6)
  expect_false(any(no_wt$QC_Passed))
  expect_true(all(grepl("no control well grew", no_wt$QC_Reason)))
  expect_false(any(chime_apply_plate_qc(ds, all_blank)$plates$QC_Passed))
  expect_true(all(chime_apply_plate_qc(ds, v)$plates$QC_Passed))
})

test_that("a failed plate is left out of scoring", {
  ds <- dirty()
  ds$plates$QC_Passed[ds$plates$Drug != chime_options()$control_label][1] <- FALSE
  res <- chime_score_quick(ds)
  expect_match(paste(res$notes, collapse = " "), "failed plate QC")
  expect_lt(nrow(res$plates), nrow(ds$plates))
  expect_equal(nrow(chime_score_quick(ds, exclude_failed_plates = FALSE)$plates), nrow(ds$plates))
})

test_that("the detector diagnostic reports range without changing anything", {
  ds <- chime_simulate(n_screens = 2, n_reads = 8, seed = 5)
  e <- chime_endpoints(ds)
  e <- e[e$Type == "Mutant", ]
  qc <- chime_detector_qc(e, value_col = "Growth_AUC", read_col = "Growth_Max_OD_Raw",
                          plate_col = "Plate_ID", screen_col = "Batch_ID",
                          untreated = chime_options()$control_label, ceiling_od = 1.2)
  expect_named(qc, c("strain", "dependence", "plate"))
  expect_equal(nrow(qc$plate), nrow(ds$plates))
  expect_true(all(qc$strain$Diagnostic_Status %in%
                    c("Linear_range", "High_baseline_ceiling_risk", "Low_baseline_floor_watch")))
  # a low ceiling puts most strains at risk; the scores do not move
  low <- chime_detector_qc(e, value_col = "Growth_AUC", read_col = "Growth_Max_OD_Raw",
                           plate_col = "Plate_ID", screen_col = "Batch_ID",
                           untreated = chime_options()$control_label, ceiling_od = 0.3)
  expect_gt(mean(low$strain$Ceiling_Risk_Flag), mean(qc$strain$Ceiling_Risk_Flag))
  expect_error(chime_detector_qc(e, value_col = "Growth_AUC", plate_col = "Plate_ID",
                                 screen_col = "Batch_ID", untreated = "nothing"),
               "No untreated rows")
})
