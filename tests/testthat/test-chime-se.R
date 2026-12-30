test_that("endpoints go to a SummarizedExperiment and back", {
  ds <- chime_example_dataset()
  se <- chime_to_se(ds)
  expect_s4_class(se, "SummarizedExperiment")
  expect_equal(dim(se), c(96L, 4L))
  expect_equal(colnames(se), ds$plates$Plate_ID)
  expect_true(all(c("Growth_AUC", "Biofilm_Stain_OD", "QC_Flag") %in% SummarizedExperiment::assayNames(se)))
  ep <- chime_endpoints(ds)
  auc <- SummarizedExperiment::assay(se, "Growth_AUC")
  expect_equal(auc[cbind(ep$Well, ep$Plate_ID)], ep$Growth_AUC)
  expect_equal(SummarizedExperiment::assay(se, "QC_Flag")["C05", "P3"], "Suspect contamination")
  expect_equal(SummarizedExperiment::rowData(se)["A09", "Gene"], "WT")
  expect_equal(se$Drug, ds$plates$Drug)

  back <- chime_from_se(se)
  expect_s3_class(back, "chime_dataset")
  expect_equal(back$plates$N_Flagged, ds$plates$N_Flagged)
  expect_true(all(back$plates$Has_Growth & back$plates$Has_Stain))
  use <- c("Plate_ID", "Well", "Gene", "Type", "Growth_AUC", "Growth_Max_OD", "Biofilm_Stain_OD",
           "Is_Edge", "QC_Flag", "Drug", "Batch_ID")
  tidy <- function(d) { d <- d[order(d$Plate_ID, d$Well), use]; rownames(d) <- NULL; d }
  expect_equal(tidy(chime_endpoints(back)), tidy(ep))
  expect_equal(chime_to_se(back), se)
  expect_error(chime_kinetic_df(back), "no growth reads")
})

test_that("every scoring method gives the same answer from either container", {
  ds <- chime_apply_flags(chime_simulate(n_screens = 3, n_replicates = 2, n_reads = 8, seed = 6,
                                         artifacts = chime_artifacts(edge = 0.3, evaporation_plates = 1)))
  se <- chime_to_se(ds)
  expect_equal(chime_score(se)$scores, chime_score(ds)$scores)
  expect_equal(chime_score_quick(se)$scores, chime_score_quick(ds)$scores)
  expect_equal(chime_score_zscore(se)$scores, chime_score_zscore(ds)$scores)
  expect_equal(chime_score(se, endpoint = "Biofilm_Growth_Adjusted")$scores,
               chime_score(ds, endpoint = "Biofilm_Growth_Adjusted")$scores)
})

test_that("plates with different layouts are refused by name", {
  ds <- chime_example_dataset()
  i <- which(ds$wells$Plate_ID == "P4" & ds$wells$Well == "D01")
  ds$wells$Gene[i] <- "another"
  expect_error(chime_to_se(ds), "different layouts.*P4")
  expect_equal(ncol(chime_to_se(ds, plates = c("P1", "P2", "P3"))), 3)
  ds <- chime_example_dataset()
  ds$wells <- ds$wells[!(ds$wells$Plate_ID == "P2" & ds$wells$Well == "H12"), ]
  ds$reads <- ds$reads[!(ds$reads$Plate_ID == "P2" & ds$reads$Well == "H12"), ]
  expect_error(chime_to_se(ds), "different layouts.*P2")
})

test_that("a SummarizedExperiment made elsewhere can be scored", {
  ref <- chime_to_se(chime_simulate(format = 96, n_screens = 3, n_reads = 8, seed = 2))
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(auc = SummarizedExperiment::assay(ref, "Growth_AUC")),
    rowData = S4Vectors::DataFrame(strain = SummarizedExperiment::rowData(ref)$Gene,
                                   kind = SummarizedExperiment::rowData(ref)$Type),
    colData = S4Vectors::DataFrame(medium = ref$Media, compound = ref$Drug, run = ref$Batch_ID,
                                   n = ref$Bio_Rep, row.names = colnames(ref)))
  rownames(se) <- rownames(ref)
  expect_error(chime_from_se(se), "No assay is named after an endpoint")
  expect_error(chime_from_se(se, c(Growth_AUC = "auc")), "missing column")
  ds <- chime_from_se(se, c(Growth_AUC = "auc"), gene = "strain", type = "kind", media = "medium",
                      drug = "compound", batch = "run", replicate = "n")
  expect_equal(chime_score(ds)$scores, chime_score(ref)$scores)
  expect_false(any(ds$plates$Has_Stain))
  expect_error(chime_score_quick(ds, endpoint = "Biofilm_Stain_OD"), "No well has a value")

  expect_error(chime_from_se(se, c(Nonsense = "auc")), "named by endpoint")
  expect_error(chime_from_se(se, c(Growth_AUC = "nope")), "No such assay")
  expect_error(chime_from_se(data.frame()), "Expected a SummarizedExperiment")
  rownames(se) <- paste0("row_", seq_len(nrow(se)))
  expect_error(chime_from_se(se, c(Growth_AUC = "auc"), gene = "strain", type = "kind", media = "medium",
                             drug = "compound", batch = "run", replicate = "n"), "Rows must be wells")
})

test_that("strain profiles come back as a SummarizedExperiment", {
  ds <- chime_simulate(format = 96, n_screens = 3, n_replicates = 2, n_reads = 8, seed = 2)
  res <- chime_score(ds)
  se <- chime_profiles_se(res)
  expect_equal(ncol(se), 6)                              # replicates were averaged
  expect_equal(nrow(se), length(unique(res$scores$Gene)))
  expect_equal(as.vector(table(se$Role)), c(3L, 3L))
  norm <- SummarizedExperiment::assay(se, "Norm")
  expect_equal(norm[cbind(res$profiles$Gene, res$profiles$Plate_ID)], res$profiles$Norm)
  expect_equal(S4Vectors::metadata(se)$scores, res$scores)

  expect_equal(ncol(chime_profiles_se(chime_score_quick(ds))), 12)
  expect_equal(SummarizedExperiment::assayNames(chime_profiles_se(chime_score_zscore(ds))), "Z")
  expect_error(chime_profiles_se(ds), "Expected a result")
})
