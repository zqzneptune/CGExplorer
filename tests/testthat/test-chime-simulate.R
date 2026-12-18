small <- function(...) chime_simulate(format = 96, n_screens = 2, n_reads = 10, seed = 11, ...)

test_that("a simulated screen is an ordinary dataset", {
  ds <- small()
  expect_s3_class(ds, "chime_dataset")
  expect_equal(nrow(ds$plates), 4)                      # 2 screens x (control + 1 treatment)
  expect_setequal(unique(ds$plates$Drug), c(chime_options()$control_label, "DrugA"))
  expect_equal(unique(ds$plates$N_Wells), 96L)
  expect_true(all(ds$plates$Has_Growth), all(ds$plates$Has_Stain))
  expect_setequal(unique(ds$wells$Type), c("Blank", "WT_Control", "Mutant"))
})

test_that("the same seed gives the same screen, a different seed does not", {
  expect_equal(small()$reads$OD, small()$reads$OD)
  other <- chime_simulate(format = 96, n_screens = 2, n_reads = 10, seed = 12)
  expect_false(isTRUE(all.equal(small()$reads$OD, other$reads$OD)))
})

test_that("simulating leaves the random stream alone when seeded", {
  set.seed(99); before <- stats::runif(1)
  set.seed(99); invisible(small()); after <- stats::runif(1)
  expect_equal(before, after)
})

test_that("growth looks like growth", {
  ds <- small()
  ep <- chime_endpoints(ds)
  mut <- ep[ep$Type == "Mutant", ]
  bl <- ep[ep$Type == "Blank", ]
  expect_gt(median(mut$Growth_Max_OD), 0.3)                        # wells grow
  expect_lt(median(bl$Growth_Max_OD), 0.05)                        # blanks do not
  expect_gt(median(mut$Growth_Max_OD), 10 * median(bl$Growth_Max_OD))
  expect_gt(sum(mut$Growth_Max_OD < 0.25) / nrow(mut), 0.02)       # some strains grow poorly
  expect_true(all(mut$Growth_AUC > 0))
  # OD rises over time and does not fall back
  one <- ds$reads[ds$reads$Plate_ID == ds$plates$Plate_ID[1] & ds$reads$Well == "D06", ]
  one <- one[order(one$Time_Hr), ]
  expect_true(one$OD[nrow(one)] > one$OD[1] + 0.3)
})

test_that("poor growers are part of the library and are not hits", {
  ds <- chime_simulate(n_screens = 3, n_reads = 15, seed = 8)
  tr <- chime_truth(ds)
  expect_gt(sum(tr$Is_Slow_Grower[tr$Drug == tr$Drug[1]]), 0)
  res <- chime_score_quick(ds)
  m <- merge(res$scores[res$scores$Type == "Mutant", ], tr, by = c("Gene", "Media", "Drug"))
  expect_equal(sum(m$Hit & m$Is_Slow_Grower & !m$Is_Hit_Growth), 0)
})

test_that("the truth is what comes back out", {
  ds <- chime_simulate(n_screens = 3, n_reads = 20, seed = 7)
  tr <- chime_truth(ds)
  expect_equal(nrow(tr), sum(ds$wells$Type[ds$wells$Plate_ID == ds$plates$Plate_ID[1]] == "Mutant"))
  expect_true(all(tr$True_Growth_Log2[!tr$Is_Hit_Growth] == 0))

  res <- chime_score_quick(ds)
  m <- merge(res$scores[res$scores$Type == "Mutant", ], tr, by = c("Gene", "Media", "Drug"))
  expect_gt(stats::cor(m$Score, m$True_Growth_Log2), 0.8)      # effects are recovered
  expect_lt(abs(stats::coef(stats::lm(Score ~ True_Growth_Log2, m))[[2]] - 1), 0.25)  # and unbiased
  expect_equal(sum(m$Hit & !m$Is_Hit_Growth), 0)               # no strain is invented
  expect_gt(sum(m$Hit & m$Is_Hit_Growth) / sum(m$Is_Hit_Growth), 0.5)
})

test_that("a library-wide treatment shift does not become hits", {
  ds <- chime_simulate(n_screens = 3, n_reads = 20, seed = 3, hit_fraction = 0,
                       biofilm_hit_fraction = 0, treatment_shift = -1)
  res <- chime_score_quick(ds)
  expect_equal(nrow(chime_hits(res)), 0)
})

test_that("truth is only claimed for simulated data", {
  expect_error(chime_truth(chime_example_dataset()), "not simulated")
})

test_that("every plate format works and has the right edges", {
  for (f in c(96, 384)) {
    ds <- chime_simulate(format = f, n_screens = 1, n_reads = 5, seed = 2, treatments = "DrugA")
    w <- ds$wells[ds$wells$Plate_ID == ds$plates$Plate_ID[1], ]
    expect_equal(nrow(w), f)
    n_rows <- if (f == 96) 8 else 16
    expect_equal(sum(.chime_is_edge(w$Row, w$Col)), f - (n_rows - 2) * (f / n_rows - 2))
  }
})

test_that("artifacts change the plates they are asked to change", {
  # 384 wells: the edge ring is a big enough sample to measure on
  clean <- chime_simulate(n_screens = 2, n_reads = 8, seed = 5)
  edged <- chime_simulate(n_screens = 2, n_reads = 8, seed = 5,
                          artifacts = chime_artifacts(edge = 0.5))
  # median difference between edge and interior wells, in log2 units
  gap <- function(ds) {
    m <- chime_endpoints(ds); m <- m[m$Type == "Mutant", ]
    l <- log2(pmax(m$Growth_AUC, 1e-4))
    median(l[m$Is_Edge == "Y"]) - median(l[m$Is_Edge == "N"])
  }
  expect_lt(abs(gap(clean)), 0.15)                    # clean plates have no edge effect
  expect_lt(gap(edged), gap(clean) - 0.3)             # the asked-for edge loss shows up

  contam <- chime_simulate(format = 96, n_screens = 2, n_reads = 8, seed = 5,
                           artifacts = chime_artifacts(blank_contamination = 0.5))
  expect_gt(sum(contam$plates$N_Flagged), 0)
  expect_true(all(chime_truth(contam, "wells")$Problem == "contaminated_blank"))

  capped <- chime_simulate(format = 96, n_screens = 2, n_reads = 8, seed = 5,
                           artifacts = chime_artifacts(detector_max = 0.4))
  expect_lte(max(capped$reads$OD), 0.4)

  grad <- chime_simulate(format = 96, n_screens = 2, n_reads = 8, seed = 5,
                         artifacts = chime_artifacts(gradient = 0.6, gradient_plates = 1))
  expect_equal(sum(chime_truth(grad, "plates")$Gradient), 1)
})

test_that("biofilm follows growth by the slope it was given", {
  slope_of <- function(s) {
    ds <- chime_simulate(n_screens = 1, n_reads = 20, seed = 4, biofilm_growth_slope = s,
                         biofilm_hit_fraction = 0)
    e <- chime_endpoints(ds); e <- e[e$Type == "Mutant", ]
    stats::coef(stats::lm(log2(pmax(e$Biofilm_Stain_OD, 1e-4)) ~ log2(pmax(e$Growth_AUC, 1e-4))))[[2]]
  }
  expect_lt(abs(slope_of(0.8) - 0.8), 0.25)
  expect_lt(abs(slope_of(0)), 0.2)
})

test_that("a screen can be run without a stain read", {
  ds <- small(stain = FALSE)
  expect_equal(nrow(ds$stain), 0)
  expect_false(any(ds$plates$Has_Stain))
})

test_that("bad arguments are refused", {
  expect_error(chime_simulate(format = 100), "96, 384 or 1536")
  expect_error(chime_simulate(treatments = chime_options()$control_label), "cannot also be a treatment")
  expect_error(chime_simulate(artifacts = list(edge = 1)), "chime_artifacts")
  expect_error(chime_simulate(format = 96, n_strains = 500), "do not fit")
  expect_error(chime_artifacts(edge = -1), "edge must be one number")
})
