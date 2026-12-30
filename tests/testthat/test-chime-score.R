sim <- function(...) chime_simulate(n_screens = 3, n_reads = 8, seed = 1, ...)

test_that("CHIME scores a screen and recovers what was put in", {
  ds <- sim()
  res <- chime_score(ds)
  expect_s3_class(res, "chime_result")
  expect_setequal(names(res$scores)[1:5], c("Media", "Drug", "Gene", "Type", "Score"))
  expect_equal(unique(res$scores$Drug), "DrugA")
  expect_true(all(res$scores$Type == "Mutant"))          # controls are not library members
  expect_equal(nrow(res$plate_weights), 6)

  m <- merge(res$scores, chime_truth(ds), by = c("Gene", "Media", "Drug"))
  expect_gt(stats::cor(m$Score, m$True_Growth_Log2), 0.8)
  expect_lt(abs(stats::coef(stats::lm(Score ~ True_Growth_Log2, m))[[2]] - 1), 0.2)
  expect_gt(sum(m$Hit & m$Is_Hit_Growth) / sum(m$Is_Hit_Growth), 0.6)       # screen-level df
  expect_lt(sum(m$Hit & !m$Is_Hit_Growth) / max(sum(m$Hit), 1), 0.2)        # FDR holds
})

test_that("the score, its test and its interval describe one estimate", {
  screens <- list(
    clean = sim(),
    edge = chime_simulate(n_screens = 3, n_reads = 8, seed = 2,
                          artifacts = chime_artifacts(edge = 0.3, evaporation_plates = 2)),
    noise = chime_simulate(n_screens = 3, n_reads = 8, seed = 3,
                           artifacts = chime_artifacts(noise_plates = 1)),
    collapsed = chime_simulate(n_screens = 3, n_replicates = 2, n_reads = 8, seed = 4)
  )
  for (n in names(screens)) {
    s <- chime_score(screens[[n]])$scores
    expect_gt(sum(s$Hit), 0)
    expect_equal(sum(s$Hit & s$CI_Low <= 0 & s$CI_High >= 0), 0, info = n)
    half <- stats::qt(0.975, s$DF_Total) * s$SE
    expect_equal(s$CI_High - s$Score, half)
    expect_equal(s$Score - s$CI_Low, half)
    expect_true(all(s$DF_Total >= s$DF_Residual))
    if (!any(s$Spatial_Plates_Detrended > 0)) {     # no raised floor
      expect_equal(s$t, s$Score / s$SE)
      expect_equal(s$P_Value, 2 * stats::pt(-abs(s$t), s$DF_Total))
    }
    expect_equal(s$Score_Shrunk, s$Score * s$Shrink_Factor)
    expect_true(all(abs(s$Score_Shrunk) <= abs(s$Score)))
  }
})

test_that("shrinkage changes the shrunken column only", {
  a <- chime_score(sim())$scores
  b <- chime_score(sim(), shrink = "none")$scores
  same <- setdiff(names(a), c("Score_Shrunk", "Shrink_Tau2", "Shrink_Factor"))
  expect_equal(a[same], b[same])
  expect_true(all(is.na(b$Score_Shrunk)))
})

test_that("detrending is charged when technical replicates are averaged", {
  ds <- chime_simulate(n_screens = 3, n_replicates = 2, seed = 6, n_reads = 8,
                       artifacts = chime_artifacts(edge = 0.3, evaporation_plates = 2))
  df <- function(...) unique(chime_score(ds, ...)$scores$DF_Residual)
  screen <- df(error_stratum = "screen")
  plate <- df(error_stratum = "plate")
  expect_true(chime_score(ds)$collapse$MediumA$applied)
  expect_equal(nrow(chime_score(ds)$spatial), 2)
  expect_equal(df(error_stratum = "screen", spatial_mode = "none"), 2)   # uncharged
  expect_equal(df(error_stratum = "plate", spatial_mode = "none"), 8)
  expect_lt(screen, 2)
  expect_lt(plate, 8)
  # plates of equal weight, equally many per cell: the same share is charged
  expect_equal(screen / 2, plate / 8)
  expect_equal(screen, 1.986964, tolerance = 1e-5)
})

test_that("a collapsed plate's charge is the weighted mean of its plates'", {
  f <- CGExplorer:::.chime_collapse_df_fraction
  frac <- c(p1 = 0.10, p4 = 0.20)
  w <- c(p1 = 0.5, p2 = 1, p3 = 1, p4 = 1)
  got <- f(frac, plate = c("p1", "p2", "p3", "p4"), cell = c("A", "A", "B", "B"), weights = w)
  expect_equal(got, c(A = 0.05 / 1.5, B = 0.10))
  none <- stats::setNames(numeric(0), character(0))
  expect_identical(f(none, "p1", "A", w), none)
})

test_that("CHIME is more sensitive than plate z-scores", {
  ds <- sim()
  tr <- chime_truth(ds)
  found <- function(res) {
    m <- merge(res$scores, tr, by = c("Gene", "Media", "Drug"))
    c(hit = sum(m$Hit & m$Is_Hit_Growth), fp = sum(m$Hit & !m$Is_Hit_Growth))
  }
  chime <- found(chime_score(ds))
  z <- found(chime_score_zscore(ds))
  expect_gt(chime[["hit"]], z[["hit"]])
})

test_that("a library-wide shift is not a set of hits", {
  ds <- chime_simulate(n_screens = 3, n_reads = 8, seed = 3, hit_fraction = 0,
                       biofilm_hit_fraction = 0, treatment_shift = -1)
  expect_equal(nrow(chime_hits(chime_score(ds))), 0)
})

test_that("the run records how it was run", {
  res <- chime_score(sim(), preset = "benchmark")
  expect_equal(res$settings$preset, "benchmark")
  expect_equal(res$settings$weight_mode, "gated_mad")
  expect_equal(res$settings$method, "CHIME")
  expect_output(print(res), "benchmark on Growth_AUC")
})

test_that("presets change the engine and nothing else", {
  expect_equal(chime_preset("benchmark")$spatial_mode, "conditional_surface")
  expect_equal(chime_preset("none")$spatial_mode, "none")
  expect_equal(chime_preset("none")$weight_mode, "none")
  expect_equal(chime_preset("robust")$obs_weight, "bisquare")
  expect_equal(chime_preset("benchmark", gate_mad_ratio = 2)$gate_mad_ratio, 2)
  expect_error(chime_preset("benchmark", nonsense = 1), "Not an engine setting")

  ds <- sim()
  expect_equal(chime_score(ds, preset = "none")$settings$weight_mode, "none")
  expect_equal(chime_score(ds, gate_mad_ratio = 2)$settings$gate_mad_ratio, 2)
})

test_that("a noisy plate is down-weighted and a clean panel is not", {
  clean <- chime_score(sim())
  expect_true(all(clean$plate_weights$Plate_Weight == 1))
  ds <- chime_simulate(n_screens = 3, n_replicates = 2, n_reads = 12, seed = 6,
                       artifacts = chime_artifacts(edge = 0.3, evaporation_plates = 1, noise_plates = 1))
  noisy <- chime_truth(ds, "plates")$Plate_ID[chime_truth(ds, "plates")$Extra_Noise]
  w <- chime_score(ds)$plate_weights
  expect_equal(w$Plate[w$Plate_Weight < 1], noisy)
})

test_that("the spatial safeguard flags an edge artifact and detrends it", {
  ds <- chime_simulate(n_screens = 3, n_reads = 10, seed = 6,
                       artifacts = chime_artifacts(edge = 0.15, evaporation_plates = 1))
  res <- chime_score(ds)
  expect_gt(nrow(res$spatial), 0)
  expect_true(all(res$spatial$Flag))
  expect_gt(unique(res$scores$Spatial_Plates_Detrended), 0)
  # with the safeguard off the same plates are not touched
  expect_equal(nrow(chime_score(ds, spatial_mode = "none")$spatial), 0)
})

test_that("the diagnostic reports a plate without flagging it", {
  ds <- chime_simulate(n_screens = 2, n_reads = 6, seed = 4)
  d <- chime_endpoints(ds)
  d$Plate <- d$Plate_ID; d$Value <- d$Growth_AUC; d$Batch <- d$Batch_ID; d$Column <- d$Col
  dg <- chime_spatial_diagnostic(d, batch_col = "Batch", replicate_col = NULL, n_perm = 99,
                                 control_label = chime_options()$control_label)
  expect_true(all(c("Edge_Amplitude", "Edge_P", "Flag", "Warn") %in% names(dg)))
  expect_equal(nrow(dg), 2)                       # one row per treated plate
  expect_true(all(dg$Contrast == "matched_control"))
  expect_false(any(dg$Flag))                      # a clean screen is not flagged
})

test_that("the diagnostic leaves the random stream alone", {
  d <- chime_endpoints(chime_simulate(n_screens = 1, n_reads = 5, seed = 2))
  d$Plate <- d$Plate_ID; d$Value <- d$Growth_AUC; d$Batch <- d$Batch_ID; d$Column <- d$Col
  set.seed(5); before <- stats::runif(1)
  set.seed(5)
  invisible(chime_spatial_diagnostic(d, batch_col = "Batch", replicate_col = NULL, n_perm = 19,
                                     control_label = chime_options()$control_label))
  expect_equal(before, stats::runif(1))
})

test_that("a seed does not reach the diagnostic's own argument", {
  make <- function() {
    d <- expand.grid(Row = LETTERS[1:8], Column = 1:12, Drug = c("Untreated", "DrugA"),
                     stringsAsFactors = FALSE)
    d$Plate <- d$Drug; d$Batch <- "B1"; d$Gene <- paste0(d$Row, d$Column)
    d$Value <- stats::rnorm(nrow(d), 5)
    d
  }
  set.seed(1)
  a <- chime_spatial_diagnostic(make(), n_perm = 19)
  b <- chime_spatial_diagnostic(make(), n_perm = 19)
  expect_false(identical(a$Edge_Amplitude, b$Edge_Amplitude))
})

test_that("a seed gives the same data under any generator, and restores it", {
  old <- RNGkind()
  on.exit(RNGkind(old[1], old[2], old[3]), add = TRUE)
  want <- list(chime_example_dataset()$reads, sim()$reads)
  suppressWarnings(RNGkind("L'Ecuyer-CMRG", "Box-Muller", "Rounding"))
  set.seed(1); before <- stats::runif(2)
  set.seed(1); first <- stats::runif(1)
  expect_equal(list(chime_example_dataset()$reads, sim()$reads), want)
  expect_equal(c(first, stats::runif(1)), before)
  expect_equal(RNGkind(), c("L'Ecuyer-CMRG", "Box-Muller", "Rounding"))
})

test_that("the stain can be adjusted for growth", {
  ds <- chime_simulate(n_screens = 2, n_reads = 8, seed = 2, biofilm_growth_slope = 0.8,
                       biofilm_hit_fraction = 0)
  ep <- chime_decouple_biofilm(chime_endpoints(ds))
  sl <- attr(ep, "slopes")
  expect_equal(nrow(sl), nrow(ds$plates))
  expect_lt(abs(stats::median(sl$Slope) - 0.8), 0.25)      # the slope it was given
  m <- ep[ep$Type == "Mutant", ]
  # adjusting removes the dependence on growth
  before <- stats::cor(log2(pmax(m$Biofilm_Stain_OD, 1e-4)), log2(pmax(m$Growth_AUC, 1e-4)))
  after <- stats::cor(log2(pmax(m$Biofilm_Growth_Adjusted, 1e-4)), log2(pmax(m$Growth_AUC, 1e-4)))
  expect_gt(before, 0.5)
  expect_lt(abs(after), 0.2)
  expect_error(chime_decouple_biofilm(data.frame(a = 1)), "Column not found")
})

test_that("a biofilm endpoint can be scored", {
  ds <- chime_simulate(n_screens = 3, n_reads = 8, seed = 2)
  res <- chime_score(ds, endpoint = "Biofilm_Growth_Adjusted")
  expect_equal(res$settings$endpoint, "Biofilm_Growth_Adjusted")
  expect_gt(nrow(res$scores), 0)
})

test_that("plate z-scores behave like plate z-scores", {
  ds <- sim()
  z <- chime_score_zscore(ds)
  expect_s3_class(z, "chime_zscore_result")
  expect_true(all(is.na(z$scores$Q_Value)))            # the method has no p-value
  expect_true(all(abs(z$scores$Score[z$scores$Hit]) >= 2))
  expect_output(print(z), "z-score")
  m <- merge(z$scores, chime_truth(ds), by = c("Gene", "Media", "Drug"))
  expect_gt(stats::cor(m$Score, m$True_Growth_Log2), 0.7)
})

test_that("scoring refuses what it cannot score", {
  ds <- sim()
  one <- chime_select(ds, drugs = chime_options()$control_label)
  expect_match(paste(chime_score(ds, one)$notes, collapse = " "), "no treated plates")
  expect_error(chime_score(ds, "nosuchplate"), "Unknown plate")
})

test_that("the code of a result calls its own method and gives the same scores", {
  ds <- chime_simulate(format = 96, n_screens = 3, n_reads = 10, seed = 4)
  f <- tempfile(fileext = ".rds")
  chime_write_dataset(ds, f)
  sel <- chime_select(ds, drugs = c("Untreated", "DrugA"), name = "mine")
  runs <- list(
    chime_score = chime_score(ds, sel, preset = "none", treat_lfc = 0.2, fdr_alpha = 0.1, min_score = 0.3),
    chime_score_quick = chime_score_quick(ds, sel, pseudo = 0.1, adjust_batch = FALSE),
    chime_score_zscore = chime_score_zscore(ds, sel, min_score = 1.5)
  )
  old <- chime_options()
  on.exit(chime_options(control_label = old$control_label), add = TRUE)
  for (n in names(runs)) {
    code <- chime_result_code(runs[[n]], f)
    expect_match(code, paste0("res <- ", n, "("), fixed = TRUE)
    env <- new.env()
    utils::capture.output(eval(parse(text = code), env))
    expect_equal(env$res$scores, runs[[n]]$scores)
    expect_equal(env$res$meta$selection, "mine")
  }
})

test_that("paths and names with backslashes and quotes survive in the code", {
  path <- "C:\\Users\\me\\my \"best\" screen.rds"
  name <- "a \"b\" \\ c"
  ds <- chime_example_dataset()
  res <- chime_score_quick(ds, chime_select(ds, name = name))
  calls <- as.list(parse(text = chime_result_code(res, path)))
  find <- function(fun) Filter(function(x) is.call(x) && identical(x[[1]], as.name("<-")) &&
                                 identical(x[[3]][[1]], as.name(fun)), calls)[[1]][[3]]
  expect_identical(find("chime_read_dataset")[[2]], path)
  expect_identical(find("chime_select")$name, name)
})
