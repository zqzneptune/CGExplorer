# The spatial diagnostic on libraries that span several plates, and its
# independence from the order of the rows.

# Three replicates of a two-plate library, treated and untreated. The library
# plates hold different strains at the same positions, and on library plate L2
# the strains near the edge grow poorly: an edge pattern of the layout, not of
# the plates. `edge_plates` names plates that dried out as well.
make_library_table <- function(seed = 1L, edge_plates = character()) {
  withr::local_seed(seed, .rng_kind = "Mersenne-Twister", .rng_normal_kind = "Inversion",
                    .rng_sample_kind = "Rejection")
  wells <- expand.grid(Row = LETTERS[1:8], Column = 1:12, stringsAsFactors = FALSE)
  on_edge <- wells$Row %in% c("A", "H") | wells$Column %in% c(1, 12)
  baseline <- list(L1 = stats::rnorm(96, 3, 0.5), L2 = stats::rnorm(96, 3, 0.5) - 1.5 * on_edge)
  rows <- list()
  for (rep in 1:3) for (lib in names(baseline)) for (drug in c("Untreated", "DrugA")) {
    plate <- sprintf("%s_%s_R%d", lib, drug, rep)
    y <- baseline[[lib]] + stats::rnorm(96, 0, 0.1) - 0.8 * on_edge * (plate %in% edge_plates)
    rows[[plate]] <- data.frame(Gene = sprintf("%s_S%02d", lib, 1:96), Drug = drug, Batch = "Screen_1",
                                Replicate = rep, Plate = plate, Library = lib, wells, Value = 2^y)
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

by_plate <- function(d, ...) {
  r <- chime_spatial_diagnostic(d, control_label = "Untreated", n_perm = 199, ...)
  r <- r[order(r$Plate), ]
  rownames(r) <- NULL
  r
}

test_that("a treated plate meets only controls of its own library plate", {
  d <- make_library_table()
  expect_no_warning(r <- by_plate(d))
  expect_equal(nrow(r), 6)
  expect_true(all(r$Contrast == "matched_control"))
  expect_true(all(r$Gene_Match_Rate == 1))
  expect_false(any(r$Flag))
  # naming the library plate, or looking at each one alone, changes nothing
  expect_identical(by_plate(d, library_plate_col = "Library"), r)
  alone <- rbind(by_plate(d[d$Library == "L1", ]), by_plate(d[d$Library == "L2", ]))
  expect_identical(alone, r)
})

test_that("a plate that did dry out is still flagged among several library plates", {
  r <- by_plate(make_library_table(edge_plates = "L2_DrugA_R2"))
  expect_equal(r$Plate[r$Flag], "L2_DrugA_R2")
})

test_that("a strain on several library plates is compared within its own", {
  d <- make_library_table(edge_plates = "L1_Untreated_R1")
  # the same reference strains sit in one column of both library plates
  shared <- d$Column == 6
  d$Gene[shared] <- paste0("Ref_", d$Row[shared])
  r <- by_plate(d)
  expect_true(all(r$Gene_Match_Rate == 1))
  expect_equal(r$Plate[r$Flag], "L1_DrugA_R1")
  expect_identical(r[4:6, ], {
    alone <- by_plate(d[d$Library == "L2", ])
    rownames(alone) <- 4:6
    alone
  })
})

test_that("wells with a different strain are left out, not averaged in", {
  d <- make_library_table()
  d <- d[d$Library == "L1" & d$Replicate == 1, ]
  moved <- which(d$Drug == "Untreated")[1:9]
  d$Gene[moved] <- paste0("Other_", 1:9)
  d$Value[moved] <- 1000
  r <- by_plate(d)
  expect_equal(r$Contrast, "matched_control")
  expect_equal(r$Gene_Match_Rate, 87 / 96)
  expect_equal(r$N_Wells, 87)
  expect_lt(r$Edge_Amplitude, 0.15)
})

test_that("a plate without a fitting control is named in a warning", {
  d <- make_library_table()
  lost <- d[!(d$Library == "L2" & d$Drug == "Untreated"), ]
  expect_warning(r <- by_plate(lost), "strain layout of: L2_DrugA_R1, L2_DrugA_R2, L2_DrugA_R3")
  expect_equal(r$Contrast, rep(c("matched_control", "within_plate"), each = 3))
  expect_equal(r$Gene_Match_Rate, rep(c(1, 0), each = 3))
  expect_warning(by_plate(lost, library_plate_col = "Library"), "strain layout of: L2_DrugA_R1")
  expect_error(by_plate(d, library_plate_col = "Nonsense"), "Missing required column")
})

test_that("the order of the rows does not matter", {
  d <- make_library_table(edge_plates = "L1_DrugA_R3")
  lost <- d[!(d$Library == "L2" & d$Drug == "Untreated"), ]
  withr::local_seed(8)
  shuffled <- function(x) x[sample(nrow(x)), ]
  want <- by_plate(d)
  want_lost <- suppressWarnings(by_plate(lost))
  for (i in 1:5) {
    expect_identical(by_plate(shuffled(d)), want)
    # also where a plate is tested on its own values
    expect_identical(suppressWarnings(by_plate(shuffled(lost))), want_lost)
  }
})

test_that("plates have streams of their own that depend on the seed", {
  plates <- sprintf("L%d_DrugA_R%d", rep(1:20, each = 20), 1:20)
  seeds <- vapply(plates, function(p) CGExplorer:::.chime_plate_seed(20261202, p), integer(1))
  expect_false(anyNA(seeds))
  expect_equal(anyDuplicated(seeds), 0L)
  d <- make_library_table()
  expect_false(identical(by_plate(d, seed = 1)$Edge_P, by_plate(d, seed = 2)$Edge_P))
  # no seed: the session's stream is used
  withr::local_seed(3)
  a <- by_plate(d, seed = NULL)
  expect_false(identical(a$Edge_P, by_plate(d, seed = NULL)$Edge_P))
})

test_that("chime_score() does not flag a clean library plate, in any row order", {
  d <- make_library_table()
  d$Type <- "Mutant"
  d$Batch <- paste0("Screen_", d$Replicate)
  score <- function(x) {
    r <- CGExplorer:::.chime_score_table(x, metric = "Value", control_drug = "Untreated")
    list(flagged = r$n_spatial_flagged, scores = r$scores[order(r$scores$Gene), "score"])
  }
  a <- score(d)
  expect_equal(a$flagged, 0L)
  withr::local_seed(9)
  expect_equal(score(d[sample(nrow(d)), ]), a)
})
