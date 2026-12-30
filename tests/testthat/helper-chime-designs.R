# Synthetic screens for the comparison with the reference implementation, as
# long tables in the shape the engine takes. Used by test-chime-parity.R and by
# data-raw/golden_chime.R, which writes the reference's answers to
# fixtures/golden_chime.csv.
make_nested_table <- function(seed, n_screens = 3L, n_tech = 2L,
                              drugs = c("Untreated", "DrugA"), n_genes = 60L,
                              edge_plates = character()) {
  withr::local_seed(seed, .rng_kind = "Mersenne-Twister", .rng_normal_kind = "Inversion",
                    .rng_sample_kind = "Rejection")
  true_eff <- stats::rnorm(n_genes, 0, 0.08)
  true_eff[1:6] <- c(-0.6, -0.5, -0.45, 0.45, 0.5, 0.6)
  gene_base <- stats::rnorm(n_genes, 0.5, 0.3)
  row <- rep(1:6, length.out = n_genes)
  col <- rep(1:10, each = 6, length.out = n_genes)
  on_edge <- row %in% c(1, 6) | col %in% c(1, 10)
  rows <- list()
  for (sc in seq_len(n_screens)) {
    b_shift <- stats::rnorm(1, 0, 0.1)
    for (dr in drugs) for (tr in seq_len(n_tech)) {
      pid <- sprintf("S%d_%s_R%d", sc, dr, tr)
      eff <- switch(dr, Untreated = 0, DrugA = 1, -0.8) * true_eff
      y <- gene_base + b_shift + eff + stats::rnorm(n_genes, 0, 0.15)
      if (pid %in% edge_plates) y[on_edge] <- y[on_edge] - 0.8
      rows[[length(rows) + 1L]] <- data.frame(
        Gene = sprintf("G%03d", seq_len(n_genes)), Type = "Mutant", Drug = dr,
        Batch = sprintf("Screen_%d", sc), Plate = pid, Replicate = tr,
        Row = LETTERS[row], Column = col, Value = pmax(2^y, 0.005), stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, rows)
}

# name = list(data, engine settings that differ from the default)
parity_designs <- function() list(
  nested = list(make_nested_table(101L), list()),
  joint = list(make_nested_table(202L, drugs = c("Untreated", "DrugA", "DrugB")),
               list(joint_model = TRUE)),
  one_plate_per_cell = list(make_nested_table(303L, n_tech = 1L), list()),
  flagged_collapsed = list(make_nested_table(404L, edge_plates = c("S2_DrugA_R1", "S3_DrugA_R2")), list()),
  flagged_plate_stratum = list(make_nested_table(404L, edge_plates = c("S2_DrugA_R1", "S3_DrugA_R2")),
                               list(error_stratum = "plate"))
)

parity_columns <- c("effect_size", "effect_size_raw", "score", "se", "p_value", "q_value",
                    "df_residual", "Shrink_Tau2")

# The reference script finds its spatial diagnostic only when it runs from its
# own folder, so the file next to it is loaded first.
load_reference <- function(path) {
  env <- new.env(parent = globalenv())
  diagnostic <- file.path(dirname(path), "chime_spatial_diagnostic.R")
  if (file.exists(diagnostic)) sys.source(diagnostic, envir = env)
  sys.source(path, envir = env)
  env
}

run_reference <- function(ref, design) {
  do.call(ref$score_chime,
          c(list(design[[1]], metric = "Value", control_drug = "Untreated"), design[[2]]))
}
