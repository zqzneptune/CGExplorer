# The method comparison shown in vignette("chime-method").
#
# Three scenarios, 20 simulated screens each. Every method calls a hit by the
# same rule, q < 0.05 with no minimum effect, so that a difference between two
# methods is not a difference between two thresholds. The plate z-score method
# has no q-value and is left out for that reason.
#
# Run from the package root, with the package installed:
#   Rscript inst/scripts/benchmark_simulation.R [output.csv] [cores]
# One row per scenario, seed and method. The seeds make the run reproducible.

library(CGExplorer)

args <- commandArgs(trailingOnly = TRUE)
out_file <- if (length(args) >= 1) args[1] else file.path("inst", "scripts", "benchmark_simulation.csv")
cores <- if (length(args) >= 2) as.integer(args[2]) else 1L

scenarios <- list(
  clean = chime_artifacts(),
  edge = chime_artifacts(edge = 0.3, evaporation_plates = 2),
  noisy_plate = chime_artifacts(noise_plates = 1)
)
seeds <- 201:220

methods <- list(
  CHIME = function(ds) chime_score(ds),
  CHIME_no_safeguards = function(ds) chime_score(ds, preset = "none"),
  moderated_t = function(ds) chime_score_quick(ds, q_alpha = 0.05, min_score = 0)
)

one <- function(scenario, seed) {
  ds <- chime_simulate(n_screens = 3, seed = seed, artifacts = scenarios[[scenario]])
  truth <- chime_truth(ds)
  do.call(rbind, lapply(names(methods), function(m) {
    s <- methods[[m]](ds)$scores
    s <- merge(s[s$Type == "Mutant", ], truth, by = c("Gene", "Media", "Drug"))
    hits <- sum(s$Hit)
    data.frame(
      Scenario = scenario, Seed = seed, Method = m,
      True_Hits = sum(s$Is_Hit_Growth), Hits = hits,
      True_Positives = sum(s$Hit & s$Is_Hit_Growth),
      Power = mean(s$Hit[s$Is_Hit_Growth]),
      FDP = sum(s$Hit & !s$Is_Hit_Growth) / max(hits, 1),
      CI_Crosses_Zero = sum(s$Hit & s$CI_Low <= 0 & s$CI_High >= 0),
      Slope = unname(stats::coef(stats::lm(Score ~ True_Growth_Log2, s, subset = s$Is_Hit_Growth))[2])
    )
  }))
}

grid <- expand.grid(seed = seeds, scenario = names(scenarios), stringsAsFactors = FALSE)
res <- parallel::mclapply(seq_len(nrow(grid)), function(i) one(grid$scenario[i], grid$seed[i]),
                          mc.cores = cores, mc.preschedule = FALSE)
res <- do.call(rbind, res)
num <- vapply(res, is.double, logical(1))
res[num] <- lapply(res[num], round, 4)
utils::write.csv(res, out_file, row.names = FALSE, quote = FALSE)
