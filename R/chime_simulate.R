# A parametric screen simulator.
#
# Everything the package ships for demonstration, examples, vignettes and
# tests is generated here, from parameters alone: no measured data of any kind
# is used, resampled or embedded. The generator writes a complete
# chime_dataset, so simulated screens go through exactly the same functions as
# real ones, and carries the ground truth it used, so a method can be scored
# against what was put in.

#' Plate artifacts for a simulated screen
#'
#' The systematic problems a real plate reader run has, as a set of
#' parameters. Every one is off at zero, so `chime_artifacts()` with no
#' arguments gives clean plates, and each can be raised on its own to see what
#' it does to a method.
#'
#' @param edge Growth lost by wells on the outer ring, in log2 units
#'   (evaporation and faster cooling at the plate's edge). Applied to every
#'   plate.
#' @param evaporation_plates Number of plates that additionally suffer heavy
#'   evaporation: their edge loss is tripled and their wells get extra noise.
#' @param gradient Amplitude, in log2 units, of a smooth corner-to-corner
#'   gradient across a plate (uneven incubation). Applied to
#'   `gradient_plates` plates.
#' @param gradient_plates Number of plates that carry a gradient.
#' @param outlier_fraction Fraction of wells that are single-well outliers
#'   (a bubble, a pipetting miss, a scratch), shifted by `outlier_size`.
#' @param outlier_size Size of a single-well outlier, in log2 units; the
#'   direction is random.
#' @param blank_contamination Fraction of blank wells that grow anyway. They
#'   are marked in the dataset's QC flags, as a lab's QC would mark them.
#' @param detector_max Highest OD the reader can report; readings are capped
#'   there. `Inf` means no ceiling.
#' @param noise_plates Number of plates whose well-level noise is doubled
#'   (a degraded run that plate weighting should notice).
#' @return A list of artifact settings, for the `artifacts` argument of
#'   [chime_simulate()].
#' @examples
#' chime_artifacts()                        # clean plates
#' chime_artifacts(edge = 0.3, gradient = 0.4, gradient_plates = 2)
#' @seealso [chime_simulate()]
#' @export
chime_artifacts <- function(edge = 0, evaporation_plates = 0,
                            gradient = 0, gradient_plates = 0,
                            outlier_fraction = 0, outlier_size = 2,
                            blank_contamination = 0, detector_max = Inf,
                            noise_plates = 0) {
  num1 <- function(x, nm, min = -Inf, max = Inf) {
    if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < min || x > max) {
      stop(nm, " must be one number", if (is.finite(min)) paste(" >=", min),
           if (is.finite(max)) paste(" and <=", max), call. = FALSE)
    }
    as.numeric(x)
  }
  structure(list(
    edge = num1(edge, "edge", 0),
    evaporation_plates = as.integer(num1(evaporation_plates, "evaporation_plates", 0)),
    gradient = num1(gradient, "gradient", 0),
    gradient_plates = as.integer(num1(gradient_plates, "gradient_plates", 0)),
    outlier_fraction = num1(outlier_fraction, "outlier_fraction", 0, 1),
    outlier_size = num1(outlier_size, "outlier_size", 0),
    blank_contamination = num1(blank_contamination, "blank_contamination", 0, 1),
    detector_max = num1(detector_max, "detector_max", 0),
    noise_plates = as.integer(num1(noise_plates, "noise_plates", 0))
  ), class = "chime_artifacts")
}

#' @export
print.chime_artifacts <- function(x, ...) {
  on <- vapply(names(x), function(n) {
    v <- x[[n]]
    !(v == 0 || (n == "detector_max" && !is.finite(v)) || (n == "outlier_size" && x$outlier_fraction == 0))
  }, logical(1))
  cat("<chime_artifacts>", if (!any(on)) "clean plates\n" else "\n")
  for (n in names(x)[on]) cat(sprintf("  %-20s %s\n", n, format(x[[n]])))
  invisible(x)
}

.chime_sim_layout <- function(n_rows, n_cols, n_strains, n_blank, n_wt, prefix) {
  wells <- as.vector(t(outer(.chime_row_letters(n_rows), seq_len(n_cols),
                             function(r, k) sprintf("%s%02d", r, k))))
  n <- length(wells)
  if (n_blank + n_wt >= n) stop("no room left for strains on this plate format", call. = FALSE)
  free <- seq_len(n)
  # blanks and wild-type controls sit at evenly spaced positions, so they are
  # spread over the plate instead of filling one column
  pick <- function(pool, k) if (k <= 0) integer(0) else pool[round(seq(1, length(pool), length.out = k))]
  i_blank <- pick(free, n_blank)
  free <- setdiff(free, i_blank)
  i_wt <- pick(free, n_wt)
  free <- setdiff(free, i_wt)
  if (is.null(n_strains)) n_strains <- length(free)
  if (n_strains > length(free)) {
    stop(sprintf("%d strains do not fit: this format has room for %d", n_strains, length(free)), call. = FALSE)
  }
  gene <- rep(NA_character_, n)
  type <- rep("Empty", n)
  gene[i_blank] <- "Blank"; type[i_blank] <- "Blank"
  gene[i_wt] <- "WT"; type[i_wt] <- "WT_Control"
  i_mut <- free[seq_len(n_strains)]
  gene[i_mut] <- sprintf("%s%03d", prefix, seq_len(n_strains))
  type[i_mut] <- "Mutant"
  gene[is.na(gene)] <- "Empty"
  data.frame(Well = wells, Gene = gene, Type = type, stringsAsFactors = FALSE)
}

#' Growth saturating towards `max_od`: untouched below the knee, then bending
#' over smoothly, so a well with a problem flattens out instead of reporting
#' an impossible OD (and no two wells sit at exactly the same ceiling).
#' @noRd
.chime_saturate <- function(x, max_od, knee = 0.8) {
  k <- knee * max_od
  over <- !is.na(x) & x > k
  x[over] <- k + (max_od - k) * (1 - exp(-(x[over] - k) / (max_od - k)))
  x
}

.chime_row_letters <- function(n) {
  if (n <= 26) return(LETTERS[seq_len(n)])
  c(LETTERS, paste0("A", LETTERS))[seq_len(n)]
}

.chime_formats_named <- c("96" = 96L, "384" = 384L, "1536" = 1536L)

#' Simulate a chemogenomic screen
#'
#' Generates a complete screen from parameters: a strain library grown with
#' and without treatment, over several biological screens, read over time, and
#' optionally stained for biofilm. The result is an ordinary
#' [chime_dataset()], so it goes through every function of the package the way
#' measured data does, and it carries the effects that were put in, which
#' [chime_truth()] returns.
#'
#' Use it to try the package out, to see what an artifact does to a result,
#' and to check a scoring method against a known answer.
#'
#' @param n_strains Number of library strains. `NULL` (default) fills the
#'   plate.
#' @param n_screens Number of biological screens (batches). Each screen has
#'   its own strain-by-screen variation, which is what makes a screen a
#'   replicate rather than a copy.
#' @param treatments Treatment labels, one plate set each. The untreated
#'   control plates are added automatically, labelled `control_label`.
#' @param n_replicates Technical replicate plates per screen and treatment.
#' @param media Medium label.
#' @param format Plate format: 96, 384 or 1536 wells.
#' @param n_blank,n_wt Number of blank and wild-type control wells per plate.
#' @param hit_fraction Fraction of strains that respond to a treatment
#'   (their growth changes beyond the library-wide shift). A poor grower can
#'   be a hit too; growing badly is not by itself a response.
#' @param effect_range Smallest and largest absolute strain effect, in log2
#'   units; each hit draws uniformly from this range, with a random sign.
#' @param biofilm_hit_fraction Fraction of strains whose **biofilm** changes
#'   under treatment, independently of their growth. These are what biofilm
#'   decoupling is meant to find.
#' @param treatment_shift Library-wide growth change under treatment, in log2
#'   units (a treatment usually slows everything down a little). Scoring is
#'   relative to the library, so this shift should not become hits.
#' @param fitness_sd Spread of the library, in log2 units: how much ordinary
#'   strains differ from each other in how well they grow.
#' @param slow_fraction Fraction of strains that grow poorly in this medium
#'   (auxotrophs and the like). A real library has a long tail of them, and
#'   they are not hits: they grow just as poorly without the treatment.
#' @param slow_effect Smallest and largest handicap of a poor grower, in log2
#'   units.
#' @param screen_sd,well_sd Standard deviation, in log2 units, of the
#'   strain-by-screen variation and of the well-to-well variation.
#' @param base_od The OD a typical well of the library reaches.
#' @param stain_level The stain reading of a typical well.
#' @param n_reads,interval_hr Number of growth reads and the hours between
#'   them.
#' @param max_od The OD a well's growth saturates towards, as a culture does
#'   when the medium runs out. Wells well below it are unaffected; higher ones
#'   bend over smoothly and approach it. It bounds the artifacts too, so a
#'   well with a problem flattens out instead of reporting an impossible OD.
#' @param stain If `TRUE` (default), a final biofilm stain read is taken.
#' @param biofilm_growth_slope How strongly biofilm follows growth within a
#'   plate (log2 stain per log2 growth). This coupling is what
#'   growth-adjusted biofilm removes; set it to 0 for independent biofilm.
#' @param artifacts Plate artifacts, from [chime_artifacts()].
#' @param control_label Label for the untreated control plates.
#' @param gene_prefix Prefix for the made-up strain names (`"g001"`, ...).
#' @param seed Random seed. `NULL` leaves the stream alone; a number makes the
#'   dataset reproducible.
#' @param name Name of the dataset.
#' @details
#' Each well's growth is a logistic curve. Its capacity is built on the log2
#' scale from the strain's own fitness, its variation in that screen, the
#' library-wide treatment shift, the strain's response to the treatment, and
#' well noise; artifacts are added on the same scale, and the result saturates
#' towards `max_od`. Blank wells hold medium
#' only. The biofilm stain follows the well's growth with slope
#' `biofilm_growth_slope`, plus any biofilm-specific response.
#'
#' Nothing here is taken from measured data: the generator is parametric
#' throughout, and the strain, medium and treatment names are invented.
#' @return A [chime_dataset()] whose `meta$truth` holds the effects used; see
#'   [chime_truth()].
#' @examples
#' ds <- chime_simulate(format = 96, n_screens = 2, n_reads = 12, seed = 1)
#' ds
#' head(chime_truth(ds))
#'
#' # the same screen on plates with a bad edge and a corner gradient
#' dirty <- chime_simulate(format = 96, n_screens = 2, n_reads = 12, seed = 1,
#'                         artifacts = chime_artifacts(edge = 0.4, gradient = 0.5,
#'                                                     gradient_plates = 2))
#' @seealso [chime_truth()], [chime_artifacts()], [chime_dataset()]
#' @export
chime_simulate <- function(n_strains = NULL, n_screens = 3, treatments = "DrugA",
                           n_replicates = 1, media = "MediumA", format = 384,
                           n_blank = NULL, n_wt = NULL,
                           hit_fraction = 0.08, effect_range = c(0.3, 1.5),
                           biofilm_hit_fraction = 0.05, treatment_shift = -0.25,
                           fitness_sd = 0.25, slow_fraction = 0.15, slow_effect = c(0.8, 3),
                           screen_sd = 0.12, well_sd = 0.10,
                           base_od = 0.6, stain_level = 1.3,
                           n_reads = 25, interval_hr = 1, max_od = 1.6, stain = TRUE,
                           biofilm_growth_slope = 0.4,
                           artifacts = chime_artifacts(),
                           control_label = chime_options()$control_label,
                           gene_prefix = "g", seed = NULL, name = "simulated") {
  if (!inherits(artifacts, "chime_artifacts")) {
    stop("artifacts must come from chime_artifacts()", call. = FALSE)
  }
  format <- as.character(format)
  if (!format %in% names(.chime_formats_named)) {
    stop("format must be 96, 384 or 1536", call. = FALSE)
  }
  if (!length(treatments) || !is.character(treatments) || any(!nzchar(treatments))) {
    stop("treatments must be one or more non-empty labels", call. = FALSE)
  }
  if (control_label %in% treatments) {
    stop("control_label (\"", control_label, "\") cannot also be a treatment", call. = FALSE)
  }
  if (length(effect_range) != 2 || any(effect_range < 0) || effect_range[1] > effect_range[2]) {
    stop("effect_range must be two non-negative numbers, smallest first", call. = FALSE)
  }
  if (n_reads < 3) stop("n_reads must be at least 3", call. = FALSE)
  if (!is.numeric(max_od) || length(max_od) != 1L || is.na(max_od) || max_od <= 0) {
    stop("max_od must be one positive number", call. = FALSE)
  }

  if (!is.null(seed)) {
    old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
    on.exit(if (!is.null(old)) assign(".Random.seed", old, envir = globalenv()) else
      suppressWarnings(rm(".Random.seed", envir = globalenv())), add = TRUE)
    set.seed(seed)
  }

  n_wells <- .chime_formats_named[[format]]
  n_rows <- switch(format, "96" = 8L, "384" = 16L, "1536" = 32L)
  n_cols <- as.integer(n_wells / n_rows)
  if (is.null(n_blank)) n_blank <- max(4L, as.integer(n_wells / 24))
  if (is.null(n_wt)) n_wt <- max(4L, as.integer(n_wells / 24))

  lay <- .chime_sim_layout(n_rows, n_cols, n_strains, as.integer(n_blank), as.integer(n_wt), gene_prefix)
  lay$Row <- sub("[0-9]+$", "", lay$Well)
  lay$Col <- as.integer(sub("^[A-Z]+", "", lay$Well))
  lay$Is_Edge <- .chime_is_edge(lay$Row, lay$Col, n_rows = n_rows, n_cols = n_cols)
  strains <- lay$Gene[lay$Type == "Mutant"]
  n_strains <- length(strains)

  # --- what is true about each strain -------------------------------------
  # Ordinary strains differ modestly; on top of that a real library carries a
  # long tail of strains that grow poorly in a given medium.
  fitness <- stats::rnorm(n_strains, 0, fitness_sd)
  slow <- stats::runif(n_strains) < slow_fraction
  fitness[slow] <- fitness[slow] - stats::runif(sum(slow), slow_effect[1], slow_effect[2])
  names(fitness) <- strains
  arms <- c(control_label, treatments)
  truth <- do.call(rbind, lapply(treatments, function(d) {
    hit_g <- stats::runif(n_strains) < hit_fraction
    hit_b <- stats::runif(n_strains) < biofilm_hit_fraction
    size <- function(k) stats::runif(k, effect_range[1], effect_range[2]) * sample(c(-1, 1), k, replace = TRUE)
    eg <- rep(0, n_strains); eg[hit_g] <- size(sum(hit_g))
    eb <- rep(0, n_strains); eb[hit_b] <- size(sum(hit_b))
    data.frame(Gene = strains, Media = media, Drug = d,
               True_Growth_Log2 = eg, True_Biofilm_Log2 = eb,
               Is_Hit_Growth = hit_g, Is_Hit_Biofilm = hit_b,
               Is_Slow_Grower = unname(slow), stringsAsFactors = FALSE)
  }))

  # strain-by-screen variation: the reason screens are replicates, not copies
  screens <- sprintf("Screen_%d", seq_len(n_screens))
  screen_eff <- matrix(stats::rnorm(n_strains * n_screens, 0, screen_sd),
                       nrow = n_strains, dimnames = list(strains, screens))

  plates <- expand.grid(Drug = arms, Screen = screens, Rep = seq_len(n_replicates),
                        KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  plates <- plates[order(plates$Screen, plates$Drug != control_label, plates$Drug, plates$Rep), ]
  plates$Plate_ID <- sprintf("%s_%s_R%d", plates$Screen, gsub("[^A-Za-z0-9]", "", plates$Drug), plates$Rep)
  rownames(plates) <- NULL
  n_plates <- nrow(plates)

  # --- which plates carry which artifact -----------------------------------
  pick_plates <- function(k) if (k <= 0) character(0) else
    plates$Plate_ID[sample.int(n_plates, min(k, n_plates))]
  evap <- pick_plates(artifacts$evaporation_plates)
  grad <- pick_plates(artifacts$gradient_plates)
  noisy <- pick_plates(artifacts$noise_plates)

  t_hr <- seq(0, by = interval_hr, length.out = n_reads)
  blank_od <- 0.04                       # medium alone
  reads <- vector("list", n_plates)
  stains <- vector("list", n_plates)
  flags <- list()
  well_truth <- list()

  for (i in seq_len(n_plates)) {
    pid <- plates$Plate_ID[i]
    d <- plates$Drug[i]
    sc <- plates$Screen[i]
    treated <- d != control_label
    g <- lay$Gene
    is_mut <- lay$Type == "Mutant"
    is_wt <- lay$Type == "WT_Control"
    is_blank <- lay$Type == "Blank"

    # capacity on the log2 scale
    lc <- rep(NA_real_, nrow(lay))
    lc[is_mut] <- fitness[g[is_mut]] + screen_eff[g[is_mut], sc]
    lc[is_wt] <- stats::rnorm(sum(is_wt), 0, 0.05)
    if (treated) {
      lc <- lc + treatment_shift
      e <- truth[truth$Drug == d, ]
      lc[is_mut] <- lc[is_mut] + e$True_Growth_Log2[match(g[is_mut], e$Gene)]
    }
    sd_well <- well_sd * if (pid %in% noisy) 2 else 1
    lc <- lc + stats::rnorm(nrow(lay), 0, sd_well)

    # artifacts, on the same scale
    edge_loss <- artifacts$edge * if (pid %in% evap) 3 else 1
    if (edge_loss > 0) lc[lay$Is_Edge] <- lc[lay$Is_Edge] - edge_loss
    if (pid %in% evap) lc <- lc + stats::rnorm(nrow(lay), 0, well_sd)
    if (pid %in% grad && artifacts$gradient > 0) {
      rn <- (.chime_row_index(lay$Row) - 1) / max(1, n_rows - 1)
      cn <- (lay$Col - 1) / max(1, n_cols - 1)
      lc <- lc - artifacts$gradient * (1 - rn) * (1 - cn)
    }
    out_i <- integer(0)
    if (artifacts$outlier_fraction > 0) {
      out_i <- which(stats::runif(nrow(lay)) < artifacts$outlier_fraction & !is_blank)
      if (length(out_i)) {
        lc[out_i] <- lc[out_i] + artifacts$outlier_size * sample(c(-1, 1), length(out_i), replace = TRUE)
        well_truth[[length(well_truth) + 1L]] <-
          data.frame(Plate_ID = pid, Well = lay$Well[out_i], Problem = "outlier_well", stringsAsFactors = FALSE)
      }
    }

    cap <- 2^lc * base_od
    cap[is_blank] <- 0
    contam <- integer(0)
    if (artifacts$blank_contamination > 0) {
      contam <- which(is_blank & stats::runif(nrow(lay)) < artifacts$blank_contamination)
      if (length(contam)) {
        cap[contam] <- base_od * stats::runif(length(contam), 0.2, 0.8)
        flags[[length(flags) + 1L]] <-
          data.frame(Plate_ID = pid, Well = lay$Well[contam], QC_Flag = "Blank well grew",
                     stringsAsFactors = FALSE)
        well_truth[[length(well_truth) + 1L]] <-
          data.frame(Plate_ID = pid, Well = lay$Well[contam], Problem = "contaminated_blank",
                     stringsAsFactors = FALSE)
      }
    }
    cap <- .chime_saturate(pmax(cap, 0), max_od)   # a well cannot outgrow its medium

    # logistic growth, well by well
    lag <- stats::rnorm(nrow(lay), 6, 0.4)
    rate <- stats::rnorm(nrow(lay), 1.6, 0.12)
    od <- outer(t_hr, seq_len(nrow(lay)), function(tt, w) {
      blank_od + cap[w] / (1 + exp(-(tt - lag[w]) / rate[w]))
    })
    od <- od + stats::rnorm(length(od), 0, 0.004)
    if (is.finite(artifacts$detector_max)) od <- pmin(od, artifacts$detector_max)
    reads[[i]] <- data.frame(
      Plate_ID = pid, Well = rep(lay$Well, each = n_reads),
      Cycle = rep(seq_len(n_reads), nrow(lay)), Time_Hr = rep(t_hr, nrow(lay)),
      OD = as.vector(od), stringsAsFactors = FALSE)

    if (isTRUE(stain)) {
      lgrowth <- log2(pmax(cap, 1e-4))
      ls <- biofilm_growth_slope * (lgrowth - stats::median(lgrowth[is_mut])) +
        stats::rnorm(nrow(lay), 0, 0.15)
      if (treated) {
        e <- truth[truth$Drug == d, ]
        ls[is_mut] <- ls[is_mut] + e$True_Biofilm_Log2[match(g[is_mut], e$Gene)]
      }
      s_od <- stain_level * 2^ls
      s_od[is_blank & !seq_len(nrow(lay)) %in% contam] <- 0
      s_od <- s_od + 0.05 + stats::rnorm(nrow(lay), 0, 0.01)   # stain background
      if (is.finite(artifacts$detector_max)) s_od <- pmin(s_od, artifacts$detector_max)
      stains[[i]] <- data.frame(Plate_ID = pid, Well = lay$Well,
                                Biofilm_Stain_OD_Raw = pmax(s_od, 0),
                                Stain_Cycle_Used = n_reads + 1L, stringsAsFactors = FALSE)
    }
  }

  wells <- do.call(rbind, lapply(plates$Plate_ID, function(p) {
    data.frame(Plate_ID = p, Well = lay$Well, Gene = lay$Gene, Type = lay$Type,
               stringsAsFactors = FALSE)
  }))
  plate_tab <- data.frame(
    Plate_ID = plates$Plate_ID, Batch_ID = plates$Screen, Label = plates$Plate_ID,
    Media = media, Drug = plates$Drug, Bio_Rep = as.integer(sub("^Screen_", "", plates$Screen)),
    Tech_Rep = as.integer(plates$Rep), stringsAsFactors = FALSE)

  ds <- chime_dataset(
    do.call(rbind, reads),
    stain_df = if (isTRUE(stain)) do.call(rbind, stains) else NULL,
    plates = plate_tab, wells = wells,
    well_flags = if (length(flags)) do.call(rbind, flags) else NULL,
    name = name)

  ds$meta$simulated <- TRUE
  ds$meta$truth <- list(
    strains = truth,
    wells = if (length(well_truth)) do.call(rbind, well_truth) else
      data.frame(Plate_ID = character(0), Well = character(0), Problem = character(0)),
    plates = data.frame(Plate_ID = plates$Plate_ID,
                        Evaporation = plates$Plate_ID %in% evap,
                        Gradient = plates$Plate_ID %in% grad,
                        Extra_Noise = plates$Plate_ID %in% noisy, stringsAsFactors = FALSE),
    settings = list(n_strains = n_strains, n_screens = n_screens, treatments = treatments,
                    n_replicates = n_replicates, media = media, format = as.integer(n_wells),
                    control_label = control_label, treatment_shift = treatment_shift,
                    screen_sd = screen_sd, well_sd = well_sd, fitness_sd = fitness_sd,
                    slow_fraction = slow_fraction, base_od = base_od, stain_level = stain_level,
                    biofilm_growth_slope = biofilm_growth_slope, max_od = max_od,
                    effect_range = effect_range, seed = seed,
                    artifacts = artifacts))
  ds
}

#' What was put into a simulated screen
#'
#' The effects [chime_simulate()] used, so a scoring result can be compared
#' with the answer. `True_Growth_Log2` and `True_Biofilm_Log2` are the
#' strain's own response to the treatment, in log2 units, on top of the
#' library-wide shift; a strain with no response has 0.
#'
#' @param ds A dataset from [chime_simulate()].
#' @param what `"strains"` (default) for the per-strain effects, `"wells"` for
#'   the wells deliberately broken, `"plates"` for which plates carry an
#'   artifact, or `"settings"` for the parameters used.
#' @return A data frame, or for `"settings"` a list. Measured datasets have no
#'   truth, and the function says so.
#' @examples
#' ds <- chime_simulate(format = 96, n_screens = 2, n_reads = 12, seed = 1)
#' truth <- chime_truth(ds)
#' sum(truth$Is_Hit_Growth)
#' @seealso [chime_simulate()]
#' @export
chime_truth <- function(ds, what = c("strains", "wells", "plates", "settings")) {
  .chime_check_dataset(ds)
  what <- match.arg(what)
  if (is.null(ds$meta$truth)) {
    stop("This dataset was not simulated, so there is nothing it can be compared against.",
         call. = FALSE)
  }
  ds$meta$truth[[what]]
}
