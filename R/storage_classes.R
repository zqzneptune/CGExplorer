# The storage records behind chime_storage_plate() and chime_storage_batch().
#
# These two classes are a file format, not an analysis container: an analysis
# uses a chime_dataset (reads) or a SummarizedExperiment (endpoints). Their
# names and slots are frozen, because stored files must stay readable, and
# they are not exported: objects are only made by the two constructors above.

setClass(
  "Plate",
  slots = c(
    uuid = "character",               # derived from the batch and plate IDs
    slot_id = "character",            # instrument slot, such as "S1L1"
    label = "character",
    treatment = "character",
    replicate = "integer",
    media = "character",
    layout = "data.frame",
    assays = "list",                  # growth, final and staining reads
    staining_hr = "numeric",          # hours after t0, NA if there was none
    staining_confirmed = "logical",
    t0 = "POSIXct",
    t_end = "POSIXct",
    timezone = "character",
    metrics = "list",
    qc_flags = "list",
    provenance = "list",
    is_merged = "logical"
  ),
  prototype = list(
    uuid = NA_character_,
    slot_id = NA_character_,
    label = NA_character_,
    treatment = NA_character_,
    replicate = 1L,
    media = NA_character_,
    layout = data.frame(),
    assays = list(growth = data.frame(), final = NULL, staining = NULL),
    staining_hr = NA_real_,
    staining_confirmed = FALSE,
    t0 = as.POSIXct(NA),
    t_end = as.POSIXct(NA),
    timezone = "UTC",
    metrics = list(),
    qc_flags = list(),
    provenance = list(),
    is_merged = FALSE
  )
)

setValidity("Plate", function(object) {
  errors <- character()
  if (is.null(object@assays$growth) || nrow(object@assays$growth) == 0) {
    errors <- c(errors, "@assays$growth must be a non-empty data.frame")
  }
  if (length(object@uuid) != 1 || is.na(object@uuid)) {
    errors <- c(errors, "uuid must be a valid length-1 character string")
  }
  if (length(errors) == 0) TRUE else errors
})

setClass(
  "Batch",
  slots = c(
    uuid = "character",
    name = "character",
    plate_uuids = "character",
    scores = "list",
    scoring_params = "list",
    created_at = "POSIXct"
  ),
  prototype = list(
    uuid = NA_character_,
    name = NA_character_,
    plate_uuids = character(),
    scores = list(),
    scoring_params = list(),
    # never the time the package was built: the constructor sets it
    created_at = as.POSIXct(NA)
  )
)

setValidity("Batch", function(object) {
  if (length(object@plate_uuids) < 2) "A Batch must reference at least 2 plate UUIDs" else TRUE
})

setMethod("show", "Plate", function(object) {
  n <- vapply(object@assays, function(a) if (is.null(a)) 0L else nrow(a), integer(1))
  cat(sprintf("<stored plate> %s: %s in %s, replicate %d\n", object@label, object@treatment,
              object@media, object@replicate))
  cat(sprintf("  %d wells; reads: %s\n", nrow(object@layout),
              paste(names(n), n, sep = " ", collapse = ", ")))
  cat("  id:", object@uuid, "\n")
})

setMethod("show", "Batch", function(object) {
  cat(sprintf("<stored batch> %s: %d plates\n", object@name, length(object@plate_uuids)))
  cat("  id:", object@uuid, "\n")
})
