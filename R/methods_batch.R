#' @include classes.R generics.R
NULL

#' Validate plate eligibility and layout uniformity for a batch
#'
#' @param registry PlateRegistry
#' @param uuids character vector of plate UUIDs
#' @return TRUE if valid, otherwise throws an error
#' @export
validate_batch_plates <- function(registry, uuids) {
  if (length(uuids) < 2) stop("A Batch must reference at least 2 plates.")
  
  plates <- registry@plates[uuids]
  for (u in uuids) {
    p <- plates[[u]]
    if (is.null(p)) stop(sprintf("Plate %s not found in registry.", u))
    
    # 1. Usability / QC Passed Check
    is_passed <- if (!is.null(p@qc_flags$qc_passed)) isTRUE(p@qc_flags$qc_passed) else TRUE
    if (!is_passed) {
      plate_name <- ifelse(is.na(p@label) || p@label == "", p@slot_id, p@label)
      stop(sprintf("Plate '%s' is marked FAILED and cannot be included in a batch.", plate_name))
    }
  }
  
  # 2. Strict Layout Uniformity Check
  ref_layout <- plates[[1]]@layout
  if (nrow(ref_layout) > 0) {
    for (i in 2:length(plates)) {
      curr_layout <- plates[[i]]@layout
      if (!isTRUE(all.equal(ref_layout, curr_layout, check.attributes = FALSE))) {
        stop("Layout mismatch detected: All plates in a batch must share the exact same 384-well layout sheet.")
      }
    }
  }
  
  return(TRUE)
}


