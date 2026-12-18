# S4 Class representing a Chemo-Genomic Plate

S4 Class representing a Chemo-Genomic Plate

## Slots

- `uuid`:

  character. Internal UUID.

- `slot_id`:

  character. E.g. "S1L1".

- `label`:

  character. User-facing name.

- `treatment`:

  character. Treatment label, e.g. "DrugA"; untreated plates carry
  `chime_options()$control_label` (see
  [chime_conventions](https://zqzneptune.github.io/CGExplorer/reference/chime_conventions.md)).

- `replicate`:

  integer. Biological replicate number.

- `media`:

  character. Growth media label.

- `layout`:

  data.frame. Well map.

- `assays`:

  list. Named list of assay data.frames (growth, final, staining).

- `staining_hr`:

  numeric. Hours post t0 when staining was performed (NA if unknown).

- `staining_confirmed`:

  logical. TRUE after user confirms staining detection.

- `t0`:

  POSIXct. Earliest DateTime in assays\$growth.

- `t_end`:

  POSIXct. Latest DateTime across all non-NULL assays.

- `timezone`:

  character. Olson time zone of the read times (default "UTC").

- `metrics`:

  list. Populated by compute_metrics().

- `qc_flags`:

  list. QC results.

- `provenance`:

  list. Audit trail records.

- `is_merged`:

  logical. TRUE if created from merge_plates().
