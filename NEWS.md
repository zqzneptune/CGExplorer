# CGExplorer NEWS

## CGExplorer (development version, to be released as 0.6.0)

Version 0.5.0 is skipped: that number was used by an unreleased snapshot.

### New Features
- `chime_read_warehouse()` reads plates stored in a chemogenomics data
  warehouse straight into the CHIME ingest tables, with optional checksum
  verification of frozen batches.
- `chime_storage_plate()`, `chime_storage_batch()`, `chime_validate_storage()`,
  `chime_storage_schema()` and `chime_storage_uuid()` define the storage
  format (schema 2): reproducible IDs, correct read times, and QC stored with
  the plate.
- CHIME ingest: `chime_read_tecan()`, `chime_growth_cutoff_cycle()`,
  `chime_trapz_auc()`, `chime_ingest_plates()`, `chime_blank_correct()`.
- `chime_options()`: the package's two settings, shared by every function and
  the app: `control_label` (the treatment label of untreated control plates,
  default `"Untreated"`) and `timezone` (default `"UTC"`).
  `run_cgexplorer_app()` accepts both.
- `?chime_conventions`: one reference for treatment labels, well types
  (including `Reference`), optional in-plate controls, well naming, time and
  the storage format.

### Removed
- The v0.4 scoring (`score_batch_dataset()`, `score_batch_metric_combined()`,
  `huber_pheno_stats()`, `filter_low_growth_mutants()`, the `score_batch()` and
  `get_scores()` methods) and the app's Scoring tab. CHIME scoring replaces them.

### Changed
- The untreated control label is no longer fixed; it is the `control_label`
  setting. A plate without a treatment is shown as "Unspecified".
- Layouts use `Is_Inplate_Control` (renamed) for the optional
  in-plate untreated wells.
- The default time zone of new `Plate` objects is `"UTC"`.
- The upload and plate-edit forms offer media and treatments from the loaded
  data only.

## CGExplorer 0.4.0 and earlier

Versions up to 0.4.0 were development releases. Their scoring has been removed
(see above) and they are no longer distributed.
