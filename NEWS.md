# CGExplorer 0.5.0.9000

## Changes that affect results

* `Score` is now the unshrunk effect, the estimate that `SE`, `t`, `P_Value`
  and `Q_Value` belong to. The posterior-mean effect is in the new column
  `Score_Shrunk`; `Effect_Raw` is gone. The confidence interval uses the
  moderated total degrees of freedom (`DF_Total`), so the interval of a hit
  never contains 0.
* The degrees of freedom spent on detrending a plate are now charged when
  technical replicate plates are averaged. The charge was lost before.
* A seed gives the same data whatever random number generator the session
  uses, and `chime_spatial_diagnostic()` no longer evaluates its `data`
  argument under its own seed.
* `chime_spatial_diagnostic()` compares a treated plate only with control
  plates that carry the same strain layout, and pairs wells on position and
  strain. In a library that spans several plates, wells holding different
  strains were pooled before, and clean plates could be flagged. The new
  argument `library_plate_col` names the library plate; without it, layouts
  are told apart by their strains. A plate that no control plate fits now gives
  a warning.
* `chime_spatial_diagnostic()` gives each plate its own permutation stream,
  derived from `seed` and the plate's identifiers. Results no longer depend on
  the order of the rows. P-values move slightly for the same `seed`.
* `withr` 3.0.3 or later is required: `local_seed()` in 3.0.2 does not restore
  the caller's random stream.

## Working with other Bioconductor packages

* `chime_to_se()` and `chime_from_se()` convert well endpoints to and from a
  `SummarizedExperiment`; `chime_score()`, `chime_score_quick()` and
  `chime_score_zscore()` take one directly. `chime_profiles_se()` returns the
  strain-by-plate values behind a result.
* The `Plate`, `Batch` and `PlateRegistry` classes, their methods, and
  `parse_tecan_txt()` and `parse_plate_layout()` are removed. Use
  `chime_dataset()`, `chime_read_tecan()` and `chime_read_layout()`. Stored
  files written with `chime_storage_plate()` and `chime_storage_batch()` stay
  readable.
* `export_batch_growth_curves_pdf()` takes a `chime_dataset()` and
  `plot_plate_qc_layout()` a table of well metrics. All colour scales of the
  latter work now, the default included.

## Documentation

* `vignette("chime-method")` compares the methods at one hit rule over 60
  simulated screens; the script is in `inst/scripts`.
* The test suite compares the scoring engine with stored results of the
  reference implementation on synthetic designs.

## Reading a screen in

* `chime_read_layout()` reads and checks a plate layout: an Excel sheet drawn
  like the plate, or a list with one line per well. `chime_manifest()` does
  the same for the per-plate manifest. Both take `.xlsx`, tab-delimited
  `.txt` and `.tsv`, and `.csv` files.
* `chime_read_tecan()` reads the plate reader's text export, and
  `chime_ingest_plates()` assembles the plates: it stitches plates that moved
  slot mid-run, separates growth from staining reads and takes the final stain
  read.
* A complete set of mock input files comes with the package, in
  `system.file("extdata", package = "CGExplorer")`: a layout, in Excel and as text, a
  manifest and three plate reader exports. The examples and `vignette("CGExplorer")` start
  from them.

## Preprocessing and quality control

* `chime_blank_correct()`, `chime_endpoints()`, `chime_trapz_auc()` and
  `chime_growth_cutoff_cycle()` turn readings into well endpoints. Wells with
  no usable reading get `NA` endpoints.
* `chime_flag_wells()` and `chime_apply_flags()` flag wells that contradict
  what they are supposed to be, without deleting anything.
* `chime_plate_qc()` and `chime_apply_plate_qc()` judge each plate on its own
  controls.
* `chime_detector_qc()` reports whether a strain's readings leave room for a
  treatment effect to be seen at all.
* `chime_spatial_diagnostic()` tests a plate for values that depend on where
  a well sits rather than what is in it.
* Plate edges follow the plate's own format (96, 384 or 1536 wells).

## Scoring

* `chime_score()` scores a screen with CHIME (Chemogenomic Hierarchical
  Interaction Modeling with Empirical Bayes): plate-centred log values, a
  spatial safeguard, plate weighting gated on the residual MAD, and a linear
  model per strain with empirical-Bayes moderation.
* `chime_preset()` holds the engine's settings as named presets
  (`"benchmark"`, `"robust"`, `"none"`), and any of them can be overridden by
  name. A run records what it used.
* `chime_decouple_biofilm()` removes the part of a biofilm stain that is
  explained by growth, robustly and within each plate.
* The app (`run_cgexplorer_app()`) scores with CHIME or with quick scoring,
  and shows the plates each run weighted down or corrected.
* `chime_score_quick()` and `chime_score_zscore()` are simpler methods to
  compare with. `chime_compare_results()` shows what moved between two runs.
* `score_batch_dataset()`, `score_batch_metric_combined()`,
  `huber_pheno_stats()`, `filter_low_growth_mutants()`, `score_batch()` and
  `get_scores()` are removed; use `chime_score()`.

## Plots and export

* `plot_chime_plate_map()`, `plot_chime_growth_curves()`,
  `plot_chime_volcano()` and `plot_chime_profile()`.
* `chime_export()` writes a result as files: scores, hits, plates, the
  settings used and the run's notes. `chime_result_code()` gives the code that
  reproduces it, for every scoring method.

## Simulated screens

* `chime_simulate()`, `chime_artifacts()` and `chime_truth()` build a screen
  from parameters, with plate artifacts and a ground truth to check a method
  against.

## Settings and storage

* `chime_options()` holds two settings: `control_label`, the treatment label
  of untreated control plates (default `"Untreated"`), and `timezone`
  (default `"UTC"`). `?chime_conventions` is the reference for labels, well
  types, well names, time and the storage format.
* Layouts mark optional in-plate untreated wells with `Is_Inplate_Control`.
* `chime_storage_plate()`, `chime_storage_batch()`, `chime_validate_storage()`,
  `chime_storage_schema()` and `chime_storage_uuid()` define the storage
  format (schema 2): reproducible IDs, correct read times, and QC stored with
  the plate.
