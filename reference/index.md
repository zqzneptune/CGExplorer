# Package index

## Datasets

A screen, as the package holds it: readings, wells, plates and the
decisions made about them.

- [`chime_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_dataset.md)
  : Build a CHIME dataset
- [`chime_write_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_write_dataset.md)
  [`chime_read_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_write_dataset.md)
  : Save and open a CHIME dataset file
- [`chime_select()`](https://zqzneptune.github.io/CGExplorer/reference/chime_select.md)
  : Select plates for an analysis
- [`chime_check_selection()`](https://zqzneptune.github.io/CGExplorer/reference/chime_check_selection.md)
  : Check that a selection can be analysed
- [`chime_kinetic_df()`](https://zqzneptune.github.io/CGExplorer/reference/chime_kinetic_df.md)
  : Growth reads with well and plate annotations
- [`chime_endpoints()`](https://zqzneptune.github.io/CGExplorer/reference/chime_endpoints.md)
  : Well endpoints of a dataset
- [`chime_conventions`](https://zqzneptune.github.io/CGExplorer/reference/chime_conventions.md)
  [`CGExplorer-conventions`](https://zqzneptune.github.io/CGExplorer/reference/chime_conventions.md)
  : Data conventions and settings
- [`chime_options()`](https://zqzneptune.github.io/CGExplorer/reference/chime_options.md)
  : Package settings

## Reading a screen in

From the plate reader’s files to a dataset.

- [`chime_read_layout()`](https://zqzneptune.github.io/CGExplorer/reference/chime_read_layout.md)
  : Read a plate layout
- [`chime_manifest()`](https://zqzneptune.github.io/CGExplorer/reference/chime_manifest.md)
  : Describe the plates of a run
- [`chime_read_tecan()`](https://zqzneptune.github.io/CGExplorer/reference/chime_read_tecan.md)
  : Read a Tecan 384-well absorbance export
- [`chime_ingest_plates()`](https://zqzneptune.github.io/CGExplorer/reference/chime_ingest_plates.md)
  : Assemble plates from Tecan exports using a plate manifest
- [`chime_blank_correct()`](https://zqzneptune.github.io/CGExplorer/reference/chime_blank_correct.md)
  : Blank-correct growth and stain reads and extract well endpoints
- [`chime_growth_cutoff_cycle()`](https://zqzneptune.github.io/CGExplorer/reference/chime_growth_cutoff_cycle.md)
  : Find the last growth cycle in a combined growth + staining export
- [`chime_trapz_auc()`](https://zqzneptune.github.io/CGExplorer/reference/chime_trapz_auc.md)
  : Trapezoidal area under a growth curve

## Quality control

Looking at the wells and the plates before believing them.

- [`chime_flag_wells()`](https://zqzneptune.github.io/CGExplorer/reference/chime_flag_wells.md)
  : Flag wells that cannot be believed
- [`chime_apply_flags()`](https://zqzneptune.github.io/CGExplorer/reference/chime_apply_flags.md)
  : Put well flags on a dataset
- [`chime_plate_qc()`](https://zqzneptune.github.io/CGExplorer/reference/chime_plate_qc.md)
  : Judge each plate
- [`chime_apply_plate_qc()`](https://zqzneptune.github.io/CGExplorer/reference/chime_apply_plate_qc.md)
  : Put plate verdicts on a dataset
- [`chime_detector_qc()`](https://zqzneptune.github.io/CGExplorer/reference/chime_detector_qc.md)
  : Detector-range diagnostic
- [`chime_spatial_diagnostic()`](https://zqzneptune.github.io/CGExplorer/reference/chime_spatial_diagnostic.md)
  : Spatial artifact diagnostic

## Scoring

CHIME, and two simpler methods to compare it with.

- [`chime_score()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score.md)
  : Score a screen with CHIME
- [`chime_preset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_preset.md)
  : Engine settings, as a named preset
- [`chime_score_quick()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score_quick.md)
  : Quick chemogenomic scoring
- [`chime_score_zscore()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score_zscore.md)
  : Score a screen with plate z-scores
- [`chime_decouple_biofilm()`](https://zqzneptune.github.io/CGExplorer/reference/chime_decouple_biofilm.md)
  : Adjust the biofilm stain for growth
- [`chime_hits()`](https://zqzneptune.github.io/CGExplorer/reference/chime_hits.md)
  : Hits of a scoring result
- [`chime_compare_results()`](https://zqzneptune.github.io/CGExplorer/reference/chime_compare_results.md)
  : Compare two scoring results
- [`chime_result_code()`](https://zqzneptune.github.io/CGExplorer/reference/chime_result_code.md)
  : R code that reproduces a scoring result

## Plots

- [`plot_chime_growth_curves()`](https://zqzneptune.github.io/CGExplorer/reference/plot_chime_growth_curves.md)
  : Growth curves with QC highlights
- [`plot_chime_plate_map()`](https://zqzneptune.github.io/CGExplorer/reference/plot_chime_plate_map.md)
  : Plate map with QC highlights
- [`plot_chime_profile()`](https://zqzneptune.github.io/CGExplorer/reference/plot_chime_profile.md)
  : Profile of one strain across the plates of a scoring result
- [`plot_chime_volcano()`](https://zqzneptune.github.io/CGExplorer/reference/plot_chime_volcano.md)
  : Volcano plot of a scoring result
- [`chime_theme()`](https://zqzneptune.github.io/CGExplorer/reference/chime_theme.md)
  : ggplot theme for the exploration plots

## Simulated screens

Screens built from parameters, with a ground truth to check a method
against.

- [`chime_simulate()`](https://zqzneptune.github.io/CGExplorer/reference/chime_simulate.md)
  : Simulate a chemogenomic screen
- [`chime_artifacts()`](https://zqzneptune.github.io/CGExplorer/reference/chime_artifacts.md)
  : Plate artifacts for a simulated screen
- [`chime_truth()`](https://zqzneptune.github.io/CGExplorer/reference/chime_truth.md)
  : What was put into a simulated screen
- [`chime_example_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_example_dataset.md)
  : A small synthetic dataset

## Results out

- [`chime_export()`](https://zqzneptune.github.io/CGExplorer/reference/chime_export.md)
  : Write a result to files

## Storage

The record a data warehouse keeps of a plate.

- [`chime_storage_batch()`](https://zqzneptune.github.io/CGExplorer/reference/chime_storage_batch.md)
  :

  Build a storage `Batch` (schema 2)

- [`chime_storage_plate()`](https://zqzneptune.github.io/CGExplorer/reference/chime_storage_plate.md)
  :

  Build a storage `Plate` (schema 2)

- [`chime_storage_schema()`](https://zqzneptune.github.io/CGExplorer/reference/chime_storage_schema.md)
  : Storage schema version of a warehouse object

- [`chime_storage_uuid()`](https://zqzneptune.github.io/CGExplorer/reference/chime_storage_uuid.md)
  : Deterministic UUID for a stored plate or batch

- [`chime_validate_storage()`](https://zqzneptune.github.io/CGExplorer/reference/chime_validate_storage.md)
  : Check a storage object against the warehouse contract

## The application

- [`run_cgexplorer_app()`](https://zqzneptune.github.io/CGExplorer/reference/run_cgexplorer_app.md)
  : Run the CGExplorer app

## Plate and batch objects

S4 classes for single plates and batches, a registry to keep them in,
and functions that work on them directly.

- [`Batch-class`](https://zqzneptune.github.io/CGExplorer/reference/Batch-class.md)
  : S4 Class representing a Scoring Batch
- [`Plate-class`](https://zqzneptune.github.io/CGExplorer/reference/Plate-class.md)
  : S4 Class representing a Chemo-Genomic Plate
- [`PlateRegistry-class`](https://zqzneptune.github.io/CGExplorer/reference/PlateRegistry-class.md)
  : S4 Class representing the Project Plate Registry
- [`CGExplorer-generics`](https://zqzneptune.github.io/CGExplorer/reference/CGExplorer-generics.md)
  : S4 Generics for CGExplorer
- [`CGExplorer`](https://zqzneptune.github.io/CGExplorer/reference/CGExplorer-package.md)
  [`CGExplorer-package`](https://zqzneptune.github.io/CGExplorer/reference/CGExplorer-package.md)
  : CGExplorer: Chemogenomic Screening Analysis, Quality Control and
  Scoring
- [`new_registry()`](https://zqzneptune.github.io/CGExplorer/reference/new_registry.md)
  : Constructor for PlateRegistry
- [`load_registry()`](https://zqzneptune.github.io/CGExplorer/reference/load_registry.md)
  : Load a PlateRegistry from RDS
- [`save_registry()`](https://zqzneptune.github.io/CGExplorer/reference/save_registry.md)
  : Save registry to disk
- [`new_batch()`](https://zqzneptune.github.io/CGExplorer/reference/new_batch.md)
  : Constructor for Batch
- [`new_plate()`](https://zqzneptune.github.io/CGExplorer/reference/new_plate.md)
  : Constructor for Plate
- [`add_batch()`](https://zqzneptune.github.io/CGExplorer/reference/add_batch.md)
  : Add batch to registry
- [`add_plate()`](https://zqzneptune.github.io/CGExplorer/reference/add_plate.md)
  : Add plate to registry
- [`add_layout()`](https://zqzneptune.github.io/CGExplorer/reference/add_layout.md)
  : Add layout to registry
- [`get_layout()`](https://zqzneptune.github.io/CGExplorer/reference/get_layout.md)
  : Get layout from registry
- [`remove_batch()`](https://zqzneptune.github.io/CGExplorer/reference/remove_batch.md)
  : Remove batch from registry
- [`remove_plate()`](https://zqzneptune.github.io/CGExplorer/reference/remove_plate.md)
  : Remove plate from registry
- [`remove_layout()`](https://zqzneptune.github.io/CGExplorer/reference/remove_layout.md)
  : Remove layout from registry
- [`update_plate()`](https://zqzneptune.github.io/CGExplorer/reference/update_plate.md)
  : Update plate in registry
- [`merge_plates()`](https://zqzneptune.github.io/CGExplorer/reference/merge_plates.md)
  : Merge plates in registry
- [`validate_batch_plates()`](https://zqzneptune.github.io/CGExplorer/reference/validate_batch_plates.md)
  : Validate plate eligibility and layout uniformity for a batch
- [`parse_tecan_txt()`](https://zqzneptune.github.io/CGExplorer/reference/parse_tecan_txt.md)
  : Parse Tecan Plate Reader output (.txt)
- [`parse_plate_layout()`](https://zqzneptune.github.io/CGExplorer/reference/parse_plate_layout.md)
  : Parse 96 or 384 well Plate Layout
- [`subtract_plate_blanks()`](https://zqzneptune.github.io/CGExplorer/reference/subtract_plate_blanks.md)
  : Subtract blanks at the plate level
- [`extract_growth_metrics()`](https://zqzneptune.github.io/CGExplorer/reference/extract_growth_metrics.md)
  : Extract growth metrics
- [`extract_biofilm_metrics()`](https://zqzneptune.github.io/CGExplorer/reference/extract_biofilm_metrics.md)
  : Extract biofilm metrics
- [`compute_relative_biofilm()`](https://zqzneptune.github.io/CGExplorer/reference/compute_relative_biofilm.md)
  : Compute relative biofilm
- [`detect_staining_jump()`](https://zqzneptune.github.io/CGExplorer/reference/detect_staining_jump.md)
  : Detect staining addition from a kinetic read
- [`export_batch_growth_curves_pdf()`](https://zqzneptune.github.io/CGExplorer/reference/export_batch_growth_curves_pdf.md)
  : Export per-strain growth curves for a batch to a multi-page PDF
- [`plot_plate_qc_layout()`](https://zqzneptune.github.io/CGExplorer/reference/plot_plate_qc_layout.md)
  : Plot Plate QC Layout
- [`plot_multi_strain_growth_curves()`](https://zqzneptune.github.io/CGExplorer/reference/plot_multi_strain_growth_curves.md)
  : Plot Multi-Strain Growth Curves
- [`plot_replicate_growth_curves()`](https://zqzneptune.github.io/CGExplorer/reference/plot_replicate_growth_curves.md)
  : Plot Replicate Growth Curves
