# Assemble plates from Tecan exports using a plate manifest

For each manifest row, reads the growth slot, stitches a mid-run plate
swap (reads before `Swap_Cycle` come from `Growth_Slot`, later reads
from `PostSwap_Slot`), trims appended staining reads from combined files
with
[`chime_growth_cutoff_cycle()`](https://zqzneptune.github.io/CGExplorer/reference/chime_growth_cutoff_cycle.md),
and takes the **final** staining cycle of `Stain_Slot` as the biofilm
stain read.

## Usage

``` r
chime_ingest_plates(manifest, layout, raw_dir, platform = NA_character_)
```

## Arguments

- manifest:

  data.frame, one row per plate, with columns `Plate_ID`, `Batch_ID`,
  `Start_Date`, `Media`, `Drug`, `Bio_Rep`, `Tech_Rep`, `Status_Flags`,
  `Growth_File`, `Growth_Slot`, `PostSwap_Slot`, `Swap_Cycle`,
  `Stain_File` and `Stain_Slot`. File paths are relative to `raw_dir`.
  `Swap_Cycle`, `Stain_File` and `Stain_Slot` may be `NA`.

- layout:

  data.frame with `Well`, `Gene`, `Type` and, optionally,
  `Is_Inplate_Control` (see Details).

- raw_dir:

  Directory that the manifest file paths are relative to.

- platform:

  Value stored in the `Platform` column (e.g. reader name).

## Value

A list with `kinetic_df` (one row per well and growth read, with
`Time_Hr` from the plate's first read) and `stain_df` (`Plate_ID`,
`Well`, `Biofilm_Stain_OD_Raw`, `Stain_Cycle_Used`).

## Details

**In-plate untreated controls are optional and off by default.** Some
layouts carry untreated control wells inside every plate; most screens
do not. If `layout` has a logical `Is_Inplate_Control` column, those
wells are carried through and later excluded from blank correction by
[`chime_blank_correct()`](https://zqzneptune.github.io/CGExplorer/reference/chime_blank_correct.md).
Without it, the column is added as `FALSE`.

## See also

[chime_conventions](https://zqzneptune.github.io/CGExplorer/reference/chime_conventions.md)
for well types, in-plate controls and treatment labels.

## Examples

``` r
dir <- system.file("extdata", package = "CGExplorer")
layout <- chime_read_layout(file.path(dir, "layout.xlsx"))
manifest <- chime_manifest(file = file.path(dir, "manifest.txt"))
raw <- chime_ingest_plates(manifest[1:2, ], layout, raw_dir = dir)
chime_dataset(raw$kinetic_df, raw$stain_df)
#> <chime_dataset> dataset: 2 plates in 1 batches, 18,432 growth reads
#>   media:     MediumA (2)
#>   treatments: DrugA (1), Untreated (1) 
#>   with growth reads: 2; with stain read: 2; failed plate QC: 0; flagged wells: 0
#>   untreated label (control_label): "Untreated" on 1 plates
```
