# Build a CHIME dataset

A CHIME dataset holds the plates of one or more screens in one object:
the growth reads, the optional final stain reads, plate metadata and
per-well QC flags. Every exploration function
([`chime_select()`](https://zqzneptune.github.io/CGExplorer/reference/chime_select.md),
[`chime_check_selection()`](https://zqzneptune.github.io/CGExplorer/reference/chime_check_selection.md),
[`chime_score_quick()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score_quick.md),
the plots) and the app take a dataset, so data prepared once can be used
anywhere. Save it with
[`chime_write_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_write_dataset.md)
and open it with
[`chime_read_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_write_dataset.md)
or in the app.

## Usage

``` r
chime_dataset(
  kinetic_df,
  stain_df = NULL,
  plates = NULL,
  well_flags = NULL,
  wells = NULL,
  name = "dataset"
)
```

## Arguments

- kinetic_df:

  Growth reads, one row per plate, well and read, with columns
  `Plate_ID`, `Well`, `Cycle`, `Time_Hr` (hours since the plate's first
  read) and `OD`. Well annotations (`Gene`, `Type`, optional
  `Is_Inplate_Control`) and plate metadata (`Batch_ID`, `Media`, `Drug`,
  `Bio_Rep`, ...) may be included here or given in `wells` and `plates`.
  The output of
  [`chime_ingest_plates()`](https://zqzneptune.github.io/CGExplorer/reference/chime_ingest_plates.md)
  can be passed as is.

- stain_df:

  Optional final stain reads: `Plate_ID`, `Well`, `Biofilm_Stain_OD_Raw`
  (and optionally `Stain_Cycle_Used`).

- plates:

  Optional plate table, one row per plate: `Plate_ID`, `Media`, `Drug`,
  `Bio_Rep` and optionally `Batch_ID`, `Label`, `Platform`,
  `Start_Date`, `Tech_Rep`, `Status_Flags`, `QC_Passed`, `QC_Reason`.
  Plates listed here without growth reads are kept (they show in the
  catalogue but cannot be analysed). If `NULL`, it is taken from
  `kinetic_df`.

- well_flags:

  Optional per-well QC flags: `Plate_ID`, `Well`, `QC_Flag`. `"OK"` (or
  `NA`) means no problem; any other text is a flag shown in QC plots
  and, by default, excluded from scoring.

- wells:

  Optional well annotation, one row per plate and well: `Plate_ID`,
  `Well`, `Gene`, `Type`, optional `Is_Inplate_Control`. If `NULL`, it
  is taken from `kinetic_df`.

- name:

  A short name for the dataset.

## Value

An object of class `chime_dataset`: a list with `reads`, `stain`,
`wells`, `plates`, `well_flags` and `meta`.

## Details

Wells are stored zero-padded (`"A01"`). `Row` and `Col` are derived from
the well name. Treatment labels are free text; the untreated control
plates are those whose `Drug` equals `chime_options()$control_label`
(see
[chime_conventions](https://zqzneptune.github.io/CGExplorer/reference/chime_conventions.md)).

**Why a class of its own.** Growth reads are three-way data: well by
plate by time. Plates differ in the number of reads and in when each was
taken, so the reads fit neither one matrix per screen nor an assay with
one column per sample. This class keeps them as they were measured, with
the layout, the plates and the QC decisions beside them. Once a well has
been reduced to its endpoints the data are a wells-by-plates matrix, and
[`chime_to_se()`](https://zqzneptune.github.io/CGExplorer/reference/chime_to_se.md)
and
[`chime_from_se()`](https://zqzneptune.github.io/CGExplorer/reference/chime_to_se.md)
convert that to and from a `SummarizedExperiment`.

## See also

[`chime_read_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_write_dataset.md),
[`chime_select()`](https://zqzneptune.github.io/CGExplorer/reference/chime_select.md),
[`chime_kinetic_df()`](https://zqzneptune.github.io/CGExplorer/reference/chime_kinetic_df.md),
[`chime_to_se()`](https://zqzneptune.github.io/CGExplorer/reference/chime_to_se.md)

## Examples

``` r
ds <- chime_example_dataset()
ds
#> <chime_dataset> example: 4 plates in 2 batches, 9,600 growth reads
#>   media:     MediumA (4)
#>   treatments: DrugA (2), Untreated (2) 
#>   with growth reads: 4; with stain read: 4; failed plate QC: 0; flagged wells: 1
#>   untreated label (control_label): "Untreated" on 2 plates
```
