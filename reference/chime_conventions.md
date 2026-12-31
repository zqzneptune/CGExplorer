# Data conventions and settings

The conventions CGExplorer expects in plate layouts, plate metadata and
read tables, and how the package settings
([`chime_options()`](https://zqzneptune.github.io/CGExplorer/reference/chime_options.md))
relate to them. Every function in the package follows these rules, so
data prepared once can be used everywhere.

## Value

None: this page describes data conventions and is not a function.

## Untreated control plates (control_label)

Each plate carries a treatment label (`Drug` in the plate table). Plates
whose label equals `chime_options()$control_label` (default
`"Untreated"`) are the **untreated controls**; every other label is a
treatment and is free text (for example `"DrugA"`, `"DrugA_10uM"`). A
missing treatment is shown as "Unspecified". It is never assumed to be
untreated.

If your metadata uses another word for untreated plates, either set
`chime_options(control_label = "...")` once, or rename the label in your
metadata. Use the same label in every batch you want to analyse
together.

## Well types in a layout (Type)

Every well of a layout has one `Type`:

- `Blank`:

  Medium without cells. Blank wells are used for blank correction (the
  per-plate, per-read median of clean blanks is subtracted).

- `WT_Control`:

  The wild-type (parent) strain. It is the growth reference of a plate.

- `Mutant`:

  A library strain to be scored. The help pages say *strain* for these;
  `Mutant` is only the name of the well type.

- `Reference`:

  A reference strain that is neither wild type nor a library strain (for
  example a complemented or marker strain). It never sets a wild-type
  baseline and is never scored. Set it in the layout; no well is a
  reference unless the layout says so.

- `Empty`:

  No sample. Ignored.

A layout also gives each well a `Gene`, which holds the **strain name**
(a deletion library names its strains after the deleted gene), `Row`
(letter) and `Column` (number).

## In-plate untreated control wells (Is_Inplate_Control, optional)

Some layouts place untreated wells inside each treated plate. Most
screens do not, and **nothing requires them**. Where a layout has them,
mark them with a logical column `Is_Inplate_Control = TRUE`; when the
column is absent every well is treated as `FALSE`. Marked wells are
carried through but left out of blank correction and of scoring. They
feed only an optional quality-control audit. Untreated control *plates*
(see above) are the comparison CHIME uses.

## Wells and plates

Wells are named in two equivalent ways: `Well` is zero-padded (`"A01"`)
and `Well_ID` is not (`"A1"`). 96- and 384-well plates are supported.
Plates are identified by `Plate_ID` in tables and by `uuid` in stored
objects.

A plate's **format** is derived from its own wells: the smallest
standard format (up to 1536) that holds every well in the layout.
`Is_Edge` marks the outer ring of that format, so the same table may
hold 96- and 384-well plates and each gets the right edge wells. A
layout with rows or columns missing is still measured against the full
format it belongs to.

## Well endpoints

Each well of a plate is summarised by the same endpoint names
everywhere, in tables, scores and plots:

- `Growth_AUC`:

  Area under the blank-corrected growth curve.

- `Growth_Max_OD`:

  Highest blank-corrected OD.

- `Growth_Delta_OD`:

  Highest OD minus the first one: how much the well grew.

- `Biofilm_Stain_OD`:

  Blank-corrected final stain read.

- `Biofilm_Growth_Adjusted`:

  Stain with the plate's biofilm-growth relation divided out, from
  [`chime_decouple_biofilm()`](https://zqzneptune.github.io/CGExplorer/reference/chime_decouple_biofilm.md).

[`chime_blank_correct()`](https://zqzneptune.github.io/CGExplorer/reference/chime_blank_correct.md)
computes them,
[`chime_endpoints()`](https://zqzneptune.github.io/CGExplorer/reference/chime_endpoints.md)
returns them for a dataset, and they are the `endpoint` argument of the
scoring functions.

## Time (timezone)

Read times are the plate reader's clock time.
[`chime_read_tecan()`](https://zqzneptune.github.io/CGExplorer/reference/chime_read_tecan.md)
returns them labelled `"UTC"`, meaning the zone was not recorded. Set
`chime_options(timezone = ...)` if you want stored absolute times in the
instrument's zone. All analysis uses time since each plate's first read
(`Time_Hr`), so the time zone never changes a result.

## Stored plates (storage schema 2)

Plates and batches can be archived one `.rds` file each, built with
[`chime_storage_plate()`](https://zqzneptune.github.io/CGExplorer/reference/chime_storage_plate.md)
and
[`chime_storage_batch()`](https://zqzneptune.github.io/CGExplorer/reference/chime_storage_batch.md).
Identifiers are derived from the batch and plate IDs
([`chime_storage_uuid()`](https://zqzneptune.github.io/CGExplorer/reference/chime_storage_uuid.md)),
so an unchanged batch always re-exports to identical files; read times
are stored in the plate's `timezone`; the QC verdict and per-well QC
flags are stored with the plate; the layout uses `Is_Inplate_Control`.
[`chime_validate_storage()`](https://zqzneptune.github.io/CGExplorer/reference/chime_validate_storage.md)
checks an object against these rules.

## See also

[`chime_options()`](https://zqzneptune.github.io/CGExplorer/reference/chime_options.md),
[`chime_read_tecan()`](https://zqzneptune.github.io/CGExplorer/reference/chime_read_tecan.md),
[`chime_ingest_plates()`](https://zqzneptune.github.io/CGExplorer/reference/chime_ingest_plates.md),
[`chime_blank_correct()`](https://zqzneptune.github.io/CGExplorer/reference/chime_blank_correct.md),
[`chime_storage_plate()`](https://zqzneptune.github.io/CGExplorer/reference/chime_storage_plate.md)

## Examples

``` r
# the shared settings
chime_options()
#> $control_label
#> [1] "Untreated"
#> 
#> $timezone
#> [1] "UTC"
#> 

# plate metadata, layout and well endpoints that follow the conventions
ds <- chime_example_dataset()
ds$plates[c("Plate_ID", "Media", "Drug", "Bio_Rep")]
#>   Plate_ID   Media      Drug Bio_Rep
#> 1       P1 MediumA Untreated       1
#> 2       P2 MediumA Untreated       2
#> 3       P3 MediumA     DrugA       1
#> 4       P4 MediumA     DrugA       2
table(ds$wells$Type)
#> 
#>      Blank     Mutant WT_Control 
#>         32        320         32 
names(chime_endpoints(ds))
#>  [1] "Batch_ID"             "Start_Date"           "Platform"            
#>  [4] "Media"                "Drug"                 "Bio_Rep"             
#>  [7] "Tech_Rep"             "Plate_ID"             "Status_Flags"        
#> [10] "Well"                 "Row"                  "Col"                 
#> [13] "Gene"                 "Type"                 "Is_Inplate_Control"  
#> [16] "N_Growth_Cycles"      "Growth_Duration_Hr"   "Growth_Start_OD"     
#> [19] "Growth_Max_OD"        "Growth_Max_OD_Raw"    "Growth_End_OD"       
#> [22] "Growth_Delta_OD"      "Growth_AUC"           "Biofilm_Stain_OD_Raw"
#> [25] "Stain_Cycle_Used"     "Blank_Med_Stain"      "Biofilm_Stain_OD"    
#> [28] "Is_Edge"              "Is_Not_Growing"       "Batch"               
#> [31] "Screen"               "Plate"                "Replicate"           
#> [34] "QC_Flag"              "QC_OK"               
```
