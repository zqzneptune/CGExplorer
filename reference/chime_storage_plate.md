# Build a plate record for storage (schema 2)

The constructor to use when plates are archived one file at a time, for
example with [`saveRDS()`](https://rdrr.io/r/base/readRDS.html). It
fixes the format in one place: identifiers, time zone handling, layout
columns and QC placement. For analysis use a
[`chime_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_dataset.md)
instead.

## Usage

``` r
chime_storage_plate(
  batch_id,
  plate_id,
  label,
  slot_id,
  treatment = NA_character_,
  replicate = 1L,
  media = NA_character_,
  layout,
  growth,
  final = NULL,
  staining = NULL,
  timezone = chime_options()$timezone,
  qc_passed = NA,
  qc_reason = NA_character_,
  well_flags = NULL,
  provenance = list()
)
```

## Arguments

- batch_id, plate_id:

  Identifiers of the batch and the plate. The UUID is derived from them.

- label:

  Plate name shown to users.

- slot_id:

  Instrument slot, or the full slot path for a plate that moved (e.g.
  `"S3L1>S1L1"`).

- treatment, media:

  Condition labels (`NA` if unknown).

- replicate:

  Integer replicate number.

- layout:

  data.frame with `Row`, `Column`, `Gene`, `Type` and optionally
  `Is_Inplate_Control`, `Gene_Raw`. `Type` is one of `Blank`,
  `WT_Control`, `Mutant`, `Reference`, `Empty` (see
  [chime_conventions](https://zqzneptune.github.io/CGExplorer/reference/chime_conventions.md)).

- growth, final, staining:

  Read tables with `DateTime`, `Row`, `Column`, `OD`, `Time_Hours`,
  `Read_ID` and optionally `Slot`, `Phase`. `growth` is required;
  `final` and `staining` may be `NULL`. `DateTime` is the instrument
  wall-clock time, as character or as POSIXct in `timezone`.

- timezone:

  Olson name of the instrument's time zone (e.g. `"Europe/Berlin"`).
  Defaults to `chime_options()$timezone`, which is `"UTC"` ("instrument
  clock time, zone not recorded", the same convention as
  [`chime_read_tecan()`](https://zqzneptune.github.io/CGExplorer/reference/chime_read_tecan.md))
  unless changed. See
  [chime_conventions](https://zqzneptune.github.io/CGExplorer/reference/chime_conventions.md).
  CHIME results use only time since the first read, so the zone never
  changes them; it only makes stored absolute times exact.

- qc_passed, qc_reason:

  Plate QC verdict.

- well_flags:

  Optional data.frame with `Well_ID` and `QC_Flag` (non-empty flags
  only).

- provenance:

  Named list of extra provenance (source paths, layout basis, slot
  moves, ...). Do not include build times.

## Value

A plate record, for [`saveRDS()`](https://rdrr.io/r/base/readRDS.html)
and
[`chime_storage_batch()`](https://zqzneptune.github.io/CGExplorer/reference/chime_storage_batch.md).

## Examples

``` r
wells <- data.frame(Row = "A", Column = 1:3, Gene = c("Blank", "WT", "g001"),
                    Type = c("Blank", "WT_Control", "Mutant"))
reads <- data.frame(DateTime = rep(c("2026-01-05 09:00:00", "2026-01-05 10:00:00"), each = 3),
                    Row = "A", Column = rep(1:3, 2),
                    OD = c(0.10, 0.10, 0.10, 0.10, 0.50, 0.30),
                    Time_Hours = rep(0:1, each = 3), Read_ID = rep(1:2, each = 3))
plate <- chime_storage_plate("ScreenA", "ScreenA_P01", label = "Plate 1",
                             slot_id = "S1L1", treatment = "DrugA",
                             media = "MediumA", layout = wells, growth = reads)
plate
#> <stored plate> Plate 1: DrugA in MediumA, replicate 1
#>   3 wells; reads: growth 6, final 0, staining 0
#>   id: e26a98c8-4fac-596e-88f9-a3164e160c05 
chime_validate_storage(plate)
#> character(0)
```
