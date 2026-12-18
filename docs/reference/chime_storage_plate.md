# Build a storage `Plate` (schema 2)

The constructor a data warehouse should use to write plates. It fixes
the contract in one place: identifiers, time zone handling, layout
columns and QC placement.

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

  Warehouse identifiers. The UUID is derived from them.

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

A valid `Plate` object.
