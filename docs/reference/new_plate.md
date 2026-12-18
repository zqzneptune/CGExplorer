# Constructor for Plate

Constructor for Plate

## Usage

``` r
new_plate(slot_id, growth_data, layout, timezone = chime_options()$timezone)
```

## Arguments

- slot_id:

  character. Unique identifier for the plate slot (e.g. "S1L1").

- growth_data:

  data.frame. Raw growth assay readings.

- layout:

  data.frame. Well layout definition.

- timezone:

  character. Olson time zone of the read times; defaults to
  `chime_options()$timezone` (see
  [chime_conventions](https://zqzneptune.github.io/CGExplorer/reference/chime_conventions.md)).

## Value

A
[`Plate-class`](https://zqzneptune.github.io/CGExplorer/reference/Plate-class.md)
object.
