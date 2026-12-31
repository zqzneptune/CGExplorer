# Storage schema version of a stored object

Storage schema version of a stored object

## Usage

``` r
chime_storage_schema(x)
```

## Arguments

- x:

  A stored plate or batch.

## Value

Integer: 2 for objects written by
[`chime_storage_plate()`](https://zqzneptune.github.io/CGExplorer/reference/chime_storage_plate.md)
or
[`chime_storage_batch()`](https://zqzneptune.github.io/CGExplorer/reference/chime_storage_batch.md),
1 for older objects.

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
chime_storage_schema(plate)
#> [1] 2
```
