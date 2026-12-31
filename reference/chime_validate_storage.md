# Check a stored object against the storage format

Check a stored object against the storage format

## Usage

``` r
chime_validate_storage(x)
```

## Arguments

- x:

  A plate or batch record.

## Value

Character vector of problems (empty if none).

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
chime_validate_storage(plate)   # no problems
#> character(0)

# anything else is reported
chime_validate_storage(wells)
#> [1] "not a Plate or Batch object"
```
