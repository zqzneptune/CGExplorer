# Build a batch record for storage (schema 2)

Build a batch record for storage (schema 2)

## Usage

``` r
chime_storage_batch(batch_id, plates, created_at)
```

## Arguments

- batch_id:

  Batch identifier. The UUID is derived from it.

- plates:

  List of plate records from
  [`chime_storage_plate()`](https://zqzneptune.github.io/CGExplorer/reference/chime_storage_plate.md),
  in batch order.

- created_at:

  POSIXct: when the batch was run (e.g. its first read). Required, so
  that a rebuild reproduces the file.

## Value

A batch record that lists its plates by identifier.

## Examples

``` r
wells <- data.frame(Row = "A", Column = 1:3, Gene = c("Blank", "WT", "g001"),
                    Type = c("Blank", "WT_Control", "Mutant"))
reads <- data.frame(DateTime = rep(c("2026-01-05 09:00:00", "2026-01-05 10:00:00"), each = 3),
                    Row = "A", Column = rep(1:3, 2),
                    OD = c(0.10, 0.10, 0.10, 0.10, 0.50, 0.30),
                    Time_Hours = rep(0:1, each = 3), Read_ID = rep(1:2, each = 3))
plates <- lapply(c("ScreenA_P01", "ScreenA_P02"), function(id) {
  chime_storage_plate("ScreenA", id, label = id, slot_id = "S1L1",
                      layout = wells, growth = reads)
})
batch <- chime_storage_batch("ScreenA", plates,
                             created_at = as.POSIXct("2026-01-05 09:00:00", tz = "UTC"))
batch
#> <stored batch> ScreenA: 2 plates
#>   id: 345fbf0a-7e87-56c2-a17b-30858b5de60a 
```
