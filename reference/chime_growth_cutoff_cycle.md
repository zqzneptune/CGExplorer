# Find the last growth cycle in a combined growth + staining export

When staining reads are appended to the growth run in the same file,
they follow a pause of at least 3 h after cycle 20. The last such pause
marks the end of growth if no more than 6 reads follow it; otherwise
(for example a mid-run logging gap) all cycles are growth.

## Usage

``` r
chime_growth_cutoff_cycle(slot_df)
```

## Arguments

- slot_df:

  Reads of one plate slot (from
  [`chime_read_tecan()`](https://zqzneptune.github.io/CGExplorer/reference/chime_read_tecan.md))
  with columns `Cycle` and `DateTime`.

## Value

Integer: the last growth cycle.

## Examples

``` r
# 24 hourly growth reads, then two stain reads after a pause of five hours
start <- as.POSIXct("2026-01-05 09:00:00", tz = "UTC")
reads <- data.frame(Cycle = 1:26, DateTime = start + 3600 * c(0:23, 28, 29))
chime_growth_cutoff_cycle(reads)
#> [1] 24
```
