# Detect staining addition from a kinetic read

Computes per-well OD delta between consecutive cycles. If the median
plate-wide delta exceeds the threshold, flags that cycle as the start of
the staining assay.

## Usage

``` r
detect_staining_jump(df, threshold = 0.3)
```

## Arguments

- df:

  data.frame with Plate, Row, Column, DateTime, Time_Hours, OD_Raw

- threshold:

  numeric, OD jump threshold (default 0.3)

## Value

A list with `has_staining`, `jump_cycle`, `jump_time`, `staining_hr`

## Examples

``` r
reads <- expand.grid(Column = c("01", "02", "03"), Time_Hours = 0:4,
                     stringsAsFactors = FALSE)
reads$Plate <- "S1L1"
reads$Row <- "A"
reads$DateTime <- as.POSIXct("2026-01-05 09:00:00", tz = "UTC") + 3600 * reads$Time_Hours
reads$OD_Raw <- 0.1 + 0.05 * reads$Time_Hours + ifelse(reads$Time_Hours == 4, 0.8, 0)
detect_staining_jump(reads)
#> $has_staining
#> [1] TRUE
#> 
#> $jump_cycle
#> [1] 5
#> 
#> $jump_time
#> [1] "2026-01-05 13:00:00 UTC"
#> 
#> $staining_hr
#> [1] 4
#> 
```
