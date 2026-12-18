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
