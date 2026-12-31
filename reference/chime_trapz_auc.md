# Trapezoidal area under a growth curve

Trapezoidal area under a growth curve

## Usage

``` r
chime_trapz_auc(t_hr, y)
```

## Arguments

- t_hr:

  Time in hours.

- y:

  Signal (e.g. blank-corrected OD).

## Value

The trapezoidal AUC over finite points sorted by time, or `NA` if fewer
than two finite points remain.

## Examples

``` r
chime_trapz_auc(c(0, 1, 2), c(0, 1, 1))
#> [1] 1.5
```
