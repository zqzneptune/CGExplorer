# Put well flags on a dataset

Put well flags on a dataset

## Usage

``` r
chime_apply_flags(ds, flags = NULL, keep_existing = FALSE)
```

## Arguments

- ds:

  A
  [`chime_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_dataset.md).

- flags:

  A data frame with `Plate_ID`, `Well` and `QC_Flag`, as
  [`chime_flag_wells()`](https://zqzneptune.github.io/CGExplorer/reference/chime_flag_wells.md)
  returns, or `NULL` to compute them with the defaults.

- keep_existing:

  Keep flags the dataset already carries for wells the new table calls
  `"OK"` (default `FALSE`, so the new table decides).

## Value

The dataset, with `well_flags` replaced and each plate's `N_Flagged`
brought up to date.

## Examples

``` r
ds <- chime_apply_flags(chime_simulate(n_screens = 1, n_reads = 8, seed = 3))
sum(ds$plates$N_Flagged)
#> [1] 0
```
