# Put plate verdicts on a dataset

Put plate verdicts on a dataset

## Usage

``` r
chime_apply_plate_qc(ds, verdicts = NULL)
```

## Arguments

- ds:

  A
  [`chime_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_dataset.md).

- verdicts:

  A data frame from
  [`chime_plate_qc()`](https://zqzneptune.github.io/CGExplorer/reference/chime_plate_qc.md),
  or `NULL` to compute it with the defaults.

## Value

The dataset, with `QC_Passed` and `QC_Reason` set on every plate.

## Examples

``` r
ds <- chime_apply_plate_qc(chime_simulate(n_screens = 1, n_reads = 8, seed = 3))
table(ds$plates$QC_Passed)
#> 
#> TRUE 
#>    2 
```
