# R code that reproduces a scoring result

Every run in the app shows this code, so anything tried interactively
can be repeated, and then changed, from a script.

## Usage

``` r
chime_result_code(result, dataset_file = "dataset.rds")
```

## Arguments

- result:

  A result from
  [`chime_score()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score.md),
  [`chime_score_quick()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score_quick.md)
  or
  [`chime_score_zscore()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score_zscore.md).
  The code calls the same function again, with the settings the run
  used.

- dataset_file:

  Path of the dataset file to put in the code. `NULL` when the dataset
  has no file (it was passed to the app as an object): the code then
  reads `"dataset.rds"` and says to save the dataset there first.

## Value

A single character string of R code.

## Examples

``` r
res <- chime_score_quick(chime_example_dataset())
cat(chime_result_code(res, "example.rds"))
#> # Quick scoring, CGExplorer 0.5.0.9000
#> library(CGExplorer)
#> chime_options(control_label = "Untreated")
#> ds <- chime_read_dataset("example.rds")
#> sel <- chime_select(ds, plates = c(
#>   "P1", "P2", "P3", "P4"
#> ), growth_only = FALSE, name = "selection")
#> res <- chime_score_quick(
#>   ds, sel,
#>   endpoint = "Growth_AUC",
#>   exclude_flagged = TRUE,
#>   exclude_failed_plates = TRUE,
#>   min_score = 0.5,
#>   adjust_batch = TRUE,
#>   pseudo = 0.05,
#>   q_alpha = 0.05
#> )
#> res
#> chime_hits(res)
```
