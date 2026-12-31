# Growth reads with well and plate annotations

Joins the compact growth reads of a dataset back to the wide table that
[`chime_blank_correct()`](https://zqzneptune.github.io/CGExplorer/reference/chime_blank_correct.md)
and the CHIME functions expect.

## Usage

``` r
chime_kinetic_df(ds, plates = NULL)
```

## Arguments

- ds:

  A
  [`chime_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_dataset.md).

- plates:

  Plate IDs to include, or a
  [chime_selection](https://zqzneptune.github.io/CGExplorer/reference/chime_select.md).
  `NULL` means all plates.

## Value

A data.frame with one row per plate, well and read.

## Examples

``` r
kin <- chime_kinetic_df(chime_example_dataset(), plates = "P1")
head(kin[c("Plate_ID", "Well", "Gene", "Drug", "Time_Hr", "OD")])
#>   Plate_ID Well  Gene      Drug Time_Hr         OD
#> 1       P1  A01 Blank Untreated       0 0.04361704
#> 2       P1  A01 Blank Untreated       1 0.04713367
#> 3       P1  A01 Blank Untreated       2 0.04387694
#> 4       P1  A01 Blank Untreated       3 0.04763300
#> 5       P1  A01 Blank Untreated       4 0.04689817
#> 6       P1  A01 Blank Untreated       5 0.05021058
```
