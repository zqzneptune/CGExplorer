# Well endpoints of a dataset

Blank-corrects the selected plates with
[`chime_blank_correct()`](https://zqzneptune.github.io/CGExplorer/reference/chime_blank_correct.md)
and adds the per-well QC flag of the dataset.

## Usage

``` r
chime_endpoints(ds, plates = NULL)
```

## Arguments

- ds:

  A
  [`chime_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_dataset.md).

- plates:

  Plate IDs or a
  [chime_selection](https://zqzneptune.github.io/CGExplorer/reference/chime_select.md);
  `NULL` for all.

## Value

The `endpoint_df` of
[`chime_blank_correct()`](https://zqzneptune.github.io/CGExplorer/reference/chime_blank_correct.md)
with two more columns: `QC_Flag` (`"OK"` when not flagged) and `QC_OK`.

## Examples

``` r
ds <- chime_example_dataset()
ep <- chime_endpoints(ds, plates = "P3")
head(ep[c("Plate_ID", "Well", "Gene", "Growth_AUC", "QC_Flag")])
#>   Plate_ID Well  Gene Growth_AUC QC_Flag
#> 1       P3  A01 Blank 0.05563942      OK
#> 2       P3  A02 Blank 0.01845915      OK
#> 3       P3  A03 Blank 0.02810644      OK
#> 4       P3  A04 Blank 0.06702578      OK
#> 5       P3  A05 Blank 0.02777594      OK
#> 6       P3  A06 Blank 0.05944491      OK
table(ep$QC_Flag)
#> 
#>                    OK Suspect contamination 
#>                    95                     1 
```
