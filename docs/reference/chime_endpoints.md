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
