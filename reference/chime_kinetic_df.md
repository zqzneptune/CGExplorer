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
