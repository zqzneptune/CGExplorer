# Growth curves with QC highlights

Blank-corrected growth curves of the wells of one or more plates.
Library strains are drawn in grey, wild type in blue, flagged wells in
red and dashed, and up to three chosen strains in their own colours.

## Usage

``` r
plot_chime_growth_curves(
  ds,
  plates,
  genes = NULL,
  only_genes = FALSE,
  blank_corrected = TRUE
)
```

## Arguments

- ds:

  A
  [`chime_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_dataset.md).

- plates:

  Plate IDs or a
  [chime_selection](https://zqzneptune.github.io/CGExplorer/reference/chime_select.md).

- genes:

  Optional strains to highlight (at most three get a colour).

- only_genes:

  If `TRUE`, draw only the highlighted strains (plus wild type).

- blank_corrected:

  Use blank-corrected OD (default) or raw OD.

## Value

A ggplot object, one panel per plate.

## Examples

``` r
ds <- chime_example_dataset()
plot_chime_growth_curves(ds, c("P1", "P3"), genes = "g01")
```
