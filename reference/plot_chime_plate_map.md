# Plate map with QC highlights

Draws one plate as a grid of wells, filled by a well endpoint or by well
type. Wells with a QC flag are outlined and crossed, so flags read
without relying on colour.

## Usage

``` r
plot_chime_plate_map(ds, plate, value = "Growth_AUC", endpoints = NULL)
```

## Arguments

- ds:

  A
  [`chime_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_dataset.md).

- plate:

  One plate ID.

- value:

  What fills the wells: `"Growth_AUC"` (default), `"Growth_Max_OD"`,
  `"Growth_Delta_OD"`, `"Biofilm_Stain_OD"` or `"Type"`.

- endpoints:

  Optional precomputed
  [`chime_endpoints()`](https://zqzneptune.github.io/CGExplorer/reference/chime_endpoints.md)
  (saves time in loops and in the app).

## Value

A ggplot object.

## Examples

``` r
ds <- chime_example_dataset()
plot_chime_plate_map(ds, "P3")
```
