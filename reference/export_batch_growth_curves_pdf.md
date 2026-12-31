# Growth curves of every strain, as a multi-page PDF

Writes one page per strain: controls first, then the library strains
alphabetically. Each page has one panel per plate and one line per well.

## Usage

``` r
export_batch_growth_curves_pdf(
  ds,
  file,
  selection = NULL,
  mode = c("raw", "corrected"),
  strains = NULL,
  progress = NULL
)
```

## Arguments

- ds:

  A
  [`chime_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_dataset.md).

- file:

  Path of the PDF to write.

- selection:

  A
  [chime_selection](https://zqzneptune.github.io/CGExplorer/reference/chime_select.md),
  plate IDs, or `NULL` for every plate with growth reads. Use
  `chime_select(ds, batches = "...")` for one batch.

- mode:

  `"raw"` (OD as read) or `"corrected"` (OD minus the plate's blank
  median at each read, with no floor). Values are never rescaled. All
  wells, blanks included, are drawn in both modes; stain reads are not.

- strains:

  Optional strain names, to draw only some of them.

- progress:

  Optional `function(i, n, strain)`, called after each page.

## Value

The number of pages written, invisibly.

## See also

[`plot_chime_growth_curves()`](https://zqzneptune.github.io/CGExplorer/reference/plot_chime_growth_curves.md)
for one figure

## Examples

``` r
ds <- chime_example_dataset()
file <- tempfile(fileext = ".pdf")
pages <- export_batch_growth_curves_pdf(ds, file, chime_select(ds, batches = "B1"),
                                        strains = c("WT", "g01"))
pages
#> [1] 2
unlink(file)
```
