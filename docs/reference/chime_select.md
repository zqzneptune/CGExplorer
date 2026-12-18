# Select plates for an analysis

A selection is a named set of plates from a dataset: a batch built by
the user. It holds only plate IDs, so it is cheap to keep many and it
never changes the dataset. Filters combine with AND; `NULL` means "any".

## Usage

``` r
chime_select(
  ds,
  plates = NULL,
  batches = NULL,
  media = NULL,
  drugs = NULL,
  qc_passed = NULL,
  growth_only = TRUE,
  name = "selection"
)
```

## Arguments

- ds:

  A
  [`chime_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_dataset.md).

- plates:

  Plate IDs.

- batches:

  Batch IDs.

- media, drugs:

  Media and treatment labels.

- qc_passed:

  If `TRUE`, only plates that passed plate QC.

- growth_only:

  If `TRUE` (default), only plates with growth reads.

- name:

  Name of the selection.

## Value

An object of class `chime_selection`: a list with `name`, `plates` and
`created`.

## Examples

``` r
ds <- chime_example_dataset()
s <- chime_select(ds, media = "MediumA", name = "first look")
s
#> <chime_selection> first look: 4 plates
#>   P1, P2, P3, P4
```
