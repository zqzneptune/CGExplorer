# Check that a selection can be analysed

Checks the experimental design of a selection before anything is run:
every medium with treated plates needs untreated control plates, each
treatment should have at least two replicate plates, plates should share
one layout, and so on. The app shows these checks live while plates are
being chosen.

## Usage

``` r
chime_check_selection(
  ds,
  selection,
  control_label = chime_options()$control_label
)
```

## Arguments

- ds:

  A
  [`chime_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_dataset.md).

- selection:

  A
  [chime_selection](https://zqzneptune.github.io/CGExplorer/reference/chime_select.md)
  or plate IDs.

- control_label:

  Label of the untreated control plates.

## Value

An object of class `chime_selection_check`: a list with `checks`
(data.frame: `Level` = `"error"`, `"warning"` or `"note"`, `Check`,
`Message`), `design` (plates per medium and treatment, with the number
of replicate plates) and `ok` (`TRUE` when there is no error).

## Examples

``` r
ds <- chime_example_dataset()
chime_check_selection(ds, chime_select(ds))
#> <chime_selection_check> 4 plates: ready
#>    Media      Drug N_Plates Control
#>  MediumA Untreated        2    TRUE
#>  MediumA     DrugA        2   FALSE
#>   [note] 1 flagged well(s) in the selection; they are left out of scoring by default.
```
