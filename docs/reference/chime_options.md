# Package settings

Read or change the settings that every CGExplorer function and the Shiny
app share. There are only two, and each one has a single meaning across
the package. See
[chime_conventions](https://zqzneptune.github.io/CGExplorer/reference/chime_conventions.md)
for the data conventions they belong to.

## Usage

``` r
chime_options(..., reset = FALSE)
```

## Arguments

- ...:

  Settings to change, as `name = value`. Call with no arguments to see
  the current values.

- reset:

  If `TRUE`, restore every setting to its default first.

## Value

The settings as a named list. When settings are changed, the previous
values, invisibly (so they can be restored with
`do.call(chime_options, old)`).

## Settings

- `control_label` (default `"Untreated"`):

  The treatment label that marks **untreated control plates**, the
  plates every treated plate is compared against. Set it to the label
  your plate metadata uses (for example `"Vehicle"`, `"DMSO"` or
  `"Control"`). It is matched exactly (case-sensitive) against each
  plate's treatment. It affects: the default treatment offered in the
  app's upload and plate forms, the order of panels in growth-curve PDFs
  (untreated plates first), and, once CHIME scoring is available, which
  plates form the reference condition.

- `timezone` (default `"UTC"`):

  The Olson time zone in which your plate reader's clock runs (for
  example `"Europe/Berlin"`). It is used only to label absolute read
  times when plates are created or stored. The default `"UTC"` means
  "instrument clock time, zone not recorded", which is what
  [`chime_read_tecan()`](https://zqzneptune.github.io/CGExplorer/reference/chime_read_tecan.md)
  returns. **Analysis results never depend on it**: growth curves and
  metrics use time since each plate's first read.

Settings last for the R session. To make them permanent, put a call in
your `.Rprofile`, for example
`CGExplorer::chime_options(control_label = "Vehicle")`. The app takes
the same settings as arguments:
`run_cgexplorer_app(control_label = "Vehicle")`.

## Examples

``` r
chime_options()                                # current settings
#> $control_label
#> [1] "Untreated"
#> 
#> $timezone
#> [1] "UTC"
#> 
old <- chime_options(control_label = "Vehicle")
chime_options()$control_label
#> [1] "Vehicle"
do.call(chime_options, old)                    # restore
```
