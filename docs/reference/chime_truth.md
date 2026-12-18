# What was put into a simulated screen

The effects
[`chime_simulate()`](https://zqzneptune.github.io/CGExplorer/reference/chime_simulate.md)
used, so a scoring result can be compared with the answer.
`True_Growth_Log2` and `True_Biofilm_Log2` are the strain's own response
to the treatment, in log2 units, on top of the library-wide shift; a
strain with no response has 0.

## Usage

``` r
chime_truth(ds, what = c("strains", "wells", "plates", "settings"))
```

## Arguments

- ds:

  A dataset from
  [`chime_simulate()`](https://zqzneptune.github.io/CGExplorer/reference/chime_simulate.md).

- what:

  `"strains"` (default) for the per-strain effects, `"wells"` for the
  wells deliberately broken, `"plates"` for which plates carry an
  artifact, or `"settings"` for the parameters used.

## Value

A data frame, or for `"settings"` a list. Measured datasets have no
truth, and the function says so.

## See also

[`chime_simulate()`](https://zqzneptune.github.io/CGExplorer/reference/chime_simulate.md)

## Examples

``` r
ds <- chime_simulate(format = 96, n_screens = 2, n_reads = 12, seed = 1)
truth <- chime_truth(ds)
sum(truth$Is_Hit_Growth)
#> [1] 6
```
