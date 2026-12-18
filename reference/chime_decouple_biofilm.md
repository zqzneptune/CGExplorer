# Adjust the biofilm stain for growth

A well with more cells in it stains more, whether or not those cells
build more biofilm per cell. This verb removes that part of the signal:
within each plate it fits the stain against growth, both on the log2
scale, and returns what is left over.

## Usage

``` r
chime_decouple_biofilm(
  x,
  biofilm_col = "Biofilm_Stain_OD",
  growth_col = "Growth_AUC",
  method = c("bisquare", "huber", "ols"),
  eps = 1e-04,
  mutant_only = TRUE
)
```

## Arguments

- x:

  A data frame of well endpoints, from
  [`chime_endpoints()`](https://zqzneptune.github.io/CGExplorer/reference/chime_endpoints.md).

- biofilm_col, growth_col:

  Columns holding the stain and the growth.

- method:

  `"bisquare"` (default), `"huber"` or `"ols"`.

- eps:

  Floor applied before taking logs.

- mutant_only:

  Fit on mutant wells only (default `TRUE`).

## Value

`x` with a `Biofilm_Growth_Adjusted` column, on the original scale,
centred so that a typical well of the plate keeps its own stain value.
The per-plate slopes are attached as the `"slopes"` attribute: a slope
near 1 means the stain tracked growth almost exactly, and a slope near 0
that it did not.

## Details

The fit is robust (Tukey bisquare by default), so the strains that do
have a biofilm phenotype are outliers to the line rather than part of it
and cannot flatten the slope they should stand out from. The fit uses
mutant wells only, for the same reason: controls are few and repeated,
and would pull the line towards themselves.

## See also

[`chime_score()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score.md),
which calls this when asked for the `"Biofilm_Growth_Adjusted"`
endpoint.

## Examples

``` r
ds <- chime_simulate(n_screens = 1, n_reads = 8, seed = 2)
ep <- chime_decouple_biofilm(chime_endpoints(ds))
head(attr(ep, "slopes"))
#>                Plate_ID   Method     Slope
#> 1     Screen_1_DrugA_R1 bisquare 0.3839732
#> 2 Screen_1_Untreated_R1 bisquare 0.3731801
```
