# Spatial artifact diagnostic

Tests each treated plate for a spatial pattern that no model of strain
effects can absorb: an edge or corner gradient, where a well's value
depends on where it sits rather than on which strain is in it.

## Usage

``` r
chime_spatial_diagnostic(
  data,
  value_col = "Value",
  row_col = "Row",
  col_col = "Column",
  plate_col = "Plate",
  drug_col = "Drug",
  gene_col = "Gene",
  batch_col = "Batch",
  replicate_col = "Replicate",
  group_cols = NULL,
  control_label = chime_options()$control_label,
  log_transform = TRUE,
  eps = 1e-04,
  n_perm = 999,
  alpha = 0.01,
  min_amplitude = 0.15,
  seed = 20261202
)
```

## Arguments

- data:

  A long data frame, one row per well.

- value_col:

  Column holding the measurement.

- row_col, col_col:

  Columns holding the plate coordinates. Rows may be letters or numbers.
  A table from
  [`chime_endpoints()`](https://zqzneptune.github.io/CGExplorer/reference/chime_endpoints.md)
  is taken as it comes: its `Col`, `Plate_ID` and `Batch_ID` columns are
  found without being named here.

- plate_col, drug_col, gene_col:

  Columns holding the plate, the treatment and the strain.

- batch_col, replicate_col:

  Columns used to match a treated plate to its control plates. `NULL` if
  there is no such column.

- group_cols:

  Further columns to diagnose separately.

- control_label:

  Label of the untreated control plates.

- log_transform:

  Take log2 of the measurement first. Use `FALSE` when the values are
  already on the log scale.

- eps:

  Floor applied before taking logs.

- n_perm:

  Number of permutations behind each p-value.

- alpha:

  Significance level for a flag.

- min_amplitude:

  Smallest edge amplitude, in log2 units, worth flagging: a pattern can
  be real and still be too small to matter.

- seed:

  Seed for the permutations, so the diagnostic is reproducible.

## Value

A data frame with one row per diagnosed plate: the amplitudes and their
p-values, the row and column trends, `Contrast` (whether a matched
control was found), `Flag` and `Warn`. A plate with fewer than 24 usable
wells is not diagnosed and does not appear.

## Details

A treated plate is compared with the control plates of its own batch,
position by position, so that the strain effects cancel and only the
difference field is left. The plate is then summarised three ways: the
mean of the field by distance from the edge, by row, and by column. Each
summary's amplitude is compared with a null built by permuting the
values across the plate's own positions, which keeps the plate's spread
and asks only whether position matters.

Only the edge profile raises the flag. Row and column ranges are
reported for inspection but do not flag, because a layout that places
related strains along a row would otherwise look like an artifact.

## See also

[`chime_score()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score.md),
which runs this before fitting and detrends the plates it flags.

## Examples

``` r
ds <- chime_simulate(n_screens = 2, n_reads = 6, seed = 4,
                     artifacts = chime_artifacts(gradient = 0.8, gradient_plates = 1))
d <- chime_endpoints(ds)
d$Value <- d$Growth_AUC
chime_spatial_diagnostic(d, replicate_col = NULL,
                         control_label = chime_options()$control_label,
                         n_perm = 99)[c("Plate", "Edge_Amplitude", "Edge_P", "Flag")]
#>               Plate Edge_Amplitude Edge_P  Flag
#> 1 Screen_1_DrugA_R1      0.5441141   0.01  TRUE
#> 2 Screen_2_DrugA_R1      0.2797171   0.75 FALSE
```
