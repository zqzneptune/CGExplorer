# Plot Multi-Strain Growth Curves

Plot Multi-Strain Growth Curves

## Usage

``` r
plot_multi_strain_growth_curves(
  df,
  selected_genes = NULL,
  use_raw_od = FALSE,
  color_by = "strain"
)
```

## Arguments

- df:

  data.frame containing Time_Hours, OD_Corrected, OD_Raw, Gene, Type,
  Rep_Suffix, Row, Column

- selected_genes:

  character vector of selected genes/strains

- use_raw_od:

  logical. TRUE for OD_Raw, FALSE for OD_Corrected

- color_by:

  character. "strain", "replicate", or "type"

## Value

plotly object
