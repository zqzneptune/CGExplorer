# Plot Plate QC Layout

Plot Plate QC Layout

## Usage

``` r
plot_plate_qc_layout(
  plate,
  metric = "Growth_Endpoint_OD",
  colorscale = "plasma",
  cmin = NULL,
  cmax = NULL
)
```

## Arguments

- plate:

  Plate object

- metric:

  character. Column name in metrics to plot.

- colorscale:

  character. Color scheme key.

- cmin:

  numeric. Minimum value for color scale.

- cmax:

  numeric. Maximum value for color scale.

## Value

plotly object
