# ggplot theme for the exploration plots

ggplot theme for the exploration plots

## Usage

``` r
chime_theme(base_size = 11)
```

## Arguments

- base_size:

  Base font size.

## Value

A ggplot2 theme.

## Examples

``` r
ep <- chime_endpoints(chime_example_dataset(), plates = "P1")
ggplot2::ggplot(ep, ggplot2::aes(Type, Growth_AUC)) +
  ggplot2::geom_boxplot() +
  chime_theme()
```
