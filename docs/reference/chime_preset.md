# Engine settings, as a named preset

Returns the arguments
[`chime_score()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score.md)
runs with. `"benchmark"` is the default and reproduces the published
benchmark engine exactly. The others are built on top of it, changing
only the entries listed below.

## Usage

``` r
chime_preset(name = c("benchmark", "robust", "none"), ...)
```

## Arguments

- name:

  One of:

  - `"benchmark"`: the published engine. Plate weighting gated on the
    residual MAD, empirical-Bayes moderation without a trend, the
    spatial safeguard on, no observation weights.

  - `"robust"`: adds observation weights for single outlying
    strain-by-plate values and a thin-plate-spline spatial surface.
    Needs the mgcv package.

  - `"none"`: no plate weighting and no spatial safeguard, for seeing
    what those two stages are doing.

- ...:

  Entries to override, by name.

## Value

A named list of engine settings.

## Details

Weighting plates by their noise moves hit counts, so it is a setting and
not something switched on quietly: a run records the preset it used in
`$settings`, and
[`chime_compare_results()`](https://zqzneptune.github.io/CGExplorer/reference/chime_compare_results.md)
shows what changed between two runs.

## Examples

``` r
chime_preset("benchmark")$weight_mode
#> [1] "gated_mad"
chime_preset("benchmark", gate_mad_ratio = 1.5)$gate_mad_ratio
#> [1] 1.5
```
