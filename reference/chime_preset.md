# Engine settings, as a named preset

Returns the arguments
[`chime_score()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score.md)
runs with. `"benchmark"` is the default: the settings of the reference
implementation this package is tested against. The others are built on
top of it, changing only the entries listed below.

## Usage

``` r
chime_preset(name = c("benchmark", "robust", "none"), ...)
```

## Arguments

- name:

  One of:

  - `"benchmark"`: the default engine. Per-plate generalized log
    transformation (`vst = "glog"`), conditional thin-plate-spline
    spatial surface (`spatial_surface = "tps"`), weighted collapse of
    technical replicate plates to the screen error stratum
    (`error_stratum = "screen"`, `collapse = "weighted"`), one-sided
    residual-MAD plate down-weighting (`gate_mad_ratio = 1.35`),
    empirical-Bayes variance moderation without a trend
    (`eb_trend = FALSE`), and normal empirical-Bayes effect shrinkage
    (`shrink = "eb_normal"`).

  - `"robust"`: adds observation weights (`obs_weight = "bisquare"`) for
    single outlying strain-by-plate values on top of `"benchmark"`.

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
