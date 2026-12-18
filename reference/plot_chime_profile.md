# Profile of one strain across the plates of a scoring result

Shows the normalised value of a strain on every plate used in the
result, by treatment and medium, so a score can be traced back to its
plates.

## Usage

``` r
plot_chime_profile(result, gene)
```

## Arguments

- result:

  A scoring result such as
  [`chime_score_quick()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score_quick.md).

- gene:

  One strain.

## Value

A ggplot object.

## Examples

``` r
res <- chime_score_quick(chime_example_dataset())
plot_chime_profile(res, "g01")
```
