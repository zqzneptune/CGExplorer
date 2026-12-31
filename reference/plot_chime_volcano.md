# Volcano plot of a scoring result

Volcano plot of a scoring result

## Usage

``` r
plot_chime_volcano(result, media = NULL, drug = NULL, label_top = 10)
```

## Arguments

- result:

  A scoring result such as
  [`chime_score_quick()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score_quick.md).

- media, drug:

  The medium and treatment to show; default the first.

- label_top:

  Number of hits labelled by name (default 10).

## Value

A ggplot object.

## Examples

``` r
res <- chime_score_quick(chime_example_dataset())
plot_chime_volcano(res)
```
