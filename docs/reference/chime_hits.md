# Hits of a scoring result

Hits of a scoring result

## Usage

``` r
chime_hits(result, media = NULL, drugs = NULL)
```

## Arguments

- result:

  A scoring result such as
  [`chime_score_quick()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score_quick.md).

- media, drugs:

  Optional filters.

## Value

The rows of `result$scores` that are hits, most significant first.
