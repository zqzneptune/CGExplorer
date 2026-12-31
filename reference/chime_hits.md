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

## Examples

``` r
res <- chime_score_quick(chime_example_dataset())
chime_hits(res)[c("Gene", "Drug", "Score", "Q_Value")]
#>   Gene  Drug     Score      Q_Value
#> 1  g01 DrugA -1.607516 2.287283e-32
#> 2  g02 DrugA -1.585250 2.940301e-32
nrow(chime_hits(res, drugs = "DrugA"))
#> [1] 2
```
