# Compare two scoring results

Lines up the scores of two runs (for example two selections, two
endpoints or two settings) strain by strain.

## Usage

``` r
chime_compare_results(a, b)
```

## Arguments

- a, b:

  Scoring results such as
  [`chime_score_quick()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score_quick.md).

## Value

A data.frame with one row per medium, treatment and strain scored in
either run: `Score_A`, `Score_B`, `Q_A`, `Q_B`, `Hit_A`, `Hit_B` and
`Agreement` (`"hit in both"`, `"hit in A only"`, `"hit in B only"`,
`"hit in neither"`). Library strains only.

## Examples

``` r
ds <- chime_example_dataset()
a <- chime_score_quick(ds)
b <- chime_score_quick(ds, endpoint = "Biofilm_Stain_OD")
head(chime_compare_results(a, b))
#>     Media  Drug Gene Score_A      Q_A Hit_A Score_B      Q_B Hit_B
#> 1 MediumA DrugA  g01  -1.608 2.29e-32  TRUE  -1.564 7.22e-12  TRUE
#> 2 MediumA DrugA  g02  -1.585 2.94e-32  TRUE  -1.548 7.22e-12  TRUE
#> 3 MediumA DrugA  g45  -0.232 8.66e-02 FALSE  -0.388 7.29e-01 FALSE
#> 4 MediumA DrugA  g36   0.193 2.76e-01 FALSE   0.325 7.29e-01 FALSE
#> 5 MediumA DrugA  g12   0.139 4.04e-01 FALSE   0.078 9.37e-01 FALSE
#> 6 MediumA DrugA  g18   0.162 4.04e-01 FALSE   0.159 8.96e-01 FALSE
#>        Agreement
#> 1    hit in both
#> 2    hit in both
#> 3 hit in neither
#> 4 hit in neither
#> 5 hit in neither
#> 6 hit in neither
```
