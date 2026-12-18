# Score a screen with CHIME

CHIME is Chemogenomic Hierarchical Interaction Modeling with Empirical
Bayes. It asks, for every strain and every treatment, whether the strain
responds differently from the rest of the library, and answers with an
effect size in log2 units, a moderated t-statistic and a q-value.

## Usage

``` r
chime_score(
  ds,
  selection = NULL,
  endpoint = "Growth_AUC",
  preset = "benchmark",
  control_label = chime_options()$control_label,
  exclude_flagged = TRUE,
  exclude_failed_plates = TRUE,
  min_score = 0,
  ...
)
```

## Arguments

- ds:

  A
  [`chime_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_dataset.md).

- selection:

  A
  [chime_selection](https://zqzneptune.github.io/CGExplorer/reference/chime_select.md),
  plate IDs, or `NULL` for every plate.

- endpoint:

  Well endpoint to score, such as `"Growth_AUC"` (default) or
  `"Biofilm_Growth_Adjusted"`. See
  [chime_conventions](https://zqzneptune.github.io/CGExplorer/reference/chime_conventions.md).

- preset:

  Engine settings: a name passed to
  [`chime_preset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_preset.md),
  or a list from it.

- control_label:

  Label of the untreated control plates.

- exclude_flagged:

  Leave out wells carrying a QC flag (default `TRUE`).

- exclude_failed_plates:

  Leave out plates that failed plate QC (default `TRUE`).

- min_score:

  Smallest `abs(Score)` to call a hit. The published engine calls hits
  on the q-value alone, so this is 0 by default.

- ...:

  Engine settings to override, by name; see
  [`chime_preset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_preset.md).

## Value

An object of class `chime_result`: a list with `scores` (one row per
medium, treatment and strain), `plate_weights`, `spatial` (the
diagnostic's verdict on each treated plate), `plates`, `notes`,
`settings`, `check` and `meta`. `Score` is the effect size in log2
units, negative for a strain more sensitive to the treatment than the
library.

## Details

The steps, in order:

1.  Wells are taken from
    [`chime_endpoints()`](https://zqzneptune.github.io/CGExplorer/reference/chime_endpoints.md),
    with flagged wells, failed plates, blanks and in-plate controls left
    out.

2.  Each well is centred on its plate's mutant median, on the log2
    scale. A score therefore says how a strain responds **relative to
    the rest of the library**, and the library-wide effect of the
    treatment cancels.

3.  Each treated plate is tested for a spatial artifact
    ([`chime_spatial_diagnostic()`](https://zqzneptune.github.io/CGExplorer/reference/chime_spatial_diagnostic.md)).
    A flagged plate is detrended with a robust surface, the surface's
    degrees of freedom are charged to the fit's residual df, and that
    contrast is held to a raised null floor, so a detrended plate cannot
    buy significance with the correction.

4.  Wells of one strain on one plate are summarised by their median.

5.  Plates are weighted: a plate whose residual MAD is more than
    `gate_mad_ratio` times the median is down-weighted; clean plates
    keep weight 1 exactly.

6.  A linear model per strain, blocked on batch, fitted with limma and
    moderated with empirical Bayes, gives the treated-minus-control
    contrast; q-values are Benjamini-Hochberg within each medium and
    treatment.

Media are scored one at a time, because a strain's response to a
treatment is only comparable within one medium.

## See also

[`chime_preset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_preset.md),
[`chime_hits()`](https://zqzneptune.github.io/CGExplorer/reference/chime_hits.md),
[`chime_score_quick()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score_quick.md)
for a faster method,
[`plot_chime_volcano()`](https://zqzneptune.github.io/CGExplorer/reference/plot_chime_volcano.md)

## Examples

``` r
ds <- chime_simulate(n_screens = 3, n_reads = 12, seed = 1)
res <- chime_score(ds)
res
#> <chime_result> benchmark on Growth_AUC
#>   6 plates, 352 strain scores, 37 hit(s) at q < 0.05
#>   plate weights: 0 of 6 below 1
head(chime_hits(res))
#>     Media  Drug Gene   Type     Score        SE         t      P_Value
#> 1 MediumA DrugA g232 Mutant -1.554199 0.1174855 -13.22886 7.709798e-36
#> 2 MediumA DrugA g214 Mutant -1.526150 0.1174855 -12.99012 9.678844e-35
#> 3 MediumA DrugA g105 Mutant -1.522318 0.1174855 -12.95751 1.364599e-34
#> 4 MediumA DrugA g185 Mutant -1.445005 0.1174855 -12.29944 1.245884e-31
#> 5 MediumA DrugA g145 Mutant -1.290893 0.1174855 -10.98768 4.962658e-26
#> 6 MediumA DrugA g128 Mutant  1.275946 0.1174855  10.86046 1.644599e-25
#>        Q_Value          S2    S2_Post DF_Residual Spatial_Plates_Detrended
#> 1 2.713849e-33 0.016526948 0.02070425           2                        0
#> 2 1.601129e-32 0.012973604 0.02070425           2                        0
#> 3 1.601129e-32 0.017906113 0.02070425           2                        0
#> 4 1.096378e-29 0.001239636 0.02070425           2                        0
#> 5 3.493711e-24 0.010944075 0.02070425           2                        0
#> 6 9.648313e-24 0.005132768 0.02070425           2                        0
#>       CI_Low    CI_High N_Control N_Treated   Endpoint  Hit Direction
#> 1 -2.0596978 -1.0486996         3         3 Growth_AUC TRUE sensitive
#> 2 -2.0316495 -1.0206513         3         3 Growth_AUC TRUE sensitive
#> 3 -2.0278176 -1.0168194         3         3 Growth_AUC TRUE sensitive
#> 4 -1.9505043 -0.9395061         3         3 Growth_AUC TRUE sensitive
#> 5 -1.7963919 -0.7853937         3         3 Growth_AUC TRUE sensitive
#> 6  0.7704466  1.7814448         3         3 Growth_AUC TRUE resistant
```
