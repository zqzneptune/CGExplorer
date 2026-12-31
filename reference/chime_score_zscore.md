# Score a screen with plate z-scores

The method chemogenomic screens were scored with before CHIME, kept so
that a result can be compared with the older literature and with a
laboratory's own historical analyses.

## Usage

``` r
chime_score_zscore(
  ds,
  selection = NULL,
  endpoint = "Growth_AUC",
  control_label = chime_options()$control_label,
  exclude_flagged = TRUE,
  exclude_failed_plates = TRUE,
  min_score = 2
)
```

## Arguments

- ds:

  A
  [`chime_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_dataset.md),
  or a `SummarizedExperiment` of well endpoints in the shape
  [`chime_to_se()`](https://zqzneptune.github.io/CGExplorer/reference/chime_to_se.md)
  describes.

- selection:

  A
  [chime_selection](https://zqzneptune.github.io/CGExplorer/reference/chime_select.md),
  plate IDs, or `NULL` for every plate.

- endpoint:

  Well endpoint to score, such as `"Growth_AUC"` (default) or
  `"Biofilm_Growth_Adjusted"`. See
  [chime_conventions](https://zqzneptune.github.io/CGExplorer/reference/chime_conventions.md).

- control_label:

  Label of the untreated control plates.

- exclude_flagged:

  Leave out wells carrying a QC flag (default `TRUE`).

- exclude_failed_plates:

  Leave out plates that failed plate QC (default `TRUE`).

- min_score:

  Smallest `abs(Score)`, in z units, to call a hit.

## Value

An object of class `chime_zscore_result`, with the same shape as the
other scoring verbs: `scores`, `profiles`, `plates`, `notes`,
`settings`, `check` and `meta`. `Q_Value` is `NA`, because the method
does not produce one.

## Details

Each well is turned into a z-score against its own plate's library
wells, using the median and the MAD, so one badly behaved well cannot
move the reference. A strain's z-scores are then averaged over the
treated plates and over the control plates, and the score is the
difference.

There is no model, no moderation and no sharing of information between
strains, so there is no p-value either: a hit is called on the size of
the difference alone. That is the method's weakness, and the reason
[`chime_score()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score.md)
exists; it is also why the two disagree most on strains with few
replicates.

## See also

[`chime_score()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score.md),
[`chime_score_quick()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score_quick.md)

## Examples

``` r
ds <- chime_simulate(n_screens = 2, n_reads = 10, seed = 1)
chime_score_zscore(ds)
#> <chime_zscore_result> plate z-score on Growth_AUC
#>   4 plates, 352 strain scores, 18 at |z| >= 2
```
