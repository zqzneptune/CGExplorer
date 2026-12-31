# Quick chemogenomic scoring

Scores every strain of a selection for each medium and treatment against
the untreated control plates of the same medium. It is meant for trying
out plate selections quickly; CHIME scoring is the full method.

## Usage

``` r
chime_score_quick(
  ds,
  selection = NULL,
  endpoint = "Growth_AUC",
  control_label = chime_options()$control_label,
  exclude_flagged = TRUE,
  exclude_failed_plates = TRUE,
  adjust_batch = TRUE,
  pseudo = 0.05,
  q_alpha = 0.05,
  min_score = 0.5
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
  plate IDs, or `NULL` for all plates.

- endpoint:

  Well endpoint to score: `"Growth_AUC"` (default), `"Growth_Max_OD"`,
  `"Growth_Delta_OD"` or `"Biofilm_Stain_OD"`.

- control_label:

  Label of the untreated control plates.

- exclude_flagged:

  If `TRUE` (default), wells with a QC flag other than `"OK"` are left
  out.

- exclude_failed_plates:

  If `TRUE` (default), plates that failed plate QC are left out.

- adjust_batch:

  If `TRUE` (default), batch is added to the model as a covariate
  wherever it can be estimated (some batches hold both treated and
  control plates, and residual degrees of freedom remain).

- pseudo:

  Pseudocount, as a fraction of the plate's library median, added before
  taking logs (default 0.05).

- q_alpha, min_score:

  A library strain is a hit when its q-value is below `q_alpha` (default
  0.05) and `abs(Score)` is at least `min_score` (default 0.5, i.e. a
  1.4-fold change).

## Value

An object of class `chime_quick_result`: a list with `scores` (one row
per medium, treatment and strain), `profiles` (normalised strain × plate
values used in the models), `plates` (plates used, with their role),
`notes`, `settings`, `check` (the
[`chime_check_selection()`](https://zqzneptune.github.io/CGExplorer/reference/chime_check_selection.md)
result) and `meta`.

## Details

Steps:

1.  Blank correction and well endpoints with
    [`chime_blank_correct()`](https://zqzneptune.github.io/CGExplorer/reference/chime_blank_correct.md).

2.  Blanks, empty wells and in-plate control wells are dropped; flagged
    wells and failed plates too, by default.

3.  Each well is normalised to its plate: \\\log_2((x + c) / (m + c))\\,
    where \\m\\ is the median of the plate's library wells and \\c = \\
    `pseudo` \\\times m\\. This removes the overall effect of the
    treatment on growth, so scores measure how a strain responds
    **relative to the rest of the library**.

4.  Wells of the same strain on one plate are summarised by their
    median.

5.  For each medium and treatment, a linear model per strain compares
    treated with untreated plates (limma, empirical-Bayes moderated
    t-test, robust). `Score` is the difference in normalised log2
    values: negative means the strain is more sensitive to the treatment
    than the library, positive more resistant.

6.  q-values are Benjamini-Hochberg within each medium and treatment,
    over library strains only. Wild-type and reference strains are
    scored for comparison but never called hits.

## See also

[`chime_hits()`](https://zqzneptune.github.io/CGExplorer/reference/chime_hits.md),
[`plot_chime_volcano()`](https://zqzneptune.github.io/CGExplorer/reference/plot_chime_volcano.md)

## Examples

``` r
ds <- chime_example_dataset()
res <- chime_score_quick(ds)
res
#> <chime_quick_result> quick scoring of selection (example), endpoint Growth_AUC
#>   4 plates (2 control, 2 treated); 0.1 s
#>    Media  Drug Strains Hits Sensitive
#>  MediumA DrugA      79    2         2
#>   note: Left out 1 flagged well(s).
chime_hits(res)
#>     Media  Drug Gene   Type     Score         SE    CI_Low   CI_High         t
#> 1 MediumA DrugA  g01 Mutant -1.607516 0.07661936 -1.759993 -1.455038 -20.98054
#> 2 MediumA DrugA  g02 Mutant -1.585250 0.07661936 -1.737727 -1.432772 -20.68994
#>        P_Value      Q_Value Mean_Control Mean_Treated N_Control N_Treated
#> 1 2.895295e-34 2.287283e-32 -0.006280422    -1.613796         2         2
#> 2 7.443801e-34 2.940301e-32  0.050285437    -1.534964         2         2
#>   Batch_Adjusted   Endpoint  Hit Direction
#> 1           TRUE Growth_AUC TRUE sensitive
#> 2           TRUE Growth_AUC TRUE sensitive
```
