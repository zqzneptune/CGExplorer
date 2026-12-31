# Score a screen with CHIME

CHIME is Chemogenomic Hierarchical Interaction Modeling with Empirical
Bayes. It asks, for every strain and every treatment, whether the strain
responds differently from the rest of the library, and answers with an
effect size on a log2 scale, a moderated t-statistic and a q-value.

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

  Smallest `abs(Score)` to call a hit. The default, 0, calls hits on the
  q-value alone.

- ...:

  Engine settings to override, by name; see
  [`chime_preset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_preset.md).

## Value

An object of class `chime_result`: a list with `scores` (one row per
medium, treatment and strain), `profiles`, `plate_weights`, `spatial`
(the plates the diagnostic flagged), `plates`, `notes`, `settings`,
`check` and `meta`. The main columns of `scores` are:

- `Score`:

  Estimated effect, treated minus control, on the log2 scale. Negative
  for a strain more sensitive to the treatment than the library.

- `SE`, `t`, `P_Value`, `Q_Value`:

  Moderated standard error, test and q-value of `Score`. For a treatment
  with a flagged plate the test is against the raised floor and not
  against 0.

- `CI_Low`, `CI_High`:

  95% interval, `Score` plus or minus a t quantile on `DF_Total` times
  `SE`.

- `DF_Residual`, `DF_Total`:

  Residual degrees of freedom after any charge for detrending, and the
  same with the prior degrees of freedom of the moderation added.

- `Score_Shrunk`, `Shrink_Tau2`, `Shrink_Factor`:

  Posterior-mean effect, the estimated variance of true effects, and the
  factor that takes `Score` to `Score_Shrunk`. `NA` when
  `shrink = "none"`.

- `Hit`, `Direction`:

  The call at the run's `fdr_alpha` and `min_score`, and `"sensitive"`
  or `"resistant"`.

## Details

The steps, in order:

1.  Wells are taken from
    [`chime_endpoints()`](https://zqzneptune.github.io/CGExplorer/reference/chime_endpoints.md),
    with flagged wells, failed plates, blanks and in-plate controls left
    out.

2.  Values go through a per-plate generalized log (`vst = "glog"`). It
    follows log2 for ordinary wells and flattens out near zero, where
    log2 would turn noise into large negative values. `vst = "log2"`
    gives plain log2.

3.  Each well is centred on its plate's library median. A score
    therefore says how a strain responds **relative to the rest of the
    library**, and the library-wide effect of the treatment cancels.

4.  Each treated plate is tested for a spatial artifact
    ([`chime_spatial_diagnostic()`](https://zqzneptune.github.io/CGExplorer/reference/chime_spatial_diagnostic.md)).
    A flagged plate is detrended with a robust thin-plate-spline
    surface, and that treatment is held to a raised null floor.

5.  If the screens have technical replicate plates, these are averaged
    into one column per batch and treatment
    (`error_stratum = "screen"`), so that the residual degrees of
    freedom count independent screens and not plates. The average is
    weighted: a plate whose residual MAD is more than `gate_mad_ratio`
    times the median counts for less, and other plates have weight 1.
    Without technical replicates the weights enter the linear model
    directly.

6.  A linear model per strain, blocked on batch, is fitted with limma,
    and its residual variances are moderated by empirical Bayes. This
    gives the treated-minus-control effect and its test. q-values are
    Benjamini-Hochberg within each medium and treatment.

7.  A second empirical-Bayes step shrinks the effects towards 0
    (`shrink = "eb_normal"`). The result is reported next to the score
    and is not used for the test.

**Charging the surface.** Detrending uses up information, so the
residual degrees of freedom are multiplied by `1 - f`, where `f` is the
surface's effective degrees of freedom over the number of wells,
averaged over the plates of the fit. When technical replicates were
averaged, a column's `f` is the mean over its plates with the same
weights as the values, and 0 for a plate that was not detrended.

**Which number to use.** `Score`, `SE`, `t`, `P_Value`, `Q_Value` and
the confidence interval all describe the same unshrunk estimate, so a
hit's 95% interval never contains 0. `Score_Shrunk` is the posterior
mean of the effect. It is the better guess at the size of an effect and
suits ranking or plotting many strains, but it has no interval or test
of its own.

Media are scored one at a time, because a strain's response to a
treatment is only comparable within one medium.

## See also

[`chime_preset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_preset.md),
[`chime_hits()`](https://zqzneptune.github.io/CGExplorer/reference/chime_hits.md),
[`chime_score_quick()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score_quick.md)
for a faster method,
[`plot_chime_volcano()`](https://zqzneptune.github.io/CGExplorer/reference/plot_chime_volcano.md),
[`chime_profiles_se()`](https://zqzneptune.github.io/CGExplorer/reference/chime_profiles_se.md)

## Examples

``` r
ds <- chime_simulate(n_screens = 3, n_reads = 12, seed = 1)
res <- chime_score(ds)
res
#> <chime_result> benchmark on Growth_AUC
#>   6 plates, 352 strain scores, 34 hit(s) at q < 0.05
#>   plate weights: 0 of 6 below 1
head(chime_hits(res))
#>     Media  Drug Gene   Type     Score         SE         t      P_Value
#> 1 MediumA DrugA g185 Mutant -1.277867 0.09728009 -13.13595 6.084474e-11
#> 2 MediumA DrugA g214 Mutant -1.317916 0.10085169 -13.06787 6.649648e-11
#> 3 MediumA DrugA g105 Mutant -1.286766 0.10015932 -12.84719 8.890968e-11
#> 4 MediumA DrugA g128 Mutant  1.248380 0.09738772  12.81866 9.233876e-11
#> 5 MediumA DrugA g232 Mutant -1.129270 0.09775377 -11.55219 5.321976e-10
#> 6 MediumA DrugA g145 Mutant -1.116794 0.09767190 -11.43414 6.313003e-10
#>        Q_Value          S2    S2_Post DF_Residual DF_Total
#> 1 8.125811e-09 0.004362830 0.01419512           2 18.87206
#> 2 8.125811e-09 0.014378890 0.01525659           2 18.87206
#> 3 8.125811e-09 0.012409015 0.01504783           2 18.87206
#> 4 8.125811e-09 0.004659386 0.01422655           2 18.87206
#> 5 3.703628e-08 0.005670422 0.01433370           2 18.87206
#> 6 3.703628e-08 0.005443980 0.01430970           2 18.87206
#>   Spatial_Plates_Detrended Score_Shrunk Shrink_Tau2 Shrink_Factor    CI_Low
#> 1                        0   -1.1393644    0.077849     0.8916143 -1.481570
#> 2                        0   -1.1656259    0.077849     0.8844461 -1.529098
#> 3                        0   -1.1398774    0.077849     0.8858468 -1.496498
#> 4                        0    1.1128069    0.077849     0.8914004  1.044452
#> 5                        0   -1.0058093    0.077849     0.8906719 -1.333965
#> 6                        0   -0.9948789    0.077849     0.8908350 -1.321317
#>      CI_High N_Control N_Treated   Endpoint  Hit Direction
#> 1 -1.0741638         3         3 Growth_AUC TRUE sensitive
#> 2 -1.1067343         3         3 Growth_AUC TRUE sensitive
#> 3 -1.0770338         3         3 Growth_AUC TRUE sensitive
#> 4  1.4523089         3         3 Growth_AUC TRUE resistant
#> 5 -0.9245754         3         3 Growth_AUC TRUE sensitive
#> 6 -0.9122702         3         3 Growth_AUC TRUE sensitive
```
