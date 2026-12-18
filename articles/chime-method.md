# The CHIME method

``` r

library(CGExplorer)
```

CHIME is **Chemogenomic Hierarchical Interaction Modeling with Empirical
Bayes**. This vignette explains what it does and why each part is there.
The short version: scoring a chemogenomic screen is hard not because the
statistics are exotic but because a plate is a physical object, and most
of what goes wrong with it looks like biology.

## The question

For strain *g* and treatment *d*, CHIME estimates

> how much worse (or better) *g* grows under *d* **than the rest of the
> library does**,

in log2 units, with a standard error and a q-value.

The phrase “than the rest of the library does” is the whole design. A
treatment that halves everyone’s growth is not a result about any
strain; it is a result about the treatment. Centring every well on its
own plate’s library median removes it, and leaves the
strain-by-treatment interaction, which is what a chemogenomic screen is
for.

## Step 1: one number per well, then one per strain and plate

``` r

ds <- chime_simulate(n_screens = 3, seed = 21)
ep <- chime_endpoints(ds)
nrow(ep)
#> [1] 2304
```

Each well becomes `Growth_AUC`, the area under its growth curve. Values
are taken to log2, because a treatment effect is multiplicative: a
strain that grows half as well is `-1` whether it started high or low.

Then each well is centred on the median of its plate’s library wells,
and the wells of one strain on one plate are collapsed to their median.
The library median is used rather than the wild-type control wells
because there are hundreds of library wells and only a handful of
controls, so the median is the steadier reference, and it is measured in
the same conditions as the strain it is being compared to.

## Step 2: the spatial safeguard

Plates dry from the edge inwards. A gradient across a plate makes every
strain near that edge look sensitive, and nothing in a model of strains
can tell the difference, because the strains near that edge really did
grow less.

So CHIME looks, before it fits. Each treated plate is compared with the
untreated plates of its batch, position by position; strain effects
cancel, and what is left is a field over the plate. If the mean of that
field by distance from the edge varies more than permuting the values
across the same positions would produce, the plate is flagged.

``` r

dirty <- chime_simulate(n_screens = 3, seed = 6,
                        artifacts = chime_artifacts(edge = 0.15, evaporation_plates = 1))
res <- chime_score(dirty)
res$spatial[c("Plate", "Edge_Amplitude", "Edge_P", "Flag")]
#>               Plate Edge_Amplitude Edge_P Flag
#> 1 Screen_2_DrugA_R1      0.3811334  0.002 TRUE
```

A flagged plate is detrended with a surface in row, column and distance
from the edge, fitted robustly so that real hits, which are outliers to
the surface, do not bend it.

Three things stop that correction from manufacturing results:

- the surface is fitted on the **difference** against control plates, so
  it cannot absorb a treatment effect that is the same everywhere;
- the degrees of freedom the surface used are charged to the fit’s
  residual degrees of freedom, so a corrected plate buys its correction
  with confidence rather than getting it free;
- the contrast of a flagged plate is held to a raised null floor: on a
  plate we have just admitted is distorted, a small effect is not
  enough.

``` r

chime_preset("benchmark")$flagged_treat_lfc
#> [1] 0.1
```

## Step 3: plate weights

Some plates are simply noisier. Weighting them down helps; weighting a
clean plate down for no reason adds jitter to every score on it. CHIME
therefore uses a one-sided gate: it fits once without weights, takes
each plate’s residual MAD, and down-weights only plates above
`gate_mad_ratio` times the median. Clean plates keep weight exactly 1.

``` r

chime_preset("benchmark")[c("weight_mode", "gate_mad_ratio")]
#> $weight_mode
#> [1] "gated_mad"
#> 
#> $gate_mad_ratio
#> [1] 1.35
chime_score(chime_simulate(n_screens = 3, seed = 21))$plate_weights
#>        Drug                 Plate Plate_Weight   Media
#> 1     DrugA     Screen_1_DrugA_R1            1 MediumA
#> 2     DrugA     Screen_2_DrugA_R1            1 MediumA
#> 3     DrugA     Screen_3_DrugA_R1            1 MediumA
#> 4 Untreated Screen_1_Untreated_R1            1 MediumA
#> 5 Untreated Screen_2_Untreated_R1            1 MediumA
#> 6 Untreated Screen_3_Untreated_R1            1 MediumA
```

Plate weighting moves hit counts, so it is a setting rather than
something that happens quietly, and `chime_preset("none")` turns it off
to show what it was doing.

## Step 4: the model, and the moderation

For each treatment, each strain gets a linear model of its centred
values on treated-versus-untreated, blocked on batch. A chemogenomic
screen has three or four plates per arm, so the per-strain variance
estimate is poor: with three plates, one unlucky well makes a strain
look either significant or silent.

Empirical Bayes fixes exactly this. Variances are shrunk towards the
trend across all strains, which is a statement about the assay:
measurements of this kind, at this signal level, vary by about this
much. A strain whose variance is implausibly small is not allowed to
claim certainty it has not earned.

``` r

res <- chime_score(chime_simulate(n_screens = 3, seed = 21))
head(res$scores[c("Gene", "Score", "SE", "CI_Low", "CI_High", "t", "Q_Value")], 3)
#>   Gene     Score         SE     CI_Low   CI_High         t      Q_Value
#> 1 g345 -1.526524 0.08622002 -1.8974988 -1.155549 -17.70498 1.229814e-34
#> 2 g131  1.420914 0.08573626  1.0520209  1.789808  16.57308 2.963702e-32
#> 3 g252  1.340629 0.08515649  0.9742306  1.707028  15.74313 2.012058e-30
```

q-values are Benjamini-Hochberg within each medium and treatment,
because that is the family a hit list is read from.

## What it buys

On a simulated screen, where the answer is known:

``` r

ds <- chime_simulate(n_screens = 3, seed = 21)
truth <- chime_truth(ds)
agree <- function(r) {
  m <- merge(r$scores, truth, by = c("Gene", "Media", "Drug"))
  data.frame(found = sum(m$Hit & m$Is_Hit_Growth),
             missed = sum(!m$Hit & m$Is_Hit_Growth),
             false_positive = sum(m$Hit & !m$Is_Hit_Growth))
}
rbind(`plate z-score` = agree(chime_score_zscore(ds)),
      quick = agree(chime_score_quick(ds)),
      CHIME = agree(chime_score(ds)))
#>               found missed false_positive
#> plate z-score    11      5              0
#> quick            13      3              0
#> CHIME            16      0              1
```

## What it does not do

- **It cannot see what the instrument could not measure.** A strain
  reading near the top of the detector’s range cannot show that a
  treatment helped it.
  [`chime_detector_qc()`](https://zqzneptune.github.io/CGExplorer/reference/chime_detector_qc.md)
  reports that; the scoring cannot.
- **It does not test for a spatial pattern other than at the edge.** The
  diagnostic flags the edge and corner drying that plates suffer from. A
  smooth gradient along a plate’s diagonal can pass it.
- **It assumes the library is mostly unaffected.** Centring on the
  library median is a statement that most strains are not hits. In a
  screen where a treatment moves most of the library, that assumption
  fails, and the scores measure departures from a shifted centre.
- **It does not know what a hit means.** A q-value below 0.05 says a
  strain behaved differently from the library, not that the difference
  matters.

## Settings, and why they are settings

``` r

str(chime_preset("benchmark"))
#> List of 23
#>  $ centering            : chr "mutant_median"
#>  $ weight_mode          : chr "gated_mad"
#>  $ gate_mad_ratio       : num 1.35
#>  $ shrink_tau           : num 0.15
#>  $ eb_trend             : logi FALSE
#>  $ robust_eb            : logi FALSE
#>  $ treat_lfc            : num 0
#>  $ spatial_mode         : chr "conditional_surface"
#>  $ spatial_surface      : chr "polynomial"
#>  $ spatial_trigger      : chr "diagnostic"
#>  $ spatial_edge_term    : logi TRUE
#>  $ spatial_n_perm       : int 499
#>  $ spatial_alpha        : num 0.01
#>  $ spatial_min_amplitude: num 0.15
#>  $ spatial_seed         : int 20261202
#>  $ flagged_treat_lfc    : num 0.1
#>  $ treat_scope          : chr "flagged_plate"
#>  $ joint_model          : logi FALSE
#>  $ obs_weight           : chr "none"
#>  $ obs_c0               : num 3.5
#>  $ eps                  : num 1e-04
#>  $ fdr_alpha            : num 0.05
#>  $ preset               : chr "benchmark"
```

The default reproduces the published benchmark engine. To try another
configuration, name the setting:

``` r

res_strict <- chime_score(ds, treat_lfc = 0.5)
sum(res_strict$scores$Hit)
#> [1] 12
```

Every run records the settings it used, and
[`chime_compare_results()`](https://zqzneptune.github.io/CGExplorer/reference/chime_compare_results.md)
shows what moved between two of them.

``` r

sessionInfo()
#> R version 4.6.2 (2026-10-29)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 26.04.1 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
#>  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
#>  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
#> [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
#> 
#> time zone: UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] CGExplorer_0.5.0.9000
#> 
#> loaded via a namespace (and not attached):
#>  [1] sass_0.5.0         generics_0.1.4     tidyr_1.3.2        digest_0.6.39     
#>  [5] magrittr_2.0.5     evaluate_1.0.5     grid_4.6.2         RColorBrewer_1.1-3
#>  [9] fastmap_1.2.0      jsonlite_2.0.0     limma_3.68.5       promises_1.5.0    
#> [13] purrr_1.3.0        scales_1.4.0       textshaping_1.1.0  jquerylib_0.1.4   
#> [17] cli_3.6.6          shiny_1.16.1       rlang_1.3.0        cachem_1.1.0      
#> [21] yaml_2.3.12        otel_0.3.0         tools_4.6.2        uuid_1.2-2        
#> [25] dplyr_1.2.1        ggplot2_4.0.5      httpuv_1.6.17      vctrs_0.7.4       
#> [29] R6_2.6.1           mime_0.13          lifecycle_1.0.5    fs_2.1.0          
#> [33] htmlwidgets_1.6.4  MASS_7.3-66        ragg_1.6.0         pkgconfig_2.0.3   
#> [37] desc_1.4.3         pkgdown_2.2.1      pillar_1.11.1      bslib_0.12.0      
#> [41] later_1.4.8        gtable_0.3.6       glue_1.8.1         Rcpp_1.1.2        
#> [45] statmod_1.5.3      systemfonts_1.3.6  xfun_0.64          tibble_3.3.1      
#> [49] tidyselect_1.2.1   knitr_1.52         farver_2.1.2       xtable_1.8-8      
#> [53] htmltools_0.5.9    rmarkdown_2.32     compiler_4.6.2     S7_1.0.1
```
