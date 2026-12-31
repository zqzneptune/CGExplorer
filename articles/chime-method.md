# The CHIME method

``` r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("CGExplorer")
```

``` r
library(CGExplorer)
```

CHIME is **Chemogenomic Hierarchical Interaction Modeling with Empirical
Bayes**. This vignette explains what it does, why each part is there,
and when it helps. The short version: scoring a chemogenomic screen is
hard not because the statistics are exotic but because a plate is a
physical object, and much of what goes wrong with it looks like biology.

*Hierarchical* describes how strains share information. Each strain has
its own linear model, fitted with limma. Above those models sit two
distributions estimated from the whole library: one for the residual
variances and one for the effects. It is not a mixed model with random
plate effects.

## The question

For each strain and treatment, CHIME estimates

> how much worse (or better) the strain grows under the treatment **than
> the rest of the library does**,

on a log2 scale, with a standard error and a q-value.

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

Each well becomes `Growth_AUC`, the area under its growth curve. A
per-plate generalized log (`vst = "glog"`) then puts it on a log2-like
scale. For ordinary wells it is close to log2. Near zero it flattens
out, where log2 would turn small differences between empty-looking wells
into large ones. The price is that effects on strains that hardly grow
come out smaller than on a plain log2 scale, which `vst = "log2"` gives.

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

So CHIME looks before it fits. Each treated plate is compared with the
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
#> 1 Screen_2_DrugA_R1      0.3549585  0.006 TRUE
```

The simulation knows which plate dried out:

``` r
plates <- chime_truth(dirty, "plates")
plates$Plate_ID[plates$Evaporation]
#> [1] "Screen_2_Untreated_R1"
```

It is the *untreated* plate of that batch, and the treated plate is the
one flagged. That is not a mistake. The flag is about the
treated-minus-untreated difference, which is what gets scored, and a dry
edge on either plate distorts it. The diagnostic cannot say which of the
two is at fault, and the correction does not need to know.

A flagged plate is detrended with a thin-plate-spline surface
(`spatial_surface = "tps"`, via **mgcv**) in row, column and distance
from the edge, fitted robustly so that real hits do not bend it. Three
things keep that correction from manufacturing results:

- the surface is fitted on the **difference** against control plates, so
  it cannot absorb a treatment effect that is the same everywhere;
- the degrees of freedom the surface used are charged to the fit’s
  residual degrees of freedom. When technical replicate plates are
  averaged (step 3), the charge is averaged with the same weights;
- a treatment with a flagged plate is held to a raised null floor: on a
  plate we have just admitted is distorted, a small effect is not
  enough.

``` r
chime_preset("benchmark")$flagged_treat_lfc
#> [1] 0.1
```

## Step 3: plate weights and technical replicates

Some plates are noisier than others. Weighting them down can help;
weighting a clean plate down for no reason adds jitter to every score on
it. CHIME fits once without weights, computes each plate’s residual MAD,
and gives a lower weight only to plates above `gate_mad_ratio` times the
median. The others keep weight 1.

``` r
chime_preset("benchmark")[c("weight_mode", "gate_mad_ratio")]
#> $weight_mode
#> [1] "gated_mad"
#> 
#> $gate_mad_ratio
#> [1] 1.35
chime_score(ds)$plate_weights
#>        Drug                 Plate Plate_Weight   Media
#> 1     DrugA     Screen_1_DrugA_R1            1 MediumA
#> 2     DrugA     Screen_2_DrugA_R1            1 MediumA
#> 3     DrugA     Screen_3_DrugA_R1            1 MediumA
#> 4 Untreated Screen_1_Untreated_R1            1 MediumA
#> 5 Untreated Screen_2_Untreated_R1            1 MediumA
#> 6 Untreated Screen_3_Untreated_R1            1 MediumA
```

If a screen has technical replicate plates, they are averaged with these
weights into one column per batch and treatment
(`error_stratum = "screen"`, `collapse = "weighted"`). Two plates of one
batch share that batch’s conditions, so counting them as independent
would overstate the evidence. After averaging, the residual degrees of
freedom count screens.

Plate weighting moves hit counts, so it is a setting rather than
something that happens quietly, and `chime_preset("none")` turns it off
to show what it was doing.

## Step 4: the model, the moderation and the shrinkage

For each treatment, each strain gets a linear model of its centred
values on treated-versus-untreated, blocked on batch. A chemogenomic
screen has three or four plates per arm, so the variance estimate of a
single strain is poor: one unlucky well makes a strain look either
significant or silent. limma’s empirical Bayes moderates each strain’s
residual variance towards a value common to the library, and adds the
information gained as prior degrees of freedom.

``` r
res <- chime_score(ds)
head(res$scores[c("Gene", "Score", "SE", "CI_Low", "CI_High", "t", "Q_Value",
                  "DF_Residual", "DF_Total")], 3)
#>   Gene     Score         SE    CI_Low   CI_High         t      Q_Value
#> 1 g252  1.291984 0.07109939  1.145236  1.438732  18.17152 3.684961e-13
#> 2 g131  1.355147 0.07550677  1.199302  1.510992  17.94736 3.684961e-13
#> 3 g345 -1.271408 0.07601669 -1.428305 -1.114510 -16.72537 1.181606e-12
#>   DF_Residual DF_Total
#> 1           2 23.98123
#> 2           2 23.98123
#> 3           2 23.98123
```

`Score` is the estimated effect. Its standard error, test, q-value and
interval all use the moderated variance and `DF_Total`, the residual
plus the prior degrees of freedom. They describe one estimate, so the
95% interval of a hit never contains 0. q-values are Benjamini-Hochberg
within each medium and treatment, because that is the family a hit list
is read from.

A second step works on the effects themselves. The largest effects in a
screen are partly luck. If true effects are assumed to be normal around
0 with a variance estimated from the library, the posterior mean pulls
each effect towards 0, and noisy ones further:

``` r
head(res$scores[c("Gene", "Score", "Score_Shrunk", "Shrink_Factor")], 3)
#>   Gene     Score Score_Shrunk Shrink_Factor
#> 1 g252  1.291984     1.130376     0.8749151
#> 2 g131  1.355147     1.166980     0.8611467
#> 3 g345 -1.271408    -1.092812     0.8595293
```

`Score_Shrunk` is a point estimate for ranking and plotting. It has no
test of its own, and hits are never called on it.

## What it buys, and what it does not

The script `scripts/benchmark_simulation.R` in the installed package
simulates 20 screens (three batches, one plate per arm) for each of
three scenarios. It scores them with CHIME, with CHIME without its
safeguards (`preset = "none"`), and with
[`chime_score_quick()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score_quick.md),
a moderated t-test per strain. All three call a hit by the same rule, q
\< 0.05 with no minimum effect. Plate z-scores have no q-value and
cannot be compared on that rule. The results are stored, because the run
takes minutes:

``` r
bench <- read.csv(system.file("scripts", "benchmark_simulation.csv", package = "CGExplorer"))
pct <- function(x) sprintf("%.0f%% (%.0f)", 100 * mean(x), 100 * sd(x) / sqrt(length(x)))
summary_table <- aggregate(cbind(Power, FDP) ~ Method + Scenario, bench, pct)
knitr::kable(summary_table, col.names = c("Method", "Scenario", "True hits found", "False among hits"),
             caption = "Mean over 20 simulated screens, with its standard error, in percent.")
```

| Method              | Scenario    | True hits found | False among hits |
|:--------------------|:------------|:----------------|:-----------------|
| CHIME               | clean       | 97% (1)         | 5% (2)           |
| CHIME_no_safeguards | clean       | 97% (1)         | 5% (2)           |
| moderated_t         | clean       | 99% (1)         | 3% (1)           |
| CHIME               | edge        | 86% (2)         | 2% (1)           |
| CHIME_no_safeguards | edge        | 81% (3)         | 20% (6)          |
| moderated_t         | edge        | 81% (4)         | 18% (6)          |
| CHIME               | noisy_plate | 94% (1)         | 6% (1)           |
| CHIME_no_safeguards | noisy_plate | 94% (1)         | 6% (1)           |
| moderated_t         | noisy_plate | 96% (1)         | 4% (1)           |

Mean over 20 simulated screens, with its standard error, in percent.

The methods saw the same screens, so the paired difference is the
sharper comparison. This is CHIME minus the moderated t-test:

``` r
wide <- reshape(bench[c("Scenario", "Seed", "Method", "Power", "FDP")],
                idvar = c("Scenario", "Seed"), timevar = "Method", direction = "wide")
paired <- function(d) {
  x <- d$Power.CHIME - d$Power.moderated_t
  y <- d$FDP.CHIME - d$FDP.moderated_t
  se <- function(v) sd(v) / sqrt(length(v))
  round(c(power = mean(x), power_se = se(x), false = mean(y), false_se = se(y)), 3)
}
t(sapply(split(wide, wide$Scenario), paired))
#>              power power_se  false false_se
#> clean       -0.014    0.004  0.027    0.021
#> edge         0.053    0.030 -0.154    0.051
#> noisy_plate -0.020    0.007  0.014    0.015
```

Read plainly:

- **With an edge artifact, CHIME keeps false discoveries near the
  nominal 5% where the other two do not.** That is its main advantage,
  and it comes from the spatial safeguard: CHIME without it does no
  better than the t-test.
- **On clean screens and with one noisy plate, CHIME does not beat a
  moderated t-test.** It finds slightly fewer true hits. If you know
  your plates are clean,
  [`chime_score_quick()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score_quick.md)
  or limma is enough.
- **Plate weighting made no difference in the noisy-plate scenario.**
  With one plate per arm and three batches, a noisy plate’s residuals
  are shared out among the plates it is compared with, and it seldom
  stands out enough to be weighted down. The weights act when there are
  technical replicates, as in *When the safeguards act* in
  [`vignette("CGExplorer")`](https://zqzneptune.github.io/CGExplorer/articles/CGExplorer.md).

## Limitations

- **The evidence here is simulated**, with this package’s own generator.
  [`chime_simulate()`](https://zqzneptune.github.io/CGExplorer/reference/chime_simulate.md)
  draws the kinds of artifact that CHIME was built to handle, so the
  comparison shows that the parts work as intended. It does not show how
  often real plates look like that.
- **Three batches leave little to estimate variance from.** The default
  design, three batches with one plate per arm, has 2 residual degrees
  of freedom per strain. Technical replicate plates do not add any. The
  test then leans on the prior, that is, on strains having similar
  variances. Treat hits from such a screen as candidates for follow-up.
- **The low-df note has a narrow trigger.**
  [`chime_score()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score.md)
  adds a note when the residual degrees of freedom fall below 2. A
  design with 2 gets no note, though the caution above applies to it as
  well.
- **It does not test for a spatial pattern other than at the edge.** A
  smooth gradient along a plate’s diagonal can pass the diagnostic.
- **It cannot see what the instrument could not measure.** A strain
  reading near the top of the detector’s range cannot show that a
  treatment helped it.
  [`chime_detector_qc()`](https://zqzneptune.github.io/CGExplorer/reference/chime_detector_qc.md)
  reports that; the scoring cannot.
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
#> List of 27
#>  $ centering            : chr "mutant_median"
#>  $ weight_mode          : chr "gated_mad"
#>  $ gate_mad_ratio       : num 1.35
#>  $ shrink_tau           : num 0.15
#>  $ eb_trend             : logi FALSE
#>  $ robust_eb            : logi FALSE
#>  $ treat_lfc            : num 0
#>  $ vst                  : chr "glog"
#>  $ error_stratum        : chr "screen"
#>  $ collapse             : chr "weighted"
#>  $ shrink               : chr "eb_normal"
#>  $ spatial_mode         : chr "conditional_surface"
#>  $ spatial_surface      : chr "tps"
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

The default settings are those of the reference implementation that the
package’s tests compare it with. To try another configuration, name the
setting:

``` r
res_strict <- chime_score(ds, treat_lfc = 0.5)
sum(res_strict$scores$Hit)
#> [1] 10
```

Every run records the settings it used, and
[`chime_compare_results()`](https://zqzneptune.github.io/CGExplorer/reference/chime_compare_results.md)
shows what moved between two of them.

## Session information

``` r
sessionInfo()
#> R version 4.6.0 (2026-04-24)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 26.04.1 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/blas/libblas.so.3.12.1 
#> LAPACK: /usr/lib/x86_64-linux-gnu/lapack/liblapack.so.3.12.1;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=en_CA.UTF-8       LC_NUMERIC=C              
#>  [3] LC_TIME=en_CA.UTF-8        LC_COLLATE=en_CA.UTF-8    
#>  [5] LC_MONETARY=en_CA.UTF-8    LC_MESSAGES=en_CA.UTF-8   
#>  [7] LC_PAPER=en_CA.UTF-8       LC_NAME=C                 
#>  [9] LC_ADDRESS=C               LC_TELEPHONE=C            
#> [11] LC_MEASUREMENT=en_CA.UTF-8 LC_IDENTIFICATION=C       
#> 
#> time zone: America/Moncton
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] CGExplorer_0.5.0.9000 BiocStyle_2.40.0     
#> 
#> loaded via a namespace (and not attached):
#>  [1] sass_0.5.0          generics_0.1.4      tidyr_1.3.2        
#>  [4] lattice_0.23-1      digest_0.6.39       magrittr_2.0.5     
#>  [7] evaluate_1.0.5      grid_4.6.0          RColorBrewer_1.1-3 
#> [10] bookdown_0.48       fastmap_1.2.0       Matrix_1.7-8       
#> [13] jsonlite_2.0.0      limma_3.68.5        promises_1.5.0     
#> [16] BiocManager_1.30.27 mgcv_1.9-5          purrr_1.3.0        
#> [19] scales_1.4.0        textshaping_1.1.0   jquerylib_0.1.4    
#> [22] cli_3.6.6           shiny_1.16.1        rlang_1.3.0        
#> [25] splines_4.6.0       withr_3.0.3         cachem_1.1.0       
#> [28] yaml_2.3.12         otel_0.3.0          tools_4.6.0        
#> [31] dplyr_1.2.1         ggplot2_4.0.5       httpuv_1.6.17      
#> [34] vctrs_0.7.4         R6_2.6.1            mime_0.13          
#> [37] lifecycle_1.0.5     fs_2.1.0            htmlwidgets_1.6.4  
#> [40] ragg_1.6.0          pkgconfig_2.0.3     desc_1.4.3         
#> [43] pkgdown_2.2.1       pillar_1.11.1       bslib_0.12.0       
#> [46] later_1.4.8         gtable_0.3.6        glue_1.8.1         
#> [49] Rcpp_1.1.2          statmod_1.5.3       systemfonts_1.3.6  
#> [52] xfun_0.64           tibble_3.3.1        tidyselect_1.2.1   
#> [55] knitr_1.52          dichromat_2.0-1     farver_2.1.2       
#> [58] xtable_1.8-8        nlme_3.1-173        htmltools_0.5.9    
#> [61] rmarkdown_2.32      compiler_4.6.0      S7_1.0.1
```
