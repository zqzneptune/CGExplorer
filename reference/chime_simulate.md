# Simulate a chemogenomic screen

Generates a complete screen from parameters: a strain library grown with
and without treatment, over several biological screens, read over time,
and optionally stained for biofilm. The result is an ordinary
[`chime_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_dataset.md),
so it goes through every function of the package the way measured data
does, and it carries the effects that were put in, which
[`chime_truth()`](https://zqzneptune.github.io/CGExplorer/reference/chime_truth.md)
returns.

## Usage

``` r
chime_simulate(
  n_strains = NULL,
  n_screens = 3,
  treatments = "DrugA",
  n_replicates = 1,
  media = "MediumA",
  format = 384,
  n_blank = NULL,
  n_wt = NULL,
  hit_fraction = 0.08,
  effect_range = c(0.3, 1.5),
  biofilm_hit_fraction = 0.05,
  treatment_shift = -0.25,
  fitness_sd = 0.25,
  slow_fraction = 0.15,
  slow_effect = c(0.8, 3),
  screen_sd = 0.12,
  well_sd = 0.1,
  base_od = 0.6,
  stain_level = 1.3,
  n_reads = 25,
  interval_hr = 1,
  max_od = 1.6,
  stain = TRUE,
  biofilm_growth_slope = 0.4,
  artifacts = chime_artifacts(),
  control_label = chime_options()$control_label,
  gene_prefix = "g",
  seed = NULL,
  name = "simulated"
)
```

## Arguments

- n_strains:

  Number of library strains. `NULL` (default) fills the plate.

- n_screens:

  Number of biological screens (batches). Each screen has its own
  strain-by-screen variation, which is what makes a screen a replicate
  rather than a copy.

- treatments:

  Treatment labels, one plate set each. The untreated control plates are
  added automatically, labelled `control_label`.

- n_replicates:

  Technical replicate plates per screen and treatment.

- media:

  Medium label.

- format:

  Plate format: 96, 384 or 1536 wells.

- n_blank, n_wt:

  Number of blank and wild-type control wells per plate.

- hit_fraction:

  Fraction of strains that respond to a treatment (their growth changes
  beyond the library-wide shift). A poor grower can be a hit too;
  growing badly is not by itself a response.

- effect_range:

  Smallest and largest absolute strain effect, in log2 units; each hit
  draws uniformly from this range, with a random sign.

- biofilm_hit_fraction:

  Fraction of strains whose **biofilm** changes under treatment,
  independently of their growth. These are what biofilm decoupling is
  meant to find.

- treatment_shift:

  Library-wide growth change under treatment, in log2 units (a treatment
  usually slows everything down a little). Scoring is relative to the
  library, so this shift should not become hits.

- fitness_sd:

  Spread of the library, in log2 units: how much ordinary strains differ
  from each other in how well they grow.

- slow_fraction:

  Fraction of strains that grow poorly in this medium (auxotrophs and
  the like). A real library has a long tail of them, and they are not
  hits: they grow just as poorly without the treatment.

- slow_effect:

  Smallest and largest handicap of a poor grower, in log2 units.

- screen_sd, well_sd:

  Standard deviation, in log2 units, of the strain-by-screen variation
  and of the well-to-well variation.

- base_od:

  The OD a typical well of the library reaches.

- stain_level:

  The stain reading of a typical well.

- n_reads, interval_hr:

  Number of growth reads and the hours between them.

- max_od:

  The OD a well's growth saturates towards, as a culture does when the
  medium runs out. Wells well below it are unaffected; higher ones bend
  over smoothly and approach it. It bounds the artifacts too, so a well
  with a problem flattens out instead of reporting an impossible OD.

- stain:

  If `TRUE` (default), a final biofilm stain read is taken.

- biofilm_growth_slope:

  How strongly biofilm follows growth within a plate (log2 stain per
  log2 growth). This coupling is what growth-adjusted biofilm removes;
  set it to 0 for independent biofilm.

- artifacts:

  Plate artifacts, from
  [`chime_artifacts()`](https://zqzneptune.github.io/CGExplorer/reference/chime_artifacts.md).

- control_label:

  Label for the untreated control plates.

- gene_prefix:

  Prefix for the made-up strain names (`"g001"`, ...).

- seed:

  Random seed. `NULL` leaves the stream alone; a number makes the
  dataset reproducible.

- name:

  Name of the dataset.

## Value

A
[`chime_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_dataset.md)
whose `meta$truth` holds the effects used; see
[`chime_truth()`](https://zqzneptune.github.io/CGExplorer/reference/chime_truth.md).

## Details

Use it to try the package out, to see what an artifact does to a result,
and to check a scoring method against a known answer.

Each well's growth is a logistic curve. Its capacity is built on the
log2 scale from the strain's own fitness, its variation in that screen,
the library-wide treatment shift, the strain's response to the
treatment, and well noise; artifacts are added on the same scale, and
the result saturates towards `max_od`. Blank wells hold medium only. The
biofilm stain follows the well's growth with slope
`biofilm_growth_slope`, plus any biofilm-specific response.

Nothing here is taken from measured data: the generator is parametric
throughout, and the strain, medium and treatment names are invented.

## See also

[`chime_truth()`](https://zqzneptune.github.io/CGExplorer/reference/chime_truth.md),
[`chime_artifacts()`](https://zqzneptune.github.io/CGExplorer/reference/chime_artifacts.md),
[`chime_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_dataset.md)

## Examples

``` r
ds <- chime_simulate(format = 96, n_screens = 2, n_reads = 12, seed = 1)
ds
#> <chime_dataset> simulated: 4 plates in 2 batches, 4,608 growth reads
#>   media:     MediumA (4)
#>   treatments: DrugA (2), Untreated (2) 
#>   with growth reads: 4; with stain read: 4; failed plate QC: 0; flagged wells: 0
#>   untreated label (control_label): "Untreated" on 2 plates
head(chime_truth(ds))
#>   Gene   Media  Drug True_Growth_Log2 True_Biofilm_Log2 Is_Hit_Growth
#> 1 g001 MediumA DrugA                0                 0         FALSE
#> 2 g002 MediumA DrugA                0                 0         FALSE
#> 3 g003 MediumA DrugA                0                 0         FALSE
#> 4 g004 MediumA DrugA                0                 0         FALSE
#> 5 g005 MediumA DrugA                0                 0         FALSE
#> 6 g006 MediumA DrugA                0                 0         FALSE
#>   Is_Hit_Biofilm Is_Slow_Grower
#> 1          FALSE          FALSE
#> 2          FALSE          FALSE
#> 3          FALSE          FALSE
#> 4          FALSE          FALSE
#> 5          FALSE          FALSE
#> 6          FALSE          FALSE

# the same screen on plates with a bad edge and a corner gradient
dirty <- chime_simulate(format = 96, n_screens = 2, n_reads = 12, seed = 1,
                        artifacts = chime_artifacts(edge = 0.4, gradient = 0.5,
                                                    gradient_plates = 2))
```
