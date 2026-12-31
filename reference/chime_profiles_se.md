# Strain profiles of a result as a SummarizedExperiment

The values a scoring result was fitted to, with strains in rows and
plates in columns. Use it to hand the normalised screen to other
Bioconductor packages: clustering, heatmaps, or a design of your own in
limma.

## Usage

``` r
chime_profiles_se(result)
```

## Arguments

- result:

  A result from
  [`chime_score()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score.md),
  [`chime_score_quick()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score_quick.md)
  or
  [`chime_score_zscore()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score_zscore.md).

## Value

A
[SummarizedExperiment](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html).
Its first assay is the normalised value (`Norm`, relative to the plate's
library median, or `Z` for plate z-scores); a CHIME result also has
`Raw_Log2`, the value before centring. `rowData` holds the strain,
`colData` the plate, batch, medium, treatment and role (`"control"` or
`"treated"`), and `metadata` the `scores` and `settings` of the run. A
strain missing from a plate is `NA`.

## Details

When
[`chime_score()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score.md)
averaged technical replicate plates before fitting, a column is one
batch and treatment (`"Screen_1|DrugA"`) and not one physical plate,
because that is the unit the model saw.

## See also

[`chime_to_se()`](https://zqzneptune.github.io/CGExplorer/reference/chime_to_se.md)
for the well endpoints

## Examples

``` r
res <- chime_score(chime_simulate(n_screens = 3, n_reads = 10, seed = 1))
se <- chime_profiles_se(res)
se
#> class: SummarizedExperiment 
#> dim: 352 6 
#> metadata(2): scores settings
#> assays(2): Norm Raw_Log2
#> rownames(352): g001 g002 ... g351 g352
#> rowData names(1): Gene
#> colnames(6): Screen_1_Untreated_R1 Screen_1_DrugA_R1 ...
#>   Screen_3_Untreated_R1 Screen_3_DrugA_R1
#> colData names(6): Plate_ID Batch_ID ... Bio_Rep Role
SummarizedExperiment::colData(se)[c("Batch_ID", "Drug", "Role")]
#> DataFrame with 6 rows and 3 columns
#>                          Batch_ID        Drug        Role
#>                       <character> <character> <character>
#> Screen_1_Untreated_R1    Screen_1   Untreated     control
#> Screen_1_DrugA_R1        Screen_1       DrugA     treated
#> Screen_2_Untreated_R1    Screen_2   Untreated     control
#> Screen_2_DrugA_R1        Screen_2       DrugA     treated
#> Screen_3_Untreated_R1    Screen_3   Untreated     control
#> Screen_3_DrugA_R1        Screen_3       DrugA     treated
```
