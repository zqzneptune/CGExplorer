# Judge each plate

A plate fails when its controls say the plate itself cannot be trusted:
every blank well grew, which means the medium was contaminated, or no
wild-type control grew, which means nothing on the plate grew for a
reason that has nothing to do with the strains.

## Usage

``` r
chime_plate_qc(ds, blank_growth = 0.05, min_growth = 0.02)
```

## Arguments

- ds:

  A
  [`chime_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_dataset.md).

- blank_growth, min_growth:

  Thresholds, as in
  [`chime_flag_wells()`](https://zqzneptune.github.io/CGExplorer/reference/chime_flag_wells.md).

## Value

A data frame with one row per plate: `Plate_ID`, `Batch_ID`, `Media`,
`Drug`, the number of wells of each control type and how many
misbehaved, `N_Flagged`, `QC_Passed` and `QC_Reason`.

## Details

Individual bad wells do not fail a plate; they are flagged instead, by
[`chime_flag_wells()`](https://zqzneptune.github.io/CGExplorer/reference/chime_flag_wells.md).
The verdict is deliberately this blunt: it is about whether the plate
can be read at all.

## See also

[`chime_apply_plate_qc()`](https://zqzneptune.github.io/CGExplorer/reference/chime_apply_plate_qc.md)
to put the verdicts on the dataset

## Examples

``` r
chime_plate_qc(chime_simulate(n_screens = 1, n_reads = 8, seed = 3))
#>                Plate_ID Batch_ID   Media      Drug N_Blank N_Blank_Grew
#> 1 Screen_1_Untreated_R1 Screen_1 MediumA Untreated      16            0
#> 2     Screen_1_DrugA_R1 Screen_1 MediumA     DrugA      16            0
#>   N_Control N_Control_Flat N_Flagged QC_Passed                  QC_Reason
#> 1        16              0         0      TRUE met the automated criteria
#> 2        16              0         0      TRUE met the automated criteria
```
