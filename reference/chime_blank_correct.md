# Blank-correct growth and stain reads and extract well endpoints

Subtracts the per-plate, per-cycle median of the clean `Blank` wells
from every growth read (floored at 0), subtracts the per-plate clean
blank median from the final stain read, and collapses each well to its
endpoints (`Growth_AUC`, `Growth_Max_OD`, `Growth_Delta_OD`,
`Biofilm_Stain_OD`, ...). Blank wells flagged `BLANK_CONTAM` by
contamination QC are left out of the blank medians.

## Usage

``` r
chime_blank_correct(kinetic_df, stain_df, phage_qc = NULL)
```

## Arguments

- kinetic_df, stain_df:

  Output of
  [`chime_ingest_plates()`](https://zqzneptune.github.io/CGExplorer/reference/chime_ingest_plates.md).

- phage_qc:

  Optional contamination QC bundle with a `well_table` holding
  `Plate_ID`, `Well` and `Phage_QC_Status`. `NULL` uses every blank
  well.

## Value

A list with `kinetic_df` (adds `Blank_Med_OD`, `OD_BlankSub`) and
`endpoint_df` (one row per plate and well).

## Details

In-plate untreated control wells (`Is_Inplate_Control == TRUE`, optional
and off by default) are never used as blanks.

## See also

[chime_conventions](https://zqzneptune.github.io/CGExplorer/reference/chime_conventions.md)

## Examples

``` r
dir <- system.file("extdata", package = "CGExplorer")
layout <- chime_read_layout(file.path(dir, "layout.xlsx"))
manifest <- chime_manifest(file = file.path(dir, "manifest.txt"))
raw <- chime_ingest_plates(manifest[1:2, ], layout, raw_dir = dir)
corrected <- chime_blank_correct(raw$kinetic_df, raw$stain_df)
head(corrected$endpoint_df[c("Plate_ID", "Well", "Gene", "Growth_AUC", "Biofilm_Stain_OD")])
#> # A tibble: 6 × 5
#>   Plate_ID Well  Gene  Growth_AUC Biofilm_Stain_OD
#>   <chr>    <chr> <chr>      <dbl>            <dbl>
#> 1 DrugA_1  A01   Blank     0.0370          0.00200
#> 2 DrugA_1  A02   WT        8.21            1.12   
#> 3 DrugA_1  A03   g001      1.05            0.551  
#> 4 DrugA_1  A04   g002      8.53            1.60   
#> 5 DrugA_1  A05   g003      6.31            1.55   
#> 6 DrugA_1  A06   g004      6.06            1.02   
```
