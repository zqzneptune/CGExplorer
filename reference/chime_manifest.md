# Describe the plates of a run

A manifest is the bridge between the files a plate reader wrote and the
experiment they came from: one row per plate, saying where its readings
are and what the plate was.

## Usage

``` r
chime_manifest(..., file = NULL)
```

## Arguments

- ...:

  Columns, each as long as the number of plates, or a single data frame
  holding them.

- file:

  A tab-delimited `.txt` or `.tsv` file, a `.csv` file or an `.xlsx`
  file to read the manifest from, instead of `...`.

## Value

A validated manifest data frame, ready for
[`chime_ingest_plates()`](https://zqzneptune.github.io/CGExplorer/reference/chime_ingest_plates.md).

## Details

The file has one line per plate. As tab-delimited text, with the
required columns only:

    Plate_ID    Batch_ID    Media   Drug    Bio_Rep Growth_File Growth_Slot
    Ctrl_1  Rep1    MediumA Untreated   1   reads_rep1.txt  S1L1
    DrugA_1 Rep1    MediumA DrugA   1   reads_rep1.txt  S1L2

`Growth_File` is the plate reader's export and `Growth_Slot` the plate's
name inside it (see
[`chime_read_tecan()`](https://zqzneptune.github.io/CGExplorer/reference/chime_read_tecan.md)).

Required: `Plate_ID`, `Batch_ID`, `Media`, `Drug`, `Bio_Rep`,
`Growth_File` and `Growth_Slot`. Optional, and filled with `NA` when
absent: `Start_Date`, `Tech_Rep`, `Status_Flags`, `PostSwap_Slot`,
`Swap_Cycle`, `Stain_File` and `Stain_Slot`.

Every medium needs at least one plate whose `Drug` is the control label
(see
[`chime_options()`](https://zqzneptune.github.io/CGExplorer/reference/chime_options.md)),
because a treatment is only ever measured against an untreated plate of
the same medium; a manifest without one is accepted with a warning,
since the missing plates may be in another batch.

## See also

[`chime_read_layout()`](https://zqzneptune.github.io/CGExplorer/reference/chime_read_layout.md),
[`chime_ingest_plates()`](https://zqzneptune.github.io/CGExplorer/reference/chime_ingest_plates.md)

## Examples

``` r
# the manifest file that comes with the package
f <- system.file("extdata", "manifest.txt", package = "CGExplorer")
cat(readLines(f), sep = "\n")
#> Plate_ID Batch_ID    Start_Date  Media   Drug    Bio_Rep Tech_Rep    Growth_File Growth_Slot Stain_File  Stain_Slot
#> Ctrl_1   Rep1    2026-01-05  MediumA Untreated   1   1   reads_rep1.txt  S1L1    reads_rep1.txt  S1L1
#> DrugA_1  Rep1    2026-01-05  MediumA DrugA   1   1   reads_rep1.txt  S1L2    reads_rep1.txt  S1L2
#> Ctrl_2   Rep2    2026-01-12  MediumA Untreated   2   1   reads_rep2.txt  S1L1    reads_rep2.txt  S1L1
#> DrugA_2  Rep2    2026-01-12  MediumA DrugA   2   1   reads_rep2.txt  S1L2    reads_rep2.txt  S1L2
#> Ctrl_3   Rep3    2026-01-19  MediumA Untreated   3   1   reads_rep3.txt  S1L1    reads_rep3.txt  S1L1
#> DrugA_3  Rep3    2026-01-19  MediumA DrugA   3   1   reads_rep3.txt  S1L2    reads_rep3.txt  S1L2
chime_manifest(file = f)
#>   Plate_ID Batch_ID   Media      Drug Bio_Rep    Growth_File Growth_Slot
#> 1   Ctrl_1     Rep1 MediumA Untreated       1 reads_rep1.txt        S1L1
#> 2  DrugA_1     Rep1 MediumA     DrugA       1 reads_rep1.txt        S1L2
#> 3   Ctrl_2     Rep2 MediumA Untreated       2 reads_rep2.txt        S1L1
#> 4  DrugA_2     Rep2 MediumA     DrugA       2 reads_rep2.txt        S1L2
#> 5   Ctrl_3     Rep3 MediumA Untreated       3 reads_rep3.txt        S1L1
#> 6  DrugA_3     Rep3 MediumA     DrugA       3 reads_rep3.txt        S1L2
#>   Start_Date Tech_Rep Status_Flags PostSwap_Slot Swap_Cycle     Stain_File
#> 1 2026-01-05        1         <NA>          <NA>       <NA> reads_rep1.txt
#> 2 2026-01-05        1         <NA>          <NA>       <NA> reads_rep1.txt
#> 3 2026-01-12        1         <NA>          <NA>       <NA> reads_rep2.txt
#> 4 2026-01-12        1         <NA>          <NA>       <NA> reads_rep2.txt
#> 5 2026-01-19        1         <NA>          <NA>       <NA> reads_rep3.txt
#> 6 2026-01-19        1         <NA>          <NA>       <NA> reads_rep3.txt
#>   Stain_Slot
#> 1       S1L1
#> 2       S1L2
#> 3       S1L1
#> 4       S1L2
#> 5       S1L1
#> 6       S1L2

# or from columns
chime_manifest(Plate_ID = c("P1", "P2"), Batch_ID = "B1",
               Media = "MediumA", Drug = c("Untreated", "DrugA"), Bio_Rep = 1,
               Growth_File = "run1.txt", Growth_Slot = c("S1L1", "S1L2"))
#>   Plate_ID Batch_ID   Media      Drug Bio_Rep Growth_File Growth_Slot
#> 1       P1       B1 MediumA Untreated       1    run1.txt        S1L1
#> 2       P2       B1 MediumA     DrugA       1    run1.txt        S1L2
#>   Start_Date Tech_Rep Status_Flags PostSwap_Slot Swap_Cycle Stain_File
#> 1       <NA>       NA         <NA>          <NA>       <NA>       <NA>
#> 2       <NA>       NA         <NA>          <NA>       <NA>       <NA>
#>   Stain_Slot
#> 1       <NA>
#> 2       <NA>
```
