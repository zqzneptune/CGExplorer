# Read a Tecan 384-well absorbance export

Parses every `Plate:` block of a Tecan plain-text export into long
format. Cycles are numbered per plate slot in file order, so appended
staining reads get the highest cycle numbers of their slot.

## Usage

``` r
chime_read_tecan(path)
```

## Arguments

- path:

  Path to the Tecan `.txt` export.

## Value

A data.frame with columns `Slot`, `Cycle`, `DateTime` (POSIXct, UTC),
`Well` (e.g. `"A01"`), `Row`, `Col` and `OD`: one row per well and read.

## Details

The export is plain text. Every read of every plate is one block: a
title line, a header with the plate's slot and the clock time, and the
plate as 16 lines of 24 tab-separated ODs, row A first (shortened here):

    Results of Photometric1

        Plate: S1L1; Date: 2026/01/05; Time: 09:00:00 - Wavelength: 594

        0.107   0.100   0.117   ...
        0.106   0.103   0.101   ...
        ...

## Examples

``` r
f <- system.file("extdata", "reads_rep1.txt", package = "CGExplorer")
substr(readLines(f, n = 8), 1, 60)
#> [1] "Results of Photometric1"                                               
#> [2] ""                                                                      
#> [3] "\tPlate: S1L1; Date: 2026/01/05; Time: 09:00:00 - Wavelength:"         
#> [4] ""                                                                      
#> [5] "\t0.104\t0.119\t0.097\t0.106\t0.107\t0.109\t0.103\t0.105\t0.110\t0.104"
#> [6] "\t0.118\t0.123\t0.100\t0.111\t0.115\t0.103\t0.127\t0.110\t0.118\t0.116"
#> [7] "\t0.103\t0.104\t0.112\t0.104\t0.116\t0.101\t0.099\t0.115\t0.115\t0.124"
#> [8] "\t0.103\t0.108\t0.108\t0.120\t0.111\t0.107\t0.109\t0.116\t0.107\t0.118"
od <- chime_read_tecan(f)
head(od)
#>   Slot Cycle            DateTime Well Row Col    OD
#> 1 S1L1     1 2026-01-05 09:00:00  A01   A   1 0.104
#> 2 S1L1     1 2026-01-05 09:00:00  A02   A   2 0.119
#> 3 S1L1     1 2026-01-05 09:00:00  A03   A   3 0.097
#> 4 S1L1     1 2026-01-05 09:00:00  A04   A   4 0.106
#> 5 S1L1     1 2026-01-05 09:00:00  A05   A   5 0.107
#> 6 S1L1     1 2026-01-05 09:00:00  A06   A   6 0.109
table(od$Slot, od$Cycle)[, 1:4]
#>       
#>          1   2   3   4
#>   S1L1 384 384 384 384
#>   S1L2 384 384 384 384
```
