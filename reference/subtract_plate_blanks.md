# Subtract blanks at the plate level

Subtract blanks at the plate level

## Usage

``` r
subtract_plate_blanks(df, blank_threshold = 0.05)
```

## Arguments

- df:

  data.frame with Row, Column, Time_Hours, OD_Raw, Type, Is_Stained

- blank_threshold:

  numeric, threshold for bad blanks

## Value

list with corrected `data` and `removed_blanks`

## Examples

``` r
reads <- expand.grid(Column = c("01", "02", "03"), Time_Hours = 0:4,
                     stringsAsFactors = FALSE)
reads$Row <- "A"
reads$Type <- c("Blank", "WT_Control", "Mutant")
reads$Gene <- c("Blank", "WT", "g001")
reads$Is_Stained <- ifelse(reads$Time_Hours == 4, "Y", "N")
reads$OD_Raw <- 0.1 + ifelse(reads$Type == "Blank", 0, 0.1 * reads$Time_Hours)
res <- subtract_plate_blanks(reads)
res$data[c("Column", "Time_Hours", "OD_Raw", "OD_Corrected")]
#>    Column Time_Hours OD_Raw OD_Corrected
#> 1      01          0    0.1         0.01
#> 2      02          0    0.1         0.01
#> 3      03          0    0.1         0.01
#> 4      01          1    0.1         0.01
#> 5      02          1    0.2         0.10
#> 6      03          1    0.2         0.10
#> 7      01          2    0.1         0.01
#> 8      02          2    0.3         0.20
#> 9      03          2    0.3         0.20
#> 10     01          3    0.1         0.01
#> 11     02          3    0.4         0.30
#> 12     03          3    0.4         0.30
#> 13     01          4    0.1         0.01
#> 14     02          4    0.5         0.40
#> 15     03          4    0.5         0.40
res$all_blanks_contaminated
#> [1] FALSE
```
