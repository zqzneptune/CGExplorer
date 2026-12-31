# Extract biofilm metrics

Extract biofilm metrics

## Usage

``` r
extract_biofilm_metrics(df)
```

## Arguments

- df:

  data.frame corrected

## Value

data.frame of biofilm metrics

## Examples

``` r
reads <- expand.grid(Column = c("01", "02", "03"), Time_Hours = 0:4,
                     stringsAsFactors = FALSE)
reads$Row <- "A"
reads$Type <- c("Blank", "WT_Control", "Mutant")
reads$Gene <- c("Blank", "WT", "g001")
reads$Is_Stained <- ifelse(reads$Time_Hours == 4, "Y", "N")
reads$OD_Raw <- 0.1 + ifelse(reads$Type == "Blank", 0, 0.1 * reads$Time_Hours)
corrected <- subtract_plate_blanks(reads)$data
extract_biofilm_metrics(corrected)[c("Gene", "Biofilm_Stain_OD")]
#> # A tibble: 3 × 2
#>   Gene  Biofilm_Stain_OD
#>   <chr>            <dbl>
#> 1 Blank             0.01
#> 2 WT                0.4 
#> 3 g001              0.4 
```
