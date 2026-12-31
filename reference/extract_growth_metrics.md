# Extract growth metrics

Extract growth metrics

## Usage

``` r
extract_growth_metrics(df, growth_threshold = 0.02)
```

## Arguments

- df:

  data.frame corrected

- growth_threshold:

  numeric, threshold for valid growth

## Value

data.frame of metrics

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
extract_growth_metrics(corrected)[c("Gene", "Growth_Max_OD", "Growth_AUC")]
#> # A tibble: 3 × 3
#>   Gene  Growth_Max_OD Growth_AUC
#>   <chr>         <dbl>      <dbl>
#> 1 Blank          0.01      0.03 
#> 2 WT             0.3       0.455
#> 3 g001           0.3       0.455
```
