# Compute relative biofilm

Compute relative biofilm

## Usage

``` r
compute_relative_biofilm(growth_m, biofilm_m)
```

## Arguments

- growth_m:

  data.frame growth metrics

- biofilm_m:

  data.frame biofilm metrics

## Value

data.frame joined and scored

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
rel <- compute_relative_biofilm(extract_growth_metrics(corrected),
                                extract_biofilm_metrics(corrected))
rel[c("Gene", "Growth_Endpoint_OD", "Biofilm_Score_RB")]
#> # A tibble: 3 × 3
#>   Gene  Growth_Endpoint_OD Biofilm_Score_RB
#>   <chr>              <dbl>            <dbl>
#> 1 Blank               0.01             1   
#> 2 WT                  0.3              1.33
#> 3 g001                0.3              1.33
```
