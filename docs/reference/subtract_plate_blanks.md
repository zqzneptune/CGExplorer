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
