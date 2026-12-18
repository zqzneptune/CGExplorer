# Detector-range diagnostic

Reports whether a strain's readings sit in the range where a treatment
effect can be measured at all. A strain that already reads near the top
of the detector's range cannot show that a treatment made it grow more,
and a strain that barely reads cannot show that one made it grow less;
in both cases the contrast is compressed by the instrument rather than
by biology.

## Usage

``` r
chime_detector_qc(
  data,
  value_col,
  read_col = value_col,
  strain_col = "Gene",
  plate_col = "Plate",
  screen_col = "Screen",
  drug_col = "Drug",
  untreated = chime_options()$control_label,
  ceiling_od = 3,
  floor_od = 0.1,
  window = 41L
)
```

## Arguments

- data:

  A long data frame, one row per well.

- value_col:

  Column driving the treatment contrast.

- read_col:

  Column holding the raw reading checked against the detector's range;
  defaults to `value_col`.

- strain_col, plate_col, screen_col, drug_col:

  Column names.

- untreated:

  Label of the untreated plates.

- ceiling_od, floor_od:

  Top and bottom of the range worth believing.

- window:

  Number of strains in the running median.

## Value

A list of three data frames: `strain` (one row per treatment and
strain), `dependence` (how strongly the contrast tracks the untreated
reading, in sample and out of fold) and `plate`.

## Details

This changes no score, p-value or ranking. It answers a question the
scoring cannot: whether a flat result means no effect or no room to see
one.

The baseline-matched contrast subtracts a running median of the contrast
taken over strains of similar untreated reading, measured in the *other*
screens, so the correction cannot use the same wells it corrects.

## Examples

``` r
ds <- chime_simulate(n_screens = 2, n_reads = 8, seed = 5)
e <- chime_endpoints(ds)
e <- e[e$Type == "Mutant", ]
qc <- chime_detector_qc(e, value_col = "Growth_AUC", read_col = "Growth_Max_OD_Raw",
                        plate_col = "Plate_ID", screen_col = "Batch_ID",
                        untreated = chime_options()$control_label, ceiling_od = 1.2)
table(qc$strain$Diagnostic_Status)
#> 
#>             Linear_range Low_baseline_floor_watch 
#>                      350                        2 
```
