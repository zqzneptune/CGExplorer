# Flag wells that cannot be believed

Looks at every well's growth and reports the ones whose behaviour
contradicts what the well is supposed to be: a blank that grew, a
wild-type control that did not, a library well with no growth at all.

## Usage

``` r
chime_flag_wells(
  ds,
  blank_growth = 0.05,
  min_growth = 0.02,
  max_od = NULL,
  flag_library = TRUE
)
```

## Arguments

- ds:

  A
  [`chime_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_dataset.md).

- blank_growth:

  A blank well that gains more than this much OD is flagged as
  contaminated (default 0.05).

- min_growth:

  A control or library well that gains less than this much OD is flagged
  as not growing (default 0.02).

- max_od:

  A well whose highest raw reading is at least this is flagged as off
  the top of the detector's range. `NULL` (default) does not check.

- flag_library:

  Flag library wells that did not grow (default `TRUE`). A mutant that
  cannot grow in a medium is a result, not a fault, so turn this off
  when the screen is about such strains.

## Value

A data frame with `Plate_ID`, `Well`, `Gene`, `Type`, `Growth_Delta_OD`,
`Growth_Max_OD_Raw` and `QC_Flag`, one row per well. Wells that pass are
flagged `"OK"`.

## Details

Flagging does not delete anything. The flags travel with the dataset,
the scoring verbs leave flagged wells out by default, and
[`plot_chime_plate_map()`](https://zqzneptune.github.io/CGExplorer/reference/plot_chime_plate_map.md)
marks them, so a decision made here stays visible and can be undone.

## See also

[`chime_apply_flags()`](https://zqzneptune.github.io/CGExplorer/reference/chime_apply_flags.md)
to put the flags on the dataset,
[`chime_plate_qc()`](https://zqzneptune.github.io/CGExplorer/reference/chime_plate_qc.md)
for the plate's verdict

## Examples

``` r
ds <- chime_simulate(n_screens = 1, n_reads = 10, seed = 3,
                     artifacts = chime_artifacts(blank_contamination = 0.4))
fl <- chime_flag_wells(ds)
table(fl$QC_Flag)
#> 
#> Blank well grew       No growth              OK 
#>              13              50             705 
```
