# A small synthetic dataset

Four 96-well plates of one medium (two untreated, two treated with
`"DrugA"`) with eight blanks, eight wild-type wells and 80 library
strains, two of which (`g01`, `g02`) grow poorly under the treatment.
All names are made up.

## Usage

``` r
chime_example_dataset(seed = 1)
```

## Arguments

- seed:

  Random seed.

## Value

A
[`chime_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_dataset.md).

## Details

This is a **fixture**: small, fast and always the same, with two strains
whose names are known in advance, which is what examples and tests need.
For a screen that behaves like a real one, with several screens, plate
artifacts and a ground truth to score a method against, use
[`chime_simulate()`](https://zqzneptune.github.io/CGExplorer/reference/chime_simulate.md).

## See also

[`chime_simulate()`](https://zqzneptune.github.io/CGExplorer/reference/chime_simulate.md)

## Examples

``` r
chime_example_dataset()
#> <chime_dataset> example: 4 plates in 2 batches, 9,600 growth reads
#>   media:     MediumA (4)
#>   treatments: DrugA (2), Untreated (2) 
#>   with growth reads: 4; with stain read: 4; failed plate QC: 0; flagged wells: 1
#>   untreated label (control_label): "Untreated" on 2 plates
```
