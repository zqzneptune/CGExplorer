# Plate artifacts for a simulated screen

The systematic problems a real plate reader run has, as a set of
parameters. Every one is off at zero, so `chime_artifacts()` with no
arguments gives clean plates, and each can be raised on its own to see
what it does to a method.

## Usage

``` r
chime_artifacts(
  edge = 0,
  evaporation_plates = 0,
  gradient = 0,
  gradient_plates = 0,
  outlier_fraction = 0,
  outlier_size = 2,
  blank_contamination = 0,
  detector_max = Inf,
  noise_plates = 0
)
```

## Arguments

- edge:

  Growth lost by wells on the outer ring, in log2 units (evaporation and
  faster cooling at the plate's edge). Applied to every plate.

- evaporation_plates:

  Number of plates that additionally suffer heavy evaporation: their
  edge loss is tripled and their wells get extra noise.

- gradient:

  Amplitude, in log2 units, of a smooth corner-to-corner gradient across
  a plate (uneven incubation). Applied to `gradient_plates` plates.

- gradient_plates:

  Number of plates that carry a gradient.

- outlier_fraction:

  Fraction of wells that are single-well outliers (a bubble, a pipetting
  miss, a scratch), shifted by `outlier_size`.

- outlier_size:

  Size of a single-well outlier, in log2 units; the direction is random.

- blank_contamination:

  Fraction of blank wells that grow anyway. They are marked in the
  dataset's QC flags, as a lab's QC would mark them.

- detector_max:

  Highest OD the reader can report; readings are capped there. `Inf`
  means no ceiling.

- noise_plates:

  Number of plates whose well-level noise is doubled (a degraded run
  that plate weighting should notice).

## Value

A list of artifact settings, for the `artifacts` argument of
[`chime_simulate()`](https://zqzneptune.github.io/CGExplorer/reference/chime_simulate.md).

## See also

[`chime_simulate()`](https://zqzneptune.github.io/CGExplorer/reference/chime_simulate.md)

## Examples

``` r
chime_artifacts()                        # clean plates
#> <chime_artifacts> clean plates
chime_artifacts(edge = 0.3, gradient = 0.4, gradient_plates = 2)
#> <chime_artifacts> 
#>   edge                 0.3
#>   gradient             0.4
#>   gradient_plates      2
```
