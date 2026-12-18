# Storage schema version of a warehouse object

Storage schema version of a warehouse object

## Usage

``` r
chime_storage_schema(x)
```

## Arguments

- x:

  A `Plate` or `Batch` object read from storage.

## Value

Integer: 2 for objects written by
[`chime_storage_plate()`](https://zqzneptune.github.io/CGExplorer/reference/chime_storage_plate.md)
or
[`chime_storage_batch()`](https://zqzneptune.github.io/CGExplorer/reference/chime_storage_batch.md),
1 for older objects.
