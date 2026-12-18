# Build a storage `Batch` (schema 2)

Build a storage `Batch` (schema 2)

## Usage

``` r
chime_storage_batch(batch_id, plates, created_at)
```

## Arguments

- batch_id:

  Warehouse batch identifier. The UUID is derived from it.

- plates:

  List of `Plate` objects from
  [`chime_storage_plate()`](https://zqzneptune.github.io/CGExplorer/reference/chime_storage_plate.md),
  in batch order.

- created_at:

  POSIXct: when the batch was run (e.g. its first read). Required, so
  that a rebuild reproduces the file exactly.

## Value

A valid `Batch` object.
