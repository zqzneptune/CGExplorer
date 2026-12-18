# Deterministic UUID for a stored plate or batch

Deterministic UUID for a stored plate or batch

## Usage

``` r
chime_storage_uuid(...)
```

## Arguments

- ...:

  Identifiers, pasted together with `"/"` (e.g. batch ID and plate ID).

## Value

A UUID string (version 5, name-based), identical for identical input.

## Examples

``` r
chime_storage_uuid("2026-01-15_ScreenA", "2026-01-15_ScreenA_P01")
#> [1] "9c90e749-3dc8-5933-ae98-bcdd55a6ecc5"
```
