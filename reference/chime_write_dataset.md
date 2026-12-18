# Save and open a CHIME dataset file

Save and open a CHIME dataset file

## Usage

``` r
chime_write_dataset(ds, file)

chime_read_dataset(file)
```

## Arguments

- ds:

  A
  [`chime_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_dataset.md).

- file:

  Path of the `.rds` file.

## Value

`chime_write_dataset()` returns `file` invisibly; `chime_read_dataset()`
returns the dataset.

## Examples

``` r
f <- tempfile(fileext = ".rds")
chime_write_dataset(chime_example_dataset(), f)
chime_read_dataset(f)
```
