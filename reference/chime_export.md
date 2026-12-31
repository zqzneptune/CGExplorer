# Write a result to files

Writes what a scoring run produced, as plain files a colleague can open
without R: the scores, the hits, the plates used, the settings the run
used and its notes.

## Usage

``` r
chime_export(result, dir, prefix = NULL, formats = c("csv", "rds"))
```

## Arguments

- result:

  A result from
  [`chime_score()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score.md),
  [`chime_score_quick()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score_quick.md)
  or
  [`chime_score_zscore()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score_zscore.md).

- dir:

  Directory to write into; created if it is not there.

- prefix:

  Start of every file name. Defaults to the method and the endpoint.

- formats:

  Which files to write: any of `"csv"` and `"rds"`.

## Value

The paths written, invisibly.

## Details

`settings.txt` records the engine's settings, the package version and
when the run happened, so a result found later can be traced back to the
run that made it.
[`chime_result_code()`](https://zqzneptune.github.io/CGExplorer/reference/chime_result_code.md)
turns the same settings back into the R code that reproduces it.

## See also

[`chime_result_code()`](https://zqzneptune.github.io/CGExplorer/reference/chime_result_code.md),
[`chime_compare_results()`](https://zqzneptune.github.io/CGExplorer/reference/chime_compare_results.md)

## Examples

``` r
res <- chime_score_quick(chime_example_dataset())
chime_export(res, tempfile("run"))
```
