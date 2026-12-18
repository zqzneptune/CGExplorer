# Run the CGExplorer app

Opens the app in a browser. Open a dataset file (see
[`chime_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_dataset.md))
in the sidebar, or pass one here.

## Usage

``` r
run_cgexplorer_app(
  dataset = NULL,
  control_label = NULL,
  timezone = NULL,
  max_upload_mb = 2048,
  ...
)
```

## Arguments

- dataset:

  Optional dataset to open at start: a path to a dataset file or a
  [`chime_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_dataset.md)
  object.

- control_label, timezone:

  Optional package settings for this session (see
  [`chime_options()`](https://zqzneptune.github.io/CGExplorer/reference/chime_options.md)
  and
  [chime_conventions](https://zqzneptune.github.io/CGExplorer/reference/chime_conventions.md)).
  `NULL` keeps the current setting.

- max_upload_mb:

  Largest dataset file that can be uploaded through the browser (default
  2048 MB). Opening a local path has no limit.

- ...:

  Passed to
  [`shiny::shinyApp()`](https://rdrr.io/pkg/shiny/man/shinyApp.html)
  `options` (for example `launch.browser`, `port`).

## Value

A Shiny app object; printing it runs the app.

## Examples

``` r
if (interactive()) {
  run_cgexplorer_app(chime_example_dataset())
}
```
