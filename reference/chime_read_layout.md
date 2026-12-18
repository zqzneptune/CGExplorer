# Read a plate layout

A layout says what is in each well: which strain, and whether the well
is a library member, a control or a blank. One layout describes every
plate that was filled from the same source plate. It can be an Excel
sheet drawn like the plate, or a list with one line per well.

## Usage

``` r
chime_read_layout(
  file,
  format = NULL,
  sheet = 1,
  types = NULL,
  inplate_controls = NULL
)
```

## Arguments

- file:

  An Excel file (`.xlsx`, `.xls`), a tab-delimited `.txt` or `.tsv`
  file, or a `.csv` file, in either shape described below.

- format:

  Plate format (6, 12, 24, 48, 96, 384 or 1536) the layout must fit.
  `NULL` (default) takes the smallest standard format that holds every
  well in the file.

- sheet:

  Sheet of an Excel file, by number or name.

- types:

  For a plate-shaped layout, the type of wells whose name does not say
  it, as a named vector: `c(MyMarker = "Reference")`.

- inplate_controls:

  Optional regular expression. Wells whose name matches it are marked
  `Is_Inplate_Control` (see
  [chime_conventions](https://zqzneptune.github.io/CGExplorer/reference/chime_conventions.md)).
  `NULL` (default) marks none; most screens have no such wells.

## Value

A data frame with `Well` (zero-padded), `Row`, `Col`, `Gene`, `Type` and
`Is_Inplate_Control`, with the plate format in the `"format"` attribute.

## Details

A layout with no blank well is accepted with a warning, because blank
correction then has nothing to subtract.

## Shape 1, the plate

Row letters down the side, column numbers across the top, and the name
of the strain in each cell:

          1      2     3     4
    A  Blank    WT  g001  g002
    B   g023  g024  g025  g026

The corner cell may hold anything, and empty rows or columns around the
plate do not matter. A sheet with no letters and numbers is accepted if
it is exactly 8 x 12, 16 x 24 or 32 x 48 cells. If a sheet holds several
plates, the first is read.

The well type comes from the name, in upper or lower case: `Blank...` is
`"Blank"`; `WT`, `Wild type` or `Control`, alone or followed by a
separator (`WT_2`), is `"WT_Control"`; `Empty` or an empty cell is
`"Empty"`; anything else is `"Mutant"`. Use `types` where that is wrong.
A number in brackets after a name, as in `g001 (87)`, is dropped.

## Shape 2, the list

Columns `Well`, `Gene` and `Type`, and optionally `Is_Inplate_Control`:

    Well    Gene    Type
    A01 Blank   Blank
    A02 WT  WT_Control
    A03 g001    Mutant

`Type` must be one of the well types in
[chime_conventions](https://zqzneptune.github.io/CGExplorer/reference/chime_conventions.md):
`"Mutant"`, `"WT_Control"`, `"Reference"`, `"Blank"` or `"Empty"`.

## See also

[`chime_manifest()`](https://zqzneptune.github.io/CGExplorer/reference/chime_manifest.md),
[`chime_ingest_plates()`](https://zqzneptune.github.io/CGExplorer/reference/chime_ingest_plates.md)

## Examples

``` r
# the Excel layout that comes with the package, drawn like the plate
f <- system.file("extdata", "layout.xlsx", package = "CGExplorer")
layout <- chime_read_layout(f)
head(layout)
#>   Well Row Col  Gene       Type Is_Inplate_Control
#> 1  A01   A   1 Blank      Blank              FALSE
#> 2  A02   A   2    WT WT_Control              FALSE
#> 3  A03   A   3  g001     Mutant              FALSE
#> 4  A04   A   4  g002     Mutant              FALSE
#> 5  A05   A   5  g003     Mutant              FALSE
#> 6  A06   A   6  g004     Mutant              FALSE
table(layout$Type)
#> 
#>      Blank      Empty     Mutant WT_Control 
#>         16         12        340         16 

# the same layout as a list, in a text file
f <- system.file("extdata", "layout.txt", package = "CGExplorer")
cat(readLines(f, n = 5), sep = "\n")
#> Well Gene    Type
#> A01  Blank   Blank
#> A02  WT  WT_Control
#> A03  g001    Mutant
#> A04  g002    Mutant
identical(chime_read_layout(f), layout)
#> [1] TRUE
```
