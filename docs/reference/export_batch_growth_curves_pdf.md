# Export per-strain growth curves for a batch to a multi-page PDF

Writes one page per strain (WT/control strains first, then mutants
alphabetically). Each page has one facet per plate in the batch and one
line per well, coloured by well ID.

## Usage

``` r
export_batch_growth_curves_pdf(
  registry,
  batch_name,
  file,
  mode = c("raw", "corrected"),
  strains = NULL,
  progress = NULL
)
```

## Arguments

- registry:

  PlateRegistry

- batch_name:

  character. Name of a batch in `registry@batches`.

- file:

  character. Output PDF path.

- mode:

  "raw" (raw OD values from the growth assay, as read) or "corrected"
  (OD_Raw minus the plate blank median at each timepoint, with no floor
  or clipping). Values are never normalized or rescaled; all wells,
  including blanks, are plotted in both modes. Staining reads are
  excluded.

- strains:

  optional character vector restricting which strains are drawn.

- progress:

  optional function(i, n, strain) called after each page.

## Value

Invisibly, the number of pages written.
