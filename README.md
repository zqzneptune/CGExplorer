# CGExplorer: chemogenomic screening data, from plate reader to scores

**CGExplorer** is an R package and Shiny application for preprocessing, quality control and visualisation of chemogenomic plate-reader screens: libraries of bacterial strains grown in 96- or 384-well plates, with and without treatments, read over time on a Tecan reader, optionally followed by a biofilm stain.

Everything the app does is also available as documented R functions, so analyses can be scripted. CHIME, the scoring method, is being integrated and will replace the earlier scoring.

---

## Key features

- **Tecan ingest** (`chime_read_tecan()`, `chime_ingest_plates()`): parse exports, stitch plates that moved slot mid-run, split growth from staining reads, take the final stain read.
- **Blank correction and endpoints** (`chime_blank_correct()`): per-plate, per-read blank medians (contaminated blanks excluded), growth AUC, maximum and endpoint OD, stain OD.
- **Data-warehouse storage** (`chime_storage_plate()`, `chime_storage_batch()`, `chime_read_warehouse()`): a reproducible `.rds` format for plates and batches, with integrity checks and a reader that returns analysis-ready tables.
- **S4 data structures**: `Plate`, `Batch` and `PlateRegistry`, a persistent local registry of plates.
- **Plate QC and growth curves**: blank and wild-type checks, plate maps, multi-page growth-curve PDFs.
- **Shiny app** (`run_cgexplorer_app()`): upload, QC, batch building and visualisation.

---

## Installation

```r
if (!requireNamespace("pak", quietly = TRUE)) install.packages("pak")
pak::pak("zqzneptune/CGExplorer")
```

---

## Quick start

```r
library(CGExplorer)

# From raw Tecan exports and a plate manifest
ing <- chime_ingest_plates(manifest, layout, raw_dir = "raw")
bc  <- chime_blank_correct(ing$kinetic_df, ing$stain_df)
head(bc$endpoint_df)

# Or from a data warehouse of stored plates
wh <- chime_read_warehouse("path/to/warehouse")
bc <- chime_blank_correct(wh$kinetic_df, wh$stain_df)

# The interactive app
run_cgexplorer_app()
```

---

## Conventions and settings

CGExplorer uses one set of conventions everywhere, in the console and in the app. The full reference is the help page `?chime_conventions`; the essentials are:

| What | Convention |
|---|---|
| **Untreated control plates** | Plates whose treatment equals the `control_label` setting (default `"Untreated"`). All other treatment labels are free text. A missing treatment is "Unspecified", never assumed untreated. |
| **Well types** (`Type` in a layout) | `Blank` (medium only; used for blank correction), `WT_Control` (wild type), `Mutant` (library strain), `Reference` (reference strain: neither wild type nor scored), `Empty`. |
| **In-plate untreated wells** | Optional and off by default. Mark them with a logical `Is_Inplate_Control` column only if your layout has them; most screens do not. |
| **Wells** | `Well` is zero-padded (`"A01"`), `Well_ID` is not (`"A1"`). 96- and 384-well plates. |
| **Time** | The reader's clock time. The `timezone` setting (default `"UTC"`, meaning "zone not recorded") only labels absolute times; all analysis uses hours since each plate's first read. |
| **Stored plates** | Storage schema 2, written with `chime_storage_plate()` / `chime_storage_batch()`: reproducible IDs, read times in the plate's time zone, QC stored with the plate. |

There are two settings, shared by every function and the app:

```r
chime_options()                              # see current settings
chime_options(control_label = "Vehicle")     # your label for untreated plates
chime_options(timezone = "Europe/Berlin")    # your reader's time zone (optional)
run_cgexplorer_app(control_label = "Vehicle")  # same, for an app session
```

Settings last for the R session; put the `chime_options()` call in your `.Rprofile` to keep them. See `?chime_options`.

---

## License

Distributed under the MIT License. Copyright (c) 2026 QINGZHOU ZHANG.
