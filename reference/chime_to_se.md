# Well endpoints as a SummarizedExperiment

`chime_to_se()` turns the well endpoints of a dataset into a
[SummarizedExperiment](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html),
with wells in rows and plates in columns. `chime_from_se()` goes the
other way: it takes endpoints computed anywhere and gives a dataset that
the scoring functions accept.

## Usage

``` r
chime_to_se(ds, plates = NULL)

chime_from_se(
  se,
  endpoints = NULL,
  gene = "Gene",
  type = "Type",
  media = "Media",
  drug = "Drug",
  batch = "Batch_ID",
  replicate = "Bio_Rep",
  name = NULL
)
```

## Arguments

- ds:

  A
  [`chime_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_dataset.md).

- plates:

  Plate IDs or a
  [chime_selection](https://zqzneptune.github.io/CGExplorer/reference/chime_select.md);
  `NULL` for every plate. Plates without growth reads have no endpoints
  and are left out.

- se:

  A `SummarizedExperiment` with wells in rows and plates in columns. Row
  names (or a `Well` column in `rowData`) are well names such as
  `"A01"`; column names are plate IDs.

- endpoints:

  Which assays to use, as a vector named by the package's endpoint
  names: `c(Growth_AUC = "auc")`. `NULL` takes every assay that already
  carries an endpoint name (see
  [chime_conventions](https://zqzneptune.github.io/CGExplorer/reference/chime_conventions.md)).

- gene, type:

  Columns of `rowData` with the strain and the well type.

- media, drug, batch, replicate:

  Columns of `colData` with the medium, the treatment, the batch and the
  biological replicate number.

- name:

  Name of the dataset; taken from the object when `NULL`.

## Value

`chime_to_se()` returns a `SummarizedExperiment`; `chime_from_se()`
returns a
[`chime_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_dataset.md).

## Details

The object holds:

|  |  |
|----|----|
| Part | Content |
| `assays` | one numeric matrix per endpoint (`Growth_AUC`, `Growth_Max_OD`, ...), and `QC_Flag`, a character matrix of well flags (`"OK"` when not flagged) |
| `rowData` | the layout: `Well`, `Row`, `Col`, `Gene`, `Type`, `Is_Inplate_Control` |
| `colData` | the plate table: `Plate_ID`, `Batch_ID`, `Media`, `Drug`, `Bio_Rep`, plate QC, ... |

A row is a well position, so every plate must have the same strain in
the same well. Plates with different layouts are refused with an error
that names them; convert each layout on its own.

**What is not in the object.** Growth reads are three-way data (well by
plate by time), and plates differ in how many reads they have and when.
They stay in the
[`chime_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_dataset.md),
which is the reason that class exists. A dataset made by
`chime_from_se()` therefore has endpoints but no reads: it can be
scored, flagged and mapped, but has no growth curves to draw.

[`chime_score()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score.md),
[`chime_score_quick()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score_quick.md)
and
[`chime_score_zscore()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score_zscore.md)
also take a `SummarizedExperiment` directly, when it uses the column
names above.

## See also

[`chime_profiles_se()`](https://zqzneptune.github.io/CGExplorer/reference/chime_profiles_se.md)
for the strain-by-plate values behind a scoring result.

## Examples

``` r
ds <- chime_example_dataset()
se <- chime_to_se(ds)
se
#> class: SummarizedExperiment 
#> dim: 96 4 
#> metadata(2): name source
#> assays(6): Growth_AUC Growth_Max_OD ... Growth_Max_OD_Raw QC_Flag
#> rownames(96): A01 A02 ... H11 H12
#> rowData names(6): Well Row ... Type Is_Inplate_Control
#> colnames(4): P1 P2 P3 P4
#> colData names(16): Plate_ID Batch_ID ... Has_Stain N_Flagged
SummarizedExperiment::assay(se, "Growth_AUC")[1:3, ]
#>             P1         P2         P3         P4
#> A01 0.04120424 0.06023949 0.05563942 0.04478493
#> A02 0.01209252 0.03368116 0.01845915 0.06785546
#> A03 0.05322488 0.05446341 0.02810644 0.02287944

# subset it like any other SummarizedExperiment, then score it
library_wells <- SummarizedExperiment::rowData(se)$Type == "Mutant"
chime_score(se[library_wells, ])
#> <chime_result> benchmark on Growth_AUC
#>   4 plates, 79 strain scores, 2 hit(s) at q < 0.05
#>   plate weights: 0 of 4 below 1
#>   note: Left out 1 flagged well(s). 
#>   note: Residual error df < 2: treat hit calls as rank reproducibility only. 

# and back
chime_from_se(se)
#> <chime_dataset> example: 4 plates in 2 batches, 0 growth reads
#>   media:     MediumA (4)
#>   treatments: DrugA (2), Untreated (2) 
#>   with growth reads: 4; with stain read: 4; failed plate QC: 0; flagged wells: 1
#>   untreated label (control_label): "Untreated" on 2 plates
```
