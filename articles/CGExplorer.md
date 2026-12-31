# A chemogenomic screen from end to end

A chemogenomic screen grows a library of mutant strains in a plate
reader, with and without a treatment, and asks which strains mind the
treatment more than the rest of the library does. This vignette walks
one screen through the package, from the files a plate reader wrote to
the hits you would put in a figure.

## Installation

``` r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("CGExplorer")
```

``` r
library(CGExplorer)
```

## Where this package fits

Bioconductor has tools close to this one, and for some screens they are
the better choice:

- **`gDRcore`** processes drug-response screens: a few cell lines, many
  concentrations, and a fitted dose-response curve as the result.
  CGExplorer has no dose-response model. It is for the opposite shape:
  hundreds of strains, few conditions, and a score per strain.
- **`limma`** can score a chemogenomic screen directly once there is a
  matrix of strains by plates, and
  [`chime_score_quick()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score_quick.md)
  is little more than that. CGExplorer adds what comes before the matrix
  (plate reader files, blanks, well and plate quality control) and
  corrections for plate artifacts. On clean plates, plain limma does as
  well as CHIME;
  [`vignette("chime-method")`](https://zqzneptune.github.io/CGExplorer/articles/chime-method.md)
  has the numbers.
- **`cellHTS2`** was the usual choice for plate-based screens with one
  reading per well. It was removed in Bioconductor 3.20, and is named
  here for readers who know it.

Well endpoints and strain profiles are available as
`SummarizedExperiment` objects (see *SummarizedExperiment, in and out*),
so a screen can move between these tools.

**A word on names.** A *strain* is a member of the library. In a
deletion library each strain is named after the gene it lacks, which is
why the column that holds strain names is called `Gene`, and the well
type of a library strain is `Mutant`. The text says *strain* throughout.

## The input files

A screen comes in as three kinds of file:

| File | What it says | Who writes it |
|----|----|----|
| layout (Excel or text) | what is in each well | you |
| manifest (text or Excel) | what each plate was, and where its readings are | you |
| readings (text) | the optical densities, over time | the plate reader |

A complete mock set comes with the package. Open the files, and replace
them with your own in the same shape:

``` r
dir <- system.file("extdata", package = "CGExplorer")
list.files(dir)
#> [1] "layout.txt"     "layout.xlsx"    "manifest.txt"   "reads_rep1.txt"
#> [5] "reads_rep2.txt" "reads_rep3.txt"
```

The mock readings have the structure of a real instrument export. The
numbers in them are simulated and the strain, medium and treatment names
are invented.

### The layout file

`layout.xlsx` is an Excel sheet drawn like the plate: row letters down
the side, column numbers across the top, and the name of the strain in
each cell. This is its top left corner, as it looks in Excel:

| Plate | 1     | 2    | 3     | 4     | 5    | 6     | 7     | 8    |
|:------|:------|:-----|:------|:------|:-----|:------|:------|:-----|
| A     | Blank | WT   | g001  | g002  | g003 | g004  | g005  | g006 |
| B     | g023  | WT   | Blank | g024  | g025 | g026  | g027  | g028 |
| C     | g045  | g046 | g047  | Blank | WT   | g048  | g049  | g050 |
| D     | g067  | g068 | g069  | g070  | WT   | Blank | g071  | g072 |
| E     | g089  | g090 | g091  | g092  | g093 | g094  | Blank | WT   |
| F     | g111  | g112 | g113  | g114  | g115 | g116  | g117  | WT   |

The well type comes from the name in the cell: `Blank` is medium without
cells, `WT` the wild type, an empty cell an empty well, and any other
name a library strain.

``` r
layout <- chime_read_layout(file.path(dir, "layout.xlsx"))
table(layout$Type)
#> 
#>      Blank      Empty     Mutant WT_Control 
#>         16         12        340         16
```

If one of your strains is a marker that should be neither scored nor
used as a control, say so when reading:
`chime_read_layout(file, types = c(MyMarker = "Reference"))`. One layout
describes every plate filled from the same source plate.

A layout can also be a list, with one line per well and the type written
out. `layout.txt` is the same layout in that shape:

    Well    Gene    Type
    A01 Blank   Blank
    A02 WT  WT_Control
    A03 g001    Mutant
    A04 g002    Mutant
    A05 g003    Mutant

[`chime_read_layout()`](https://zqzneptune.github.io/CGExplorer/reference/chime_read_layout.md)
is strict on purpose: it pads well names, refuses a layout that names
the same well twice or uses a well type the rest of the package does not
know, and warns when there is no blank well, because blank correction
would then have nothing to subtract.

### The manifest file

`manifest.txt` is tab-delimited, with one line per plate. This is the
whole file:

    Plate_ID    Batch_ID    Start_Date  Media   Drug    Bio_Rep Tech_Rep    Growth_File Growth_Slot Stain_File  Stain_Slot
    Ctrl_1  Rep1    2026-01-05  MediumA Untreated   1   1   reads_rep1.txt  S1L1    reads_rep1.txt  S1L1
    DrugA_1 Rep1    2026-01-05  MediumA DrugA   1   1   reads_rep1.txt  S1L2    reads_rep1.txt  S1L2
    Ctrl_2  Rep2    2026-01-12  MediumA Untreated   2   1   reads_rep2.txt  S1L1    reads_rep2.txt  S1L1
    DrugA_2 Rep2    2026-01-12  MediumA DrugA   2   1   reads_rep2.txt  S1L2    reads_rep2.txt  S1L2
    Ctrl_3  Rep3    2026-01-19  MediumA Untreated   3   1   reads_rep3.txt  S1L1    reads_rep3.txt  S1L1
    DrugA_3 Rep3    2026-01-19  MediumA DrugA   3   1   reads_rep3.txt  S1L2    reads_rep3.txt  S1L2

| Column | Needed | Meaning |
|----|----|----|
| `Plate_ID` | yes | a name for the plate, used once |
| `Batch_ID` | yes | plates grown together |
| `Media` | yes | the medium |
| `Drug` | yes | the treatment; `Untreated` marks a control plate |
| `Bio_Rep` | yes | biological replicate number |
| `Growth_File` | yes | the readings file this plate is in |
| `Growth_Slot` | yes | the plate’s name inside that file |
| `Stain_File`, `Stain_Slot` | no | the same, for the biofilm stain read |
| `Start_Date`, `Tech_Rep`, `Status_Flags` | no | notes carried along |
| `PostSwap_Slot`, `Swap_Cycle` | no | for a plate that changed slot during the run: the new slot, and the first read taken there |

``` r
manifest <- chime_manifest(file = file.path(dir, "manifest.txt"))
```

Every medium needs at least one untreated plate, because a treatment is
only ever measured against an untreated plate of the same medium.
[`chime_manifest()`](https://zqzneptune.github.io/CGExplorer/reference/chime_manifest.md)
says so if one is missing, rather than letting the gap appear later as
an empty result. If your untreated plates carry another label, set it
once with `chime_options(control_label = "...")`.

### The readings files

`reads_rep1.txt` is a Tecan text export of 384-well plates. Give the
package the file as the instrument wrote it. It is a long list of
blocks, one per plate and read. This is the first block, cut to the
first eight of its 24 columns:

    Results of Photometric1

        Plate: S1L1; Date: 2026/01/05; Time: 09:00:00 - Wavelength: 594

        0.104   0.119   0.097   0.106   0.107   0.109   0.103   0.105   ...
        0.118   0.123   0.100   0.111   0.115   0.103   0.127   0.110   ...
        0.103   0.104   0.112   0.104   0.116   0.101   0.099   0.115   ...
        0.103   0.108   0.108   0.120   0.111   0.107   0.109   0.116   ...
        0.112   0.113   0.120   0.104   0.121   0.107   0.103   0.117   ...
        0.114   0.093   0.123   0.109   0.097   0.113   0.128   0.113   ...
        0.128   0.105   0.108   0.102   0.104   0.105   0.106   0.121   ...
        0.104   0.113   0.126   0.126   0.112   0.118   0.098   0.121   ...
        0.127   0.130   0.114   0.116   0.111   0.110   0.114   0.117   ...
        0.115   0.122   0.117   0.114   0.109   0.122   0.107   0.122   ...
        0.107   0.114   0.121   0.111   0.105   0.114   0.114   0.107   ...
        0.114   0.115   0.131   0.099   0.107   0.115   0.110   0.104   ...
        0.119   0.108   0.103   0.112   0.119   0.115   0.116   0.122   ...
        0.104   0.101   0.132   0.111   0.132   0.112   0.121   0.123   ...
        0.097   0.110   0.108   0.112   0.128   0.099   0.114   0.109   ...
        0.112   0.119   0.107   0.109   0.114   0.110   0.114   0.110   ...

The header names the plate’s slot, which is what `Growth_Slot` in the
manifest refers to, and gives the clock time of the read. Below it is
the plate itself: 16 lines for rows A to P, and 24 tab-separated ODs for
the columns.

The blocks then repeat for each plate and each time point:

    Plate: S1L1; Date: 2026/01/05; Time: 09:00:00 - Wavelength: 594
    Plate: S1L2; Date: 2026/01/05; Time: 09:02:00 - Wavelength: 594
    Plate: S1L1; Date: 2026/01/05; Time: 10:00:00 - Wavelength: 594
    Plate: S1L2; Date: 2026/01/05; Time: 10:02:00 - Wavelength: 594
    ...
    Plate: S1L1; Date: 2026/01/06; Time: 08:00:00 - Wavelength: 594
    Plate: S1L2; Date: 2026/01/06; Time: 08:02:00 - Wavelength: 594
    Plate: S1L1; Date: 2026/01/06; Time: 13:00:00 - Wavelength: 594
    Plate: S1L2; Date: 2026/01/06; Time: 13:02:00 - Wavelength: 594

The last two blocks come after a pause of several hours. They are the
biofilm stain reads, which this run appended to the same file; the
package tells them apart from growth by that pause. A stain read saved
as its own file works too: name it in `Stain_File`.

## From files to a dataset

[`chime_ingest_plates()`](https://zqzneptune.github.io/CGExplorer/reference/chime_ingest_plates.md)
finds each plate’s readings and joins them to the layout and the
manifest.
[`chime_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_dataset.md)
puts the result in one object, which everything after this uses.

``` r
raw <- chime_ingest_plates(manifest, layout, raw_dir = dir)
ds <- chime_dataset(raw$kinetic_df, raw$stain_df, name = "mock screen")
ds
#> <chime_dataset> mock screen: 6 plates in 3 batches, 55,296 growth reads
#>   media:     MediumA (6)
#>   treatments: DrugA (3), Untreated (3) 
#>   with growth reads: 6; with stain read: 6; failed plate QC: 0; flagged wells: 0
#>   untreated label (control_label): "Untreated" on 3 plates
```

The screen holds 6 plates: an untreated and a treated plate in each of
three batches.

``` r
ds$plates[c("Plate_ID", "Batch_ID", "Media", "Drug", "Bio_Rep", "N_Wells", "N_Reads", "Has_Stain")]
#>   Plate_ID Batch_ID   Media      Drug Bio_Rep N_Wells N_Reads Has_Stain
#> 1   Ctrl_1     Rep1 MediumA Untreated       1     384      24      TRUE
#> 2  DrugA_1     Rep1 MediumA     DrugA       1     384      24      TRUE
#> 3   Ctrl_2     Rep2 MediumA Untreated       2     384      24      TRUE
#> 4  DrugA_2     Rep2 MediumA     DrugA       2     384      24      TRUE
#> 5   Ctrl_3     Rep3 MediumA Untreated       3     384      24      TRUE
#> 6  DrugA_3     Rep3 MediumA     DrugA       3     384      24      TRUE
```

## Preprocessing and the well endpoints

A well’s growth curve has to become a number before anything can be
compared.
[`chime_endpoints()`](https://zqzneptune.github.io/CGExplorer/reference/chime_endpoints.md)
blank-corrects the readings and reduces each well to its endpoints: the
area under its growth curve, its highest and final readings, and its
biofilm stain.

``` r
ep <- chime_endpoints(ds)
head(ep[c("Plate_ID", "Well", "Gene", "Type", "Growth_AUC", "Growth_Max_OD", "Biofilm_Stain_OD")])
#>   Plate_ID Well  Gene       Type Growth_AUC Growth_Max_OD Biofilm_Stain_OD
#> 1  DrugA_1  A01 Blank      Blank     0.0370        0.0095            0.002
#> 2  DrugA_1  A02    WT WT_Control     8.2110        0.4965            1.116
#> 3  DrugA_1  A03  g001     Mutant     1.0465        0.0690            0.551
#> 4  DrugA_1  A04  g002     Mutant     8.5285        0.5010            1.597
#> 5  DrugA_1  A05  g003     Mutant     6.3080        0.3780            1.548
#> 6  DrugA_1  A06  g004     Mutant     6.0610        0.3650            1.015
```

`Growth_AUC` is the default endpoint throughout the package. It uses the
whole curve rather than one reading, so it is less at the mercy of when
the run happened to stop.

``` r
by_type <- split(ep$Growth_AUC, ep$Type)
round(vapply(by_type, median, numeric(1), na.rm = TRUE), 2)
#>      Blank      Empty     Mutant WT_Control 
#>       0.03       0.03       8.48       9.31
```

Blanks sit near zero, the library spreads widely, and the wild-type
controls sit in the middle of it. That is what a screen should look like
before anything else is done to it.

## Quality control

### Looking at the wells

``` r
flags <- chime_flag_wells(ds)
table(flags$QC_Flag)
#> 
#> Blank well grew              OK 
#>               4            2300
```

Three kinds of well contradict what they are supposed to be: a blank
that grew, a control that did not, and a library well with no growth at
all.

Flagging deletes nothing. The flags travel with the dataset, the scoring
verbs leave flagged wells out by default, and the plate map marks them,
so the decision stays visible and can be undone.

``` r
ds <- chime_apply_flags(ds, flags)
ds$plates[c("Plate_ID", "N_Flagged")]
#>   Plate_ID N_Flagged
#> 1   Ctrl_1         2
#> 2  DrugA_1         0
#> 3   Ctrl_2         0
#> 4  DrugA_2         0
#> 5   Ctrl_3         0
#> 6  DrugA_3         2
```

### Judging the plates

A bad well is flagged; a bad *plate* is a different matter. A plate
fails only when its own controls say it cannot be read at all: every
blank grew, so the medium was contaminated, or no control grew, so
nothing on the plate grew for a reason that has nothing to do with the
strains.

``` r
verdicts <- chime_plate_qc(ds)
verdicts[c("Plate_ID", "N_Blank", "N_Blank_Grew", "N_Control", "N_Control_Flat", "QC_Passed")]
#>   Plate_ID N_Blank N_Blank_Grew N_Control N_Control_Flat QC_Passed
#> 1   Ctrl_1      16            2        16              0      TRUE
#> 2  DrugA_1      16            0        16              0      TRUE
#> 3   Ctrl_2      16            0        16              0      TRUE
#> 4  DrugA_2      16            0        16              0      TRUE
#> 5   Ctrl_3      16            0        16              0      TRUE
#> 6  DrugA_3      16            2        16              0      TRUE
ds <- chime_apply_plate_qc(ds, verdicts)
```

### Is there room to see an effect?

A strain that already reads near the top of the instrument’s range
cannot show that a treatment made it grow more.
[`chime_detector_qc()`](https://zqzneptune.github.io/CGExplorer/reference/chime_detector_qc.md)
reports that separately from the scoring, which cannot tell “no effect”
from “no room to see one”.

``` r
mut <- ep[ep$Type == "Mutant", ]
det <- chime_detector_qc(mut, value_col = "Growth_AUC", read_col = "Growth_Max_OD_Raw",
                         plate_col = "Plate_ID", screen_col = "Batch_ID",
                         untreated = "Untreated", ceiling_od = 1.4)
table(det$strain$Diagnostic_Status)
#> 
#> Linear_range 
#>          340
```

### Is a plate’s pattern spatial?

``` r
d <- chime_endpoints(ds)
d <- d[d$Type == "Mutant", ]
d$Value <- d$Growth_AUC
diag <- chime_spatial_diagnostic(d, replicate_col = NULL, control_label = "Untreated",
                                 n_perm = 199)
diag[c("Plate", "Contrast", "Edge_Amplitude", "Edge_P", "Flag")]
#>     Plate        Contrast Edge_Amplitude Edge_P  Flag
#> 1 DrugA_1 matched_control      0.2880841  0.045 FALSE
#> 2 DrugA_2 matched_control      0.3722781  0.025 FALSE
#> 3 DrugA_3 matched_control      0.3017500  0.030 FALSE
```

Each treated plate is compared with the untreated plates of its own
batch, position by position, so the strain effects cancel and only a
difference field is left. If a well’s value depends on where it sits
rather than on which strain is in it, that shows here.

Only the edge profile raises a flag. Row and column ranges are reported
for inspection but do not flag, because a layout that places related
strains along a row would otherwise look like an artifact. That also
means the test is aimed at the edge and corner drying that plates
actually suffer from, and a smooth gradient across the plate’s diagonal
can pass it.

You do not have to run this yourself.
[`chime_score()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score.md)
runs the same test on the values it is about to fit, which are centred
on each plate’s library median, and detrends the plates it flags; its
verdict is in `res$spatial` below. Run on different values, the test can
reach a different verdict, so read that one rather than this one when
you want to know what the scoring did.

## Looking at wells and plates

``` r
plot_chime_plate_map(ds, ds$plates$Plate_ID[2], "Growth_AUC")
```

![](CGExplorer_files/figure-html/plate-map-1.png)

Flagged wells are outlined and crossed, so a QC decision is visible in
the same picture as the data it was made from.

``` r
plot_chime_growth_curves(ds, ds$plates$Plate_ID[1:2])
```

![](CGExplorer_files/figure-html/curves-1.png)

A single strain can be followed across plates:

``` r
plot_chime_growth_curves(ds, ds$plates$Plate_ID[1:2], genes = c("g001", "g002"))
```

![](CGExplorer_files/figure-html/one-strain-1.png)

## Scoring

The package offers three methods, from the simplest to CHIME. They
answer the same question and disagree in instructive ways.

### Plate z-scores

``` r
z <- chime_score_zscore(ds)
z
#> <chime_zscore_result> plate z-score on Growth_AUC
#>   6 plates, 340 strain scores, 19 at |z| >= 2
#>   note: Left out 4 flagged well(s).
```

Each well becomes a z-score against its own plate’s library wells, and a
strain’s score is the difference between its treated and untreated
averages. There is no model and no sharing of information between
strains, so there is no p-value either: a hit is called on the size of
the difference alone.

### Quick scoring

``` r
q <- chime_score_quick(ds)
q
#> <chime_quick_result> quick scoring of selection (mock screen), endpoint Growth_AUC
#>   6 plates (3 control, 3 treated); 0.7 s
#>    Media  Drug Strains Hits Sensitive
#>  MediumA DrugA     340   23        11
#>   note: Left out 4 flagged well(s).
```

A moderated t-test per strain. Fast, and enough to see whether a
selection of plates is worth a full analysis.

### CHIME

``` r
res <- chime_score(ds)
res
#> <chime_result> benchmark on Growth_AUC
#>   6 plates, 340 strain scores, 26 hit(s) at q < 0.05
#>   plate weights: 0 of 6 below 1
#>   note: Left out 4 flagged well(s).
```

CHIME is Chemogenomic Hierarchical Interaction Modeling with Empirical
Bayes. It adds what the other two leave out: the spatial safeguard,
weighting for plates that are noisier than their neighbours, blocking on
batch, and empirical-Bayes moderation, which lets strains lend each
other information about how variable a measurement of this kind is.

``` r
head(chime_hits(res)[c("Drug", "Gene", "Score", "SE", "Q_Value", "Direction")])
#>    Drug Gene     Score         SE      Q_Value Direction
#> 1 DrugA g079  1.464095 0.06937833 1.284973e-05 resistant
#> 2 DrugA g324 -1.302145 0.07374391 1.959409e-05 sensitive
#> 3 DrugA g062 -1.182417 0.06837765 1.959409e-05 sensitive
#> 4 DrugA g276  1.249502 0.08541118 3.301064e-05 resistant
#> 5 DrugA g332  1.442486 0.09962374 3.301064e-05 resistant
#> 6 DrugA g278  1.059809 0.07347846 3.301064e-05 resistant
```

`Score` is the estimated effect on a log2 scale, relative to the rest of
the library: at `-1` the strain grew about half as well under the
treatment as the library did. `SE`, the q-value and the interval
(`CI_Low`, `CI_High`) belong to that number. Two details matter when you
quote it:

- Values go through a generalized log, which flattens out near zero.
  Effects on strains that hardly grow come out smaller than on a plain
  log2 scale. Use `vst = "log2"` if you need plain fold changes.
- `Score_Shrunk` is a second estimate, pulled towards 0 by an amount
  that depends on how noisy the screen is. The largest scores in any
  list are partly luck, and this column corrects for that. It suits
  ranking and plotting; it has no q-value of its own.

### Which plates were down-weighted, and why

``` r
res$plate_weights
#>        Drug   Plate Plate_Weight   Media
#> 1     DrugA DrugA_1            1 MediumA
#> 2     DrugA DrugA_2            1 MediumA
#> 3     DrugA DrugA_3            1 MediumA
#> 4 Untreated  Ctrl_1            1 MediumA
#> 5 Untreated  Ctrl_2            1 MediumA
#> 6 Untreated  Ctrl_3            1 MediumA
if (nrow(res$spatial)) {
  res$spatial[c("Plate", "Edge_Amplitude", "Edge_P", "Flag")]
} else {
  message("No plates exceeded the spatial threshold in this run.")
}
#> No plates exceeded the spatial threshold in this run.
```

On this screen neither safeguard had anything to do: no plate was
flagged, and every plate kept weight 1. The next section shows a screen
where both act. A run also records the settings it used:

``` r
res$settings$preset
#> [1] "benchmark"
res$settings$weight_mode
#> [1] "gated_mad"
res$notes
#> [1] "Left out 4 flagged well(s)."
```

### Comparing the three

``` r
hits <- function(r) sum(r$scores$Hit)
data.frame(method = c("plate z-score", "quick", "CHIME"),
           hits = c(hits(z), hits(q), hits(res)))
#>          method hits
#> 1 plate z-score   19
#> 2         quick   23
#> 3         CHIME   26
```

A longer list is not a better one.
[`vignette("chime-method")`](https://zqzneptune.github.io/CGExplorer/articles/chime-method.md)
compares CHIME with the quick method on simulated screens, where the
true effects are known.

``` r
plot_chime_volcano(res)
```

![](CGExplorer_files/figure-html/volcano-1.png)

``` r
plot_chime_profile(res, chime_hits(res)$Gene[1])
```

![](CGExplorer_files/figure-html/profile-1.png)

## When the safeguards act

This simulated screen has two replicate plates per arm in each of three
batches. One plate dried out from the edge and is also noisier than the
others:

``` r
dirty <- chime_simulate(n_screens = 3, n_replicates = 2, n_reads = 12, seed = 6,
                        artifacts = chime_artifacts(edge = 0.3, evaporation_plates = 1,
                                                    noise_plates = 1))
problems <- chime_truth(dirty, "plates")
problems[problems$Evaporation | problems$Extra_Noise, ]
#>            Plate_ID Evaporation Gradient Extra_Noise
#> 3 Screen_1_DrugA_R1        TRUE    FALSE        TRUE
```

[`chime_score()`](https://zqzneptune.github.io/CGExplorer/reference/chime_score.md)
is not told which plate that is:

``` r
res_dirty <- chime_score(dirty)
res_dirty$spatial[c("Plate", "Edge_Amplitude", "Edge_P", "Flag")]
#>               Plate Edge_Amplitude Edge_P Flag
#> 1 Screen_1_DrugA_R1      0.5675753  0.002 TRUE
subset(res_dirty$plate_weights, Plate_Weight < 1)
#>    Drug             Plate Plate_Weight   Media
#> 1 DrugA Screen_1_DrugA_R1     0.487668 MediumA
```

The plate was flagged and detrended, and then counted for less when the
two replicate plates of its batch were averaged. Detrending is not free.
It is paid for in residual degrees of freedom, which would be 2 without
it:

``` r
unique(res_dirty$scores$DF_Residual)
#> [1] 1.995197
```

The charge is small because the surface used few parameters compared
with the number of wells. A flagged treatment is also tested against a
raised floor instead of 0, which costs more. Here is the same screen
with both safeguards off, against the known answer:

``` r
truth <- chime_truth(dirty)
outcome <- function(r) {
  m <- merge(r$scores, truth, by = c("Gene", "Media", "Drug"))
  c(true_hits_found = sum(m$Hit & m$Is_Hit_Growth), false_hits = sum(m$Hit & !m$Is_Hit_Growth))
}
rbind(safeguards_on = outcome(res_dirty),
      safeguards_off = outcome(chime_score(dirty, preset = "none")))
#>                true_hits_found false_hits
#> safeguards_on               30          0
#> safeguards_off              30          0
```

On this screen the calls come out the same: with two replicate plates
per arm, one bad plate out of twelve was not enough to mislead the plain
model. The safeguards showed what was wrong with the plate and cost no
hits. Whether they change the answer depends on the screen, and one
example cannot show how often.
[`vignette("chime-method")`](https://zqzneptune.github.io/CGExplorer/articles/chime-method.md)
has the averages over many screens.

## The biofilm endpoint

A well with more cells in it stains more, whether or not those cells
build more biofilm.
[`chime_decouple_biofilm()`](https://zqzneptune.github.io/CGExplorer/reference/chime_decouple_biofilm.md)
removes that part of the signal by fitting the stain against growth
within each plate, robustly, so that the strains which do have a biofilm
phenotype stand out from the line rather than bending it.

``` r
ep2 <- chime_decouple_biofilm(chime_endpoints(ds))
head(attr(ep2, "slopes"))
#>   Plate_ID   Method     Slope
#> 1  DrugA_1 bisquare 0.3815342
#> 2   Ctrl_1 bisquare 0.3860842
#> 3  DrugA_2 bisquare 0.3936503
#> 4   Ctrl_2 bisquare 0.4020199
#> 5  DrugA_3 bisquare 0.4042202
#> 6   Ctrl_3 bisquare 0.4020187
```

A slope near 1 means the stain tracked growth closely. The adjusted
endpoint can then be scored like any other:

``` r
bio <- chime_score(ds, endpoint = "Biofilm_Growth_Adjusted")
bio
#> <chime_result> benchmark on Biofilm_Growth_Adjusted
#>   6 plates, 340 strain scores, 15 hit(s) at q < 0.05
#>   plate weights: 0 of 6 below 1
#>   note: Left out 4 flagged well(s).
```

## SummarizedExperiment, in and out

The growth reads are three-way data (well by plate by time), and plates
differ in how many reads they have and when. That is why a screen lives
in a `chime_dataset`. The endpoints are an ordinary wells-by-plates
matrix, and
[`chime_to_se()`](https://zqzneptune.github.io/CGExplorer/reference/chime_to_se.md)
returns them as a `SummarizedExperiment`, with the layout in `rowData`
and the manifest in `colData`:

``` r
se <- chime_to_se(ds)
se
#> class: SummarizedExperiment 
#> dim: 384 6 
#> metadata(2): name source
#> assays(6): Growth_AUC Growth_Max_OD ... Growth_Max_OD_Raw QC_Flag
#> rownames(384): A01 A02 ... P23 P24
#> rowData names(6): Well Row ... Type Is_Inplate_Control
#> colnames(6): Ctrl_1 DrugA_1 ... Ctrl_3 DrugA_3
#> colData names(16): Plate_ID Batch_ID ... Has_Stain N_Flagged
SummarizedExperiment::assay(se, "Growth_AUC")[3:5, 1:3]
#>      Ctrl_1 DrugA_1 Ctrl_2
#> A03 1.26325  1.0465 1.1495
#> A04 8.39400  8.5285 9.7210
#> A05 7.14000  6.3080 6.4575
SummarizedExperiment::colData(se)[c("Batch_ID", "Drug", "Bio_Rep")]
#> DataFrame with 6 rows and 3 columns
#>            Batch_ID        Drug   Bio_Rep
#>         <character> <character> <integer>
#> Ctrl_1         Rep1   Untreated         1
#> DrugA_1        Rep1       DrugA         1
#> Ctrl_2         Rep2   Untreated         2
#> DrugA_2        Rep2       DrugA         2
#> Ctrl_3         Rep3   Untreated         3
#> DrugA_3        Rep3       DrugA         3
```

A row is a well position, so all plates must share one layout. If they
do not, the function stops and names the plates that differ.

The scoring functions take the object directly, and the answer is the
same:

``` r
all.equal(chime_score(se)$scores, res$scores)
#> [1] TRUE
```

[`chime_from_se()`](https://zqzneptune.github.io/CGExplorer/reference/chime_to_se.md)
builds a dataset from such an object. It also takes endpoints computed
by other software, once you say which columns hold the strain, the
treatment and so on.

For downstream work,
[`chime_profiles_se()`](https://zqzneptune.github.io/CGExplorer/reference/chime_profiles_se.md)
returns the normalized strain-by-plate values that a result was fitted
to:

``` r
prof <- chime_profiles_se(res)
prof
#> class: SummarizedExperiment 
#> dim: 340 6 
#> metadata(2): scores settings
#> assays(2): Norm Raw_Log2
#> rownames(340): g001 g002 ... g339 g340
#> rowData names(1): Gene
#> colnames(6): Ctrl_1 DrugA_1 ... Ctrl_3 DrugA_3
#> colData names(6): Plate_ID Batch_ID ... Bio_Rep Role
round(cor(SummarizedExperiment::assay(prof, "Norm"), use = "pairwise.complete.obs"), 2)[1:3, ]
#>         Ctrl_1 DrugA_1 Ctrl_2 DrugA_2 Ctrl_3 DrugA_3
#> Ctrl_1    1.00    0.91   0.92    0.87   0.94    0.88
#> DrugA_1   0.91    1.00   0.87    0.96   0.89    0.96
#> Ctrl_2    0.92    0.87   1.00    0.89   0.93    0.86
```

## Getting the results out

``` r
out <- chime_export(res, file.path(tempdir(), "my_screen"))
basename(out)
#> [1] "chime_growth_auc_scores.csv"        "chime_growth_auc_hits.csv"         
#> [3] "chime_growth_auc_plates.csv"        "chime_growth_auc_plate_weights.csv"
#> [5] "chime_growth_auc_settings.txt"      "chime_growth_auc_result.rds"
```

The settings file records the engine’s settings, the package version and
when the run happened, so a result found later can be traced back to the
run that made it.
[`chime_result_code()`](https://zqzneptune.github.io/CGExplorer/reference/chime_result_code.md)
turns those settings back into the R code that reproduces it:

``` r
cat(chime_result_code(res, dataset_file = "my_screen.rds"), sep = "\n")
#> # CHIME scoring, CGExplorer 0.5.0.9000
#> library(CGExplorer)
#> chime_options(control_label = "Untreated")
#> ds <- chime_read_dataset("my_screen.rds")
#> sel <- chime_select(ds, plates = c(
#>   "Ctrl_1", "DrugA_1", "Ctrl_2", "DrugA_2", "Ctrl_3", "DrugA_3"
#> ), growth_only = FALSE, name = "selection")
#> res <- chime_score(
#>   ds, sel,
#>   endpoint = "Growth_AUC",
#>   exclude_flagged = TRUE,
#>   exclude_failed_plates = TRUE,
#>   min_score = 0,
#>   preset = "benchmark"
#> )
#> res
#> chime_hits(res)
```

Figures are saved with
[`ggplot2::ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html),
since every plot here is a `ggplot` object:

``` r
ggplot2::ggsave("volcano.png", plot_chime_volcano(res), width = 7, height = 5, dpi = 300)
```

And the dataset itself, QC decisions and all, is one file:

``` r
chime_write_dataset(ds, "my_screen.rds")
```

## Where to go next

- [`vignette("chime-method")`](https://zqzneptune.github.io/CGExplorer/articles/chime-method.md)
  explains what the estimator does and why.
- [`?chime_conventions`](https://zqzneptune.github.io/CGExplorer/reference/chime_conventions.md)
  lists the well types, endpoint names and treatment labels the package
  expects.
- [`?chime_to_se`](https://zqzneptune.github.io/CGExplorer/reference/chime_to_se.md)
  describes the `SummarizedExperiment` layout.
- [`?chime_simulate`](https://zqzneptune.github.io/CGExplorer/reference/chime_simulate.md)
  makes screens to try a method against, with a ground truth to check it
  with.

## Session information

``` r
sessionInfo()
#> R version 4.6.0 (2026-04-24)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 26.04.1 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/blas/libblas.so.3.12.1 
#> LAPACK: /usr/lib/x86_64-linux-gnu/lapack/liblapack.so.3.12.1;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=en_CA.UTF-8       LC_NUMERIC=C              
#>  [3] LC_TIME=en_CA.UTF-8        LC_COLLATE=en_CA.UTF-8    
#>  [5] LC_MONETARY=en_CA.UTF-8    LC_MESSAGES=en_CA.UTF-8   
#>  [7] LC_PAPER=en_CA.UTF-8       LC_NAME=C                 
#>  [9] LC_ADDRESS=C               LC_TELEPHONE=C            
#> [11] LC_MEASUREMENT=en_CA.UTF-8 LC_IDENTIFICATION=C       
#> 
#> time zone: America/Moncton
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] CGExplorer_0.5.0.9000 BiocStyle_2.40.0     
#> 
#> loaded via a namespace (and not attached):
#>  [1] SummarizedExperiment_1.42.0 gtable_0.3.6               
#>  [3] xfun_0.64                   bslib_0.12.0               
#>  [5] ggplot2_4.0.5               htmlwidgets_1.6.4          
#>  [7] ggrepel_0.9.8               Biobase_2.72.0             
#>  [9] lattice_0.23-1              vctrs_0.7.4                
#> [11] tools_4.6.0                 generics_0.1.4             
#> [13] stats4_4.6.0                tibble_3.3.1               
#> [15] pkgconfig_2.0.3             Matrix_1.7-8               
#> [17] RColorBrewer_1.1-3          S7_1.0.1                   
#> [19] desc_1.4.3                  S4Vectors_0.50.3           
#> [21] readxl_1.6.0                lifecycle_1.0.5            
#> [23] compiler_4.6.0              farver_2.1.2               
#> [25] textshaping_1.1.0           statmod_1.5.3              
#> [27] Seqinfo_1.2.0               httpuv_1.6.17              
#> [29] htmltools_0.5.9             sass_0.5.0                 
#> [31] yaml_2.3.12                 later_1.4.8                
#> [33] pillar_1.11.1               pkgdown_2.2.1              
#> [35] jquerylib_0.1.4             tidyr_1.3.2                
#> [37] MASS_7.3-66                 DelayedArray_0.38.2        
#> [39] cachem_1.1.0                limma_3.68.5               
#> [41] abind_1.4-8                 nlme_3.1-173               
#> [43] mime_0.13                   tidyselect_1.2.1           
#> [45] digest_0.6.39               dplyr_1.2.1                
#> [47] purrr_1.3.0                 bookdown_0.48              
#> [49] labeling_0.4.3              splines_4.6.0              
#> [51] fastmap_1.2.0               grid_4.6.0                 
#> [53] SparseArray_1.12.3          cli_3.6.6                  
#> [55] magrittr_2.0.5              S4Arrays_1.12.1            
#> [57] dichromat_2.0-1             withr_3.0.3                
#> [59] scales_1.4.0                promises_1.5.0             
#> [61] XVector_0.52.0              rmarkdown_2.32             
#> [63] matrixStats_1.6.0           otel_0.3.0                 
#> [65] cellranger_1.1.0            ragg_1.6.0                 
#> [67] shiny_1.16.1                evaluate_1.0.5             
#> [69] knitr_1.52                  GenomicRanges_1.64.0       
#> [71] IRanges_2.46.0              mgcv_1.9-5                 
#> [73] rlang_1.3.0                 Rcpp_1.1.2                 
#> [75] xtable_1.8-8                glue_1.8.1                 
#> [77] BiocManager_1.30.27         BiocGenerics_0.58.1        
#> [79] jsonlite_2.0.0              R6_2.6.1                   
#> [81] MatrixGenerics_1.24.0       systemfonts_1.3.6          
#> [83] fs_2.1.0
```
