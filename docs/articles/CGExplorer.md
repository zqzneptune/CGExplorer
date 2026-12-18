# A chemogenomic screen from end to end

A chemogenomic screen grows a library of mutants in a plate reader, with
and without a treatment, and asks which mutants mind the treatment more
than the rest of the library does. This vignette walks one screen
through the package, from the files a plate reader wrote to the hits you
would put in a figure.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`CGExplorer`](https://github.com/zqzneptune/CGExplorer)`)`

## 1. The input files

A screen comes in as three kinds of file:

| File | What it says | Who writes it |
|----|----|----|
| layout (Excel or text) | what is in each well | you |
| manifest (text or Excel) | what each plate was, and where its readings are | you |
| readings (text) | the optical densities, over time | the plate reader |

A complete mock set comes with the package. Open the files, and replace
them with your own in the same shape:

\
`dir`` ``<-`` `[`system.file`](https://rdrr.io/r/base/system.file.html)`(``"extdata"``, package ``=`` ``"CGExplorer"``)`\
[`list.files`](https://rdrr.io/r/base/list.files.html)`(``dir``)`\
`#> [1] "layout.txt"     "layout.xlsx"    "manifest.txt"   "reads_rep1.txt"`\
`#> [5] "reads_rep2.txt" "reads_rep3.txt"`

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

\
`layout`` ``<-`` `[`chime_read_layout`](https://zqzneptune.github.io/CGExplorer/reference/chime_read_layout.md)`(`[`file.path`](https://rdrr.io/r/base/file.path.html)`(``dir``, ``"layout.xlsx"``)``)`\
[`table`](https://rdrr.io/r/base/table.html)`(``layout``$``Type``)`\
`#> `\
`#>      Blank      Empty     Mutant WT_Control `\
`#>         16         12        340         16`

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

\
`manifest`` ``<-`` `[`chime_manifest`](https://zqzneptune.github.io/CGExplorer/reference/chime_manifest.md)`(``file ``=`` `[`file.path`](https://rdrr.io/r/base/file.path.html)`(``dir``, ``"manifest.txt"``)``)`

Every medium needs at least one untreated plate, because a treatment is
only ever measured against an untreated plate of the same medium.
[`chime_manifest()`](https://zqzneptune.github.io/CGExplorer/reference/chime_manifest.md)
says so if one is missing, rather than letting the gap appear later as
an empty result. If your untreated plates carry another label, set it
once with `chime_options(control_label = "...")`.

### The readings files

`reads_rep1.txt` is a Tecan text export of 384-well plates. Give the
package the file exactly as the instrument wrote it. It is a long list
of blocks, one per plate and read. This is the first block, cut to the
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

## 2. From files to a dataset

[`chime_ingest_plates()`](https://zqzneptune.github.io/CGExplorer/reference/chime_ingest_plates.md)
finds each plate’s readings and joins them to the layout and the
manifest.
[`chime_dataset()`](https://zqzneptune.github.io/CGExplorer/reference/chime_dataset.md)
puts the result in one object, which everything after this uses.

\
`raw`` ``<-`` `[`chime_ingest_plates`](https://zqzneptune.github.io/CGExplorer/reference/chime_ingest_plates.md)`(``manifest``, ``layout``, raw_dir ``=`` ``dir``)`\
`ds`` ``<-`` `[`chime_dataset`](https://zqzneptune.github.io/CGExplorer/reference/chime_dataset.md)`(``raw``$``kinetic_df``, ``raw``$``stain_df``, name ``=`` ``"mock screen"``)`\
`ds`\
`#> <chime_dataset> mock screen: 6 plates in 3 batches, 55,296 growth reads`\
`#>   media:     MediumA (6)`\
`#>   treatments: DrugA (3), Untreated (3) `\
`#>   with growth reads: 6; with stain read: 6; failed plate QC: 0; flagged wells: 0`\
`#>   untreated label (control_label): "Untreated" on 3 plates`

The screen holds 6 plates: an untreated and a treated plate in each of
three batches.

\
`ds``$``plates``[`[`c`](https://rdrr.io/r/base/c.html)`(``"Plate_ID"``, ``"Batch_ID"``, ``"Media"``, ``"Drug"``, ``"Bio_Rep"``, ``"N_Wells"``, ``"N_Reads"``, ``"Has_Stain"``)``]`\
`#>   Plate_ID Batch_ID   Media      Drug Bio_Rep N_Wells N_Reads Has_Stain`\
`#> 1   Ctrl_1     Rep1 MediumA Untreated       1     384      24      TRUE`\
`#> 2  DrugA_1     Rep1 MediumA     DrugA       1     384      24      TRUE`\
`#> 3   Ctrl_2     Rep2 MediumA Untreated       2     384      24      TRUE`\
`#> 4  DrugA_2     Rep2 MediumA     DrugA       2     384      24      TRUE`\
`#> 5   Ctrl_3     Rep3 MediumA Untreated       3     384      24      TRUE`\
`#> 6  DrugA_3     Rep3 MediumA     DrugA       3     384      24      TRUE`

## 3. Preprocessing and the well endpoints

A well’s growth curve has to become a number before anything can be
compared.
[`chime_endpoints()`](https://zqzneptune.github.io/CGExplorer/reference/chime_endpoints.md)
blank-corrects the readings and reduces each well to its endpoints: the
area under its growth curve, its highest and final readings, and its
biofilm stain.

\
`ep`` ``<-`` `[`chime_endpoints`](https://zqzneptune.github.io/CGExplorer/reference/chime_endpoints.md)`(``ds``)`\
[`head`](https://rdrr.io/r/utils/head.html)`(``ep``[`[`c`](https://rdrr.io/r/base/c.html)`(``"Plate_ID"``, ``"Well"``, ``"Gene"``, ``"Type"``, ``"Growth_AUC"``, ``"Growth_Max_OD"``, ``"Biofilm_Stain_OD"``)``]``)`\
`#>   Plate_ID Well  Gene       Type Growth_AUC Growth_Max_OD Biofilm_Stain_OD`\
`#> 1  DrugA_1  A01 Blank      Blank     0.0370        0.0095            0.002`\
`#> 2  DrugA_1  A02    WT WT_Control     8.2110        0.4965            1.116`\
`#> 3  DrugA_1  A03  g001     Mutant     1.0465        0.0690            0.551`\
`#> 4  DrugA_1  A04  g002     Mutant     8.5285        0.5010            1.597`\
`#> 5  DrugA_1  A05  g003     Mutant     6.3080        0.3780            1.548`\
`#> 6  DrugA_1  A06  g004     Mutant     6.0610        0.3650            1.015`

`Growth_AUC` is the default endpoint throughout the package. It uses the
whole curve rather than one reading, so it is less at the mercy of when
the run happened to stop.

\
`by_type`` ``<-`` `[`split`](https://rdrr.io/r/base/split.html)`(``ep``$``Growth_AUC``, ``ep``$``Type``)`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`vapply`](https://rdrr.io/r/base/lapply.html)`(``by_type``, ``median``, `[`numeric`](https://rdrr.io/r/base/numeric.html)`(``1``)``, na.rm ``=`` ``TRUE``)``, ``2``)`\
`#>      Blank      Empty     Mutant WT_Control `\
`#>       0.03       0.03       8.48       9.31`

Blanks sit near zero, the library spreads widely, and the wild-type
controls sit in the middle of it. That is what a screen should look like
before anything else is done to it.

## 4. Quality control

### Looking at the wells

\
`flags`` ``<-`` `[`chime_flag_wells`](https://zqzneptune.github.io/CGExplorer/reference/chime_flag_wells.md)`(``ds``)`\
[`table`](https://rdrr.io/r/base/table.html)`(``flags``$``QC_Flag``)`\
`#> `\
`#> Blank well grew              OK `\
`#>               4            2300`

Three kinds of well contradict what they are supposed to be: a blank
that grew, a control that did not, and a library well with no growth at
all.

Flagging deletes nothing. The flags travel with the dataset, the scoring
verbs leave flagged wells out by default, and the plate map marks them,
so the decision stays visible and can be undone.

\
`ds`` ``<-`` `[`chime_apply_flags`](https://zqzneptune.github.io/CGExplorer/reference/chime_apply_flags.md)`(``ds``, ``flags``)`\
`ds``$``plates``[`[`c`](https://rdrr.io/r/base/c.html)`(``"Plate_ID"``, ``"N_Flagged"``)``]`\
`#>   Plate_ID N_Flagged`\
`#> 1   Ctrl_1         2`\
`#> 2  DrugA_1         0`\
`#> 3   Ctrl_2         0`\
`#> 4  DrugA_2         0`\
`#> 5   Ctrl_3         0`\
`#> 6  DrugA_3         2`

### Judging the plates

A bad well is flagged; a bad *plate* is a different matter. A plate
fails only when its own controls say it cannot be read at all: every
blank grew, so the medium was contaminated, or no control grew, so
nothing on the plate grew for a reason that has nothing to do with the
strains.

\
`verdicts`` ``<-`` `[`chime_plate_qc`](https://zqzneptune.github.io/CGExplorer/reference/chime_plate_qc.md)`(``ds``)`\
`verdicts``[`[`c`](https://rdrr.io/r/base/c.html)`(``"Plate_ID"``, ``"N_Blank"``, ``"N_Blank_Grew"``, ``"N_Control"``, ``"N_Control_Flat"``, ``"QC_Passed"``)``]`\
`#>   Plate_ID N_Blank N_Blank_Grew N_Control N_Control_Flat QC_Passed`\
`#> 1   Ctrl_1      16            2        16              0      TRUE`\
`#> 2  DrugA_1      16            0        16              0      TRUE`\
`#> 3   Ctrl_2      16            0        16              0      TRUE`\
`#> 4  DrugA_2      16            0        16              0      TRUE`\
`#> 5   Ctrl_3      16            0        16              0      TRUE`\
`#> 6  DrugA_3      16            2        16              0      TRUE`\
`ds`` ``<-`` `[`chime_apply_plate_qc`](https://zqzneptune.github.io/CGExplorer/reference/chime_apply_plate_qc.md)`(``ds``, ``verdicts``)`

### Is there room to see an effect?

A strain that already reads near the top of the instrument’s range
cannot show that a treatment made it grow more.
[`chime_detector_qc()`](https://zqzneptune.github.io/CGExplorer/reference/chime_detector_qc.md)
reports that separately from the scoring, which cannot tell “no effect”
from “no room to see one”.

\
`mut`` ``<-`` ``ep``[``ep``$``Type`` ``==`` ``"Mutant"``, ``]`\
`det`` ``<-`` `[`chime_detector_qc`](https://zqzneptune.github.io/CGExplorer/reference/chime_detector_qc.md)`(``mut``, value_col ``=`` ``"Growth_AUC"``, read_col ``=`` ``"Growth_Max_OD_Raw"``,`\
`                         plate_col ``=`` ``"Plate_ID"``, screen_col ``=`` ``"Batch_ID"``,`\
`                         untreated ``=`` ``"Untreated"``, ceiling_od ``=`` ``1.4``)`\
[`table`](https://rdrr.io/r/base/table.html)`(``det``$``strain``$``Diagnostic_Status``)`\
`#> `\
`#> Linear_range `\
`#>          340`

### Is a plate’s pattern spatial?

\
`d`` ``<-`` `[`chime_endpoints`](https://zqzneptune.github.io/CGExplorer/reference/chime_endpoints.md)`(``ds``)`\
`d`` ``<-`` ``d``[``d``$``Type`` ``==`` ``"Mutant"``, ``]`\
`d``$``Value`` ``<-`` ``d``$``Growth_AUC`\
`diag`` ``<-`` `[`chime_spatial_diagnostic`](https://zqzneptune.github.io/CGExplorer/reference/chime_spatial_diagnostic.md)`(``d``, replicate_col ``=`` ``NULL``, control_label ``=`` ``"Untreated"``,`\
`                                 n_perm ``=`` ``199``)`\
`diag``[`[`c`](https://rdrr.io/r/base/c.html)`(``"Plate"``, ``"Contrast"``, ``"Edge_Amplitude"``, ``"Edge_P"``, ``"Flag"``)``]`\
`#>     Plate        Contrast Edge_Amplitude Edge_P  Flag`\
`#> 1 DrugA_1 matched_control      0.2880841  0.045 FALSE`\
`#> 2 DrugA_2 matched_control      0.3722781  0.015 FALSE`\
`#> 3 DrugA_3 matched_control      0.3017500  0.035 FALSE`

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

## 5. Looking at wells and plates

\
[`plot_chime_plate_map`](https://zqzneptune.github.io/CGExplorer/reference/plot_chime_plate_map.md)`(``ds``, ``ds``$``plates``$``Plate_ID``[``2``]``, ``"Growth_AUC"``)`

![](CGExplorer_files/figure-html/plate-map-1.png)

Flagged wells are outlined and crossed, so a QC decision is visible in
the same picture as the data it was made from.

\
[`plot_chime_growth_curves`](https://zqzneptune.github.io/CGExplorer/reference/plot_chime_growth_curves.md)`(``ds``, ``ds``$``plates``$``Plate_ID``[``1``:``2``]``)`

![](CGExplorer_files/figure-html/curves-1.png)

A single strain can be followed across plates:

\
[`plot_chime_growth_curves`](https://zqzneptune.github.io/CGExplorer/reference/plot_chime_growth_curves.md)`(``ds``, ``ds``$``plates``$``Plate_ID``[``1``:``2``]``, genes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"g001"``, ``"g002"``)``)`

![](CGExplorer_files/figure-html/one-strain-1.png)

## 6. Scoring

The package offers three methods, from the simplest to CHIME. They
answer the same question and disagree in instructive ways.

### Plate z-scores

\
`z`` ``<-`` `[`chime_score_zscore`](https://zqzneptune.github.io/CGExplorer/reference/chime_score_zscore.md)`(``ds``)`\
`z`\
`#> <chime_zscore_result> plate z-score on Growth_AUC`\
`#>   6 plates, 340 strain scores, 19 at |z| >= 2`\
`#>   note: Left out 4 flagged well(s).`

Each well becomes a z-score against its own plate’s library wells, and a
strain’s score is the difference between its treated and untreated
averages. There is no model and no sharing of information between
strains, so there is no p-value either: a hit is called on the size of
the difference alone.

### Quick scoring

\
`q`` ``<-`` `[`chime_score_quick`](https://zqzneptune.github.io/CGExplorer/reference/chime_score_quick.md)`(``ds``)`\
`q`\
`#> <chime_quick_result> quick scoring of selection (mock screen), endpoint Growth_AUC`\
`#>   6 plates (3 control, 3 treated); 0.3 s`\
`#>    Media  Drug Strains Hits Sensitive`\
`#>  MediumA DrugA     340   23        11`\
`#>   note: Left out 4 flagged well(s).`

A moderated t-test per strain. Fast, and enough to see whether a
selection of plates is worth a full analysis.

### CHIME

\
`res`` ``<-`` `[`chime_score`](https://zqzneptune.github.io/CGExplorer/reference/chime_score.md)`(``ds``)`\
`res`\
`#> <chime_result> benchmark on Growth_AUC`\
`#>   6 plates, 340 strain scores, 25 hit(s) at q < 0.05`\
`#>   plate weights: 0 of 6 below 1`\
`#>   spatial artifact on 1 plate(s): DrugA_2`\
`#>   note: Left out 4 flagged well(s). `\
`#>   note: 1 plate(s) detrended for a spatial artifact.`

CHIME is Chemogenomic Hierarchical Interaction Modeling with Empirical
Bayes. It adds what the other two leave out: the spatial safeguard,
weighting for plates that are noisier than their neighbours, blocking on
batch, and empirical-Bayes moderation, which lets strains lend each
other information about how variable a measurement of this kind is.

\
[`head`](https://rdrr.io/r/utils/head.html)`(`[`chime_hits`](https://zqzneptune.github.io/CGExplorer/reference/chime_hits.md)`(``res``)``[`[`c`](https://rdrr.io/r/base/c.html)`(``"Drug"``, ``"Gene"``, ``"Score"``, ``"SE"``, ``"Q_Value"``, ``"Direction"``)``]``)`\
`#>    Drug Gene     Score         SE      Q_Value Direction`\
`#> 1 DrugA g079  1.502843 0.07562522 3.951662e-05 resistant`\
`#> 2 DrugA g324 -1.471703 0.08714543 4.461876e-05 sensitive`\
`#> 3 DrugA g062 -1.252662 0.07397856 4.461876e-05 sensitive`\
`#> 4 DrugA g120 -1.212213 0.07821790 6.253944e-05 sensitive`\
`#> 5 DrugA g332  1.448143 0.09675964 6.253944e-05 resistant`\
`#> 6 DrugA g276  1.280453 0.08941014 7.422224e-05 resistant`

`Score` is in log2 units: `-1` means the strain grew half as well under
the treatment as the rest of the library did.

### Which plates were down-weighted, and why

\
`res``$``plate_weights`\
`#>        Drug   Plate Plate_Weight   Media`\
`#> 1     DrugA DrugA_1            1 MediumA`\
`#> 2     DrugA DrugA_2            1 MediumA`\
`#> 3     DrugA DrugA_3            1 MediumA`\
`#> 4 Untreated  Ctrl_1            1 MediumA`\
`#> 5 Untreated  Ctrl_2            1 MediumA`\
`#> 6 Untreated  Ctrl_3            1 MediumA`\
`res``$``spatial``[`[`c`](https://rdrr.io/r/base/c.html)`(``"Plate"``, ``"Edge_Amplitude"``, ``"Edge_P"``, ``"Flag"``)``]`\
`#>     Plate Edge_Amplitude Edge_P Flag`\
`#> 1 DrugA_2      0.3722781  0.008 TRUE`

Nothing in that is silent. A run records the settings it used:

\
`res``$``settings``$``preset`\
`#> [1] "benchmark"`\
`res``$``settings``$``weight_mode`\
`#> [1] "gated_mad"`\
`res``$``notes`\
`#> [1] "Left out 4 flagged well(s)."                 `\
`#> [2] "1 plate(s) detrended for a spatial artifact."`

### Comparing the three

\
`hits`` ``<-`` ``function``(``r``)`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``r``$``scores``$``Hit``)`\
[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``method ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"plate z-score"``, ``"quick"``, ``"CHIME"``)``,`\
`           hits ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``hits``(``z``)``, ``hits``(``q``)``, ``hits``(``res``)``)``)`\
`#>          method hits`\
`#> 1 plate z-score   19`\
`#> 2         quick   23`\
`#> 3         CHIME   25`

A longer list is not a better one.
[`vignette("chime-method")`](https://zqzneptune.github.io/CGExplorer/articles/chime-method.md)
compares the three on a screen whose true effects are known.

\
[`plot_chime_volcano`](https://zqzneptune.github.io/CGExplorer/reference/plot_chime_volcano.md)`(``res``)`

![](CGExplorer_files/figure-html/volcano-1.png)

\
[`plot_chime_profile`](https://zqzneptune.github.io/CGExplorer/reference/plot_chime_profile.md)`(``res``, `[`chime_hits`](https://zqzneptune.github.io/CGExplorer/reference/chime_hits.md)`(``res``)``$``Gene``[``1``]``)`

![](CGExplorer_files/figure-html/profile-1.png)

## 7. The biofilm endpoint

A well with more cells in it stains more, whether or not those cells
build more biofilm.
[`chime_decouple_biofilm()`](https://zqzneptune.github.io/CGExplorer/reference/chime_decouple_biofilm.md)
removes that part of the signal by fitting the stain against growth
within each plate, robustly, so that the strains which do have a biofilm
phenotype stand out from the line rather than bending it.

\
`ep2`` ``<-`` `[`chime_decouple_biofilm`](https://zqzneptune.github.io/CGExplorer/reference/chime_decouple_biofilm.md)`(`[`chime_endpoints`](https://zqzneptune.github.io/CGExplorer/reference/chime_endpoints.md)`(``ds``)``)`\
[`head`](https://rdrr.io/r/utils/head.html)`(`[`attr`](https://rdrr.io/r/base/attr.html)`(``ep2``, ``"slopes"``)``)`\
`#>   Plate_ID   Method     Slope`\
`#> 1  DrugA_1 bisquare 0.3815342`\
`#> 2   Ctrl_1 bisquare 0.3860842`\
`#> 3  DrugA_2 bisquare 0.3936503`\
`#> 4   Ctrl_2 bisquare 0.4020199`\
`#> 5  DrugA_3 bisquare 0.4042202`\
`#> 6   Ctrl_3 bisquare 0.4020187`

A slope near 1 means the stain tracked growth almost exactly. The
adjusted endpoint can then be scored like any other:

\
`bio`` ``<-`` `[`chime_score`](https://zqzneptune.github.io/CGExplorer/reference/chime_score.md)`(``ds``, endpoint ``=`` ``"Biofilm_Growth_Adjusted"``)`\
`bio`\
`#> <chime_result> benchmark on Biofilm_Growth_Adjusted`\
`#>   6 plates, 340 strain scores, 15 hit(s) at q < 0.05`\
`#>   plate weights: 0 of 6 below 1`\
`#>   note: Left out 4 flagged well(s).`

## 8. Getting the results out

\
`out`` ``<-`` `[`chime_export`](https://zqzneptune.github.io/CGExplorer/reference/chime_export.md)`(``res``, `[`file.path`](https://rdrr.io/r/base/file.path.html)`(`[`tempdir`](https://rdrr.io/r/base/tempfile.html)`(``)``, ``"my_screen"``)``)`\
[`basename`](https://rdrr.io/r/base/basename.html)`(``out``)`\
`#> [1] "chime_growth_auc_scores.csv"        "chime_growth_auc_hits.csv"         `\
`#> [3] "chime_growth_auc_plates.csv"        "chime_growth_auc_plate_weights.csv"`\
`#> [5] "chime_growth_auc_spatial.csv"       "chime_growth_auc_settings.txt"     `\
`#> [7] "chime_growth_auc_result.rds"`

The settings file records the engine’s settings, the package version and
when the run happened, so a result found later can be traced back to the
run that made it.
[`chime_result_code()`](https://zqzneptune.github.io/CGExplorer/reference/chime_result_code.md)
turns those settings back into the R code that reproduces it:

\
[`cat`](https://rdrr.io/r/base/cat.html)`(`[`chime_result_code`](https://zqzneptune.github.io/CGExplorer/reference/chime_result_code.md)`(``res``, dataset_file ``=`` ``"my_screen.rds"``)``, sep ``=`` ``"\n"``)`\
`#> # CHIME scoring, CGExplorer 0.5.0.9000`\
`#> library(CGExplorer)`\
`#> chime_options(control_label = "Untreated")`\
`#> ds <- chime_read_dataset("my_screen.rds")`\
`#> sel <- chime_select(ds, plates = c(`\
`#>   "Ctrl_1", "DrugA_1", "Ctrl_2", "DrugA_2", "Ctrl_3", "DrugA_3"`\
`#> ), growth_only = FALSE, name = "selection")`\
`#> res <- chime_score(`\
`#>   ds, sel,`\
`#>   endpoint = "Growth_AUC",`\
`#>   exclude_flagged = TRUE,`\
`#>   exclude_failed_plates = TRUE,`\
`#>   min_score = 0,`\
`#>   preset = "benchmark"`\
`#> )`\
`#> res`\
`#> chime_hits(res)`

Figures are saved with
[`ggplot2::ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html),
since every plot here is a `ggplot` object:

\
`ggplot2``::`[`ggsave`](https://ggplot2.tidyverse.org/reference/ggsave.html)`(``"volcano.png"``, `[`plot_chime_volcano`](https://zqzneptune.github.io/CGExplorer/reference/plot_chime_volcano.md)`(``res``)``, width ``=`` ``7``, height ``=`` ``5``, dpi ``=`` ``300``)`

And the dataset itself, QC decisions and all, is one file:

\
[`chime_write_dataset`](https://zqzneptune.github.io/CGExplorer/reference/chime_write_dataset.md)`(``ds``, ``"my_screen.rds"``)`

## Where to go next

- [`vignette("chime-method")`](https://zqzneptune.github.io/CGExplorer/articles/chime-method.md)
  explains what the estimator does and why.
- [`?chime_conventions`](https://zqzneptune.github.io/CGExplorer/reference/chime_conventions.md)
  lists the well types, endpoint names and treatment labels the package
  expects.
- [`?chime_simulate`](https://zqzneptune.github.io/CGExplorer/reference/chime_simulate.md)
  makes screens to try a method against, with a ground truth to check it
  with.
