# CGExplorer: Chemogenomic Screening Analysis, Quality Control and Scoring

Analysis of chemogenomic plate-reader screens: libraries of strains
grown in multi-well plates, with and without treatments, read over time
and optionally stained for biofilm. Reads the instrument's exports,
corrects blanks, reduces each well to its growth endpoints, flags wells
and plates that cannot be believed, and scores strain-by-treatment
interactions with CHIME, Chemogenomic Hierarchical Interaction Modeling
with Empirical Bayes: a hierarchical linear model with empirical-Bayes
moderation, weighting for noisy plates and a safeguard against spatial
artifacts. Simpler plate z-score and moderated t-test methods are
provided for comparison, screens can be simulated with a known ground
truth, and a Shiny application is included.

## See also

Useful links:

- <https://github.com/zqzneptune/CGExplorer>

- <https://zqzneptune.github.io/CGExplorer/>

- Report bugs at <https://github.com/zqzneptune/CGExplorer/issues>

## Author

**Maintainer**: Qingzhou Zhang <zqzneptune@hotmail.com>

Authors:

- Qingzhou Zhang <zqzneptune@hotmail.com>
