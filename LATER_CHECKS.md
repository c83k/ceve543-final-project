# Checks to do after the first full analysis

These are extra questions to come back to **once the main analysis runs end to end**
(HMM + NHMM with the current choices). Each one changes one choice, reruns, and asks:
*do the conclusions change?* Report the answers in `index.qmd` (Discussion).

## 1. Wet-day cutoff (sensitivity test)

- **Current choice:** one cutoff for all stations, 5.32 mm (`scripts/04_choose_cutoff.jl`).
- **Question:** do the key results (number of states K, state maps, dry-spell lengths)
  change with a different cutoff, e.g. 1 mm?
- **Before relying on 5.32 mm:** check the paper's target wet-day fractions
  (`paper_target` in script 04) against Fig. 1 / Fig. 2 of Robertson et al. (2004).

## 2. NHMM covariate: large-scale pattern vs. local squares

- **Current plan:** PCA on ECHAM4.5 Feb–Apr rain over the whole downloaded area
  (80°W–0°, 21°S–7°N); the leading PC is the covariate.
- **Why:** the model is better at large-scale patterns than at individual squares, and
  the pattern many squares share has less noise than any single square.
- **Worry:** PCA finds the biggest pattern in whatever area it is given, which might
  not be the pattern that matters for Ceará.
- **Checks:**
  - Does the leading PC correlate with Ceará's observed (CPC) Feb–Apr rain?
  - Compare with the simpler covariate: the average of the 3 ECHAM squares that contain
    stations (`scripts/05_check_echam.jl`). Does the NHMM do better with the PC or with
    the local average? (Tests whether the large-scale pattern adds information.)
  - Does the result change with a smaller PCA area, e.g. only the region where ECHAM
    rain correlates with Ceará (`figures/echam_cpc_correlation_map.png`)?
  - What area did the paper use for its GCM covariate? Match it or justify the difference.
