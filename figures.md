# Figure guide: every PNG in `figures/`

There are 36 figures, in the order of the paper's story. **(P)** = in the paper (6 figures).
**(G)** = used in `study_guide.qmd`. Every number below comes from the CSV files in
`data/processed/` (I checked each one) or was read off the figure.

Each entry has: **made by**, **axes and colours**, **how to read it**, **the one thing it
shows**, and **professor asks → good answer**.

At the end: **a 9-figure plan for the 12-minute talk**.

---

## 1. Data and the wet/dry definition

### `station_map.png` (P, G)
- **Made by:** `03_plot_station_map.jl`
- **Axes and colours:** x = longitude (negative = West), y = latitude (negative = South).
  Background colour = mean daily rain in Feb–Apr 1979–2002 for each 0.5° CPC square
  (white ≈ 3, dark blue ≈ 10 mm/day; white top-right = ocean, no data). Black dots =
  towns, numbered as in the paper. Red boxes = the square used for each town.
- **How to read it:** (1) Find each number. (2) Check that its red box contains the dot.
  (3) Look at the colour inside each box: that's how wet the station is on average.
- **The one thing it shows:** all 10 towns fall in **10 different squares**, and the
  coast and the north-west highlands are wetter (Camocim 8.2, Ibiapina 7.8 mm/day)
  than the interior (Boa Viagem 4.7, Campos Sales 4.8).
- **Professor asks:** "Station 10 sits almost on the edge of its square. Does that matter?"
  **Answer:** "It could. A town near an edge is only loosely represented by one square.
  Its neighbour, station 9, is in the square just south, and their wet/dry correlation is
  0.66, one of the highest. Averaging neighbouring squares would be a reasonable alternative."

### `cutoff_curves.png` (P, G)
- **Made by:** `04_choose_cutoff.jl`
- **Axes and colours:** x = wet-day cutoff (mm), y = fraction of Feb–Apr days that count as
  wet. One coloured line per station (colours repeat; hard to tell apart). Grey band = the
  paper's approximate range (0.25–0.55). Dashed line = the chosen 5.32 mm.
- **How to read it:** (1) At x = 0, every line starts at 0.86–0.95. (2) Follow the lines
  down as the cutoff rises. (3) At the dashed line, see where the lines cross it.
- **The one thing it shows:** with "> 0 mm" almost every day is wet (86–95%); at 5.32 mm
  the **average** wet fraction is **0.375**, the paper's average (`cutoffs.csv`).
- **Professor asks:** "Why one cutoff for all stations instead of one per station?"
  **Answer:** "A separate cutoff per station would force each station to the paper's eyeballed
  number. One cutoff keeps the real differences between wetter and drier squares. I saved
  both versions (`ceara_wet_perstation.csv`) but used the common one."

### `study_01_cutoff_example.png` (G)
- **Made by:** `11_study_figures.jl`
- **Axes and colours:** (a) bars = daily rain (mm) at Canindé's square, Feb–Apr 1983; blue
  bars are above the red dashed 5.32 mm line (wet), grey are below (dry). (b) the same 90
  days as wet (blue blocks) or dry (black line), with each dry spell's length written above
  it; red = the longest.
- **How to read it:** (1) In (a), find bars above the red line. (2) In (b), each gap between
  blue blocks is a dry spell. (3) The red one is the season's longest.
- **The one thing it shows:** 9 dry spells, mean 7.8 days, **longest 18 days** (days ≈ 15–32).
- **Professor asks:** "Several days inside that 18-day spell had 1–4 mm. Is that really dry?"
  **Answer:** "For a crop or a reservoir, 1–4 mm averaged over 55 km is close to nothing,
  but the label does depend on the cutoff. With 1 mm, this spell would be broken up. That is
  why the cutoff is my first limitation."

### `study_02_two_seasons.png` (G)
- **Made by:** `11_study_figures.jl`
- **Axes and colours:** for 1983 (top) and 1985 (bottom): rows = 10 stations, columns = 90
  days; blue = wet, light = dry. The strip above = the HMM's most likely state each day
  (Viterbi): sand = 1 dry, orange = 2 south, green = 3 north, blue = 4 wet.
- **How to read it:** (1) Look for vertical blue stripes (many stations wet on the same day).
  (2) Look for all-light columns (all dry). (3) Compare the strip colour with the pattern below it.
- **The one thing it shows:** stations rain **together** and years differ hugely. 1983
  (x = −2.19): all 10 dry on **51%** of days; 1985 (x = +2.08): **1%**.
- **Professor asks:** "Isn't the state strip just a re-description of the data?"
  **Answer:** "Yes, Viterbi reads the states off the observed rain. The HMM itself uses the
  same odds every year. Predicting a sand-coloured year *before* it happens is the NHMM's job."

---

## 2. The seasonal covariate (ECHAM4.5)

### `echam_seasonal_cycle.png` (G)
- **Made by:** `05_check_echam.jl`
- **Axes and colours:** x = month, y = ECHAM mean rain (mm/day) over the 3 model squares
  with stations, 1979–2002. Blue bars = Feb–Apr. (The title is cut off on the right.)
- **How to read it:** find the tallest bars.
- **The one thing it shows:** the rainy season peaks in **March (6.4 mm/day)**; Feb 5.8, Apr 5.2;
  Aug–Oct ≈ 0.
- **Professor asks:** "Why not include January (4.6 mm/day)?"
  **Answer:** "January is the pre-season, and I copied the paper's 90-day season so the
  comparison is like with like. Including it would mix two different regimes."

### `echam_domain_map.png` (G)
- **Made by:** `05_check_echam.jl`
- **Axes and colours:** Left: tan = land (from CPC), grey grid = ECHAM's 2.8° squares,
  dashed blue = box downloaded from IRI (80°W–0°, 21°S–7°N), red = the 3 ECHAM squares
  containing stations. Right: zoom; orange = the 0.5° CPC squares; crosses = ECHAM square centres.
- **How to read it:** compare the sizes of a red ECHAM square and an orange CPC square.
- **The one thing it shows:** one ECHAM square (≈ 300 km) covers several stations, so the
  covariate is a **regional** number, averaged over **3 squares**.
- **Professor asks:** "Why did you download such a big box if you only use 3 squares?"
  **Answer:** "The big box was for the PCA plan. I ended up using the simpler local average.
  PCA over the box is listed as future work."

### `echam_fma_map.png` (G)
- **Made by:** `05_check_echam.jl`
- **Axes and colours:** longitude × latitude; colour = ECHAM mean Feb–Apr rain (mm/day);
  red = the 3 squares used; dots = stations.
- **How to read it:** find the wet band and where Ceará sits on it.
- **The one thing it shows:** Ceará is on the **southern edge** of the wet band near the
  equator. That band's north–south position is what makes Ceará's rainy season vary from year to year.
- **Professor asks:** "What physical feature is that wet band?"
  **Answer:** "It's the tropical rain belt (the ITCZ). In Feb–Apr it moves furthest south. When the
  Atlantic south of the equator is warm, it reaches Ceará and the season is wet." (Say it at
  that level. Don't go deeper unless you've read up on it.)

### `echam_cpc_correlation_map.png` (G)
- **Made by:** `05_check_echam.jl`
- **Axes and colours:** colour = correlation, over 24 years, between ECHAM Feb–Apr rain at each
  square and the observed CPC Feb–Apr rain averaged over the 10 stations (blue = positive,
  red = negative); black boxes = the 3 squares used.
- **How to read it:** look for the dark-blue region and check that the black boxes are inside it.
- **The one thing it shows:** the squares used sit inside a large high-correlation region
  stretching east over the Atlantic, so **the local average is a sensible covariate**.
- **Professor asks:** "Could a bigger area give a better covariate?"
  **Answer:** "Possibly, because the high-correlation band extends far east. That is exactly what
  PCA or CCA would test. I didn't do it, and I list it as a limitation."

### `echam_vs_cpc_fma.png` (G)
- **Made by:** `05_check_echam.jl`
- **Axes and colours:** Left: year (x) vs. standardized anomaly (y); blue = CPC observed, orange =
  ECHAM. Right: each dot one year, ECHAM (x) vs. CPC (y), labelled with the last two digits.
- **How to read it:** on the left, do the lines go up and down together? On the right, do the dots follow a line?
- **The one thing it shows:** **r = 0.81**. The model gets the big years: 1983 dry, 1985 wet.
- **Professor asks:** "0.81 with observed SSTs. What would a real forecast give?"
  **Answer:** "Less, because a real forecast must also predict the sea temperatures. So 0.81 is a
  best case, and so is every skill number downstream."

---

## 3. The baseline

### `study_04_baseline_probs.png` (G)
- **Made by:** `11_study_figures.jl`
- **Axes and colours:** rows = stations; x = probability. Orange = P(wet | dry yesterday) = p01;
  blue = P(wet | wet yesterday) = p11. Bars = 90% posterior intervals.
- **How to read it:** at each station, the gap between orange and blue = how "sticky" wet days are.
- **The one thing it shows:** p11 is far above p01 everywhere (Acopiara **0.21 vs. 0.61**), so wet
  days come in runs. The intervals are narrow (about ±0.02–0.03) because there is a lot of data.
- **Professor asks:** "If the baseline gets each station right, why isn't it enough?"
  **Answer:** "Because it treats stations as strangers: the chance that all 10 are dry is the
  product of their dry chances, about 0.9%, while 22% is observed. Region-wide dry days are what hurt a reservoir system."

---

## 4. The HMM

### `hmm_K4_cut5.32_state_maps.png` (P, G)
- **Made by:** `06_fit_hmm.jl` (K = 4)
- **Axes and colours:** one panel per state; dots = stations at lon/lat; colour = posterior-mean
  P(wet) (white 0 → dark blue 1). The stations are not labelled, so use `station_map.png`. (The y-label is cut off.)
- **How to read it:** (1) State 1 all pale. (2) State 2: dark in the south (bottom). (3) State 3:
  dark in the north/east (top). (4) State 4: all dark.
- **The one thing it shows:** four physically sensible patterns: dry everywhere (0.02–0.18),
  south (Barbalha 0.60), north/east (Aracoiaba 0.81), wet everywhere (0.71–0.96).
- **Professor asks:** "Did you name the states, or did the model find them?"
  **Answer:** "The model found them. I only sorted them by average wetness and gave them names
  afterwards from these maps."

### `study_05_hmm_transitions.png` (G)
- **Made by:** `11_study_figures.jl`
- **Axes and colours:** (a) heat map: row = today's state, column = tomorrow's; number = probability.
  (b) bars = average days per visit, 1/(1 − P(stay)).
- **How to read it:** read along a row (it adds to about 1). The diagonal = staying.
- **The one thing it shows:** the dry state is the stickiest (**0.79 → 4.7 days per visit**), and the
  weather almost never jumps from dry to wet (0.01).
- **Professor asks:** "Your Table 2 says 0.19 for 3→4 and this figure says 0.18. Which is right?"
  **Answer:** "The value is 0.185 to three decimals, and the full-precision value rounds to 0.18. I'll fix
  the table." (See `todo.md` item 7.7.)

### `study_06_where_rain_comes_from.png` (G)
- **Made by:** `11_study_figures.jl`
- **Axes and colours:** one stacked bar per station: height = model wet-day frequency, split
  by state (sand/orange/green/blue); legend % = **long-run** share of days in each state
  (36/18/20/25). Black diamonds = observed wet-day frequency.
- **How to read it:** check that the bar tops match the diamonds, then see which colour dominates.
- **The one thing it shows:** most rain days come from state 4; the south gets extra from state 2, the
  north from state 3. The model is consistent with the data (Acopiara 0.35 vs. 0.34 observed).
- **Professor asks:** "Why 36% for state 1 here but 39% in your paper?"
  **Answer:** "36% is the long-run share implied by the transition matrix. 39% is the share of the
  observed days assigned to state 1 by Viterbi. They estimate the same thing in two ways, and they're close."

### `hmm_K4_cut5.32_states_by_year.png` (G)
- **Made by:** `06_fit_hmm.jl`
- **Axes and colours:** x = year, y = fraction of that season's days in each state (Viterbi); default
  colours (state 1 blue, 2 orange, 3 green, **4 purple**; not the study-figure colours).
- **How to read it:** follow the blue line (state 1) for the dry years.
- **The one thing it shows:** years differ hugely: state 1 covers **68%** of days in 1983 and 1998 but
  **2%** in 1985, when state 4 covers 79%.
- **Professor asks:** "Does the HMM predict this variation?"
  **Answer:** "No. The HMM uses the same transition matrix every year; this comes from fitting states
  to each year's observed rain. That gap is what motivates the NHMM."

### `hmm_K4_cut5.32_trace.png` (G)
- **Made by:** `06_fit_hmm.jl`
- **Axes and colours:** x = draw number (1–1,000, after warm-up), y = value; blue and orange = the 2
  chains. Top: P(wet) at Acopiara in each state. Bottom: P(stay) in each state.
- **How to read it:** a good trace is a flat "hairy caterpillar", with the two colours on top of each
  other and no trends or jumps.
- **The one thing it shows:** good mixing; max R-hat **1.006**, min ESS **513** (`hmm_K4_cut5.32_fit.csv`).
  No label swaps.
- **Professor asks:** "Trace plots show 8 of 55 parameters. How do you know the others are fine?"
  **Answer:** "R-hat and ESS were computed for all of them (init, transitions, rain probabilities):
  the worst R-hat was 1.006 and the lowest ESS 513."

### `study_07_bic.png` (G)
- **Made by:** `11_study_figures.jl`
- **Axes and colours:** (a) BIC bars for all five models (grey = baseline, blues = HMMs, navy = K = 4,
  purple = NHMM). (b) Zoom on the HMMs and NHMM.
- **How to read it:** lower is better; look for where the drop flattens.
- **The one thing it shows:** baseline → HMM is a 3,900+ point improvement. 3 → 4 states drops
  **309**, 4 → 5 only **49** (an elbow). The NHMM is 18 above the K = 4 HMM.
- **Professor asks:** "BIC picks K = 5. Why ignore it?"
  **Answer:** "I don't ignore it, I weigh it. The gain is small, the extra state is poorly pinned
  down (Guaraciaba 0.30–0.66), and K = 4 matches the paper. I'd check with cross-validation."

### `hmm_K3_cut5.32_state_maps.png` (G)
- **Made by:** `06_fit_hmm.jl` with K = 3
- **Axes and colours:** as the K = 4 maps.
- **The one thing it shows:** with 3 states, the **north and south partly-wet states merge** into one
  "moderate everywhere" state (0.20–0.64), so the model can't tell a southern rain day from a northern one.
- **Professor asks:** "Why is losing that split important?"
  **Answer:** "North and south are different catchments; a model that can't separate them can't
  say which reservoirs get rain."

### `hmm_K3_cut5.32_states_by_year.png`
- **Made by:** `06_fit_hmm.jl` with K = 3
- **Axes and colours:** as the K = 4 version.
- **The one thing it shows:** the same dry/wet years show up with 3 states (state 3 = wet covers **86%** of
  1985), so the year-to-year signal does not depend on K.
- **Professor asks:** "So does K matter for your question?"
  **Answer:** "For which years are dry, not much. For spatial detail and fit (BIC −309), yes."

### `hmm_K3_cut5.32_trace.png`
- **Made by:** `06_fit_hmm.jl` with K = 3
- **The one thing it shows:** clean mixing; max R-hat 1.003, min ESS 1,450 (`hmm_K3_cut5.32_fit.csv`).
- **Professor asks:** "Why does ESS fall as K grows (1,450 → 513 → 405)?"
  **Answer:** "More states means more parameters and states that look more alike, so the sampler
  moves more slowly. Each draw tells you less."

### `hmm_K5_cut5.32_state_maps.png`
- **Made by:** `06_fit_hmm.jl` with K = 5
- **The one thing it shows:** the extra state (**state 2 of 5** after sorting) is a **north-west** state
  (Camocim 0.53, Ibiapina 0.74, Guaraciaba 0.47, others 0.06–0.22). It has the widest intervals
  (Guaraciaba 0.30–0.66).
- **Professor asks:** "Is that north-west state physically real?"
  **Answer:** "It could be coastal or highland rain. But its wide intervals and the label swaps in the
  trace say 24 seasons can't pin it down, so I didn't build on it."

### `hmm_K5_cut5.32_states_by_year.png`
- **Made by:** `06_fit_hmm.jl` with K = 5
- **The one thing it shows:** the dry state (1) and wet state (5, **73%** of 1985) behave as in K = 4; the
  middle states are small and noisy.
- **Professor asks:** "What does K = 5 add?" **Answer:** "Mostly a split of the middle states; the big
  dry/wet signal is unchanged."

### `hmm_K5_cut5.32_trace.png`
- **Made by:** `06_fit_hmm.jl` with K = 5
- **How to read it:** look at states 2 and 3 in the top row: occasional **spikes** (e.g., state 2 jumps to 0.5).
- **The one thing it shows:** **label switching that sorting didn't fully fix.** States 2–4 have similar
  average wetness (0.27 / 0.39 / 0.50, my check), so in a few draws they swap places. Max R-hat is still 1.007.
- **Professor asks:** "Why didn't R-hat catch it?"
  **Answer:** "The swaps are rare and happen in both chains, so the chains still agree overall. This is
  one more reason to distrust the fifth state."

---

## 5. Baseline vs. HMM: posterior predictive checks

### `study_03_simulated_seasons.png` (G)
- **Made by:** `11_study_figures.jl` (posterior-mean parameters)
- **Axes and colours:** four panels, stations × days, blue = wet: observed 1983; one baseline season;
  one HMM season; one NHMM season with 1983's x.
- **How to read it:** look for vertical stripes and all-dry columns.
- **The one thing it shows:** the baseline makes **salt-and-pepper** noise (0% all-dry days in this
  season; 1% on average). The HMM makes stripes (20% on average). The NHMM given 1983's forecast
  makes a dry season (**38%** on average; observed 51%).
- **Professor asks:** "One simulated season is an anecdote. Where is the evidence?"
  **Answer:** "Right, this is an illustration. The evidence is the 500-simulation statistics in
  Table 3 and the next figures."

### `compare_K4_cut5.32_wet_stations.png` (G)
- **Made by:** `08_simulate_compare.jl`
- **Axes and colours:** x = number of stations wet on a day (0–10), y = share of days. Bars = observed;
  orange = baseline; teal = HMM (mean, 90% range).
- **How to read it:** compare the dots with the bars, especially at 0 and 10.
- **The one thing it shows:** observed 0 stations wet: **22.0%**; HMM 20.7%; baseline **0.9%**. The baseline
  piles up at 3–4 stations (a binomial shape); real rain is "all or nothing".
- **Professor asks:** "What is the shape the baseline produces, and why?"
  **Answer:** "Independent stations each wet ~37% of the time give a binomial-like count centred
  near 3–4 wet stations. Real days are mostly all dry or widely wet."

### `compare_K4_cut5.32_correlation.png` (G)
- **Made by:** `08_simulate_compare.jl`
- **Axes and colours:** each dot = one of 45 station pairs; x = observed correlation of daily wet/dry,
  y = simulated (mean ± 90% range). Dashed line = perfect. Left baseline (orange), right HMM (teal).
- **How to read it:** dots on the dashed line = right.
- **The one thing it shows:** baseline: every pair near **0** (observed 0.19–0.68, mean 0.40). HMM: close
  to the line, mean error **0.03**, 37 of 45 inside the range. The two pairs below the line at
  ~0.66–0.68 are neighbours (Aracoiaba–Canindé, Guaraciaba–Ibiapina).
- **Professor asks:** "Why does the HMM under-simulate the closest neighbours?"
  **Answer:** "Within a state, stations are independent, so the only link is the shared state. Two
  squares next to each other share small storms too, which the 4 regional states can't represent."

### `compare_K4_cut5.32_persistence.png` (G)
- **Made by:** `08_simulate_compare.jl`
- **Axes and colours:** each dot = one station; x = observed P(wet | wet yesterday), y = simulated.
- **The one thing it shows:** baseline exact (fitted to it); HMM **below the line at every station**,
  8 of 10 outside the 90% range (Acopiara 0.54 vs. 0.61).
- **Professor asks:** "Why is the HMM's persistence too low, mechanically?"
  **Answer:** "Given the state, each station flips a fresh coin each day. All memory is in the state, and
  a state visit lasts only 2–5 days. Real stations remember a bit more than that."

### `compare_K4_cut5.32_dry_spells.png` (P, G)
- **Made by:** `08_simulate_compare.jl`
- **Axes and colours:** x = dry-spell length L (days), y = P(spell ≥ L) on a **log scale**; dots = observed;
  orange = baseline, teal = HMM (line = mean, band = 90% range). Spells pooled over stations and seasons.
- **How to read it:** a log axis turns "halving" into equal steps. Where the dots sit **above** the bands,
  the models make such spells too rare.
- **The one thing it shows:** fine up to about 10 days, then the dots run above both bands. At 20 days,
  observed **0.025** vs. ≈ 0.01 (HMM) and ≈ 0.008 (baseline) (my check): long spells are 2.5–3× too rare.
- **Professor asks:** "So why trust any risk number from these models?"
  **Answer:** "I treat them as a floor. The models are honest about the direction of their error, and in
  dry-looking years the observed risk (79%) is indeed above the model's (62%)."

### `compare_K4_cut5.32_longest_dry.png` (G)
- **Made by:** `08_simulate_compare.jl`
- **Axes and colours:** x = station; y = average longest dry spell per season (days); black = observed,
  orange = baseline, teal = HMM (mean, 90% range).
- **The one thing it shows:** both models are short at almost every station; the HMM is closer (average
  13.9 vs. 13.0; observed **15.6**). Worst: Crateús (19.3 observed vs. HMM 16.1) and Camocim (12.0 vs. 9.3).
- **Professor asks:** "Your Discussion says the baseline is as good as the HMM for single stations. This figure disagrees."
  **Answer:** "For the *mean* spell length, yes; for the *longest* spell the HMM is closer. I'll correct
  that sentence." (See `todo.md` item 7.2.)

---

## 6. The NHMM

### `study_08_nhmm_dial_rows.png` (G)
- **Made by:** `11_study_figures.jl`
- **Axes and colours:** four panels = four rows of the transition matrix ("today in state i"). x = ECHAM x
  (−2.5 to +2.5); y = stacked probability of tomorrow's state (sand/orange/green/blue). Ticks at the bottom =
  the 24 years' x; dotted = x = ±1.
- **How to read it:** pick a panel, move left to right, watch which colour grows.
- **The one thing it shows:** from the dry state, P(stay dry) falls from **0.83 (x = −1) to 0.69 (x = +1)**;
  from the north state, the chance of drying out shrinks as x rises.
- **Professor asks:** "Is the curve shape assumed or learned?"
  **Answer:** "The shape (softmax, straight lines in log-odds) is assumed; the slopes b are learned."

### `study_09_nhmm_dial_summary.png` (G)
- **Made by:** `11_study_figures.jl`
- **Axes and colours:** x = ECHAM x; (a) y = long-run share of days in each state; (b) y = P(stay). Lines =
  posterior mean, bands = 90% intervals; colours = states.
- **The one thing it shows:** the dry state covers **56% of days at x = −1 vs. 18% at x = +1**; the south
  state (orange) is flat at ~0.18 (no effect).
- **Professor asks:** "Your bands widen at the ends. Why?"
  **Answer:** "Few years have |x| > 1.5 (only 1983 and 1985 beyond 2), so the model is extrapolating there."

### `nhmm_K4_cut5.32_trace.png` (G)
- **Made by:** `09_fit_nhmm.jl`
- **Axes and colours:** 2 chains × 2,000 draws. Top: P(wet) at Acopiara per state. Bottom: P(stay in state)
  in a dry-looking minus wet-looking year.
- **The one thing it shows:** good mixing; the bottom row sits away from 0 for states 1, 3, 4 and around 0
  for state 2. 75 of 76 checked quantities R-hat < 1.01; worst **1.015**; min ESS **1,213**.
- **Professor asks:** "1.015 fails your threshold. Why accept it?"
  **Answer:** "The two chains disagree by 0.01 (0.16 vs. 0.17) on one transition probability that isn't
  part of any conclusion, and the ESS is large. I'd run longer before publishing, and I report it."

### `nhmm_K4_cut5.32_by_year.png` (G)
- **Made by:** `09_fit_nhmm.jl`
- **Axes and colours:** x = year. Top: longest dry spell (avg. over stations); bottom: share of all-dry days.
  Blue line + band = NHMM mean and 90% range of simulated seasons; grey dashed = HMM (flat); black = observed.
- **How to read it:** does the blue line follow the dots? The grey line can't.
- **The one thing it shows (in-sample):** correlation **0.70** (longest) and **0.86** (all-dry). ⚠ The legend
  **hides 1980 and 1981** (25.3 and 26.5 days).
- **Professor asks:** "This is in-sample. Couldn't it just be memorizing?"
  **Answer:** "That's why I ran cross-validation: out of sample it stays at 0.65 and 0.82."

### `study_10_echam_vs_dryspells.png` (G)
- **Made by:** `11_study_figures.jl`
- **Axes and colours:** each dot = a year (labelled); x = ECHAM x; y = (a) longest dry spell, (b) all-dry share.
  Blue = NHMM in-sample prediction; orange dashed = straight line fitted to the dots.
- **The one thing it shows:** dry spells fall as x rises (**r = −0.70** and **−0.86**). The NHMM curve is
  flatter than the line at the dry end (1983: 20.9 vs. observed 22.3). Big misses: 1981 (26.5) and 1989 (22.3)
  at near-average x.
- **Professor asks:** "Why does the straight line do as well as the NHMM?"
  **Answer:** "Because the NHMM's year-to-year prediction depends only on x. Its predictions correlate
  −0.99 with x, so it can only rank years the way x does. Its correlation with the observations is
  capped near |cor(x, obs)| = 0.70. To beat the line, I'd need a better covariate, not a fancier model."

---

## 7. Out-of-sample test

### `study_11_cv_scheme.png` (G)
- **Made by:** `11_study_figures.jl`
- **Axes and colours:** columns = years; rows = fold A / fold B; blue = training, orange = predicted.
- **The one thing it shows:** each year is predicted exactly once, by a model that never saw it.
- **Professor asks:** "Why odd/even rather than the first half vs. the second half?"
  **Answer:** "Interleaving puts both decades in each half, so a slow change over time doesn't look like
  forecast failure. The cost: each fit sees only 12 seasons."

### `nhmm_cv_K4_cut5.32_by_year.png` (P, G)
- **Made by:** `10_nhmm_crossval.jl` (Parts B–C)
- **Axes and colours:** as `nhmm_..._by_year.png`, but out of sample: blue = NHMM (90% range), orange
  triangles = straight line on ECHAM, grey dashed = climatology (training-half average: it
  zig-zags between 14.2 and 17.0), black = observed.
- **How to read it:** follow the dots against the blue band and the orange line.
- **The one thing it shows:** out of sample, the NHMM still tracks good and bad years (**r = 0.65**,
  skill **0.39**; all-dry 0.82 / 0.63), but runs low in **17 of 24** years. The observed value falls inside the
  blue band in **21 of 24** years (my check). The orange line dips to an impossible **−7%** in 1985.
  ⚠ The legend **hides 1980 and 1981** again.
- **Professor asks:** "The climatology line zig-zags. Isn't that a weak reference that flatters your skill?"
  **Answer:** "Yes, a bit: the two training halves average 17.0 and 14.2 days. Against the all-years
  average, the NHMM's skill is about 0.27 (0.40 bias-corrected), still above zero, and the line's is
  0.44. The conclusion holds, but the exact skill numbers are uncertain with 24 years."

---

## 8. The decision

### `nhmm_K4_cut5.32_dryspell_risk.png` (P, G)
- **Made by:** `10_nhmm_crossval.jl` (Part A)
- **Axes and colours:** x = dry-spell threshold (10, 15, 20 days); y = chance that a typical station has such
  a spell in the season. Circles with bars = models (blue NHMM dry-looking x = −1, orange average, green
  wet-looking x = +1, purple HMM; 90% intervals). Diamonds = observed (olive driest-looking third, teal all
  years, pink wettest-looking third).
- **How to read it:** pick a threshold (15 days). Read blue, orange, green: the forecast moves the risk. Then
  compare each with the diamond of the same kind.
- **The one thing it shows:** ≥ 15 days: **0.62 / 0.36 / 0.13** (NHMM dry / average / wet) vs. **0.37** (HMM,
  every year). Observed: **0.79 / 0.50 / 0.14**. The observed 0.79 sits **above** the NHMM's interval (0.52–0.71), so the
  risks are a floor.
- **Professor asks:** "The observed diamonds have no error bars. How uncertain are they?"
  **Answer:** "Quite: each third is 8 seasons, and stations in the same season are correlated, so it's
  fewer than 80 independent cases. The direction is solid, but the exact 0.79 is not."

---

## Talk plan: 9 figures for 12 minutes

About 70–80 seconds per figure, plus a title slide (15 s) and a recommendation slide (60 s). Target 11:00.

| # | Figure | One sentence to say |
|:-:|:--|:--|
| 1 | `station_map.png` | "Ten towns in semi-arid Ceará, Brazil; for each I take the 55-km square of NOAA's gridded rain that contains it, February to April, 1979–2002." |
| 2 | `study_01_cutoff_example.png` | "A day is wet if the square got more than 5.32 mm, which matches the paper's gauges; a dry spell is a run of dry days, and this town's longest in 1983 was 18 days." |
| 3 | `study_02_two_seasons.png` | "Two real seasons show the whole story: stations rain together, and in 1983 all ten were dry on half the days, versus 1% in 1985. So, can we tell such a year ahead of time?" |
| 4 | `hmm_K4_cut5.32_state_maps.png` | "The hidden Markov model explains each day with one of four shared weather states (dry everywhere, south, north, wet everywhere), and each station rains with its own chance in each state." |
| 5 | `compare_K4_cut5.32_wet_stations.png` | "First assumption: if stations are independent, all-dry days happen 0.9% of the time instead of 22%; sharing a weather state fixes that." |
| 6 | `compare_K4_cut5.32_dry_spells.png` | "But both models make long dry spells two to three times too rare, so every risk I show next is a floor." |
| 7 | `study_09_nhmm_dial_summary.png` | "Second assumption: let a seasonal climate-model forecast turn a dial on the daily odds. In a dry-looking year the dry state covers 56% of days, in a wet-looking year 18%." |
| 8 | `nhmm_cv_K4_cut5.32_by_year.png` (fixed legend) | "Tested on years it never saw, it still tracks good and bad seasons (correlation 0.65), though a simple straight line on the forecast does about as well." |
| 9 | `nhmm_K4_cut5.32_dryspell_risk.png` | "For the manager: a 15-day dry spell has about a 62% chance when the forecast looks dry, 36% in an average year and 13% when it looks wet; observed dry-looking years were even worse, 79%." |

**Recommendation slide (no figure):** "When the seasonal forecast looks dry, save extra water: a long
dry spell is likely, and the model, if anything, understates it. Caveats: the forecast here is a best case,
and there are only 24 years of data. What would change it: a real January forecast with much less skill."

**Backup slides for questions:** `study_07_bic.png` (why K = 4), `cutoff_curves.png` (why 5.32 mm),
`study_10_echam_vs_dryspells.png` (why the line ties the NHMM), `nhmm_K4_cut5.32_trace.png` (convergence).
