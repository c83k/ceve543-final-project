# CEVE 543 Final Project — Context for Claude Code

## Who I am and how to help me
- Chan Kim, Professional Master's student in Environmental Engineering at Rice (graduating Fall 2026).
- I'm new to HMMs, downscaling, and Bayesian modeling. **Explain things in simple English, with small examples.** Define jargon the first time it appears.
- I've used Julia in VS Code for the course labs. I use GitHub Desktop for commits.
- This is my own graded work (see course collaboration/AI policy). Help me understand and build it; don't just hand me a finished project. I need to be able to explain every choice in a one-on-one oral defense.

## Course and project
- Course: CEVE 543 (Hydroclimate Hazards and Extremes), Rice, Prof. James Doss-Gollin.
- Project page: https://ceve543.github.io/assessments/final-project/
- Requirements: answer a hazard question tied to a decision; compare at least two approaches that differ in a key assumption; use a tool/method beyond the labs; judge credibility with course methods (diagnostics, out-of-sample checks, uncertainty).

### Key dates
- Peer review: Mon Nov 23 (bring draft methods section)
- **Paper (≤10 pages), memo (1 page), code + README, AI use statement: Fri Dec 4**
- Defense: talk (12 min) + one-on-one questions during finals (30 pts; questions on the method, the tool, and my choices)

## The plan (agreed with the professor, Nov 2026)
Redo **Robertson, Kirshner & Smyth (2004), "Downscaling of daily rainfall occurrence over northeast Brazil using a hidden Markov model," J. Climate 17, 4407–4424**, and compare my results with theirs.

1. **Data:** daily rainfall at the paper's 10 station locations in Ceará, Brazil.
   - Professor suggested **CPC Unified Gauge-Based Daily Precipitation** (NOAA; 0.5° grid ≈ 55 km; daily; 1979–present; built from gauge reports). Alternatives: INMET (Brazil national met service) or FUNCEME (Ceará met/water agency, the paper's source).
   - Take the CPC grid cell containing each station and treat it as that "station."
   - Paper period: Feb–Apr (FMA) rainy season, 1975–2002 (CPC starts 1979).
   - Grid cells are area averages → more drizzle days than a gauge; consider a wet-day threshold (e.g., >1 mm) and state the choice.
   - Stations (paper Fig. 1): Acopiara, Aracoiaba, Barbalha, Boa Viagem, Camocim, Campos Sales, Caninde, Crateus, Guaraciaba do Norte, Ibiapina. (Need lat/lon.)
2. **HMM:** rain occurrence (1 = wet, 0 = dry) at 10 stations; each hidden state has a rain probability per station (stations conditionally independent given the state). Choose number of states K by cross-validation + BIC (paper chose K = 4). Compare with paper's Table 1 (spatial correlation & persistence errors), Table 2 (transition matrix), Fig. 6 (spell lengths), Fig. 7 (state maps).
3. **NHMM:** transition probabilities depend on a large-scale covariate via multinomial logistic regression (paper Eq. 4). Paper used CCA on GCM seasonal rainfall; **professor suggested PCA instead** (simpler): PCA of a large-scale seasonal rainfall field → leading PC score per season = the covariate. Still need to confirm with professor which large-scale dataset to run PCA on (GCM, reanalysis, or CPC averaged over a big box).

### Tools
- Professor recommended the **Turing.jl HMM tutorial**: https://turinglang.org/docs/tutorials/hidden-markov-models/
  - The second half (HiddenMarkovModels.jl + forward algorithm + NUTS) is the efficient version to adapt.
  - Adaptation needed: replace `Normal` emissions with a product of 10 Bernoullis per state.
- Packages installed: Turing, StatsPlots, Bijectors, HiddenMarkovModels, FillArrays, LogExpFunctions, FlexiChains.

### Comparison options for the rubric (not final)
- Independent per-station Markov chains vs. HMM → assumption: stations rain independently vs. linked by shared weather states (the paper's own baseline).
- HMM vs. NHMM → assumption: same transition odds every year vs. odds shift with the large-scale signal.

### Possible framing (my interest: people-focused water issues)
- The paper notes a Ceará water-resources management project using seasonal forecasts.
- Possible decision-maker: a Ceará water resources manager deciding reservoir releases for the season based on expected dry spells.
- Possible course-method credibility check: GEV on annual/seasonal longest dry spell; held-out years.

## Concepts I've learned (for reference)
Markov property; HMM (hidden states inferred from observations; you choose K); EM fitting; Viterbi; K-means (assign → update, centers = column averages = rain probabilities); cross-validation; BIC/AIC; correlation and persistence; law of total probability; covariate ("dial") in NHMM vs. nonstationary GEV; downscaling in space vs. time; Greene et al. (2011) Indian monsoon NHMM (assigned reading).

## Repo layout
```
data/raw/        # downloaded CPC files (gitignored)
data/processed/  # extracted 10-station tables
scripts/         # numbered Julia scripts, run in order
figures/
README.md        # must explain how to reproduce every figure and number
```
