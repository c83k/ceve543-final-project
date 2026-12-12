# Dry spells in Ceará's rainy season (CEVE 543 final project)

Chan Kim, Rice University, December 2026.

This project redoes the hidden Markov model (HMM) analysis of Robertson, Kirshner & Smyth
(2004, *Journal of Climate* 17, 4407–4424) for daily rain occurrence at 10 stations in
Ceará, Brazil (February–April, 1979–2002). It uses NOAA's gridded CPC daily rainfall in
place of the original rain gauges. It compares three models:

1. independent Markov chains at each station (baseline);
2. an HMM;
3. a non-homogeneous HMM (NHMM) whose daily state changes depend on a seasonal
   climate-model (ECHAM4.5) rainfall forecast.

It then turns the result into dry-spell risk for a water allocator.

- **Paper:** `index.qmd` → `index.pdf` (and `index.html`)
- **One-page memo:** `memo.qmd` → `memo.pdf`

This README explains how to reproduce every figure and number in both.

## What is in the repository

| Path | Contents |
|:--|:--|
| `index.qmd`, `memo.qmd` | Paper and memo. They run no code: they show saved figures, and every number was copied from a file in `data/processed/`. |
| `references.bib` | References for the paper. |
| `scripts/` | Numbered Julia scripts, run in order (see below). |
| `data/raw/` | CPC downloads (about 1.5 GB, **not in git**; script 01 downloads them) and `echam45_prcp_monthly.nc` (ECHAM4.5 rain, 0.9 MB, **in git**). |
| `data/processed/` | Every table the scripts produce, including the saved posterior draws (`*.jls`). All committed. |
| `figures/` | Every figure the scripts produce. All committed. |
| `Project.toml`, `Manifest.toml` | The Julia environment. `Manifest.toml` records the exact version of every package. |
| `checkpoint.qmd` | The November project checkpoint (not needed to reproduce the paper). |

## Software

- **Julia 1.12.7** (the version recorded in `Manifest.toml`): <https://julialang.org/downloads/>.
- **Quarto 1.10.18** (<https://quarto.org>), with a LaTeX installation for the PDFs. The
  paper uses `lualatex`; if you have no LaTeX, run `quarto install tinytex`.
- **Julia packages**: the exact versions are in `Manifest.toml`. The key ones:

  | Package | Version | Used for |
  |:--|:--|:--|
  | Turing | 0.49.0 | Bayesian models, NUTS sampling |
  | HiddenMarkovModels | 0.3.1 | forward algorithm (likelihood), Viterbi |
  | FlexiChains | 0.6.44 | the chain object `sample()` returns |
  | MCMCDiagnosticTools | 0.3.20 | R-hat and effective sample size |
  | Bijectors | 0.16.4 | constrained → unconstrained parameters |
  | NCDatasets | 0.14.15 | reading the netCDF rain files |
  | CSV / DataFrames | 1.3.0 / 1.8.3 | tables |
  | Plots / StatsPlots | 1.41.8 / 0.15.8 | figures |
  | OrderedCollections | 1.8.2 | pinned to 1.x: version 2 breaks FlexiChains 0.6 |

**Install** (once, from the repository root):

```
julia --project=. -e "using Pkg; Pkg.instantiate()"
```

This installs exactly the versions in `Manifest.toml`. The first time takes several
minutes (download and compile). `scripts/00_setup.jl` does the same, activates the
project and loads all packages.

- Scripts 06–10 and 14 run `00_setup.jl` themselves.
- Scripts 12 and 13 activate the project themselves.
- Scripts 01–05 and 11 expect the project to be active already. Start Julia with
  `--project=.` from the repository root, or, in the REPL, run
  `include("scripts/00_setup.jl")` once before them.

**Threads.** Scripts 09 and 10 compute the 24 seasons' likelihoods in parallel threads, and
the second run of script 10 also runs its two MCMC chains in parallel. Start Julia with
several threads, e.g. `julia -t auto` (the reported run times used 16 threads). Check with
`Threads.nthreads()`.

## Quick path: rebuild the paper and memo from the saved results (a few minutes)

All results are already in `data/processed/` and `figures/`, so you can skip the slow
fits:

```
julia --project=. scripts/12_paper_figures.jl
quarto render index.qmd
quarto render memo.qmd
```

Script 12 only redraws six figures from saved tables (Figs. 3, 4, 6 and 7, plus the run-2 and in-sample year-by-year figures). The `quarto render` commands run
no Julia code.

The two slide-only figures (not in the paper or memo) come from scripts 13 and 14. Both use
saved results and refit nothing:

```
julia --project=. scripts/13_slide_figures.jl
julia --project=. scripts/14_nhmm_dry_spells.jl
```

## Full path: rerun everything (several hours)

The slow steps:

- 06, run three times.
- 09, about 41 min.
- 10, about 2 h for run 1 and 47 min for run 2.

Times are with 16 threads.

Run the scripts from the repository root, in this order. You can run them in a terminal
(`julia -t auto --project=. scripts/06_fit_hmm.jl`) or in the Julia REPL
(`include("scripts/06_fit_hmm.jl")`). Each script lists its inputs and outputs in its own
header comment.

| Script | What it does | Needs | Makes | Time |
|:--|:--|:--|:--|:--|
| `00_setup.jl` | Activates the project, installs and loads packages (run it first in a REPL session) | `Project.toml`, `Manifest.toml` | – | minutes the first time |
| `01_download_cpc.jl` | Downloads CPC daily rain, 1979–2002, one global file per year (about 63 MB each) from NOAA PSL; skips files already present | internet | `data/raw/precip.YYYY.nc` | depends on connection |
| `02_extract_stations.jl` | Finds the CPC square containing each station; keeps the 90-day season from 1 February | `data/raw/precip.*.nc` | `ceara_cpc_fma_mm.csv`, `station_cells.csv` | minutes |
| `03_plot_station_map.jl` | Station map | raw CPC files, `station_cells.csv` | `figures/station_map.png` (Fig. 1) | minutes |
| `04_choose_cutoff.jl` | Chooses the wet-day cutoff (5.32 mm) and makes the wet/dry tables | `ceara_cpc_fma_mm.csv` | `cutoffs.csv`, `ceara_wet_common.csv`, `ceara_wet_perstation.csv`, `figures/cutoff_curves.png` (Fig. 2) | minutes |
| `05_check_echam.jl` | Builds the ECHAM4.5 covariate and checks it against CPC | `data/raw/echam45_prcp_monthly.nc`, `ceara_cpc_fma_mm.csv`, `station_cells.csv`, `precip.1979.nc` | `echam_fma_ceara.csv`, `figures/echam_*.png` | minutes |
| `06_fit_hmm.jl` | Fits the HMM (NUTS, 2 chains × 1,000 draws). **Run three times, with `K = 3`, `4` and `5`** (edit `K` in the settings) | `ceara_cpc_fma_mm.csv`, `station_cells.csv` | `hmm_K<K>_cut5.32_{fit,rain_prob,transitions,states}.csv`, `hmm_K<K>_cut5.32.jls`, `figures/hmm_K<K>_cut5.32_{state_maps,trace,states_by_year}.png` | not timed; roughly 30–60 min for K = 4 |
| `07_baseline_markov.jl` | Baseline: independent Markov chain at each station (exact Beta posteriors, no MCMC) | `ceara_cpc_fma_mm.csv` | `baseline_cut5.32_{params,fit}.csv`, `baseline_cut5.32.jls` | seconds |
| `08_simulate_compare.jl` | 500 simulated 24-season datasets from the baseline and the HMM vs. the observations | outputs of 06 (K = 4) and 07 | `compare_K4_cut5.32_{summary,stations}.csv`, `compare_K4_cut5.32.jls`, `figures/compare_K4_cut5.32_*.png` | minutes |
| `09_fit_nhmm.jl` | Fits the NHMM (NUTS, 2 chains × 2,000 draws) | outputs of 02, 05, 06 (K = 4) | `nhmm_K4_cut5.32_{fit,rain_prob,transitions,effect,by_year}.csv`, `nhmm_K4_cut5.32.jls`, `figures/nhmm_K4_cut5.32_{trace,by_year}.png` | about 41 min (16 threads) |
| `10_nhmm_crossval.jl` | Part A: dry-spell risk. Part B: two-fold cross-validation (two NHMM fits). Part C: straight-line benchmark. See the two runs below | outputs of 02, 05, 06, 09 | `nhmm_K4_cut5.32_dryspell_risk.csv`, `nhmm_cv_K4_cut5.32<label>_{by_year,skill,folds}.csv`, fold chains `*_fold{A,B}_chain.jls`, `figures/nhmm_K4_cut5.32_dryspell_risk.png`, `figures/nhmm_cv_K4_cut5.32<label>_by_year.png` | run 1: 22 + 107 min; run 2: 17 + 30 min |
| `11_study_figures.jl` | Explanatory figures for study and the talk (not used in the paper) | outputs of 02–10 | `figures/study_*.png` | 1–2 min |
| `12_paper_figures.jl` | BIC elbow plot; redraws the K = 4 state maps; three-panel dry-spell risk figure; redraws the year-by-year figures of 09 and 10 from their saved tables (legend moved below the panels) | outputs of 02, 06 (K = 3, 4, 5), 09, 10 | `figures/bic_elbow.png` (Fig. 3), `figures/hmm_K4_cut5.32_state_maps.png` (Fig. 4), `figures/dryspell_risk_panels.png` (Fig. 7), `figures/nhmm_cv_K4_cut5.32{,_2000draws}_by_year.png` (Fig. 6 is the first), `figures/nhmm_K4_cut5.32_by_year.png` | about 1 min |
| `13_slide_figures.jl` | Slide version of the dry-spell risk figure (NHMM at x = −1 / 0 / +1, observed, HMM). Plotting only (not used in the paper) | `nhmm_K4_cut5.32_dryspell_risk.csv` (10, Part A) | `figures/dryspell_risk_slide.png` | under 1 min |
| `14_nhmm_dry_spells.jl` | Adds the NHMM to the dry-spell curve of Fig. 5: 500 simulated 24-season datasets from saved NHMM posterior draws, each season with its own ECHAM x. No refitting (slides only, not used in the paper) | `compare_K4_cut5.32.jls` (08), `nhmm_K4_cut5.32.jls` (09) | `compare_dry_spells_with_nhmm.csv`, `figures/compare_dry_spells_with_nhmm.png` | about 1 min |

Then render: `quarto render index.qmd` and `quarto render memo.qmd`.

All files in the "Makes" column are in `data/processed/` unless they start with `figures/`.

**Not part of the pipeline:** `scripts/01_turing_tutorial.jl` is my worked copy of the
Turing.jl HMM tutorial (<https://turinglang.org/docs/tutorials/hidden-markov-models/>),
which scripts 06 and 09 adapt. Two scripts start with `01_`; only `01_download_cpc.jl` is
a pipeline step.

### Settings to check before a full run

- `quick_test = false` in 06, 09 and 10 (`true` runs a small test in a few minutes).
- `cutoff_mm = 5.32` in scripts 06–12 and 14 (all must match; 13 reads the K = 4, 5.32 mm table).
- `K`: 06 is run with 3, 4 and 5; scripts 08–12 and 14 use `K = 4`.
- Random seed: every script from 06 to 11, and 14, calls `Random.seed!(543)`.
- **Script 10 was run twice**, with different settings. Its file names carry a label so the
  runs do not overwrite each other:

  | Run | `n_draws` | `parallel_chains` | `cv_label` | Used in the paper for |
  |:--|--:|:--|:--|:--|
  | 1 | 1000 | `false` | `""` | Table 5, Figure 6, and the cross-validation text in Section 4.5 |
  | 2 | 2000 | `true` | `"_2000draws"` | the convergence check at the end of Section 4.5 |

  The script is currently set to run 2. To reproduce run 1, change those three settings.
  Part A (the dry-spell risk table) is recomputed on every run and does not depend on
  these settings.

MCMC results depend on the random seed and can differ slightly on another computer, Julia
version or thread count. The files in `data/processed/` are the ones the paper reports.

## Where each figure and number in the paper comes from

| Paper item | File(s) in `data/processed/` (or `figures/`) | Made by |
|:--|:--|:--|
| Fig. 1, station map; station coordinates and grid squares | `station_cells.csv`, `figures/station_map.png` | 02, 03 |
| Fig. 2, 5.32 mm cutoff, per-station wet-day fractions, 86–95% wet days with "> 0 mm" | `cutoffs.csv`, `figures/cutoff_curves.png` (the 86–95% is printed by 04) | 04 |
| ECHAM–CPC correlation 0.81; x for 1983 (−2.19) and 1985 (+2.08) | `echam_fma_ceara.csv` (correlation printed by 05); `nhmm_K4_cut5.32_by_year.csv` (column `echam_x`) | 05, 09 |
| Table 1 (log-likelihood, BIC), Fig. 3, HMM convergence | `hmm_K{3,4,5}_cut5.32_fit.csv`, `baseline_cut5.32_fit.csv`, `nhmm_K4_cut5.32_fit.csv`, `figures/bic_elbow.png` | 06, 07, 09, 12 |
| K = 5 interval at Guaraciaba do Norte (0.30–0.66) | `hmm_K5_cut5.32_rain_prob.csv` | 06 |
| Fig. 4 and the state descriptions in Section 4.2 | `hmm_K4_cut5.32_rain_prob.csv` | 06 (redrawn by 12) |
| Share of days in each state (39 / 17 / 20 / 24%) | `hmm_K4_cut5.32_states.csv` (most likely state each day) | 06 |
| Table 2 (transition matrix) | `hmm_K4_cut5.32_transitions.csv` | 06 |
| Table 3 (baseline vs. HMM) and Section 4.3 text | `compare_K4_cut5.32_summary.csv`, `compare_K4_cut5.32_stations.csv` | 08 |
| Fig. 5 (dry-spell lengths) | `figures/compare_K4_cut5.32_dry_spells.png` | 08 |
| Table 4 and Section 4.4 (covariate effect, NHMM fit, convergence) | `nhmm_K4_cut5.32_effect.csv`, `nhmm_K4_cut5.32_rain_prob.csv`, `nhmm_K4_cut5.32_fit.csv` ("75 of 76" is printed by 09) | 09 |
| In-sample correlations 0.70 / 0.86; tercile averages; Conclusion's 5.6 days (1985) to 26.5 days (1981) | `nhmm_K4_cut5.32_fit.csv`, `nhmm_K4_cut5.32_by_year.csv` | 09 |
| Table 5, Fig. 6, Section 4.5 (cross-validation, run 1) | `nhmm_cv_K4_cut5.32_skill.csv`, `nhmm_cv_K4_cut5.32_by_year.csv`, `nhmm_cv_K4_cut5.32_folds.csv`, `figures/nhmm_cv_K4_cut5.32_by_year.png` | 10 (figure redrawn by 12) |
| Section 4.5 convergence check (run 2) | `nhmm_cv_K4_cut5.32_2000draws_{skill,folds,by_year}.csv` | 10 |
| Table 6, Fig. 7, Section 4.6, and the memo's risk numbers ("about 6 in 10", etc.) | `nhmm_K4_cut5.32_dryspell_risk.csv`, `figures/dryspell_risk_panels.png` | 10 (Part A), 12 |
| Discussion: all-dry days 20.7% vs. 0.9% (22.0% observed) | `compare_K4_cut5.32_summary.csv` | 08 |

## Data sources

- **CPC Unified Gauge-Based Analysis of Daily Precipitation** (NOAA PSL), 0.5° grid, daily,
  1979–2002: <https://psl.noaa.gov/thredds/catalog/Datasets/cpc_global_precip/catalog.html>.
  Downloaded by `scripts/01_download_cpc.jl`.
- **ECHAM4.5 "History" runs** (forced with observed sea-surface temperatures), monthly
  precipitation, mean of the 24 ensemble members, IRI/LDEO Climate Data Library. The
  download address is in the header of `scripts/05_check_echam.jl`. The IRI Data Library
  has announced it will shut down, so the downloaded file is kept in the repository
  (`data/raw/echam45_prcp_monthly.nc`).
- **Station locations:** approximate town centres of the 10 stations in Robertson et al.
  (2004), Fig. 1; listed in `scripts/02_extract_stations.jl` and
  `data/processed/station_cells.csv`.
