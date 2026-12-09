# To-do list: CEVE 543 final project

Written Tue Dec 8, early afternoon. Most urgent first. Times are rough.

**Deadlines (from you):** paper, memo, README and AI statement **tonight (Tue Dec 8)**;
slides **Wed Dec 9**; talk **Thu Dec 10**; one-on-one during finals.

> Check: `CLAUDE.md` and the course page both say the paper, memo, code and AI
> statement were due **Fri Dec 4**, with 20% off per day late and "extensions must
> be arranged in advance". If you already have an extension, ignore this. If not,
> email Prof. Doss-Gollin now, because it costs nothing and every day counts.

**What the course page grades** (so you know what "done" means):

| Piece | Points | "Excellent" means |
|:--|--:|:--|
| Paper: question and method | 8 | The question is tied to the decision. The paper says what the method assumes, what it estimates, how it fails and how the tool implements it. |
| Paper: comparison | 9 | It explains how far apart the answers are through the separating assumption **and says whether your proposal's prediction held**. |
| Paper: credibility | 8 | It uses diagnostics, out-of-sample checks and uncertainty intervals to judge trust. |
| Memo | 15 | "A non-technical reader could act on it": the recommendation, its uncertainty, and what would change it. One page, no equations. |
| Code | 5 | "Following the README reproduces every figure and number." |
| Talk | 15 | Under 12 minutes. A classmate can restate the question, the separating assumption and the recommendation. |
| One-on-one | 30 | Method, Tool, and Your choices, 10 points each. |
| AI statement | 0, but required | One page: how you used AI and why it was appropriate, including what you take "appropriate" to mean. |

---

## TONIGHT (Tue Dec 8): paper, memo, README, AI statement

### 1. Add your proposal's prediction to the paper (≈ 30 min) **[graded, currently missing]**

The course page says: *"Quote the prediction from your proposal and say whether it
held."* The paper never does this. (The old skeleton had a TODO for it; it was lost
in the Dec 8 rewrite.)

- Find your selection proposal on Canvas (it is not in the project folder). If
  the scope meeting changed the prediction, quote the new one and say so.
- Write 2–3 sentences in the Discussion ("Which assumption matters?" paragraph):
  the quoted prediction, then "it held / partly held / did not hold", with one number.
- Numbers you might need: all-dry days 0.9% (baseline) vs. 20.7% (HMM) vs. 22.0%
  observed; average longest dry spell 13.0 (baseline) vs. 13.9 (HMM) vs. 15.6 days
  observed; chance of a 15+ day spell 0.62 (NHMM, dry-looking year) vs. 0.37 (HMM,
  any year).
- **Done =** a quoted prediction, a verdict and a number in the paper.
- ⚠ **The PDF is already exactly 10 pages** (page 11 is References). To fit the new
  sentences you will have to cut a little elsewhere. Easy cuts: the sentence
  "The HMM, by design, predicts the same value every year." (§4.5), or the last
  sentence of the HMM BIC paragraph. You could also shrink `@fig-states` from
  `width=100%` to 90%.

### 2. Memo, one page (≈ 1.5–2 h) **[15 pts, does not exist yet]**

- **Audience:** the Ceará water manager (the same role as in the checkpoint). No equations, no
  "NHMM", no "posterior". Say "the model" and "the seasonal forecast".
- **Done =** one page with these four parts, in this order:
  1. **Recommendation** (first 2 lines): what to do when the forecast looks dry,
     average or wet. This is your call. The paper's numbers support "save extra water
     when the forecast looks dry".
  2. **What it rests on** (3 bullets in plain numbers, e.g. "about 6 in 10 chance of
     a 15-day dry spell at a typical town in a dry-looking year, vs. about 1 in 3
     normally, and about 1 in 8 in a wet-looking year").
  3. **How sure** (uncertainty): the model understates long dry spells, so treat
     its risks as a floor (79% observed vs. 62% modelled in dry-looking years); the
     forecast used here is a best case; only 24 years of data.
  4. **What would change it:** e.g. if a real January forecast tracks the
     season much worse than the best-case one used here; if a re-analysis with
     a different wet-day definition (1 mm) moved the risks a lot; a reservoir's own
     cost of saving vs. running short.
- Make it a separate file, e.g. `memo.qmd` → `memo.pdf` (`quarto render memo.qmd`).

### 3. README (≈ 45–60 min) **[5 pts; right now it is one line]**

**Done =** someone else can follow it and get every figure and number. Include:

- **Software:** Julia 1.12.7 (from `Manifest.toml`), Quarto, and the key packages:
  Turing 0.49.0, HiddenMarkovModels 0.3.1, FlexiChains 0.6.44, MCMCDiagnosticTools 0.3.20.
  How to install: run `scripts/00_setup.jl` once (it activates the project and runs
  `Pkg.instantiate()`).
- **⚠ `Manifest.toml` is in `.gitignore`**, so the exact package versions are not in
  the repo. The `.gitignore`'s own comment says applications should commit it.
  Remove that line and commit the Manifest (5 min). Otherwise "reproduce every number" is
  not guaranteed.
- **Run order with inputs → outputs and run time.** One line per script, 00 → 11,
  including:
  - `01_download_cpc.jl` downloads about 1.4 GB, which is git-ignored. The ECHAM file *is* committed,
    because the IRI Data Library is shutting down.
  - `01_turing_tutorial.jl` is **not** part of the pipeline (two scripts start with
    `01_`; say so, or rename it `00b_` or `extra_`).
  - `06_fit_hmm.jl` must be run **three times** with `K = 3, 4, 5` (edit the
    setting). It needs the K = 4 run before 08, 09 and 10.
  - `09` ≈ 41 min on 16 threads. `10` ≈ 22 + 107 min (fold B). Say "start Julia with
    `julia -t 16` (or `-t auto`)", because 09 and 10 run seasons in parallel threads.
  - `quick_test = false` for the real runs; random seed 543 everywhere.
- **Where each number in the paper comes from:** a small table "Table 1 ←
  `hmm_K*_fit.csv`, `baseline_cut5.32_fit.csv`, `nhmm_K4_cut5.32_fit.csv`; Table 2 ←
  `hmm_K4_cut5.32_transitions.csv`; …" (the captions already name most files).
- **Render:** `quarto render index.qmd` (and `memo.qmd`, `study_guide.qmd` if you include them).
- **Done check:** read it as a stranger would. Could you run it on a new laptop?

### 4. AI use statement, one page max (≈ 30–40 min) **[required]**

Start from the draft in `checkpoint.qmd` §7 and **update it**. Since then, AI also:
wrote scripts 06–11; drafted most of the Methods, Results, Discussion and Conclusion
(the comment at the top of `index.qmd` says so); made the study guide; and today made
`todo.md`, `decisions.md`, `figures.md` and tutored you.

- **Done =** (a) what the AI did, specifically; (b) what *you* did and decided
  (question, decision-maker, data source, 5.32 mm, K = 4, keeping the honest caveats,
  which claims to keep); (c) how you checked it (ran everything, looked at every figure,
  numbers checked against the CSVs); (d) **what "appropriate" means to you**. The
  instructor explicitly wants a considered answer here, so write this part yourself.

### 5. The three hidden `CHAN:` notes in `index.qmd` (≈ 45 min total)

| Line | Note | Done = |
|--:|:--|:--|
| 91 | Where did the town coordinates come from? | Name the source (Google Maps, a gazetteer…) in the sentence above, or write "approximate town centres from [source]". 5 min. |
| 320 | Compare your states and Table 2 with the paper's Fig. 7 and Table 2 | One sentence: do their two middle states also split north vs. south? Are their staying probabilities like 0.79 / 0.48 / 0.56 / 0.71? Needs the paper open. 20 min. |
| 501 | Compare with the paper's Table 1, Fig. 6 and NHMM skill | 1–2 sentences: did their HMM also under-simulate persistence or long dry spells? How strong was their NHMM's year-to-year skill? 20 min. |

Delete each `<!-- CHAN: … -->` comment when done.

### 6. Claims in the paper that only you can confirm (≈ 30 min with the paper open)

These come from Robertson et al. (2004) or from your own judgement. I could not check
them against any file.

| Where | Claim | What to check |
|:--|:--|:--|
| Intro, lines 52–58 | They used 10 gauges for 1975–2002; found 4 states reproduce the patterns well; the NHMM "carries some of the year-to-year signal". | Read their abstract and conclusions. |
| Data, line 102 | The paper calls a day wet if "> 0 mm". | Their data section. |
| Data, lines 104–112, and script 04 | Their gauge wet-day fractions (roughly 30–50%). These are **eyeballed** from their Figs. 1–2 (`paper_target` in script 04 says "!! APPROXIMATE … check these"). | Look at Figs. 1–2 again. Your 5.32 mm cutoff depends on these targets. |
| Data, line 98 | "As in the paper, … 90 days starting on 1 February". | Their data section. |
| Data, line 136 | They used CCA on GCM rain "over a larger area". | Their NHMM section. |
| Methods, line 166 | They also compared the HMM with independent chains. | Their Table 1. |
| Discussion, line 497 | "My check … is the same kind as their Table 1." | Their Table 1 definitions (script 08 has a TODO about exactly this). |
| §4.6, lines 430–431 | "A short pilot run gave nearly the same scores (correlation 0.63 vs. 0.65)." | **No saved file backs this.** If you remember it from the terminal, keep it. If not, delete it. |
| **Conclusion, line 521** | **"Much of this can be told ahead of time."** This is your main claim. | Your call. Evidence: out-of-sample correlation 0.65 and skill 0.39 (raw) to 0.50 (bias-corrected). With only 24 years these are uncertain: my bootstrap gives a 90% range of about 0.45–0.83 for the correlation and 0.09–0.67 for the skill. And the forecast is a best case. "Much" is defensible. "Some" is the safer word. Decide, and be ready to defend it. |

### 7. Paper vs. CSV files: what I checked and what to fix (≈ 30 min)

I checked **every number** in `index.qmd` against `data/processed/`. Almost all match.
Below are the mismatches, wording that oversells the numbers, and missing facts.
None of them change a conclusion. Each one is your decision.

**Must fix (wrong or incomplete):**

1. **Cross-validation convergence is under-reported** (§4.6). The paper gives max R-hat
   1.04 and 1.17 but not the minimum ESS: **81 (fold A) and 16 (fold B)**
   (`nhmm_cv_K4_cut5.32_folds.csv`). ESS 16 is far below your own threshold of 100.
   Add "(min ESS 81 and 16)". Also say the folds used 2 chains × 1,000 draws
   (Methods doesn't say).
2. **Discussion contradicts Results** (line 469–470): "For a single station's spell
   lengths, the baseline is as good as the HMM or slightly better." This holds for the
   *mean* dry-spell length (4.33 exact vs. 3.79), but for the *longest* dry spell, which
   is your hazard number, the HMM is closer (13.9 vs. 13.0; observed 15.6), and Results
   says the HMM "does somewhat better in the tail". Suggest: "For the average spell at a
   single station the baseline is as good or better; for the longest spells the HMM is
   somewhat closer, though both are too short."

**Wording to soften (the numbers are right, but the words say more than they show):**

3. Conclusion, line 525–526: "nearly twice the chance in an average year (36%)". In fact
   62/36 = **1.7 times**. Suggest "about 1.7 times".
4. §4.6, line 425: the straight line "scores **as well or slightly better** on both
   statistics". For all-dry days it is 0.75 vs. 0.63/0.65, which is more than slightly.
   Suggest "as well or better".
5. Discussion, line 473: "and the observations confirm that range". The observed range
   is *wider* (14%–79%). Suggest "and the observations show the same pattern, even more
   strongly".
6. §4.4, line 367: "Its effect is large and clearly different from zero". That is true
   for states 1, 3, 4 but **not state 2** (interval −0.05 to +0.05). The next sentence says
   so, but you could write "for three of the four states".

**Optional (rounding and polish):**

7. Table 2, row 3, last column: **0.19** in the paper, **0.18** in `study_05` figure.
   The CSV says 0.185 (rounded to 3 decimals). The full-precision value rounds to 0.18,
   and with 0.19 the row adds to 1.01. Change to 0.18 or add "rows may not add to 1
   because of rounding".
8. "BIC falls by 309 points from 3 to 4": the exact difference is 309.6. 309 matches
   the rounded table, so this is fine as is.
9. §4.3 "At 20 days they are about 2–3 times more common (read from the figure)". I
   checked: observed P(spell ≥ 20 days) = **0.025** (computed from the data). A quick
   simulation at posterior-mean parameters gives about 0.010 (HMM) and 0.008 (baseline),
   so about 2.5× and 3×. You could replace "(read from the figure)" with "(0.025
   observed vs. about 0.01 simulated)".
10. Methods §3.2 doesn't mention NUTS warm-up. The script comment says NUTS first runs
    n_draws/2 warm-up steps and throws them away. Adding "after a warm-up of 500
    iterations" helps the Tool part of the oral exam.

**Know this even if you don't change it (likely professor question):**

11. In the 2-fold CV, "climatology" is the training half's average: **17.0 days** for the
    odd years and **14.2** for the even years. That reference is noisy, and it makes
    *every* skill score look a bit better. Against the all-years average (15.6, which
    peeks at the test years), skills are about 0.27 (NHMM), 0.40 (bias-corrected),
    0.44 (line). The NHMM still beats climatology. One sentence in §4.6 would
    pre-empt the question.
12. Good news you can use: out of sample, the observed longest dry spell falls inside
    the NHMM's 90% range in **21 of 24 years** (`nhmm_cv_..._by_year.csv`). That is about
    what a well-calibrated 90% range should do (the misses are 1980, 1981 and 1989).

### 8. Figures in the paper: one real problem (≈ 15–20 min, optional tonight)

- In `nhmm_cv_K4_cut5.32_by_year.png` (paper Fig. 5) and `nhmm_K4_cut5.32_by_year.png`
  the **legend box hides the 1980 and 1981 observed points** (25.3 and 26.5 days, the
  biggest misses) in the top panel. The paper's text cites 1980, but readers can't see
  it. **Don't rerun script 10** (2+ hours). Write a tiny plotting-only script that reads
  `nhmm_cv_K4_cut5.32_by_year.csv` and redraws the figure with `legend = :bottomleft`
  or `:outertopright`. Same for the slides.

### 9. References (≈ 20 min)

`references.bib` has only 2 entries and a TODO to double-check them. Find and add (from
the real sources, not from memory): the ECHAM4.5 model description, the IRI Data
Library, Turing.jl, HiddenMarkovModels.jl, NUTS (Hoffman & Gelman 2014), and
Greene et al. (2011) if you mention it. Cite them where the tool and data are first named.

### 10. Final render and submit (≈ 30 min)

- `quarto render index.qmd` → check: **≤ 10 pages before References**, all 6 figures
  and 5 tables show, no "??" cross-references, no leftover `CHAN`/`TODO` text.
- Render the memo. Put the AI statement where the course wants it (Canvas).
- Commit and push with GitHub Desktop (code, README, Manifest, `data/processed`,
  figures). Submit the PDF, memo, AI statement and repo link on Canvas.
- **Done =** you can open each submitted file from Canvas.

**Tonight total ≈ 6–7 h.** If you run short, do 1, 2, 3, 4, 7.1–7.2, 10 first; the rest is polish.

---

## WEDNESDAY (Dec 9): slides

### 11. Build the slides (≈ 3 h)

- About 11 slides: title, question and decision, then the 9 figures suggested at the end
  of `figures.md`, then a recommendation slide.
- **Done =** every slide has one message written as its title (e.g. "The baseline
  almost never makes a region-wide dry day"), plus one figure.
- Make the state colours consistent: `hmm_K4_cut5.32_states_by_year.png` uses default
  colours (state 4 = purple), while the study figures use sand / orange / green / blue.
  Prefer the study figures for the talk.
- Use the fixed-legend version of the CV figure (item 8).
- Include a slide that says the **separating assumption** in one line for each comparison
  (classmates must be able to restate it).

### 12. First timed run-through (≈ 1 h)

- Talk out loud with a timer. Target **11 minutes** (hard stop at 14).
- **Done =** under 12:00 twice in a row.

---

## THURSDAY (Dec 10): talk

### 13. Final rehearsal and Q&A prep (≈ 1.5 h)

- One more timed run.
- Practise the 8-minute Q&A: the top 10 "Professor asks" in `figures.md` and the
  one-sentence defenses in `decisions.md`.
- **Done =** you can answer, without notes: what the separating assumption is, why K = 4,
  why 5.32 mm, why the NHMM if a straight line does as well, and what would change your
  recommendation.

---

## BEFORE THE ONE-ON-ONE (finals period)

### 14. Prepare for the three scored areas (≈ 3–4 h spread over days)

- **Method (10):** for each model: what it assumes, what it estimates, **when the
  assumption fails** (e.g. conditional independence fails for persistence, which is why
  long dry spells are too rare).
- **Tool (10):** inputs, **choices the tool makes for you**, settings you changed.
  See the "Tool" rows of `decisions.md` (NUTS target acceptance 0.65, warm-up, ForwardDiff
  gradients, random starting values; you changed `check_args = false`, the number of draws,
  threads, and the multi-sequence call for HiddenMarkovModels 0.3.1).
- **Your choices (10):** evidence for each choice, what would change your answer, and
  being willing to **revise a flawed choice on the spot** (the rubric rewards that).
  Practise saying "You're right, I'd change X, and I'd expect Y."
- **Done =** you can do the end-of-tutoring quiz without looking.

### 15. Optional, only if time after the talk: the 1 mm cutoff test (≈ 3–4 h, mostly compute)

Rerun 06 (K = 4), 07, 08 with `cutoff_mm = 1.0` (skip 09–10). Compare the states, the
all-dry share, and the dry-spell curve. With 1 mm, about 69% of days are wet on average
(58–81% by station), almost double the gauges, so expect much shorter dry spells. Report
in one paragraph. Only do this if everything else is done.

---

## Notes on `study_guide.qmd` (things that are wrong or unclear)

Mostly correct: I re-checked its worked examples (forward algorithm 0.174, all-dry 0.009,
70 million ratio, 4.7-day visit, MSE 37.9 / 23.1, standardizing 1983 and 1985). Fix or
know these:

1. **Two different "share of days" numbers.** The paper says the states cover
   39 / 17 / 20 / 24% of days (from Viterbi, i.e. the observed days). The guide's
   Acopiara example and `study_06` use 36 / 18 / 20 / 25% (the long-run share from the
   transition matrix). Both are right, but the guide doesn't say which is which. Expect
   the question "why 39% here and 36% there?"
2. **K = 5 caption** ("an extra in-between state appears"). The new state is really a
   **north-west state** (Camocim 0.53, Guaraciaba 0.47, Ibiapina 0.74, others 0.06–0.22).
   After sorting it is **state 2 of 5**, not "the fifth state". The paper (line 281)
   and the guide both say "the fifth state is poorly pinned down". Better: "the extra
   state". The K = 5 trace plot shows label swaps between its states 2 and 3 (spikes),
   which supports your argument.
3. "Orange: baseline; green: HMM" for `compare_..._wet_stations.png`. The HMM colour is
   teal. Minor.
4. **Missing insight:** *why* the straight line ties the NHMM. With one covariate, the
   NHMM's year-to-year prediction is a smooth function of x alone, so it can only rank
   years the way x ranks them. Its correlation with the observations is therefore capped
   near |cor(x, observed)|, which is 0.70 in-sample (`study_10`). The NHMM's in-sample
   correlation is exactly that: 0.70. This is the best answer to "why bother with the NHMM?"
5. Missing caveat: the CV climatology handicap (item 11 above).
6. "Watch out" box on dry spells: spells are cut at **both** ends of the season (a run
   that started in January is cut at 1 Feb too), not just at 1 May.
