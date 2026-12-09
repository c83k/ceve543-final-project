# AI use statement

Chan Kim, CEVE 543 final project, December 2026. I used Claude (Anthropic's AI
assistant), through Claude Code in VS Code, throughout this project.

## (a) What the AI did

Claude wrote all of the code: the data scripts (01–05), the models (06–10, adapted from
the Turing.jl HMM tutorial) and the figure scripts (11–12). It also fixed package and code
errors.

It drafted all of the paper's Methods, Results, Discussion and Conclusion from the script
outputs. Later it revised the framing and Limitations from points I gave it, made the
wording fixes I chose, and trimmed the text to 10 pages. It drafted the memo (except its recommendation lines), the README and
this statement.

It checked every number in the paper against the result files and flagged mismatches. It
confirmed the details of the one new reference before adding it. It explained the methods
to me with small examples, a study guide and quizzes.

## (b) What I did and decided

I chose the project with Prof. Doss-Gollin: redo Robertson et al. (2004). I chose the
question and the decision-maker (a COGERH water allocator using FUNCEME's January
forecast).

I made the analysis choices: CPC data, a 5.32 mm wet-day cutoff, K = 4, the local ECHAM4.5
average as the covariate, and rerunning the cross-validation with more draws and reporting
both runs. I kept the honest caveats, and I decided which claims and wording to keep; for
example, I cut an unsourced groundwater sentence.

I wrote the paper's recommendation paragraph and the memo's recommendation (tightened with
Claude in chat); Claude reworded my paper recommendation into plain language for the
memo's dry-forecast line. The Discussion's sentences on my proposal's prediction are mine.
They say that no prediction was made, because my proposal was written before the scope
meeting turned the project into a reproduction.

I ran the scripts, including the long fits, on my own computer. On the last night Claude
ran the figure script and the render at my request.

## (c) How I checked it

I read each script's printed output and its convergence checks (R-hat, effective sample
size). When the cross-validation did not converge, I had it rerun with twice the draws.

I looked at every figure and had problems fixed, such as a clipped axis label and a
hard-to-read risk figure. I checked that the results made physical sense (the
February–April rain peak, the 1983 drought) and compared them with Robertson et al. (2004).

The paper's numbers were checked against `data/processed/`. I studied until I could
explain each choice myself.

## (d) Why I think this was appropriate

What "appropriate" means to me. For this project, I take appropriate AI use to mean using AI as a coding partner, tutor, organizer and checker, while I stay responsible for every conclusion. I used AI to write all of the code, to explain concepts I was not yet proficient in, to organize my ideas, to make sure I understood what needed to be done, and to double-check my work and point out obvious gaps. AI also helped me write sentences that summarize the findings. Because the course focuses on statistical methods and judgment rather than programming, I think relying on AI for the code was reasonable. The limit is understanding: it is my responsibility to understand what the AI produced, to check that its conclusions about the data make sense to me, and to be able to reason about and defend them myself. I cannot yet fully diagnose how the AI analyzed the data, or confirm on my own that every technique was the right one. I have tried to close that gap by learning the concepts as I went, and it is the main thing I would improve with more experience. (This part is my own reasoning, organized with Claude's help.)
