# 13_slide_figures.jl
#
# Slide versions of figures. Plotting only: reads saved results and computes no new numbers.
#
#   dryspell_risk_slide.png   chance that a typical town has a dry spell of at least 10 / 15 / 20 days,
#                             NHMM (with forecast) vs. observed vs. HMM (no forecast)
#
# Input:  data/processed/nhmm_K4_cut5.32_dryspell_risk.csv  (written by 10_nhmm_crossval.jl, Part A;
#         the same numbers as figures/nhmm_K4_cut5.32_dryspell_risk.png and dryspell_risk_panels.png)
# Output: figures/dryspell_risk_slide.png  (about 1800 × 700 pixels)
#
# Loads only CSV, DataFrames, Plots (not 00_setup.jl), so it runs in a few seconds.

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))
using CSV, DataFrames, Plots, Printf

tag = "K4_cut5.32"
procdir = joinpath(@__DIR__, "..", "data", "processed")
figdir  = joinpath(@__DIR__, "..", "figures")

## ---------------------------------------------------------------------------
## Dry-spell risk, one panel per dry-spell length
## ---------------------------------------------------------------------------
risk = CSV.read(joinpath(procdir, "nhmm_$(tag)_dryspell_risk.csv"), DataFrame)
function row(src, T)                       # the one row for this source and threshold
    r = risk[(risk.source .== src) .& (risk.threshold_days .== T), :]
    @assert nrow(r) == 1 "expected one row for \"$src\", $T days"
    return r[1, :]
end

thresholds = [10, 15, 20]
cats  = ["Dry-looking", "Average", "Wet-looking"]
cat_ticks = ["Dry-
looking", "Average", "Wet-
looking"]   # two lines, so the three fit side by side
nhmm  = ["NHMM, dry-looking year (x = -1)", "NHMM, average year (x = 0)", "NHMM, wet-looking year (x = +1)"]
obs   = ["Observed, driest-looking third of years", "Observed, all years", "Observed, wettest-looking third of years"]
hmm   = "HMM, any year (no forecast)"
blue  = :steelblue                          # NHMM blue, as in the paper figures
off   = 0.13                                # model sits left of each category, observed right
pct(v) = @sprintf("%d%%", round(Int, 100v))

# Text sizes are for a projector. The figure is 1200 × 467 at dpi 150 = about 1800 × 700 pixels.
panels = []
for (i, T) in enumerate(thresholds)
    h = row(hmm, T)
    p = plot(; title="At least $T days", titlefontsize=17, ylims=(0, 1), xlims=(0.2, 3.8),
             xticks=(1:3, cat_ticks), yticks=0:0.2:1, tickfontsize=13, guidefontsize=14,
             ylabel=(i == 1 ? "Chance of a dry spell this long\n(typical town)" : ""),
             legend=false, grid=:y, gridalpha=0.2, framestyle=:box)
    # HMM: the same every year, so a flat line with its 90% interval as a band behind everything
    hspan!(p, [h.q05, h.q95]; color=:gray80, alpha=0.6, linewidth=0)
    hline!(p, [h.prob]; color=:gray45, lw=2, ls=:dash)
    for k in 1:3
        m, o = row(nhmm[k], T), row(obs[k], T)
        scatter!(p, [k - off], [m.prob]; yerror=([m.prob - m.q05], [m.q95 - m.prob]),
                 marker=:circle, ms=8, color=blue, markerstrokecolor=blue, markerstrokewidth=2)
        scatter!(p, [k + off], [o.prob]; marker=:diamond, ms=9, color=:black)
        # Labels: model to the left, observed to the right, so the two never meet.
        # A value sitting on the HMM line gets its label nudged just above or below that line.
        nudge(v) = abs(v - h.prob) < 0.04 ? (v >= h.prob ? 0.05 : -0.05) : 0.0
        annotate!(p, k - off - 0.17, m.prob + nudge(m.prob), text(pct(m.prob), 13, blue, :right, :vcenter))
        annotate!(p, k + off + 0.16, o.prob + nudge(o.prob), text(pct(o.prob), 13, :black, :left, :vcenter))
    end
    push!(panels, p)
end

# Shared key in one row, drawn by hand (GR's multi-column legend makes every column as wide
# as the longest label, which can push the row off the edge).
key = plot(; framestyle=:none, legend=false, xlims=(0, 1), ylims=(0, 1), widen=false)
plot!(key, [0.03, 0.03], [0.2, 0.8]; color=blue, lw=2)                       # model: circle + bar
scatter!(key, [0.03], [0.5]; marker=:circle, ms=8, color=blue, markerstrokecolor=blue)
annotate!(key, 0.05, 0.5, text("Model (NHMM, with forecast)", 14, :left, :vcenter))
scatter!(key, [0.35], [0.5]; marker=:diamond, ms=9, color=:black)            # observed
annotate!(key, 0.37, 0.5, text("Observed", 14, :left, :vcenter))
plot!(key, Shape([0.49, 0.54, 0.54, 0.49], [0.2, 0.2, 0.8, 0.8]); color=:gray80, alpha=0.6, linewidth=0)
plot!(key, [0.49, 0.54], [0.5, 0.5]; color=:gray45, lw=2, ls=:dash)          # HMM: line + band
annotate!(key, 0.555, 0.5, text("HMM (no forecast, same every year)", 14, :left, :vcenter))

plt = plot(panels..., key; layout=@layout([a b c; d{0.09h}]), size=(1200, 467), dpi=150,
           left_margin=5Plots.mm, bottom_margin=1Plots.mm, top_margin=1Plots.mm)
out = joinpath(figdir, "dryspell_risk_slide.png")
savefig(plt, out)
println("Saved ", out)

# Print what was plotted, to check against the table
for T in thresholds
    println("\nAt least $T days")
    for (k, c) in enumerate(cats)
        m, o = row(nhmm[k], T), row(obs[k], T)
        @printf("  %-12s NHMM %.3f [%.3f–%.3f]   observed %.3f\n", c, m.prob, m.q05, m.q95, o.prob)
    end
    @printf("  %-12s HMM  %.3f [%.3f–%.3f]\n", "every year", row(hmm, T).prob, row(hmm, T).q05, row(hmm, T).q95)
end
