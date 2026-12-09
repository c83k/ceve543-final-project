# 12_paper_figures.jl
#
# Paper figures drawn from results that are already saved (no model fitting, so it runs
# in about a minute, mostly loading Plots).
#
#   bic_elbow.png   BIC of the HMM with K = 3, 4, 5 states (paper, next to Table 1).
#                   A line with dots, not bars: BIC is about 20,000 and the differences
#                   that matter are 309 and 49. Bars must start at zero to be honest, and
#                   from zero all three bars look the same height. A line can zoom in,
#                   and the bend ("elbow") at K = 4 is visible.
#   hmm_K4_cut5.32_state_maps.png   redrawn from 06's saved table with the "Lat (°)"
#                   label no longer cut off (replaces the copy 06 made).
#   dryspell_risk_panels.png   the dry-spell risk (script 10, Part A), one panel per kind
#                   of year so each model value sits next to its observed value.
#
# Needs: hmm_K3/K4/K5_cut5.32_fit.csv and hmm_K4_cut5.32_rain_prob.csv
#        (scripts/06_fit_hmm.jl, run with K = 3, 4, 5), station_cells.csv (02),
#        nhmm_K4_cut5.32_dryspell_risk.csv (10).
# Output: figures/bic_elbow.png, figures/hmm_K4_cut5.32_state_maps.png,
#         figures/dryspell_risk_panels.png
#
# Only loads the few packages it needs (not 00_setup.jl, which also loads Turing), so it
# can run in a second Julia window while a long fit is running in the first.

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))
using CSV, DataFrames, Plots

cutoff_mm = 5.32
procdir = joinpath(@__DIR__, "..", "data", "processed")
figdir  = joinpath(@__DIR__, "..", "figures")

## ---------------------------------------------------------------------------
## BIC elbow
## ---------------------------------------------------------------------------
Ks  = [3, 4, 5]
bic = [CSV.read(joinpath(procdir, "hmm_K$(k)_cut$(cutoff_mm)_fit.csv"), DataFrame).bic[1] for k in Ks]
bic_r = round.(Int, bic)     # rounded as in the paper's Table 1: 20,912 / 20,603 / 20,554
drop  = -diff(bic_r)         # how much BIC falls with each extra state: 309, then 49
println("BIC: ", bic_r, "   drops: ", drop)

comma(y) = replace(string(round(Int, y)), r"(\d)(?=(\d{3})+$)" => s"\1,")   # 20600 -> "20,600"

p = plot(Ks, bic_r; lw=2, color=:steelblue, marker=:circle, ms=6, msw=0, label="",
         xlabel="Number of hidden states, K", ylabel="BIC",   # "lower is better": in the caption
         xticks=Ks, xlims=(2.7, 5.3), ylims=(20500, 20960), yformatter=comma,
         grid=:y, gridalpha=0.15, size=(360, 200), dpi=300,
         guidefontsize=11, tickfontsize=9, left_margin=4Plots.mm)
scatter!(p, [4], [bic_r[2]]; ms=8, msw=0, color=:navy, label="")    # the chosen K
annotate!(p, 3.58, 20790, text("−$(drop[1])", 10, :left))           # drop from 3 to 4 states
annotate!(p, 4.5, 20600, text("−$(drop[2])", 10, :bottom))           # drop from 4 to 5 states
annotate!(p, 4, 20575, text("chosen", 10, :top))                     # below the K = 4 dot
savefig(p, joinpath(figdir, "bic_elbow.png"))
println("Saved figures/bic_elbow.png")

## ---------------------------------------------------------------------------
## HMM state maps (K = 4): the same figure as scripts/06_fit_hmm.jl makes, redrawn from
## the table 06 saved, so the "Lat (°)" label is no longer cut off without refitting the
## HMM. (06 has the same fix, so rerunning 06 gives the same picture.)
## ---------------------------------------------------------------------------
K   = 4
tag = "K$(K)_cut$(cutoff_mm)"
rp  = CSV.read(joinpath(procdir, "hmm_$(tag)_rain_prob.csv"), DataFrame)   # one row per station
st  = CSV.read(joinpath(procdir, "station_cells.csv"), DataFrame)
idx = [findfirst(==(s), st.name) for s in rp.station]                       # same station order
lon, lat = st.lon[idx], st.lat[idx]

plt_maps = plot(layout=(1, K), size=(360 * K, 400))
for k in 1:K
    scatter!(plt_maps, lon, lat; subplot=k, marker_z=rp[!, "state$(k)_mean"], clims=(0, 1),
             c=:Blues, markersize=11, markerstrokecolor=:black, label="",
             colorbar=true, colorbar_title=(k == K ? "P(wet)" : ""),
             title="State $k", aspect_ratio=:equal,
             xticks=floor(minimum(lon)):1:ceil(maximum(lon)),
             xlims=(minimum(lon) - 0.6, maximum(lon) + 0.6),
             ylims=(minimum(lat) - 0.6, maximum(lat) + 0.6),
             xlabel="Lon (°)", ylabel=(k == 1 ? "Lat (°)" : ""),
             left_margin=(k == 1 ? 6Plots.mm : 0Plots.mm))   # room for "Lat (°)"
end
savefig(plt_maps, joinpath(figdir, "hmm_$(tag)_state_maps.png"))
println("Saved figures/hmm_$(tag)_state_maps.png")

## ---------------------------------------------------------------------------
## Dry-spell risk, one panel per kind of year (paper figure "fig-risk")
## ---------------------------------------------------------------------------
# Same numbers as figures/nhmm_K4_cut5.32_dryspell_risk.png from script 10, redrawn so
# each model value sits next to its observed value: one panel per kind of year,
# circles = model (with 90% posterior interval), black diamonds = observed.
# (named risk_tab, not risk: script 10 defines a function called risk, and Julia refuses
# to reuse that name for a table if both scripts are run in the same session)
risk_tab = CSV.read(joinpath(procdir, "nhmm_$(tag)_dryspell_risk.csv"), DataFrame)
risk_rows(src) = sort(risk_tab[risk_tab.source .== src, :], :threshold_days)   # 10, 15, 20 days
# (panel title, NHMM row, HMM row or nothing, observed row)
panels = [("Dry-looking year",  "NHMM, dry-looking year (x = -1)", nothing,
           "Observed, driest-looking third of years"),
          ("Average year",      "NHMM, average year (x = 0)", "HMM, any year (no forecast)",
           "Observed, all years"),
          ("Wet-looking year",  "NHMM, wet-looking year (x = +1)", nothing,
           "Observed, wettest-looking third of years")]

function model_points!(p, r, xs, color, lab)
    scatter!(p, xs, r.prob; yerror=(r.prob .- r.q05, r.q95 .- r.prob), marker=:circle, ms=6,
             color=color, markerstrokecolor=color, markerstrokewidth=1.5, label=lab)
end

risk_panels = []
for (i, (ttl, nh, hm, ob)) in enumerate(panels)
    q = plot(title=ttl, titlefontsize=12, ylims=(0, 1), xlims=(0.5, 3.5),
             xticks=(1:3, ["≥ 10", "≥ 15", "≥ 20"]), xlabel="Dry spell (days)",
             ylabel=(i == 1 ? "Chance at a typical station" : ""),
             legend=(i == 2 ? :topright : false), legendfontsize=9,
             guidefontsize=11, tickfontsize=10, grid=:y, gridalpha=0.15)
    off = hm === nothing ? [-0.12, 0.12] : [-0.2, 0.2]          # model left, observed right
    model_points!(q, risk_rows(nh), (1:3) .+ off[1], :steelblue, "NHMM (90% interval)")
    hm === nothing || model_points!(q, risk_rows(hm), 1:3, :gray55, "HMM (same every year)")
    scatter!(q, (1:3) .+ off[2], risk_rows(ob).prob; marker=:diamond, ms=7, color=:black,
             label="Observed")
    push!(risk_panels, q)
end
plt_risk = plot(risk_panels...; layout=(1, 3), size=(900, 310), dpi=200,
                left_margin=4Plots.mm, bottom_margin=5Plots.mm)
savefig(plt_risk, joinpath(figdir, "dryspell_risk_panels.png"))
println("Saved figures/dryspell_risk_panels.png")
p
