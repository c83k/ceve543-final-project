# 11_study_figures.jl
#
# Extra "explainer" figures for the study guide (study_guide.qmd) and the talk.
# Nothing here is fitted: the script only reads results that scripts 02–10 saved and draws
# pictures that show HOW the methods work, step by step, with this project's own data.
#
# Run after 10_nhmm_crossval.jl. Takes about 1–2 minutes (mostly loading the plotting package).
#
# Output (figures/), all named study_*.png:
#   study_01_cutoff_example.png     one station, one season: rain amounts -> wet/dry -> dry spells
#   study_02_two_seasons.png        all 10 stations, a dry-looking and a wet-looking season,
#                                   with the HMM's most likely weather state above each day
#   study_03_simulated_seasons.png  what a season simulated by each model looks like
#   study_04_baseline_probs.png     the baseline's numbers: P(wet | dry yesterday), P(wet | wet yesterday)
#   study_05_hmm_transitions.png    the HMM transition matrix as a picture + how long each state lasts
#   study_06_where_rain_comes_from.png  each station's wet-day frequency split by weather state
#   study_07_bic.png                BIC of every model (lower is better)
#   study_08_nhmm_dial_rows.png     NHMM: tomorrow's state chances as the ECHAM "dial" x turns
#   study_09_nhmm_dial_summary.png  NHMM: share of days and P(stay) in each state vs. x
#   study_10_echam_vs_dryspells.png each year's ECHAM x vs. its observed dry spells
#   study_11_cv_scheme.png          which years train and which test in the two-fold cross-validation

using CSV, DataFrames, Statistics, StatsPlots, Serialization, Printf, Random, LinearAlgebra

cutoff_mm = 5.32
K = 4
tag = "K$(K)_cut$(cutoff_mm)"
procdir = joinpath(@__DIR__, "..", "data", "processed")
figdir  = joinpath(@__DIR__, "..", "figures")
Random.seed!(543)

# Same colours for the four weather states in every figure:
# 1 dry everywhere (sand), 2 wetter in the south (orange), 3 wetter in the north (green), 4 wet everywhere (blue)
state_colors = [colorant"#d9b26f", colorant"#e07b39", colorant"#3f9f73", colorant"#2b5c8a"]
state_names  = ["1 dry", "2 south", "3 north", "4 wet"]
dry_color, wet_color = colorant"#f2ede3", colorant"#2f6fb0"
default(dpi=150, fontfamily="sans-serif", titlefontsize=10, guidefontsize=9,
        tickfontsize=8, legendfontsize=8, framestyle=:box)

## ---------------------------------------------------------------------------
## Load the saved data and results
## ---------------------------------------------------------------------------
mm  = CSV.read(joinpath(procdir, "ceara_cpc_fma_mm.csv"), DataFrame)
wet = CSV.read(joinpath(procdir, "ceara_wet_common.csv"), DataFrame)
vit = CSV.read(joinpath(procdir, "hmm_$(tag)_states.csv"), DataFrame)    # Viterbi states
stations = names(wet)[4:end]
pretty = Dict("BoaViagem" => "Boa Viagem", "CamposSales" => "Campos Sales",
              "Caninde" => "Canindé", "Crateus" => "Crateús",
              "GuaraciabaDoNorte" => "Guaraciaba do N.")
label(s) = get(pretty, s, s)
S = length(stations)
N = 90
years = unique(wet.year)

base  = CSV.read(joinpath(procdir, "baseline_cut$(cutoff_mm)_params.csv"), DataFrame)
hmm   = deserialize(joinpath(procdir, "hmm_$(tag).jls"))
nh    = deserialize(joinpath(procdir, "nhmm_$(tag).jls"))
by_yr = CSV.read(joinpath(procdir, "nhmm_$(tag)_by_year.csv"), DataFrame)
@assert hmm.stations == stations && nh.stations == stations && base.station == stations "station order must match"

pmean(A) = dropdims(mean(A, dims=(1, 2)), dims=(1, 2))   # posterior mean over draws and chains
hmm_init, hmm_trans, hmm_P = pmean(hmm.draws.init), pmean(hmm.draws.trans), pmean(hmm.draws.P)
nh_init, nh_P = pmean(nh.draws.init), pmean(nh.draws.P)

season(df, y) = Matrix(df[df.year .== y, stations])      # 90 × 10 matrix for one season

function runs_of_dry(w)          # list of (start day, length) for each run of dry days
    out = Tuple{Int,Int}[]
    t = 1
    while t <= length(w)
        if w[t] == 0
            t0 = t
            while t <= length(w) && w[t] == 0
                t += 1
            end
            push!(out, (t0, t - t0))
        else
            t += 1
        end
    end
    return out
end
longest_dry(w) = maximum(last.(runs_of_dry(w)); init=0)

# Long-run share of days in each state for a transition matrix G (the stationary distribution):
# solve v' G = v' with the entries of v adding to 1.
stationary(G) = [G' - I; ones(1, size(G, 1))] \ [zeros(size(G, 1)); 1.0]

y_dry, y_wet = 1983, 1985                 # driest-looking and wettest-looking years (ECHAM x)
x_of(y) = by_yr.echam_x[by_yr.year .== y][1]

## ---------------------------------------------------------------------------
## 1. One station, one season: rain amount -> wet/dry -> dry spells
## ---------------------------------------------------------------------------
st1 = "Caninde"
r = mm[mm.year .== y_dry, st1]
w = wet[wet.year .== y_dry, st1]
runs = runs_of_dry(w)
Lmax = longest_dry(w)

p1a = bar(1:N, r; color=[v > cutoff_mm ? wet_color : colorant"#b8b8b8" for v in r],
          linecolor=:match, bar_width=0.9, label="",
          ylabel="rain (mm/day)", xlims=(0.3, N + 0.7),
          ylims=(0, 1.35 * maximum(r)),      # headroom so the legend sits above the tallest bar
          title="(a) Daily rain in the grid square at $(label(st1)), Feb–Apr $(y_dry)")
hline!(p1a, [cutoff_mm]; color=:red, ls=:dash, lw=1.5, label="cutoff 5.32 mm: above = wet (blue)")

p1b = plot(; xlims=(0.3, N + 0.7), ylims=(0, 1.35), yticks=false, legend=:topright,
           xlabel="day of the season (day 1 = 1 February)",
           title="(b) The same days as wet (blue) or dry, and the dry spells (runs of dry days)")
bar!(p1b, 1:N, Float64.(w) .* 0.6; color=wet_color, linecolor=:match, bar_width=0.9, label="wet day")
for (t0, len) in runs
    islong = len == Lmax
    plot!(p1b, [t0 - 0.4, t0 + len - 0.6], [0.3, 0.3]; color=(islong ? :red : :black),
          lw=(islong ? 4 : 2), label="")
    len >= 2 && annotate!(p1b, t0 + (len - 1) / 2, 0.45, text(string(len), 7, islong ? :red : :black))
end
annotate!(p1b, N / 2, 1.2, text("$(length(runs)) dry spells; mean length $(round(mean(last.(runs)), digits=1)) days; " *
                                "longest (red) = $(Lmax) days", 9))
plt1 = plot(p1a, p1b; layout=(2, 1), size=(1000, 520), left_margin=4Plots.mm, bottom_margin=3Plots.mm)
savefig(plt1, joinpath(figdir, "study_01_cutoff_example.png"))
@printf("1. %s %d: %d dry spells, longest %d days\n", st1, y_dry, length(runs), Lmax)

## ---------------------------------------------------------------------------
## 2. All 10 stations in two seasons, with the most likely weather state each day
## ---------------------------------------------------------------------------
state_cmap = cgrad(state_colors, 4, categorical=true)
wd_cmap    = cgrad([dry_color, wet_color], 2, categorical=true)

function strip_panel(y; title_txt="")
    s = vit.state[vit.year .== y]
    heatmap(1:N, 1:2, permutedims(hcat(s, s)); c=state_cmap, clims=(0.5, 4.5), colorbar=false,
            yticks=([1.5], ["state"]), xticks=false, title=title_txt)
end
function grid_panel(W; show_x=true, title_txt="")
    heatmap(1:N, 1:S, permutedims(W); c=wd_cmap, clims=(-0.5, 1.5), colorbar=false,
            yflip=true, yticks=(1:S, label.(stations)), title=title_txt,
            xlabel=(show_x ? "day of the season" : ""))
end
function season_title(y)
    W = season(wet, y)
    alldry = mean(vec(sum(W, dims=2)) .== 0)
    @sprintf("%d (ECHAM x = %+.2f): all 10 dry on %.0f%% of days; longest dry spell (avg. over stations) %.1f days",
             y, x_of(y), 100alldry, mean(longest_dry(W[:, s]) for s in 1:S))
end
plt2 = plot(strip_panel(y_dry; title_txt=season_title(y_dry)), grid_panel(season(wet, y_dry); show_x=false),
            strip_panel(y_wet; title_txt=season_title(y_wet)), grid_panel(season(wet, y_wet));
            layout=grid(4, 1, heights=[0.07, 0.43, 0.07, 0.43]), size=(1000, 640),
            plot_title="Blue = wet, light = dry.  Strip above each season: HMM state " *
                       "(sand 1 dry, orange 2 south, green 3 north, blue 4 wet)",
            plot_titlefontsize=9, left_margin=3Plots.mm)
savefig(plt2, joinpath(figdir, "study_02_two_seasons.png"))
println("2. two seasons: ", y_dry, " and ", y_wet)

## ---------------------------------------------------------------------------
## 3. What a simulated season looks like (posterior-mean parameters)
## ---------------------------------------------------------------------------
function sim_baseline()
    W = zeros(Int, N, S)
    for s in 1:S
        W[1, s] = rand() < base.pfirst_mean[s]
        for t in 2:N
            p = W[t - 1, s] == 1 ? base.p11_mean[s] : base.p01_mean[s]
            W[t, s] = rand() < p
        end
    end
    W
end
draw_state(p) = something(findfirst(cumsum(p ./ sum(p)) .>= rand()), length(p))
function sim_hmm(init, G, P)
    W = zeros(Int, N, S)
    k = draw_state(init)
    for t in 1:N
        t > 1 && (k = draw_state(G[k, :]))
        for s in 1:S
            W[t, s] = rand() < P[k, s]
        end
    end
    W
end
iy = findfirst(==(y_dry), nh.season_years)
G_nh_dry = pmean(nh.draws.trans_year[:, :, iy:iy, :, :])[1, :, :]    # NHMM matrix for 1983's x
G_nh_dry = G_nh_dry ./ sum(G_nh_dry, dims=2)

sims = Dict("baseline" => sim_baseline,
            "HMM"      => () -> sim_hmm(hmm_init, hmm_trans, hmm_P),
            "NHMM"     => () -> sim_hmm(nh_init, G_nh_dry, nh_P))
alldry(W) = mean(vec(sum(W, dims=2)) .== 0)
avg_alldry = Dict(m => mean(alldry(f()) for _ in 1:500) for (m, f) in sims)
W_obs = season(wet, y_dry)
panels = [grid_panel(W_obs; show_x=false,
                     title_txt=@sprintf("Observed %d: all 10 stations dry on %.0f%% of days", y_dry, 100alldry(W_obs)))]
for (m, txt) in (("baseline", "Baseline (independent stations)"), ("HMM", "HMM (same odds every year)"),
                 ("NHMM", "NHMM with $(y_dry)'s ECHAM x = $(x_of(y_dry))"))
    W = sims[m]()
    push!(panels, grid_panel(W; show_x=(m == "NHMM"),
          title_txt=@sprintf("%s: this season %.0f%% all-dry days (average of 500 seasons: %.0f%%)",
                             txt, 100alldry(W), 100avg_alldry[m])))
end
plt3 = plot(panels...; layout=(4, 1), size=(1000, 900), left_margin=3Plots.mm,
            plot_title="One observed season and one simulated season from each model (blue = wet)",
            plot_titlefontsize=10)
savefig(plt3, joinpath(figdir, "study_03_simulated_seasons.png"))
println("3. average all-dry share in 500 simulated seasons: ", avg_alldry)

## ---------------------------------------------------------------------------
## 4. The baseline's numbers at each station
## ---------------------------------------------------------------------------
ys = 1:S
plt4 = scatter(base.p01_mean, ys; xerror=(base.p01_mean .- base.p01_q05, base.p01_q95 .- base.p01_mean),
               color=:darkorange, ms=6, label="P(wet today | dry yesterday) = p01",
               yticks=(ys, label.(stations)), yflip=true, xlims=(0, 1),
               xlabel="probability (posterior mean, 90% interval)",
               title="Baseline: two numbers per station (plus P(wet on 1 Feb))", size=(760, 480),
               legend=:outerbottom)
scatter!(plt4, base.p11_mean, ys; xerror=(base.p11_mean .- base.p11_q05, base.p11_q95 .- base.p11_mean),
         color=:steelblue, ms=6, label="P(wet today | wet yesterday) = p11 (persistence)")
savefig(plt4, joinpath(figdir, "study_04_baseline_probs.png"))
println("4. baseline probabilities")

## ---------------------------------------------------------------------------
## 5. HMM transition matrix as a picture, and how long a visit to each state lasts
## ---------------------------------------------------------------------------
p5a = heatmap(1:K, 1:K, hmm_trans; c=:Blues, clims=(0, 1), yflip=true, aspect_ratio=:equal,
              xticks=(1:K, state_names), yticks=(1:K, state_names),
              xlabel="tomorrow's state", ylabel="today's state", colorbar_title="probability",
              title="(a) HMM transition matrix")
for i in 1:K, j in 1:K
    annotate!(p5a, j, i, text(@sprintf("%.2f", hmm_trans[i, j]), 9, hmm_trans[i, j] > 0.5 ? :white : :black))
end
visit = 1 ./ (1 .- diag(hmm_trans))
p5b = bar(state_names, visit; color=state_colors, label="", ylabel="days", ylims=(0, 5.6),
          title="(b) Average length of one visit = 1 / (1 − P(stay))")
for k in 1:K
    annotate!(p5b, k - 0.5, visit[k] + 0.25, text(@sprintf("%.1f", visit[k]), 9))
end
plt5 = plot(p5a, p5b; layout=(1, 2), size=(1000, 420), bottom_margin=4Plots.mm, left_margin=3Plots.mm)
savefig(plt5, joinpath(figdir, "study_05_hmm_transitions.png"))
@printf("5. visit lengths: %s\n", join([@sprintf("%.1f", v) for v in visit], ", "))

## ---------------------------------------------------------------------------
## 6. Where each station's rain days come from (law of total probability):
##    P(wet at s) = sum over k of share(k) × P(wet at s | state k)
## ---------------------------------------------------------------------------
share = stationary(hmm_trans)
contrib = [share[k] * hmm_P[k, s] for s in 1:S, k in 1:K]        # S × K
obs_wf = vec(mean(Matrix(wet[:, stations]), dims=1))
plt6 = groupedbar(label.(stations), contrib; bar_position=:stack, color=permutedims(state_colors),
                  label=permutedims([@sprintf("from state %s (%.0f%% of days)", state_names[k], 100share[k]) for k in 1:K]),
                  linecolor=:white,
                  ylabel="share of days that are wet", xrotation=35, size=(900, 430),
                  legend=:outertopright, bottom_margin=6Plots.mm, left_margin=3Plots.mm,
                  title="Wet-day frequency at each station, split by weather state")
scatter!(plt6, label.(stations), obs_wf; color=:black, ms=5, marker=:diamond, label="observed wet-day frequency")
savefig(plt6, joinpath(figdir, "study_06_where_rain_comes_from.png"))
println("6. long-run shares: ", round.(share, digits=3))

## ---------------------------------------------------------------------------
## 7. BIC for every model
## ---------------------------------------------------------------------------
fits = [("Baseline", CSV.read(joinpath(procdir, "baseline_cut$(cutoff_mm)_fit.csv"), DataFrame).bic[1]),
        ("HMM K=3",  CSV.read(joinpath(procdir, "hmm_K3_cut$(cutoff_mm)_fit.csv"), DataFrame).bic[1]),
        ("HMM K=4",  CSV.read(joinpath(procdir, "hmm_K4_cut$(cutoff_mm)_fit.csv"), DataFrame).bic[1]),
        ("HMM K=5",  CSV.read(joinpath(procdir, "hmm_K5_cut$(cutoff_mm)_fit.csv"), DataFrame).bic[1]),
        ("NHMM K=4", CSV.read(joinpath(procdir, "nhmm_$(tag)_fit.csv"), DataFrame).bic[1])]
bic_cols = [:gray60, :steelblue, :navy, :steelblue, :purple]
p7a = bar(first.(fits), last.(fits); color=bic_cols, label="", ylabel="BIC (lower is better)",
          title="(a) All models", ylims=(0, 27000), yformatter=v -> @sprintf("%.0f", v))
for (i, f) in enumerate(fits)
    annotate!(p7a, i - 0.5, f[2] + 900, text(@sprintf("%.0f", f[2]), 8))
end
sub = fits[2:end]
p7b = scatter(first.(sub), last.(sub); color=bic_cols[2:end], ms=8, label="",
              ylabel="BIC", title="(b) Zoom: HMMs and NHMM", ylims=(20500, 20985), xlims=(0, 4))
plot!(p7b, ["HMM K=3", "HMM K=4", "HMM K=5"], last.(sub[1:3]); color=:steelblue, lw=1.5, label="")
for (i, f) in enumerate(sub)
    annotate!(p7b, i - 0.5, f[2] + 22, text(@sprintf("%.0f", f[2]), 8))
end
plt7 = plot(p7a, p7b; layout=(1, 2), size=(1000, 400), bottom_margin=3Plots.mm, left_margin=3Plots.mm,
            right_margin=4Plots.mm)
savefig(plt7, joinpath(figdir, "study_07_bic.png"))
println("7. BIC: ", fits)

## ---------------------------------------------------------------------------
## 8–9. The NHMM "dial": how the transition matrix changes with the ECHAM covariate x
##
## The draws saved by 09 hold each draw's matrix at x = 0 and x = +1. In the softmax,
## log(P(i -> j) / P(i -> 1)) is a straight line in x, so these two matrices give its
## intercept and slope, and with them the matrix at ANY x (exact, not an approximation).
## ---------------------------------------------------------------------------
n_d, n_c = size(nh.draws.P, 1), size(nh.draws.P, 2)
xgrid = range(-2.5, 2.5; length=51)
function trans_at(G0, G1, x)
    L0 = log.(G0) .- log.(G0[:, 1])
    L1 = log.(G1) .- log.(G1[:, 1])
    L = L0 .+ (L1 .- L0) .* x
    E = exp.(L .- maximum(L, dims=2))
    E ./ sum(E, dims=2)
end
# check: rebuilding the x = -1 matrix this way must match the saved one
err = maximum(abs.(trans_at(nh.draws.trans_avg[1, 1, :, :], nh.draws.trans_wet[1, 1, :, :], -1.0) .-
                   nh.draws.trans_dry[1, 1, :, :]))
@printf("8. check of the rebuilt x = -1 matrix: max error %.1e (should be ~0)\n", err)

idx = [(d, c) for d in 1:4:n_d for c in 1:n_c]                    # every 4th draw is plenty
G_draws = [[trans_at(nh.draws.trans_avg[d, c, :, :], nh.draws.trans_wet[d, c, :, :], x) for x in xgrid]
           for (d, c) in idx]
G_mean  = [mean(Gd[ix] for Gd in G_draws) for ix in eachindex(xgrid)]
share_d = [stationary(Gd[ix])[k] for Gd in G_draws, ix in eachindex(xgrid), k in 1:K]
stay_d  = [Gd[ix][k, k] for Gd in G_draws, ix in eachindex(xgrid), k in 1:K]
q(A, p) = [quantile(A[:, ix, k], p) for ix in axes(A, 2), k in axes(A, 3)]

rug!(p, xs, y0) = scatter!(p, xs, fill(y0, length(xs)); marker=:vline, ms=7, color=:black, label="")
xs_years = nh.x

p8 = []
for i in 1:K
    M = reduce(vcat, [G_mean[ix][i, :]' for ix in eachindex(xgrid)])   # length(xgrid) × K
    p = areaplot(collect(xgrid), M; seriescolor=permutedims(state_colors), linecolor=:white, lw=0.5,
                 label=(i == 1 ? permutedims(["tomorrow " * n for n in state_names]) : ""),
                 ylims=(0, 1), xlims=(-2.5, 2.5),
                 title="Today in state $(state_names[i]): chances for tomorrow",
                 xlabel=(i > 2 ? "ECHAM x  (← drier-looking year | wetter-looking year →)" : ""),
                 ylabel=(isodd(i) ? "probability (stacked)" : ""), legend=false)
    vline!(p, [-1, 1]; color=:black, ls=:dot, label="")
    rug!(p, xs_years, 0.015)
    push!(p8, p)
end
# Every panel is filled with colour, so a legend inside any panel would cover data: put it
# in its own thin strip below the four panels (empty series, one per state colour).
key8 = plot(; framestyle=:none, legend=:top, legend_columns=K, legendfontsize=9,
            xlims=(0, 1), ylims=(0, 1))
for k in 1:K
    plot!(key8, [NaN], [NaN]; seriestype=:shape, color=state_colors[k], linecolor=:white,
          label="tomorrow " * state_names[k])
end
plt8 = plot(p8..., key8; layout=@layout([a b; c d; e{0.05h}]), size=(1000, 760),
            left_margin=3Plots.mm, bottom_margin=3Plots.mm,
            plot_title="NHMM: each row of the transition matrix as the dial x turns " *
                       "(ticks at the bottom = the 24 years' x; dotted = x = ±1)",
            plot_titlefontsize=10)
savefig(plt8, joinpath(figdir, "study_08_nhmm_dial_rows.png"))

function band_panel(A, ttl, ylab; legend_pos=false)
    m, lo, hi = dropdims(mean(A, dims=1), dims=1), q(A, 0.05), q(A, 0.95)
    p = plot(; title=ttl, xlabel="ECHAM x", ylabel=ylab, ylims=(0, 1), legend=legend_pos, xlims=(-2.5, 2.5))
    for k in 1:K
        plot!(p, collect(xgrid), m[:, k]; ribbon=(m[:, k] .- lo[:, k], hi[:, k] .- m[:, k]), fillalpha=0.25,
              color=state_colors[k], lw=2.5, label="state " * state_names[k])
    end
    vline!(p, [-1, 1]; color=:black, ls=:dot, label="")
    rug!(p, xs_years, 0.015)
    p
end
plt9 = plot(band_panel(share_d, "(a) Long-run share of days in each state", "share of days"; legend_pos=:top),
            band_panel(stay_d, "(b) Chance of staying in the same state tomorrow", "P(stay)");
            layout=(1, 2), size=(1000, 420), bottom_margin=4Plots.mm, left_margin=3Plots.mm)
savefig(plt9, joinpath(figdir, "study_09_nhmm_dial_summary.png"))
println("9. dial figures done")

## ---------------------------------------------------------------------------
## 10. Each year's ECHAM x vs. what happened (in-sample)
## ---------------------------------------------------------------------------
# Slide version: large text, one shared legend below both panels, r written in the corner.
# Year labels sit beside each dot; `nudge` moves a label (in fractions of the axis range)
# where the default spot (just right of the dot) would hit a line or another dot.
fs10 = (titlefontsize=17, guidefontsize=15, tickfontsize=14)   # ≥1.3× the old sizes, relative to the figure width
function year_scatter(obs, pred, ttl, ylab, nudge)
    x = by_yr.echam_x
    b = [ones(length(x)) x] \ obs
    o = sortperm(x)
    xl = (-2.6, 2.45)
    ylo, yhi = extrema([obs; pred])
    yl = (ylo - 0.08 * (yhi - ylo), yhi + 0.22 * (yhi - ylo))    # headroom for the r text
    dx, dy = xl[2] - xl[1], yl[2] - yl[1]
    p = scatter(x, obs; color=:black, ms=6, label="", xlims=xl, ylims=yl, fs10...,
                xlabel="Seasonal forecast x   (← drier · wetter →)", ylabel=ylab, title=ttl)
    plot!(p, x[o], pred[o]; color=:steelblue, lw=2, marker=:circle, ms=3.5, label="")
    plot!(p, [xl[1], xl[2]], b[1] .+ b[2] .* [xl[1], xl[2]]; color=:darkorange, lw=2, ls=:dash, label="")
    scatter!(p, x, obs; color=:black, ms=6, label="")        # dots on top of the lines
    for (xi, yi, yr) in zip(x, obs, by_yr.year)
        ox, oy, h = get(nudge, yr, (0.012, 0.0, :left))
        if abs(oy) > 0.03                                    # label moved away: thin line back to its dot
            plot!(p, [xi, xi + 0.8 * ox * dx], [yi, yi + 0.8 * oy * dy]; color=:gray40, lw=0.8, label="")
        end
        annotate!(p, xi + ox * dx, yi + oy * dy, text(string(yr % 100, pad=2), 11, h, :vcenter))
    end
    r = replace(@sprintf("r = %.2f", cor(x, obs)), "-" => "−")
    annotate!(p, xl[1] + 0.03 * dx, yl[2] - 0.05 * dy, text(r, 16, :left, :top))
    p
end
nudge_a = Dict(1983 => (-0.012, 0.0, :right), 1985 => (-0.012, 0.0, :right),
               2002 => (-0.012, 0.0, :right))
nudge_b = Dict(1983 => (-0.012, -0.045, :right), 1985 => (-0.012, 0.0, :right),
               1989 => (0.045, 0.07, :left), 1980 => (-0.012, 0.0, :right))
p10a = year_scatter(by_yr.longest_obs, by_yr.longest_nhmm_mean, "(a) Longest dry spell",
                    "Longest dry spell\n(days, average of 10 towns)", nudge_a)
p10b = year_scatter(by_yr.alldry_obs, by_yr.alldry_nhmm_mean, "(b) Days with rain at no town",
                    "Share of days\nwith rain at no town", nudge_b)
# Shared key in one row, drawn by hand (GR's multi-column legend makes every column as
# wide as the longest label, which pushed this row off the edge).
key10 = plot(; framestyle=:none, legend=false, xlims=(-0.03, 1), ylims=(0, 1), widen=false)
scatter!(key10, [-0.015], [0.5]; color=:black, ms=6)
annotate!(key10, 0.005, 0.5, text("observed (one dot per year)", 14, :left, :vcenter))
plot!(key10, [0.295, 0.335], [0.5, 0.5]; color=:steelblue, lw=2)
scatter!(key10, [0.315], [0.5]; color=:steelblue, ms=3.5)
annotate!(key10, 0.345, 0.5, text("NHMM (uses the forecast, fitted to all years)", 14, :left, :vcenter))
plot!(key10, [0.775, 0.815], [0.5, 0.5]; color=:darkorange, lw=2, ls=:dash)
annotate!(key10, 0.825, 0.5, text("straight line", 14, :left, :vcenter))
plt10 = plot(p10a, p10b, key10; layout=@layout([a b; c{0.09h}]), size=(1000, 430) .* 1.3,
             left_margin=5Plots.mm, bottom_margin=2Plots.mm, right_margin=3Plots.mm)
savefig(plt10, joinpath(figdir, "study_10_echam_vs_dryspells.png"))
println("10. year scatter done (labels = last two digits of the year)")

## ---------------------------------------------------------------------------
## 11. The two-fold cross-validation scheme
## ---------------------------------------------------------------------------
role = [isodd(i) == (f == 1) ? 1 : 2 for f in 1:2, i in eachindex(years)]    # 1 = train, 2 = test
plt11 = heatmap(years, 1:2, role; c=cgrad([colorant"#9ecae1", colorant"#e6550d"], 2, categorical=true),
                clims=(0.5, 2.5), colorbar=false, yflip=true,
                yticks=(1:2, ["Fold A", "Fold B"]), xticks=(years, string.(years .% 100, pad=2)),
                xlabel="season (last two digits of the year)", size=(1000, 230),
                title="Two-fold cross-validation: fit on the blue years, predict the orange years",
                bottom_margin=4Plots.mm)
vline!(plt11, years .+ 0.5; color=:white, lw=1.5, label="")
savefig(plt11, joinpath(figdir, "study_11_cv_scheme.png"))
println("11. CV scheme done")
println("\nSaved 11 study figures to figures/study_*.png")
