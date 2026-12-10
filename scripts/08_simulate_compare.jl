# 08_simulate_compare.jl
#
# Simulates rainy seasons from the two fitted models (baseline and HMM) and compares
# them with what was observed. This is how both Robertson et al. (2004, Table 1 and
# Fig. 6) and we judge the models.
#
# The idea (a "posterior predictive check"):
#   1. Pick one posterior draw of the parameters (so parameter uncertainty is included).
#   2. With those parameters, simulate 24 seasons × 90 days × 10 stations of wet/dry.
#   3. Compute the same statistics on the fake data as on the real data.
#   4. Repeat n_sim times. If the real value sits inside the spread of the fake values,
#      the model reproduces that feature; if it sits outside, the model misses it.
#
# Statistics (all within seasons, never across 1 May -> 1 Feb):
#   wet-day frequency  fraction of days wet, per station
#   persistence        P(wet today | wet yesterday), per station (= p11)
#   correlation        correlation of daily wet/dry between each pair of stations (45 pairs)
#   dry spells         lengths of runs of dry days at each station, pooled over stations;
#                      spells cut off by the season's start or end are counted as they are
#   longest dry spell  longest dry run in each season at each station (the hazard number)
#   wet stations/day   how many of the 10 stations are wet on a day (0–10)
#
# TODO (check against the paper): how exactly Robertson et al. define the Table 1
# "correlation" and "persistence" errors and the Fig. 6 spell statistics, so the
# comparison in the paper is like with like.
#
# Needs:  data/processed/ceara_cpc_fma_mm.csv        (02_extract_stations.jl)
#         data/processed/hmm_K4_cut5.32.jls          (06_fit_hmm.jl)
#         data/processed/baseline_cut5.32.jls        (07_baseline_markov.jl)
# Output (data/processed/), tag = K<K>_cut<cutoff>:
#   compare_<tag>_summary.csv      one row per summary statistic: observed, baseline, HMM
#   compare_<tag>_stations.csv     per-station wet frequency, persistence, longest dry spell
#   compare_<tag>.jls              all simulated statistics (for the paper, memo and talk)
# Output (figures/):
#   compare_<tag>_correlation.png  observed vs simulated correlation, 45 station pairs
#   compare_<tag>_persistence.png  observed vs simulated persistence, 10 stations
#   compare_<tag>_dry_spells.png   chance a dry spell lasts at least L days (cf. paper Fig. 6)
#   compare_<tag>_wet_stations.png how many stations are wet on the same day
#   compare_<tag>_longest_dry.png  average longest dry spell per season, each station

include(joinpath(@__DIR__, "00_setup.jl"))

## ---------------------------------------------------------------------------
## Settings
## ---------------------------------------------------------------------------
cutoff_mm = 5.32   # must match the fits being loaded
K         = 4      # which HMM fit to load
n_sim     = 500    # number of simulated 24-season datasets per model
max_len   = 30     # longest dry-spell length shown in the spell figure
Random.seed!(543)
tag = "K$(K)_cut$(cutoff_mm)"
procdir = joinpath(@__DIR__, "..", "data", "processed")
figdir  = joinpath(@__DIR__, "..", "figures")

## ---------------------------------------------------------------------------
## 1. Observed wet/dry, as an array: season × day × station
## ---------------------------------------------------------------------------
cpc = CSV.read(joinpath(procdir, "ceara_cpc_fma_mm.csv"), DataFrame)
@assert issorted(cpc.date) "rows must be in date order"
stations = names(cpc)[4:end]
S = length(stations)
season_years = unique(cpc.year)
Y = length(season_years)
N = count(cpc.year .== season_years[1])   # days per season (90)

wet_obs = falses(Y, N, S)
for (i, yr) in enumerate(season_years)
    rows = findall(cpc.year .== yr)
    @assert length(rows) == N "every season must have $N days"
    wet_obs[i, :, :] = Matrix(cpc[rows, stations]) .> cutoff_mm
end

## ---------------------------------------------------------------------------
## 2. Load the two fitted models
## ---------------------------------------------------------------------------
hmm  = deserialize(joinpath(procdir, "hmm_$(tag).jls"))
base = deserialize(joinpath(procdir, "baseline_cut$(cutoff_mm).jls"))
@assert hmm.stations == stations && base.stations == stations "station order must match"
@assert hmm.cutoff_mm == cutoff_mm && base.cutoff_mm == cutoff_mm "cutoffs must match"
n_hmm_draws, n_hmm_chains = size(hmm.draws.P, 1), size(hmm.draws.P, 2)
n_base_draws = size(base.p01_draws, 1)

## ---------------------------------------------------------------------------
## 3. Simulators: one function per model, both return season × day × station
## ---------------------------------------------------------------------------
# Baseline: each station on its own. Day 1 wet with chance pfirst; after that,
# wet with chance p11 after a wet day and p01 after a dry day.
function simulate_baseline(p01, p11, pfirst, Y, N)
    S = length(p01)
    w = falses(Y, N, S)
    for y in 1:Y, s in 1:S
        w[y, 1, s] = rand() < pfirst[s]
        for t in 2:N
            w[y, t, s] = rand() < (w[y, t-1, s] ? p11[s] : p01[s])
        end
    end
    return w
end

# HMM: first simulate the hidden weather state for each day (start from init, then
# move with the transition matrix), then flip one coin per station with that state's
# rain probability.
function simulate_hmm(init, trans, P, Y, N)
    K, S = size(P)
    w = falses(Y, N, S)
    for y in 1:Y
        k = rand(Categorical(init ./ sum(init)))
        for t in 1:N
            if t > 1
                row = trans[k, :]
                k = rand(Categorical(row ./ sum(row)))
            end
            for s in 1:S
                w[y, t, s] = rand() < P[k, s]
            end
        end
    end
    return w
end

## ---------------------------------------------------------------------------
## 4. Statistics computed on any season × day × station array
## ---------------------------------------------------------------------------
# Lengths of the runs of dry days in one season at one station
function dry_spells(x)
    lens = Int[]
    run = 0
    for v in x
        if !v
            run += 1
        elseif run > 0
            push!(lens, run)
            run = 0
        end
    end
    run > 0 && push!(lens, run)
    return lens
end

function season_stats(w; max_len=30)
    Y, N, S = size(w)
    wetfrac = [mean(w[:, :, s]) for s in 1:S]
    # persistence: P(wet today | wet yesterday), pairs inside seasons only
    persist = map(1:S) do s
        n_wet_yesterday = sum(w[y, t-1, s] for y in 1:Y, t in 2:N)
        n_wet_both      = sum(w[y, t-1, s] & w[y, t, s] for y in 1:Y, t in 2:N)
        n_wet_yesterday > 0 ? n_wet_both / n_wet_yesterday : NaN
    end
    # correlation between every pair of stations, all days pooled
    X = Float64.(reshape(w, Y * N, S))
    C = cor(X)
    corr = [C[i, j] for i in 1:S for j in i+1:S]
    # dry spells, pooled over stations and seasons
    spells = reduce(vcat, [dry_spells(w[y, :, s]) for y in 1:Y for s in 1:S])
    spell_exceed = [mean(spells .>= L) for L in 1:max_len]   # P(spell lasts ≥ L days)
    mean_spell = mean(spells)
    # longest dry spell in each season at each station, averaged over seasons
    longest = [maximum(dry_spells(w[y, :, s]); init=0) for y in 1:Y, s in 1:S]
    longest_mean = vec(mean(longest, dims=1))
    # how many stations are wet on each day
    n_wet = vec(sum(w, dims=3))
    nwet_frac = [mean(n_wet .== n) for n in 0:S]
    return (; wetfrac, persist, corr, spell_exceed, mean_spell, longest_mean, nwet_frac)
end

obs = season_stats(wet_obs; max_len)

## ---------------------------------------------------------------------------
## 5. Simulate (takes about a minute)
## ---------------------------------------------------------------------------
println("\nSimulating $(n_sim) sets of $(Y) seasons from each model ...")
sims_base = Vector{Any}(undef, n_sim)
sims_hmm  = Vector{Any}(undef, n_sim)
@time for i in 1:n_sim
    # a random posterior draw of the baseline parameters
    j = rand(1:n_base_draws)
    w_b = simulate_baseline(base.p01_draws[j, :], base.p11_draws[j, :],
                            base.pfirst_draws[j, :], Y, N)
    sims_base[i] = season_stats(w_b; max_len)
    # a random posterior draw of the HMM parameters (any chain)
    d, c = rand(1:n_hmm_draws), rand(1:n_hmm_chains)
    w_h = simulate_hmm(hmm.draws.init[d, c, :], hmm.draws.trans[d, c, :, :],
                       hmm.draws.P[d, c, :, :], Y, N)
    sims_hmm[i] = season_stats(w_h; max_len)
end

## ---------------------------------------------------------------------------
## 6. Summaries: mean and 90% range of each statistic over the simulations
## ---------------------------------------------------------------------------
# For a statistic that is a vector (e.g. one value per station), returns the mean,
# 5% and 95% values across simulations for each element.
function spread(sims, field)
    as_vec(x) = x isa Number ? [x] : collect(x)                      # scalars become 1-element vectors
    M = reduce(hcat, [as_vec(getfield(s, field)) for s in sims])    # elements × simulations
    return (mean = vec(mean(M, dims=2)),
            lo   = [quantile(M[i, :], 0.05) for i in axes(M, 1)],
            hi   = [quantile(M[i, :], 0.95) for i in axes(M, 1)])
end
mae(a, b) = mean(abs.(a .- b))                                  # mean absolute error
inside(o, sp) = mean(sp.lo .<= o .<= sp.hi)                     # share of observed values inside the 90% range

models = [("baseline", sims_base), ("HMM", sims_hmm)]
sp = Dict(name => Dict(f => spread(sims, f) for f in
          (:wetfrac, :persist, :corr, :spell_exceed, :mean_spell, :longest_mean, :nwet_frac))
          for (name, sims) in models)

# One row per summary statistic.
#   "mean abs. error" rows: lower is better.
#   "share inside 90% range" rows: close to 0.90 is good (a well-calibrated model has
#   about 90% of the observed values inside its 90% range; much lower = it misses).
# Those rows have no single observed value or range, so those cells are missing.
summary_df = DataFrame(model=String[], statistic=String[], observed=Union{Missing,Float64}[],
                       sim_mean=Float64[], sim_q05=Union{Missing,Float64}[], sim_q95=Union{Missing,Float64}[])
rows = summary_df    # push!(rows, ...) adds one row to the table
for (name, sims) in models
    m = sp[name]
    push!(rows, (model=name, statistic="correlation: mean abs. error (45 pairs)",
                 observed=missing, sim_mean=mae(m[:corr].mean, obs.corr), sim_q05=missing, sim_q95=missing))
    push!(rows, (model=name, statistic="correlation: share of pairs inside 90% range",
                 observed=missing, sim_mean=inside(obs.corr, m[:corr]), sim_q05=missing, sim_q95=missing))
    push!(rows, (model=name, statistic="persistence: mean abs. error (10 stations)",
                 observed=missing, sim_mean=mae(m[:persist].mean, obs.persist), sim_q05=missing, sim_q95=missing))
    push!(rows, (model=name, statistic="persistence: share of stations inside 90% range",
                 observed=missing, sim_mean=inside(obs.persist, m[:persist]), sim_q05=missing, sim_q95=missing))
    push!(rows, (model=name, statistic="wet-day frequency: mean abs. error",
                 observed=missing, sim_mean=mae(m[:wetfrac].mean, obs.wetfrac), sim_q05=missing, sim_q95=missing))
    push!(rows, (model=name, statistic="mean dry-spell length (days)",
                 observed=obs.mean_spell, sim_mean=m[:mean_spell].mean[1],
                 sim_q05=m[:mean_spell].lo[1], sim_q95=m[:mean_spell].hi[1]))
    lm = spread([(; x = mean(s.longest_mean)) for s in sims], :x)
    push!(rows, (model=name, statistic="longest dry spell per season, avg. over stations (days)",
                 observed=mean(obs.longest_mean), sim_mean=lm.mean[1], sim_q05=lm.lo[1], sim_q95=lm.hi[1]))
    push!(rows, (model=name, statistic="share of days with all 10 stations dry",
                 observed=obs.nwet_frac[1], sim_mean=m[:nwet_frac].mean[1],
                 sim_q05=m[:nwet_frac].lo[1], sim_q95=m[:nwet_frac].hi[1]))
    push!(rows, (model=name, statistic="share of days with all 10 stations wet",
                 observed=obs.nwet_frac[end], sim_mean=m[:nwet_frac].mean[end],
                 sim_q05=m[:nwet_frac].lo[end], sim_q95=m[:nwet_frac].hi[end]))
end
for c in [:observed, :sim_mean, :sim_q05, :sim_q95]
    summary_df[!, c] = round.(summary_df[!, c], digits=3)
end
CSV.write(joinpath(procdir, "compare_$(tag)_summary.csv"), summary_df)

println("\nObserved vs simulated (sim = mean over $(n_sim) simulations, [90% range]):")
for r in eachrow(summary_df)
    obs_txt = ismissing(r.observed) ? "" : @sprintf("obs %.3f", r.observed)
    rng     = ismissing(r.sim_q05)  ? "" : @sprintf("[%.3f, %.3f]", r.sim_q05, r.sim_q95)
    @printf("  %-9s %-58s %10s  sim %.3f %s\n", r.model, r.statistic, obs_txt, r.sim_mean, rng)
end

stations_df = DataFrame(station = stations,
    wetfrac_obs = obs.wetfrac, wetfrac_base = sp["baseline"][:wetfrac].mean, wetfrac_hmm = sp["HMM"][:wetfrac].mean,
    persist_obs = obs.persist, persist_base = sp["baseline"][:persist].mean, persist_hmm = sp["HMM"][:persist].mean,
    longest_obs = obs.longest_mean, longest_base = sp["baseline"][:longest_mean].mean, longest_hmm = sp["HMM"][:longest_mean].mean)
for c in names(stations_df)[2:end]
    stations_df[!, c] = round.(stations_df[!, c], digits=3)
end
CSV.write(joinpath(procdir, "compare_$(tag)_stations.csv"), stations_df)

serialize(joinpath(procdir, "compare_$(tag).jls"),
          (; obs, sims_base, sims_hmm, stations, season_years, cutoff_mm, K, n_sim))

## ---------------------------------------------------------------------------
## 7. Figures
## ---------------------------------------------------------------------------
cols = Dict("baseline" => :darkorange, "HMM" => :teal)

# Helper: observed (x) vs simulated mean (y) with 90% bars, one panel per model
function obs_vs_sim(o, name_field, title_txt, lims)
    plt = plot(layout=(1, 2), size=(900, 420), legend=false)
    for (i, (name, _)) in enumerate(models)
        m = sp[name][name_field]
        plot!(plt, [lims...], [lims...]; subplot=i, color=:gray, ls=:dash)
        scatter!(plt, o, m.mean; subplot=i, yerror=(m.mean .- m.lo, m.hi .- m.mean),
                 color=cols[name], markerstrokecolor=cols[name], ms=4,
                 xlims=lims, ylims=lims, aspect_ratio=:equal,
                 xlabel="observed", ylabel=(i == 1 ? "simulated (mean, 90% range)" : ""),
                 title="$(name): $(title_txt)", titlefontsize=10)
    end
    return plt
end

plt_corr = obs_vs_sim(obs.corr, :corr, "correlation between station pairs", (-0.1, 0.8))
savefig(plt_corr, joinpath(figdir, "compare_$(tag)_correlation.png"))

plt_pers = obs_vs_sim(obs.persist, :persist, "persistence P(wet | wet yesterday)", (0.4, 0.85))
savefig(plt_pers, joinpath(figdir, "compare_$(tag)_persistence.png"))

# Dry spells: chance a spell lasts at least L days (log scale; zeros hidden)
Ls = 1:max_len
nz(v) = [x > 0 ? x : NaN for x in v]
plt_sp = plot(xlabel="dry-spell length L (days)", ylabel="P(dry spell lasts ≥ L days)",
              yscale=:log10, size=(700, 450), legend=:topright,
              title="Dry spells, all stations pooled")
for (name, _) in models
    m = sp[name][:spell_exceed]
    lo = max.(m.lo, 1e-4)      # a log scale can't show 0
    plot!(plt_sp, Ls, nz(m.mean); ribbon=(m.mean .- lo, m.hi .- m.mean), fillalpha=0.25, ylims=(1e-4, 1),
          color=cols[name], lw=2, label="$(name) (mean, 90% range)")
end
scatter!(plt_sp, Ls, nz(obs.spell_exceed); color=:black, ms=4, label="observed")
savefig(plt_sp, joinpath(figdir, "compare_$(tag)_dry_spells.png"))

# How many stations are wet on the same day
nw_labels = Dict("baseline" => "baseline (towns independent)", "HMM" => "HMM (shared weather states)")
plt_nw = bar(0:S, obs.nwet_frac; color=:steelblue, alpha=0.6, label="observed",
             xlabel="Number of towns with rain that day (out of 10)", ylabel="Share of all days (2,160)",
             size=(700, 420), xticks=0:S, title="How widespread is the rain on a given day?",
             titlefontsize=17, guidefontsize=14, tickfontsize=12, legendfontsize=11,
             legend=:topright, ylims=(0, 0.3), left_margin=2Plots.mm, bottom_margin=2Plots.mm)   # large text for slides; legend in the empty top-right
for (k, (name, _)) in enumerate(models)
    m = sp[name][:nwet_frac]
    scatter!(plt_nw, (0:S) .+ (k == 1 ? -0.15 : 0.15), m.mean;
             yerror=(m.mean .- m.lo, m.hi .- m.mean), color=cols[name],
             markerstrokecolor=cols[name], ms=5, label=nw_labels[name])
end
savefig(plt_nw, joinpath(figdir, "compare_$(tag)_wet_stations.png"))

# Longest dry spell per season, averaged over seasons, at each station
plt_ld = scatter(1:S, obs.longest_mean; color=:black, ms=6, label="observed",
                 xticks=(1:S, stations), xrotation=45, size=(800, 450),
                 ylabel="days", title="Average longest dry spell in a season", bottom_margin=10Plots.mm,
                 legend=:outertop, legend_columns=3)   # above the plot: inside, it hid Boa Viagem
for (k, (name, _)) in enumerate(models)
    m = sp[name][:longest_mean]
    scatter!(plt_ld, (1:S) .+ (k == 1 ? -0.2 : 0.2), m.mean;
             yerror=(m.mean .- m.lo, m.hi .- m.mean), color=cols[name],
             markerstrokecolor=cols[name], ms=5, label="$(name) (mean, 90% range)")
end
savefig(plt_ld, joinpath(figdir, "compare_$(tag)_longest_dry.png"))

println("\nSaved compare_$(tag) tables to data/processed/ and figures to figures/")
plt_sp
