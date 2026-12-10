# 14_nhmm_dry_spells.jl
#
# Adds the NHMM to the dry-spell comparison (figures/compare_K4_cut5.32_dry_spells.png from
# 08_simulate_compare.jl). No model is refitted: the NHMM's saved posterior draws are only
# used to simulate wet/dry days, the same posterior predictive check as in script 08.
#
#   1. Pick one random posterior draw (draw d, chain c) of the NHMM.
#   2. With it, simulate 24 seasons × 90 days × 10 stations. Season y uses that draw's
#      transition matrix for season y (trans_year[d, c, y, :, :]), i.e. its own ECHAM x.
#   3. Compute the dry-spell curve P(dry spell lasts ≥ L days) exactly as script 08 does.
#   4. Repeat n_sim times; plot the mean and 90% range next to the baseline, HMM and observed.
#
# Input:  data/processed/compare_K4_cut5.32.jls  (08_simulate_compare.jl: obs, sims_base, sims_hmm)
#         data/processed/nhmm_K4_cut5.32.jls     (09_fit_nhmm.jl: posterior draws)
# Output: figures/compare_dry_spells_with_nhmm.png
#         data/processed/compare_dry_spells_with_nhmm.csv
#
# Runs on one thread on purpose: with Random.seed!(543) the result is then the same on any
# machine, whatever the number of threads. It takes well under a minute after setup.

include(joinpath(@__DIR__, "00_setup.jl"))

## ---------------------------------------------------------------------------
## Settings
## ---------------------------------------------------------------------------
cutoff_mm = 5.32   # must match the saved fits
K         = 4
n_sim     = 500    # simulated 24-season datasets (same number as script 08)
max_len   = 30     # longest dry-spell length on the curve
Random.seed!(543)
tag = "K$(K)_cut$(cutoff_mm)"
procdir = joinpath(@__DIR__, "..", "data", "processed")
figdir  = joinpath(@__DIR__, "..", "figures")
t_start = time()

## ---------------------------------------------------------------------------
## 1. Load the saved results
## ---------------------------------------------------------------------------
cmp = deserialize(joinpath(procdir, "compare_$(tag).jls"))
nh  = deserialize(joinpath(procdir, "nhmm_$(tag).jls"))
@assert nh.stations == cmp.stations "station order must match"
@assert nh.cutoff_mm == cmp.cutoff_mm == cutoff_mm "cutoffs must match"
@assert nh.season_years == cmp.season_years "seasons must match"
@assert length(cmp.obs.spell_exceed) == max_len "max_len must match script 08"

n_draws, n_chains, Y, _, _ = size(nh.draws.trans_year)   # draw × chain × season × K × K
S = length(nh.stations)
N = 90                                                   # days per season
@assert size(nh.draws.P) == (n_draws, n_chains, K, S)
println("NHMM: $(n_draws) draws × $(n_chains) chains, $(Y) seasons, $(S) stations")

## ---------------------------------------------------------------------------
## 2. Simulator: same logic as simulate_season in 09_fit_nhmm.jl
## ---------------------------------------------------------------------------
# Day 1's state comes from init; after that each day's state comes from the row of the
# transition matrix for yesterday's state. Then one coin per station with that state's
# rain probability. Returns day × station.
function simulate_season(init, trans, P, N)
    K, S = size(P)
    w = falses(N, S)
    k = rand(Categorical(init ./ sum(init)))
    for t in 1:N
        if t > 1
            row = trans[k, :]
            k = rand(Categorical(row ./ sum(row)))
        end
        for s in 1:S
            w[t, s] = rand() < P[k, s]
        end
    end
    return w
end

## ---------------------------------------------------------------------------
## 3. Dry-spell curve: same as season_stats in 08_simulate_compare.jl
## ---------------------------------------------------------------------------
# Lengths of the runs of dry days in one season at one station (a run cut off by the
# start or end of the season is counted as it is)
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

# w is season × day × station; spells are pooled over stations and seasons
function spell_exceed(w; max_len=30)
    Y, N, S = size(w)
    spells = reduce(vcat, [dry_spells(w[y, :, s]) for y in 1:Y for s in 1:S])
    return [mean(spells .>= L) for L in 1:max_len]   # P(spell lasts ≥ L days)
end

## ---------------------------------------------------------------------------
## 4. Simulate the NHMM
## ---------------------------------------------------------------------------
println("Simulating $(n_sim) sets of $(Y) seasons from the NHMM ...")
sims_nhmm = Vector{Vector{Float64}}(undef, n_sim)
@time for i in 1:n_sim
    d, c = rand(1:n_draws), rand(1:n_chains)           # ONE posterior draw for the whole dataset
    w = falses(Y, N, S)
    for y in 1:Y                                       # each season with its own forecast x
        w[y, :, :] = simulate_season(nh.draws.init[d, c, :], nh.draws.trans_year[d, c, y, :, :],
                                     nh.draws.P[d, c, :, :], N)
    end
    sims_nhmm[i] = spell_exceed(w; max_len)
end

## ---------------------------------------------------------------------------
## 5. Mean and 90% range at each L
## ---------------------------------------------------------------------------
function band(curves)                     # curves: one vector of length max_len per simulation
    M = reduce(hcat, curves)              # L × simulations
    return (mean = vec(mean(M, dims=2)),
            lo   = [quantile(M[l, :], 0.05) for l in axes(M, 1)],
            hi   = [quantile(M[l, :], 0.95) for l in axes(M, 1)])
end
Ls  = 1:max_len
obs = cmp.obs.spell_exceed
bands = [("baseline", band([s.spell_exceed for s in cmp.sims_base])),
         ("HMM",      band([s.spell_exceed for s in cmp.sims_hmm])),
         ("NHMM",     band(sims_nhmm))]

df = DataFrame(L = collect(Ls), observed = round.(obs, digits=5))
for (name, b) in bands
    df[!, "$(name)_mean"] = round.(b.mean, digits=5)
    df[!, "$(name)_q05"]  = round.(b.lo, digits=5)
    df[!, "$(name)_q95"]  = round.(b.hi, digits=5)
end
CSV.write(joinpath(procdir, "compare_dry_spells_with_nhmm.csv"), df)

## ---------------------------------------------------------------------------
## 6. Figure (same layout as compare_K4_cut5.32_dry_spells.png)
## ---------------------------------------------------------------------------
cols   = Dict("baseline" => :darkorange, "HMM" => :teal, "NHMM" => colorant"#2C6496")
labels = Dict("baseline" => "Baseline (each town alone)",
              "HMM"      => "HMM (same deck every year)",
              "NHMM"     => "NHMM (forecast reshuffles the deck)")
nz(v) = [x > 0 ? x : NaN for x in v]      # a log scale can't show 0: hide zeros
plt = plot(xlabel="Dry-spell length L (days)", ylabel="Chance a dry spell lasts at least L days",
           yscale=:log10, ylims=(1e-4, 1), size=(700, 450), dpi=200,
           legend=:topright,              # top right is empty; the long-spell end is bottom right
           title="Dry spells, all 10 towns pooled")
for (name, b) in bands
    lo = max.(b.lo, 1e-4)
    plot!(plt, Ls, nz(b.mean); ribbon=(b.mean .- lo, b.hi .- b.mean), fillalpha=0.25,
          color=cols[name], lw=2, label=labels[name])
end
scatter!(plt, Ls, nz(obs); color=:black, ms=4, label="Observed")
savefig(plt, joinpath(figdir, "compare_dry_spells_with_nhmm.png"))

## ---------------------------------------------------------------------------
## 7. Short table
## ---------------------------------------------------------------------------
println("\nChance a dry spell lasts at least L days (mean [90% range] over $(n_sim) simulations)")
@printf("  %-10s %-24s %-24s %-24s\n", "", "L ≥ 10", "L ≥ 15", "L ≥ 20")
@printf("  %-10s %-24.4f %-24.4f %-24.4f\n", "observed", obs[10], obs[15], obs[20])
for (name, b) in bands
    @printf("  %-10s", name)
    for L in (10, 15, 20)
        @printf(" %-24s", @sprintf("%.4f [%.4f–%.4f]", b.mean[L], b.lo[L], b.hi[L]))
    end
    println()
end
nb = bands[3][2]
@printf("\nobserved ÷ NHMM mean at L = 20: %.2f\n", obs[20] / nb.mean[20])
above  = [L for L in 15:max_len if obs[L] > nb.hi[L]]
inside = [L for L in 15:max_len if nb.lo[L] <= obs[L] <= nb.hi[L]]
println("L = 15–30: observed above the NHMM 90% range at L = ", isempty(above) ? "none" : join(above, ", "))
println("           observed inside the NHMM 90% range at L = ", isempty(inside) ? "none" : join(inside, ", "))
@printf("\nRun time: %.1f s (after loading packages)\n", time() - t_start)
println("Saved figures/compare_dry_spells_with_nhmm.png and data/processed/compare_dry_spells_with_nhmm.csv")
