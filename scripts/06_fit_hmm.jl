# 06_fit_hmm.jl
#
# Fits the hidden Markov model (HMM) for daily rain occurrence at the 10 stations,
# Feb–Apr 1979–2002, following Robertson et al. (2004).
#
# The model (adapted from Block 8 of the Turing.jl HMM tutorial):
#   - Each day the region is in one of K hidden "weather states".
#   - Tomorrow's state depends only on today's state (transition matrix).
#   - Given the state, each station is wet with its own probability, independently
#     of the other stations (a product of 10 Bernoulli "coin flips").
#   - Each Feb–Apr season is a separate sequence (day 1 of 1980 does not follow
#     day 90 of 1979); each season starts from the initial-state probabilities.
#   - The hidden states are summed out with the forward algorithm
#     (HiddenMarkovModels.jl), so NUTS only samples the parameters.
#
# Changes from the tutorial:
#   - Normal emissions -> product of 10 Bernoullis (wet/dry at 10 stations)
#   - One long series -> 24 separate seasons
#   - Learn the initial-state probabilities (tutorial fixed them)
#   - HiddenMarkovModels.jl here is version 0.3.1, so several sequences are passed as
#     logdensityof(hmm, list_of_sequences, number_of_sequences)
#
# Needs:  data/processed/ceara_cpc_fma_mm.csv   (02_extract_stations.jl)
#         data/processed/station_cells.csv      (02_extract_stations.jl)
# Output (data/processed/), where <tag> = K<K>_cut<cutoff>, e.g. K4_cut5.32:
#   hmm_<tag>_rain_prob.csv     rain probability per state and station (posterior mean, 90% interval)
#   hmm_<tag>_transitions.csv   transition matrix (posterior mean)
#   hmm_<tag>_states.csv        most likely state on each day (Viterbi)
#   hmm_<tag>_fit.csv           log-likelihood, number of parameters, BIC, R-hat, ESS
#   hmm_<tag>.jls               all posterior draws (for later scripts)
# Output (figures/):
#   hmm_<tag>_state_maps.png    rain probability of each state at each station (cf. paper Fig. 7)
#   hmm_<tag>_trace.png         trace plots (convergence check)
#   hmm_<tag>_states_by_year.png fraction of days in each state, each year

include(joinpath(@__DIR__, "00_setup.jl"))

## ---------------------------------------------------------------------------
## Settings (change these, then rerun the whole script)
## ---------------------------------------------------------------------------
cutoff_mm  = 5.32   # wet day = CPC rain > cutoff (see 04_choose_cutoff.jl)
K          = 4      # number of hidden states (paper chose 4)
quick_test = false   # true: small run to check the code works; false: full run
n_draws    = quick_test ? 100 : 1000   # draws kept per chain; NUTS() first runs a warm-up of
                                       # n_draws/2 steps (tuning its step size) and discards it
n_chains   = quick_test ? 1 : 2

Random.seed!(543)
tag = "K$(K)_cut$(cutoff_mm)"
procdir = joinpath(@__DIR__, "..", "data", "processed")
figdir  = joinpath(@__DIR__, "..", "figures")

## ---------------------------------------------------------------------------
## 1. Data: wet (1) / dry (0) at each station, split into 24 seasons
## ---------------------------------------------------------------------------
cpc = CSV.read(joinpath(procdir, "ceara_cpc_fma_mm.csv"), DataFrame)
@assert issorted(cpc.date) "rows must be in date order"
stations = names(cpc)[4:end]             # columns after date, year, season_day
S = length(stations)

wet = Matrix(cpc[:, stations]) .> cutoff_mm     # days × stations, true = wet
season_years = unique(cpc.year)

# obs_seqs[season][day] = a vector of 10 true/false values (one per station)
obs_seqs = [[Vector{Bool}(wet[i, :]) for i in findall(cpc.year .== y)] for y in season_years]

println("\n", length(obs_seqs), " seasons × ", length(obs_seqs[1]), " days × ", S, " stations")
println("Wet-day fraction at each station (cutoff $(cutoff_mm) mm):")
for s in 1:S
    @printf("  %-20s %.2f\n", stations[s], mean(wet[:, s]))
end

## ---------------------------------------------------------------------------
## 2. The model
## ---------------------------------------------------------------------------
@model function rain_hmm(obs_seqs, K, S)
    # Priors (all "flat": every value equally likely before seeing the data)
    init ~ Dirichlet(ones(K))                     # P(state on day 1 of a season)
    trans_cols ~ filldist(Dirichlet(ones(K)), K)  # column i: P(tomorrow's state | today = i)
    p ~ filldist(Beta(1, 1), K * S)               # P(wet) for every (state, station) pair

    trans = copy(trans_cols')                     # row i = from state i (rows sum to 1)
    P = reshape(p, K, S)                          # P[k, s] = P(wet at station s | state k)

    # In state k, the 10 stations are independent coin flips with probabilities P[k, :]
    # check_args = false: during warmup NUTS can round a probability to exactly 1.0, which
    # trips Distributions' 0 ≤ p ≤ 1 check and crashes the run. Without the check, that step
    # just gets likelihood 0 and NUTS rejects it. (The model itself is unchanged.)
    dists = [product_distribution(Bernoulli.(P[k, :]; check_args = false)) for k in 1:K]
    hmm = HMM(init, trans, dists)

    # Forward algorithm: log-likelihood of all 24 seasons, hidden states summed out
    @addlogprob! logdensityof(hmm, obs_seqs, length(obs_seqs))

    trans_flat := vec(trans)                      # saved in the chain for later use
end

## ---------------------------------------------------------------------------
## 3. Sample with NUTS (this is the slow part)
## ---------------------------------------------------------------------------
model = rain_hmm(obs_seqs, K, S)
println("\nSampling: $(n_chains) chain(s) × $(n_draws) draws, K = $(K) ...")
@time chn = sample(model, NUTS(), MCMCSerial(), n_draws, n_chains)

## ---------------------------------------------------------------------------
## 4. Collect the draws and put the states in a fixed order
##
## "Label switching": the model doesn't care which state is called 1, 2, 3 or 4, so
## state numbers can swap between chains (or even between draws). To compare draws,
## we relabel every draw so state 1 is the driest (lowest average rain probability)
## and state K the wettest.
## ---------------------------------------------------------------------------
function collect_draws(chn, K, S, n_chains)
    n = size(Array(chn[@varname(p), chain=1, stack=true]), 1)
    init  = zeros(n, n_chains, K)
    trans = zeros(n, n_chains, K, K)
    P     = zeros(n, n_chains, K, S)
    for c in 1:n_chains
        init_c  = Array(chn[@varname(init), chain=c, stack=true])         # draws × K
        trans_c = Array(chn[@varname(trans_flat), chain=c, stack=true])   # draws × K²
        p_c     = Array(chn[@varname(p), chain=c, stack=true])            # draws × (K·S)
        for d in 1:n
            Pd = reshape(p_c[d, :], K, S)
            Td = reshape(trans_c[d, :], K, K)
            order = sortperm(vec(mean(Pd, dims=2)))   # driest state first
            init[d, c, :]     = init_c[d, order]
            trans[d, c, :, :] = Td[order, order]
            P[d, c, :, :]     = Pd[order, :]
        end
    end
    return (; init, trans, P)
end
draws = collect_draws(chn, K, S, n_chains)
n_kept = size(draws.P, 1)

## ---------------------------------------------------------------------------
## 5. Convergence check: R-hat (should be < 1.01) and effective sample size
## ---------------------------------------------------------------------------
param_array = cat(reshape(draws.init, n_kept, n_chains, :),
                  reshape(draws.trans, n_kept, n_chains, :),
                  reshape(draws.P, n_kept, n_chains, :); dims=3)   # draws × chains × parameters
diagnostics = ess_rhat(param_array)
max_rhat = maximum(diagnostics.rhat)
min_ess  = minimum(diagnostics.ess)
@printf("\nConvergence: max R-hat = %.3f (want < 1.01), min ESS = %.0f (want > 100)\n", max_rhat, min_ess)
max_rhat > 1.01 && println("  WARNING: R-hat too high; run longer or check the trace plots.")

plt_trace = plot(layout=(2, K), size=(1300, 550), legend=false)
for k in 1:K, c in 1:n_chains
    plot!(plt_trace, draws.P[:, c, k, 1]; subplot=k, lw=0.6,
          title="P(wet) at $(stations[1]), state $k", titlefontsize=8)
    plot!(plt_trace, draws.trans[:, c, k, k]; subplot=K + k, lw=0.6,
          title="P(stay in state $k)", titlefontsize=8, xlabel="draw")
end
savefig(plt_trace, joinpath(figdir, "hmm_$(tag)_trace.png"))

## ---------------------------------------------------------------------------
## 6. Results: posterior means and 90% intervals
## ---------------------------------------------------------------------------
P_mean = dropdims(mean(draws.P, dims=(1, 2)), dims=(1, 2))           # K × S
P_lo   = [quantile(vec(draws.P[:, :, k, s]), 0.05) for k in 1:K, s in 1:S]
P_hi   = [quantile(vec(draws.P[:, :, k, s]), 0.95) for k in 1:K, s in 1:S]
trans_mean = dropdims(mean(draws.trans, dims=(1, 2)), dims=(1, 2))   # K × K
init_mean  = vec(mean(draws.init, dims=(1, 2)))

println("\nRain probability by state (posterior mean); state 1 = driest:")
@printf("  %-20s", "station")
for k in 1:K
    @printf("  state %d", k)
end
println()
for s in 1:S
    @printf("  %-20s", stations[s])
    for k in 1:K
        @printf("  %7.2f", P_mean[k, s])
    end
    println()
end

println("\nTransition matrix (row = today, column = tomorrow):")
for i in 1:K
    @printf("  from %d: ", i)
    for j in 1:K
        @printf("%6.2f", trans_mean[i, j])
    end
    println()
end

rain_df = DataFrame(station = stations)
for k in 1:K
    rain_df[!, "state$(k)_mean"] = round.(P_mean[k, :], digits=3)
    rain_df[!, "state$(k)_q05"]  = round.(P_lo[k, :], digits=3)
    rain_df[!, "state$(k)_q95"]  = round.(P_hi[k, :], digits=3)
end
CSV.write(joinpath(procdir, "hmm_$(tag)_rain_prob.csv"), rain_df)

trans_df = DataFrame(from_state = 1:K)
for j in 1:K
    trans_df[!, "to_$(j)"] = round.(trans_mean[:, j], digits=3)
end
CSV.write(joinpath(procdir, "hmm_$(tag)_transitions.csv"), trans_df)

## ---------------------------------------------------------------------------
## 7. Most likely state each day (Viterbi), log-likelihood and BIC,
##    using the posterior-mean parameters
## ---------------------------------------------------------------------------
hmm_mean = HMM(init_mean ./ sum(init_mean),
               trans_mean ./ sum(trans_mean, dims=2),
               [product_distribution(Bernoulli.(P_mean[k, :])) for k in 1:K])

state_seqs = viterbi(hmm_mean, obs_seqs, length(obs_seqs))   # one vector of states per season
states_df = DataFrame(date = cpc.date, year = cpc.year, season_day = cpc.season_day,
                      state = reduce(vcat, state_seqs))
CSV.write(joinpath(procdir, "hmm_$(tag)_states.csv"), states_df)

# BIC = -2 log-likelihood + (number of parameters) × log(number of days). Lower is better.
logL = logdensityof(hmm_mean, obs_seqs, length(obs_seqs))
n_params = (K - 1) + K * (K - 1) + K * S
bic = -2 * logL + n_params * log(nrow(cpc))
@printf("\nLog-likelihood = %.1f, parameters = %d, BIC = %.1f\n", logL, n_params, bic)

CSV.write(joinpath(procdir, "hmm_$(tag)_fit.csv"),
          DataFrame(K = K, cutoff_mm = cutoff_mm, chains = n_chains, draws = n_kept,
                    logL = logL, n_params = n_params, bic = bic,
                    max_rhat = max_rhat, min_ess = min_ess))

## ---------------------------------------------------------------------------
## 8. Figures
## ---------------------------------------------------------------------------
# State maps: rain probability at each station in each state (like the paper's Fig. 7)
st = CSV.read(joinpath(procdir, "station_cells.csv"), DataFrame)
idx = [findfirst(==(s), st.name) for s in stations]       # match station order
lon, lat = st.lon[idx], st.lat[idx]

# (every panel gets a colorbar so all panels are the same size; same 0–1 scale everywhere)
plt_maps = plot(layout=(1, K), size=(360 * K, 400))
for k in 1:K
    scatter!(plt_maps, lon, lat; subplot=k, marker_z=P_mean[k, :], clims=(0, 1),
             c=:Blues, markersize=11, markerstrokecolor=:black, label="",
             colorbar=true, colorbar_title=(k == K ? "P(wet)" : ""),
             title="State $k", aspect_ratio=:equal,
             xticks=floor(minimum(lon)):1:ceil(maximum(lon)),
             xlims=(minimum(lon) - 0.6, maximum(lon) + 0.6),
             ylims=(minimum(lat) - 0.6, maximum(lat) + 0.6),
             xlabel="Lon (°)", ylabel=(k == 1 ? "Lat (°)" : ""),
             left_margin=(k == 1 ? 6Plots.mm : 0Plots.mm))   # room for "Lat (°)" (was cut off)
end
savefig(plt_maps, joinpath(figdir, "hmm_$(tag)_state_maps.png"))

# Fraction of days in each state, each year
frac = [mean(states_df.state[states_df.year .== y] .== k) for y in season_years, k in 1:K]
plt_years = plot(season_years, frac; label=permutedims(["State $k" for k in 1:K]),
                 marker=:circle, lw=1.5, xlabel="Year", ylabel="Fraction of Feb–Apr days",
                 title="Days in each weather state, by year", size=(900, 400),
                 legend=:outerright)
savefig(plt_years, joinpath(figdir, "hmm_$(tag)_states_by_year.png"))

## ---------------------------------------------------------------------------
## 9. Save everything for later scripts (dry spells, comparison with the paper)
## ---------------------------------------------------------------------------
serialize(joinpath(procdir, "hmm_$(tag).jls"),
          (; draws, stations, K, S, cutoff_mm, season_years, logL, bic))
println("\nSaved results with tag $(tag) to data/processed/ and figures/")
quick_test && println("NOTE: this was a quick test (quick_test = true). Set it to false for the real run.")
plt_maps
